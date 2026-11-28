//! Streaming the converted reads into the combined-index Bowtie 2 instance.
//!
//! The fake `bowtie2` behaves like the wrapper script (it runs an inner process and
//! reports a signal death) and picks its behaviour from the conversion it reads (C→T
//! or G→A). Each case runs streamed and with `--no_stream_converted` unless only the
//! streamed path can detect it.
#![cfg(unix)]

use std::fs;
use std::os::unix::process::CommandExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use tempfile::TempDir;

const TIMEOUT: Duration = Duration::from_secs(60);

/// How fast a failure must end the run; well below the 50 s a crawling fake needs.
const PROMPT: Duration = Duration::from_secs(10);

const MODES: [&[&str]; 2] = [&[], &["--no_stream_converted"]];

const UNMAPPED_SE: &str = r#""\t4\t*\t0\t0\t*\t*\t0\t0\t*\tI""#;

fn bin() -> PathBuf {
    assert_cmd::cargo::cargo_bin("bismark")
}

fn write_exec(path: &Path, content: &str) {
    use std::os::unix::fs::PermissionsExt;
    fs::write(path, content).unwrap();
    let mut perms = fs::metadata(path).unwrap().permissions();
    perms.set_mode(0o755);
    fs::set_permissions(path, perms).unwrap();
}

fn make_genome(dir: &Path) {
    let comb = dir.join("Bisulfite_Genome").join("Combined");
    let ct = dir.join("Bisulfite_Genome").join("CT_conversion");
    let ga = dir.join("Bisulfite_Genome").join("GA_conversion");
    for d in [&comb, &ct, &ga] {
        fs::create_dir_all(d).unwrap();
    }
    for s in ["1", "2", "3", "4", "rev.1", "rev.2"] {
        fs::write(comb.join(format!("BS_combined.{s}.bt2")), b"x").unwrap();
        fs::write(ct.join(format!("BS_CT.{s}.bt2")), b"x").unwrap();
        fs::write(ga.join(format!("BS_GA.{s}.bt2")), b"x").unwrap();
    }
    fs::write(dir.join("genome.fa"), b">chr1\nACGTACGTACGTACGT\n").unwrap();
}

/// `n` reads; `short` gives the 6 bp reads the mapped `k2*` records describe.
fn fastq(n: usize, short: bool) -> String {
    let (seq, qual) = if short {
        ("ACGTAC".to_string(), "FFFFFF".to_string())
    } else {
        ("ACGT".repeat(25), "I".repeat(100))
    };
    let mut fq = String::with_capacity(n * 220);
    for i in 0..n {
        fq.push_str(&format!("@r{i}\n{seq}\n+\n{qual}\n"));
    }
    fq
}

/// The SE inner process for `mode`; `$u` is the `-U` input.
fn se_inner(mode: &str, n: usize) -> String {
    let un = UNMAPPED_SE;
    match mode {
        "ok" => {
            format!(r#"awk 'NR%4==1 {{ id=$1; sub(/^@/,"",id); print id {un}; fflush() }}' "$u""#)
        }
        "misnamed" => format!(r#"awk 'NR%4==1 {{ print "nosuchread" NR {un} }}' "$u""#),
        "partial" => format!(
            r#"awk 'NR%4==1 {{ c++; if (c <= {half}) {{ id=$1; sub(/^@/,"",id); print id {un} }} }}' "$u""#,
            half = n / 2
        ),
        "never_opens" => {
            format!(r#"awk 'BEGIN {{ for (i = 0; i < {n}; i++) print "r" i {un} }}'"#)
        }
        "slurp" => format!(
            r#"awk 'NR%4==1 {{ id=$1; sub(/^@/,"",id); ids[c++]=id }} END {{ for (i = 0; i < c; i++) print ids[i] {un} }}' "$u""#
        ),
        "crawl" => format!(
            r#"awk 'NR%4==1 {{ id=$1; sub(/^@/,"",id); print id {un}; fflush(); system("sleep 1") }}' "$u""#
        ),
        "late_oom" => r#"sh -c 'head -n 40 "$0" > /dev/null; kill -9 $$' "$u""#.to_string(),
        "abort" => format!(
            r#"awk 'NR%4==1 {{ id=$1; sub(/^@/,"",id); if (NR == 1) print id "\t0\tchr1_CT_converted\t1\t255\t6M\t*\t0\t0\tACGTAC\tFFFFFF"; else print id {un}; fflush(); system("sleep 1") }}' "$u""#
        ),
        // `-k 2`: a primary alignment plus a secondary runner-up per read.
        "k2" | "k2_partial" => format!(
            r#"awk 'NR%4==1 {{ c++; if (c <= {keep}) {{ id=$1; sub(/^@/,"",id); print id "\t0\tchr1_CT_converted\t1\t255\t6M\t*\t0\t0\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6"; print id "\t256\tchr1_CT_converted\t9\t255\t6M\t*\t0\t0\tACGTAC\tFFFFFF\tAS:i:-6\tMD:Z:6" }} }}' "$u""#,
            keep = if mode == "k2" { n } else { n / 2 }
        ),
        other => common_inner(other),
    }
}

/// The PE inner process for `mode`; `$m1`/`$m2` are the `-1`/`-2` inputs. `ok` reads
/// both mates in step and fails on a count mismatch, as Bowtie 2 does.
fn pe_inner(mode: &str, n: usize) -> String {
    let pair = r#"print id "/1\t77\t*\t0\t0\t*\t*\t0\t0\t*\tI"; print id "/2\t141\t*\t0\t0\t*\t*\t0\t0\t*\tI""#;
    let id = r#"id=$1; sub(/^@/,"",id); sub(/\/1\/1$/,"",id)"#;
    match mode {
        "ok" => format!(
            r#"awk -v m2="$m2" 'NR%4==1 {{ {id}; for (i = 0; i < 4; i++) if ((getline l < m2) <= 0) {{ print "fake: -2 is short" > "/dev/stderr"; bad = 1; exit 3 }}; {pair}; fflush() }} END {{ if (!bad && (getline l < m2) > 0) {{ print "fake: -2 is long" > "/dev/stderr"; exit 3 }} }}' "$m1""#
        ),
        "misnamed" => format!(r#"awk 'NR%4==1 {{ id = "nosuchread" NR; {pair} }}' "$m1""#),
        "partial" => format!(
            r#"awk -v m2="$m2" 'NR%4==1 {{ {id}; c++; if (c <= {half}) {{ {pair} }} }} END {{ while ((getline l < m2) > 0) {{}} }}' "$m1""#,
            half = n / 2
        ),
        "never_opens" => {
            format!(r#"awk 'BEGIN {{ for (j = 0; j < {n}; j++) {{ id = "r" j; {pair} }} }}'"#)
        }
        "slurp" => format!(
            r#"awk -v m2="$m2" 'NR%4==1 {{ {id}; ids[c++]=id }} END {{ while ((getline l < m2) > 0) {{}}; for (j = 0; j < c; j++) {{ id = ids[j]; {pair} }} }}' "$m1""#
        ),
        "crawl" => format!(
            r#"awk -v m2="$m2" 'NR%4==1 {{ {id}; for (i = 0; i < 4; i++) getline l < m2; {pair}; fflush(); system("sleep 1") }}' "$m1""#
        ),
        "late_oom" => r#"sh -c 'head -n 40 "$0" > /dev/null; head -n 40 "$1" > /dev/null; kill -9 $$' "$m1" "$m2""#.to_string(),
        "abort" => format!(
            r#"awk 'NR%4==1 {{ {id}; if (NR == 1) {{ print id "/1\t99\tchr1_CT_converted\t1\t255\t6M\t=\t1\t6\tACGTAC\tFFFFFF"; print id "/2\t147\tchr1_CT_converted\t1\t255\t6M\t=\t1\t-6\tACGTAC\tFFFFFF" }} else {{ {pair} }}; fflush(); system("sleep 1") }}' "$m1""#
        ),
        // `-k 2`: a primary pair plus a secondary runner-up pair (0x100 on both mates).
        "k2" | "k2_partial" => format!(
            r#"awk -v m2="$m2" 'NR%4==1 {{ {id}; c++; if (c <= {keep}) {{ print id "/1\t99\tchr1_CT_converted\t1\t255\t6M\t=\t1\t6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6"; print id "/2\t147\tchr1_CT_converted\t1\t255\t6M\t=\t1\t-6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6"; print id "/1\t355\tchr1_CT_converted\t9\t255\t6M\t=\t9\t6\tACGTAC\tFFFFFF\tAS:i:-6\tMD:Z:6"; print id "/2\t403\tchr1_CT_converted\t9\t255\t6M\t=\t9\t-6\tACGTAC\tFFFFFF\tAS:i:-6\tMD:Z:6" }} }} END {{ while ((getline l < m2) > 0) {{}} }}' "$m1""#,
            keep = if mode == "k2" { n } else { n / 2 }
        ),
        other => common_inner(other),
    }
}

fn common_inner(mode: &str) -> String {
    match mode {
        "fail" => "sh -c 'exit 1'".into(),
        "oom" => "sh -c 'kill -9 $$'".into(),
        other => panic!("unknown fake mode {other}"),
    }
}

/// The inner process for one pass of the fake, by layout.
fn inner(mode: &str, n: usize) -> (String, String) {
    if mode == "selfkill" {
        return ("kill -9 $$".to_string(), "kill -9 $$".to_string());
    }
    (se_inner(mode, n), pe_inner(mode, n))
}

/// A wrapper-like fake `bowtie2`: it runs `ct_mode` on C→T (and tagged) input and
/// `ga_mode` on G→A input, and logs `start <pass> <index> <pid>` and `end <pass> <rc>`.
fn make_fake_bowtie2(dir: &Path, ct_mode: &str, ga_mode: &str, n: usize, log: &Path) {
    let (ct_se, ct_pe) = inner(ct_mode, n);
    let (ga_se, ga_pe) = inner(ga_mode, n);
    let script = format!(
        r#"#!/bin/sh
case "$*" in *--version*) echo "fake-bowtie2 version 2.5.5"; exit 0;; esac
u=""; m1=""; m2=""; idx=""; prev=""
for a in "$@"; do
  [ "$prev" = "-U" ] && u="$a"
  [ "$prev" = "-1" ] && m1="$a"
  [ "$prev" = "-2" ] && m2="$a"
  [ "$prev" = "-x" ] && idx="$a"
  prev="$a"
done
case "$u$m1" in *_G_to_A*) pass=ga;; *) pass=ct;; esac
printf '@HD\tVN:1.0\n'
if [ -n "$u" ] && [ "$pass" = ga ]; then
  {ga_se} &
elif [ -n "$u" ]; then
  {ct_se} &
elif [ "$pass" = ga ]; then
  {ga_pe} &
else
  {ct_pe} &
fi
echo "start $pass $idx $!" >> "{log}"
wait $!
rc=$?
echo "end $pass $rc" >> "{log}"
if [ $rc -gt 128 ]; then
  printf '(ERR): bowtie2-align died with signal %d (KILL) \n' $((rc - 128)) >&2
  exit 1
elif [ $rc -ne 0 ]; then
  printf '(ERR): bowtie2-align exited with value %d\n' $rc >&2
fi
exit $rc
"#,
        log = log.display()
    );
    write_exec(&dir.join("bowtie2"), &script);
}

struct Outcome {
    code: i32,
    stderr: String,
    elapsed: Duration,
    temp_left: Vec<String>,
    streamed: bool,
    log: String,
    _dirs: Vec<TempDir>,
}

#[derive(Clone, Copy)]
enum Layout {
    Se,
    Pe,
}

struct Run<'a> {
    mode: &'a str,
    /// The G→A pass's mode, when it differs from `mode`.
    ga_mode: Option<&'a str>,
    layout: Layout,
    n: usize,
    extra: &'a [&'a str],
    /// Write the read file(s) as a `.gz` cut off halfway.
    gz_truncated: bool,
    /// Name the first read with the reserved single-pass tag.
    tag_collision: bool,
}

impl<'a> Run<'a> {
    fn new(mode: &'a str, layout: Layout, extra: &'a [&'a str]) -> Self {
        Run {
            mode,
            ga_mode: None,
            layout,
            n: 50,
            extra,
            gz_truncated: false,
            tag_collision: false,
        }
    }

    fn go(&self) -> Outcome {
        let genome = TempDir::new().unwrap();
        let bins = TempDir::new().unwrap();
        let work = TempDir::new().unwrap();
        let temp = TempDir::new().unwrap();
        make_genome(genome.path());
        let log = work.path().join("fake.log");
        let ga_mode = self.ga_mode.unwrap_or(self.mode);
        make_fake_bowtie2(bins.path(), self.mode, ga_mode, self.n, &log);

        let write = |name: &str| -> PathBuf {
            let mut fq = fastq(self.n, self.mode.starts_with("k2"));
            if self.tag_collision {
                fq = fq.replacen("@r0\n", "@r0__CT\n", 1);
            }
            if self.gz_truncated {
                use flate2::{Compression, write::GzEncoder};
                use std::io::Write;
                let mut enc = GzEncoder::new(Vec::new(), Compression::default());
                enc.write_all(fq.as_bytes()).unwrap();
                let gz = enc.finish().unwrap();
                let p = work.path().join(format!("{name}.fq.gz"));
                fs::write(&p, &gz[..gz.len() / 2]).unwrap();
                p
            } else {
                let p = work.path().join(format!("{name}.fq"));
                fs::write(&p, fq).unwrap();
                p
            }
        };

        let stderr_path = work.path().join("stderr.txt");
        let mut cmd = Command::new(bin());
        cmd.arg("--combined_index")
            .arg("--genome")
            .arg(genome.path())
            .arg("--path_to_bowtie2")
            .arg(bins.path())
            .args(self.extra)
            .arg("--temp_dir")
            .arg(temp.path())
            .arg("--output_dir")
            .arg(work.path());
        match self.layout {
            Layout::Se => {
                cmd.arg(write("reads"));
            }
            Layout::Pe => {
                cmd.arg("-1").arg(write("r1")).arg("-2").arg(write("r2"));
            }
        }
        let start = Instant::now();
        let mut child = cmd
            .process_group(0)
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(fs::File::create(&stderr_path).unwrap())
            .spawn()
            .unwrap();
        loop {
            if let Some(status) = child.try_wait().unwrap() {
                let temp_left = fs::read_dir(temp.path())
                    .unwrap()
                    .filter_map(|e| e.ok())
                    .map(|e| e.file_name().to_string_lossy().into_owned())
                    .collect();
                return Outcome {
                    code: status.code().expect("bismark itself exited normally"),
                    stderr: fs::read_to_string(&stderr_path).unwrap(),
                    elapsed: start.elapsed(),
                    temp_left,
                    streamed: streamed(self.extra),
                    log: fs::read_to_string(&log).unwrap_or_default(),
                    _dirs: vec![genome, bins, work, temp],
                };
            }
            if start.elapsed() > TIMEOUT {
                let _ = Command::new("kill")
                    .args(["-KILL", "--", &format!("-{}", child.id())])
                    .status();
                panic!("bismark did not finish within {TIMEOUT:?}");
            }
            std::thread::sleep(Duration::from_millis(50));
        }
    }
}

impl Outcome {
    fn ctx(&self) -> String {
        format!(
            "exit {}, {:?}\n{}\n-- fake log --\n{}",
            self.code, self.elapsed, self.stderr, self.log
        )
    }

    /// A streamed run leaves nothing in `--temp_dir`; a file run leaves no FIFO.
    fn assert_temp_clean(&self) {
        let left: Vec<&String> = if self.streamed {
            self.temp_left.iter().collect()
        } else {
            self.temp_left
                .iter()
                .filter(|n| n.contains(".fifo"))
                .collect()
        };
        assert!(
            left.is_empty(),
            "left in --temp_dir: {left:?}\n{}",
            self.ctx()
        );
    }

    /// Every inner aligner process the fake started has gone (or is a zombie).
    fn assert_children_gone(&self) {
        for pid in self.log.lines().filter_map(|l| {
            let w: Vec<&str> = l.split_whitespace().collect();
            (w.first() == Some(&"start"))
                .then(|| w.last().copied())
                .flatten()
        }) {
            let gone = (0..40).any(|_| {
                let out = Command::new("ps")
                    .args(["-o", "stat=", "-p", pid])
                    .output()
                    .expect("ps");
                let stat = String::from_utf8_lossy(&out.stdout);
                let stat = stat.trim();
                let done = stat.is_empty() || stat.starts_with('Z');
                if !done {
                    std::thread::sleep(Duration::from_millis(50));
                }
                done
            });
            assert!(gone, "aligner child {pid} outlived bismark\n{}", self.ctx());
        }
    }

    /// Every aligner instance was pointed at the combined index.
    fn assert_combined_index(&self) {
        for l in self.log.lines().filter(|l| l.starts_with("start")) {
            assert!(l.contains("BS_combined"), "{l}\n{}", self.ctx());
        }
    }

    fn assert_banners(&self) {
        if self.streamed {
            assert!(
                self.stderr.contains("Streaming") && self.stderr.contains("no temp file written"),
                "the run must stream\n{}",
                self.ctx()
            );
            assert!(
                self.stderr
                    .contains("converted reads: streamed to the aligner through FIFOs"),
                "{}",
                self.ctx()
            );
        } else {
            assert!(
                self.stderr.contains("Created") && self.stderr.contains("version of"),
                "the file arm must write its converted reads\n{}",
                self.ctx()
            );
        }
    }

    /// A run that succeeded, said how it ran, and left nothing behind.
    fn assert_success(&self) {
        assert_eq!(self.code, 0, "{}", self.ctx());
        self.assert_banners();
        self.assert_combined_index();
        self.assert_temp_clean();
        self.assert_children_gone();
    }

    /// A run that failed with `code` promptly and left no child or FIFO behind.
    fn assert_failure(&self, code: i32) {
        assert_eq!(self.code, code, "{}", self.ctx());
        assert!(self.elapsed < PROMPT, "{}", self.ctx());
        if self.streamed {
            assert!(self.stderr.contains("Streaming"), "{}", self.ctx());
        }
        self.assert_temp_clean();
        self.assert_children_gone();
    }
}

fn streamed(extra: &[&str]) -> bool {
    !extra.contains(&"--no_stream_converted")
}

fn assert_killed(o: &Outcome) {
    o.assert_failure(137);
    assert!(
        o.stderr.contains("error: Bowtie 2 was killed by signal 9"),
        "{}",
        o.ctx()
    );
}

/// The library and layout cells this file covers.
fn layouts() -> [(Layout, &'static [&'static str]); 4] {
    [
        (Layout::Se, &[]),
        (Layout::Se, &["--pbat"]),
        (Layout::Pe, &[]),
        (Layout::Pe, &["--pbat"]),
    ]
}

fn with_mode<'a>(library: &'a [&'a str], mode: &'a [&'a str]) -> Vec<&'a str> {
    library.iter().chain(mode).copied().collect()
}

/// Run `f` for every layout cell in both modes.
fn each_cell(mut f: impl FnMut(Layout, &[&str])) {
    for (layout, library) in layouts() {
        for mode in MODES {
            f(layout, &with_mode(library, mode));
        }
    }
}

#[test]
fn a_clean_run_streams_or_writes_files_as_asked() {
    each_cell(|layout, extra| Run::new("ok", layout, extra).go().assert_success());
}

#[test]
fn an_aligner_that_fails_before_reading_exits_1() {
    each_cell(|layout, extra| Run::new("fail", layout, extra).go().assert_failure(1));
}

#[test]
fn an_aligner_killed_by_signal_exits_137() {
    each_cell(|layout, extra| {
        for fake in ["oom", "selfkill", "late_oom"] {
            assert_killed(&Run::new(fake, layout, extra).go());
        }
    });
}

#[test]
fn misnamed_records_exit_1() {
    each_cell(|layout, extra| {
        let o = Run::new("misnamed", layout, extra).go();
        o.assert_failure(1);
        assert!(o.stderr.contains("stop matching"), "{}", o.ctx());
        if streamed(extra) {
            assert!(o.stderr.contains("--no_stream_converted"), "{}", o.ctx());
        }
    });
}

/// Only the streamed path counts what the aligner returns against what it was sent.
#[test]
fn an_aligner_that_returns_half_its_reads_fails_when_streamed() {
    for (layout, library) in layouts() {
        let o = Run::new("partial", layout, library).go();
        o.assert_failure(1);
        let unit = if matches!(layout, Layout::Pe) {
            "pairs"
        } else {
            "reads"
        };
        assert!(
            o.stderr.contains(&format!("returned 25 of 50 {unit}")),
            "{}",
            o.ctx()
        );
    }
}

#[test]
fn an_aligner_that_writes_without_opening_its_input_does_not_stall() {
    each_cell(|layout, extra| {
        let mut run = Run::new("never_opens", layout, extra);
        run.n = 4000; // well past a 64 KiB pipe buffer of records
        run.go().assert_success();
    });
}

#[test]
fn an_aligner_that_reads_everything_before_writing_does_not_stall() {
    each_cell(|layout, extra| {
        let mut run = Run::new("slurp", layout, extra);
        run.n = 40_000; // ~9 MB of FastQ, far past the channel and pipe slack
        run.go().assert_success();
    });
}

#[test]
fn a_merge_error_kills_the_live_aligner() {
    each_cell(|layout, extra| {
        let o = Run::new("abort", layout, extra).go();
        o.assert_failure(1);
        assert!(
            o.stderr.contains("Failed to extract alignment score"),
            "{}",
            o.ctx()
        );
    });
}

#[test]
fn a_truncated_gzip_input_fails_on_the_input() {
    each_cell(|layout, extra| {
        let mut run = Run::new("ok", layout, extra);
        run.n = 20_000;
        run.gz_truncated = true;
        let o = run.go();
        o.assert_failure(1);
        assert!(
            o.stderr
                .contains("error: I/O error: unexpected end of file"),
            "the error must be the input's\n{}",
            o.ctx()
        );
    });
}

#[test]
fn an_empty_input_succeeds() {
    each_cell(|layout, extra| {
        let mut run = Run::new("ok", layout, extra);
        run.n = 0;
        run.go().assert_success();
    });
}

/// Secondary records (`-k 2`) do not count towards what the aligner returned, so a
/// stream that drops half the reads still fails when every kept read has a runner-up.
#[test]
fn secondary_alignments_do_not_hide_a_short_stream() {
    for layout in [Layout::Se, Layout::Pe] {
        Run::new("k2", layout, &[]).go().assert_success();
        let short = Run::new("k2_partial", layout, &[]).go();
        short.assert_failure(1);
        let unit = if matches!(layout, Layout::Pe) {
            "pairs"
        } else {
            "reads"
        };
        assert!(
            short.stderr.contains(&format!("returned 25 of 50 {unit}")),
            "{}",
            short.ctx()
        );
    }
}

/// The non-directional combined models still write their converted reads as files.
#[test]
fn the_non_directional_models_still_use_files() {
    for model in [
        &["--non_directional"][..],
        &["--non_directional", "--combined_index_parallel"],
        &["--non_directional", "--combined_index_single_pass"],
    ] {
        for layout in [Layout::Se, Layout::Pe] {
            let o = Run::new("ok", layout, model).go();
            assert_eq!(o.code, 0, "{model:?} {}", o.ctx());
            assert!(
                o.stderr
                    .contains("converted reads: written to the temp dir as files")
                    && o.stderr.contains(
                        "non-directional combined-index models read the converted reads as files"
                    )
                    && o.stderr.contains("Created"),
                "{model:?}\n{}",
                o.ctx()
            );
            o.assert_combined_index();
        }
    }
}
