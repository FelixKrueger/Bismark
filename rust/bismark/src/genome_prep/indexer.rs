//! Step III: locate and run the external indexer (`bowtie2-build` /
//! `hisat2-build` / `minimap2 -d`) on the two converted references,
//! concurrently (mirroring Perl's `fork`).
//!
//! Discovery tier mirrors the extractor's subprocess discovery:
//! `BISMARK_BIN` (strict, no fallback) → `PATH` (via `which`) → `current_exe`'s
//! directory. When `--path_to_aligner` is given, the binary is taken as
//! exactly `{dir}/{binary}` with **no `which`-fallback** (validated early in
//! Step I).

use std::path::{Path, PathBuf};
use std::process::{Command, ExitStatus};

use crate::genome_prep::cli::Aligner;
use crate::genome_prep::error::GenomePrepError;

#[cfg(unix)]
fn is_executable_file(p: &Path) -> bool {
    use std::os::unix::fs::PermissionsExt;
    match std::fs::metadata(p) {
        Ok(m) => m.is_file() && (m.permissions().mode() & 0o111 != 0),
        Err(_) => false,
    }
}

#[cfg(not(unix))]
fn is_executable_file(p: &Path) -> bool {
    std::fs::metadata(p).map(|m| m.is_file()).unwrap_or(false)
}

/// Resolve an explicit `--path_to_aligner` directory to `{dir}/{binary}`,
/// validating it exists + is executable. **No `which`-fallback** — a wrong
/// explicit path must fail (mirrors Perl's `chdir`-validate in Step I).
pub fn resolve_explicit(dir: &Path, aligner: Aligner) -> Result<PathBuf, GenomePrepError> {
    let cand = dir.join(aligner.binary_name());
    if is_executable_file(&cand) {
        Ok(cand)
    } else {
        Err(GenomePrepError::IndexerNotFound {
            tool: aligner.binary_name().to_string(),
            searched: vec![cand],
        })
    }
}

/// Discover the indexer binary: `BISMARK_BIN` (strict) → `PATH` → `current_exe`
/// dir. Used when `--path_to_aligner` is not given.
pub fn discover(aligner: Aligner) -> Result<PathBuf, GenomePrepError> {
    let tool = aligner.binary_name();
    let mut searched: Vec<PathBuf> = Vec::new();

    // 1. BISMARK_BIN strict (empty = unset).
    if let Ok(bin_dir) = std::env::var("BISMARK_BIN")
        && !bin_dir.is_empty()
    {
        let cand = PathBuf::from(&bin_dir).join(tool);
        searched.push(cand.clone());
        if is_executable_file(&cand) {
            return Ok(cand);
        }
        return Err(GenomePrepError::IndexerNotFound {
            tool: tool.to_string(),
            searched,
        });
    }

    // 2. PATH via `which`.
    match which::which(tool) {
        Ok(p) => return Ok(p),
        Err(_) => searched.push(PathBuf::from(format!("$PATH/{tool}"))),
    }

    // 3. current_exe() parent.
    if let Ok(exe) = std::env::current_exe()
        && let Some(dir) = exe.parent()
    {
        let cand = dir.join(tool);
        searched.push(cand.clone());
        if is_executable_file(&cand) {
            return Ok(cand);
        }
    }

    Err(GenomePrepError::IndexerNotFound {
        tool: tool.to_string(),
        searched,
    })
}

/// Build the indexer `Command` for one conversion directory. Re-globs `*.fa` in
/// `dir` (sorted on file-name bytes), joins with commas, and constructs the
/// aligner-specific argv. Always emits the threads flag (N=1 default,
/// Perl-faithful). The command's working directory is `dir` (so output
/// `basename` and the relative `*.fa` names resolve there).
fn build_command(
    bin: &Path,
    aligner: Aligner,
    dir: &Path,
    basename: &str,
    threads: u32,
    large_index: bool,
) -> Result<Command, GenomePrepError> {
    let mut fa: Vec<String> = std::fs::read_dir(dir)?
        .filter_map(|e| e.ok())
        .filter_map(|e| {
            let s = e.file_name().to_string_lossy().into_owned();
            (s.ends_with(".fa")).then_some(s)
        })
        .collect();
    // Same case-insensitive ordering as the discovery glob (Perl File::Glob).
    fa.sort_by(|a, b| crate::genome_prep::discovery::fasta_name_cmp(a.as_bytes(), b.as_bytes()));
    let file_list = fa.join(",");

    let mut cmd = Command::new(bin);
    cmd.current_dir(dir);
    match aligner {
        Aligner::Minimap2 => {
            cmd.arg("-k")
                .arg("20")
                .arg("-t")
                .arg(threads.to_string())
                .arg("-d")
                .arg(format!("{basename}.mmi"))
                .arg(&file_list);
        }
        Aligner::BwaMem3 => unreachable!("bwa-mem3 indexes through genome_prep::bwamem3"),
        Aligner::Bowtie2 | Aligner::Hisat2 => {
            cmd.arg("--threads").arg(threads.to_string());
            if large_index {
                cmd.arg("--large-index");
            }
            cmd.arg("-f").arg(&file_list).arg(basename);
        }
    }
    Ok(cmd)
}

/// Run the indexer for a single conversion directory, producing `basename`
/// (`BS_CT` / `BS_GA` / `BS_combined`, or `.mmi` for minimap2).
pub fn run_one(
    bin: &Path,
    aligner: Aligner,
    dir: &Path,
    basename: &str,
    threads: u32,
    large_index: bool,
) -> Result<(), GenomePrepError> {
    let mut cmd = build_command(bin, aligner, dir, basename, threads, large_index)?;
    let status = cmd.status().map_err(|_| GenomePrepError::IndexerFailed {
        tool: aligner.binary_name().to_string(),
        dir: dir.to_path_buf(),
    })?;
    if status.success() {
        return Ok(());
    }
    let tool = aligner.binary_name().to_string();
    let dir = dir.to_path_buf();
    match killed_by(status.code(), exit_signal(&status), aligner) {
        Some((signal, via_wrapper_code)) => Err(GenomePrepError::IndexerKilled {
            tool,
            dir,
            signal,
            via_wrapper_code,
        }),
        None => Err(GenomePrepError::IndexerFailed { tool, dir }),
    }
}

/// The signal that ended a child, if it died of one.
pub(crate) fn exit_signal(status: &ExitStatus) -> Option<i32> {
    #[cfg(unix)]
    {
        use std::os::unix::process::ExitStatusExt;
        status.signal()
    }
    #[cfg(not(unix))]
    {
        let _ = status;
        None
    }
}

/// The signal that killed an indexer, with the `bowtie2-build` wrapper's exit code when the
/// signal was read from it.
pub(crate) fn killed_by(
    code: Option<i32>,
    signal: Option<i32>,
    aligner: Aligner,
) -> Option<(i32, Option<u8>)> {
    if let Some(sig) = signal.filter(|s| (1..=127).contains(s)) {
        return Some((sig, None));
    }
    // The bowtie2-build wrapper exits 256 - N when its binary dies of signal N; 255 is exit(-1).
    match (aligner, code) {
        (Aligner::Bowtie2, Some(c @ 225..=254)) => Some((256 - c, u8::try_from(c).ok())),
        _ => None,
    }
}

/// The error to return from builds that ran together: the first kill, else the first error.
/// Prints every other error not printed yet, so the caller's last line is the one returned.
pub(crate) fn pick_error<I>(results: I) -> Result<(), GenomePrepError>
where
    I: IntoIterator<Item = (Result<(), GenomePrepError>, bool)>,
{
    let errors: Vec<(GenomePrepError, bool)> = results
        .into_iter()
        .filter_map(|(r, printed)| r.err().map(|e| (e, printed)))
        .collect();
    let pick = errors
        .iter()
        .position(|(e, _)| matches!(e, GenomePrepError::IndexerKilled { .. }))
        .unwrap_or(0);
    let mut chosen = None;
    for (i, (e, printed)) in errors.into_iter().enumerate() {
        if i == pick {
            chosen = Some(e);
        } else if !printed {
            eprintln!("error: {e}");
        }
    }
    chosen.map_or(Ok(()), Err)
}

/// Run the CT and GA index builds **concurrently** (CT on a spawned thread, GA
/// on the calling thread — mirrors Perl's `fork`). Joins both; returns a kill
/// before a plain failure, CT before GA, and prints the other error.
pub fn run_both(
    bin: &Path,
    aligner: Aligner,
    ct_dir: &Path,
    ga_dir: &Path,
    threads: u32,
    large_index: bool,
) -> Result<(), GenomePrepError> {
    let bin_ct = bin.to_path_buf();
    let ct_dir_owned = ct_dir.to_path_buf();
    let handle = std::thread::spawn(move || {
        run_one(
            &bin_ct,
            aligner,
            &ct_dir_owned,
            "BS_CT",
            threads,
            large_index,
        )
    });

    let ga_res = run_one(bin, aligner, ga_dir, "BS_GA", threads, large_index);

    let ct_res = handle.join().unwrap_or_else(|_| {
        Err(GenomePrepError::IndexerFailed {
            tool: aligner.binary_name().to_string(),
            dir: ct_dir.to_path_buf(),
        })
    });

    pick_error([(ct_res, false), (ga_res, false)])
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use tempfile::tempdir;

    #[test]
    fn bowtie2_command_has_threads_and_file_list() {
        let d = tempdir().unwrap();
        fs::write(d.path().join("genome_mfa.CT_conversion.fa"), b">x\nACGT\n").unwrap();
        let cmd = build_command(
            Path::new("bowtie2-build"),
            Aligner::Bowtie2,
            d.path(),
            "BS_CT",
            1,
            false,
        )
        .unwrap();
        let args: Vec<String> = cmd
            .get_args()
            .map(|a| a.to_string_lossy().into_owned())
            .collect();
        // Always emits --threads (N=1 default, Perl-faithful).
        assert_eq!(
            args,
            vec![
                "--threads".to_string(),
                "1".to_string(),
                "-f".to_string(),
                "genome_mfa.CT_conversion.fa".to_string(),
                "BS_CT".to_string()
            ]
        );
    }

    #[test]
    fn bowtie2_large_index_flag() {
        let d = tempdir().unwrap();
        fs::write(d.path().join("x.fa"), b">x\nACGT\n").unwrap();
        let cmd = build_command(
            Path::new("bowtie2-build"),
            Aligner::Bowtie2,
            d.path(),
            "BS_CT",
            4,
            true,
        )
        .unwrap();
        let args: Vec<String> = cmd
            .get_args()
            .map(|a| a.to_string_lossy().into_owned())
            .collect();
        assert!(args.contains(&"--large-index".to_string()));
        assert_eq!(args[0], "--threads");
        assert_eq!(args[1], "4");
    }

    #[test]
    fn minimap2_command_uses_k20_and_mmi() {
        let d = tempdir().unwrap();
        fs::write(d.path().join("genome_mfa.CT_conversion.fa"), b">x\nACGT\n").unwrap();
        let cmd = build_command(
            Path::new("minimap2"),
            Aligner::Minimap2,
            d.path(),
            "BS_CT",
            3,
            false,
        )
        .unwrap();
        let args: Vec<String> = cmd
            .get_args()
            .map(|a| a.to_string_lossy().into_owned())
            .collect();
        assert_eq!(
            args,
            vec![
                "-k".to_string(),
                "20".to_string(),
                "-t".to_string(),
                "3".to_string(),
                "-d".to_string(),
                "BS_CT.mmi".to_string(),
                "genome_mfa.CT_conversion.fa".to_string(),
            ]
        );
    }

    #[test]
    fn killed_by_reads_a_signal_or_the_bowtie2_wrapper_code() {
        for a in [Aligner::Bowtie2, Aligner::Hisat2, Aligner::Minimap2] {
            assert_eq!(killed_by(None, Some(9), a), Some((9, None)), "{a:?}");
            assert_eq!(killed_by(None, None, a), None, "{a:?}");
        }
        let bt2 = |c| killed_by(Some(c), None, Aligner::Bowtie2);
        assert_eq!(bt2(247), Some((9, Some(247))));
        assert_eq!(bt2(241), Some((15, Some(241))));
        assert_eq!(bt2(225), Some((31, Some(225))));
        assert_eq!(bt2(254), Some((2, Some(254))));
        for c in [255, 224, 1, 0] {
            assert_eq!(bt2(c), None, "code {c}");
        }
        for a in [Aligner::Hisat2, Aligner::Minimap2] {
            assert_eq!(killed_by(Some(247), None, a), None, "{a:?}");
        }
    }

    #[test]
    fn resolve_explicit_missing_errors() {
        let d = tempdir().unwrap();
        let r = resolve_explicit(d.path(), Aligner::Bowtie2);
        assert!(matches!(r, Err(GenomePrepError::IndexerNotFound { .. })));
    }
}
