//! Integration tests for `bismark_genome_preparation_rs`.
//!
//! - Binary end-to-end with a **fake indexer** (`BISMARK_BIN`) so the run
//!   completes without a real `bowtie2-build` installed; asserts the converted
//!   CT/GA FASTA bytes.
//! - **Perl oracle**: runs the actual `bismark_genome_preparation` and the Rust
//!   binary on the same input and diffs the converted FASTA byte-for-byte.
//!   Auto-skips if `perl` is unavailable.

use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;
use predicates::prelude::PredicateBooleanExt;

/// Create a temp directory containing a fake `bowtie2-build` that exits 0,
/// so Step III "succeeds" without a real indexer. Returns the bin dir.
fn fake_indexer_dir(parent: &Path) -> PathBuf {
    let bin = parent.join("fakebin");
    fs::create_dir_all(&bin).unwrap();
    let script = bin.join("bowtie2-build");
    fs::write(&script, b"#!/bin/sh\nexit 0\n").unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(&script, fs::Permissions::from_mode(0o755)).unwrap();
    }
    bin
}

/// Path to the in-repo Perl `bismark_genome_preparation` (repo-root `legacy_perl/`,
/// two levels up from the crate manifest).
fn perl_script() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../legacy_perl/bismark_genome_preparation")
        .canonicalize()
        .unwrap()
}

fn have_perl() -> bool {
    std::process::Command::new("perl")
        .arg("-e")
        .arg("1")
        .status()
        .map(|s| s.success())
        .unwrap_or(false)
}

/// CI sets `BISMARK_REQUIRE_PERL=1` so a "missing tool" turns the silent skip
/// into a hard failure — the point of issue #796. `== "1"` (not `is_some`) so an
/// accidental empty export doesn't trip local dev.
fn require_perl() -> bool {
    std::env::var("BISMARK_REQUIRE_PERL").as_deref() == Ok("1")
}

/// Skip the oracle (local dev without Perl/tools) or panic (CI, where a missing
/// tool means the byte-identity check would silently not run — see #796).
fn skip_or_panic(reason: &str) {
    if require_perl() {
        panic!("BISMARK_REQUIRE_PERL=1 but {reason}");
    }
    eprintln!("skipping: {reason}");
}

#[test]
fn binary_end_to_end_mfa_bytes() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = tmp.path().join("genome");
    fs::create_dir_all(&genome).unwrap();
    // lowercase + ambiguity + a second record + final-no-newline.
    fs::write(
        genome.join("g.fa"),
        b">chr1 a description\nACGTacgtNRYK\nACGT\n>chr2\nGGGCCCttt",
    )
    .unwrap();
    let bin = fake_indexer_dir(tmp.path());

    Command::cargo_bin("bismark_genome_preparation")
        .unwrap()
        .env("BISMARK_BIN", &bin)
        .arg(&genome)
        .assert()
        .success();

    let ct = fs::read(genome.join("Bisulfite_Genome/CT_conversion/genome_mfa.CT_conversion.fa"))
        .unwrap();
    // chr1: ACGTacgtNRYK → uc ACGTACGTNRYK → ambiguity R,Y,K→N → ACGTACGTNNNN → C→T → ATGTATGTNNNN
    // chr2 (no trailing newline): GGGCCCttt → GGGCCCTTT → C→T → GGGTTTTTT
    assert_eq!(
        ct,
        b">chr1_CT_converted\nATGTATGTNNNN\nATGT\n>chr2_CT_converted\nGGGTTTTTT".to_vec()
    );

    let ga = fs::read(genome.join("Bisulfite_Genome/GA_conversion/genome_mfa.GA_conversion.fa"))
        .unwrap();
    // chr1: ACGTACGTNNNN → G→A → ACATACATNNNN ; chr2: GGGCCCTTT → AAACCCTTT
    assert_eq!(
        ga,
        b">chr1_GA_converted\nACATACATNNNN\nACAT\n>chr2_GA_converted\nAAACCCTTT".to_vec()
    );
}

#[test]
fn binary_combined_genome_is_ct_concat_ga() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = tmp.path().join("genome");
    fs::create_dir_all(&genome).unwrap();
    fs::write(genome.join("a.fa"), b">chr1\nACGT\n").unwrap();
    fs::write(genome.join("b.fa"), b">chr2\nGGCC\n").unwrap();
    let bin = fake_indexer_dir(tmp.path());

    Command::cargo_bin("bismark_genome_preparation")
        .unwrap()
        .env("BISMARK_BIN", &bin)
        .arg("--combined_genome")
        .arg(&genome)
        .assert()
        .success();

    let bg = genome.join("Bisulfite_Genome");
    let mut expected = fs::read(bg.join("CT_conversion/genome_mfa.CT_conversion.fa")).unwrap();
    expected.extend(fs::read(bg.join("GA_conversion/genome_mfa.GA_conversion.fa")).unwrap());
    let combined = fs::read(bg.join("Combined/genome_mfa.combined.fa")).unwrap();
    assert_eq!(combined, expected);
}

#[test]
fn binary_genomic_composition_freq_table_bytes() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = tmp.path().join("genome");
    fs::create_dir_all(&genome).unwrap();
    fs::write(genome.join("g.fa"), b">chr1\nACGT\n").unwrap();
    let bin = fake_indexer_dir(tmp.path());

    Command::cargo_bin("bismark_genome_preparation")
        .unwrap()
        .env("BISMARK_BIN", &bin)
        .arg("--genomic_composition")
        .arg(&genome)
        .assert()
        .success();

    // "ACGT" → mono A,C,G,T=1; di AC,CG,GT=1; byte-lexical (mono before its di).
    let freq = fs::read(genome.join("genomic_nucleotide_frequencies.txt")).unwrap();
    assert_eq!(
        freq,
        b"A\t1\nAC\t1\nC\t1\nCG\t1\nG\t1\nGT\t1\nT\t1\n".to_vec()
    );
}

/// Without `--genomic_composition`, the frequency table is NOT produced.
#[test]
fn binary_no_genomic_composition_flag_writes_no_table() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = tmp.path().join("genome");
    fs::create_dir_all(&genome).unwrap();
    fs::write(genome.join("g.fa"), b">chr1\nACGT\n").unwrap();
    let bin = fake_indexer_dir(tmp.path());

    Command::cargo_bin("bismark_genome_preparation")
        .unwrap()
        .env("BISMARK_BIN", &bin)
        .arg(&genome)
        .assert()
        .success();

    assert!(
        !genome.join("genomic_nucleotide_frequencies.txt").exists(),
        "freq table must not exist without --genomic_composition"
    );
}

#[test]
fn binary_no_fasta_dir_errors() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = tmp.path().join("empty_genome");
    fs::create_dir_all(&genome).unwrap();
    let bin = fake_indexer_dir(tmp.path());
    Command::cargo_bin("bismark_genome_preparation")
        .unwrap()
        .env("BISMARK_BIN", &bin)
        .arg(&genome)
        .assert()
        .failure();
}

#[test]
fn no_args_shows_help() {
    // No genome folder is never a valid run, so a bare invocation renders the
    // tool's help (exit 2) via `cli::help_if_no_args` instead of a terse error.
    Command::cargo_bin("bismark_genome_preparation")
        .unwrap()
        .assert()
        .code(2)
        .stderr(predicates::str::contains(
            "Prepare bisulfite-converted genome references",
        ));
}

/// Run the Perl script and the Rust binary on copies of the same genome and
/// assert the converted CT + GA FASTA are byte-identical. Auto-skips if `perl`
/// is unavailable. Uses a fake `bowtie2-build` on PATH so both complete Step III.
#[test]
fn perl_vs_rust_byte_identical_mfa() {
    if !have_perl() {
        skip_or_panic("perl_vs_rust_byte_identical_mfa: perl not available");
        return;
    }
    let perl = perl_script();
    let tmp = tempfile::tempdir().unwrap();
    let bin = fake_indexer_dir(tmp.path());

    // A representative genome exercising: dropped header description, lowercase,
    // IUPAC ambiguity, multi-record, multi-file glob order, final-no-newline.
    let make_genome = |dir: &Path| {
        fs::create_dir_all(dir).unwrap();
        fs::write(
            dir.join("chr1.fa"),
            b">chr1 Homo sapiens chromosome 1\nACGTacgtNRYKMSWB\nTTTTCCCCGGGGAAAA\n",
        )
        .unwrap();
        fs::write(dir.join("chr10.fa"), b">chr10\nGGGCCCttt").unwrap();
        fs::write(dir.join("chr2.fa"), b">chr2\nacgtACGT\n").unwrap();
    };

    let perl_dir = tmp.path().join("perl_genome");
    let rust_dir = tmp.path().join("rust_genome");
    make_genome(&perl_dir);
    make_genome(&rust_dir);

    // Perl: bowtie2-build found via PATH (prepend the fake bin dir).
    let path_env = format!(
        "{}:{}",
        bin.display(),
        std::env::var("PATH").unwrap_or_default()
    );
    let perl_status = std::process::Command::new("perl")
        .arg(&perl)
        .arg(&perl_dir)
        .env("PATH", &path_env)
        .status()
        .expect("failed to run perl");
    assert!(perl_status.success(), "perl genome prep failed");

    // Rust: fake indexer via BISMARK_BIN.
    Command::cargo_bin("bismark_genome_preparation")
        .unwrap()
        .env("BISMARK_BIN", &bin)
        .arg(&rust_dir)
        .assert()
        .success();

    for sub in [
        "Bisulfite_Genome/CT_conversion/genome_mfa.CT_conversion.fa",
        "Bisulfite_Genome/GA_conversion/genome_mfa.GA_conversion.fa",
    ] {
        let p = fs::read(perl_dir.join(sub)).unwrap();
        let r = fs::read(rust_dir.join(sub)).unwrap();
        assert_eq!(
            p,
            r,
            "byte mismatch vs Perl in {sub}\nperl={:?}\nrust={:?}",
            String::from_utf8_lossy(&p),
            String::from_utf8_lossy(&r)
        );
    }
}

/// Same oracle but in `--single_fasta` mode: compare each per-chromosome file.
#[test]
fn perl_vs_rust_byte_identical_single_fasta() {
    if !have_perl() {
        skip_or_panic("perl_vs_rust_byte_identical_single_fasta: perl not available");
        return;
    }
    let perl = perl_script();
    let tmp = tempfile::tempdir().unwrap();
    let bin = fake_indexer_dir(tmp.path());

    let make_genome = |dir: &Path| {
        fs::create_dir_all(dir).unwrap();
        fs::write(dir.join("chr1.fa"), b">chr1 desc\nACGTacgtNRYK\nGATTACA\n").unwrap();
        fs::write(dir.join("chr2.fa"), b">chr2\nTTTTGGGGCCCCAAAA").unwrap();
    };
    let perl_dir = tmp.path().join("perl_genome");
    let rust_dir = tmp.path().join("rust_genome");
    make_genome(&perl_dir);
    make_genome(&rust_dir);

    let path_env = format!(
        "{}:{}",
        bin.display(),
        std::env::var("PATH").unwrap_or_default()
    );
    let perl_status = std::process::Command::new("perl")
        .arg(&perl)
        .arg("--single_fasta")
        .arg(&perl_dir)
        .env("PATH", &path_env)
        .status()
        .expect("failed to run perl");
    assert!(perl_status.success(), "perl genome prep failed");

    Command::cargo_bin("bismark_genome_preparation")
        .unwrap()
        .env("BISMARK_BIN", &bin)
        .arg("--single_fasta")
        .arg(&rust_dir)
        .assert()
        .success();

    for sub in [
        "Bisulfite_Genome/CT_conversion/chr1.CT_conversion.fa",
        "Bisulfite_Genome/CT_conversion/chr2.CT_conversion.fa",
        "Bisulfite_Genome/GA_conversion/chr1.GA_conversion.fa",
        "Bisulfite_Genome/GA_conversion/chr2.GA_conversion.fa",
    ] {
        let p = fs::read(perl_dir.join(sub)).unwrap();
        let r = fs::read(rust_dir.join(sub)).unwrap();
        assert_eq!(p, r, "byte mismatch vs Perl in {sub}");
    }
}

fn have_cmd(cmd: &str) -> bool {
    std::process::Command::new(cmd)
        .arg("--version")
        .output()
        .map(|o| o.status.success())
        .unwrap_or(false)
}

/// `--path_to_aligner` is validated in Step I, BEFORE any conversion. A bad
/// path must fail and leave NO converted FASTA on disk (code-review / plan
/// item A4).
#[test]
fn bad_path_to_aligner_fails_before_conversion() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = tmp.path().join("genome");
    fs::create_dir_all(&genome).unwrap();
    fs::write(genome.join("g.fa"), b">chr1\nACGT\n").unwrap();
    let badpath = tmp.path().join("no_such_aligner_dir");

    Command::cargo_bin("bismark_genome_preparation")
        .unwrap()
        .arg("--path_to_aligner")
        .arg(&badpath)
        .arg(&genome)
        .assert()
        .failure();

    // Validated before Step II → no converted output written.
    assert!(
        !genome
            .join("Bisulfite_Genome/CT_conversion/genome_mfa.CT_conversion.fa")
            .exists(),
        "conversion output must not exist when --path_to_aligner is bad"
    );
}

/// Helper: run Perl + Rust on copies of the same genome (created by `setup`),
/// with the given extra args, and assert each `rel` output file is byte-equal.
/// Auto-skips if `perl` is absent.
fn oracle_compare(setup: impl Fn(&Path), extra_args: &[&str], rel_files: &[&str]) {
    if !have_perl() {
        skip_or_panic("oracle test: perl not available");
        return;
    }
    let perl = perl_script();
    let tmp = tempfile::tempdir().unwrap();
    let bin = fake_indexer_dir(tmp.path());
    let perl_dir = tmp.path().join("perl_genome");
    let rust_dir = tmp.path().join("rust_genome");
    setup(&perl_dir);
    setup(&rust_dir);

    let path_env = format!(
        "{}:{}",
        bin.display(),
        std::env::var("PATH").unwrap_or_default()
    );
    let mut pcmd = std::process::Command::new("perl");
    pcmd.arg(&perl);
    for a in extra_args {
        pcmd.arg(a);
    }
    pcmd.arg(&perl_dir).env("PATH", &path_env);
    assert!(pcmd.status().expect("run perl").success(), "perl failed");

    let mut rcmd = Command::cargo_bin("bismark_genome_preparation").unwrap();
    rcmd.env("BISMARK_BIN", &bin);
    for a in extra_args {
        rcmd.arg(a);
    }
    rcmd.arg(&rust_dir).assert().success();

    for rel in rel_files {
        let p = fs::read(perl_dir.join(rel)).unwrap();
        let r = fs::read(rust_dir.join(rel)).unwrap();
        assert_eq!(
            p,
            r,
            "byte mismatch vs Perl in {rel}\nperl={:?}\nrust={:?}",
            String::from_utf8_lossy(&p),
            String::from_utf8_lossy(&r)
        );
    }
}

/// Edge inputs in one run: CRLF record, zero-sequence record (header-at-EOF and
/// header→header), final-no-newline, CR-only file, lowercase + ambiguity.
#[test]
fn perl_vs_rust_edge_inputs_mfa() {
    oracle_compare(
        |dir| {
            fs::create_dir_all(dir).unwrap();
            // CRLF + lowercase + ambiguity codes (R,Y,K → N).
            fs::write(dir.join("a.fa"), b">chr1 desc\r\nACGTacgtNRYK\r\nTTTT\r\n").unwrap();
            // zero-sequence record (header at EOF).
            fs::write(dir.join("b.fa"), b">chrB\n").unwrap();
            // header→header (chrC empty) then final-no-newline (chrD).
            fs::write(dir.join("c.fa"), b">chrC\n>chrD\nGGGCCC").unwrap();
            // CR-only file (read as a single header line by both).
            fs::write(dir.join("d.fa"), b">chrE\rACGTACGT\r").unwrap();
        },
        &[],
        &[
            "Bisulfite_Genome/CT_conversion/genome_mfa.CT_conversion.fa",
            "Bisulfite_Genome/GA_conversion/genome_mfa.GA_conversion.fa",
        ],
    );
}

/// Mixed-case glob order vs real Perl. Perl `<*.fa>` (bundled `File::Glob`
/// csh_glob) case-folds on **both** Linux and macOS — confirmed on Linux CI:
/// `{chr1, Chr10, CHR2, Scaffold_a, scaffold_b}` → Perl folded order. Rust's
/// case-insensitive `fasta_name_cmp` matches on both platforms, so this runs
/// everywhere (it is the authoritative pin for the glob-order contract).
#[test]
fn perl_vs_rust_mixed_case_glob_order() {
    oracle_compare(
        |dir| {
            fs::create_dir_all(dir).unwrap();
            fs::write(dir.join("chr1.fa"), b">s_chr1\nAAAA\n").unwrap();
            fs::write(dir.join("Chr10.fa"), b">s_chr10\nCCCC\n").unwrap();
            fs::write(dir.join("CHR2.fa"), b">s_chr2\nGGGG\n").unwrap();
            fs::write(dir.join("Scaffold_a.fa"), b">s_sa\nTTTT\n").unwrap();
            fs::write(dir.join("scaffold_b.fa"), b">s_sb\nACGT\n").unwrap();
        },
        &[],
        &["Bisulfite_Genome/CT_conversion/genome_mfa.CT_conversion.fa"],
    );
}

/// `--slam` stops before writing anything; `--help` doesn't list it.
#[test]
fn prepare_slam_is_rejected() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = tmp.path().join("genome");
    fs::create_dir_all(&genome).unwrap();
    fs::write(genome.join("g.fa"), b">chr1\nACGT\n").unwrap();
    let bin = fake_indexer_dir(tmp.path());
    let want = bismark::genome_prep::cli::SLAM_REMOVED;
    for extra in [&[][..], &["--bwamem3"][..]] {
        Command::cargo_bin("bismark_genome_preparation")
            .unwrap()
            .env("BISMARK_BIN", &bin)
            .arg("--slam")
            .args(extra)
            .arg(&genome)
            .assert()
            .failure()
            .stderr(predicates::str::contains(want));
    }
    assert!(!genome.join("Bisulfite_Genome").exists());
    assert!(!genome.join("Bwamem3_Index").exists());
    Command::cargo_bin("bismark_genome_preparation")
        .unwrap()
        .arg("--help")
        .assert()
        .success()
        .stdout(predicates::str::contains("--slam").not());
}

#[test]
fn prepare_minimap2_combined_genome_is_rejected() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = tmp.path().join("genome");
    fs::create_dir_all(&genome).unwrap();
    fs::write(genome.join("g.fa"), b">chr1\nACGT\n").unwrap();
    let bin = tmp.path().join("fakebin");
    fs::create_dir_all(&bin).unwrap();
    let script = bin.join("minimap2");
    fs::write(&script, b"#!/bin/sh\nexit 0\n").unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(&script, fs::Permissions::from_mode(0o755)).unwrap();
    }

    for (exe, sub) in [
        ("bismark", &["prepare"][..]),
        ("bismark_genome_preparation", &[][..]),
    ] {
        for mm2 in ["--minimap2", "--mm2"] {
            Command::cargo_bin(exe)
                .unwrap()
                .env("BISMARK_BIN", &bin)
                .args(sub)
                .args([mm2, "--combined_genome", "--genomic_composition"])
                .arg(&genome)
                .assert()
                .code(1)
                .stderr(
                    predicates::str::contains("minimap2 mode")
                        .and(predicates::str::contains("--combined_genome"))
                        .and(predicates::str::contains("--combined_index")),
                );
            assert!(!genome.join("Bisulfite_Genome").exists(), "{exe} {mm2}");
            assert!(
                !genome.join("genomic_nucleotide_frequencies.txt").exists(),
                "{exe} {mm2}"
            );
        }
    }

    // The fake indexer works without --combined_genome.
    Command::cargo_bin("bismark")
        .unwrap()
        .env("BISMARK_BIN", &bin)
        .args(["prepare", "--minimap2"])
        .arg(&genome)
        .assert()
        .success();
    assert!(
        genome
            .join("Bisulfite_Genome/CT_conversion/genome_mfa.CT_conversion.fa")
            .is_file()
    );
}

/// `--genomic_composition`: the mono/di-nucleotide frequency table vs real
/// Perl. Exercises lowercase (`uc`), IUPAC ambiguity codes (**counted**, NOT
/// mapped to `N` — unlike the conversion path), `N`-skipping, di across line
/// boundaries (within `chr1`), multi-record + multi-file (no di across
/// chromosomes/files), and a final line without a trailing newline.
///
/// `chr4.fa` additionally pins the `s/\r//`-first-only path and the high-byte
/// (`uc` vs `to_ascii_uppercase`) tail against **live Perl**: a CRLF header, a
/// double-`\r` line (first `\r` removed, second survives + counted), a stray
/// high byte (`0xc3 0xa9`, UTF-8 `é`, counted as its own keys), and a lowercase
/// `n` (uppercased to `N`, then skipped). Since `oracle_compare` diffs Perl's
/// output against Rust's, no hand-computed expectation is needed. The table
/// lands in the genome folder root, not `Bisulfite_Genome/`.
#[test]
fn perl_vs_rust_genomic_composition() {
    oracle_compare(
        |dir| {
            fs::create_dir_all(dir).unwrap();
            fs::write(
                dir.join("chr1.fa"),
                b">chr1 desc\nACGTacgtNRYK\nTTTTCCCCGGGG\n>chr2\nGATTACA\n",
            )
            .unwrap();
            fs::write(dir.join("chr3.fa"), b">chr3\nGGGCCCttt").unwrap();
            fs::write(
                dir.join("chr4.fa"),
                b">chr4\r\nAC\r\rGT\r\nGG\xc3\xa9CCnnTT\r\n",
            )
            .unwrap();
        },
        &["--genomic_composition"],
        &["genomic_nucleotide_frequencies.txt"],
    );
}

/// gzipped `.fa.gz` input (Perl `gunzip -c` vs Rust `MultiGzDecoder`).
#[test]
fn perl_vs_rust_gzip_input() {
    if !have_perl() || !have_cmd("gzip") {
        skip_or_panic("perl_vs_rust_gzip_input: perl or gzip not available");
        return;
    }
    oracle_compare(
        |dir| {
            fs::create_dir_all(dir).unwrap();
            let plain = dir.join("g.fa");
            fs::write(&plain, b">chr1 desc\nACGTacgtNRYK\nTTTTCCCC\n").unwrap();
            // gzip in place → g.fa.gz (removes g.fa), so only the .fa.gz group matches.
            let ok = std::process::Command::new("gzip")
                .arg(&plain)
                .status()
                .map(|s| s.success())
                .unwrap_or(false);
            assert!(ok, "gzip failed");
        },
        &[],
        &[
            "Bisulfite_Genome/CT_conversion/genome_mfa.CT_conversion.fa",
            "Bisulfite_Genome/GA_conversion/genome_mfa.GA_conversion.fa",
        ],
    );
}

/// Perl-oracle for the **`bismark prepare` multicall subcommand** (Phase 3): same
/// byte-identity contract as `perl_vs_rust_byte_identical_mfa`, but the Rust side is
/// driven via `bismark prepare` instead of the classic `bismark_genome_preparation`
/// binary — proving the subcommand path is byte-identical to Perl (and thus to the
/// classic name). Auto-skips if `perl` is unavailable.
#[test]
fn perl_vs_rust_prepare_subcommand() {
    if !have_perl() {
        skip_or_panic("perl_vs_rust_prepare_subcommand: perl not available");
        return;
    }
    let perl = perl_script();
    let tmp = tempfile::tempdir().unwrap();
    let bin = fake_indexer_dir(tmp.path());

    let make_genome = |dir: &Path| {
        fs::create_dir_all(dir).unwrap();
        fs::write(
            dir.join("chr1.fa"),
            b">chr1 Homo sapiens chromosome 1\nACGTacgtNRYKMSWB\nTTTTCCCCGGGGAAAA\n",
        )
        .unwrap();
        fs::write(dir.join("chr10.fa"), b">chr10\nGGGCCCttt").unwrap();
        fs::write(dir.join("chr2.fa"), b">chr2\nacgtACGT\n").unwrap();
    };

    let perl_dir = tmp.path().join("perl_genome");
    let rust_dir = tmp.path().join("rust_genome");
    make_genome(&perl_dir);
    make_genome(&rust_dir);

    let path_env = format!(
        "{}:{}",
        bin.display(),
        std::env::var("PATH").unwrap_or_default()
    );
    let perl_status = std::process::Command::new("perl")
        .arg(&perl)
        .arg(&perl_dir)
        .env("PATH", &path_env)
        .status()
        .expect("failed to run perl");
    assert!(perl_status.success(), "perl genome prep failed");

    // Rust via the `bismark prepare` multicall subcommand.
    Command::cargo_bin("bismark")
        .unwrap()
        .env("BISMARK_BIN", &bin)
        .arg("prepare")
        .arg(&rust_dir)
        .assert()
        .success();

    for sub in [
        "Bisulfite_Genome/CT_conversion/genome_mfa.CT_conversion.fa",
        "Bisulfite_Genome/GA_conversion/genome_mfa.GA_conversion.fa",
    ] {
        let p = fs::read(perl_dir.join(sub)).unwrap();
        let r = fs::read(rust_dir.join(sub)).unwrap();
        assert_eq!(p, r, "byte mismatch vs Perl in {sub} (bismark prepare)");
    }
}

// ── --combined_genome: the three indexers run at once ──

/// A fake indexer `tool` that logs argv to `argv.log` in its cwd and obeys the per-dir
/// `FAKE_*` variables below; `version` exits 0 at once.
fn fake_logging_indexer_dir(parent: &Path, tool: &str) -> PathBuf {
    let bin = parent.join("fakebin_logging");
    fs::create_dir_all(&bin).unwrap();
    let script = bin.join(tool);
    write_exec(
        &script,
        r#"#!/bin/sh
[ "$1" = version ] && exit 0
echo "$*" >> argv.log
d=$(basename "$(pwd -P)")
case " $FAKE_SLOW_DIRS " in
  *" $d "*) sleep 2 ;;
esac
case " $FAKE_KILL_DIRS " in
  *" $d "*) kill -9 $$ ;;
esac
case " $FAKE_FAIL_DIRS " in
  *" $d "*) exit "${FAKE_EXIT_CODE:-1}" ;;
esac
if [ -n "$FAKE_RENDEZVOUS" ]; then
  : > started
  i=0
  while [ ! -e ../CT_conversion/started ] || [ ! -e ../GA_conversion/started ] || [ ! -e ../Combined/started ]; do
    i=$((i + 1))
    [ "$i" -gt 600 ] && exit 1
    sleep 0.1
  done
fi
sleep "${FAKE_SLEEP:-0}"
: > done
echo "fake $d done" >&2
"#,
    );
    bin
}

/// Write an executable script; retry its first exec while another test's fork holds it open.
fn write_exec(path: &Path, content: &str) {
    fs::write(path, content).unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(path, fs::Permissions::from_mode(0o755)).unwrap();
        for _ in 0..100 {
            match std::process::Command::new(path).arg("version").output() {
                Err(e) if e.kind() == std::io::ErrorKind::ExecutableFileBusy => {
                    std::thread::sleep(std::time::Duration::from_millis(10));
                }
                _ => break,
            }
        }
    }
}

/// A two-chromosome genome folder under `parent`.
fn small_genome(parent: &Path) -> PathBuf {
    let genome = parent.join("genome");
    fs::create_dir_all(&genome).unwrap();
    fs::write(genome.join("g.fa"), b">chr1\nACGTACGT\n>chr2\nGGCCTTAA\n").unwrap();
    genome
}

/// One indexer call parsed from `argv.log`: (thread count, index basename).
fn logged_call(dir: &Path) -> (u32, String) {
    let log = fs::read_to_string(dir.join("argv.log"))
        .unwrap_or_else(|e| panic!("no argv.log in {}: {e}", dir.display()));
    let lines: Vec<&str> = log.lines().collect();
    assert_eq!(
        lines.len(),
        1,
        "expected one call in {}: {log:?}",
        dir.display()
    );
    let toks: Vec<&str> = lines[0].split_whitespace().collect();
    let after = |flag: &str| {
        let i = toks.iter().position(|t| *t == flag).unwrap_or_else(|| {
            panic!("{flag} missing in {:?}", lines[0]);
        });
        toks[i + 1]
    };
    // `--threads N [--large-index] -f <fasta list> <basename>`
    (
        after("--threads").parse().unwrap(),
        toks.last().unwrap().to_string(),
    )
}

fn run_prepare(
    genome: &Path,
    bin: &Path,
    args: &[&str],
    envs: &[(&str, &str)],
) -> std::process::Output {
    let mut cmd = Command::cargo_bin("bismark_genome_preparation").unwrap();
    cmd.env("BISMARK_BIN", bin)
        .env_remove("FAKE_FAIL_DIRS")
        .env_remove("FAKE_RENDEZVOUS")
        .env_remove("FAKE_SLEEP")
        .env_remove("FAKE_SLOW_DIRS")
        .env_remove("FAKE_KILL_DIRS")
        .env_remove("FAKE_EXIT_CODE")
        .env_remove("FAKE_SIG");
    for (k, v) in envs {
        cmd.env(k, v);
    }
    cmd.args(args).arg(genome).output().unwrap()
}

#[test]
fn combined_genome_splits_threads_bowtie2() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    let bin = fake_logging_indexer_dir(tmp.path(), "bowtie2-build");
    let out = run_prepare(
        &genome,
        &bin,
        &["--combined_genome", "--parallel", "4"],
        &[],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let bg = genome.join("Bisulfite_Genome");
    assert_eq!(logged_call(&bg.join("CT_conversion")), (2, "BS_CT".into()));
    assert_eq!(logged_call(&bg.join("GA_conversion")), (2, "BS_GA".into()));
    assert_eq!(logged_call(&bg.join("Combined")), (4, "BS_combined".into()));
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("(threads: combined 4, C->T 2, G->A 2)"),
        "{stderr}"
    );
}

#[test]
fn without_combined_genome_each_indexer_gets_parallel() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    let bin = fake_logging_indexer_dir(tmp.path(), "bowtie2-build");
    let out = run_prepare(&genome, &bin, &["--parallel", "4"], &[]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let bg = genome.join("Bisulfite_Genome");
    assert_eq!(logged_call(&bg.join("CT_conversion")), (4, "BS_CT".into()));
    assert_eq!(logged_call(&bg.join("GA_conversion")), (4, "BS_GA".into()));
    assert!(!bg.join("Combined").exists());
}

#[test]
fn combined_genome_default_runs_three_single_threaded_indexers() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    let bin = fake_logging_indexer_dir(tmp.path(), "bowtie2-build");
    let out = run_prepare(&genome, &bin, &["--combined_genome"], &[]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let bg = genome.join("Bisulfite_Genome");
    assert_eq!(logged_call(&bg.join("CT_conversion")).0, 1);
    assert_eq!(logged_call(&bg.join("GA_conversion")).0, 1);
    assert_eq!(logged_call(&bg.join("Combined")).0, 1);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("(threads: combined 1, C->T 1, G->A 1)"),
        "{stderr}"
    );
}

#[test]
fn combined_genome_splits_threads_hisat2() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    let bin = fake_logging_indexer_dir(tmp.path(), "hisat2-build");
    let out = run_prepare(
        &genome,
        &bin,
        &["--hisat2", "--combined_genome", "--parallel", "2"],
        &[],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let bg = genome.join("Bisulfite_Genome");
    assert_eq!(logged_call(&bg.join("CT_conversion")), (1, "BS_CT".into()));
    assert_eq!(logged_call(&bg.join("GA_conversion")), (1, "BS_GA".into()));
    assert_eq!(logged_call(&bg.join("Combined")), (2, "BS_combined".into()));
}

/// Each fake waits until all three have started, so this passes only if they run at once.
#[test]
fn combined_genome_indexers_run_concurrently() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    let bin = fake_logging_indexer_dir(tmp.path(), "bowtie2-build");
    let out = run_prepare(
        &genome,
        &bin,
        &["--combined_genome", "--parallel", "2"],
        &[("FAKE_RENDEZVOUS", "1")],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let bg = genome.join("Bisulfite_Genome");
    for d in ["CT_conversion", "GA_conversion", "Combined"] {
        assert!(bg.join(d).join("done").exists(), "{d} did not finish");
    }
}

#[test]
fn combined_indexer_failure_waits_for_the_per_strand_indexers() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    let bin = fake_logging_indexer_dir(tmp.path(), "bowtie2-build");
    let out = run_prepare(
        &genome,
        &bin,
        &["--combined_genome", "--parallel", "2"],
        &[("FAKE_FAIL_DIRS", "Combined"), ("FAKE_SLEEP", "1")],
    );
    assert_eq!(
        out.status.code(),
        Some(1),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("Bisulfite_Genome/Combined (waiting for the other indexers to finish)"),
        "{stderr}"
    );
    assert!(
        stderr.contains("failed to build the index for "),
        "{stderr}"
    );
    let bg = genome.join("Bisulfite_Genome");
    assert!(bg.join("CT_conversion/done").exists());
    assert!(bg.join("GA_conversion/done").exists());
}

#[test]
fn per_strand_indexer_failure_waits_for_the_combined_indexer() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    let bin = fake_logging_indexer_dir(tmp.path(), "bowtie2-build");
    let out = run_prepare(
        &genome,
        &bin,
        &["--combined_genome", "--parallel", "2"],
        &[("FAKE_FAIL_DIRS", "CT_conversion"), ("FAKE_SLEEP", "1")],
    );
    assert_eq!(
        out.status.code(),
        Some(1),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr
            .contains("Bisulfite_Genome/CT_conversion (waiting for the other indexers to finish)"),
        "{stderr}"
    );
    let bg = genome.join("Bisulfite_Genome");
    assert!(bg.join("Combined/done").exists());
    assert!(bg.join("GA_conversion/done").exists());
}

#[test]
fn combined_fasta_write_failure_waits_for_the_per_strand_indexers() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    // A directory where the combined FASTA goes makes its write fail.
    fs::create_dir_all(genome.join("Bisulfite_Genome/Combined/genome_mfa.combined.fa")).unwrap();
    let bin = fake_logging_indexer_dir(tmp.path(), "bowtie2-build");
    let out = run_prepare(
        &genome,
        &bin,
        &["--combined_genome", "--parallel", "2"],
        &[("FAKE_SLEEP", "1")],
    );
    assert_eq!(
        out.status.code(),
        Some(1),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("Is a directory")
            && stderr.contains("(waiting for the other indexers to finish)"),
        "{stderr}"
    );
    let bg = genome.join("Bisulfite_Genome");
    assert!(bg.join("CT_conversion/done").exists());
    assert!(bg.join("GA_conversion/done").exists());
    assert!(!bg.join("Combined/argv.log").exists());
}

/// The C->T failure is printed before the still-running G->A build finishes.
#[test]
fn per_strand_failure_is_reported_before_the_other_builds_finish() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    let bin = fake_logging_indexer_dir(tmp.path(), "bowtie2-build");
    let out = run_prepare(
        &genome,
        &bin,
        &["--combined_genome", "--parallel", "2"],
        &[("FAKE_FAIL_DIRS", "CT_conversion"), ("FAKE_SLEEP", "2")],
    );
    assert_eq!(
        out.status.code(),
        Some(1),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    let note = stderr
        .find("CT_conversion (waiting for the other indexers to finish)")
        .unwrap_or_else(|| panic!("no early note: {stderr}"));
    let ga_done = stderr
        .find("fake GA_conversion done")
        .unwrap_or_else(|| panic!("GA did not finish: {stderr}"));
    assert!(note < ga_done, "{stderr}");
}

/// When both sides fail, the C->T error is the one returned and the combined one is still shown.
#[test]
fn both_sides_failing_returns_the_per_strand_error() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    let bin = fake_logging_indexer_dir(tmp.path(), "bowtie2-build");
    let out = run_prepare(
        &genome,
        &bin,
        &["--combined_genome", "--parallel", "2"],
        &[
            ("FAKE_FAIL_DIRS", "CT_conversion Combined"),
            ("FAKE_SLEEP", "1"),
        ],
    );
    assert_eq!(
        out.status.code(),
        Some(1),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(stderr.contains("Bisulfite_Genome/Combined"), "{stderr}");
    let last = stderr.lines().rfind(|l| !l.trim().is_empty()).unwrap();
    assert!(
        last.starts_with("error: ") && last.ends_with("Bisulfite_Genome/CT_conversion"),
        "{stderr}"
    );
    assert!(genome.join("Bisulfite_Genome/GA_conversion/done").exists());
}

// ── An indexer killed by a signal: exit 128 + N ──

/// The `error: ` lines of a run's stderr.
#[cfg(unix)]
fn error_lines(stderr: &str) -> Vec<&str> {
    stderr
        .lines()
        .filter(|l| l.starts_with("error: "))
        .collect()
}

/// Runs `prepare` with the logging fake `tool` and returns (exit code, stderr).
#[cfg(unix)]
fn prepare_with(tool: &str, args: &[&str], envs: &[(&str, &str)]) -> (Option<i32>, String) {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    let bin = fake_logging_indexer_dir(tmp.path(), tool);
    let out = run_prepare(&genome, &bin, args, envs);
    (
        out.status.code(),
        String::from_utf8_lossy(&out.stderr).into_owned(),
    )
}

#[cfg(unix)]
#[test]
fn killed_indexer_exits_128_plus_the_signal() {
    let (code, stderr) = prepare_with(
        "bowtie2-build",
        &["--parallel", "2"],
        &[("FAKE_KILL_DIRS", "CT_conversion")],
    );
    assert_eq!(code, Some(137), "{stderr}");
    assert_eq!(kill_lines(&stderr), 1, "{stderr}");
    let last = *error_lines(&stderr).last().unwrap();
    assert!(
        last.contains("'bowtie2-build' was killed by signal 9")
            && last.contains("Bisulfite_Genome/CT_conversion")
            && last.ends_with("(a kill by signal 9 usually means it ran out of memory)"),
        "{stderr}"
    );
}

#[cfg(unix)]
#[test]
fn bowtie2_wrapper_exit_code_reads_as_a_signal_only_for_bowtie2() {
    let wrapper = [
        ("FAKE_FAIL_DIRS", "CT_conversion"),
        ("FAKE_EXIT_CODE", "247"),
    ];
    let (code, stderr) = prepare_with("bowtie2-build", &["--parallel", "2"], &wrapper);
    assert_eq!(code, Some(137), "{stderr}");
    assert!(
        stderr.contains("(the bowtie2-build wrapper exited 247)"),
        "{stderr}"
    );
    let (code, stderr) = prepare_with("hisat2-build", &["--hisat2", "--parallel", "2"], &wrapper);
    assert_eq!(code, Some(1), "{stderr}");
    let (code, stderr) = prepare_with(
        "bowtie2-build",
        &["--parallel", "2"],
        &[
            ("FAKE_FAIL_DIRS", "CT_conversion"),
            ("FAKE_EXIT_CODE", "255"),
        ],
    );
    assert_eq!(code, Some(1), "{stderr}");
    let (code, stderr) = prepare_with(
        "hisat2-build",
        &["--hisat2", "--parallel", "2"],
        &[("FAKE_KILL_DIRS", "GA_conversion")],
    );
    assert_eq!(code, Some(137), "{stderr}");
}

#[cfg(unix)]
#[test]
fn minimap2_kill_exits_137() {
    let (code, stderr) = prepare_with(
        "minimap2",
        &["--minimap2", "--parallel", "2"],
        &[("FAKE_KILL_DIRS", "GA_conversion")],
    );
    assert_eq!(code, Some(137), "{stderr}");
}

/// The number of `error:` lines that report a kill.
#[cfg(unix)]
fn kill_lines(stderr: &str) -> usize {
    error_lines(stderr)
        .iter()
        .filter(|l| l.contains("was killed by signal"))
        .count()
}

/// Exit 137, the C->T error shown once, and the kill as the last `error:` line.
#[cfg(unix)]
fn assert_kill_returned_and_ct_error_once(code: Option<i32>, stderr: &str) {
    assert_eq!(code, Some(137), "{stderr}");
    let errors = error_lines(stderr);
    let ct = errors
        .iter()
        .filter(|l| l.contains("failed to build the index for") && l.contains("CT_conversion"))
        .count();
    assert_eq!(ct, 1, "{stderr}");
    assert!(
        errors.last().unwrap().contains("was killed by signal 9"),
        "{stderr}"
    );
}

#[cfg(unix)]
#[test]
fn combined_kill_wins_over_a_later_plain_failure() {
    let (code, stderr) = prepare_with(
        "bowtie2-build",
        &["--combined_genome", "--parallel", "2"],
        &[
            ("FAKE_KILL_DIRS", "Combined"),
            ("FAKE_FAIL_DIRS", "CT_conversion"),
            ("FAKE_SLOW_DIRS", "CT_conversion"),
        ],
    );
    assert_kill_returned_and_ct_error_once(code, &stderr);
    // The kill came first, so it is also printed early with the waiting note.
    let first = error_lines(&stderr)[0];
    assert!(
        first.contains("was killed by signal 9")
            && first.ends_with("(waiting for the other indexers to finish)"),
        "{stderr}"
    );
}

#[cfg(unix)]
#[test]
fn combined_kill_wins_over_an_earlier_plain_failure() {
    let (code, stderr) = prepare_with(
        "bowtie2-build",
        &["--combined_genome", "--parallel", "2"],
        &[
            ("FAKE_FAIL_DIRS", "CT_conversion"),
            ("FAKE_KILL_DIRS", "Combined"),
            ("FAKE_SLOW_DIRS", "Combined"),
        ],
    );
    assert_kill_returned_and_ct_error_once(code, &stderr);
    // The plain failure came first; the kill finished last and is printed once.
    assert!(
        error_lines(&stderr)[0].contains("CT_conversion"),
        "{stderr}"
    );
    assert_eq!(kill_lines(&stderr), 1, "{stderr}");
}

#[cfg(unix)]
#[test]
fn per_strand_kill_wins_over_the_other_strands_failure() {
    let (code, stderr) = prepare_with(
        "bowtie2-build",
        &["--parallel", "2"],
        &[
            ("FAKE_FAIL_DIRS", "CT_conversion"),
            ("FAKE_KILL_DIRS", "GA_conversion"),
        ],
    );
    assert_kill_returned_and_ct_error_once(code, &stderr);
    assert_eq!(kill_lines(&stderr), 1, "{stderr}");
    let (code, stderr) = prepare_with(
        "bowtie2-build",
        &["--parallel", "2"],
        &[
            ("FAKE_KILL_DIRS", "CT_conversion"),
            ("FAKE_FAIL_DIRS", "GA_conversion"),
        ],
    );
    assert_eq!(code, Some(137), "{stderr}");
    let errors = error_lines(&stderr);
    assert_eq!(
        errors
            .iter()
            .filter(|l| l.contains("failed to build") && l.contains("GA_conversion"))
            .count(),
        1,
        "{stderr}"
    );
    assert!(errors.last().unwrap().contains("CT_conversion"), "{stderr}");
    assert_eq!(kill_lines(&stderr), 1, "{stderr}");
}

#[cfg(unix)]
#[test]
fn validation_error_exits_1() {
    let (code, stderr) = prepare_with("bowtie2-build", &["--parallel", "1"], &[]);
    assert_eq!(code, Some(1), "{stderr}");
}

#[cfg(unix)]
#[test]
fn bismark_prepare_multicall_exits_137_on_a_kill() {
    let tmp = tempfile::tempdir().unwrap();
    let genome = small_genome(tmp.path());
    let bin = fake_logging_indexer_dir(tmp.path(), "bowtie2-build");
    let out = Command::cargo_bin("bismark")
        .unwrap()
        .env("BISMARK_BIN", &bin)
        .env_remove("FAKE_FAIL_DIRS")
        .env_remove("FAKE_SLOW_DIRS")
        .env_remove("FAKE_EXIT_CODE")
        .env_remove("FAKE_RENDEZVOUS")
        .env_remove("FAKE_SLEEP")
        .env("FAKE_KILL_DIRS", "GA_conversion")
        .args(["prepare", "--parallel", "2"])
        .arg(&genome)
        .output()
        .unwrap();
    assert_eq!(
        out.status.code(),
        Some(137),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

/// The real `bowtie2-build` Python wrapper from `PATH`, copied into `dir`; `None` when it is
/// not there (a panic under `$CI`, where it must be).
#[cfg(unix)]
fn copy_real_bowtie2_build_wrapper(dir: &Path) -> Option<PathBuf> {
    let found = std::process::Command::new("sh")
        .args(["-c", "command -v bowtie2-build"])
        .output()
        .ok()
        .filter(|o| o.status.success())
        .map(|o| PathBuf::from(String::from_utf8_lossy(&o.stdout).trim()));
    let ci = std::env::var_os("CI").is_some();
    let Some(path) = found else {
        assert!(
            !ci,
            "bowtie2-build not on PATH but $CI is set: the wrapper test must run"
        );
        eprintln!("skipping: bowtie2-build not on PATH");
        return None;
    };
    // The wrapper finds bowtie2-build-s next to its own real path, so copy, don't link.
    let real = fs::canonicalize(&path).unwrap();
    let text = fs::read_to_string(&real).unwrap_or_default();
    if !text.lines().next().unwrap_or("").contains("python") {
        assert!(
            !ci,
            "{} is not the Python wrapper this test expects",
            real.display()
        );
        eprintln!("skipping: {} is not a Python wrapper", real.display());
        return None;
    }
    let copy = dir.join("bowtie2-build");
    write_exec(&copy, &text);
    Some(copy)
}

/// The real wrapper reports its binary's death by signal N as exit 256 - N; prepare exits 128 + N.
#[cfg(unix)]
#[test]
fn real_bowtie2_build_wrapper_kill_exits_128_plus_the_signal() {
    for (sig, want_code, wrapper_code) in [("9", 137, "247"), ("15", 143, "241")] {
        let tmp = tempfile::tempdir().unwrap();
        let bin = tmp.path().join("bin");
        fs::create_dir_all(&bin).unwrap();
        if copy_real_bowtie2_build_wrapper(&bin).is_none() {
            return;
        }
        // The wrapper runs `bowtie2-build-s --version` first; any other call is the build.
        for name in ["bowtie2-build-s", "bowtie2-build-l"] {
            write_exec(
                &bin.join(name),
                "#!/bin/sh\ncase \"$1\" in --version|version) echo fake; exit 0 ;; esac\nkill -\"$FAKE_SIG\" $$\n",
            );
        }
        let genome = small_genome(tmp.path());
        let out = run_prepare(&genome, &bin, &["--parallel", "2"], &[("FAKE_SIG", sig)]);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(want_code), "signal {sig}: {stderr}");
        assert!(
            stderr.contains(&format!(
                "(the bowtie2-build wrapper exited {wrapper_code})"
            )),
            "signal {sig}: {stderr}"
        );
    }
}
