//! `bismark-genome-preparation` — Rust port of the Perl `bismark_genome_preparation`.
//!
//! Reads a genome directory of FASTA file(s) and writes two in-silico
//! bisulfite-converted references — a **C→T-converted** (top-strand) copy and a
//! **G→A-converted** (bottom-strand) copy — under
//! `<genome>/Bisulfite_Genome/{CT,GA}_conversion/`, then runs an external
//! indexer (`bowtie2-build` / `hisat2-build` / `minimap2 -d`) on each.
//!
//! **Acceptance gate:** the converted CT/GA FASTA files are **byte-identical**
//! to Perl Bismark v0.25.1's output. The external index build is a *secondary*
//! check. This crate does **no** BAM I/O (it does not depend on `bismark-io`).
//!
//! Pipeline (mirrors the Perl steps):
//! 1. **Step I** — discover FASTA (extension precedence + lexical order),
//!    validate `--path_to_aligner` if given, create the output tree.
//! 2. **Step II** — bisulfite-convert each sequence into the CT and GA files
//!    (the byte-identity core — see [`convert`]).
//! 3. **Step III** — run the external indexer on each converted reference
//!    (concurrently, mirroring Perl's `fork`).
//! 4. **(opt) Step IV** — `--combined_genome`: also write a single combined
//!    CT+GA reference + build a combined index (Bismark-Rust extension), at the
//!    same time as Step III.
//!
//! `--bwamem3` replaces Steps II–IV with a bwa-mem3 methylation index of the
//! unconverted genome (see [`bwamem3`]).

pub mod bwamem3;
pub mod cli;
pub mod combined;
pub mod composition;
pub mod convert;
pub mod discovery;
pub mod error;
pub mod folders;
pub mod indexer;
pub mod logging;
pub mod pipeline;

pub use error::GenomePrepError;
pub use pipeline::run;

/// The version tag in the diagnostic banner; FASTA output carries no version.
pub const BISMARK_VERSION: &str = crate::meta::VERSION_TAG;

/// `--version` banner. Reports the SUITE version (via `bismark_meta`, single
/// source `rust/VERSION`); not part of the byte-identity gate.
pub fn version_string() -> String {
    crate::meta::version_line("bismark_genome_preparation")
}

/// Binary entry point — shared by this crate's own `main.rs` and the `bismark`
/// meta-crate's `bismark_genome_preparation` bin (so `cargo install bismark`
/// and `cargo install bismark-genome-preparation` behave identically). Parses
/// the CLI, handles `--version` / `--man` (Perl alias for `--help`), then
/// dispatches to [`run`]. Exit: `0` ok · `128 + N` when an indexer was killed by
/// signal N · `1` any other error (clap handles `2` parse errors before this).
#[must_use]
pub fn run_main() -> std::process::ExitCode {
    run_from_args(std::env::args_os())
}

/// Same as [`run_main`] but parses from an explicit argv — used by the multicall
/// `bismark <subcommand>` dispatcher (argv reconstructed with the subcommand token
/// stripped and `argv[0]` pinned to `bismark <sub>`).
pub fn run_from_args<I>(argv: I) -> std::process::ExitCode
where
    I: IntoIterator,
    I::Item: Into<std::ffi::OsString> + Clone,
{
    use clap::{CommandFactory, Parser};
    let argv: Vec<std::ffi::OsString> = argv.into_iter().map(Into::into).collect();
    if let Some(code) =
        crate::cli::help_if_no_args(argv.len(), crate::genome_prep::cli::Cli::command())
    {
        return code;
    }
    let cli = crate::genome_prep::cli::Cli::parse_from(argv);

    // `--version` / `-V` handled manually (clap auto-version disabled) so we
    // can print the Bismark provenance banner.
    if cli.version {
        println!("{}", version_string());
        return std::process::ExitCode::SUCCESS;
    }
    // `--man` aliases `--help` (Perl behavior): print the long help.
    if cli.man {
        let _ = crate::genome_prep::cli::Cli::command().print_long_help();
        println!();
        return std::process::ExitCode::SUCCESS;
    }

    match run(cli) {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            std::process::ExitCode::from(e.exit_code())
        }
    }
}
