//! Typed errors for `bismark-genome-preparation`.
//!
//! The binary's `main` exits with [`GenomePrepError::exit_code`]: `128 + N` when an
//! indexer was killed by signal N, else `1`; clap parse errors map to `2` (clap
//! convention). None of the error *text* is part of the byte-identity gate
//! (diagnostics are STDERR).

use std::path::PathBuf;

/// All errors raised by the genome-preparation pipeline.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum GenomePrepError {
    /// Direct `std::io::Error` (reading FASTA, creating dirs, writing output).
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    /// CLI validation failure (mirrors Perl's `die` for bad flag combinations).
    /// Text is surfaced to STDERR; not byte-gated.
    #[error("{0}")]
    Validation(String),

    /// The genome folder contains no FASTA files with any recognised extension
    /// (`.fa` / `.fa.gz` / `.fasta` / `.fasta.gz`). Mirrors Perl's `die` at
    /// lines 624–626.
    #[error(
        "the specified genome folder {0} does not contain any sequence files in FastA format \
         (with .fa, .fa.gz, .fasta or .fasta.gz file extensions)"
    )]
    NoFasta(PathBuf),

    /// A FASTA file's first line does not start with `>` — not in FASTA format.
    /// Mirrors Perl's `die` in `extract_chromosome_name` (lines 579–581). Note a
    /// *bare* `>` is NOT this error (it yields an empty chromosome name).
    #[error(
        "the file {0} doesn't seem to be in FASTA format as required (first line is not a `>` header)"
    )]
    NotFasta(PathBuf),

    /// A chromosome name was seen in more than one place (across all input
    /// files). Mirrors Perl's uniqueness `die` (lines 409–411).
    #[error(
        "exiting because chromosome name '{0}' already exists — please make sure all chromosomes \
         have a unique name"
    )]
    DuplicateChromosome(String),

    /// The external indexer binary could not be located. `searched` lists the
    /// paths that were probed (BISMARK_BIN / PATH / current_exe, or the
    /// explicit `--path_to_aligner` directory).
    #[error("could not locate the indexer '{tool}' (searched: {searched:?})")]
    IndexerNotFound {
        /// Indexer binary name (`bowtie2-build` / `hisat2-build` / `minimap2`).
        tool: String,
        /// Paths probed during discovery.
        searched: Vec<PathBuf>,
    },

    /// The external indexer ran but exited non-zero (or could not be spawned).
    #[error("the indexer '{tool}' failed to build the index for {dir}")]
    IndexerFailed {
        /// Indexer binary name.
        tool: String,
        /// Conversion directory whose index build failed.
        dir: PathBuf,
    },

    /// The external indexer was killed by signal `signal`: seen in its exit status, or as the
    /// `bowtie2-build` wrapper's exit code `256 - signal` (`via_wrapper_code`).
    #[non_exhaustive]
    #[error(
        "the indexer '{tool}' was killed by signal {signal} while building the index for {dir}{}{}",
        wrapper_note(via_wrapper_code),
        oom_note(signal)
    )]
    IndexerKilled {
        /// Indexer binary name.
        tool: String,
        /// Folder whose index build was killed (the genome folder for bwa-mem3).
        dir: PathBuf,
        /// The signal number.
        signal: i32,
        /// The `bowtie2-build` wrapper's exit code, when the signal was read from it.
        via_wrapper_code: Option<u8>,
    },

    /// An I/O error on a named path.
    #[error("{}: {source}", path.display())]
    IoAt {
        /// The file or folder the operation was on.
        path: PathBuf,
        /// The underlying error.
        source: std::io::Error,
    },

    /// `bwa-mem3 index` exited 3: its memory budget is below what the genome needs.
    #[error(
        "bwa-mem3 needs more memory than its budget to index {genome} (see its message above). \
         {hint}"
    )]
    Bwamem3Memory {
        /// Genome folder being indexed.
        genome: PathBuf,
        /// Where the budget came from and how to raise it.
        hint: String,
    },

    /// A complete, checked index could not be moved into place.
    #[error(
        "the new bwa-mem3 index is complete in {} but could not be moved into place ({detail}). \
         Replace {} with it by hand: remove {} if it exists, then rename the new folder to it.",
        partial.display(), dest.display(), dest.display()
    )]
    Bwamem3NotPublished {
        /// The finished index folder.
        partial: PathBuf,
        /// Where it belongs (`<genome>/Bwamem3_Index`).
        dest: PathBuf,
        /// Why the move failed.
        detail: String,
    },

    /// `bwa-mem3 index` failed, or its output is incomplete or does not match the genome.
    #[error("bwa-mem3 could not build the methylation index for {genome}: {detail}")]
    Bwamem3Failed {
        /// Genome folder being indexed.
        genome: PathBuf,
        /// What went wrong.
        detail: String,
    },
}

impl GenomePrepError {
    /// The process exit code: `128 + N` when an indexer was killed by signal N, else `1`.
    #[must_use]
    pub fn exit_code(&self) -> u8 {
        match self {
            Self::IndexerKilled { signal, .. } => {
                crate::aligner::child_signal::signal_exit_code(*signal).unwrap_or(1)
            }
            _ => 1,
        }
    }
}

fn wrapper_note(code: &Option<u8>) -> String {
    code.map(|c| format!(" (the bowtie2-build wrapper exited {c})"))
        .unwrap_or_default()
}

fn oom_note(signal: &i32) -> &'static str {
    if *signal == 9 {
        crate::aligner::child_signal::OOM_HINT
    } else {
        ""
    }
}

#[cfg(test)]
mod tests {
    use super::GenomePrepError;
    use std::path::PathBuf;

    fn killed(signal: i32) -> GenomePrepError {
        GenomePrepError::IndexerKilled {
            tool: "bowtie2-build".into(),
            dir: PathBuf::from("/g/Bisulfite_Genome/CT_conversion"),
            signal,
            via_wrapper_code: None,
        }
    }

    #[test]
    fn exit_code_is_128_plus_a_valid_signal_else_1() {
        assert_eq!(killed(9).exit_code(), 137);
        assert_eq!(killed(15).exit_code(), 143);
        assert_eq!(killed(127).exit_code(), 255);
        for bad in [0, -9, 128, i32::MAX] {
            assert_eq!(killed(bad).exit_code(), 1, "signal {bad}");
        }
        let failed = GenomePrepError::IndexerFailed {
            tool: "bowtie2-build".into(),
            dir: PathBuf::from("/g"),
        };
        assert_eq!(failed.exit_code(), 1);
        assert_eq!(GenomePrepError::Validation("x".into()).exit_code(), 1);
    }

    #[test]
    fn killed_message_names_the_wrapper_code_and_the_oom_hint() {
        let e = GenomePrepError::IndexerKilled {
            tool: "bowtie2-build".into(),
            dir: PathBuf::from("/g/CT"),
            signal: 9,
            via_wrapper_code: Some(247),
        };
        assert_eq!(
            e.to_string(),
            "the indexer 'bowtie2-build' was killed by signal 9 while building the index for /g/CT \
             (the bowtie2-build wrapper exited 247) (a kill by signal 9 usually means it ran out of memory)"
        );
        assert_eq!(
            killed(15).to_string(),
            "the indexer 'bowtie2-build' was killed by signal 15 while building the index for \
             /g/Bisulfite_Genome/CT_conversion"
        );
    }
}
