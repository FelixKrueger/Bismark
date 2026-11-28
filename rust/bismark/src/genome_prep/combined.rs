//! Step IV (opt, `--combined_genome`): the Bismark-Rust combined-reference
//! extension, additive to the standard CT/GA outputs + indices.
//!
//! Writes `Bisulfite_Genome/Combined/genome_mfa.combined.fa` (all CT-converted
//! records, then all GA-converted records — converted again from the input
//! FASTA files, so it is well-defined in both MFA and `--single_fasta` modes) and
//! builds one combined index. **Not** byte-gated vs Perl (no counterpart);
//! alignment-correctness validation is deferred to the future aligner rewrite.

use std::path::{Path, PathBuf};

use crate::genome_prep::cli::Aligner;
use crate::genome_prep::error::GenomePrepError;
use crate::genome_prep::{convert, indexer};

/// Build the combined reference + index under `combined_dir`; the combined indexer
/// runs with `threads` threads.
pub fn build(
    files: &[PathBuf],
    combined_dir: &Path,
    indexer_bin: &Path,
    aligner: Aligner,
    threads: u32,
    large_index: bool,
) -> Result<(), GenomePrepError> {
    std::fs::create_dir_all(combined_dir)?;
    let combined_fa = combined_dir.join("genome_mfa.combined.fa");
    convert::write_combined(files, &combined_fa)?;
    indexer::run_one(
        indexer_bin,
        aligner,
        combined_dir,
        "BS_combined",
        threads,
        large_index,
    )?;
    Ok(())
}
