//! Top-level orchestration: Step I (folders + discovery + early aligner-path
//! validation) → Step II (conversion) → Step III (indexing), with the optional
//! Step IV (combined genome) indexing alongside Step III.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::genome_prep::cli::{Aligner, Cli, ResolvedConfig};
use crate::genome_prep::error::GenomePrepError;
use crate::genome_prep::logging::Logger;
use crate::genome_prep::{
    BISMARK_VERSION, bwamem3, combined, composition, convert, discovery, folders, indexer,
};

fn aligner_label(a: Aligner) -> &'static str {
    match a {
        Aligner::Bowtie2 => "Bowtie 2",
        Aligner::Hisat2 => "HISAT2",
        Aligner::Minimap2 => "Minimap2",
        Aligner::BwaMem3 => "bwa-mem3",
    }
}

/// Run the full genome-preparation pipeline from a parsed [`Cli`].
pub fn run(cli: Cli) -> Result<(), GenomePrepError> {
    let config = cli.validate()?;
    let logger = Logger::new(config.verbose);

    // ── Step I — discover FASTA, validate explicit aligner path, make folders ──
    logger.info("Bismark Genome Preparation - Step I: Preparing folders");
    let files = discovery::find_fasta_files(&config.genome_folder)?;
    logger.note(&format!(
        "Bisulfite Genome Indexer version {BISMARK_VERSION}"
    ));
    // Validate an explicit --path_to_aligner EARLY (before conversion), so a
    // bad path fails before any FASTA is written. No `which`-fallback here.
    let explicit_bin = match &config.path_to_aligner {
        Some(dir) => Some(indexer::resolve_explicit(dir, config.aligner)?),
        None => None,
    };
    if config.aligner == Aligner::BwaMem3 {
        return run_bwamem3(&config, &files, explicit_bin, &logger);
    }
    let (ct_dir, ga_dir) = folders::create_tree(&config.genome_folder, &logger)?;

    // ── Step I.5 — optional genomic composition (Perl runs `get_genomic_frequencies`
    // BEFORE `process_sequence_files`). Errors here (duplicate chromosome / not
    // FASTA) fire before any frequency table OR converted FASTA is written. ──
    if config.genomic_composition {
        logger.note(
            "Calculating genomic nucleotide frequencies (this may take several minutes \
             depending on genome size) ...",
        );
        composition::write_genomic_composition(&files, &config.genome_folder, &logger)?;
        logger.note("Finished processing genomic nucleotide frequencies\n");
    }

    // ── Step II — bisulfite conversion (the byte-identity core) ──
    logger.info("Bismark Genome Preparation - Step II: Bisulfite converting reference genome");
    let counts = convert::convert_split(&files, &ct_dir, &ga_dir, config.single_fasta)?;
    println!("\nTotal number of conversions performed:");
    println!("C->T:\t{}", counts.ct);
    println!("G->A:\t{}", counts.ga);

    // ── Step III — external indexer (concurrent CT/GA); Step IV alongside it ──
    let bin = match explicit_bin {
        Some(p) => p,
        None => indexer::discover(config.aligner)?,
    };
    logger.note(&format!(
        "Bismark Genome Preparation - Step III: Launching the {} indexer",
        aligner_label(config.aligner)
    ));
    if config.combined_genome {
        let combined_dir = config
            .genome_folder
            .join("Bisulfite_Genome")
            .join("Combined");
        index_with_combined(
            &config,
            &files,
            &bin,
            &ct_dir,
            &ga_dir,
            &combined_dir,
            &logger,
        )?;
    } else {
        indexer::run_both(
            &bin,
            config.aligner,
            &ct_dir,
            &ga_dir,
            config.threads,
            config.large_index,
        )?;
    }

    logger.note(
        "\n=========================================\n\nGenome preparation complete. Enjoy!\n",
    );
    Ok(())
}

/// Threads for (each per-strand indexer, the combined indexer) when all three run at once.
fn overlap_threads(threads: u32) -> (u32, u32) {
    ((threads / 2).max(1), threads)
}

/// Steps III + IV with `--combined_genome`: the CT, GA and combined builds run at once.
/// Each failure is printed as soon as it happens while another build is still running;
/// returns the first error in the order CT, GA, combined.
fn index_with_combined(
    config: &ResolvedConfig,
    files: &[PathBuf],
    bin: &Path,
    ct_dir: &Path,
    ga_dir: &Path,
    combined_dir: &Path,
    logger: &Logger,
) -> Result<(), GenomePrepError> {
    let (per_strand, combined_threads) = overlap_threads(config.threads);
    logger.note(&format!(
        "Bismark Genome Preparation - Step IV: building the combined CT+GA reference \
         (--combined_genome) alongside Step III (threads: combined {combined_threads}, \
         C->T {per_strand}, G->A {per_strand})"
    ));
    let running = AtomicUsize::new(3);
    // Marks one build finished; prints its error now if another is still running.
    let finish = |r: Result<(), GenomePrepError>| {
        let still_running = running.fetch_sub(1, Ordering::SeqCst) > 1;
        if let Err(e) = &r
            && still_running
        {
            logger.note(&format!(
                "error: {e} (waiting for the other indexers to finish)"
            ));
        }
        (r, still_running)
    };
    let failed = |dir: &Path| GenomePrepError::IndexerFailed {
        tool: config.aligner.binary_name().to_string(),
        dir: dir.to_path_buf(),
    };
    let strand = |dir: &Path, basename: &str| {
        indexer::run_one(
            bin,
            config.aligner,
            dir,
            basename,
            per_strand,
            config.large_index,
        )
    };
    let results = std::thread::scope(|s| {
        let ct = s.spawn(|| finish(strand(ct_dir, "BS_CT")));
        let ga = s.spawn(|| finish(strand(ga_dir, "BS_GA")));
        let combined = finish(combined::build(
            files,
            combined_dir,
            bin,
            config.aligner,
            combined_threads,
            config.large_index,
        ));
        let ct = ct.join().unwrap_or_else(|_| (Err(failed(ct_dir)), false));
        let ga = ga.join().unwrap_or_else(|_| (Err(failed(ga_dir)), false));
        [ct, ga, combined]
    });
    let mut first = None;
    for (r, printed) in results {
        if let Err(e) = r {
            if first.is_none() {
                first = Some(e);
            } else if !printed {
                logger.note(&format!("error: {e}"));
            }
        }
    }
    first.map_or(Ok(()), Err)
}

/// `--bwamem3`: the bwa-mem3 methylation index, then the genomic composition (optional).
fn run_bwamem3(
    config: &ResolvedConfig,
    files: &[PathBuf],
    explicit_bin: Option<PathBuf>,
    logger: &Logger,
) -> Result<(), GenomePrepError> {
    bwamem3::reject_index_files(files)?;
    let bin = match explicit_bin {
        Some(p) => p,
        None => indexer::discover(config.aligner)?,
    };
    let version = bwamem3::check_version(&bin, logger)?;
    logger.note(&format!("Using bwa-mem3 {version} ({})", bin.display()));
    logger.note("Bismark Genome Preparation - Step II: Launching the bwa-mem3 indexer");
    let prefix = bwamem3::build(
        files,
        &config.genome_folder,
        &bin,
        &version,
        config.parallel,
        config.bwamem3_max_memory.as_deref(),
        logger,
    )?;
    logger.note(&format!(
        "\nbwa-mem3 methylation index written to {}/ (prefix {}).\n\
         `bismark --taps` and `bismark --illumina_5base --bwamem3` find it with --genome {}",
        prefix.parent().unwrap_or(&prefix).display(),
        prefix.display(),
        config.genome_folder.display()
    ));
    if config.genomic_composition {
        logger.note(
            "Calculating genomic nucleotide frequencies (this may take several minutes \
             depending on genome size) ...",
        );
        composition::write_genomic_composition(files, &config.genome_folder, logger)?;
        logger.note("Finished processing genomic nucleotide frequencies\n");
    }
    logger.note(
        "\n=========================================\n\nGenome preparation complete. Enjoy!\n",
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::overlap_threads;

    #[test]
    fn overlap_threads_halves_the_per_strand_share() {
        assert_eq!(overlap_threads(1), (1, 1));
        assert_eq!(overlap_threads(2), (1, 2));
        assert_eq!(overlap_threads(3), (1, 3));
        assert_eq!(overlap_threads(8), (4, 8));
        assert_eq!(overlap_threads(9), (4, 9));
        assert_eq!(overlap_threads(u32::MAX), (u32::MAX / 2, u32::MAX));
    }
}
