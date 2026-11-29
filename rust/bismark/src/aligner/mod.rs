//! `bismark-aligner` — Rust port of the Perl `bismark` aligner **wrapper**.
//!
//! `bismark` is not an aligner: it converts reads (C→T, plus the G→A complement
//! for non-directional), drives 2–4 external **Bowtie 2** instances against the
//! bisulfite-converted indexes, merges/scores their SAM in read-ID lockstep,
//! performs the bisulfite best-alignment selection + strand assignment + the
//! `XM`/`XR`/`XG` methylation call, and writes the Bismark BAM + reports.
//!
//! **Acceptance gate:** byte-identical *decompressed* SAM content (`samtools
//! view` + `-H`) vs Perl Bismark v0.25.1 driving the pinned Bowtie 2 2.5.5
//! (Phase-0 spike confirmed the premise; raw BGZF bytes are NOT gated since the
//! Rust path writes via noodles, not samtools).
//!
//! **This crate is built phase by phase** (see `plans/05312026_bismark-aligner/`).
//! Implemented so far: Phase 1 CLI/discovery/detection, Phase 2 read conversion,
//! Phase 3 single-instance stream, Phase 4 N-way lockstep merge + scoring + MAPQ,
//! Phase 5 genomic-seq + `XM`/`XR`/`XG` call + BAM output (the first byte-identity
//! gate, passed on oxy), Phase 6 the alignment report + `--unmapped`/`--ambiguous`
//! FastQ + `--ambig_bam`, Phase 7 paired-end (directional), Phase 8 the
//! non-directional + pbat library types, and Phase 9a FastA input. **FastQ AND
//! FastA, single-end + paired-end, all library types (directional/non-directional/
//! pbat), run end to end**, and Phase 9b order-preserving `--multicore`/`--parallel`
//! threading (worker-count-invariant output — `parallel`). The full-scale real-data
//! gate (Phase 10) lands later.

pub mod align;
#[allow(clippy::module_inception)] // core logic module; named `aligner` as a crate, kept on fold
pub mod aligner;
pub mod aux_out;
pub mod binseq_decode;
pub(crate) mod child_signal;
pub mod cli;
pub mod combined;
pub mod config;
pub mod convert;
pub mod discovery;
pub mod error;
pub mod five_base_bisulfite;
pub mod five_base_deconv;
pub mod five_base_duplex;
pub mod genome;
pub mod inprocess;
pub mod mapq;

// Phase 1 (epic 06152026): re-export the `rammap-core` crate (its lib name is
// `rammap`) under the `rammap-inprocess` feature so integration tests (a separate
// crate that does NOT inherit the parent crate's normal deps) can construct an
// `Arc<rammap::Aligner>` for the record-level cross-check. Default/Mac build never
// sees this. The extern crate is `rammap` (the package `rammap-core`'s lib name).
#[cfg(feature = "rammap-inprocess")]
pub use ::rammap;
// #1025 Phase 2: re-export the `binseq` crate under the `binseq-input` feature so the
// `binseq_transcode` integration test (a separate crate that does NOT inherit the parent
// crate's normal deps — see the `rammap` note above) can build `.vbq` fixtures with the
// `binseq` writer. Default/Mac build never sees this.
#[cfg(feature = "binseq-input")]
pub use ::binseq;
pub mod merge;
pub mod methylation;
pub mod options;
pub mod output;
pub mod parallel;
pub mod report;
mod staging;
pub mod stream;
pub mod ubam;

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;

use crate::io::BamWriter;

use crate::aligner::align::{
    AlignerStream, Emitted, FileSamStream, Orientation, PairedAlignerStream, PairedFileSamStream,
    PairedSamStream, SamRecord, SamStream,
};
use crate::aligner::aux_out::AuxKind;
use crate::aligner::config::{Aligner, LibraryType, Mm2Preset, ReadFormat, ReadLayout, ScoreModel};
use crate::aligner::convert::open_reader;
use crate::aligner::genome::{Genome, read_genome_into_memory};
use crate::aligner::merge::{
    BestAlignment, BestAlignmentPaired, Counters, Decision, DecisionPaired,
    check_results_paired_end, check_results_single_end,
};
use crate::aligner::methylation::{
    extract_corresponding_genomic_sequence_paired_end,
    extract_corresponding_genomic_sequence_single_end, methylation_call,
};
use crate::aligner::output::{
    build_refid, generate_sam_header, paired_end_sam_output, single_end_sam_output,
    write_raw_pe_ambig_lines, write_raw_sam_line_to_bam, write_record,
};
use crate::aligner::report::ReportHeader;

pub use config::{RunConfig, resolve};
pub use error::{AlignerError, Result};

/// The version tag in `@PG VN` and report headers.
pub const BISMARK_VERSION: &str = crate::meta::VERSION_TAG;

/// `--version` banner (reports the SUITE version via `bismark_meta`; not byte-gated).
pub fn version_string() -> String {
    crate::meta::version_line("bismark")
}

/// Binary entry point — shared by this crate's own `main.rs` and the `bismark`
/// meta-crate's `bismark` bin (so `cargo install bismark` and `cargo install
/// bismark-aligner` behave identically). Captures the verbatim argv for the
/// `@PG` `CL:` string BEFORE parsing, handles `--version`, then runs. Exit: `0`
/// ok · `128 + N` when an aligner was killed by signal N · `1` any other
/// [`AlignerError`] (clap handles `2` parse errors). The
/// `#[global_allocator]` stays in each binary crate root.
#[must_use]
pub fn run_main() -> std::process::ExitCode {
    // Verbatim argv (program name excluded) = the `@PG` `CL:` string (Perl
    // captures `join(" ",@ARGV)` at startup).
    let raw: Vec<String> = std::env::args().collect();
    let command_line = raw.get(1..).unwrap_or(&[]).join(" ");
    run_dispatch(raw, command_line)
}

/// Multicall dispatcher entry: parse from an explicit `argv` with a pre-sliced
/// `command_line` (the `@PG` `CL:` string). Bare `bismark` passes `argv[1..]`;
/// `bismark align` passes `argv[2..]` (subcommand token stripped) — both yield a
/// byte-identical `@PG CL`. Keeps `run_main`'s `--version` short-circuit.
pub fn run_dispatch(argv: Vec<String>, command_line: String) -> std::process::ExitCode {
    use clap::{CommandFactory, Parser};
    // A bare `bismark align` (no genome/reads) is never a valid run: show the
    // aligner help (exit 2) rather than the terse "No genome folder" error.
    // (Bare `bismark` with no args is intercepted earlier by the multicall
    // dispatcher, which prints the composed suite help.)
    if let Some(code) = crate::cli::help_if_no_args(argv.len(), crate::aligner::cli::Cli::command())
    {
        return code;
    }
    let cli = crate::aligner::cli::Cli::parse_from(&argv);
    child_signal::reset();
    if cli.version {
        println!("{}", version_string());
        return std::process::ExitCode::SUCCESS;
    }
    match run(&cli, command_line) {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            let (code, cause) = child_signal::failure();
            if let Some(cause) = cause {
                eprintln!("error: {cause}");
            }
            std::process::ExitCode::from(code)
        }
    }
}

/// Never-silent notice for the HISAT2 `--multicore N` → `-p N` semantic remap (Approach
/// B-faithful). Pure so it is unit-testable; emitted by `run` when the remap fires.
fn hisat2_multicore_remap_notice(n: u32) -> String {
    format!(
        "Note: --hisat2 with --multicore {n} is interpreted as a single HISAT2 instance with \
         -p {n} threading (--reorder), NOT the fork model: HISAT2 splice-site discovery is not \
         chunk-invariant. This is deterministic and byte-identical to Perl `--hisat2 -p {n}`, but \
         the result depends on the thread count (it is NOT identical to single-core HISAT2)."
    )
}

/// Never-silent notice for a run on the 5-Base path, naming the chemistry and the engine.
fn five_base_notice(aligner: Aligner, chem: config::FiveBaseChemistry) -> String {
    match chem {
        config::FiveBaseChemistry::Illumina5Base => format!(
            "Note: --illumina_5base is the Illumina 5-Base (5mC->T) mode: reads are aligned \
             with {} to the UNCONVERTED genome and methylation is called with inverted \
             polarity (a read T at a genomic C = methylated). Directional, paired-end only. \
             NOT byte-identical (Perl Bismark has no 5-Base oracle); concordance-validated vs DRAGEN.",
            aligner.name()
        ),
        config::FiveBaseChemistry::Taps => format!(
            "Note: --taps is the TAPS (mC->T) mode: reads are aligned with {} to the \
             UNCONVERTED genome and methylation is called with inverted polarity (a read T at a \
             genomic C = methylated). Directional, paired-end only. NOT byte-identical (Perl \
             Bismark has no TAPS oracle); validated on public TAPS data (see the TAPS guide).",
            aligner.name()
        ),
    }
}

/// Entry point: resolve the config, then run the pipeline. `command_line` is the
/// verbatim argv (program name excluded), for the eventual `@PG` `CL:` line.
pub fn run(cli: &cli::Cli, command_line: String) -> Result<()> {
    config::reject_slam(cli)?;
    let expanded = config::expand_taps(cli)?;
    // Everything below, both standalone dispatches included, sees the expanded flags.
    let cli: &cli::Cli = &expanded;
    // Mutual exclusion FIRST: both of the standalone-over-existing-BAM paths `return`, so a
    // check placed beside either dispatch would never fire for the other one.
    if !cli.five_base_consensus_from_bam.is_empty() && !cli.five_base_bisulfite_bam.is_empty() {
        return Err(AlignerError::Validation(
            "--five_base_consensus_from_bam and --five_base_bisulfite_bam are mutually \
             exclusive: the first collapses duplex families, the second re-encodes SEQ. \
             Run them one after the other if you want both."
                .into(),
        ));
    }
    // #1104: the bisulfite re-encode dispatches before resolve(), so a non-default
    // emit-multiplicity would otherwise be silently ignored on that path.
    if cli.five_base_emit_multiplicity != cli::EmitMultiplicity::Duplex
        && !cli.five_base_bisulfite_bam.is_empty()
    {
        return Err(AlignerError::Validation(
            "--five_base_emit_multiplicity has no effect on --five_base_bisulfite_bam: it \
             selects consensus families; the re-encode processes every record."
                .into(),
        ));
    }
    // The standalone paths below return before resolve(), which handles these flags.
    if !cli.five_base_consensus_from_bam.is_empty() || !cli.five_base_bisulfite_bam.is_empty() {
        config::reject_old_flag(cli)?;
        if cli.nucleotide_coverage {
            return Err(AlignerError::Validation(
                "--nucleotide_coverage applies to an alignment run; it has no effect on \
                 --five_base_consensus_from_bam or --five_base_bisulfite_bam. Run \
                 `bismark bam2nuc` on their output instead."
                    .into(),
            ));
        }
        for (set, flag) in [
            (cli.unmapped, "--unmapped"),
            (cli.ambiguous, "--ambiguous"),
            (cli.ambig_bam, "--ambig_bam"),
        ] {
            if set {
                return Err(AlignerError::Validation(format!(
                    "{flag} applies to an alignment run; --five_base_consensus_from_bam and \
                     --five_base_bisulfite_bam align no reads."
                )));
            }
        }
    }
    // #787 standalone duplex-consensus over EXISTING BAM(s) — skips the align pipeline
    // entirely (resolve() requires reads; this path takes BAMs instead).
    if !cli.five_base_consensus_from_bam.is_empty() {
        return staging::scope(|| run_five_base_consensus_standalone(cli, &command_line));
    }
    // #1095 standalone bisulfite-convention re-encode over EXISTING BAM(s) — same shape,
    // but needs no genome: the reference is reconstructed per record from MD.
    if !cli.five_base_bisulfite_bam.is_empty() {
        return run_five_base_bisulfite_standalone(cli, &command_line);
    }
    let mut config = resolve(cli, command_line)?;
    // #1025: transcode any alternative binary read inputs into temp FASTQ BEFORE
    // dispatch, so the byte-frozen convert→align→merge path runs unchanged. Phase 1
    // = unaligned BAM (uBAM, `samtools fastq`-equivalent); Phase 2 = BINSEQ `.vbq`
    // (`bqtools decode`-equivalent). Returns the per-input temp dirs to clean up after
    // the run (the transcode FASTQ is consumed by BOTH the convert step and the
    // methylation-call re-read, so cleanup must follow the pipeline).
    let alt_input_temp_dirs = resolve_alt_inputs(&mut config)?;
    if let Some(n) = config.hisat2_multicore_remap {
        eprintln!("{}", hisat2_multicore_remap_notice(n));
    }
    // Streaming needs a `--temp_dir` that can hold a named pipe (an I/O probe).
    if config.stream_converted.enabled && !stream::temp_dir_supports_fifo(&config.output.temp_dir) {
        config.stream_converted = config::StreamConverted {
            enabled: false,
            reason: Some(format!(
                "a named pipe could not be created in the temp dir {} (no mkfifo on PATH, or a \
                 filesystem that does not support FIFOs)",
                temp_dir_label(&config.output.temp_dir)
            )),
        };
    }
    // Announce any automatic fallback to files. An explicit `--no_stream_converted`
    // carries no reason and prints nothing.
    if let Some(reason) = &config.stream_converted.reason {
        eprintln!(
            "Note: the converted reads are being written to {} as files rather than streamed \
             to the aligner, because {reason}.",
            temp_dir_label(&config.output.temp_dir)
        );
    }
    if config.strand_id && matches!(config.layout, config::ReadLayout::SingleEnd { .. }) {
        eprintln!("Note: --strandID only applies to paired-end output; it has no effect here.");
    }

    // Never-silent opt-in notice (#787): 5-Base has no Perl oracle, so it is not byte-identical.
    if config.five_base {
        eprintln!(
            "{}",
            five_base_notice(config.aligner, config.five_base_chemistry)
        );
    }
    // Never-silent opt-in notice (Phase 3, design#5): --rammap is the pure-Rust
    // minimap2 reimplementation — concordance-validated, NOT byte-identical to
    // minimap2. Emitted here (the `hisat2_multicore_remap_notice` precedent), NOT in
    // `resolve()` (which would spam every rammap unit test).
    if config.aligner == Aligner::Rammap {
        // Name the active backend by reusing the ONE selection predicate, so the
        // printed backend can never disagree with the path actually taken (the
        // in-process branch in `process_se_chunk` uses the same `use_se_inprocess_rammap`).
        // It reads `config.rammap_subprocess` on both builds (feature-off → in-process is
        // never selected → "subprocess"), so the config field is never a feature-off dead
        // field.
        let inprocess = use_se_inprocess_rammap(&config);
        // Name the active backend. rev2 (Alt-1): the in-process pool size is the SINGLE
        // SOURCE OF TRUTH `config.rammap_inprocess_threads` — the SAME value the pool
        // builder reads (`build_se_inprocess_streams`) — so the printed count can never
        // disagree with the built pool. Auto-threaded by default; `--multicore 1` → 1.
        let backend = if inprocess {
            let n = config.rammap_inprocess_threads;
            if n > 1 {
                format!("in-process rammap-core backend: lower RAM, {n}-thread")
            } else {
                // n == 1 either because `--multicore 1` was given or because the host has
                // one core / `available_parallelism()` failed — don't misattribute it to the
                // flag; just report the honest thread count.
                "in-process rammap-core backend: lower RAM, single-threaded".to_string()
            }
        } else {
            "subprocess rammap binary".to_string()
        };
        eprintln!(
            "Note: --rammap uses the rammap pure-Rust minimap2 reimplementation \
             ({backend}), preset -x {}. Alignments are concordance-validated, NOT \
             byte-identical to minimap2.",
            config.mm2_preset.as_option_str()
        );
        // Never-silent: `--mm2_pacbio`'s distinguishing parameters are index-build ones a
        // pre-built `.mmi` overrides, leaving one k-derived chaining coefficient (#1092 §3.5).
        if config.mm2_preset == Mm2Preset::MapPb {
            eprintln!(
                "Note: --mm2_pacbio differs from the default in index-build parameters, which \
                 the pre-built index overrides, plus one k-derived chaining coefficient — expect \
                 map-ont-equivalent alignments."
            );
        }
        // Never-silent FastA explanation: `--rammap` DEFAULTS to the in-process backend, but
        // the in-process stream is FastQ-only, so a FastA run uses the subprocess path
        // instead. Fires when the user did NOT opt out (`--rammap_subprocess`) yet still got
        // subprocess — i.e. specifically because the input is FastA (rev2 re-key: condition
        // is `!config.rammap_subprocess`, not the dropped `rammap_inprocess`). Feature-gated;
        // an explicit `--rammap_subprocess` run never reaches here (it asked for subprocess).
        #[cfg(feature = "rammap-inprocess")]
        if !inprocess && !config.rammap_subprocess && !matches!(config.format, ReadFormat::FastQ) {
            eprintln!(
                "Note: the in-process rammap backend supports FastQ input only; this FastA \
                 run uses the subprocess rammap backend."
            );
        }
    }
    eprintln!("{}", config.summary());
    let result = reject_crlf_inputs(&config.layout)
        .and_then(|()| staging::scope(|| pipeline(&config)))
        .and_then(|()| run_nucleotide_coverage(&config));
    // Best-effort cleanup of the alternative-input transcode temp dirs (the plan's
    // "cleaned up with the other temps"), regardless of pipeline success/failure.
    for dir in &alt_input_temp_dirs {
        let _ = std::fs::remove_dir_all(dir);
    }
    result
}

/// `--nucleotide_coverage` (Perl 931-946): bam2nuc on every input's final BAM, in
/// `--output_dir`, after the alignment has finished.
fn run_nucleotide_coverage(config: &RunConfig) -> Result<()> {
    if !config.nucleotide_coverage {
        return Ok(());
    }
    // The layout, not bam2nuc's @PG sniff: positional paired uBAM/BINSEQ/CRAM input has no `-1`/`-2`.
    let (reads, paired): (&[String], bool) = match &config.layout {
        ReadLayout::SingleEnd { reads } => (reads, false),
        ReadLayout::PairedEnd { mates1, .. } => (mates1, true),
    };
    let tok = config.aligner.token();
    let pe = if paired { "_pe" } else { "" };
    let mut output_dir = config.output.output_dir.to_string_lossy().into_owned();
    if !output_dir.is_empty() && !output_dir.ends_with('/') {
        output_dir.push('/');
    }
    let parent_dir = std::env::current_dir()?;
    let failed = |e: crate::bam2nuc::BismarkBam2nucError| {
        AlignerError::Validation(format!(
            "alignment outputs are complete; bam2nuc (--nucleotide_coverage) failed: {e}"
        ))
    };
    let bams: Vec<PathBuf> = reads
        .iter()
        .map(|read| {
            derive_output_path(
                read,
                config,
                &format!("_bismark_{tok}{pe}.bam"),
                &format!("{pe}.bam"),
            )
        })
        .collect();
    // Stats from an earlier run must not sit next to a BAM this run rewrote.
    for bam in &bams {
        remove_stats_file(&output_dir, bam);
    }
    eprintln!("Now calculating observed and expected nucleotide coverage statistics...");
    let genome = crate::bam2nuc::load_genome(&config.genome.genome_dir).map_err(failed)?;
    // One BAM per call, so an input without usable reads does not skip the next one.
    for bam in bams {
        let bam2nuc = crate::bam2nuc::ResolvedConfig {
            inputs: vec![bam.clone()],
            genome_folder: config.genome.genome_dir.clone(),
            output_dir: output_dir.clone(),
            parent_dir: parent_dir.clone(),
            genomic_composition_only: false,
            cram_ref: None,
            paired: Some(paired),
            paired_forced_by_user: false,
        };
        if let Err(e) = crate::bam2nuc::run_with_genome(&bam2nuc, &genome) {
            remove_stats_file(&output_dir, &bam);
            if !matches!(e, crate::bam2nuc::BismarkBam2nucError::ZeroDivision { .. }) {
                return Err(failed(e));
            }
            eprintln!(
                "Warning: no nucleotide coverage statistics for {}: {e}",
                bam.display()
            );
        }
    }
    Ok(())
}

/// Remove `bam`'s stats file, which `bismark report` would otherwise read. A directory
/// at that path is left alone.
fn remove_stats_file(output_dir: &str, bam: &Path) {
    let Ok(name) = crate::bam2nuc::output_name::derive_output_name(bam) else {
        return;
    };
    let stats = PathBuf::from(format!("{output_dir}{name}"));
    if std::fs::symlink_metadata(&stats).is_ok_and(|m| !m.is_dir()) {
        let _ = std::fs::remove_file(&stats);
    }
}

/// Fail on a read input with Windows (CRLF) line endings.
fn reject_crlf_inputs(layout: &ReadLayout) -> Result<()> {
    let (first, second): (&[String], &[String]) = match layout {
        ReadLayout::SingleEnd { reads } => (reads, &[]),
        ReadLayout::PairedEnd { mates1, mates2 } => (mates1, mates2),
    };
    for file in first.iter().chain(second) {
        let mut line = Vec::new();
        convert::open_reader(Path::new(file))
            .and_then(|r| Ok(std::io::Read::take(r, 64 * 1024).read_until(b'\n', &mut line)?))
            .map_err(|e| AlignerError::Validation(format!("{file}: {e}")))?;
        if line.ends_with(b"\r\n") {
            return Err(AlignerError::Validation(format!(
                "{file} has Windows (CRLF) line endings; convert it first (e.g. with dos2unix)"
            )));
        }
    }
    Ok(())
}

/// After the merge: the error of an instance that failed, else of one whose read names
/// stopped matching the input, given each instance's `(failure, stopped_at)`.
fn check_merged(
    instances: impl IntoIterator<Item = (Option<AlignerError>, Option<u64>)>,
    input: &str,
    paired: bool,
) -> Result<()> {
    let mut stopped = None;
    for (failure, at) in instances {
        if let Some(e) = failure {
            return Err(e);
        }
        stopped = stopped.or(at);
    }
    match stopped {
        None => Ok(()),
        Some(k) => Err(AlignerError::Validation(format!(
            "the aligner reading {input} returned read names that stop matching the input at {} \
             {k}; if the input has Windows (CRLF) line endings, convert it (e.g. with dos2unix)",
            if paired { "pair" } else { "read" }
        ))),
    }
}

/// #1025 Phase 1: resolve unaligned-BAM (uBAM) read inputs into temp FASTQ files.
///
/// For each **single-end** read input that the magic-byte sniff identifies as an
/// authentic BAM (`ubam::is_bam_input` — a plain FASTQ or `.fq.gz` never matches,
/// per R4), transcode it to a `samtools fastq`-equivalent temp FASTQ named
/// `<stem>.fastq` (so the downstream output stem is unchanged — R3), substitute
/// the temp path into the reads list (so BOTH the convert step and the
/// methylation-call re-read consume it — R2), and switch the format to FASTQ.
/// Emits a never-silent notice per transcoded input.
///
/// A uBAM read input is **auto-detected** (magic byte) and, from its FLAGs,
/// classified single- vs paired-end:
/// - **Single-end uBAM** → transcoded to one temp FASTQ; the reads list entry is
///   substituted in place (SingleEnd layout preserved).
/// - **Paired-end uBAM** (a single collated file, `0x1`) → split into R1/R2 temp
///   FASTQs and the layout is **switched SingleEnd → PairedEnd** (the user passes
///   one positional file; we recover the mates, equivalent to `samtools fastq -1/-2`).
///
/// Mixing a paired uBAM with other inputs fails loud; a uBAM supplied via `-1`/`-2`
/// fails loud (pass the collated PE uBAM positionally instead); uBAM + `--fasta`
/// is rejected (BAM carries qualities → FASTQ).
///
/// Each transcode goes into its OWN subdir `<temp_dir>/.bismark_ubam/<pid>.<i>/` so
/// the temp keeps the `<stem>` basename (preserving the output stem, R3) yet two
/// same-basename uBAMs, or two concurrent runs sharing a temp dir, can't collide.
/// Returns the created subdirs for the caller to clean up after the pipeline; on a
/// transcode failure the subdirs made so far are removed here.
/// An alternative (non-FASTQ/FASTA) read-input backend: a binary format that is
/// detected, then **transcoded to a temp FASTQ** and fed to the byte-frozen
/// convert→align→merge pipeline. uBAM (#1026/#1027) is the first; BINSEQ the
/// second. The shared resolver [`resolve_alt_inputs`] owns the SE/PE
/// classification, the per-input temp subdir + cleanup, the SingleEnd→PairedEnd
/// switch, and the fail-loud guards — so every backend behaves identically; a
/// backend only supplies detection + the transcode.
trait InputDecoder {
    /// Does `path` belong to this backend? Backends must be mutually exclusive
    /// and must never match a FASTQ/FASTA file (uBAM = BAM magic byte; BINSEQ =
    /// `.vbq`/`.cbq`/`.bq` extension — disjoint).
    fn detect(&self, path: &Path) -> bool;
    /// Single- vs paired-end (peek; a paired input is auto-split into mates).
    fn is_paired(&self, path: &Path) -> Result<bool>;
    /// Transcode a single-end input → one temp FASTQ named `<stem>.fastq`.
    fn transcode_se(&self, path: &Path, temp_dir: &Path) -> Result<PathBuf>;
    /// Transcode a paired-end input → (R1, R2) temp FASTQs `<stem>_1/2.fastq`.
    fn transcode_pe(&self, path: &Path, temp_dir: &Path) -> Result<(PathBuf, PathBuf)>;
    /// Human label for notices/errors, e.g. "unaligned BAM" / "BINSEQ".
    fn label(&self) -> &'static str;
    /// The reference decode tool named in the notice (the `samtools fastq` analog).
    fn decode_tool(&self) -> &'static str;
    /// Per-input temp subdir name (internal; does not affect output naming).
    fn subdir(&self) -> &'static str;
}

/// uBAM backend — thin adapter over [`ubam`] (#1026 SE / #1027 PE).
struct UbamDecoder;
impl InputDecoder for UbamDecoder {
    fn detect(&self, path: &Path) -> bool {
        ubam::is_bam_input(path)
    }
    fn is_paired(&self, path: &Path) -> Result<bool> {
        ubam::is_paired(path)
    }
    fn transcode_se(&self, path: &Path, temp_dir: &Path) -> Result<PathBuf> {
        ubam::transcode_ubam_to_fastq_se(path, temp_dir)
    }
    fn transcode_pe(&self, path: &Path, temp_dir: &Path) -> Result<(PathBuf, PathBuf)> {
        ubam::transcode_ubam_to_fastq_pe(path, temp_dir)
    }
    fn label(&self) -> &'static str {
        "unaligned BAM/CRAM"
    }
    fn decode_tool(&self) -> &'static str {
        "samtools fastq"
    }
    fn subdir(&self) -> &'static str {
        ".bismark_ubam"
    }
}

/// BINSEQ backend — thin adapter over [`binseq_decode`] (#1025 Phase 2 `.vbq`,
/// Phase 3a `.cbq`). Decodes Arc Institute `.vbq` and `.cbq` files; `.bq` is
/// detected then rejected fail-loud (D2 — no per-read quality/names). Detection is
/// feature-independent so a build without the `binseq-input` feature still rejects a
/// BINSEQ input never-silently.
struct BinseqDecoder;
impl InputDecoder for BinseqDecoder {
    fn detect(&self, path: &Path) -> bool {
        binseq_decode::is_binseq_input(path)
    }
    fn is_paired(&self, path: &Path) -> Result<bool> {
        binseq_decode::is_paired(path)
    }
    fn transcode_se(&self, path: &Path, temp_dir: &Path) -> Result<PathBuf> {
        binseq_decode::transcode_binseq_to_fastq_se(path, temp_dir)
    }
    fn transcode_pe(&self, path: &Path, temp_dir: &Path) -> Result<(PathBuf, PathBuf)> {
        binseq_decode::transcode_binseq_to_fastq_pe(path, temp_dir)
    }
    fn label(&self) -> &'static str {
        "BINSEQ"
    }
    fn decode_tool(&self) -> &'static str {
        "bqtools decode"
    }
    fn subdir(&self) -> &'static str {
        ".bismark_binseq"
    }
}

/// The alternative read-input backends, in detection order.
const ALT_INPUT_DECODERS: &[&dyn InputDecoder] = &[&UbamDecoder, &BinseqDecoder];

/// Whether a single-end `layout` is really paired-end: true when any positional input is
/// a paired binary input, which [`resolve_alt_inputs`] later splits into mates.
pub(crate) fn positional_input_is_paired(layout: &ReadLayout) -> Result<bool> {
    let ReadLayout::SingleEnd { reads } = layout else {
        return Ok(false);
    };
    for r in reads {
        let path = Path::new(r);
        if let Some(dec) = ALT_INPUT_DECODERS.iter().find(|d| d.detect(path))
            && dec.is_paired(path)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Detect alternative binary read inputs (uBAM, BINSEQ, …), transcode them to
/// temp FASTQ, and rewrite `config.layout` / `config.format` so the byte-frozen
/// pipeline runs unchanged. Returns the per-input temp subdirs to clean up after
/// the pipeline. Generalizes the Phase-1 uBAM resolver across backends.
fn resolve_alt_inputs(config: &mut RunConfig) -> Result<Vec<PathBuf>> {
    let decoders = ALT_INPUT_DECODERS;
    let temp_dir = config.output.temp_dir.clone();
    let is_fasta = matches!(config.format, ReadFormat::FastA);
    let mut temp_dirs: Vec<PathBuf> = Vec::new();
    let pid = std::process::id();
    let remove_dirs = |dirs: &[PathBuf]| {
        for d in dirs {
            let _ = std::fs::remove_dir_all(d);
        }
    };

    let decoder_idx = |path: &str| decoders.iter().position(|d| d.detect(Path::new(path)));

    // A positional paired input arrives as a SingleEnd layout (one file). A binary
    // input passed via -1/-2 is not the supported shape — fail loud.
    let reads = match &config.layout {
        ReadLayout::SingleEnd { reads } => reads.clone(),
        ReadLayout::PairedEnd { mates1, mates2 } => {
            if let Some(i) = mates1
                .iter()
                .chain(mates2.iter())
                .find_map(|f| decoder_idx(f))
            {
                return Err(AlignerError::Validation(format!(
                    "{} input via -1/-2 is not supported; pass a single positional file — a \
                     paired input is auto-detected and split into mates",
                    decoders[i].label()
                )));
            }
            return Ok(temp_dirs);
        }
    };

    // Classify each input: Some((decoder index, is_paired)) for a binary input, None for plain FASTQ.
    let mut classes: Vec<Option<(usize, bool)>> = Vec::with_capacity(reads.len());
    let mut any = false;
    let mut any_pe = false;
    for r in &reads {
        match decoder_idx(r) {
            Some(i) => {
                any = true;
                let pe = decoders[i].is_paired(Path::new(r))?;
                any_pe |= pe;
                classes.push(Some((i, pe)));
            }
            None => classes.push(None),
        }
    }
    if !any {
        return Ok(temp_dirs); // plain FASTQ/FASTA single-end — nothing to do.
    }
    if is_fasta {
        let i = classes.iter().flatten().next().unwrap().0;
        return Err(AlignerError::Validation(format!(
            "{} input is incompatible with --fasta/-f (it carries base qualities, so it \
             transcodes to FASTQ, not FASTA)",
            decoders[i].label()
        )));
    }

    if any_pe {
        // Paired-end: every input must be a paired input of the SAME backend (no mixing).
        let first = classes[0];
        let homogeneous = classes
            .iter()
            .all(|c| matches!((c, first), (Some((i, true)), Some((j, _))) if *i == j));
        if !homogeneous {
            return Err(AlignerError::Validation(
                "a paired-end binary input cannot be mixed with single-end, FASTQ, or \
                 other-format inputs in the same run"
                    .into(),
            ));
        }
        let dec = decoders[first.unwrap().0];
        let mut mates1 = Vec::with_capacity(reads.len());
        let mut mates2 = Vec::with_capacity(reads.len());
        for (i, r) in reads.iter().enumerate() {
            eprintln!(
                "Note: input '{r}' detected as a paired-end {} — splitting mates and transcoding \
                 to FASTQ (equivalent to `{} -1/-2`) before alignment.",
                dec.label(),
                dec.decode_tool()
            );
            let sub = temp_dir.join(dec.subdir()).join(format!("{pid}.{i}"));
            temp_dirs.push(sub.clone());
            let (r1, r2) = dec
                .transcode_pe(Path::new(r), &sub)
                .inspect_err(|_| remove_dirs(&temp_dirs))?;
            mates1.push(r1.to_string_lossy().into_owned());
            mates2.push(r2.to_string_lossy().into_owned());
        }
        config.layout = ReadLayout::PairedEnd { mates1, mates2 };
        config.format = ReadFormat::FastQ;
    } else {
        // Single-end: transcode each binary input; leave any plain FASTQ entries as-is.
        let mut new_reads = reads.clone();
        for (i, read) in new_reads.iter_mut().enumerate() {
            let Some((di, _)) = classes[i] else { continue };
            let dec = decoders[di];
            eprintln!(
                "Note: input '{read}' detected as {} — transcoding reads to FASTQ (equivalent to \
                 `{}`) before alignment.",
                dec.label(),
                dec.decode_tool()
            );
            let sub = temp_dir.join(dec.subdir()).join(format!("{pid}.{i}"));
            temp_dirs.push(sub.clone());
            let temp = dec
                .transcode_se(Path::new(read), &sub)
                .inspect_err(|_| remove_dirs(&temp_dirs))?;
            *read = temp.to_string_lossy().into_owned();
        }
        config.layout = ReadLayout::SingleEnd { reads: new_reads };
        config.format = ReadFormat::FastQ;
    }
    Ok(temp_dirs)
}

/// Whether the first record of `bam` has an `mk` tag masking at least `umi_len` 5' bases.
fn first_record_masks_umi(bam: &Path, umi_len: usize) -> Result<bool> {
    let mut reader = crate::io::BamReader::from_path_without_sort_check(bam)
        .map_err(|e| AlignerError::Validation(format!("consensus: open {}: {e}", bam.display())))?;
    let first =
        reader.records().next().transpose().map_err(|e| {
            AlignerError::Validation(format!("consensus: read {}: {e}", bam.display()))
        })?;
    Ok(first.is_some_and(
        |r| matches!(crate::io::tags::mk(r.inner().data()), Ok(Some((five, _))) if five >= umi_len),
    ))
}

/// `[#787]` Standalone duplex-consensus over one or more EXISTING 5-Base BAM(s), with NO
/// re-alignment. Loads the genome, infers PE/SE from the first BAM's first record, and runs
/// [`run_five_base_consensus`] over ALL the BAMs at once — families pair ACROSS files, so
/// passing every lane's per-read BAM yields a full-depth consensus from already-aligned data.
fn run_five_base_consensus_standalone(cli: &cli::Cli, command_line: &str) -> Result<()> {
    let bams = &cli.five_base_consensus_from_bam;
    if !cli.illumina_5base {
        return Err(AlignerError::Validation(
            "--five_base_consensus_from_bam requires --illumina_5base".into(),
        ));
    }
    let Some(genome_arg) = cli.genome.as_ref() else {
        return Err(AlignerError::Validation(
            "--five_base_consensus_from_bam requires --genome <folder>".into(),
        ));
    };
    let fastas = crate::aligner::discovery::discover_genome_fasta_only(genome_arg)?.fastas;
    let genome = read_genome_into_memory(&fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, command_line);

    // Infer PE/SE from the first mapped record of the first BAM (FLAG 0x1 = paired).
    let mut probe = crate::io::BamReader::from_path_without_sort_check(&bams[0]).map_err(|e| {
        AlignerError::Validation(format!("consensus: open {}: {e}", bams[0].display()))
    })?;
    let paired_end = probe
        .records()
        .next()
        .transpose()
        .map_err(|e| {
            AlignerError::Validation(format!("consensus: read {}: {e}", bams[0].display()))
        })?
        .map(|r| u16::from(r.inner().flags()) & 0x1 != 0)
        .unwrap_or(false);

    if !paired_end {
        return Err(AlignerError::Validation(format!(
            "5-Base consensus is paired-end only: {} looks single-end (FLAG 0x1 unset). \
             5-Base is a paired-end library.",
            bams[0].display()
        )));
    }

    if cli.five_base_umi_len > 0 {
        for bam in bams {
            if !first_record_masks_umi(bam, cli.five_base_umi_len)? {
                eprintln!(
                    "Warning: {} has no mk tag masking a {}-base inline UMI, so the consensus counts \
                     those bases; re-align it with this version to mask them.",
                    bam.display(),
                    cli.five_base_umi_len
                );
            }
        }
    }

    let umi_swap = if cli.five_base_umi_qname {
        Some(crate::aligner::five_base_duplex::UmiSwap::DualPlus)
    } else if cli.five_base_umi_len > 0 {
        Some(crate::aligner::five_base_duplex::UmiSwap::RevComp)
    } else {
        None
    };

    let out_dir = cli.output_dir.clone().unwrap_or_else(|| PathBuf::from("."));
    std::fs::create_dir_all(&out_dir).map_err(|e| {
        AlignerError::Validation(format!(
            "consensus: output directory {}: {e}",
            out_dir.display()
        ))
    })?;
    let out_path = out_dir.join("five_base_consensus.bam");
    let simplex_path = out_dir.join("five_base_simplex.bam");

    let paths: Vec<&Path> = bams.iter().map(PathBuf::as_path).collect();
    // #1104: the default-mode notice is byte-frozen; non-default modes get their own.
    if cli.five_base_emit_multiplicity == cli::EmitMultiplicity::Duplex {
        eprintln!(
            "Note: 5-Base consensus-from-BAM over {} file(s) (PE); no re-alignment. Output: {}",
            paths.len(),
            out_path.display()
        );
    } else {
        eprintln!(
            "Note: 5-Base consensus-from-BAM over {} file(s) (PE, emit multiplicity: {}); no \
             re-alignment.",
            paths.len(),
            cli.five_base_emit_multiplicity.as_str()
        );
    }
    let outputs = match cli.five_base_emit_multiplicity {
        cli::EmitMultiplicity::Duplex => EmitPaths::Duplex(&out_path),
        cli::EmitMultiplicity::Simplex => EmitPaths::Simplex(&simplex_path),
        cli::EmitMultiplicity::Both => EmitPaths::Both {
            duplex: &out_path,
            simplex: &simplex_path,
        },
    };
    run_five_base_consensus(
        &genome,
        &refid,
        &paths,
        outputs,
        &header,
        umi_swap,
        cli.five_base_min_mapq,
    )
}

/// `[#1095]` Render a `RecordBuf`'s CIGAR back to its SAM text form, which is what
/// [`output::make_mismatch_string`] and [`methylation::parse_cigar`] both take.
fn cigar_to_string(rec: &noodles_sam::alignment::RecordBuf) -> String {
    use noodles_sam::alignment::record::cigar::op::Kind;
    let mut s = String::new();
    for op in rec.cigar().as_ref() {
        let c = match op.kind() {
            Kind::Match => 'M',
            Kind::Insertion => 'I',
            Kind::Deletion => 'D',
            Kind::SoftClip => 'S',
            Kind::Skip => 'N',
            Kind::HardClip => 'H',
            Kind::Pad => 'P',
            Kind::SequenceMatch => '=',
            Kind::SequenceMismatch => 'X',
        };
        s.push_str(&op.len().to_string());
        s.push(c);
    }
    s
}

/// `[#1095]` Re-encode existing 5-Base BAM(s) into bisulfite convention — no re-alignment,
/// **no genome**. See [`crate::aligner::five_base_bisulfite`] for the per-record algorithm.
///
/// Reads via raw `noodles_bam::io::Reader` rather than [`crate::io::BamReader`], which
/// silently drops unmapped reads and requires Bismark tags at the reader: this path must copy
/// non-Bismark-shaped records through verbatim so the output stays a faithful sibling of its
/// input.
fn run_five_base_bisulfite_standalone(cli: &cli::Cli, command_line: &str) -> Result<()> {
    use crate::aligner::five_base_bisulfite::{XgStrand, reencode};
    use noodles_sam::alignment::RecordBuf;
    use noodles_sam::alignment::record::data::field::Tag;
    use noodles_sam::alignment::record_buf::Sequence;
    use noodles_sam::alignment::record_buf::data::field::Value;
    use noodles_sam::header::record::value::map::program::tag::{
        COMMAND_LINE, PREVIOUS_PROGRAM_ID, VERSION,
    };

    if !cli.illumina_5base {
        return Err(AlignerError::Validation(
            "--five_base_bisulfite_bam requires --illumina_5base or --taps (it is a 5-Base \
             interop shim; on bisulfite input the re-encode is a no-op by construction)"
                .into(),
        ));
    }
    let label = config::FiveBaseChemistry::of(cli).label();

    let out_dir = cli.output_dir.clone().unwrap_or_else(|| PathBuf::from("."));
    std::fs::create_dir_all(&out_dir).map_err(|e| {
        AlignerError::Validation(format!(
            "bisulfite: --output_dir {}: {e}",
            out_dir.display()
        ))
    })?;

    for bam in &cli.five_base_bisulfite_bam {
        let mut reader = noodles_bam::io::Reader::new(std::io::BufReader::new(
            std::fs::File::open(bam).map_err(|e| {
                AlignerError::Validation(format!("bisulfite: open {}: {e}", bam.display()))
            })?,
        ));
        // Naming the file matters here: a SAM or CRAM input fails inside BGZF with a bare
        // "failed to fill whole buffer".
        let in_header = reader.read_header().map_err(|e| {
            AlignerError::Validation(format!(
                "bisulfite: {} is not a readable BAM: {e}. SAM/CRAM input is not supported \
                 here — convert it with `samtools view -b` first.",
                bam.display()
            ))
        })?;

        // Copy the input header and append our own @PG. It needs a DISTINCT id: the input
        // already carries `ID:Bismark`, and duplicate @PG IDs are invalid SAM.
        let mut header = in_header.clone();
        let mut prog = noodles_sam::header::record::value::Map::<
            noodles_sam::header::record::value::map::Program,
        >::default();
        // Chain onto the first program in the header. NOTE: noodles owns the `@PG` chain and
        // re-links it on serialisation, so a later program's `PP` ends up pointing at this
        // node regardless of what we ask for — e.g. an input's `@PG ID:samtools PP:Bismark`
        // comes out as `PP:bismark-five-base-bisulfite`. The chain stays internally
        // consistent but no longer reflects the true running order. Metadata only; nothing in
        // Bismark or `bam2pat` walks `PP`. Do not "fix" it by dropping the `@PG` — a BAM whose
        // SEQ has been re-encoded must carry a record that it was.
        if let Some(first) = in_header.programs().as_ref().keys().next() {
            prog.other_fields_mut()
                .insert(PREVIOUS_PROGRAM_ID, first.clone());
        }
        prog.other_fields_mut().insert(
            VERSION,
            bstr::BString::from(crate::aligner::BISMARK_VERSION.as_bytes()),
        );
        prog.other_fields_mut().insert(
            COMMAND_LINE,
            bstr::BString::from(format!("\"bismark {command_line}\"").into_bytes()),
        );
        header.programs_mut().as_mut().insert(
            bstr::BString::from(&b"bismark-five-base-bisulfite"[..]),
            prog,
        );

        let stem = bam
            .file_stem()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| "input".to_string());
        let out_path = out_dir.join(format!("{stem}.bisulfite.bam"));
        let report_path = out_dir.join(format!("{stem}.bisulfite_report.txt"));
        eprintln!(
            ">>> Re-encoding {} into bisulfite convention -> {} <<<",
            bam.display(),
            out_path.display()
        );

        // Every failure from here on must remove the partial output. `BamWriter`'s `Drop`
        // writes the BGZF EOF marker, so a leftover file passes `samtools quickcheck` and
        // would be taken for a finished conversion — while the error text says it was
        // refused. Wrapping the fallible section means `?` lands here and the cleanup below
        // runs on EVERY error path, including a mid-stream per-record failure.
        #[allow(clippy::type_complexity)]
        let converted = (|| -> Result<(u64, u64, u64, u64, u64, u64)> {
            let mut writer = crate::io::BamWriter::from_path(&out_path, header).map_err(|e| {
                AlignerError::Validation(format!("bisulfite: open {}: {e}", out_path.display()))
            })?;
            let (mut n_read, mut n_conv, mut n_pass) = (0u64, 0u64, 0u64);
            let (mut letters, mut flipped, mut masked) = (0u64, 0u64, 0u64);
            let mut warned_secondary = false;

            for rec in reader.record_bufs(&in_header) {
                let mut rec: RecordBuf = rec?;
                n_read += 1;
                let flags = u16::from(rec.flags());

                // Unmapped / secondary / supplementary: copy verbatim. Bismark writes unmapped
                // reads to FASTQ rather than the BAM and filters secondaries upstream, so these
                // arise only from third-party input — but dropping them would silently change
                // the record set.
                if flags & 0x4 != 0 || flags & 0x100 != 0 || flags & 0x800 != 0 {
                    if flags & (0x100 | 0x800) != 0 && !warned_secondary {
                        eprintln!(
                            "Warning: {} contains secondary/supplementary alignments; they are \
                         copied through unchanged (Bismark does not emit them).",
                            bam.display()
                        );
                        warned_secondary = true;
                    }
                    writer
                        .write_raw_record(&rec)
                        .map_err(|e| AlignerError::Validation(format!("bisulfite: write: {e}")))?;
                    n_pass += 1;
                    continue;
                }

                let qname = rec
                    .name()
                    .map(|n| String::from_utf8_lossy(n.as_ref()).into_owned())
                    .unwrap_or_else(|| "<unnamed>".to_string());
                let ctx = |what: &str| {
                    AlignerError::Validation(format!(
                        "bisulfite: {} record {qname}: {what}. This does not look like a Bismark \
                     BAM — the converter reads XM/XR/XG/MD/NM.",
                        bam.display()
                    ))
                };

                let data = rec.data();
                let xm = crate::io::tags::xm(data)
                    .map_err(|e| ctx(&format!("{e}")))?
                    .to_vec();
                // XR is not used by the re-encode but its absence means the record was not
                // produced by Bismark, so require it rather than proceed on a guess.
                crate::io::tags::xr(data).map_err(|e| ctx(&format!("{e}")))?;
                let xg_raw = crate::io::tags::xg(data)
                    .map_err(|e| ctx(&format!("{e}")))?
                    .to_vec();
                let md_old = crate::io::tags::md(data)
                    .map_err(|e| ctx(&format!("{e}")))?
                    .map(|m| String::from_utf8_lossy(m).into_owned())
                    .ok_or_else(|| ctx("no MD tag; the reference cannot be reconstructed"))?;
                let nm_old = crate::io::tags::nm(data)
                    .map_err(|e| ctx(&format!("{e}")))?
                    .ok_or_else(|| ctx("no NM tag"))? as i64;

                let xg = XgStrand::from_tag(&xg_raw, &qname)
                    .map_err(|e| AlignerError::Validation(format!("bisulfite: {e}")))?;
                let cigar = cigar_to_string(&rec);
                let seq: Vec<u8> = rec.sequence().as_ref().to_vec();

                let out = reencode(&seq, &xm, xg, &cigar, &md_old, nm_old, &qname)
                    .map_err(|e| AlignerError::Validation(format!("bisulfite: {e}")))?;

                letters += u64::from(out.letters);
                flipped += u64::from(out.flipped);
                masked += u64::from(out.masked);

                *rec.sequence_mut() = Sequence::from(out.seq);
                // `Data::insert` replaces in place and preserves field order, so overwriting
                // NM/MD cannot reorder the tag block.
                rec.data_mut()
                    .insert(Tag::from(*b"NM"), Value::from(out.nm as i32));
                rec.data_mut().insert(
                    Tag::from(*b"MD"),
                    Value::String(bstr::BString::from(out.md)),
                );
                writer
                    .write_raw_record(&rec)
                    .map_err(|e| AlignerError::Validation(format!("bisulfite: write: {e}")))?;
                n_conv += 1;
            }
            writer
                .finish()
                .map_err(|e| AlignerError::Validation(format!("bisulfite: finish: {e}")))?;

            // An input whose every record was copied verbatim yields an output that is just a copy.
            // Succeeding there would hand the user a file they believe is converted — the exact
            // silent no-op this feature exists to avoid. An entirely EMPTY BAM is different and is
            // allowed through below (there is nothing to be wrong about).
            if n_read > 0 && n_conv == 0 {
                return Err(AlignerError::Validation(format!(
                    "bisulfite: {} contained {n_read} record(s) but none could be re-encoded — all \
                 were unmapped, secondary or supplementary. The output would be a copy of the \
                 input. Is this an aligned Bismark BAM? (An unaligned uBAM has no XM tag.)",
                    bam.display()
                )));
            }

            // The flip rate is a hard discriminator on the FILE: exactly 1.0 for 5-Base input and
            // 0.0 for bisulfite, because every letter position necessarily flips under inversion.
            // Anything in between means a mixed or already-partly-converted input.
            let rate = if letters == 0 {
                0.0
            } else {
                flipped as f64 / letters as f64
            };
            if letters > 0 && flipped != 0 && flipped != letters {
                return Err(AlignerError::Validation(format!(
                    "bisulfite: {} has a methylation-call flip rate of {rate:.6} ({flipped} of \
                 {letters} calls). It must be exactly 0 (already bisulfite convention) or 1 \
                 ({label}). A value in between means the input is mixed or partly converted; \
                 refusing rather than writing a file that is half one convention and half the \
                 other.",
                    bam.display()
                )));
            }

            Ok((n_read, n_conv, n_pass, letters, flipped, masked))
        })();
        let (n_read, n_conv, n_pass, letters, flipped, masked) = match converted {
            Ok(v) => v,
            Err(e) => {
                // Best-effort: a leftover file is the failure mode being fixed, so removal
                // failing is worth saying out loud rather than swallowing.
                for stale in [&out_path, &report_path] {
                    match std::fs::remove_file(stale) {
                        Ok(()) => {}
                        // Never created (e.g. the writer itself failed to open) — nothing to do.
                        Err(rm) if rm.kind() == std::io::ErrorKind::NotFound => {}
                        Err(rm) => eprintln!(
                            "Warning: could not remove the partial output {}: {rm}. Delete it \
                             by hand — it is NOT a completed conversion.",
                            stale.display()
                        ),
                    }
                }
                return Err(e);
            }
        };
        let rate = if letters == 0 {
            0.0
        } else {
            flipped as f64 / letters as f64
        };

        let convention = if letters == 0 {
            "no methylation calls".to_string()
        } else if flipped == 0 {
            format!("already bisulfite convention (input was NOT {label}) — output is unchanged")
        } else {
            format!("{label} input, re-encoded to bisulfite convention")
        };
        let report = format!(
            "Bismark {label} -> bisulfite-convention re-encode ({})\n\n\
             input BAM\t{}\n\
             output BAM\t{}\n\n\
             records read\t{n_read}\n\
             records re-encoded\t{n_conv}\n\
             records copied verbatim (unmapped/secondary)\t{n_pass}\n\n\
             methylation calls\t{letters}\n\
             bases flipped\t{flipped}\n\
             flip rate\t{rate:.6}\n\
             no-call cytosines masked to N\t{masked}\n\n\
             verdict\t{convention}\n",
            crate::aligner::BISMARK_VERSION,
            bam.display(),
            out_path.display(),
        );
        std::fs::write(&report_path, &report).map_err(|e| {
            AlignerError::Validation(format!("bisulfite: write {}: {e}", report_path.display()))
        })?;
        eprint!("{report}");

        if masked > 0 {
            eprintln!(
                "Note: {masked} no-call cytosine(s) were masked to N. This input appears to \
                 have been produced with --five_base_baseq: those positions keep the raw \
                 {label} base in SEQ, which downstream SEQ-reading tools would score with \
                 INVERTED polarity. N makes them a no-call instead."
            );
        }
        eprintln!(
            "Note: the output is READ-ORDER. `wgbs_tools bam2pat` refuses a BAM whose @HD is \
             not SO:coordinate, so sort and index it first:\n  \
             samtools sort -o {0}.sorted.bam {0} && samtools index {0}.sorted.bam\n  \
             wgbstools bam2pat --genome <genome> {0}.sorted.bam\n\
             The genome you aligned against must use the SAME chromosome naming as your \
             `wgbstools init_genome` (so chr1, not 1). A total mismatch fails early and \
             loudly; a PARTIAL one silently drops the contigs that do not match.",
            out_path.display()
        );
        eprintln!(
            "Note: SEQ in {} no longer matches the sequencer, and genuine C>T variants are \
             encoded as methylation. Never use it as the primary BAM or for variant calling.",
            out_path.display()
        );
    }
    Ok(())
}

/// Dispatch the convert→align→merge pipeline. SE and PE each fold all library
/// types (directional/non-directional/pbat) AND both input formats (FastQ +
/// FastA, Phase 9a) into the generalized `run_se`/`run_pe`. Phase 9b routes
/// `--multicore`/`--parallel N`: N > 1 → the order-preserving contiguous-chunk
/// fan-out (`parallel::run_*_multicore`); N == 1 (default) → the direct path here.
fn pipeline(config: &RunConfig) -> Result<()> {
    // Phase 9b: `--multicore`/`--parallel N` (N > 1) takes the order-preserving
    // contiguous-chunk fan-out; N == 1 (the default) takes the proven single-core
    // direct path — byte-identical by construction (PLAN §3.1).
    let n = config.multicore;
    // #787 Illumina 5-Base: a distinct path that aligns to the UNCONVERTED genome
    // (no C->T read conversion) and inverts the methylation call. Guarded at resolve()
    // to directional + minimap2 + single-instance, so it short-circuits here (PE only).
    if config.five_base {
        match &config.layout {
            // 5-Base single-end is rejected at config::resolve(); never reached here.
            ReadLayout::SingleEnd { .. } => {
                unreachable!("5-Base single-end is rejected at config::resolve()")
            }
            ReadLayout::PairedEnd { mates1, mates2 } => {
                return run_pe_five_base(config, mates1, mates2);
            }
        }
    }
    match &config.layout {
        ReadLayout::SingleEnd { reads } => {
            if config.combined_index {
                // v2 opt-in combined-index path (SE only; --multicore rejected at
                // resolve, so this is always the single-core branch). Directional =
                // one C→T pass (OT/OB); non-dir = two passes (C→T + G→A) + 4-strand
                // union; pbat = one G→A pass (CTOT/CTOB).
                if config.combined_index_single_pass {
                    // model (b): single-pass tagged non-dir. The scope guard
                    // (`reject_combined_index_unsupported`) guarantees the library is
                    // NonDirectional whenever this flag is set.
                    run_se_combined_nondir_tagged(config, reads)
                } else {
                    match config.library {
                        // #1018: non-directional combined now defaults to the SEQUENTIAL
                        // model (byte-identical to parallel model (a), ~half the peak RSS);
                        // `--combined_index_parallel` opts back into the concurrent model (a).
                        // (`--combined_index_sequential` selects this default and needs no
                        // branch — it is not carried on RunConfig.)
                        LibraryType::NonDirectional if config.combined_index_parallel => {
                            run_se_combined_nondir(config, reads)
                        }
                        LibraryType::NonDirectional => {
                            run_se_combined_nondir_sequential(config, reads)
                        }
                        LibraryType::Pbat => run_se_combined_pbat(config, reads),
                        LibraryType::Directional => run_se_combined(config, reads),
                    }
                }
            } else if use_se_inprocess_rammap(config) {
                // #995: the in-process rammap backend short-circuits to the SINGLE-process
                // `run_se` regardless of `--multicore N`. The parallelism is intra-process (a
                // shared rayon pool sized by N, inside the stream); routing it through the
                // fork model (`parallel::run_se_multicore`) would reload the index per worker
                // — the RAM blowup Phase 2 avoided. Reuses the ONE selection predicate (so the
                // routing, the notice, and the `process_se_chunk` branch can't disagree).
                run_se(config, reads)
            } else if n > 1 {
                parallel::run_se_multicore(config, reads, n)
            } else {
                run_se(config, reads)
            }
        }
        ReadLayout::PairedEnd { mates1, mates2 } => {
            if config.combined_index {
                // v2.x opt-in PE combined-index path. The scope guard
                // (`reject_combined_index_unsupported`) restricts --multicore to the
                // default parallel model (a); the low-RAM flags are NON-DIRECTIONAL-only.
                // single_pass (model b) is Bowtie 2-only (tag-RNG); sequential is Bowtie 2
                // OR HISAT2 (v2.x Phase 7 — faithful + aligner-agnostic). As in the SE arm,
                // the low-RAM flags are checked BEFORE the library match (Phase 6):
                //  - single_pass  → ONE PE pass over conversion-tagged interleaved reads
                //    (model b; non-faithful, one index load). Guaranteed non-dir Bowtie 2.
                //  - sequential   → model (a)'s two PE passes run ONE AT A TIME (faithful,
                //    byte-identical to model (a); one index resident at a time). Non-dir
                //    Bowtie 2 or HISAT2 — spawns whichever `config.aligner` resolves.
                //  - else by library: Directional → one both-strands C→T pass → OT/OB;
                //    NonDirectional → two both-strands passes (C→T + G→A) → 4 strands,
                //    parallel model (a); Pbat → one both-strands G→A pass → CTOT/CTOB (the
                //    non-dir G→A half standalone).
                if config.combined_index_single_pass {
                    run_pe_combined_nondir_tagged(config, mates1, mates2)
                } else {
                    match config.library {
                        LibraryType::Directional => run_pe_combined(config, mates1, mates2),
                        // #1018: non-dir PE combined now defaults to the SEQUENTIAL model
                        // (byte-identical to parallel model (a), ~half the peak RSS);
                        // `--combined_index_parallel` opts back into the concurrent model (a).
                        LibraryType::NonDirectional if config.combined_index_parallel => {
                            run_pe_combined_nondir(config, mates1, mates2)
                        }
                        LibraryType::NonDirectional => {
                            run_pe_combined_nondir_sequential(config, mates1, mates2)
                        }
                        LibraryType::Pbat => run_pe_combined_pbat(config, mates1, mates2),
                    }
                }
            } else if n > 1 {
                parallel::run_pe_multicore(config, mates1, mates2, n)
            } else {
                run_pe(config, mates1, mates2)
            }
        }
    }
}

/// Which bisulfite index a spawned instance reads (`BS_CT` vs `BS_GA`).
#[derive(Clone, Copy)]
enum IndexChoice {
    Ct,
    Ga,
}

/// SE C→T conversion, format-dispatched (FastQ 4-line vs FastA 2-line, Phase 9a).
fn convert_se_ct(
    fasta: bool,
    path: &Path,
    td: &Path,
    opts: &convert::ConvertOptions,
) -> Result<convert::ConvertedReads> {
    if fasta {
        convert::bisulfite_convert_fasta_se(path, td, opts)
    } else {
        convert::bisulfite_convert_fastq_se(path, td, opts)
    }
}

/// SE G→A conversion, format-dispatched.
fn convert_se_ga(
    fasta: bool,
    path: &Path,
    td: &Path,
    opts: &convert::ConvertOptions,
) -> Result<convert::ConvertedReads> {
    if fasta {
        convert::bisulfite_convert_fasta_se_ga(path, td, opts)
    } else {
        convert::bisulfite_convert_fastq_se_ga(path, td, opts)
    }
}

/// Library-aware PE per-mate conversion, format-dispatched (Phase 9a).
fn convert_pe_kind(
    fasta: bool,
    path: &Path,
    td: &Path,
    opts: &convert::ConvertOptions,
    read_number: u8,
    kind: convert::ConvKind,
) -> Result<convert::ConvertedReads> {
    if fasta {
        convert::bisulfite_convert_fasta_pe_kind(path, td, opts, read_number, kind)
    } else {
        convert::bisulfite_convert_fastq_pe_kind(path, td, opts, read_number, kind)
    }
}

/// Convert one pair's `(mate, kind)` list to temp files, in order. Mates with equal file
/// names get the mate number in their temp names ([`convert::ConvertOptions::for_pair`]).
fn convert_pe_pair(
    fasta: bool,
    read_1: &Path,
    read_2: &Path,
    td: &Path,
    opts: &convert::ConvertOptions,
    needed: &[(u8, convert::ConvKind)],
) -> Result<Vec<convert::ConvertedReads>> {
    let opts = opts.for_pair(read_1, read_2);
    let mut converted = Vec::with_capacity(needed.len());
    for &(mate, kind) in needed {
        let input = if mate == 1 { read_1 } else { read_2 };
        converted.push(convert_pe_kind(fasta, input, td, &opts, mate, kind)?);
    }
    let paths: Vec<&Path> = converted.iter().map(|cr| cr.path.as_path()).collect();
    convert::reject_shared_temp_path(read_1, read_2, &paths)?;
    Ok(converted)
}

/// Convert the per-mode SE temp file(s) (Perl `biTransformFastQFiles` 5489–5651 /
/// `biTransformFastAFiles` 5169–5306): directional = `[C→T]`, pbat = `[G→A]`,
/// non-directional = `[C→T, G→A]` (in that order — the [`se_instance_plan`] file
/// indices key off it). Format-dispatched FastQ vs FastA (Phase 9a).
fn convert_se_files(
    config: &RunConfig,
    read_file: &str,
    opts: &convert::ConvertOptions,
) -> Result<Vec<convert::ConvertedReads>> {
    let path = Path::new(read_file);
    let td = &config.output.temp_dir;
    let fasta = matches!(config.format, ReadFormat::FastA);
    se_conv_kinds(config.library)
        .iter()
        .map(|&kind| match kind {
            convert::ConvKind::Ct => convert_se_ct(fasta, path, td, opts),
            convert::ConvKind::Ga => convert_se_ga(fasta, path, td, opts),
        })
        .collect()
}

/// The per-mode SE converted set, in the order [`se_instance_plan`]'s file index
/// keys off: directional `[C→T]`, pbat `[G→A]`, non-directional `[C→T, G→A]`.
/// Shared by the file path ([`convert_se_files`]) and the streaming path so they
/// agree on that order.
fn se_conv_kinds(library: LibraryType) -> &'static [convert::ConvKind] {
    use convert::ConvKind::{Ct, Ga};
    match library {
        LibraryType::Directional => &[Ct],
        LibraryType::Pbat => &[Ga],
        LibraryType::NonDirectional => &[Ct, Ga],
    }
}

/// The per-mode SE instance plan (Perl `@fhs` templates `reset_counters_and_fhs`
/// 7153–7242 + the input assignment 519–546 + the `--norc`/`--nofw` name rule
/// 6873). Each tuple is `(orientation, index, converted-file-index)` in **Bismark
/// slot order** so the merge's `enumerate` index equals the Perl `@fhs` index.
/// The file index points into [`convert_se_files`]'s output.
fn se_instance_plan(library: LibraryType) -> Vec<(Orientation, IndexChoice, usize)> {
    use IndexChoice::{Ct, Ga};
    use Orientation::{Nofw, Norc};
    match library {
        // directional: s0 CTreadCTgenome (CT/--norc), s1 CTreadGAgenome (GA/--nofw);
        // both read the C→T file. pbat=false; reject gated off.
        LibraryType::Directional => vec![(Norc, Ct, 0), (Nofw, Ga, 0)],
        // pbat: s0 GAreadCTgenome (CT/--nofw), s1 GAreadGAgenome (GA/--norc); both
        // read the G→A file. The +2 index modifier (extraction) lifts slots 0/1 →
        // effective 2/3 (CTOT/CTOB). Orientation FLIPS vs directional.
        LibraryType::Pbat => vec![(Nofw, Ct, 0), (Norc, Ga, 0)],
        // non-dir: s0 CT/--norc & s1 GA/--nofw read the C→T file (idx 0); s2 CT/--nofw
        // & s3 GA/--norc read the G→A file (idx 1). All four kept (no rejection).
        LibraryType::NonDirectional => {
            vec![(Norc, Ct, 0), (Nofw, Ga, 0), (Nofw, Ct, 1), (Norc, Ga, 1)]
        }
    }
}

/// How to name `--temp_dir` in a diagnostic: it defaults to the empty path
/// (meaning "beside the output"), which would otherwise print as nothing.
fn temp_dir_label(temp_dir: &Path) -> String {
    if temp_dir.as_os_str().is_empty() {
        "the current directory".to_string()
    } else {
        temp_dir.display().to_string()
    }
}

/// The conversion banner label for a substitution kind; the streaming path's
/// equivalent of [`conv_label`], which needs a file name.
fn conv_label_for(kind: convert::ConvKind) -> &'static str {
    match kind {
        convert::ConvKind::Ct => "C->T",
        convert::ConvKind::Ga => "G->A",
    }
}

/// [`conv_label_for`] for a streamed conversion pass.
fn conv_label_for_shape(shape: stream::ConvShape) -> &'static str {
    match shape {
        stream::ConvShape::Plain(kind) => conv_label_for(kind),
        stream::ConvShape::Tagged { .. } => "conversion-tagged",
    }
}

/// What the streaming banners call a conversion pass.
fn streamed_version_label(shape: stream::ConvShape) -> String {
    match shape {
        stream::ConvShape::Plain(kind) => format!("{} converted version", conv_label_for(kind)),
        stream::ConvShape::Tagged { .. } => "conversion-tagged interleaved version".to_string(),
    }
}

/// The conversion banner label for a converted temp file (`C->T`/`G->A`), derived
/// from its filename stem. STDERR only (not byte-gated).
fn conv_label(name: &str) -> &'static str {
    if name.contains("_G_to_A") {
        "G->A"
    } else {
        "C->T"
    }
}

/// Process one SE input — a whole read file (single-core / `--parallel 1`) or one
/// contiguous chunk subset (`--parallel N`, Phase 9b): convert the per-mode temp
/// file(s) (1 for directional/pbat, 2 for non-directional), spawn the 2/4 Bowtie 2
/// instances per the [`se_instance_plan`], and drive the lockstep merge into the
/// (already-open) `sinks`, accumulating `counters`. Returns the converted temp
/// file(s) so the caller can clean them up. The report is **not** written here —
/// the caller (`run_se` for N==1, or [`parallel`]'s ordered merge for N>1) owns it.
/// `genome`/`refid` are borrowed read-only (so a Phase-9b worker can share them
/// across `std::thread::scope` without `Arc`).
fn process_se_chunk(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    let bt2 = &config.detected_aligner.path;
    let read_file = input.to_string_lossy();
    // The in-process rammap backend takes the converted reads in memory, not a FIFO.
    #[cfg(feature = "rammap-inprocess")]
    if use_se_inprocess_rammap(config) && config.stream_converted.enabled {
        return process_se_chunk_inprocess(config, genome, refid, input, opts, sinks, counters);
    }
    // Stream the converted reads into the aligner when the run supports it.
    if config.stream_converted.enabled {
        return process_se_chunk_streamed(config, genome, refid, input, opts, sinks, counters);
    }
    // Phase 2/8: convert the per-mode temp file(s). Both/all instances read this set.
    let converted = convert_se_files(config, &read_file, opts)?;
    for cr in &converted {
        eprintln!(
            "Created {} converted version of {read_file} -> {} ({} sequences)",
            conv_label(&cr.name),
            cr.path.display(),
            cr.count
        );
    }
    // Phase 2 (epic 06152026; #995; rev2 Alt-1): when the in-process rammap backend is
    // compiled in and selected (SE FastQ `--rammap` by DEFAULT, unless `--rammap_subprocess`),
    // drive the merge over `Arc<rammap::Aligner>`-backed streams (each converted `.mmi` loaded
    // ONCE, shared across the 2/4 instances) instead of spawning 2/4 rammap subprocesses.
    // The streams map their reads in PARALLEL on a shared pool (sized by
    // `config.rammap_inprocess_threads`, rev2); `drive_merge` is generic over `SamStream`; the
    // merge / XM / output arm is
    // byte-frozen. Reached only via the single-process `run_se` (the `pipeline()`
    // short-circuit routes the in-process rammap path here for ANY `--multicore N`). Only
    // FastA falls through to the subprocess path (the stream is FastQ-only; see
    // `use_se_inprocess_rammap` + the never-silent notice in `run`).

    // The in-process rammap backend over converted files, reached only with
    // `--no_stream_converted`.
    #[cfg(feature = "rammap-inprocess")]
    if use_se_inprocess_rammap(config) {
        let pbat = matches!(config.library, LibraryType::Pbat);
        let mut readers: Vec<Option<Box<dyn BufRead>>> = se_instance_plan(config.library)
            .into_iter()
            .map(|(_o, _i, file_idx)| Ok(Some(open_reader(&converted[file_idx].path)?)))
            .collect::<Result<Vec<_>>>()?;
        let mut streams = build_se_inprocess_streams(config, &mut readers)?;
        drive_merge(
            input,
            &mut streams,
            config,
            genome,
            refid,
            pbat,
            sinks,
            counters,
        )?;
        // In-process streams own no subprocess — nothing to `finish()`; they drop here.
        return Ok(converted);
    }

    // Phase 3/8: spawn the instances per the per-mode plan, in Bismark slot order
    // so the merge's `enumerate` index == the Perl `@fhs` index.
    let mut streams = Vec::with_capacity(2);
    for (orientation, index_choice, file_idx) in se_instance_plan(config.library) {
        let index_basename = match index_choice {
            IndexChoice::Ct => &config.genome.ct_index_basename,
            IndexChoice::Ga => &config.genome.ga_index_basename,
        };
        streams.push(AlignerStream::spawn(
            config.aligner,
            bt2,
            &config.aligner_options,
            orientation,
            index_basename,
            &converted[file_idx].path,
        )?);
    }

    // Phase 4–6: drive the merge, routing each read to its sink.
    let pbat = matches!(config.library, LibraryType::Pbat);
    drive_merge(
        input,
        &mut streams,
        config,
        genome,
        refid,
        pbat,
        sinks,
        counters,
    )?;
    check_merged(
        streams
            .iter_mut()
            .map(|s| (s.exit_failure(), s.stopped_at())),
        &read_file,
        false,
    )?;
    for s in streams {
        s.finish()?;
    }
    Ok(converted)
}

/// [`process_se_chunk`], with the converted reads streamed through FIFOs instead
/// of written to `--temp_dir`.
///
/// Same plan, argv shape and merge; only the aligner's input paths change. One
/// conversion pass per aligner instance.
///
/// Returns an empty vector: there is nothing on disk for the caller to delete.
#[allow(clippy::too_many_arguments)]
fn process_se_chunk_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    let fasta = matches!(config.format, ReadFormat::FastA);
    let plan = se_instance_plan(config.library);

    // One source per converted stream, in `se_conv_kinds` order so the plan's
    // file index means the same thing here as on the file path.
    let kinds = se_conv_kinds(config.library);
    let sources: Vec<stream::ConvSource> = kinds
        .iter()
        .map(|&kind| stream::ConvSource {
            input: input.to_path_buf(),
            shape: stream::ConvShape::Plain(kind),
            id_suffix: b"", // single-end: no /1/1 or /2/2 tag
        })
        .collect();
    let demands: Vec<usize> = plan.iter().map(|&(_, _, file_idx)| file_idx).collect();

    let streamed = stream::StreamedConversion::start(
        &config.output.temp_dir,
        fasta,
        opts,
        &sources,
        &demands,
    )?;
    for (i, source) in sources.iter().enumerate() {
        eprintln!(
            "Streaming {} converted version of {} to {} aligner instance(s)",
            conv_label_for_shape(source.shape),
            input.display(),
            demands.iter().filter(|&&d| d == i).count(),
        );
    }

    // Every child is reaped inside this call, before `streamed` can be dropped.
    let returned = match run_se_instances_streamed(
        config, genome, refid, input, &plan, &streamed, sinks, counters,
    ) {
        Ok(returned) => returned,
        Err(e) => return Err(streamed.input_failure().unwrap_or(e)),
    };

    // Every instance is drained and reaped.
    for (source, count) in sources
        .iter()
        .zip(streamed.finish_checked(&returned, false)?)
    {
        eprintln!(
            "Streamed {} converted version of {} ({count} sequences, no temp file written)",
            conv_label_for_shape(source.shape),
            input.display(),
        );
    }
    Ok(Vec::new())
}

/// Spawn, merge and reap the single-end aligner instances of a streamed chunk.
///
/// Every child is spawned, then primed one at a time. All children are reaped (or
/// killed, on error) before this returns.
///
/// Returns what each instance emitted, as `(consumer, emitted)`.
#[allow(clippy::too_many_arguments)]
fn run_se_instances_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    plan: &[(Orientation, IndexChoice, usize)],
    streamed: &stream::StreamedConversion,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<(usize, Emitted)>> {
    let bt2 = &config.detected_aligner.path;
    let mut unprimed = Vec::with_capacity(plan.len());
    for (consumer, &(orientation, index_choice, _)) in plan.iter().enumerate() {
        let index_basename = match index_choice {
            IndexChoice::Ct => &config.genome.ct_index_basename,
            IndexChoice::Ga => &config.genome.ga_index_basename,
        };
        unprimed.push(AlignerStream::spawn_unprimed(
            config.aligner,
            bt2,
            &config.aligner_options,
            orientation,
            index_basename,
            streamed.path(consumer),
        )?);
    }
    let mut streams = Vec::with_capacity(unprimed.len());
    for u in unprimed {
        streams.push(u.prime()?);
    }
    // Reports a child that died without opening its pipe. One FIFO per instance,
    // so consumer index == child index.
    let emitted: Vec<bool> = streams.iter().map(|s| s.current().is_some()).collect();
    streamed.await_readers(|c| emitted[c], |c| streams[c].try_wait())?;

    let pbat = matches!(config.library, LibraryType::Pbat);
    if let Err(e) = drive_merge(
        input,
        &mut streams,
        config,
        genome,
        refid,
        pbat,
        sinks,
        counters,
    ) {
        // An instance that died starves the merge, which then fails on the
        // symptom; report the instance itself.
        return Err(streams.iter_mut().find_map(|s| s.failure()).map_or(e, |f| {
            stream::with_wrapper_hint(f, streamed.gzipped(), false)
        }));
    }
    Ok(finish_concurrently(streams, AlignerStream::finish)
        .map_err(|e| stream::with_wrapper_hint(e, streamed.gzipped(), false))?
        .into_iter()
        .enumerate()
        .collect())
}

/// Reap every instance at once.
fn finish_concurrently<S: Send>(
    streams: Vec<S>,
    finish: fn(S) -> Result<Emitted>,
) -> Result<Vec<Emitted>> {
    std::thread::scope(|scope| {
        let reapers: Vec<_> = streams
            .into_iter()
            .map(|s| scope.spawn(move || finish(s)))
            .collect();
        reapers
            .into_iter()
            .map(|h| h.join().unwrap_or_else(|p| std::panic::resume_unwind(p)))
            .collect()
    })
}

/// [`process_se_chunk`] for the in-process rammap backend, with the converted
/// reads handed over in memory.
///
/// This backend aligns inside the Bismark process, so a temp file or FIFO would be
/// a pointless round trip. One reader per instance, fed by one conversion pass per
/// source. The conversion loop is the shared one, so the bytes parsed here are the
/// bytes the file path would write.
///
/// Returns an empty vector: there is nothing on disk for the caller to delete.
#[cfg(feature = "rammap-inprocess")]
#[allow(clippy::too_many_arguments)]
fn process_se_chunk_inprocess(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    let fasta = matches!(config.format, ReadFormat::FastA);
    let plan = se_instance_plan(config.library);
    let kinds = se_conv_kinds(config.library);
    let sources: Vec<stream::ConvSource> = kinds
        .iter()
        .map(|&kind| stream::ConvSource {
            input: input.to_path_buf(),
            shape: stream::ConvShape::Plain(kind),
            id_suffix: b"", // single-end: no /1/1 or /2/2 tag
        })
        .collect();
    let demands: Vec<usize> = plan.iter().map(|&(_, _, file_idx)| file_idx).collect();

    let (readers, conversion) = stream::InMemoryConversion::start(fasta, opts, &sources, &demands)?;
    for (i, source) in sources.iter().enumerate() {
        eprintln!(
            "Converting {} in memory for {} in-process instance(s) (no temp file written)",
            conv_label_for_shape(source.shape),
            demands.iter().filter(|&&d| d == i).count(),
        );
    }

    let mut boxed: Vec<Option<Box<dyn BufRead>>> = readers
        .into_iter()
        .map(|r| Some(Box::new(BufReader::new(r)) as Box<dyn BufRead>))
        .collect();
    let mut streams = build_se_inprocess_streams(config, &mut boxed)?;

    let pbat = matches!(config.library, LibraryType::Pbat);
    drive_merge(
        input,
        &mut streams,
        config,
        genome,
        refid,
        pbat,
        sinks,
        counters,
    )?;
    // Drop the streams (and their readers) before joining, or a converter blocked
    // on an undrained reader would never finish.
    drop(streams);

    for (source, count) in sources.iter().zip(conversion.finish()?) {
        eprintln!(
            "Converted {} version of {} ({count} sequences, no temp file written)",
            conv_label_for_shape(source.shape),
            input.display(),
        );
    }
    Ok(Vec::new())
}

/// Whether the SE in-process rammap path drives this run (epic 06152026; #995; rev2 Alt-1).
///
/// Unconditional + `cfg!`-gated (NOT `#[cfg]`-gated) on purpose, so it (a) returns
/// `false` on the feature-off build, (b) is callable from `run`'s backend notice AND the
/// `pipeline()` routing on BOTH builds — reusing ONE predicate so the printed backend, the
/// routing, and the path actually taken can never disagree, and (c) reads
/// `config.rammap_subprocess` in always-compiled code so the field is never a feature-off
/// dead field (`-D warnings`).
///
/// **rev2 (Alt-1): `--rammap` DEFAULTS to the in-process path; the subprocess path is the
/// explicit `--rammap_subprocess` OPT-OUT.** Taken iff NOT `config.rammap_subprocess` (+
/// rammap + FastQ + feature-on). (Was Phase-4 Option A: subprocess default / in-process
/// opt-in — reversed on the post-#995 parallelization grounds; the in-process default is now
/// auto-threaded, so it is faster + leaner, not the former ~6× single-threaded regression.)
///
/// **#995: NO `multicore` gate.** The in-process path is N-threaded (a shared rayon pool
/// sized by `config.rammap_inprocess_threads`), so it runs for ANY N. A parallel FORK worker
/// reaching this branch is prevented by TWO independent mechanisms: (1) `pipeline()`
/// short-circuits the in-process path to the single-process `run_se` (reusing THIS
/// predicate), so `parallel::run_se_multicore`/`se_chunk_job` is never invoked for it; (2)
/// the `aligner == Rammap` conjunct — a fork worker only runs non-rammap engines, so even if
/// reached it returns `false`. FastQ-only because the `InProcessAlignerStream` reads 4-line
/// FastQ (FastA falls back to subprocess).
fn use_se_inprocess_rammap(config: &RunConfig) -> bool {
    inprocess_rammap_selected(config.aligner, config.rammap_subprocess, config.format)
}

/// The pure selection logic behind [`use_se_inprocess_rammap`], over primitives so it
/// is unit-testable without a full `RunConfig`. `cfg!(feature = "rammap-inprocess")` is
/// the first conjunct → always `false` on the feature-off build (so `--rammap` uses the
/// subprocess there — the in-process path isn't compiled). rev2 (Alt-1): the middle conjunct
/// is `!subprocess_opt_out` — in-process is the DEFAULT, subprocess is the `--rammap_subprocess`
/// opt-out. No `multicore` term (#995: the in-process path is N-threaded; fork-worker safety
/// is via the `pipeline()` short-circuit + the `aligner == Rammap` conjunct).
pub(crate) fn inprocess_rammap_selected(
    aligner: Aligner,
    subprocess_opt_out: bool,
    format: ReadFormat,
) -> bool {
    cfg!(feature = "rammap-inprocess")
        && aligner == Aligner::Rammap
        && !subprocess_opt_out
        && matches!(format, ReadFormat::FastQ)
}

/// Bridge Bismark's resolved preset to rammap's enum. **Exhaustive on purpose**: a fourth
/// Bismark preset must be mapped here rather than silently defaulting (#1092).
#[cfg(feature = "rammap-inprocess")]
fn rammap_preset(p: Mm2Preset) -> ::rammap::Preset {
    match p {
        Mm2Preset::MapOnt => ::rammap::Preset::MapOnt,
        Mm2Preset::MapPb => ::rammap::Preset::MapPb,
        Mm2Preset::Sr => ::rammap::Preset::Sr,
    }
}

/// Build the SE in-process rammap streams (epic 06152026 Phase 2): load each converted
/// `.mmi` the per-mode [`se_instance_plan`] references EXACTLY ONCE into an
/// `Arc<rammap::Aligner>` and `Arc::clone` it into one [`InProcessAlignerStream`] per
/// instance — in Bismark slot order, so the merge's `enumerate` index matches the
/// subprocess path. Each stream reads the SAME converted temp bytes the subprocess CLI
/// reads (with a `.gz` sniff). Orientation is ignored (rammap takes no `--norc`/`--nofw`;
/// strand is classified by instance index in the merge).
///
/// All three library types reference BOTH indexes (directional: OT→CT + CTOB→GA; pbat:
/// CTOT→CT + CTOB→GA; non-directional: all four), so this loads two indexes for every
/// library — the EPIC's "construct 2 `Arc<Aligner>`". The per-`IndexChoice` gating below
/// is future-proofing (load only what the plan references), NOT an RSS optimisation for
/// any current library (PLAN rev 1, correcting the plan-review premise that directional
/// needs only CT).
#[cfg(feature = "rammap-inprocess")]
fn build_se_inprocess_streams(
    config: &RunConfig,
    readers: &mut [Option<Box<dyn BufRead>>],
) -> Result<Vec<crate::aligner::inprocess::InProcessAlignerStream<Box<dyn BufRead>>>> {
    use std::sync::Arc;

    let plan = se_instance_plan(config.library);

    // Captured by `load` below, so a hard-coded preset literal cannot reappear there (#1092).
    let preset = rammap_preset(config.mm2_preset);

    // Load each `.mmi` the plan references, exactly once. `from_index` takes a `&str`
    // path (cf. the Phase-1 cross-check); map non-UTF-8 / load failure to a validation
    // error (fail-loud, never-silent).
    let load = |basename: &Path| -> Result<Arc<::rammap::Aligner>> {
        let mut mmi = basename.as_os_str().to_owned();
        mmi.push(".mmi");
        let mmi_str = mmi.to_str().ok_or_else(|| {
            AlignerError::Validation(format!(
                "rammap index path is not valid UTF-8: {}",
                Path::new(&mmi).display()
            ))
        })?;
        let aligner = ::rammap::Aligner::from_index(mmi_str, preset).map_err(|e| {
            AlignerError::Validation(format!("failed to load rammap index {mmi_str}: {e}"))
        })?;
        Ok(Arc::new(aligner))
    };

    let needs_ct = plan.iter().any(|(_, ic, _)| matches!(ic, IndexChoice::Ct));
    let needs_ga = plan.iter().any(|(_, ic, _)| matches!(ic, IndexChoice::Ga));
    let ct = if needs_ct {
        Some(load(&config.genome.ct_index_basename)?)
    } else {
        None
    };
    let ga = if needs_ga {
        Some(load(&config.genome.ga_index_basename)?)
    } else {
        None
    };

    // ONE shared rayon pool, `Arc::clone`d into EVERY stream (NOT one pool per stream): the
    // lockstep merge drains+refills one stream at a time, so refills never overlap → a shared
    // pool of N gives the same throughput with N total threads, not instances×N. rev2 (Alt-1):
    // sized by `config.rammap_inprocess_threads` — the SINGLE SOURCE OF TRUTH also read by the
    // backend notice, so the printed count matches the built pool. Auto-threaded by default;
    // `--multicore N` verbatim; `--multicore 1` → a 1-thread pool (byte-identical to the
    // former one-at-a-time path). Output is thread-count-invariant (the parallel refill is a
    // pure per-read map + order-preserving indexed collect), so N never changes the result.
    let threads = config.rammap_inprocess_threads;
    let pool = Arc::new(
        ::rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| {
                AlignerError::Validation(format!("failed to build rammap thread pool: {e}"))
            })?,
    );

    let mut streams = Vec::with_capacity(plan.len());
    // One reader per instance, not per source: directional SE has both instances
    // reading the same source, and a reader can be consumed only once.
    for (consumer, (_orientation, index_choice, _file_idx)) in plan.into_iter().enumerate() {
        let aligner = match index_choice {
            IndexChoice::Ct => Arc::clone(
                ct.as_ref()
                    .expect("CT index loaded because the plan references it"),
            ),
            IndexChoice::Ga => Arc::clone(
                ga.as_ref()
                    .expect("GA index loaded because the plan references it"),
            ),
        };
        // The converted reads for this instance (in memory, or from a temp file
        // with `--no_stream_converted`).
        let reader = readers
            .get_mut(consumer)
            .and_then(Option::take)
            .ok_or_else(|| {
                AlignerError::Validation(format!(
                    "internal: no converted reader for in-process instance {consumer}"
                ))
            })?;
        streams.push(crate::aligner::inprocess::InProcessAlignerStream::new(
            aligner,
            reader,
            Arc::clone(&pool),
        )?);
    }
    Ok(streams)
}

/// SE pipeline (single-core / `--parallel 1`, all library types): load the genome
/// once, then per read file open the sinks + report header, run [`process_se_chunk`]
/// against the whole file, write the final analysis + wall-clock line, finalise the
/// sinks, and clean up the converted temp file(s). (The `--parallel N` path lives in
/// [`parallel::run_se_multicore`], which fans [`process_se_chunk`] over contiguous
/// chunks and merges in order.)
fn run_se(config: &RunConfig, reads: &[String]) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);

    // Load the raw genome once (Perl 273–277), consuming Phase 1's ordered FASTA
    // list — the single source of truth for the `@SQ` order.
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    // The header is identical for every read file (Bismark `@PG` reconstructed
    // from argv; samtools `@PG` normalised out per gate policy P1).
    let header = generate_sam_header(&genome, &config.command_line);
    let directional = matches!(config.library, LibraryType::Directional);
    // The report's genome path is the absolute path WITH a trailing `/` (Perl
    // forces it, 7619–7629); `genome_dir` is absolute (canonicalize) but slashless.
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    // The `_bismark_<token>` output-name token (Perl `_bismark_bt2`/`_bismark_hisat2`),
    // threaded ONLY into the derived-name (`default_suffix`) path — never the
    // `--basename` / `_unmapped` / `_ambiguous` names (no token in Perl).
    let tok = config.aligner.token();

    for read_file in reads {
        // Open the BAM + optional --ambig_bam / --unmapped / --ambiguous sinks.
        let bam_path =
            derive_output_path(read_file, config, &format!("_bismark_{tok}.bam"), ".bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_sinks(read_file, config, &header, &bam_path)?;

        // Open + write the alignment report header (Perl 1641–1729).
        let report_path = derive_output_path(
            read_file,
            config,
            &format!("_bismark_{tok}_SE_report.txt"),
            "_SE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_file,
                sequence_file2: None,
                genome_folder: &genome_folder,
                aligner_options: &config.aligner_options,
                aligner: config.aligner,
                library: config.library,
            },
        )?;

        let mut counters = Counters::default();
        let converted = process_se_chunk(
            config,
            &genome,
            &refid,
            Path::new(read_file),
            &opts,
            &mut sinks,
            &mut counters,
        )?;

        // Final analysis + the trailing wall-clock line (Perl 1964–2144 + 926–927).
        report::print_final_analysis_report_single_end(&mut report, &counters, directional)?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;

        sinks.finish()?;
        staging::commit()?;

        // Per-mode temp cleanup (rev1 A): delete EVERY converted temp file for this
        // read — 1 for directional/pbat, 2 (C→T + G→A) for non-directional. Byte-
        // invisible, so no gate/diff catches an omission. Best-effort (Perl warns,
        // never dies, 1974–1981).
        for cr in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }

        eprintln!("{}", counters_summary(read_file, &counters));
    }
    Ok(())
}

/// The 5-Base engine process. Unless [`finish`](Self::finish) reaps it, it is killed and reaped
/// on drop, so an early stop or an error never leaves it blocked on a full pipe.
struct EngineChild {
    child: std::process::Child,
    name: &'static str,
    reaped: bool,
}

impl EngineChild {
    /// Wait for the engine to exit, and fail on a non-zero status.
    fn finish(mut self) -> Result<()> {
        let status = self.child.wait()?;
        self.reaped = true;
        if !status.success() {
            child_signal::observe(&status, self.name);
            return Err(AlignerError::Validation(format!(
                "{} exited with {}",
                self.name,
                describe_exit(status)
            )));
        }
        Ok(())
    }

    /// An error for `what`, naming the engine's exit status if it has ended within 2 s.
    fn failure(&mut self, what: &str) -> AlignerError {
        let mut status = None;
        for _ in 0..40 {
            if let Ok(Some(s)) = self.child.try_wait() {
                status = Some(s);
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(50));
        }
        let ended = match status {
            Some(s) => {
                self.reaped = true;
                child_signal::observe(&s, self.name);
                format!("; {} exited with {}", self.name, describe_exit(s))
            }
            None => String::new(),
        };
        AlignerError::Validation(format!("{} {what}{ended}", self.name))
    }
}

/// `status N` or `signal N`, with an out-of-memory hint for signal 9.
fn describe_exit(status: std::process::ExitStatus) -> String {
    if let Some(code) = status.code() {
        return format!("status {code}");
    }
    #[cfg(unix)]
    {
        use std::os::unix::process::ExitStatusExt;
        if let Some(sig) = status.signal() {
            let oom = if sig == 9 {
                " (a kill by signal 9 usually means it ran out of memory)"
            } else {
                ""
            };
            return format!("signal {sig}{oom}");
        }
    }
    status.to_string()
}

impl Drop for EngineChild {
    fn drop(&mut self) {
        if !self.reaped {
            let _ = self.child.kill();
            let _ = self.child.wait();
        }
    }
}

/// The bwa-mem3 environment variable that would override `--meth-seed-prune`.
const BWAMEM3_SEED_PRUNE_ENV: &str = "BWAMEM3_METH_SEED_PRUNE";

/// The bwa-mem3 options of a 5-Base run with its thread count.
pub(crate) fn five_base_aligner_options(config: &RunConfig) -> String {
    let n = five_base_threads(
        config.bowtie_threads,
        config.multicore,
        std::thread::available_parallelism().ok().map(|x| x.get()),
    );
    format!("{} -t {n}", config.aligner_options)
}

/// Explicit `-p`, then `--multicore` above one, then detected CPUs (2 if undetectable).
fn five_base_threads(
    bowtie_threads: Option<u32>,
    multicore: u32,
    detected: Option<usize>,
) -> usize {
    bowtie_threads
        .or((multicore > 1).then_some(multicore))
        .map(|p| p as usize)
        .unwrap_or_else(|| detected.unwrap_or(2))
}

/// The bwa-mem3 argv of a 5-Base run: `mem <opts> <prefix> r1 r2` (the options already begin
/// with the `mem` subcommand).
fn five_base_build_argv(
    config: &RunConfig,
    opts: &str,
    reads: [&Path; 2],
) -> Vec<std::ffi::OsString> {
    use std::ffi::OsString;
    let idx = config
        .five_base_index
        .as_ref()
        .expect("five_base_index is required for bwa-mem3 5-Base (guarded)");
    let mut args: Vec<OsString> = opts.split_whitespace().map(OsString::from).collect();
    args.push(idx.as_os_str().to_owned());
    args.extend(reads.iter().map(|r| r.as_os_str().to_owned()));
    args
}

/// `(name, length)` per contig from a BWA `.ann`: a `<len> <n_seqs> <seed>` header line, then
/// `<gi> <name> [comment]` and `<offset> <len> <n_ambs>` per contig.
pub(crate) fn read_bwa_ann(prefix: &Path) -> Result<Vec<(String, u64)>> {
    let path = PathBuf::from(format!("{}.ann", prefix.display()));
    let bad =
        || AlignerError::Validation(format!("{} is not a valid BWA .ann file", path.display()));
    let text = std::fs::read_to_string(&path)?;
    let mut lines = text.lines();
    let n_seqs: usize = lines
        .next()
        .and_then(|h| h.split_whitespace().nth(1))
        .and_then(|n| n.parse().ok())
        .ok_or_else(bad)?;
    let mut out = Vec::with_capacity(n_seqs);
    while let (Some(id), Some(pos)) = (lines.next(), lines.next()) {
        let name = id.split_whitespace().nth(1).ok_or_else(bad)?;
        let len = pos
            .split_whitespace()
            .nth(1)
            .and_then(|l| l.parse::<u64>().ok())
            .ok_or_else(bad)?;
        out.push((name.to_string(), len));
    }
    if out.len() != n_seqs {
        return Err(bad());
    }
    Ok(out)
}

/// Fail unless `got` has exactly the `(name, length)` set of `expected` (the genome folder).
fn check_contigs_match(
    expected: &[(String, u64)],
    got: &[(String, u64)],
    what: &str,
) -> Result<()> {
    use std::collections::BTreeSet;
    let e: BTreeSet<&(String, u64)> = expected.iter().collect();
    let g: BTreeSet<&(String, u64)> = got.iter().collect();
    if e == g {
        return Ok(());
    }
    let list = |s: Vec<&&(String, u64)>| {
        s.iter()
            .take(5)
            .map(|(n, l)| format!("{n}:{l}"))
            .collect::<Vec<_>>()
            .join(", ")
    };
    Err(AlignerError::Validation(format!(
        "the {what} does not match the genome folder (contig:length). Only in the genome folder: \
         [{}]; only in the {what}: [{}]. Build the index from the same FASTA as the genome folder.",
        list(e.difference(&g).collect()),
        list(g.difference(&e).collect())
    )))
}

/// Consume the `@` header lines (peeking, so the first record stays unread) and return the
/// `@SQ` `(SN, LN)` pairs.
fn five_base_read_sq_header<R: BufRead>(reader: &mut R) -> Result<Vec<(String, u64)>> {
    let mut sq = Vec::new();
    let mut line = String::new();
    while reader.fill_buf()?.first() == Some(&b'@') {
        line.clear();
        reader.read_line(&mut line)?;
        if let Some(rest) = line.strip_prefix("@SQ\t") {
            let (mut sn, mut ln) = (None, None);
            for field in rest.trim_end().split('\t') {
                if let Some(v) = field.strip_prefix("SN:") {
                    sn = Some(v.to_string());
                } else if let Some(v) = field.strip_prefix("LN:") {
                    ln = v.parse::<u64>().ok();
                }
            }
            if let (Some(s), Some(l)) = (sn, ln) {
                sq.push((s, l));
            }
        }
    }
    Ok(sq)
}

/// Record the bwa-mem3 run as its own `@PG` (`PP:Bismark`); its ID must not contain "Bismark".
fn add_bwamem3_pg(header: &mut noodles_sam::Header, config: &RunConfig, opts: &str) {
    use noodles_sam::header::record::value::Map;
    use noodles_sam::header::record::value::map::Program;
    use noodles_sam::header::record::value::map::program::tag::{
        COMMAND_LINE, NAME, PREVIOUS_PROGRAM_ID, VERSION,
    };
    let index = config
        .five_base_index
        .as_ref()
        .expect("five_base_index is required for bwa-mem3 5-Base (guarded)");
    let mut prog = Map::<Program>::default();
    let fields = prog.other_fields_mut();
    fields.insert(NAME, bstr::BString::from("bwa-mem3"));
    fields.insert(PREVIOUS_PROGRAM_ID, bstr::BString::from("Bismark"));
    fields.insert(
        VERSION,
        bstr::BString::from(config.detected_aligner.version.as_bytes()),
    );
    fields.insert(
        COMMAND_LINE,
        bstr::BString::from(format!("bwa-mem3 {opts} {} <R1> <R2>", index.display())),
    );
    header
        .programs_mut()
        .as_mut()
        .insert(bstr::BString::from("bwa-mem3"), prog);
}

/// The genome folder's contigs as `(name, length)`, in `@SQ` order.
fn genome_contigs(genome: &Genome) -> Vec<(String, u64)> {
    genome
        .sq_order
        .iter()
        .map(|n| {
            (
                n.clone(),
                genome.chromosomes.get(n).map_or(0, Vec::len) as u64,
            )
        })
        .collect()
}

/// Read the next PRIMARY SAM record from the engine's stdout, skipping `@` headers
/// and secondary (0x100) / supplementary (0x800) lines. `None` at EOF.
fn five_base_next_primary<R: BufRead>(
    reader: &mut R,
    line: &mut String,
) -> Result<Option<SamRecord>> {
    loop {
        line.clear();
        let n = reader.read_line(line)?;
        if n == 0 {
            return Ok(None);
        }
        if line.starts_with('@') {
            continue;
        }
        let rec = SamRecord::parse(line)?;
        if rec.flag & 0x100 != 0 || rec.flag & 0x800 != 0 {
            continue; // secondary / supplementary — not the primary for this read
        }
        return Ok(Some(rec));
    }
}

/// Mask read bases below the Phred base-quality threshold to `b'N'` for the methylation
/// call ONLY (the BAM SEQ keeps the original read). `baseq == 0` ⇒ no masking (returns a
/// plain copy). `offset` is 33 (Sanger/Phred+33) or 64 (`--phred64`). An `N` matches no
/// genomic base, so `methylation_call` emits a no-call (`.`) there, cutting the per-base
/// sequencing-error noise floor (#787 real-data finding; DRAGEN `--methylation-baseq`).
fn mask_low_quality(seq: &[u8], qual: &[u8], baseq: u8, offset: u8) -> Vec<u8> {
    if baseq == 0 {
        return seq.to_vec();
    }
    let min = offset.saturating_add(baseq);
    seq.iter()
        .enumerate()
        .map(|(i, &b)| match qual.get(i) {
            Some(&q) if q < min => b'N',
            _ => b,
        })
        .collect()
}

/// Turn one engine primary [`SamRecord`] + the original read into a Bismark
/// record with INVERTED (5-Base) methylation polarity, or `None` (unmapped, or the
/// chromosome-edge length guard fired). Pure (no I/O) so it is unit-testable with a
/// canned `SamRecord` + tiny in-memory genome. Increments the alignment-outcome and
/// (via `methylation_call`/extraction) the methylation/strand counters.
#[allow(clippy::too_many_arguments)]
fn five_base_emit_record(
    rec: &SamRecord,
    identifier: &str,
    seq_uc: &[u8],
    qual_bytes: &[u8],
    genome: &Genome,
    refid: &HashMap<String, usize>,
    phred64: bool,
    baseq: u8,
    counters: &mut Counters,
) -> Result<Option<crate::io::BismarkRecord>> {
    if rec.flag & 0x4 != 0 {
        counters.no_single_alignment_found += 1;
        return Ok(None);
    }
    counters.unique_best_alignment_count += 1;
    // Strand from the FLAG: forward (0) → OT (index 0); reverse (0x10) → OB (index 1).
    // Directional only in v1, so only the two original strands occur.
    let index = if rec.flag & 0x10 != 0 { 1 } else { 0 };
    let best = BestAlignment {
        chromosome: rec.rname.clone(), // unconverted genome → no _CT_/_GA_ suffix
        position: rec.pos,
        index,
        alignment_score: rec.alignment_score.unwrap_or(0),
        alignment_score_second_best: rec.second_best,
        md_tag: rec.md_tag.clone().unwrap_or_default(),
        cigar: rec.cigar.clone(),
        bowtie_sequence: rec.seq.clone(),
        mapq: rec.mapq,
    };
    let ext = extract_corresponding_genomic_sequence_single_end(&best, genome, false, counters)?;
    // Length guard (Perl 3127): the window must be read_len + 2; a shorter one means
    // a chromosome-edge guard fired → skip (counted, not written).
    if ext.unmodified_genomic_sequence.len() != seq_uc.len() + 2 {
        counters.genomic_sequence_could_not_be_extracted_count += 1;
        return Ok(None);
    }
    // THE inversion: five_base = true (5mC->T, the chemical inverse of bisulfite).
    // Base-quality masking applies to the CALL ONLY; the BAM SEQ keeps the original read.
    let call_seq = mask_low_quality(seq_uc, qual_bytes, baseq, if phred64 { 64 } else { 33 });
    let methcall = methylation_call(
        &call_seq,
        &ext.unmodified_genomic_sequence,
        ext.read_conversion,
        true,
        counters,
    );
    let record = single_end_sam_output(
        identifier,
        seq_uc,
        qual_bytes,
        &best,
        &ext,
        &methcall,
        refid,
        phred64,
        // 5-Base UMIs are carried via --five_base_umi_qname (RX written by the 5-Base path);
        // the general --barcode/--umi tag emission is not wired here, so pass no extra tags.
        crate::aligner::output::BarcodeUmiTags::default(),
    )?;
    Ok(Some(record))
}

// ===========================================================================
// #787 Illumina 5-Base PAIRED-END driver. Opt-in, never-silent, concordance-gated
// (NOT byte-identical: Perl Bismark has no 5-Base oracle). It does NOT convert the
// reads: one bwa-mem3 instance runs in PE mode against the unconverted genome's index;
// the PE index (0 OT / 3 OB — directional only) comes from R1's strand, and the
// byte-frozen PE extract + paired_end_sam_output are reused with the inverted call.
// ===========================================================================

/// Drive the 5-Base PE run: one engine instance per mate-pair file against the
/// unconverted reference, lockstep with the original FastQ pair, emitting a Bismark
/// `_pe.bam` + PE report. Mirrors `run_pe`'s setup.
fn run_pe_five_base(config: &RunConfig, mates1: &[String], mates2: &[String]) -> Result<()> {
    let started = Instant::now();
    if let Some(f) = config
        .genome
        .fastas
        .iter()
        .find(|f| crate::genome_prep::bwamem3::is_index_fasta(f))
    {
        return Err(AlignerError::Validation(format!(
            "{} in the genome folder is a bwa-mem3 index file, not genome; keep bwa-mem3 index \
             files out of the top level of the --genome folder (`bismark_genome_preparation \
             --bwamem3` puts them in Bwamem3_Index/)",
            f.display()
        )));
    }
    debug_assert_eq!(config.aligner, Aligner::BwaMem3);
    if std::env::var_os(BWAMEM3_SEED_PRUNE_ENV).is_some() {
        eprintln!(
            "Note: {BWAMEM3_SEED_PRUNE_ENV} is set; it is ignored (bwa-mem3 runs with \
             --meth-seed-prune=spec30)."
        );
    }
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let index = config
        .five_base_index
        .as_ref()
        .expect("five_base_index is required for bwa-mem3 5-Base (guarded)");
    check_contigs_match(
        &genome_contigs(&genome),
        &read_bwa_ann(index)?,
        "bwa-mem3 index",
    )?;
    let mut header = generate_sam_header(&genome, &config.command_line);
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();
    let fb_opts = five_base_aligner_options(config);
    add_bwamem3_pg(&mut header, config, &fb_opts);

    for (read_1, read_2) in mates1.iter().zip(mates2) {
        let bam_path =
            derive_output_path(read_1, config, &format!("_bismark_{tok}_pe.bam"), "_pe.bam");
        eprintln!(
            ">>> Writing {} mapping results to {} <<<",
            config.five_base_chemistry.label(),
            bam_path.display()
        );
        let mut sinks = open_pe_sinks(read_1, read_2, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_1,
            config,
            &format!("_bismark_{tok}_PE_report.txt"),
            "_PE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_five_base_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_1,
                sequence_file2: Some(read_2),
                genome_folder: &genome_folder,
                aligner_options: &fb_opts,
                aligner: config.aligner,
                library: config.library,
            },
        )?;
        writeln!(
            report,
            "bwa-mem3 version: {}",
            config.detected_aligner.version
        )?;
        if config.five_base_chemistry == config::FiveBaseChemistry::Taps {
            writeln!(report, "Library chemistry: TAPS (mC->T)")?;
        }
        writeln!(report)?;

        let mut counters = Counters::default();
        five_base_align_and_call_pe(
            config,
            &genome,
            &refid,
            Path::new(read_1),
            Path::new(read_2),
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_paired_ends(&mut report, &counters, true)?;
        writeln!(
            report,
            "Proper pairs rejected (same strand, other contig, pointing apart, or R2 not proper):\t{}",
            counters.five_base_pair_orientation_rejected
        )?;
        writeln!(
            report,
            "Dovetail overhang bases not called:\t{}",
            counters.five_base_overhang_bases_masked
        )?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;
        sinks.finish()?;
        eprintln!("{}", counters_summary_pe(read_1, read_2, &counters));

        // #787 optional variant/methylation deconvolution over the just-written BAM.
        if config.five_base_deconvolution {
            let deconv_path = derive_output_path(
                read_1,
                config,
                &format!("_bismark_{tok}_pe.5base_deconvolution.txt"),
                "_pe.5base_deconvolution.txt",
            );
            run_five_base_deconvolution(
                &genome,
                &staging::current(&bam_path),
                &deconv_path,
                config.five_base_baseq,
            )?;
        }

        // #787 optional PAIRED-END duplex family pass over the just-written _pe.bam.
        if config.five_base_duplex {
            let umi_swap = if config.five_base_umi_qname {
                Some(crate::aligner::five_base_duplex::UmiSwap::DualPlus)
            } else if config.five_base_umi_len > 0 {
                Some(crate::aligner::five_base_duplex::UmiSwap::RevComp)
            } else {
                None
            };
            let duplex_path = derive_output_path(
                read_1,
                config,
                &format!("_bismark_{tok}_pe.5base_duplex.txt"),
                "_pe.5base_duplex.txt",
            );
            run_five_base_duplex_pe(
                &genome,
                &staging::current(&bam_path),
                &duplex_path,
                umi_swap,
                config.five_base_baseq,
            )?;

            // #787 optional PE consensus COLLAPSE (one consensus read per duplex family).
            if config.five_base_consensus {
                let consensus_path = derive_output_path(
                    read_1,
                    config,
                    &format!("_bismark_{tok}_pe.5base_consensus.bam"),
                    "_pe.5base_consensus.bam",
                );
                let simplex_path = derive_output_path(
                    read_1,
                    config,
                    &format!("_bismark_{tok}_pe.5base_simplex.bam"),
                    "_pe.5base_simplex.bam",
                );
                let outputs = match config.five_base_emit_multiplicity {
                    cli::EmitMultiplicity::Duplex => EmitPaths::Duplex(&consensus_path),
                    cli::EmitMultiplicity::Simplex => EmitPaths::Simplex(&simplex_path),
                    cli::EmitMultiplicity::Both => EmitPaths::Both {
                        duplex: &consensus_path,
                        simplex: &simplex_path,
                    },
                };
                run_five_base_consensus(
                    &genome,
                    &refid,
                    &[staging::current(&bam_path).as_path()],
                    outputs,
                    &header,
                    umi_swap,
                    config.five_base_min_mapq,
                )?;
            }
        }
        staging::commit()?;
    }

    Ok(())
}

/// Spawn ONE 5-Base engine PE instance and walk both FastQ files in lockstep with its
/// primary records (two per pair, in input order).
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn five_base_align_and_call_pe(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<()> {
    let bin = &config.detected_aligner.path;
    let opts = five_base_aligner_options(config);
    let args = five_base_build_argv(config, &opts, [read_1, read_2]);
    let child = std::process::Command::new(bin)
        .args(&args)
        // The variable overrides bwa-mem3's --meth-seed-prune flag.
        .env_remove(BWAMEM3_SEED_PRUNE_ENV)
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::inherit())
        .spawn()
        .map_err(|e| {
            AlignerError::Validation(format!(
                "failed to spawn {} ({}): {e}",
                config.aligner.name(),
                bin.display()
            ))
        })?;
    let mut engine = EngineChild {
        child,
        name: config.aligner.name(),
        reaped: false,
    };
    let stdout = engine.child.stdout.take().ok_or_else(|| {
        AlignerError::Validation(format!("{} stdout was not captured", config.aligner.name()))
    })?;
    let mut sam = BufReader::new(stdout);
    let mut sam_line = String::new();
    let sq = five_base_read_sq_header(&mut sam)
        .map_err(|e| engine.failure(&format!("output could not be read ({e})")))?;
    if sq.is_empty() {
        return Err(engine.failure("ended before writing its SAM header"));
    }
    check_contigs_match(&genome_contigs(genome), &sq, "bwa-mem3 output header")?;

    let mut r1 = open_reader(read_1)?;
    let mut r2 = open_reader(read_2)?;
    let (skip, upto) = (config.read_processing.skip, config.read_processing.upto);
    let mut count: u64 = 0;
    // #787 UMI dedup (PE): key on both mates' UMIs + the R1 chrom/pos/strand.
    let umi_len = config.five_base_umi_len;
    let mut seen: std::collections::HashSet<(Vec<u8>, Vec<u8>, String, u32, u16)> =
        std::collections::HashSet::new();
    let mut dups: u64 = 0;
    let mut stopped_early = false;
    while let Some((id1, seq1, plus1, qual1)) = read_fastq_record(&mut r1)? {
        let Some((id2, seq2, plus2, qual2)) = read_fastq_record(&mut r2)? else {
            return Err(AlignerError::Validation(format!(
                "{} has fewer reads than {}",
                read_2.display(),
                read_1.display()
            )));
        };
        count += 1;
        // Each pair always yields TWO primaries (mapped or unmapped); consume them to stay
        // in lockstep even for skipped reads.
        let a = five_base_next_primary(&mut sam, &mut sam_line)
            .map_err(|e| engine.failure(&format!("output could not be read ({e})")))?;
        let b = five_base_next_primary(&mut sam, &mut sam_line)
            .map_err(|e| engine.failure(&format!("output could not be read ({e})")))?;
        if let Some(s) = skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = upto
            && u > 0
            && count > u
        {
            stopped_early = true;
            break;
        }
        let (Some(a), Some(b)) = (a, b) else {
            return Err(engine.failure("produced fewer PE records than read pairs (desync)"));
        };
        // Identify R1 (FLAG 0x40) and R2 (FLAG 0x80) within the pair.
        let (rec1, rec2) = if a.flag & 0x40 != 0 {
            (&a, &b)
        } else {
            (&b, &a)
        };

        // #787: force whitespace truncation (see the SE path) — the engine truncates the
        // QNAME at the first space, so the real Illumina header's `1:N:0:` comment must be
        // dropped here too or every pair desyncs.
        let identifier = five_base_fastq_id(&id1);
        five_base_check_lockstep(config.aligner.name(), count, &identifier, rec1, "R1")?;
        five_base_check_lockstep(
            config.aligner.name(),
            count,
            &five_base_fastq_id(&id2),
            rec2,
            "R2",
        )?;
        let seq1_uc: Vec<u8> = convert::chomp_newline(&seq1).to_ascii_uppercase();
        let seq2_uc: Vec<u8> = convert::chomp_newline(&seq2).to_ascii_uppercase();
        let qual1_bytes: Vec<u8> = convert::chomp_newline(&qual1).to_vec();
        let qual2_bytes: Vec<u8> = convert::chomp_newline(&qual2).to_vec();

        // UMI dedup (accepted pairs only): drop a pair whose (R1 UMI, R2 UMI, chrom,
        // R1 pos, R1 strand) was already seen.
        if umi_len > 0 && five_base_pair_geometry(rec1, rec2).is_some() {
            let u1: Vec<u8> = seq1_uc.iter().take(umi_len).copied().collect();
            let u2: Vec<u8> = seq2_uc.iter().take(umi_len).copied().collect();
            if !seen.insert((u1, u2, rec1.rname.clone(), rec1.pos, rec1.flag & 0x10)) {
                dups += 1;
                continue;
            }
        }
        counters.sequences_count += 1;
        let (mut out1, mut out2) = match five_base_emit_pe_record(
            rec1,
            rec2,
            &identifier,
            &seq1_uc,
            &qual1_bytes,
            &seq2_uc,
            &qual2_bytes,
            genome,
            refid,
            config.phred64,
            config.dovetail,
            config.strand_id,
            config.five_base_baseq,
            umi_len,
            counters,
        )? {
            FiveBasePair::Emit(pair) => *pair,
            FiveBasePair::NoAlignment => {
                if let (Some(w1), Some(w2)) = (sinks.unmapped_1.as_mut(), sinks.unmapped_2.as_mut())
                {
                    write_raw_fastq_record(w1, &[&id1, &seq1, &plus1, &qual1])?;
                    write_raw_fastq_record(w2, &[&id2, &seq2, &plus2, &qual2])?;
                }
                continue;
            }
            FiveBasePair::Rejected => continue,
        };
        // #787 carry each mate's raw UMI (RX:Z:) for inspectability / future PE duplex.
        if config.five_base_umi_qname {
            if let Some(rx) = crate::io::umi::extract_barcode(identifier.as_bytes()) {
                out1.set_rx(rx);
                out2.set_rx(rx);
            }
        } else if umi_len > 0 {
            out1.set_rx(&seq1_uc.iter().take(umi_len).copied().collect::<Vec<u8>>());
            out2.set_rx(&seq2_uc.iter().take(umi_len).copied().collect::<Vec<u8>>());
        }
        write_record(&mut sinks.bam, &out1)?;
        write_record(&mut sinks.bam, &out2)?;
    }

    if stopped_early {
        // `--upto` was reached: the engine's remaining output is not needed.
        drop(sam);
        drop(engine);
    } else {
        let extra = five_base_next_primary(&mut sam, &mut sam_line)
            .map_err(|e| engine.failure(&format!("output could not be read ({e})")))?;
        if extra.is_some() {
            return Err(engine.failure("produced more records than read pairs"));
        }
        if read_fastq_record(&mut r2)?.is_some() {
            return Err(AlignerError::Validation(format!(
                "{} has more reads than {}",
                read_2.display(),
                read_1.display()
            )));
        }
        engine.finish()?;
    }
    if umi_len > 0 {
        eprintln!(
            "{} UMI dedup (umi_len {umi_len}): removed {dups} duplicate pair(s).",
            config.five_base_chemistry.label()
        );
    }
    Ok(())
}

/// A FASTQ header as the aligner reports it: `@` dropped, cut at the first whitespace,
/// `/1`/`/2` stripped.
fn five_base_fastq_id(header: &[u8]) -> String {
    let fixed = convert::fix_id(convert::chomp_newline(header), true);
    strip_mate_suffix(&String::from_utf8_lossy(
        fixed.strip_prefix(b"@").unwrap_or(&fixed),
    ))
}

/// Fail if the aligner's record for read pair `pair` is not the FASTQ read `fastq_id`.
fn five_base_check_lockstep(
    aligner: &str,
    pair: u64,
    fastq_id: &str,
    rec: &SamRecord,
    mate: &str,
) -> Result<()> {
    let sam_id = strip_mate_suffix(&rec.qname);
    let fastq_id = fastq_id.trim_end_matches('\r');
    // Aligners cap QNAME at the SAM limit of 254 characters.
    let truncated = sam_id.len() >= 254 && fastq_id.starts_with(sam_id.as_str());
    if sam_id == fastq_id || truncated {
        return Ok(());
    }
    Err(AlignerError::Validation(format!(
        "{aligner} output is out of step with the FASTQ input at read pair {pair}: {mate} is \
         '{fastq_id}' in the FASTQ but '{sam_id}' in the alignment"
    )))
}

/// Fail unless `cigar` consumes exactly `read_len` read bases (M/I/S/=/X).
fn five_base_check_cigar_covers_read(
    identifier: &str,
    mate: &str,
    cigar: &str,
    read_len: usize,
) -> Result<()> {
    let covered = crate::aligner::inprocess::consumed_read_len(cigar);
    if covered == Some(read_len) {
        return Ok(());
    }
    let covered = covered.map_or_else(|| "an unparseable number of".to_string(), |n| n.to_string());
    Err(AlignerError::Validation(format!(
        "the aligner's CIGAR {cigar} for {mate} of read pair '{identifier}' covers {covered} read \
         bases, but the read has {read_len}"
    )))
}

/// CIGAR as `(length, op)` pairs; an unparseable CIGAR yields none.
fn cigar_ops(cigar: &str) -> Vec<(u64, u8)> {
    let mut ops = Vec::new();
    let mut n = 0u64;
    for b in cigar.bytes() {
        if b.is_ascii_digit() {
            n = n * 10 + u64::from(b - b'0');
        } else {
            ops.push((n, b));
            n = 0;
        }
    }
    ops
}

/// Read bases of each mate past the other mate's 5' end (a dovetail overhang), as
/// `(R1 trailing bases, R2 trailing bases, aligned bases among them)`, counted in read orientation;
/// `None` when the reverse mate ends at or before the forward mate starts (mates pointing apart).
fn five_base_overhang_lens(rec1: &SamRecord, rec2: &SamRecord) -> Option<(usize, usize, u64)> {
    let (fwd, rev, r1_forward) = if rec1.flag & 0x10 == 0 {
        (rec1, rec2, true)
    } else {
        (rec2, rec1, false)
    };
    let (fwd_ops, rev_ops) = (cigar_ops(&fwd.cigar), cigar_ops(&rev.cigar));
    let span = |r: &SamRecord, ops: &[(u64, u8)]| {
        let start = u64::from(r.pos.saturating_sub(1));
        let len: u64 = ops
            .iter()
            .filter(|(_, op)| matches!(op, b'M' | b'D' | b'N' | b'=' | b'X'))
            .map(|(n, _)| n)
            .sum();
        (start, start + len)
    };
    let ((fs, fe), (rs, re)) = (span(fwd, &fwd_ops), span(rev, &rev_ops));
    if re <= fs {
        return None;
    }
    // The reverse mate's SEQ prefix left of the forward mate's start.
    let (mut q_rev, mut al_rev, mut rp) = (0u64, 0u64, rs);
    for &(n, op) in &rev_ops {
        match op {
            b'S' => q_rev += n,
            b'M' | b'=' | b'X' => {
                let take = n.min(fs.saturating_sub(rp));
                q_rev += take;
                al_rev += take;
                rp += take;
                if take < n {
                    break;
                }
            }
            b'I' if rp < fs => {
                q_rev += n;
                al_rev += n;
            }
            b'I' => break,
            b'D' | b'N' => rp += n,
            _ => {}
        }
    }
    // The forward mate's SEQ suffix right of the reverse mate's end.
    let (mut q_fwd, mut al_fwd, mut rp) = (0u64, 0u64, fe);
    for &(n, op) in fwd_ops.iter().rev() {
        match op {
            b'S' => q_fwd += n,
            b'M' | b'=' | b'X' => {
                let take = n.min(rp.saturating_sub(re));
                q_fwd += take;
                al_fwd += take;
                rp -= take;
                if take < n {
                    break;
                }
            }
            b'I' if rp > re => {
                q_fwd += n;
                al_fwd += n;
            }
            b'I' => break,
            b'D' | b'N' => rp = rp.saturating_sub(n),
            _ => {}
        }
    }
    // Clipped bases are masked with an overhang but never on their own.
    let k_rev = if al_rev > 0 { q_rev as usize } else { 0 };
    let k_fwd = if al_fwd > 0 { q_fwd as usize } else { 0 };
    let aligned = al_rev + al_fwd;
    Some(if r1_forward {
        (k_fwd, k_rev, aligned)
    } else {
        (k_rev, k_fwd, aligned)
    })
}

/// The overhang lengths of a pair Bismark accepts: both mates mapped and flagged proper, on one
/// contig, on opposite strands and pointing at each other; `None` for any other pair.
fn five_base_pair_geometry(rec1: &SamRecord, rec2: &SamRecord) -> Option<(usize, usize, u64)> {
    let accepted = rec1.flag & 0x2 != 0
        && rec2.flag & 0x2 != 0
        && rec1.flag & 0x4 == 0
        && rec2.flag & 0x4 == 0
        && rec1.rname == rec2.rname
        && (rec1.flag ^ rec2.flag) & 0x10 != 0;
    if accepted {
        five_base_overhang_lens(rec1, rec2)
    } else {
        None
    }
}

/// What one 5-Base read pair becomes.
#[derive(Debug)]
enum FiveBasePair {
    /// A proper pair: its two Bismark records.
    Emit(Box<(crate::io::BismarkRecord, crate::io::BismarkRecord)>),
    /// Not a proper pair, a mate unmapped, or a rejected orientation: `--unmapped` gets it.
    NoAlignment,
    /// The genomic window could not be extracted (chromosome edge): written nowhere.
    Rejected,
}

#[cfg(test)]
impl FiveBasePair {
    fn emitted(self) -> Option<(crate::io::BismarkRecord, crate::io::BismarkRecord)> {
        match self {
            FiveBasePair::Emit(pair) => Some(*pair),
            FiveBasePair::NoAlignment | FiveBasePair::Rejected => None,
        }
    }
}

/// Build the two Bismark records for one 5-Base read pair, or why it has none (not a proper
/// pair / a mate unmapped / a rejected orientation / chromosome-edge guard). Directional: the PE index is OT
/// (0) when R1 maps forward, OB (3) when R1 maps reverse — the only two orientations
/// a directional library produces. Pure (unit-testable), inverted polarity.
#[allow(clippy::too_many_arguments)]
fn five_base_emit_pe_record(
    rec1: &SamRecord,
    rec2: &SamRecord,
    identifier: &str,
    seq1_uc: &[u8],
    qual1: &[u8],
    seq2_uc: &[u8],
    qual2: &[u8],
    genome: &Genome,
    refid: &HashMap<String, usize>,
    phred64: bool,
    dovetail: bool,
    strand_id: bool,
    baseq: u8,
    umi_len: usize,
    counters: &mut Counters,
) -> Result<FiveBasePair> {
    // Require a proper pair with both mates mapped (5-Base v1: concordant pairs only).
    let proper = rec1.flag & 0x2 != 0 && rec1.flag & 0x4 == 0 && rec2.flag & 0x4 == 0;
    if !proper {
        counters.no_single_alignment_found += 1;
        return Ok(FiveBasePair::NoAlignment);
    }
    // R2's strand is derived from R1's below, so the pair must be FR/RF on one contig.
    let Some((k1, k2, overhang)) = five_base_pair_geometry(rec1, rec2) else {
        counters.five_base_pair_orientation_rejected += 1;
        counters.no_single_alignment_found += 1;
        return Ok(FiveBasePair::NoAlignment);
    };
    five_base_check_cigar_covers_read(identifier, "R1", &rec1.cigar, seq1_uc.len())?;
    five_base_check_cigar_covers_read(identifier, "R2", &rec2.cigar, seq2_uc.len())?;
    counters.unique_best_alignment_count += 1;
    let index = if rec1.flag & 0x10 != 0 { 3 } else { 0 }; // R1 reverse → OB, else OT
    let best = BestAlignmentPaired {
        chromosome: rec1.rname.clone(),
        index,
        position_1: rec1.pos,
        position_2: rec2.pos,
        cigar_1: rec1.cigar.clone(),
        cigar_2: rec2.cigar.clone(),
        md_tag_1: rec1.md_tag.clone().unwrap_or_default(),
        md_tag_2: rec2.md_tag.clone().unwrap_or_default(),
        bowtie_sequence_1: rec1.seq.clone(),
        bowtie_sequence_2: rec2.seq.clone(),
        flag_1: rec1.flag,
        flag_2: rec2.flag,
        sum_of_alignment_scores: rec1.alignment_score.unwrap_or(0)
            + rec2.alignment_score.unwrap_or(0),
        sum_of_alignment_scores_second_best: None,
        mapq: rec1.mapq.min(rec2.mapq),
    };
    let ext = extract_corresponding_genomic_sequence_paired_end(&best, genome, counters)?;
    if ext.unmodified_genomic_sequence_1.len() != seq1_uc.len() + 2
        || ext.unmodified_genomic_sequence_2.len() != seq2_uc.len() + 2
    {
        counters.genomic_sequence_could_not_be_extracted_count += 1;
        return Ok(FiveBasePair::Rejected);
    }
    let off = if phred64 { 64 } else { 33 };
    let mut call1 = mask_low_quality(seq1_uc, qual1, baseq, off);
    let mut call2 = mask_low_quality(seq2_uc, qual2, baseq, off);
    // Each mate's inline 5' UMI is never a methylation call, whether or not it was soft-clipped.
    for b in call1.iter_mut().take(umi_len) {
        *b = b'N';
    }
    for b in call2.iter_mut().take(umi_len) {
        *b = b'N';
    }
    // Bases past the mate's 5' end are adapter read-through, not genome.
    let n1 = call1.len();
    call1[n1.saturating_sub(k1)..].fill(b'N');
    let n2 = call2.len();
    call2[n2.saturating_sub(k2)..].fill(b'N');
    counters.five_base_overhang_bases_masked += overhang;
    let mc1 = methylation_call(
        &call1,
        &ext.unmodified_genomic_sequence_1,
        ext.read_conversion_1,
        true,
        counters,
    );
    let mc2 = methylation_call(
        &call2,
        &ext.unmodified_genomic_sequence_2,
        ext.read_conversion_2,
        true,
        counters,
    );
    let (mut out1, mut out2) = paired_end_sam_output(
        identifier,
        seq1_uc,
        seq2_uc,
        qual1,
        qual2,
        &best,
        &ext,
        &mc1,
        &mc2,
        refid,
        phred64,
        dovetail,
        strand_id,
        // 5-Base UMIs use --five_base_umi_qname (RX written by the 5-Base path); the general
        // --barcode/--umi tag emission is not wired here, so pass no extra tags.
        crate::aligner::output::BarcodeUmiTags::default(),
    )?;
    // #1211: carry the masked read ends so the passes that re-read SEQ skip them too.
    if umi_len > 0 || k1 > 0 {
        out1.set_mk(umi_len, k1);
    }
    if umi_len > 0 || k2 > 0 {
        out2.set_mk(umi_len, k2);
    }
    Ok(FiveBasePair::Emit(Box::new((out1, out2))))
}

/// #1211: the SEQ indices (BAM orientation) a pass that re-reads SEQ may use — the `mk`
/// tag's masked read ends excluded, as the record's own `XM` excludes them.
fn five_base_called_range(
    inner: &noodles_sam::alignment::RecordBuf,
) -> Result<std::ops::Range<usize>> {
    let (five, three) = crate::io::tags::mk(inner.data())
        .map_err(|e| AlignerError::Validation(format!("5-Base: {e}")))?
        .unwrap_or((0, 0));
    // A reverse record's SEQ is the read reverse-complemented: its 3' end comes first.
    let (lo, hi) = if u16::from(inner.flags()) & 0x10 != 0 {
        (three, five)
    } else {
        (five, three)
    };
    Ok(lo..inner.sequence().len().saturating_sub(hi))
}

/// Tracks the last R1 so its R2 counts only the positions R1 does not cover and the CpGs
/// where R1 has no information; R2 must follow its R1, with only secondary or supplementary
/// records in between.
#[derive(Default)]
struct MateSpan {
    name: Vec<u8>,
    span: std::ops::Range<usize>,
    r1_gaps: Vec<u32>,
}

/// What R1 leaves to its R2: R1's reference span, except the sorted CpG positions where
/// R1 has no information.
#[derive(Default)]
struct Covered {
    span: std::ops::Range<usize>,
    gaps: Vec<u32>,
}

impl Covered {
    fn hides(&self, rp: usize) -> bool {
        self.span.contains(&rp) && self.gaps.binary_search(&(rp as u32)).is_err()
    }
}

/// One record's CpG observations, and the CpG positions where it has no information
/// (an `N`, a base below `--five_base_baseq`, or a deletion).
struct CpgWalk {
    obs: Vec<crate::aligner::five_base_duplex::SiteObs>,
    gaps: Vec<u32>,
}

impl MateSpan {
    /// `None` for a secondary or supplementary record (skip it); otherwise the reference
    /// positions this record leaves to its R1 (empty unless it is an R2).
    fn next(
        &mut self,
        inner: &noodles_sam::alignment::RecordBuf,
        pass: &str,
        bam_path: &Path,
    ) -> Result<Option<Covered>> {
        let flags = u16::from(inner.flags());
        if flags & 0x900 != 0 {
            return Ok(None);
        }
        let name: &[u8] = inner.name().map_or(&[], |n| n.as_ref());
        let covered = if flags & 0x80 != 0 {
            if self.name != name {
                return Err(AlignerError::Validation(format!(
                    "{pass}: R2 '{}' does not follow its R1 in {}",
                    String::from_utf8_lossy(name),
                    bam_path.display()
                )));
            }
            Covered {
                span: self.span.clone(),
                gaps: std::mem::take(&mut self.r1_gaps),
            }
        } else {
            Covered::default()
        };
        if flags & 0x40 != 0 {
            self.name = name.to_vec();
            self.span = match (inner.alignment_start(), inner.alignment_end()) {
                (Some(s), Some(e)) => usize::from(s) - 1..usize::from(e),
                _ => 0..0,
            };
            self.r1_gaps.clear();
        }
        Ok(Some(covered))
    }

    /// Remember where the current R1 has no information, so its R2 can fill those CpGs.
    fn record_r1(&mut self, inner: &noodles_sam::alignment::RecordBuf, gaps: Vec<u32>) {
        let flags = u16::from(inner.flags());
        if flags & 0x40 != 0 && flags & 0x900 == 0 {
            self.r1_gaps = gaps;
        }
    }
}

/// One record's CpG-cytosine observations where `covered` does not hide them: as in `XM`,
/// only C/T at a `+` cytosine and G/A at a `-` one, at or above `baseq` (no QUAL passes).
fn cpg_observations(
    inner: &noodles_sam::alignment::RecordBuf,
    g: &[u8],
    covered: &Covered,
    baseq: u8,
) -> Result<CpgWalk> {
    use crate::aligner::five_base_duplex::SiteObs;
    use noodles_sam::alignment::record::cigar::op::Kind;

    let mut walk = CpgWalk {
        obs: Vec::new(),
        gaps: Vec::new(),
    };
    let is_cpg_c = |rp: usize| {
        let gb = g.get(rp).copied();
        (gb == Some(b'C') && g.get(rp + 1) == Some(&b'G'))
            || (gb == Some(b'G') && rp > 0 && g.get(rp - 1) == Some(&b'C'))
    };
    let Some(start) = inner.alignment_start() else {
        return Ok(walk);
    };
    let seq = inner.sequence().as_ref();
    let qual = inner.quality_scores().as_ref();
    let called = five_base_called_range(inner)?;
    let (mut ri, mut rp) = (0usize, usize::from(start) - 1);
    for op in inner.cigar().as_ref().iter() {
        let len = op.len();
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                for _ in 0..len {
                    if called.contains(&ri)
                        && !covered.hides(rp)
                        && is_cpg_c(rp)
                        && let Some(&base) = seq.get(ri)
                    {
                        let base = base.to_ascii_uppercase();
                        let plus = g[rp] == b'C';
                        if base == b'N' || (baseq > 0 && qual.get(ri).is_some_and(|&q| q < baseq)) {
                            walk.gaps.push(rp as u32);
                        } else if plus && matches!(base, b'C' | b'T') {
                            walk.obs.push(SiteObs {
                                pos0: rp as u32,
                                plus,
                                t_equivalent: base == b'T',
                            });
                        } else if !plus && matches!(base, b'G' | b'A') {
                            walk.obs.push(SiteObs {
                                pos0: rp as u32,
                                plus,
                                t_equivalent: base == b'A',
                            });
                        }
                    }
                    ri += 1;
                    rp += 1;
                }
            }
            Kind::Insertion | Kind::SoftClip => ri += len,
            Kind::Deletion | Kind::Skip => {
                // A deletion or skip between two called bases is no information at its CpGs.
                if ri > 0 && called.contains(&(ri - 1)) && called.contains(&ri) {
                    for d in rp..rp + len {
                        if is_cpg_c(d) && !covered.hides(d) {
                            walk.gaps.push(d as u32);
                        }
                    }
                }
                rp += len;
            }
            _ => {}
        }
    }
    Ok(walk)
}

/// #787 deconvolution pass: read back the just-written 5-Base BAM, build the per-CpG
/// two-strand pileup against the genome, classify each cytosine (variant vs 5mC) and
/// write `<report_path>`. Reads are in SAM forward orientation; OT reads sequence the
/// `+` strand, OB reads the `-` strand (in forward orientation). At a genomic `C` (CpG)
/// the own strand is OT and the T-equivalent allele is `T`; at a genomic `G` the own
/// strand is OB and the T-equivalent allele is `A`. R2 is called on its R1's strand, adds
/// the positions R1 does not cover and the CpGs where R1 has no information, and must
/// follow its R1.
fn run_five_base_deconvolution(
    genome: &Genome,
    bam_path: &Path,
    report_path: &Path,
    baseq: u8,
) -> Result<()> {
    use crate::aligner::five_base_deconv::{
        DEFAULT_MIN_OPP_DEPTH, DEFAULT_VARIANT_OPP_FRAC, Deconvoluter,
    };
    use crate::io::BismarkStrand::{CTOB, CTOT, OB, OT};

    let mut reader = crate::io::BamReader::from_path_without_sort_check(bam_path)
        .map_err(|e| AlignerError::Validation(format!("deconvolution: open BAM: {e}")))?;
    let mut dec = Deconvoluter::default();
    let mut mates = MateSpan::default();

    for rec in reader.records() {
        let rec = rec.map_err(|e| AlignerError::Validation(format!("deconvolution: {e}")))?;
        let inner = rec.inner();
        let Some(covered) = mates.next(inner, "deconvolution", bam_path)? else {
            continue; // secondary / supplementary
        };
        let flags = u16::from(inner.flags());
        if flags & 0x4 != 0 {
            continue; // unmapped
        }
        let xr = crate::io::tags::xr(inner.data())
            .map_err(|e| AlignerError::Validation(format!("deconvolution: XR: {e}")))?;
        let xg = crate::io::tags::xg(inner.data())
            .map_err(|e| AlignerError::Validation(format!("deconvolution: XG: {e}")))?;
        let strand = crate::io::BismarkStrand::from_xr_xg(xr, xg)
            .map_err(|e| AlignerError::Validation(format!("deconvolution: strand: {e}")))?;
        // R2 (CTOT/CTOB) is called against its R1's strand, as in the core `XM`.
        let (is_ot, is_ob) = (matches!(strand, OT | CTOT), matches!(strand, OB | CTOB));
        let Some(ref_id) = inner.reference_sequence_id() else {
            continue;
        };
        let Some(chrom) = genome.sq_order.get(ref_id) else {
            continue;
        };
        let Some(g) = genome.get(chrom) else { continue };
        let walk = cpg_observations(inner, g, &covered, baseq)?;
        mates.record_r1(inner, walk.gaps);
        for o in walk.obs {
            let own = if o.plus { is_ot } else { is_ob };
            dec.observe(chrom, o.pos0, o.plus, own, o.t_equivalent);
        }
    }

    let mut w = BufWriter::new(staging::create(report_path)?);
    let s = dec.write_report(&mut w, DEFAULT_MIN_OPP_DEPTH, DEFAULT_VARIANT_OPP_FRAC)?;
    w.flush()?;
    eprintln!(
        "5-Base deconvolution: {} variant CpG(s), {} methylation site(s), {} undetermined \
         ({} of {} calls at non-variant sites are methylated). Report: {}",
        s.variants,
        s.methylation_sites,
        s.undetermined,
        s.methylated_calls,
        s.total_calls,
        report_path.display()
    );
    Ok(())
}

/// #787 PAIRED-END duplex pass over a 5-Base `_pe.bam`. The nonrandom-duplex library
/// sequences each molecule as TWO read-pairs (top-strand + bottom-strand) with swapped
/// UMIs; both map to the SAME fragment, so families key on the FRAGMENT outer span
/// (POS + mate-pos + TLEN) plus the canonical dual UMI, and the two pairs land in one
/// family without explicit R1/R2 pairing. The MOLECULE strand (which duplex pair:
/// `R1-forward == OT`) drives both family pairing and per-CpG own/opposite: R2 maps the
/// other way but reads the copy of its R1's strand, so its bases are that strand's (#1222).
/// R2 adds the positions its R1 does not cover (#1227) and the CpGs where R1 has no
/// information (#1238).
fn run_five_base_duplex_pe(
    genome: &Genome,
    bam_path: &Path,
    report_path: &Path,
    umi_swap: Option<crate::aligner::five_base_duplex::UmiSwap>,
    baseq: u8,
) -> Result<crate::aligner::five_base_duplex::DuplexSummary> {
    use crate::aligner::five_base_duplex::{DuplexFamilies, DuplexKey, canonical_umi};

    let mut reader = crate::io::BamReader::from_path_without_sort_check(bam_path)
        .map_err(|e| AlignerError::Validation(format!("duplex-pe: open BAM: {e}")))?;
    let mut fams = DuplexFamilies::default();
    let mut missing_umi = false;
    let mut mates = MateSpan::default();

    for rec in reader.records() {
        let rec = rec.map_err(|e| AlignerError::Validation(format!("duplex-pe: {e}")))?;
        let inner = rec.inner();
        let Some(covered) = mates.next(inner, "duplex-pe", bam_path)? else {
            continue; // secondary / supplementary
        };
        let flag = u16::from(inner.flags());
        // Concordant pairs only (the 5-Base PE path emits proper pairs).
        if flag & 0x4 != 0 || flag & 0x2 == 0 {
            continue;
        }
        let tlen = inner.template_length();
        if tlen == 0 {
            continue;
        }
        let Some(ref_id) = inner.reference_sequence_id() else {
            continue;
        };
        let Some(chrom) = genome.sq_order.get(ref_id) else {
            continue;
        };
        let Some(g) = genome.get(chrom) else { continue };
        let Some(start) = inner.alignment_start() else {
            continue;
        };
        let pos0 = usize::from(start) - 1;
        let Some(mate) = inner.mate_alignment_start() else {
            continue;
        };
        let mate0 = usize::from(mate) - 1;
        // Fragment outer span: identical for both mates and for the swapped-UMI partner.
        let frag_start = pos0.min(mate0) as u32;
        let frag_end = frag_start + tlen.unsigned_abs();

        // Molecule strand (which duplex pair): R1-forward / R2-reverse ⇒ top-strand pair
        // (OT); R1-reverse / R2-forward ⇒ bottom-strand pair (OB).
        let molecule_is_ot = (flag & 0x40 != 0) == (flag & 0x10 == 0);

        let canon_umi: Vec<u8> = if let Some(swap) = umi_swap {
            match crate::io::tags::rx(inner.data()) {
                Ok(Some(raw)) => canonical_umi(raw, swap),
                _ => {
                    missing_umi = true;
                    Vec::new()
                }
            }
        } else {
            Vec::new()
        };

        let walk = cpg_observations(inner, g, &covered, baseq)?;
        mates.record_r1(inner, walk.gaps);
        let obs = walk.obs;
        let key = DuplexKey {
            chrom: chrom.clone(),
            start: frag_start,
            end: frag_end,
            canon_umi,
        };
        fams.add_read(key, molecule_is_ot, obs);
    }

    if umi_swap.is_none() || missing_umi {
        eprintln!(
            "Note: --five_base_duplex (PE) without per-read UMIs (use --five_base_umi_qname) \
             keys families on fragment span alone; reads from DIFFERENT molecules sharing a \
             fragment may be merged into one family."
        );
    }

    let mut w = BufWriter::new(staging::create(report_path)?);
    let s = w_duplex_report(&mut w, &fams)?;
    w.flush()?;
    eprintln!(
        "5-Base duplex (PE): {} family(ies), {} duplex-paired, {} singleton(s); {} methylation \
         site(s), {} variant site(s), {} undetermined ({} of {} calls at non-variant sites are \
         methylated). Report: {}",
        s.total_families,
        s.duplex_paired,
        s.singletons,
        s.methylation_sites,
        s.variant_sites,
        s.undetermined_sites,
        s.methylated_calls,
        s.total_calls,
        report_path.display()
    );
    Ok(s)
}

/// Thin wrapper so the duplex report uses the module's default thresholds.
fn w_duplex_report<W: std::io::Write>(
    w: &mut W,
    fams: &crate::aligner::five_base_duplex::DuplexFamilies,
) -> std::io::Result<crate::aligner::five_base_duplex::DuplexSummary> {
    use crate::aligner::five_base_deconv::DEFAULT_VARIANT_OPP_FRAC;
    use crate::aligner::five_base_duplex::DUPLEX_MIN_OPP_DEPTH;
    fams.write_report(w, DUPLEX_MIN_OPP_DEPTH, DEFAULT_VARIANT_OPP_FRAC)
}

/// #1104: consensus output destinations, per `--five_base_emit_multiplicity`. The
/// variant shape makes an impossible path/mode combination unrepresentable.
enum EmitPaths<'a> {
    Duplex(&'a Path),
    Simplex(&'a Path),
    Both { duplex: &'a Path, simplex: &'a Path },
}

/// #787 duplex CONSENSUS collapse: re-read the 5-Base BAM, group reads into duplex
/// families (same as the duplex pass), and emit ONE consensus read per paired family
/// into a separate `<out>.5base_consensus.bam`. The consensus uses the asymmetric 5mC>T
/// rule ([`crate::aligner::five_base_duplex::consensus_base`]): at a CpG the own strand carries
/// the call and the opposite strand is the variant check (a cytosine gone on both
/// strands is masked to `N`, so the methylation call becomes `.`); other positions
/// reconcile by agreement/quality. The consensus carries a standard single-strand
/// Bismark `XM`/`XR`/`XG`. Each member is mapped to reference coordinates by a CIGAR
/// walk, so soft-clips (e.g. an inline UMI prefix) and indels are handled.
///
/// #1104: SIMPLEX (single-strand) families are emitted too when `outputs` says so, to
/// their own BAM — one record per family, on the molecule's own strand, collapsed the
/// moment the family's last record arrives in PASS 2 (emit-and-evict on PASS 1's exact
/// counts, so peak memory is the in-flight families). In the default duplex-only mode
/// they are skipped exactly as before.
///
/// Families are keyed like the duplex pass on the FRAGMENT outer span (POS + mate-pos +
/// TLEN; 5-Base is paired-end). The MOLECULE strand (which duplex pair) gates pairing and
/// buckets reads for reconciliation: at each reference position the OT-molecule reads and
/// the OB-molecule reads are each reduced to their highest-quality base, then combined by
/// [`consensus_base`] (own = OT at a `+` CpG / OB at a `-` CpG).
#[allow(clippy::too_many_arguments)]
fn run_five_base_consensus(
    genome: &Genome,
    refid: &HashMap<String, usize>,
    bam_paths: &[&Path],
    outputs: EmitPaths<'_>,
    header: &noodles_sam::Header,
    umi_swap: Option<crate::aligner::five_base_duplex::UmiSwap>,
    min_mapq: u8,
) -> Result<()> {
    use crate::aligner::five_base_duplex::{SiteKind, canonical_umi, consensus_base};
    use noodles_sam::alignment::record::cigar::op::Kind;
    use std::collections::{HashMap, HashSet};

    /// One member's aligned read, as a reference-position → `(base, phred)` map built by
    /// walking the CIGAR (soft-clips/indels handled). `start`/`end` bound the span.
    struct Member {
        start: u32,
        end: u32,
        covered: HashMap<u32, (u8, u8)>,
        mapq: u8,
    }
    impl Member {
        fn at(&self, p: u32) -> Option<(u8, u8)> {
            self.covered.get(&p).copied()
        }
    }
    /// A family's reads split by **molecule strand** (OT vs OB), plus the chrom + canonical
    /// UMI for emission (PASS 2 only). The methylation call at a CpG is carried by the
    /// molecule strand that owns that cytosine (OT for a `+` CpG, OB for a `-` CpG), so the
    /// reconciliation MUST bucket by molecule strand, not coverage strand: a `-`-molecule
    /// (OB) read can be coverage-forward yet shows the unmethylated `+` base (it reads the
    /// complementary strand), which would dilute the `+` CpG 5mC signal by ~2× if mixed into
    /// the "own" bucket. See [`consensus_base`] (`ot`/`ob` args == molecule strand).
    #[derive(Default)]
    struct Fam {
        ot: Vec<Member>,
        ob: Vec<Member>,
        ref_id: usize,
        canon_umi: Vec<u8>,
    }
    fn reduce(members: &[Member], p: u32) -> Option<(u8, u8)> {
        members
            .iter()
            .filter_map(|m| m.at(p))
            .max_by_key(|&(_, q)| q)
    }
    /// Compact, `Copy`, heap-free family key — keeps memory bounded across the millions of
    /// (mostly singleton) families at WGS depth. The UMI is folded into a 64-bit hash;
    /// collisions only matter WITHIN one identical `(ref_id, start, end)` fragment span,
    /// where distinct UMIs are few, so they are effectively impossible.
    #[derive(Clone, Copy, PartialEq, Eq, Hash)]
    struct CKey {
        ref_id: u32,
        start: u32,
        end: u32,
        umi_hash: u64,
    }
    fn umi_hash(umi: &[u8]) -> u64 {
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        for &b in umi {
            h ^= b as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
        h
    }
    /// Per-record key info (no covered map) shared by both passes.
    struct KeyInfo {
        ckey: CKey,
        molecule_is_ot: bool,
        ref_id: usize,
        ref_start: u32,
        canon_umi: Vec<u8>,
    }
    // Per-record key extraction (no covered map), or None to skip the record.
    let key_of = |inner: &noodles_sam::alignment::RecordBuf| -> Result<Option<KeyInfo>> {
        let flag = u16::from(inner.flags());
        if flag & 0x4 != 0 || flag & 0x100 != 0 || flag & 0x800 != 0 {
            return Ok(None);
        }
        // #787 MAPQ filter (DRAGEN's MAPQ<20): drop mis-mapped reads (repeat/satellite
        // pile-ups) before they form/inflate a consensus family. Both passes use key_of,
        // so the family counts AND the covered maps see the same filtered read set.
        if min_mapq > 0 && inner.mapping_quality().map(u8::from).unwrap_or(255) < min_mapq {
            return Ok(None);
        }
        let coverage_forward = flag & 0x10 == 0;
        let Some(ref_id) = inner.reference_sequence_id() else {
            return Ok(None);
        };
        if genome.sq_order.get(ref_id).is_none() {
            return Ok(None);
        }
        let Some(start) = inner.alignment_start() else {
            return Ok(None);
        };
        let ref_start = (usize::from(start) - 1) as u32;
        let (molecule_is_ot, kstart, kend);
        if flag & 0x2 == 0 {
            return Ok(None);
        }
        let tlen = inner.template_length();
        let Some(mate) = inner.mate_alignment_start() else {
            return Ok(None);
        };
        if tlen == 0 {
            return Ok(None);
        }
        let mate0 = (usize::from(mate) - 1) as u32;
        kstart = ref_start.min(mate0);
        kend = kstart + tlen.unsigned_abs();
        molecule_is_ot = (flag & 0x40 != 0) == coverage_forward;
        let canon_umi: Vec<u8> = if let Some(swap) = umi_swap {
            match crate::io::tags::rx(inner.data()) {
                Ok(Some(raw)) => canonical_umi(raw, swap),
                _ => Vec::new(),
            }
        } else {
            Vec::new()
        };
        let ckey = CKey {
            ref_id: ref_id as u32,
            start: kstart,
            end: kend,
            umi_hash: umi_hash(&canon_umi),
        };
        Ok(Some(KeyInfo {
            ckey,
            molecule_is_ot,
            ref_id,
            ref_start,
            canon_umi,
        }))
    };

    // PASS 1 — count OT/OB reads per family (compact key only); find the paired families.
    // Iterate ALL input BAMs so a molecule's two strands pair even across lanes/files.
    let mut counts: HashMap<CKey, (u32, u32)> = HashMap::new();
    for bam_path in bam_paths {
        let mut reader = crate::io::BamReader::from_path_without_sort_check(bam_path)
            .map_err(|e| AlignerError::Validation(format!("consensus: open BAM (pass 1): {e}")))?;
        for rec in reader.records() {
            let rec = rec.map_err(|e| AlignerError::Validation(format!("consensus: {e}")))?;
            if let Some(ki) = key_of(rec.inner())? {
                let e = counts.entry(ki.ckey).or_default();
                if ki.molecule_is_ot {
                    e.0 += 1;
                } else {
                    e.1 += 1;
                }
            }
        }
    }
    // One sweep derives the paired set and (#1104, simplex modes only) the expected
    // counts + family-size histogram; `counts` is dropped either way.
    let (dpx_path, spx_path): (Option<&Path>, Option<&Path>) = match outputs {
        EmitPaths::Duplex(d) => (Some(d), None),
        EmitPaths::Simplex(s) => (None, Some(s)),
        EmitPaths::Both { duplex, simplex } => (Some(duplex), Some(simplex)),
    };
    let mut paired: HashSet<CKey> = HashSet::new();
    let mut simplex_expected: HashMap<CKey, u32> = HashMap::new();
    // #1104 read counts per simplex family: 1, 2, 3, 4, ≥5 — over ALL simplex families.
    // Read counts, not fragments: --five_base_min_mapq filters per record, so one mate
    // of a pair can survive alone and odd-sized (min 1-read) families are real.
    let mut size_hist = [0u64; 5];
    for (k, (ot, ob)) in &counts {
        if *ot > 0 && *ob > 0 {
            paired.insert(*k);
        } else if spx_path.is_some() {
            let n = ot + ob;
            debug_assert!(n >= 1, "a family in `counts` must hold at least one read");
            simplex_expected.insert(*k, n);
            size_hist[(n as usize).min(5) - 1] += 1;
        }
    }
    drop(counts); // free the per-family counters before pass 2

    // Writers up front: an empty run must still leave valid header-only BAMs.
    let mut dpx_writer = match dpx_path {
        Some(p) => Some(
            crate::io::BamWriter::from_path(&staging::stage(p)?, header.clone())
                .map_err(|e| AlignerError::Validation(format!("consensus: create BAM: {e}")))?,
        ),
        None => None,
    };
    let mut spx_writer = match spx_path {
        Some(p) => Some(
            crate::io::BamWriter::from_path(&staging::stage(p)?, header.clone()).map_err(|e| {
                AlignerError::Validation(format!("simplex consensus: create BAM: {e}"))
            })?,
        ),
        None => None,
    };

    /// Collapse one family and write one record per entry in `flags`; Ok(true) when
    /// at least one record was written (false = a skip guard fired). `mx` is the
    /// consensus-multiplicity tag; `None` (the default duplex-only mode) writes no
    /// tag. A simplex family passes its OWN molecule strand's flag only: the
    /// suppressed opposite record would not be empty but WRONG — at the opposite
    /// strand's non-CpG cytosines `reconcile_generic` passes the own-strand base
    /// through, which a GA/CT call would read as calls for a strand never sequenced.
    #[allow(clippy::too_many_arguments)]
    fn emit_family(
        fam: &Fam,
        genome: &Genome,
        refid: &HashMap<String, usize>,
        flags: &[u16],
        qname_prefix: &str,
        mx: Option<i32>,
        writer: &mut crate::io::BamWriter<std::io::BufWriter<File>>,
    ) -> Result<bool> {
        let Some(chrom) = genome.sq_order.get(fam.ref_id) else {
            return Ok(false);
        };
        let Some(g) = genome.get(chrom) else {
            return Ok(false);
        };
        let members = fam.ot.iter().chain(fam.ob.iter());
        let start = members.clone().map(|m| m.start).min().unwrap_or(0);
        let end = members.clone().map(|m| m.end).max().unwrap_or(0);
        let mapq = members.map(|m| m.mapq).min().unwrap_or(0);
        if end <= start {
            return Ok(false);
        }
        let mut cons_seq: Vec<u8> = Vec::with_capacity((end - start) as usize);
        let mut cons_qual: Vec<u8> = Vec::with_capacity((end - start) as usize);
        for p in start..end {
            let pu = p as usize;
            let kind = if g.get(pu) == Some(&b'C') && g.get(pu + 1) == Some(&b'G') {
                SiteKind::PlusCpG
            } else if g.get(pu) == Some(&b'G') && pu > 0 && g.get(pu - 1) == Some(&b'C') {
                SiteKind::MinusCpG
            } else {
                SiteKind::Other
            };
            let (b, q) = consensus_base(kind, reduce(&fam.ot, p), reduce(&fam.ob, p));
            cons_seq.push(b);
            cons_qual.push(q.saturating_add(33)); // phred → ASCII for the SAM QUAL field
        }

        // Synthesize the consensus and run it through the same inverted-call emit path
        // as a normal 5-Base read. `cons_seq` is +ref-oriented; a duplex family holds
        // BOTH strands' calls (PlusCpG → T/C at a genomic C; MinusCpG → A/G at a
        // genomic G) and emits TWICE — a forward record (FLAG 0 → CT call → `+`-strand
        // CpGs) AND a reverse record (FLAG 0x10 → GA call → `-`-strand CpGs), so each
        // CpG dinucleotide is scored from both cytosines. The BAM SEQ stays
        // +ref-oriented for both (SAM convention).
        let umi_str = if fam.canon_umi.is_empty() {
            "NA".to_string()
        } else {
            String::from_utf8_lossy(&fam.canon_umi).into_owned()
        };
        let qname = format!("{qname_prefix}:{chrom}:{start}-{end}:{umi_str}");
        let mut wrote_any = false;
        for &flag in flags {
            // The emit path takes the read in READ (5'->3') orientation: for a reverse
            // record single_end_sam_output revcomps it back to +ref for the BAM, and the
            // GA call + genomic extraction are read-oriented. cons_seq/cons_qual are
            // +ref, so the reverse record passes their reverse-complement / reverse
            // (matching a real OB read, whose raw FastQ seq is read-oriented).
            let (eseq, equal): (Vec<u8>, Vec<u8>) = if flag & 0x10 != 0 {
                let mut q = cons_qual.clone();
                q.reverse();
                (crate::aligner::output::revcomp(&cons_seq), q)
            } else {
                (cons_seq.clone(), cons_qual.clone())
            };
            let sam = SamRecord {
                qname: qname.clone(),
                flag,
                rname: chrom.clone(),
                pos: start + 1,
                mapq,
                cigar: format!("{}M", eseq.len()),
                seq: String::from_utf8_lossy(&eseq).into_owned(),
                qual: String::from_utf8_lossy(&equal).into_owned(),
                alignment_score: Some(0),
                second_best: None,
                md_tag: None,
                raw_line: String::new(),
            };
            let mut counters = Counters::default();
            if let Some(mut record) = five_base_emit_record(
                &sam,
                &qname,
                &eseq,
                &equal,
                genome,
                refid,
                false, // consensus QUAL is phred33
                0,     // no base-quality masking on the consensus
                &mut counters,
            )? {
                if let Some(m) = mx {
                    record.set_mx(m);
                }
                write_record(writer, &record)?;
                wrote_any = true;
            }
        }
        Ok(wrote_any)
    }

    /// Every ledger mismatch means the input changed between the two passes.
    fn ledger_msg(e: crate::aligner::five_base_duplex::LedgerError) -> AlignerError {
        use crate::aligner::five_base_duplex::LedgerError;
        AlignerError::Validation(match e {
            LedgerError::UnknownKey => "consensus: pass 2 saw a simplex family pass 1 never \
                 counted — the input changed between passes"
                .into(),
            LedgerError::AfterEmission => "consensus: a record arrived for an already-collapsed \
                 simplex family — the input changed between passes"
                .into(),
            LedgerError::Residual(n) => format!(
                "consensus: {n} simplex family(ies) incomplete at end of input — pass 1 and \
                 pass 2 disagree (input changed mid-run?)"
            ),
        })
    }

    // PASS 2 — paired families' members are stored (only when duplex is emitted);
    // simplex families flow through the ledger and collapse the moment they complete.
    let n_simplex_families = simplex_expected.len() as u64;
    let mut fams: HashMap<CKey, Fam> = HashMap::new();
    let mut ledger: crate::aligner::five_base_duplex::SimplexLedger<CKey, Fam> =
        crate::aligner::five_base_duplex::SimplexLedger::new(simplex_expected);
    let (mut emitted_spx, mut skipped_spx) = (0u64, 0u64);
    for bam_path in bam_paths {
        let mut reader = crate::io::BamReader::from_path_without_sort_check(bam_path)
            .map_err(|e| AlignerError::Validation(format!("consensus: open BAM (pass 2): {e}")))?;
        for rec in reader.records() {
            let rec = rec.map_err(|e| AlignerError::Validation(format!("consensus: {e}")))?;
            let inner = rec.inner();
            let Some(ki) = key_of(inner)? else {
                continue;
            };
            let is_paired_fam = paired.contains(&ki.ckey);
            if is_paired_fam && dpx_path.is_none() {
                continue; // simplex-only mode: these are the report's duplex figure, never stored
            }
            if !is_paired_fam && spx_path.is_none() {
                continue; // singleton family — never produces a consensus, so don't store it
            }
            let (molecule_is_ot, ref_id, ref_start) = (ki.molecule_is_ot, ki.ref_id, ki.ref_start);
            // Build the per-reference-position (base, phred) map for this read.
            let seq = inner.sequence().as_ref();
            let called = five_base_called_range(inner)?;
            let quals = inner.quality_scores().as_ref();
            let mut covered: HashMap<u32, (u8, u8)> = HashMap::new();
            let (mut ri, mut rp) = (0usize, ref_start);
            for op in inner.cigar().as_ref().iter() {
                let len = op.len();
                match op.kind() {
                    Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                        for _ in 0..len {
                            if called.contains(&ri)
                                && let Some(&b) = seq.get(ri)
                            {
                                let q = quals.get(ri).copied().unwrap_or(40);
                                covered.insert(rp, (b.to_ascii_uppercase(), q));
                            }
                            ri += 1;
                            rp += 1;
                        }
                    }
                    Kind::Insertion | Kind::SoftClip => ri += len,
                    Kind::Deletion | Kind::Skip => rp += len as u32,
                    Kind::HardClip | Kind::Pad => {}
                }
            }
            let member = Member {
                start: ref_start,
                end: rp,
                covered,
                mapq: inner.mapping_quality().map(u8::from).unwrap_or(255),
            };
            let add = |fam: &mut Fam| {
                fam.ref_id = ref_id;
                if fam.canon_umi.is_empty() {
                    fam.canon_umi = ki.canon_umi;
                }
                if molecule_is_ot {
                    fam.ot.push(member);
                } else {
                    fam.ob.push(member);
                }
            };
            if is_paired_fam {
                add(fams.entry(ki.ckey).or_default());
                continue;
            }
            // #1104 emit-and-evict: collapse this simplex family as soon as its last
            // expected record arrives, so peak memory is the in-flight families.
            let Some(fam) = ledger.arrive_with(ki.ckey, add).map_err(ledger_msg)? else {
                continue;
            };
            // OT-only → forward record; OB-only → reverse record. Its own strand only.
            let flag: [u16; 1] = if fam.ob.is_empty() { [0] } else { [0x10] };
            let writer = spx_writer
                .as_mut()
                .expect("simplex writer exists whenever the ledger yields a family");
            if emit_family(&fam, genome, refid, &flag, "spx", Some(1), writer)? {
                emitted_spx += 1;
            } else {
                skipped_spx += 1;
            }
        }
    }
    ledger.finish().map_err(ledger_msg)?;

    let (mut emitted, mut skipped) = (0u64, 0u64);
    if let Some(writer) = dpx_writer.as_mut() {
        // Emit in sorted key order: HashMap iteration order is random per process.
        let mut order: Vec<CKey> = fams.keys().copied().collect();
        order.sort_unstable_by_key(|k| (k.ref_id, k.start, k.end, k.umi_hash));
        for fam in order.iter().map(|k| &fams[k]) {
            // All families here are paired (filtered in pass 2). Both strands' calls are
            // present, so both records are emitted.
            let mx = spx_path.is_some().then_some(2);
            if emit_family(fam, genome, refid, &[0u16, 0x10], "dpx", mx, writer)? {
                emitted += 1;
            } else {
                skipped += 1; // chromosome-edge guard, etc.
            }
        }
    }

    if let Some(w) = dpx_writer {
        w.finish()
            .map_err(|e| AlignerError::Validation(format!("consensus: finalise BAM: {e}")))?;
    }
    if let Some(w) = spx_writer {
        w.finish().map_err(|e| {
            AlignerError::Validation(format!("simplex consensus: finalise BAM: {e}"))
        })?;
    }
    if let Some(p) = dpx_path {
        eprintln!(
            "5-Base duplex consensus (PE): {emitted} consensus read(s) emitted, {skipped} \
             family(ies) skipped. BAM: {}",
            p.display()
        );
    }
    if let Some(p) = spx_path {
        // Simplex-only mode prints no duplex line, so the excluded families are named here.
        let duplex_note = match dpx_path {
            None => format!(
                "; {} duplex family(ies) not written in this mode",
                paired.len()
            ),
            Some(_) => String::new(),
        };
        // Read counts, not fragments: a per-record MAPQ filter can orphan one mate.
        eprintln!(
            "5-Base simplex consensus (PE): {emitted_spx} consensus read(s) emitted, \
             {skipped_spx} family(ies) skipped, of {n_simplex_families} single-strand \
             family(ies){duplex_note} [reads per family 1:{} 2:{} 3:{} 4:{} >=5:{}]. BAM: {}",
            size_hist[0],
            size_hist[1],
            size_hist[2],
            size_hist[3],
            size_hist[4],
            p.display()
        );
    }
    Ok(())
}

/// Read one 4-line FastQ record (owned id/seq/plus/qual lines incl. trailing `\n`),
/// or `None` at EOF / a truncated final record.
#[allow(clippy::type_complexity)]
fn read_fastq_record<R: BufRead>(
    reader: &mut R,
) -> Result<Option<(Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>)>> {
    let (mut id, mut seq, mut plus, mut qual) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let n1 = reader.read_until(b'\n', &mut id)?;
    let n2 = reader.read_until(b'\n', &mut seq)?;
    let n3 = reader.read_until(b'\n', &mut plus)?;
    let n4 = reader.read_until(b'\n', &mut qual)?;
    if n1 == 0 || n2 == 0 || n3 == 0 || n4 == 0 {
        return Ok(None);
    }
    Ok(Some((id, seq, plus, qual)))
}

/// Write one FASTQ record's four lines as read; a last line without a newline gets one.
fn write_raw_fastq_record<W: Write>(w: &mut W, lines: &[&[u8]; 4]) -> Result<()> {
    for line in lines {
        w.write_all(line)?;
        if !line.ends_with(b"\n") {
            w.write_all(b"\n")?;
        }
    }
    Ok(())
}

/// Strip a trailing `/1` or `/2` mate suffix from a read id (minimap2 reports the
/// bare name for both mates; the PE record name carries no mate suffix).
fn strip_mate_suffix(id: &str) -> String {
    id.strip_suffix("/1")
        .or_else(|| id.strip_suffix("/2"))
        .unwrap_or(id)
        .to_string()
}

/// A per-record aux writer (`--unmapped`/`--ambiguous`). The single-core path
/// writes gzip inline (`Gz`); a Phase-9b chunk worker writes **plain** (`Plain`)
/// to a temp file that the ordered merge re-emits through ONE `GzEncoder`
/// (`parallel::merge_aux_gz`) — a single-member gz stream raw-identical to
/// `--parallel 1` (PLAN §3.5). Both variants implement [`Write`] so the
/// per-read routing in `drive_merge`/`drive_merge_pe` is writer-agnostic.
// The `Gz` variant (a `GzEncoder` compression state) is larger than `Plain`, but an
// `AuxWriter` is held singly (one per sink, ≤4 per `PeSinks`), never in a hot
// collection, so the size difference is irrelevant — boxing would add pointless
// indirection.
#[allow(clippy::large_enum_variant)]
enum AuxWriter {
    /// Inline gzip (single-core / `--parallel 1`).
    Gz(GzEncoder<BufWriter<File>>),
    /// Plain bytes (a Phase-9b chunk worker; gz happens at the merge).
    Plain(BufWriter<File>),
}

impl Write for AuxWriter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match self {
            AuxWriter::Gz(w) => w.write(buf),
            AuxWriter::Plain(w) => w.write(buf),
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            AuxWriter::Gz(w) => w.flush(),
            AuxWriter::Plain(w) => w.flush(),
        }
    }
}

impl AuxWriter {
    /// Finalise: gz writes its trailer (`finish`), then both drain their buffer.
    /// Neither flushes mid-stream: that would force a deflate block boundary and
    /// break the merge's raw-byte identity (PLAN §3.5 invariant).
    fn finish(self) -> std::io::Result<()> {
        match self {
            AuxWriter::Gz(w) => w.finish()?.flush(),
            AuxWriter::Plain(mut w) => w.flush(),
        }
    }
}

/// The per-read output sinks for one read file (or one Phase-9b chunk): the
/// Bismark BAM plus the optional `--ambig_bam` and the `--unmapped`/`--ambiguous`
/// aux writers (gzip for single-core, plain for a chunk worker — see [`AuxWriter`]).
struct Sinks {
    bam: BamWriter<BufWriter<File>>,
    ambig_bam: Option<BamWriter<BufWriter<File>>>,
    unmapped: Option<AuxWriter>,
    ambiguous: Option<AuxWriter>,
}

impl Sinks {
    /// Finalise every open sink (BGZF EOF markers + gzip trailers).
    fn finish(self) -> Result<()> {
        self.bam
            .finish()
            .map_err(|e| AlignerError::Validation(format!("failed to finalise BAM: {e}")))?;
        if let Some(ab) = self.ambig_bam {
            ab.finish().map_err(|e| {
                AlignerError::Validation(format!("failed to finalise ambig BAM: {e}"))
            })?;
        }
        if let Some(u) = self.unmapped {
            u.finish()?;
        }
        if let Some(a) = self.ambiguous {
            a.finish()?;
        }
        Ok(())
    }
}

/// Open the BAM and the optional `--ambig_bam` / `--unmapped` / `--ambiguous` sinks.
fn open_sinks(
    read_file: &str,
    config: &RunConfig,
    header: &noodles_sam::Header,
    bam_path: &Path,
) -> Result<Sinks> {
    let bam = BamWriter::from_path(&staging::stage(bam_path)?, header.clone())
        .map_err(|e| AlignerError::Validation(format!("failed to open BAM {bam_path:?}: {e}")))?;

    let ambig_bam = if config.ambig_bam {
        let p = derive_output_path(
            read_file,
            config,
            &format!("_bismark_{}.ambig.bam", config.aligner.token()),
            ".ambig.bam",
        );
        eprintln!("Ambiguous BAM output: {}", p.display());
        Some(
            BamWriter::from_path(&staging::stage(&p)?, header.clone()).map_err(|e| {
                AlignerError::Validation(format!("failed to open ambig BAM {p:?}: {e}"))
            })?,
        )
    } else {
        None
    };

    let fasta = matches!(config.format, ReadFormat::FastA);
    let filename = basename(read_file);
    let prefix = config.output.prefix.as_deref();
    let base = config.output.basename.as_deref();
    let open_gz = |kind: AuxKind| -> Result<GzEncoder<BufWriter<File>>> {
        let name = aux_out::aux_filename(&filename, prefix, base, kind, fasta, None);
        let p = config.output.output_dir.join(name);
        Ok(GzEncoder::new(
            BufWriter::new(staging::create(&p)?),
            Compression::default(),
        ))
    };
    let unmapped = if config.unmapped {
        Some(AuxWriter::Gz(open_gz(AuxKind::Unmapped)?))
    } else {
        None
    };
    let ambiguous = if config.ambiguous {
        Some(AuxWriter::Gz(open_gz(AuxKind::Ambiguous)?))
    } else {
        None
    };

    Ok(Sinks {
        bam,
        ambig_bam,
        unmapped,
        ambiguous,
    })
}

/// Read-file basename (the component after the last `/`).
fn basename(read_file: &str) -> String {
    Path::new(read_file)
        .file_name()
        .map(|f| f.to_string_lossy().into_owned())
        .unwrap_or_else(|| read_file.to_string())
}

/// The `<stripped-stem>` that [`derive_output_path`] gives `read`. A binary input in a single-end
/// layout is named off its decoded `<stem>.fastq` / `<stem>_1.fastq` (see [`InputDecoder`]).
pub(crate) fn output_stem(read: &str, single_end_layout: bool) -> Result<String> {
    let path = Path::new(read);
    if single_end_layout && let Some(dec) = ALT_INPUT_DECODERS.iter().find(|d| d.detect(path)) {
        let stem = path.file_stem().and_then(|s| s.to_str()).unwrap_or("reads");
        let decoded = if dec.is_paired(path)? {
            format!("{stem}_1.fastq")
        } else {
            format!("{stem}.fastq")
        };
        return Ok(strip_fastq_suffix(&decoded));
    }
    Ok(strip_fastq_suffix(&basename(read)))
}

/// Derive an output path: `(<prefix>.)<stripped-stem><default_suffix>` (or
/// `<basename><basename_suffix>` when `-B` is set), under `output_dir`. Mirrors
/// the report/BAM naming (Perl 1559–1638). NB: the `--unmapped`/`--ambiguous`
/// names use a DIFFERENT, un-stripped scheme — see `aux_out::aux_filename`.
fn derive_output_path(
    read_file: &str,
    config: &RunConfig,
    default_suffix: &str,
    basename_suffix: &str,
) -> PathBuf {
    let name = if let Some(b) = &config.output.basename {
        format!("{b}{basename_suffix}")
    } else {
        let stem = strip_fastq_suffix(&basename(read_file));
        let pre = if let Some(p) = &config.output.prefix {
            format!("{p}.{stem}")
        } else {
            stem
        };
        format!("{pre}{default_suffix}")
    };
    config.output.output_dir.join(name)
}

/// Strip the first matching FastQ suffix (Perl `s/(\.fastq\.gz|\.fq\.gz|\.fastq|\.fq)$//`).
pub(crate) fn strip_fastq_suffix(name: &str) -> String {
    for suf in [".fastq.gz", ".fq.gz", ".fastq", ".fq"] {
        if let Some(s) = name.strip_suffix(suf) {
            return s.to_string();
        }
    }
    name.to_string()
}

/// Re-read the original FastQ and run the merge per read, in lockstep with the
/// instances. For each `UniqueBest`, extract the genomic window, apply the
/// `len == read_len + 2` guard (Perl 3127), make the `XM` call, and write the
/// BAM record. `skip`/`upto` MUST match Phase 2's conversion so the driver and
/// the streams see the same reads.
#[allow(clippy::too_many_arguments)]
fn drive_merge<S: SamStream>(
    read_file: &Path,
    streams: &mut [S],
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    pbat: bool,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<()> {
    let mut reader = open_reader(read_file)?;
    let directional = matches!(config.library, LibraryType::Directional);
    let fasta = matches!(config.format, ReadFormat::FastA);
    let (skip, upto, icpc) = (
        config.read_processing.skip,
        config.read_processing.upto,
        config.read_processing.icpc,
    );

    let (mut id, mut seq, mut plus, mut qual) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut count: u64 = 0;
    loop {
        id.clear();
        seq.clear();
        plus.clear();
        qual.clear();
        // FastQ = 4-line record; FastA = 2-line (`>id` / seq, no `+`/qual — Perl
        // process_single_end_fastA_…_methylation_call 2317).
        let n1 = reader.read_until(b'\n', &mut id)?;
        let n2 = reader.read_until(b'\n', &mut seq)?;
        if fasta {
            if n1 == 0 || n2 == 0 {
                break;
            }
        } else {
            let n3 = reader.read_until(b'\n', &mut plus)?;
            let n4 = reader.read_until(b'\n', &mut qual)?;
            if n1 == 0 || n2 == 0 || n3 == 0 || n4 == 0 {
                break;
            }
        }
        count += 1;
        if let Some(s) = skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = upto
            && u > 0
            && count > u
        {
            break;
        }
        counters.sequences_count += 1;
        // identifier = fix_id(chomp(header)) with the leading '@' (FastQ, Perl 2442)
        // or '>' (FastA, Perl 2330) stripped.
        let fixed = convert::fix_id(convert::chomp_newline(&id), icpc);
        let prefix: &[u8] = if fasta { b">" } else { b"@" };
        let id_bytes = fixed.strip_prefix(prefix).unwrap_or(&fixed);
        let identifier = String::from_utf8_lossy(id_bytes).into_owned();
        let seq_uc: Vec<u8> = convert::chomp_newline(&seq).to_ascii_uppercase();
        // FastA reads carry no quality → Phred 40 (`'I'`) × read length (Perl
        // check_results_single_end 2707–2709). FastQ uses the chomped quality line.
        let qual_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq_uc.len()]
        } else {
            convert::chomp_newline(&qual).to_vec()
        };
        let sequence = String::from_utf8_lossy(&seq_uc).into_owned();

        let decision = check_results_single_end(
            &identifier,
            &sequence,
            streams,
            directional,
            config.score_model,
            config.ambig_bam,
            counters,
        )?;

        // Route each read to its sink (Perl 2451–2465 + the per-outcome return
        // codes). Shared with the combined-index drive (`drive_merge_combined`).
        route_se_decision(
            decision,
            &identifier,
            &seq_uc,
            &qual_bytes,
            &seq,
            &plus,
            fasta,
            genome,
            refid,
            pbat,
            config,
            sinks,
            counters,
        )?;
    }
    Ok(())
}

/// Route one SE [`Decision`] to its sink (Perl 2451–2465 + the per-outcome return
/// codes). Extracted verbatim from [`drive_merge`]'s per-read body so the
/// combined-index drive ([`drive_merge_combined`]) reuses the **byte-frozen**
/// output arm (genomic extraction → `XM` call → BAM, and the
/// `--ambig_bam`/`--ambiguous`/`--unmapped` routing) unchanged. `seq`/`plus` are
/// the raw (un-chomped) FastQ/FastA line buffers; `seq_uc` is the chomped
/// upper-cased read; `qual_bytes` the chomped quality. (The faithful default
/// path's behavior is unchanged — this is a pure relocation, covered by the
/// existing end-to-end tests + the oxy gate.)
#[allow(clippy::too_many_arguments)]
fn route_se_decision(
    decision: Decision,
    identifier: &str,
    seq_uc: &[u8],
    qual_bytes: &[u8],
    seq: &[u8],
    plus: &[u8],
    fasta: bool,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    pbat: bool,
    config: &RunConfig,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<()> {
    match decision {
        // Unique best → genomic-seq + XM call + BAM record (Phase 5).
        Decision::UniqueBest(best) => {
            let ext =
                extract_corresponding_genomic_sequence_single_end(&best, genome, pbat, counters)?;
            // Length guard (Perl 3127): the window must be read_len + 2; a
            // shorter one means a chromosome-edge guard fired → skip (not written).
            if ext.unmodified_genomic_sequence.len() != seq_uc.len() + 2 {
                eprintln!(
                    "Chromosomal sequence could not be extracted for\t{identifier}\t{}\t{}",
                    best.chromosome, best.position
                );
                counters.genomic_sequence_could_not_be_extracted_count += 1;
                return Ok(());
            }
            let methcall = methylation_call(
                seq_uc,
                &ext.unmodified_genomic_sequence,
                ext.read_conversion,
                false, // bisulfite polarity (frozen path)
                counters,
            );
            let barcode_umi = config.barcode_umi_tags();
            if barcode_umi.enabled() {
                let (bc, umi) = crate::aligner::output::parse_barcode_umi(identifier);
                if barcode_umi.add_barcode && bc.is_empty() {
                    counters.add_barcode_missing += 1;
                }
                if barcode_umi.add_umi && umi.is_empty() {
                    counters.add_umi_missing += 1;
                }
            }
            let record = single_end_sam_output(
                identifier,
                seq_uc,
                qual_bytes,
                &best,
                &ext,
                &methcall,
                refid,
                config.phred64,
                barcode_umi,
            )?;
            write_record(&mut sinks.bam, &record)?;
        }
        // Ambiguous → the within-thread path's first alignment to --ambig_bam
        // (Perl 2976), then the FastQ aux with precedence --ambiguous else
        // --unmapped (Perl 2979–2987).
        Decision::Ambiguous { first_ambig } => {
            if let Some(ab) = sinks.ambig_bam.as_mut()
                && let Some(line) = first_ambig.as_deref()
            {
                write_raw_sam_line_to_bam(ab, line, refid)?;
            }
            let route = if sinks.ambiguous.is_some() {
                sinks.ambiguous.as_mut()
            } else {
                sinks.unmapped.as_mut()
            };
            if let Some(w) = route {
                let seq_orig = convert::chomp_newline(seq).to_vec();
                write_se_aux_record(w, fasta, identifier.as_bytes(), &seq_orig, plus, qual_bytes)?;
            }
        }
        // No alignment → --unmapped FastQ (Perl 2995–2999).
        Decision::NoAlignment => {
            if let Some(w) = sinks.unmapped.as_mut() {
                let seq_orig = convert::chomp_newline(seq).to_vec();
                write_se_aux_record(w, fasta, identifier.as_bytes(), &seq_orig, plus, qual_bytes)?;
            }
        }
        // Directional wrong-strand rejection: counted only, written nowhere (Perl 3116).
        Decision::Rejected => {}
    }
    Ok(())
}

// ===========================================================================
// `--combined_index` (v2) single-end directional path. Opt-in, never-silent,
// concordance-gated (NOT byte-identical). One both-strands Bowtie 2 pass over the
// combined CT+GA index → `combined::classify`/`select` → the shared
// `route_se_decision` (the byte-frozen output arm). PLAN 06072026 phase 2.
// ===========================================================================

/// The aligner options for the combined-index instance: the faithful options
/// plus `-k 2` (so the cross-sub-genome runner-up is visible to the classifier,
/// PLAN §3.4). The SINGLE source of truth, used both for the spawn and for the
/// report's "Bismark was run with…" line — so the report never under-reports what
/// Bowtie 2 was actually run with (code-review L1).
fn combined_aligner_options(config: &RunConfig) -> String {
    format!("{} -k 2", config.aligner_options)
}

/// The single-pass per-read combined selector — `combined::select` (directional,
/// C→T pass → OT/OB) or `combined::select_pbat` (pbat, G→A pass → CTOT/CTOB); both
/// single-stream, both routed `pbat=false` (the synthetic index 0/1 or 2/3 comes
/// from the classifier). Threaded into the shared `process_se_chunk_combined` /
/// `drive_merge_combined` so the (identical) gather loop isn't triplicated across
/// the directional + pbat paths (the dual-driver back-port trap).
type SelectFn =
    fn(&[crate::aligner::align::SamRecord], &str, ScoreModel, &mut Counters) -> Result<Decision>;

/// The single-pass per-PAIR combined selector — `combined::select_pe` (directional,
/// C→T pass → OT/OB) or `combined::select_pe_pbat` (pbat, G→A pass → CTOT/CTOB); both
/// single-stream over ONE both-strands PE pass. Threaded into the shared
/// `process_pe_chunk_combined` / `drive_merge_combined_pe` so the (identical) PE gather
/// loop isn't duplicated across the directional + pbat paths (the dual-driver back-port
/// trap). NB the non-directional selector (`select_pe_nondir`) takes TWO pair slices
/// (one per pass) and so is NOT a `SelectFnPe` — it has its own two-stream driver.
type SelectFnPe = fn(
    &[crate::aligner::align::SamPair],
    &str,
    &str,
    ScoreModel,
    &mut Counters,
) -> Result<DecisionPaired>;

/// SE combined-index pipeline (single-core directional). Mirrors [`run_se`] but
/// drives ONE both-strands instance over the combined index
/// ([`process_se_chunk_combined`]) and announces the concordance-gated mode (never-silent) on STDERR + in the report.
fn run_se_combined(config: &RunConfig, reads: &[String]) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, &config.command_line);
    let directional = matches!(config.library, LibraryType::Directional);
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();
    // The actual options Bowtie 2 is run with (faithful + `-k 2`) — shown in the
    // report header so it does not under-report the reporting mode (L1).
    let combined_opts = combined_aligner_options(config);

    // Never-silent banner (STDERR). The resolve guard guarantees the index exists.
    if let Some(combined_basename) = &config.genome.combined_index_basename {
        eprintln!(
            ">>> Combined-index mode (concordance-gated — NOT byte-identical to the \
             faithful per-strand path): one both-strands {} pass over {} (-k 2) <<<",
            config.aligner.name(),
            combined_basename.display()
        );
    }
    if config.ambig_bam {
        eprintln!(
            "Note: combined-index mode does not populate --ambig_bam records in this phase \
             (ambiguous reads are still written to --ambiguous/--unmapped if requested)."
        );
    }

    for read_file in reads {
        let bam_path =
            derive_output_path(read_file, config, &format!("_bismark_{tok}.bam"), ".bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_sinks(read_file, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_file,
            config,
            &format!("_bismark_{tok}_SE_report.txt"),
            "_SE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_file,
                sequence_file2: None,
                genome_folder: &genome_folder,
                aligner_options: &combined_opts,
                aligner: config.aligner,
                library: config.library,
            },
        )?;
        // Never-silent: mark the report as combined-index mode.
        writeln!(
            report,
            "Combined-index mode (concordance-gated; NOT byte-identical to the \
             faithful per-strand path)"
        )?;

        let mut counters = Counters::default();
        let converted = process_se_chunk_combined(
            config,
            &genome,
            &refid,
            Path::new(read_file),
            &opts,
            combined::select, // directional: C→T pass → OT/OB
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_single_end(&mut report, &counters, directional)?;
        // Combined-mode extra: the spurious-discard tally (PLAN §3.8).
        writeln!(
            report,
            "Spurious alignments discarded (combined-index; wrong sub-genome for the orientation):\t{}",
            counters.combined_spurious_count
        )?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;

        sinks.finish()?;
        staging::commit()?;

        for cr in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }
        eprintln!("{}", counters_summary(read_file, &counters));
    }
    Ok(())
}

/// SE combined-index pipeline, **PBAT** (single-core). Mirrors [`run_se_combined`]
/// but the single both-strands pass is fed the **G→A-converted** reads
/// (`convert_se_files(Pbat)`) → CTOT/CTOB, selected by [`combined::select_pbat`].
/// The report carries the `--pbat` library line (`library = Pbat`) + the 4-strand
/// final analysis (`directional=false`, only CTOT/CTOB populated). PBAT-combined is
/// the G→A-pass half of the non-directional path (Phase 7 of PLAN 06072026).
fn run_se_combined_pbat(config: &RunConfig, reads: &[String]) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, &config.command_line);
    // PBAT → the report prints the 4-strand split (only CTOT/CTOB populated).
    let directional = false;
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();
    let combined_opts = combined_aligner_options(config);

    // Never-silent banner (STDERR).
    if let Some(combined_basename) = &config.genome.combined_index_basename {
        eprintln!(
            ">>> Combined-index mode, PBAT (concordance-gated — NOT byte-identical \
             to the faithful 2-instance path): one both-strands {} pass over {} (-k 2) on \
             the G->A-converted reads → CTOT/CTOB <<<",
            config.aligner.name(),
            combined_basename.display()
        );
    }
    if config.ambig_bam {
        eprintln!(
            "Note: combined-index mode does not populate --ambig_bam records in this phase \
             (ambiguous reads are still written to --ambiguous/--unmapped if requested)."
        );
    }

    for read_file in reads {
        let bam_path =
            derive_output_path(read_file, config, &format!("_bismark_{tok}.bam"), ".bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_sinks(read_file, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_file,
            config,
            &format!("_bismark_{tok}_SE_report.txt"),
            "_SE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_file,
                sequence_file2: None,
                genome_folder: &genome_folder,
                aligner_options: &combined_opts,
                aligner: config.aligner,
                library: config.library,
            },
        )?;
        // Never-silent: mark the report as combined-index PBAT mode.
        writeln!(
            report,
            "Combined-index mode, PBAT (concordance-gated; NOT byte-identical to the \
             faithful 2-instance per-strand path)"
        )?;

        let mut counters = Counters::default();
        let converted = process_se_chunk_combined(
            config,
            &genome,
            &refid,
            Path::new(read_file),
            &opts,
            combined::select_pbat, // pbat: G→A pass → CTOT/CTOB
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_single_end(&mut report, &counters, directional)?;
        writeln!(
            report,
            "Spurious alignments discarded (combined-index; wrong sub-genome for the orientation):\t{}",
            counters.combined_spurious_count
        )?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;

        sinks.finish()?;
        staging::commit()?;

        for cr in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }
        eprintln!("{}", counters_summary(read_file, &counters));
    }
    Ok(())
}

/// Convert reads (directional C→T, or pbat G→A — per `config.library` via
/// `convert_se_files`), spawn ONE both-strands Bowtie 2 instance over the combined
/// index with `-k 2`, and drive the single-pass classify→select→route per read
/// with `select_fn` (`combined::select` directional / `combined::select_pbat` pbat).
/// Returns the converted temp file(s) for cleanup; none when streaming.
#[allow(clippy::too_many_arguments)]
fn process_se_chunk_combined(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    opts: &convert::ConvertOptions,
    select_fn: SelectFn,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    if config.stream_converted.enabled {
        return process_se_chunk_combined_streamed(
            config, genome, refid, input, opts, select_fn, sinks, counters,
        );
    }
    let bt2 = &config.detected_aligner.path;
    let read_file = input.to_string_lossy();
    // One converted temp file: directional C→T or pbat G→A (per config.library).
    let converted = convert_se_files(config, &read_file, opts)?;
    for cr in &converted {
        eprintln!(
            "Created {} converted version of {read_file} -> {} ({} sequences)",
            conv_label(&cr.name),
            cr.path.display(),
            cr.count
        );
    }
    let combined_basename = combined_basename(config)?;
    // `-k 2` so the cross-sub-genome runner-up is visible to the classifier
    // (PLAN §3.4); `Orientation::Both` emits no `--norc`/`--nofw`. One instance.
    // Same option string the report header advertises (`combined_aligner_options`).
    let combined_opts = combined_aligner_options(config);
    let mut stream = AlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &converted[0].path,
    )?;
    drive_merge_combined(
        input,
        &mut stream,
        config,
        genome,
        refid,
        select_fn,
        sinks,
        counters,
    )?;
    check_merged(
        [(stream.exit_failure(), stream.stopped_at())],
        &read_file,
        false,
    )?;
    stream.finish()?;
    Ok(converted)
}

/// The combined index basename, which `resolve` guarantees for a combined-index run.
fn combined_basename(config: &RunConfig) -> Result<&Path> {
    config
        .genome
        .combined_index_basename
        .as_deref()
        .ok_or_else(|| {
            AlignerError::Validation(
                "internal error: --combined_index reached alignment without a combined index"
                    .into(),
            )
        })
}

/// One both-strands aligner instance of a streamed combined-index chunk.
struct InstanceSpec<'a> {
    options: &'a str,
    index: &'a Path,
}

/// How long, in all, a merge error waits for aligners whose output has ended to exit.
const MERGE_ERROR_WAIT: std::time::Duration = std::time::Duration::from_secs(5);

/// Stream `sources` to the instances `run` drives: start the conversion, announce
/// each source, and check what every instance returned against what it was sent.
fn with_streamed_conversion<T>(
    config: &RunConfig,
    opts: &convert::ConvertOptions,
    sources: &[stream::ConvSource],
    demands: &[usize],
    paired: bool,
    run: impl FnOnce(&stream::StreamedConversion) -> Result<(T, Vec<(usize, Emitted)>)>,
) -> Result<T> {
    let fasta = matches!(config.format, ReadFormat::FastA);
    let streamed =
        stream::StreamedConversion::start(&config.output.temp_dir, fasta, opts, sources, demands)?;
    for (i, source) in sources.iter().enumerate() {
        eprintln!(
            "Streaming {} of {} to {} aligner instance(s)",
            streamed_version_label(source.shape),
            source.input.display(),
            demands.iter().filter(|&&d| d == i).count(),
        );
    }
    // `run` reaps every child before it returns, so `streamed` outlives them.
    let (value, returned) = match run(&streamed) {
        Ok(ran) => ran,
        Err(e) => return Err(streamed.input_failure().unwrap_or(e)),
    };
    for (source, count) in sources
        .iter()
        .zip(streamed.finish_checked(&returned, paired)?)
    {
        let what = match source.shape {
            stream::ConvShape::Plain(_) => format!("{count} sequences"),
            stream::ConvShape::Tagged { .. } => format!("{count} base reads, 2x tagged records"),
        };
        eprintln!(
            "Streamed {} of {} ({what}, no temp file written)",
            streamed_version_label(source.shape),
            source.input.display(),
        );
    }
    Ok(value)
}

/// Spawn, prime, merge and reap a streamed combined chunk's single-end instances
/// (instance `i` reads consumer `i`); returns `merge`'s value and `(consumer, emitted)`.
fn run_se_streamed_combined<T, F>(
    config: &RunConfig,
    specs: &[InstanceSpec],
    streamed: &stream::StreamedConversion,
    merge: F,
) -> Result<(T, Vec<(usize, Emitted)>)>
where
    F: FnOnce(&mut [AlignerStream]) -> Result<T>,
{
    let bin = &config.detected_aligner.path;
    let mut unprimed = Vec::with_capacity(specs.len());
    for (consumer, spec) in specs.iter().enumerate() {
        unprimed.push(AlignerStream::spawn_unprimed(
            config.aligner,
            bin,
            spec.options,
            Orientation::Both,
            spec.index,
            streamed.path(consumer),
        )?);
    }
    let mut streams = Vec::with_capacity(unprimed.len());
    for u in unprimed {
        streams.push(u.prime()?);
    }
    let emitted: Vec<bool> = streams.iter().map(|s| s.current().is_some()).collect();
    streamed.await_readers(|c| emitted[c], |c| streams[c].try_wait())?;
    let value = match merge(&mut streams) {
        Ok(value) => value,
        Err(e) => {
            let deadline = Instant::now() + MERGE_ERROR_WAIT;
            return Err(streams
                .iter_mut()
                .find_map(|s| s.exit_failure_by(deadline))
                .map_or(e, |f| {
                    stream::with_wrapper_hint(f, streamed.gzipped(), false)
                }));
        }
    };
    let emitted = finish_concurrently(streams, AlignerStream::finish)
        .map_err(|e| stream::with_wrapper_hint(e, streamed.gzipped(), false))?;
    Ok((value, emitted.into_iter().enumerate().collect()))
}

/// [`run_se_streamed_combined`] for paired-end instances; instance `i` reads
/// consumers `2i` (`-1`) and `2i + 1` (`-2`).
fn run_pe_streamed_combined<T, F>(
    config: &RunConfig,
    specs: &[InstanceSpec],
    streamed: &stream::StreamedConversion,
    merge: F,
) -> Result<(T, Vec<(usize, Emitted)>)>
where
    F: FnOnce(&mut [PairedAlignerStream]) -> Result<T>,
{
    let bin = &config.detected_aligner.path;
    let mut unprimed = Vec::with_capacity(specs.len());
    for (i, spec) in specs.iter().enumerate() {
        unprimed.push(PairedAlignerStream::spawn_unprimed(
            config.aligner,
            bin,
            spec.options,
            Orientation::Both,
            spec.index,
            streamed.path(2 * i),
            streamed.path(2 * i + 1),
        )?);
    }
    let mut streams = Vec::with_capacity(unprimed.len());
    for u in unprimed {
        streams.push(u.prime()?);
    }
    let emitted: Vec<bool> = streams.iter().map(|s| s.current_pair().is_some()).collect();
    streamed.await_readers(|c| emitted[c / 2], |c| streams[c / 2].try_wait())?;
    let value = match merge(&mut streams) {
        Ok(value) => value,
        Err(e) => {
            let deadline = Instant::now() + MERGE_ERROR_WAIT;
            return Err(streams
                .iter_mut()
                .find_map(|s| s.exit_failure_by(deadline))
                .map_or(e, |f| {
                    stream::with_wrapper_hint(f, streamed.gzipped(), true)
                }));
        }
    };
    let emitted = finish_concurrently(streams, PairedAlignerStream::finish)
        .map_err(|e| stream::with_wrapper_hint(e, streamed.gzipped(), true))?;
    Ok((
        value,
        emitted
            .into_iter()
            .enumerate()
            .flat_map(|(i, n)| [(2 * i, n), (2 * i + 1, n)])
            .collect(),
    ))
}

/// [`process_se_chunk_combined`], with the converted reads streamed through a FIFO.
///
/// Returns an empty vector: there is nothing on disk for the caller to delete.
#[allow(clippy::too_many_arguments)]
fn process_se_chunk_combined_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    opts: &convert::ConvertOptions,
    select_fn: SelectFn,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    let &[kind] = se_conv_kinds(config.library) else {
        return Err(AlignerError::Validation(format!(
            "internal: the single-pass combined-index path got a {:?} library",
            config.library
        )));
    };
    let sources = [stream::ConvSource {
        input: input.to_path_buf(),
        shape: stream::ConvShape::Plain(kind),
        id_suffix: b"",
    }];
    let combined_opts = combined_aligner_options(config);
    let specs = [InstanceSpec {
        options: &combined_opts,
        index: combined_basename(config)?,
    }];
    with_streamed_conversion(config, opts, &sources, &[0], false, |streamed| {
        run_se_streamed_combined(config, &specs, streamed, |streams| {
            drive_merge_combined(
                input,
                &mut streams[0],
                config,
                genome,
                refid,
                select_fn,
                sinks,
                counters,
            )
        })
    })?;
    Ok(Vec::new())
}

/// Re-read the original reads and, per read, gather the combined stream's `-k`
/// line group (consecutive same-QNAME lines — Bowtie 2 emits a read's k lines
/// contiguously, PLAN §3.4), run the provisional combined selection
/// ([`combined::select`]), and route the resulting [`Decision`] through the shared
/// [`route_se_decision`]. Generic over [`SamStream`] so it is unit-testable with a
/// canned stream. `select_fn` is the single-pass per-read selector — `combined::select`
/// (directional, C→T pass → OT/OB) or `combined::select_pbat` (pbat, G→A pass →
/// CTOT/CTOB); both single-stream, both route `pbat=false` (the synthetic index 0/1
/// or 2/3 comes straight from the classifier, NOT the faithful `+2` modifier).
/// Parametrizing the (identical) gather loop avoids triplicating it across the
/// directional + pbat single-stream paths (the dual-driver back-port trap).
#[allow(clippy::too_many_arguments)]
fn drive_merge_combined<S: SamStream>(
    read_file: &Path,
    stream: &mut S,
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    select_fn: SelectFn,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<()> {
    let file = File::open(read_file)?;
    let mut reader: Box<dyn BufRead> = if read_file.to_string_lossy().ends_with(".gz") {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };
    let fasta = matches!(config.format, ReadFormat::FastA);
    let (skip, upto, icpc) = (
        config.read_processing.skip,
        config.read_processing.upto,
        config.read_processing.icpc,
    );

    let (mut id, mut seq, mut plus, mut qual) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut count: u64 = 0;
    loop {
        id.clear();
        seq.clear();
        plus.clear();
        qual.clear();
        let n1 = reader.read_until(b'\n', &mut id)?;
        let n2 = reader.read_until(b'\n', &mut seq)?;
        if fasta {
            if n1 == 0 || n2 == 0 {
                break;
            }
        } else {
            let n3 = reader.read_until(b'\n', &mut plus)?;
            let n4 = reader.read_until(b'\n', &mut qual)?;
            if n1 == 0 || n2 == 0 || n3 == 0 || n4 == 0 {
                break;
            }
        }
        count += 1;
        if let Some(s) = skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = upto
            && u > 0
            && count > u
        {
            break;
        }
        counters.sequences_count += 1;
        let fixed = convert::fix_id(convert::chomp_newline(&id), icpc);
        let prefix: &[u8] = if fasta { b">" } else { b"@" };
        let id_bytes = fixed.strip_prefix(prefix).unwrap_or(&fixed);
        let identifier = String::from_utf8_lossy(id_bytes).into_owned();
        let seq_uc: Vec<u8> = convert::chomp_newline(&seq).to_ascii_uppercase();
        let qual_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq_uc.len()]
        } else {
            convert::chomp_newline(&qual).to_vec()
        };
        let sequence = String::from_utf8_lossy(&seq_uc).into_owned();

        // Gather this read's `-k` alignment line group from the single combined
        // stream — all CONSECUTIVE same-QNAME lines (Bowtie 2 emits a read's k
        // alignments contiguously, PLAN §3.4). A miss is one FLAG-4 line (filtered
        // by `combined::select`). A read with no line — which Bowtie 2 never
        // produces — yields an empty group → NoAlignment, leaving the stream head
        // for the next read (no mis-assignment, no infinite loop).
        //
        // No per-read desync sentinel is needed (cf. the faithful merge's flag-4-
        // then-same-id `die`, merge.rs ~200): we drain the WHOLE contiguous same-
        // QNAME run in one pass, so a read's lines cannot reappear at the head after
        // we move on. A name desync instead leaves the stream unconsumed, which the
        // caller reports (`check_merged`, or `finish_checked` when streaming). `--upto`
        // is safe: the converted input already stops at the same read. Output
        // order/lockstep rests on the same Bowtie 2 `--reorder`-under-`-p` invariant.
        let mut records: Vec<crate::aligner::align::SamRecord> = Vec::new();
        while stream.current().is_some_and(|r| r.qname == identifier) {
            records.push(stream.current().unwrap().clone());
            stream.advance()?;
        }

        let decision = select_fn(&records, &sequence, config.score_model, counters)?;
        route_se_decision(
            decision,
            &identifier,
            &seq_uc,
            &qual_bytes,
            &seq,
            &plus,
            fasta,
            genome,
            refid,
            false, // directional/pbat → pbat is always false (index 0/1 or 2/3 from classify)
            config,
            sinks,
            counters,
        )?;
    }
    Ok(())
}

// ===========================================================================
// `--combined_index` (v2) single-end NON-DIRECTIONAL path. Opt-in, never-silent,
// concordance-gated (NOT byte-identical). TWO both-strands Bowtie 2 passes over
// the combined CT+GA index — C→T-converted reads (→ OT/OB) + G→A-converted reads
// (→ CTOT/CTOB) — unioned per read → `combined::select_nondir` → the shared
// `route_se_decision`. Model (a) (two parallel passes + per-read streaming union)
// of PLAN 06072026 phase 5. (Model (b), the single conversion-tagged invocation,
// is the exec-model spike's alternative — not implemented here.)
// ===========================================================================

/// SE combined-index pipeline, **non-directional** (single-core). Mirrors
/// [`run_se_combined`] but drives TWO both-strands Bowtie 2 passes over the
/// combined index — one on the C→T-converted reads (→ OT/OB) and one on the
/// G→A-converted reads (→ CTOT/CTOB) — unioned per read
/// ([`process_se_chunk_combined_nondir`]). Announces the
/// concordance-gated non-directional mode (never-silent); the report prints the
/// 4-strand (OT/OB/CTOT/CTOB) split (`directional=false`).
fn run_se_combined_nondir(config: &RunConfig, reads: &[String]) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, &config.command_line);
    // Non-directional → the report prints the 4-strand (OT/OB/CTOT/CTOB) split.
    let directional = false;
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();
    // The actual options each Bowtie 2 pass is run with (faithful + `-k 2`).
    let combined_opts = combined_aligner_options(config);

    // Never-silent banner (STDERR). The resolve guard guarantees the index exists.
    if let Some(combined_basename) = &config.genome.combined_index_basename {
        eprintln!(
            ">>> Combined-index mode, NON-DIRECTIONAL (concordance-gated — NOT \
             byte-identical to the faithful 4-instance path): two both-strands {} passes \
             (C->T + G->A reads) over {} (-k 2), unioned per read <<<",
            config.aligner.name(),
            combined_basename.display()
        );
    }
    if config.ambig_bam {
        eprintln!(
            "Note: combined-index mode does not populate --ambig_bam records in this phase \
             (ambiguous reads are still written to --ambiguous/--unmapped if requested)."
        );
    }

    for read_file in reads {
        let bam_path =
            derive_output_path(read_file, config, &format!("_bismark_{tok}.bam"), ".bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_sinks(read_file, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_file,
            config,
            &format!("_bismark_{tok}_SE_report.txt"),
            "_SE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_file,
                sequence_file2: None,
                genome_folder: &genome_folder,
                aligner_options: &combined_opts,
                aligner: config.aligner,
                library: config.library,
            },
        )?;
        // Never-silent: mark the report as combined-index non-directional mode.
        writeln!(
            report,
            "Combined-index mode, non-directional (concordance-gated; NOT \
             byte-identical to the faithful 4-instance per-strand path)"
        )?;

        let mut counters = Counters::default();
        let converted = process_se_chunk_combined_nondir(
            config,
            &genome,
            &refid,
            Path::new(read_file),
            &opts,
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_single_end(&mut report, &counters, directional)?;
        // Combined-mode extra: the spurious-discard tally (PLAN §3.8).
        writeln!(
            report,
            "Spurious alignments discarded (combined-index; wrong sub-genome for the orientation):\t{}",
            counters.combined_spurious_count
        )?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;

        sinks.finish()?;
        staging::commit()?;

        for cr in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }
        eprintln!("{}", counters_summary(read_file, &counters));
    }
    Ok(())
}

/// Convert reads to BOTH the C→T and G→A temp files (non-directional —
/// `convert_se_files` returns `[C→T (idx 0), G→A (idx 1)]`), spawn TWO both-strands
/// Bowtie 2 instances over the combined index with `-k 2` (one per converted file),
/// and drive the per-read UNION classify→select→route. Returns the converted temp
/// files for cleanup. The two passes run concurrently (two subprocesses, ~2× the
/// combined index resident — model (a)'s known memory cost vs the single-invocation
/// model (b)).
fn process_se_chunk_combined_nondir(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    if config.stream_converted.enabled {
        return process_se_chunk_combined_nondir_streamed(
            config, genome, refid, input, opts, sinks, counters,
        );
    }
    let bt2 = &config.detected_aligner.path;
    let read_file = input.to_string_lossy();
    // Non-directional conversion → [C→T (idx 0), G→A (idx 1)] (convert_se_files).
    let converted = convert_se_files(config, &read_file, opts)?;
    for cr in &converted {
        eprintln!(
            "Created {} converted version of {read_file} -> {} ({} sequences)",
            conv_label(&cr.name),
            cr.path.display(),
            cr.count
        );
    }
    let combined_basename = config
        .genome
        .combined_index_basename
        .as_ref()
        .ok_or_else(|| {
            AlignerError::Validation(
                "internal error: --combined_index reached alignment without a combined index"
                    .into(),
            )
        })?;
    // `-k 2` per pass (so each pass's cross-sub-genome runner-up is visible);
    // `Orientation::Both` emits no `--norc`/`--nofw`. Two passes over the SAME
    // combined index, differing only by the converted-read input file:
    // converted[0] = C→T (→ OT/OB), converted[1] = G→A (→ CTOT/CTOB).
    let combined_opts = combined_aligner_options(config);
    let mut ct_stream = AlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &converted[0].path,
    )?;
    let mut ga_stream = AlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &converted[1].path,
    )?;
    drive_merge_combined_nondir(
        input,
        &mut ct_stream,
        &mut ga_stream,
        config,
        genome,
        refid,
        sinks,
        counters,
    )?;
    check_merged(
        [
            (ct_stream.exit_failure(), ct_stream.stopped_at()),
            (ga_stream.exit_failure(), ga_stream.stopped_at()),
        ],
        &read_file,
        false,
    )?;
    ct_stream.finish()?;
    ga_stream.finish()?;
    Ok(converted)
}

/// Re-read the original reads and, per read, gather the C→T pass's `-k` line group
/// AND the G→A pass's `-k` line group (each a contiguous same-QNAME run — Bowtie 2
/// emits a read's k lines contiguously), union-select ([`combined::select_nondir`]),
/// and route the resulting [`Decision`] through the shared [`route_se_decision`]
/// (`pbat=false` — the non-dir indices 2/3 come from `classify`, not the pbat +2
/// modifier). Generic over [`SamStream`] so it is unit-testable with canned streams.
// Two streams (one extra vs the directional `drive_merge_combined`) push this one
// arg over clippy's threshold; the args are all distinct read-only context.
// Two stream type params (NOT one `<S>`): the sequential exec model (v2 phase 9)
// passes `ct_stream = FileSamStream` (pass 1 replayed from disk) + `ga_stream =
// AlignerStream` (live pass 2) — DIFFERENT concrete types. Parallel model (a) infers
// `C = G = AlignerStream`. The body is unchanged from the single-`<S>` version.
#[allow(clippy::too_many_arguments)]
fn drive_merge_combined_nondir<C: SamStream, G: SamStream>(
    read_file: &Path,
    ct_stream: &mut C,
    ga_stream: &mut G,
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<()> {
    let file = File::open(read_file)?;
    let mut reader: Box<dyn BufRead> = if read_file.to_string_lossy().ends_with(".gz") {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };
    let fasta = matches!(config.format, ReadFormat::FastA);
    let (skip, upto, icpc) = (
        config.read_processing.skip,
        config.read_processing.upto,
        config.read_processing.icpc,
    );

    let (mut id, mut seq, mut plus, mut qual) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut count: u64 = 0;
    loop {
        id.clear();
        seq.clear();
        plus.clear();
        qual.clear();
        let n1 = reader.read_until(b'\n', &mut id)?;
        let n2 = reader.read_until(b'\n', &mut seq)?;
        if fasta {
            if n1 == 0 || n2 == 0 {
                break;
            }
        } else {
            let n3 = reader.read_until(b'\n', &mut plus)?;
            let n4 = reader.read_until(b'\n', &mut qual)?;
            if n1 == 0 || n2 == 0 || n3 == 0 || n4 == 0 {
                break;
            }
        }
        count += 1;
        if let Some(s) = skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = upto
            && u > 0
            && count > u
        {
            break;
        }
        counters.sequences_count += 1;
        let fixed = convert::fix_id(convert::chomp_newline(&id), icpc);
        let prefix: &[u8] = if fasta { b">" } else { b"@" };
        let id_bytes = fixed.strip_prefix(prefix).unwrap_or(&fixed);
        let identifier = String::from_utf8_lossy(id_bytes).into_owned();
        let seq_uc: Vec<u8> = convert::chomp_newline(&seq).to_ascii_uppercase();
        let qual_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq_uc.len()]
        } else {
            convert::chomp_newline(&qual).to_vec()
        };
        let sequence = String::from_utf8_lossy(&seq_uc).into_owned();

        // Never-silent desync guard (PLAN §3.9): each pass emits exactly one line
        // per input read (mapped or a single FLAG-4 miss), and both converted files
        // preserve the original read order + the same skip/upto (applied at
        // conversion), so each stream's head must be THIS read. A mismatch means the
        // two streams desynced from the re-read input — die loudly rather than
        // silently mis-pair every downstream read (the two-stream gather has a larger
        // blast radius than the directional single stream).
        if let Some(r) = ct_stream.current()
            && r.qname != identifier
        {
            return Err(AlignerError::Validation(format!(
                "Combined non-directional desync: C->T pass stream head is '{}' but expected '{identifier}'",
                r.qname
            )));
        }
        if let Some(r) = ga_stream.current()
            && r.qname != identifier
        {
            return Err(AlignerError::Validation(format!(
                "Combined non-directional desync: G->A pass stream head is '{}' but expected '{identifier}'",
                r.qname
            )));
        }

        // Drain BOTH passes' contiguous same-QNAME runs for this read (incl. a lone
        // FLAG-4 miss — the common ~50%-per-pass case, filtered by `select_nondir`).
        // Draining both before advancing keeps the streams in lockstep with the
        // re-read input.
        let mut ct_records: Vec<crate::aligner::align::SamRecord> = Vec::new();
        while ct_stream.current().is_some_and(|r| r.qname == identifier) {
            ct_records.push(ct_stream.current().unwrap().clone());
            ct_stream.advance()?;
        }
        let mut ga_records: Vec<crate::aligner::align::SamRecord> = Vec::new();
        while ga_stream.current().is_some_and(|r| r.qname == identifier) {
            ga_records.push(ga_stream.current().unwrap().clone());
            ga_stream.advance()?;
        }

        select_and_route_se_nondir(
            &ct_records,
            &ga_records,
            &identifier,
            &sequence,
            &seq_uc,
            &qual_bytes,
            &seq,
            &plus,
            fasta,
            genome,
            refid,
            config,
            sinks,
            counters,
        )?;
    }
    Ok(())
}

/// Shared per-read TAIL of BOTH non-directional combined drivers — model (a)'s
/// two-stream [`drive_merge_combined_nondir`] AND model (b)'s one-stream tagged
/// [`drive_merge_combined_nondir_tagged`]. Union-selects the C→T-pass + G→A-pass
/// record groups via [`combined::select_nondir`] and routes the [`Decision`]
/// (`pbat=false` — the non-dir indices 2/3 come from `classify`, not the pbat `+2`
/// modifier). Extracted so a future fix to the select/route contract touches BOTH
/// exec models, not one (the dual-driver back-port trap — phase-8 plan-review
/// A-I5/B-I6). ONLY the GATHER of `ct_records`/`ga_records` legitimately differs
/// between the two drivers (two streams vs one tagged stream split by suffix); from
/// this point on they are identical.
#[allow(clippy::too_many_arguments)]
fn select_and_route_se_nondir(
    ct_records: &[crate::aligner::align::SamRecord],
    ga_records: &[crate::aligner::align::SamRecord],
    identifier: &str,
    sequence: &str,
    seq_uc: &[u8],
    qual_bytes: &[u8],
    seq: &[u8],
    plus: &[u8],
    fasta: bool,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    config: &RunConfig,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<()> {
    let decision = combined::select_nondir(
        ct_records,
        ga_records,
        sequence,
        config.score_model,
        counters,
    )?;
    route_se_decision(
        decision, identifier, seq_uc, qual_bytes, seq, plus, fasta, genome, refid,
        false, // non-directional → pbat is false (indices 2/3 come from classify)
        config, sinks, counters,
    )
}

// ===========================================================================
// Combined-index SEQUENTIAL non-directional driver (model (a) RSS variant)
// (PLAN 06072026 phase 9). Model (a)'s two both-strands passes run ONE AT A TIME:
// pass 1 (C->T) spills its records to a temp file and its Bowtie 2 EXITS (freeing
// the combined index) before pass 2 (G->A) spawns → one index resident at a time,
// ~half the peak RSS. BYTE-IDENTICAL to parallel model (a) (each pass sees the same
// untagged converted file + index regardless of when it runs — exec-model spike C2);
// reuses `drive_merge_combined_nondir` (signature-widened only) + the shared
// `select_and_route_se_nondir` tail UNCHANGED. The trade is wall time (no overlap).
// ===========================================================================

/// Drain a [`SamStream`] to `path`, writing each record's verbatim `raw_line` + `\n`
/// (bounded memory — one record held at a time). Returns the number of records
/// written. Records are written in stream order (Bowtie 2's output order = the
/// converted-input order), so a [`FileSamStream`] replays them in the same order a
/// live stream would, preserving the per-read lockstep `drive_merge_combined_nondir`
/// relies on. Generic over [`SamStream`] so it is unit-testable with a canned stream.
fn spill_stream_to_file<S: SamStream>(stream: &mut S, path: &Path) -> Result<u64> {
    // BGZF-compressed spill (issue #1019): ~7x less scratch than raw SAM at ~0 wall cost
    // (parallel encode hides behind pass-1 alignment; the decompressed line stream is
    // byte-identical to the prior raw spill, so the FileSamStream replay + output are
    // unchanged). 4 encoder workers far exceed the pass-1 SAM production rate (measured),
    // so they never lag or contend with Bowtie 2.
    let workers = std::num::NonZeroUsize::new(4).expect("nonzero BGZF worker count");
    let mut w =
        noodles_bgzf::io::MultithreadedWriter::with_worker_count(workers, File::create(path)?);
    let mut n: u64 = 0;
    while let Some(r) = stream.current() {
        // writeln! => write_fmt => write_all (writes the whole line; NOT a bare partial .write()).
        writeln!(w, "{}", r.raw_line)?;
        n += 1;
        stream.advance()?;
    }
    // finish() writes the BGZF EOF block + flushes; state then transitions to `Done`, so the
    // subsequent Drop is a no-op (noodles-bgzf, unlike gzp, never panics in Drop).
    w.finish()?;
    Ok(n)
}

/// Drain a [`PairedSamStream`] to `path`, writing each pair's two verbatim `raw_line`s
/// (read1 then read2) one `\n`-terminated line each — the PE analog of
/// [`spill_stream_to_file`] (Phase 6, the sequential low-RSS PE variant). Returns the
/// number of PAIRS written. Bounded memory: one pair held at a time. The spill order is
/// always read1-then-read2 (the canonicalised order, NOT Bowtie 2's leftmost-first
/// emission order), but [`PairedFileSamStream`] replays via [`SamPair::from_lines`],
/// which re-canonicalises — so the replay yields identical pairs regardless of the
/// on-disk line order, preserving the per-pair lockstep `drive_merge_combined_pe_nondir`
/// relies on. Generic over [`PairedSamStream`] so it is unit-testable with a canned stream.
fn spill_pe_stream_to_file<S: PairedSamStream>(stream: &mut S, path: &Path) -> Result<u64> {
    // BGZF-compressed spill (issue #1019) — see `spill_stream_to_file` for the rationale.
    let workers = std::num::NonZeroUsize::new(4).expect("nonzero BGZF worker count");
    let mut w =
        noodles_bgzf::io::MultithreadedWriter::with_worker_count(workers, File::create(path)?);
    let mut n: u64 = 0;
    while let Some(p) = stream.current_pair() {
        // writeln! => write_fmt => write_all (NOT a bare partial .write()).
        writeln!(w, "{}", p.read1.raw_line)?;
        writeln!(w, "{}", p.read2.raw_line)?;
        n += 1;
        stream.advance_pair()?;
    }
    w.finish()?;
    Ok(n)
}

/// SEQUENTIAL non-directional combined driver (model (a) low-RSS variant): runs the
/// two both-strands passes one at a time (pass 1 exits before pass 2 spawns), unioned
/// per read via the shared `select_and_route_se_nondir`. Mirrors
/// [`run_se_combined_nondir`] (parallel model (a)) but with the sequential
/// banner/marker + [`process_se_chunk_combined_nondir_sequential`]. BYTE-IDENTICAL to
/// model (a) (see the section header).
fn run_se_combined_nondir_sequential(config: &RunConfig, reads: &[String]) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, &config.command_line);
    // Non-directional → the report prints the 4-strand (OT/OB/CTOT/CTOB) split.
    let directional = false;
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();
    let combined_opts = combined_aligner_options(config);

    // Never-silent banner (STDERR). The resolve guard guarantees the index exists.
    if let Some(combined_basename) = &config.genome.combined_index_basename {
        eprintln!(
            ">>> Combined-index mode, NON-DIRECTIONAL SEQUENTIAL (concordance-gated — \
             BAM byte-identical to the --combined_index_parallel model (a), NOT to the faithful \
             4-instance path; the default since #1018): two both-strands {} passes (C->T then G->A) \
             over {} (-k 2) run ONE AT A TIME — pass 1 exits before pass 2 starts, so one combined \
             index is resident at a time (~half the peak RSS; wall depends on the genome/core \
             budget), unioned per read <<<",
            config.aligner.name(),
            combined_basename.display()
        );
    }
    if config.ambig_bam {
        eprintln!(
            "Note: combined-index mode does not populate --ambig_bam records in this phase \
             (ambiguous reads are still written to --ambiguous/--unmapped if requested)."
        );
    }

    for read_file in reads {
        let bam_path =
            derive_output_path(read_file, config, &format!("_bismark_{tok}.bam"), ".bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_sinks(read_file, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_file,
            config,
            &format!("_bismark_{tok}_SE_report.txt"),
            "_SE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_file,
                sequence_file2: None,
                genome_folder: &genome_folder,
                aligner_options: &combined_opts,
                aligner: config.aligner,
                library: config.library,
            },
        )?;
        // Never-silent: mark the report as combined-index non-directional SEQUENTIAL.
        writeln!(
            report,
            "Combined-index mode, non-directional SEQUENTIAL (concordance-gated; \
             BAM byte-identical to the --combined_index_parallel model (a), one index resident at a \
             time; NOT byte-identical to the faithful 4-instance per-strand path; the default since #1018)"
        )?;

        let mut counters = Counters::default();
        let converted = process_se_chunk_combined_nondir_sequential(
            config,
            &genome,
            &refid,
            Path::new(read_file),
            &opts,
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_single_end(&mut report, &counters, directional)?;
        writeln!(
            report,
            "Spurious alignments discarded (combined-index; wrong sub-genome for the orientation):\t{}",
            counters.combined_spurious_count
        )?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;

        sinks.finish()?;
        staging::commit()?;

        for cr in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }
        eprintln!("{}", counters_summary(read_file, &counters));
    }
    Ok(())
}

/// Convert reads to BOTH the C→T and G→A temp files (as parallel model (a)), then run
/// the two both-strands Bowtie 2 passes SEQUENTIALLY: spawn pass 1 (C→T), **spill its
/// records to a temp file and `finish()` it** (its Bowtie 2 exits → the combined index
/// is freed), THEN spawn pass 2 (G→A) and drive the per-read union with pass 1
/// replayed from disk (`FileSamStream`) against the live pass-2 stream. ONE combined
/// index resident at a time (the ~−50% RSS win vs model (a)'s two co-resident loads).
/// Returns the converted temp files for cleanup (the pass-1 spill is deleted here).
fn process_se_chunk_combined_nondir_sequential(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    if config.stream_converted.enabled {
        return process_se_chunk_combined_nondir_sequential_streamed(
            config, genome, refid, input, opts, sinks, counters,
        );
    }
    let bt2 = &config.detected_aligner.path;
    let read_file = input.to_string_lossy();
    // Non-directional conversion → [C→T (idx 0), G→A (idx 1)] (convert_se_files) —
    // the SAME untagged files parallel model (a) produces.
    let converted = convert_se_files(config, &read_file, opts)?;
    for cr in &converted {
        eprintln!(
            "Created {} converted version of {read_file} -> {} ({} sequences)",
            conv_label(&cr.name),
            cr.path.display(),
            cr.count
        );
    }
    let combined_basename = config
        .genome
        .combined_index_basename
        .as_ref()
        .ok_or_else(|| {
            AlignerError::Validation(
                "internal error: sequential combined non-directional path reached alignment without a combined index"
                    .into(),
            )
        })?;
    let combined_opts = combined_aligner_options(config);

    // Spill path: a sibling of the C→T converted file (already in the resolved
    // temp_dir — reusing its path sidesteps the empty default `temp_dir`).
    let mut spill_path = converted[0].path.clone();
    let mut spill_name = spill_path.file_name().unwrap_or_default().to_os_string();
    spill_name.push(".ct_pass.sam.gz"); // BGZF-compressed (issue #1019)
    spill_path.set_file_name(spill_name);
    let _spill = RemoveOnDrop(spill_path.clone());

    // ---- PASS 1 (C→T → OT/OB) ------------------------------------------------
    // Spawn ONE both-strands pass over the C→T file, drain it to the spill file,
    // then FINISH it — `finish()` -> `child.wait()` blocks until pass-1 Bowtie 2
    // EXITS, freeing the combined index. THE RSS INVARIANT: pass 2 must NOT spawn
    // before this returns (the `?` also aborts here on a non-zero pass-1 exit,
    // before any pass-2 process exists). The gate's RSS ceiling is the primary
    // guard; the co-residency sampler corroborates.
    let mut ct_stream = AlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &converted[0].path,
    )?;
    let spilled = spill_stream_to_file(&mut ct_stream, &spill_path)?;
    ct_stream.finish()?;
    eprintln!(
        "Sequential combined-index: spilled {spilled} pass-1 (C->T) alignment lines to {} and freed \
         the combined index before the G->A pass",
        spill_path.display()
    );

    // ---- PASS 2 (G→A → CTOT/CTOB) -------------------------------------------
    // Now (and only now) spawn the second pass; replay pass 1 from disk against it.
    let mut ga_stream = AlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &converted[1].path,
    )?;
    let mut ct_file_stream = FileSamStream::open(&spill_path)?;
    // The byte-frozen (body-unchanged, signature-widened) model-(a) driver, with the
    // C→T stream sourced from disk and the G→A stream live.
    drive_merge_combined_nondir(
        input,
        &mut ct_file_stream,
        &mut ga_stream,
        config,
        genome,
        refid,
        sinks,
        counters,
    )?;
    check_merged(
        [
            (None, ct_file_stream.stopped_at()),
            (ga_stream.exit_failure(), ga_stream.stopped_at()),
        ],
        &read_file,
        false,
    )?;
    ga_stream.finish()?;
    Ok(converted)
}

// ===========================================================================
// Combined-index model (b) — single-pass tagged non-directional driver
// (PLAN 06072026 phase 8). One Bowtie 2 pass over conversion-tagged interleaved
// reads (one index load) instead of model (a)'s two parallel passes (two loads).
// NON-FAITHFUL / NOT decision-equivalent (the qname tag perturbs Bowtie 2's
// read-name RNG); ground-truth-validated (SPIKE_modelb_accuracy.md). Reuses the
// shared `select_and_route_se_nondir` tail unchanged — only the GATHER differs.
// ===========================================================================

/// Which read-conversion pass a tagged Bowtie 2 output line came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ConvTag {
    Ct,
    Ga,
}

/// Strip the model-(b) conversion tag (`__CT`/`__GA`) that
/// `convert_se_tagged_interleaved` appended to a tagged read's qname, returning the
/// base id + which pass produced the line. **Fails loud** on a qname lacking the
/// tag — never a silent mis-partition (phase-8 plan-review A-Crit1/B-C2).
fn strip_conv_tag(qname: &str) -> Result<(&str, ConvTag)> {
    if let Some(base) = qname.strip_suffix("__CT") {
        Ok((base, ConvTag::Ct))
    } else if let Some(base) = qname.strip_suffix("__GA") {
        Ok((base, ConvTag::Ga))
    } else {
        Err(AlignerError::Validation(format!(
            "Combined-index tagged mode: Bowtie 2 output qname '{qname}' lacks the expected \
             __CT/__GA conversion tag — cannot assign it to a read-conversion pass."
        )))
    }
}

/// Model-(b) non-directional combined driver: ONE Bowtie 2 pass over the
/// conversion-tagged interleaved reads, split by tag → the shared
/// `select_and_route_se_nondir`. Mirrors [`run_se_combined_nondir`] (model (a))
/// but with the single-pass banner/marker + [`process_se_chunk_combined_nondir_tagged`].
fn run_se_combined_nondir_tagged(config: &RunConfig, reads: &[String]) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, &config.command_line);
    // Non-directional → the report prints the 4-strand (OT/OB/CTOT/CTOB) split.
    let directional = false;
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();
    let combined_opts = combined_aligner_options(config);

    // Never-silent banner (STDERR). The resolve guard guarantees the index exists.
    if let Some(combined_basename) = &config.genome.combined_index_basename {
        eprintln!(
            ">>> Combined-index mode, NON-DIRECTIONAL SINGLE-PASS (model b; EXPERIMENTAL — NOT \
             byte-identical AND NOT decision-equivalent to the model-(a) two-pass path: the \
             conversion tag perturbs Bowtie 2's read-name RNG; ground-truth-validated, never the \
             default): ONE both-strands Bowtie 2 pass over {} (-k 2) of conversion-tagged \
             interleaved reads (one index load instead of two) <<<",
            combined_basename.display()
        );
    }
    if config.ambig_bam {
        eprintln!(
            "Note: combined-index mode does not populate --ambig_bam records in this phase \
             (ambiguous reads are still written to --ambiguous/--unmapped if requested)."
        );
    }

    for read_file in reads {
        let bam_path =
            derive_output_path(read_file, config, &format!("_bismark_{tok}.bam"), ".bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_sinks(read_file, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_file,
            config,
            &format!("_bismark_{tok}_SE_report.txt"),
            "_SE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_file,
                sequence_file2: None,
                genome_folder: &genome_folder,
                aligner_options: &combined_opts,
                aligner: config.aligner,
                library: config.library,
            },
        )?;
        // Never-silent: mark the report as combined-index model-(b) single-pass.
        writeln!(
            report,
            "Combined-index mode, non-directional SINGLE-PASS (model b; experimental, \
             concordance-gated; NOT byte-identical AND NOT decision-equivalent to the \
             model-(a) two-pass path)"
        )?;

        let mut counters = Counters::default();
        let converted = process_se_chunk_combined_nondir_tagged(
            config,
            &genome,
            &refid,
            Path::new(read_file),
            &opts,
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_single_end(&mut report, &counters, directional)?;
        writeln!(
            report,
            "Spurious alignments discarded (combined-index; wrong sub-genome for the orientation):\t{}",
            counters.combined_spurious_count
        )?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;

        sinks.finish()?;
        staging::commit()?;

        for cr in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }
        eprintln!("{}", counters_summary(read_file, &counters));
    }
    Ok(())
}

/// Convert reads to ONE conversion-tagged interleaved temp file
/// (`convert_se_tagged_interleaved`), spawn ONE both-strands Bowtie 2 instance over
/// the combined index with `-k 2`, and drive the per-read split→union
/// classify→select→route. Returns the converted temp file for cleanup. ONE
/// subprocess → ONE combined index resident (model (b)'s −47% RSS vs model (a)'s
/// two co-resident loads).
fn process_se_chunk_combined_nondir_tagged(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    if config.stream_converted.enabled {
        return process_se_chunk_combined_nondir_tagged_streamed(
            config, genome, refid, input, opts, sinks, counters,
        );
    }
    let bt2 = &config.detected_aligner.path;
    let read_file = input.to_string_lossy();
    let fasta = matches!(config.format, ReadFormat::FastA);
    // ONE interleaved tagged converted file: per read, `<id>__CT` (C→T) then
    // `<id>__GA` (G→A). count = N base reads (2N emitted records).
    let converted =
        convert::convert_se_tagged_interleaved(input, &config.output.temp_dir, opts, fasta)?;
    eprintln!(
        "Created conversion-tagged interleaved version of {read_file} -> {} ({} base reads, 2x tagged records)",
        converted.path.display(),
        converted.count
    );
    let combined_basename = config
        .genome
        .combined_index_basename
        .as_ref()
        .ok_or_else(|| {
            AlignerError::Validation(
                "internal error: --combined_index_single_pass reached alignment without a combined index"
                    .into(),
            )
        })?;
    // `-k 2`; `Orientation::Both` emits no `--norc`/`--nofw`. ONE pass over the
    // combined index fed the tagged interleaved reads.
    let combined_opts = combined_aligner_options(config);
    let mut stream = AlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &converted.path,
    )?;
    drive_merge_combined_nondir_tagged(input, &mut stream, config, genome, refid, sinks, counters)
        .map_err(|e| {
            stream
                .exit_failure_by(Instant::now() + MERGE_ERROR_WAIT)
                .unwrap_or(e)
        })?;
    check_merged(
        [(stream.exit_failure(), stream.stopped_at())],
        &read_file,
        false,
    )?;
    stream.finish()?;
    Ok(vec![converted])
}

/// Re-read the original reads and, per read, drain the SINGLE tagged stream's
/// contiguous same-base-id run (each base-id emits its `__CT` lines then its
/// `__GA` lines under the `--reorder`-under-`-p` invariant), partition by the
/// tag into `ct_records` / `ga_records` (tag stripped), then hand to the shared
/// [`select_and_route_se_nondir`]. Generic over [`SamStream`] for unit testing.
///
/// Never-silent contract (phase-8 plan-review A-Crit1/B-C2 — the single-stream
/// guard is weaker than model (a)'s two independent per-stream checks):
/// (i) the stream head's TAG-STRIPPED qname must == `identifier` (a raw compare
/// would always fire — the head carries a tag); (ii) after draining, BOTH
/// `ct_records` AND `ga_records` must be non-empty — every base-id is emitted
/// twice, so each tag MUST contribute ≥1 line (incl. a lone FLAG-4 miss); a
/// missing half → die loud; (iii) `strip_conv_tag` dies on an untagged record.
fn drive_merge_combined_nondir_tagged<S: SamStream>(
    read_file: &Path,
    stream: &mut S,
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<()> {
    let file = File::open(read_file)?;
    let mut reader: Box<dyn BufRead> = if read_file.to_string_lossy().ends_with(".gz") {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };
    let fasta = matches!(config.format, ReadFormat::FastA);
    let (skip, upto, icpc) = (
        config.read_processing.skip,
        config.read_processing.upto,
        config.read_processing.icpc,
    );

    let (mut id, mut seq, mut plus, mut qual) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut count: u64 = 0;
    loop {
        id.clear();
        seq.clear();
        plus.clear();
        qual.clear();
        let n1 = reader.read_until(b'\n', &mut id)?;
        let n2 = reader.read_until(b'\n', &mut seq)?;
        if fasta {
            if n1 == 0 || n2 == 0 {
                break;
            }
        } else {
            let n3 = reader.read_until(b'\n', &mut plus)?;
            let n4 = reader.read_until(b'\n', &mut qual)?;
            if n1 == 0 || n2 == 0 || n3 == 0 || n4 == 0 {
                break;
            }
        }
        count += 1;
        if let Some(s) = skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = upto
            && u > 0
            && count > u
        {
            break;
        }
        counters.sequences_count += 1;
        let fixed = convert::fix_id(convert::chomp_newline(&id), icpc);
        let prefix: &[u8] = if fasta { b">" } else { b"@" };
        let id_bytes = fixed.strip_prefix(prefix).unwrap_or(&fixed);
        let identifier = String::from_utf8_lossy(id_bytes).into_owned();
        let seq_uc: Vec<u8> = convert::chomp_newline(&seq).to_ascii_uppercase();
        let qual_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq_uc.len()]
        } else {
            convert::chomp_newline(&qual).to_vec()
        };
        let sequence = String::from_utf8_lossy(&seq_uc).into_owned();

        // (i) desync guard on the TAG-STRIPPED head — every read emits __CT + __GA,
        // so the head's base id MUST be this read (cf. model (a)'s per-stream guard).
        if let Some(r) = stream.current() {
            let (base, _) = strip_conv_tag(&r.qname)?;
            if base != identifier {
                return Err(AlignerError::Validation(format!(
                    "Combined non-directional tagged desync: stream head base id is '{base}' (from \
                     qname '{}') but expected '{identifier}'",
                    r.qname
                )));
            }
        }

        // Drain the contiguous same-base-id run, partitioning by the tag. The tag
        // is stripped from each record's qname (downstream keys on `identifier`,
        // but keep the records clean). Borrow ends before each `advance`.
        let mut ct_records: Vec<crate::aligner::align::SamRecord> = Vec::new();
        let mut ga_records: Vec<crate::aligner::align::SamRecord> = Vec::new();
        loop {
            let parsed = match stream.current() {
                Some(r) => {
                    let (base, tag) = strip_conv_tag(&r.qname)?;
                    if base != identifier {
                        None
                    } else {
                        Some((base.to_string(), tag))
                    }
                }
                None => None,
            };
            let (base, tag) = match parsed {
                Some(p) => p,
                None => break,
            };
            let mut rec = stream.current().unwrap().clone();
            rec.qname = base;
            match tag {
                ConvTag::Ct => ct_records.push(rec),
                ConvTag::Ga => ga_records.push(rec),
            }
            stream.advance()?;
        }

        // (ii) both halves must be present — a missing __CT or __GA half means the
        // tagged stream desynced from the re-read input (never-silent).
        if ct_records.is_empty() || ga_records.is_empty() {
            return Err(AlignerError::Validation(format!(
                "Combined non-directional tagged desync: read '{identifier}' is missing its __CT \
                 or __GA half (ct lines={}, ga lines={}); the tagged stream did not emit both \
                 conversion records for this read",
                ct_records.len(),
                ga_records.len()
            )));
        }

        select_and_route_se_nondir(
            &ct_records,
            &ga_records,
            &identifier,
            &sequence,
            &seq_uc,
            &qual_bytes,
            &seq,
            &plus,
            fasta,
            genome,
            refid,
            config,
            sinks,
            counters,
        )?;
    }
    Ok(())
}

/// Write one SE `--unmapped`/`--ambiguous` record in the input format: FastA
/// 2-line `>id\nseq` (Perl 2454–2466) or FastQ 4-line. `seq` is the chomped,
/// **non-uppercased** original read.
fn write_se_aux_record<W: Write>(
    w: &mut W,
    fasta: bool,
    id: &[u8],
    seq: &[u8],
    plus: &[u8],
    qual: &[u8],
) -> Result<()> {
    if fasta {
        aux_out::write_fasta_record(w, id, seq)
    } else {
        aux_out::write_fastq_record(w, id, seq, plus, qual)
    }
}

// ===========================================================================
// Paired-end directional driver (Phase 7).
// ===========================================================================

/// The per-mode PE instance plan (Perl PE `@fhs` names 295–298, input assignment
/// 394–451, name rule 6466–6471). Each tuple is `(Bismark slot, orientation,
/// index, mate-1 conv kind, mate-2 conv kind)`; the stream is placed at `slot` in
/// the length-4 `Vec<Option<_>>`. Per-slot index is CT,GA,CT,GA and orientation
/// `--norc` for slots 0/1, `--nofw` for 2/3. PE extraction keys on the raw slot
/// index (NO `+2` modifier — that is SE-pbat-only). The directional reject (index
/// 1/2) is inert for non-dir/pbat (`directional=false`).
fn pe_instance_plan(
    library: LibraryType,
) -> Vec<(
    usize,
    Orientation,
    IndexChoice,
    convert::ConvKind,
    convert::ConvKind,
)> {
    use IndexChoice::{Ct as ICt, Ga as IGa};
    use Orientation::{Nofw, Norc};
    use convert::ConvKind::{Ct, Ga};
    match library {
        // directional: s0 OT (CT idx, --norc), s3 OB (GA idx, --nofw); both
        // read `-1 C→T_R1 -2 G→A_R2`.
        LibraryType::Directional => vec![(0, Norc, ICt, Ct, Ga), (3, Nofw, IGa, Ct, Ga)],
        // pbat: s1 CTOB (GA idx, --norc), s2 CTOT (CT idx, --nofw); both read
        // `-1 G→A_R1 -2 C→T_R2`. (Slots 0/3 unpopulated.)
        LibraryType::Pbat => vec![(1, Norc, IGa, Ga, Ct), (2, Nofw, ICt, Ga, Ct)],
        // non-dir: all 4 slots — s0,s3 read C→T_R1/G→A_R2; s1,s2 read G→A_R1/C→T_R2.
        LibraryType::NonDirectional => vec![
            (0, Norc, ICt, Ct, Ga),
            (1, Norc, IGa, Ga, Ct),
            (2, Nofw, ICt, Ga, Ct),
            (3, Nofw, IGa, Ct, Ga),
        ],
    }
}

/// The distinct `(mate, kind)` conversions a PE plan needs, in first-seen order:
/// 2 for directional/pbat (each shared by both instances), 4 for non-directional.
/// Shared by the file and streaming paths.
fn pe_conv_sources(
    plan: &[(
        usize,
        Orientation,
        IndexChoice,
        convert::ConvKind,
        convert::ConvKind,
    )],
) -> Vec<(u8, convert::ConvKind)> {
    let mut needed: Vec<(u8, convert::ConvKind)> = Vec::new();
    for &(_slot, _orient, _idx, k1, k2) in plan {
        for mk in [(1u8, k1), (2u8, k2)] {
            if !needed.contains(&mk) {
                needed.push(mk);
            }
        }
    }
    needed
}

/// Look up the converted temp file for a planned `(mate, kind)` (every planned
/// pair is converted exactly once into `converted`).
fn pe_lookup(
    converted: &[((u8, convert::ConvKind), convert::ConvertedReads)],
    mate: u8,
    kind: convert::ConvKind,
) -> &Path {
    &converted
        .iter()
        .find(|((m, k), _)| *m == mate && *k == kind)
        .expect("a converted file exists for every planned (mate, kind)")
        .1
        .path
}

/// Process one PE input — a whole mate-pair (single-core / `--parallel 1`) or one
/// contiguous chunk subset pair (`--parallel N`, Phase 9b): convert each distinct
/// `(mate, kind)` exactly once (2 files for directional/pbat, 4 for non-dir), spawn
/// the 2/4 paired Bowtie 2 instances per the [`pe_instance_plan`], and drive the PE
/// lockstep merge into the (already-open) `sinks`, accumulating `counters`. Returns
/// the converted temp files for the caller to clean up. The report is **not** written
/// here — the caller owns it (`run_pe` for N==1, [`parallel`] for N>1).
#[allow(clippy::too_many_arguments)]
fn process_pe_chunk(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<Vec<((u8, convert::ConvKind), convert::ConvertedReads)>> {
    // Stream the converted reads into the aligner when the run supports it.
    if config.stream_converted.enabled {
        return process_pe_chunk_streamed(
            config, genome, refid, read_1, read_2, opts, sinks, counters,
        );
    }
    let bt2 = &config.detected_aligner.path;
    let fasta = matches!(config.format, ReadFormat::FastA);
    let plan = pe_instance_plan(config.library);

    // Convert each distinct (mate, kind) the plan needs EXACTLY ONCE — Perl makes 2
    // files for directional/pbat (shared by both instances) and 4 for non-dir (each
    // pair shared by two slots). Preserve first-seen order.
    let needed = pe_conv_sources(&plan);
    let files = convert_pe_pair(
        fasta,
        read_1,
        read_2,
        &config.output.temp_dir,
        opts,
        &needed,
    )?;
    let mut converted: Vec<((u8, convert::ConvKind), convert::ConvertedReads)> = Vec::new();
    for (&(mate, kind), cr) in needed.iter().zip(files) {
        let input = if mate == 1 { read_1 } else { read_2 };
        eprintln!(
            "Created {} converted version of {} -> {} ({} sequences)",
            conv_label(&cr.name),
            input.display(),
            cr.path.display(),
            cr.count
        );
        converted.push(((mate, kind), cr));
    }

    // Slot-indexed (0..4): populate the per-mode slots, leaving the rest `None`
    // (the merge scans 0,3,1,2). Each instance reads its `-1`/`-2` converted files.
    let mut streams: Vec<Option<PairedAlignerStream>> = vec![None, None, None, None];
    for (slot, orientation, index_choice, k1, k2) in plan {
        let index_basename = match index_choice {
            IndexChoice::Ct => &config.genome.ct_index_basename,
            IndexChoice::Ga => &config.genome.ga_index_basename,
        };
        let m1 = pe_lookup(&converted, 1, k1);
        let m2 = pe_lookup(&converted, 2, k2);
        streams[slot] = Some(PairedAlignerStream::spawn(
            config.aligner,
            bt2,
            &config.aligner_options,
            orientation,
            index_basename,
            m1,
            m2,
        )?);
    }

    // Perl's `$dovetail` (8047): `!--no_dovetail`, set for EVERY aligner — the
    // `if($bowtie2)` at 8051 only gates pushing `--dovetail` to the aligner
    // options, NOT this variable. HISAT2 suppresses the flag from `aligner_options`
    // (2a) but still uses `$dovetail=1` for the PE TLEN sign (Perl 8898/8946), so
    // this MUST come from `config.dovetail`, not a scan of `aligner_options`
    // (which would wrongly yield `false` for HISAT2 → flipped TLEN on same-POS
    // fully-overlapping pairs). For Bowtie 2 the two are equal, so this is a no-op.
    let dovetail = config.dovetail;
    drive_merge_pe(
        read_1,
        read_2,
        &mut streams,
        config,
        genome,
        refid,
        dovetail,
        sinks,
        counters,
    )?;
    check_merged(
        streams
            .iter_mut()
            .flatten()
            .map(|s| (s.exit_failure(), s.stopped_at())),
        &format!("{} and {}", read_1.display(), read_2.display()),
        true,
    )?;
    for s in streams.into_iter().flatten() {
        s.finish()?;
    }
    Ok(converted)
}

/// One [`pe_instance_plan`] entry: slot, orientation, index, mate-1 and mate-2
/// conversion.
type PePlanEntry = (
    usize,
    Orientation,
    IndexChoice,
    convert::ConvKind,
    convert::ConvKind,
);

/// Spawn, merge and reap the paired-end aligner instances of a streamed chunk;
/// the PE sibling of [`run_se_instances_streamed`], returning pairs per instance.
#[allow(clippy::too_many_arguments)]
fn run_pe_instances_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    plan: &[PePlanEntry],
    streamed: &stream::StreamedConversion,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<Vec<(usize, Emitted)>> {
    let bt2 = &config.detected_aligner.path;
    // Place each primed stream at its Bismark slot so the merge scan order holds.
    let mut unprimed = Vec::with_capacity(plan.len());
    for (i, &(slot, orientation, index_choice, _k1, _k2)) in plan.iter().enumerate() {
        let index_basename = match index_choice {
            IndexChoice::Ct => &config.genome.ct_index_basename,
            IndexChoice::Ga => &config.genome.ga_index_basename,
        };
        unprimed.push((
            slot,
            PairedAlignerStream::spawn_unprimed(
                config.aligner,
                bt2,
                &config.aligner_options,
                orientation,
                index_basename,
                streamed.path(2 * i),
                streamed.path(2 * i + 1),
            )?,
        ));
    }
    let mut streams: Vec<Option<PairedAlignerStream>> = vec![None, None, None, None];
    for (slot, u) in unprimed {
        streams[slot] = Some(u.prime()?);
    }
    // As in the SE sibling, but each child owns two pipes (`-1` = consumer 2i,
    // `-2` = consumer 2i+1), both mapping back to child i at slot `plan[i].0`.
    let emitted: Vec<bool> = plan
        .iter()
        .map(|p| {
            streams[p.0]
                .as_ref()
                .expect("every planned slot is primed")
                .current_pair()
                .is_some()
        })
        .collect();
    streamed.await_readers(
        |c| emitted[c / 2],
        |c| {
            streams[plan[c / 2].0]
                .as_mut()
                .expect("every planned slot is primed")
                .try_wait()
        },
    )?;

    // See `process_pe_chunk` for why the TLEN sign comes from `config.dovetail`
    // and not from a scan of `aligner_options`.
    let dovetail = config.dovetail;
    if let Err(e) = drive_merge_pe(
        read_1,
        read_2,
        &mut streams,
        config,
        genome,
        refid,
        dovetail,
        sinks,
        counters,
    ) {
        // Report a dead instance rather than the merge's symptom of it.
        return Err(streams
            .iter_mut()
            .flatten()
            .find_map(|s| s.failure())
            .map_or(e, |f| {
                stream::with_wrapper_hint(f, streamed.gzipped(), true)
            }));
    }
    // Instance i reads pipes 2i (`-1`) and 2i+1 (`-2`) and sits at its plan slot.
    let in_plan_order = plan
        .iter()
        .map(|e| streams[e.0].take().expect("every plan slot is primed"))
        .collect();
    Ok(
        finish_concurrently(in_plan_order, PairedAlignerStream::finish)
            .map_err(|e| stream::with_wrapper_hint(e, streamed.gzipped(), true))?
            .into_iter()
            .enumerate()
            .flat_map(|(i, n)| [(2 * i, n), (2 * i + 1, n)])
            .collect(),
    )
}

/// [`process_pe_chunk`], with the converted reads streamed through FIFOs instead
/// of written to `--temp_dir`.
///
/// Two FIFOs per instance (`-1` and `-2`), each with its own conversion pass: four
/// for directional/pbat, eight for non-directional. Children are spawned and
/// primed as in [`process_se_chunk_streamed`].
///
/// Returns an empty vector: there is nothing on disk for the caller to delete.
#[allow(clippy::too_many_arguments)]
fn process_pe_chunk_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<Vec<((u8, convert::ConvKind), convert::ConvertedReads)>> {
    let fasta = matches!(config.format, ReadFormat::FastA);
    let plan = pe_instance_plan(config.library);
    let needed = pe_conv_sources(&plan);

    let mut sources = Vec::with_capacity(needed.len());
    for &(mate, kind) in &needed {
        sources.push(stream::ConvSource {
            input: if mate == 1 { read_1 } else { read_2 }.to_path_buf(),
            shape: stream::ConvShape::Plain(kind),
            id_suffix: convert::pe_id_suffix(mate)?,
        });
    }
    // Consumer order is `slot`-major, mate-minor: instance i reads pipes 2i (`-1`)
    // and 2i+1 (`-2`).
    let index_of = |mate: u8, kind: convert::ConvKind| {
        needed
            .iter()
            .position(|&(m, k)| m == mate && k == kind)
            .expect("pe_conv_sources covers every planned (mate, kind)")
    };
    let demands: Vec<usize> = plan
        .iter()
        .flat_map(|&(_slot, _orient, _idx, k1, k2)| [index_of(1, k1), index_of(2, k2)])
        .collect();

    let streamed = stream::StreamedConversion::start(
        &config.output.temp_dir,
        fasta,
        opts,
        &sources,
        &demands,
    )?;
    for (i, source) in sources.iter().enumerate() {
        eprintln!(
            "Streaming {} converted version of {} to {} aligner instance(s)",
            conv_label_for_shape(source.shape),
            source.input.display(),
            demands.iter().filter(|&&d| d == i).count(),
        );
    }

    // Every child is reaped inside this call, before `streamed` can be dropped.
    let returned = match run_pe_instances_streamed(
        config, genome, refid, read_1, read_2, &plan, &streamed, sinks, counters,
    ) {
        Ok(returned) => returned,
        Err(e) => return Err(streamed.input_failure().unwrap_or(e)),
    };

    for (source, count) in sources
        .iter()
        .zip(streamed.finish_checked(&returned, true)?)
    {
        eprintln!(
            "Streamed {} converted version of {} ({count} sequences, no temp file written)",
            conv_label_for_shape(source.shape),
            source.input.display(),
        );
    }
    Ok(Vec::new())
}

/// PE pipeline (single-core / `--parallel 1`, all library types) (Perl
/// `start_methylation_call_procedure_paired_ends`, 1746–1962): load the genome once,
/// then per mate-pair open the sinks + report header, run [`process_pe_chunk`] against
/// the whole pair, write the final analysis + wall-clock line, finalise the sinks, and
/// clean up the converted temp files. (The `--parallel N` path lives in
/// [`parallel::run_pe_multicore`].)
fn run_pe(config: &RunConfig, mates1: &[String], mates2: &[String]) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, &config.command_line);
    let directional = matches!(config.library, LibraryType::Directional);
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();

    for (read_1, read_2) in mates1.iter().zip(mates2) {
        let bam_path =
            derive_output_path(read_1, config, &format!("_bismark_{tok}_pe.bam"), "_pe.bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_pe_sinks(read_1, read_2, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_1,
            config,
            &format!("_bismark_{tok}_PE_report.txt"),
            "_PE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_1,
                sequence_file2: Some(read_2),
                genome_folder: &genome_folder,
                aligner_options: &config.aligner_options,
                aligner: config.aligner,
                library: config.library,
            },
        )?;

        let mut counters = Counters::default();
        let converted = process_pe_chunk(
            config,
            &genome,
            &refid,
            Path::new(read_1),
            Path::new(read_2),
            &opts,
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_paired_ends(&mut report, &counters, directional)?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;
        sinks.finish()?;
        staging::commit()?;

        // Per-mode temp cleanup (rev1 A; Perl 2155): delete EVERY converted temp
        // file — 2 for directional/pbat, 4 for non-directional. Best-effort.
        for ((_mate, _kind), cr) in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }

        eprintln!("{}", counters_summary_pe(read_1, read_2, &counters));
    }
    Ok(())
}

/// PE output sinks: one BAM (both mates), one optional `--ambig_bam`, and the
/// `_1`/`_2` gzipped `--unmapped`/`--ambiguous` FastQ writers.
struct PeSinks {
    bam: BamWriter<BufWriter<File>>,
    ambig_bam: Option<BamWriter<BufWriter<File>>>,
    unmapped_1: Option<AuxWriter>,
    unmapped_2: Option<AuxWriter>,
    ambiguous_1: Option<AuxWriter>,
    ambiguous_2: Option<AuxWriter>,
}

impl PeSinks {
    fn finish(self) -> Result<()> {
        self.bam
            .finish()
            .map_err(|e| AlignerError::Validation(format!("failed to finalise BAM: {e}")))?;
        if let Some(ab) = self.ambig_bam {
            ab.finish().map_err(|e| {
                AlignerError::Validation(format!("failed to finalise ambig BAM: {e}"))
            })?;
        }
        for g in [
            self.unmapped_1,
            self.unmapped_2,
            self.ambiguous_1,
            self.ambiguous_2,
        ]
        .into_iter()
        .flatten()
        {
            g.finish()?;
        }
        Ok(())
    }
}

/// Open the PE BAM + the optional `--ambig_bam` (`_pe.ambig.bam`) and the `_1`/`_2`
/// gzipped `--unmapped`/`--ambiguous` files (named off each mate's un-stripped basename).
fn open_pe_sinks(
    read_1: &str,
    read_2: &str,
    config: &RunConfig,
    header: &noodles_sam::Header,
    bam_path: &Path,
) -> Result<PeSinks> {
    let bam = BamWriter::from_path(&staging::stage(bam_path)?, header.clone())
        .map_err(|e| AlignerError::Validation(format!("failed to open BAM {bam_path:?}: {e}")))?;

    let ambig_bam = if config.ambig_bam {
        let p = derive_output_path(
            read_1,
            config,
            &format!("_bismark_{}_pe.ambig.bam", config.aligner.token()),
            "_pe.ambig.bam",
        );
        eprintln!("Ambiguous BAM output: {}", p.display());
        Some(
            BamWriter::from_path(&staging::stage(&p)?, header.clone()).map_err(|e| {
                AlignerError::Validation(format!("failed to open ambig BAM {p:?}: {e}"))
            })?,
        )
    } else {
        None
    };

    let fasta = matches!(config.format, ReadFormat::FastA);
    let prefix = config.output.prefix.as_deref();
    let base = config.output.basename.as_deref();
    let (b1, b2) = (basename(read_1), basename(read_2));
    let open_gz = |name: String| -> Result<GzEncoder<BufWriter<File>>> {
        let p = config.output.output_dir.join(name);
        Ok(GzEncoder::new(
            BufWriter::new(staging::create(&p)?),
            Compression::default(),
        ))
    };
    let (unmapped_1, unmapped_2) = if config.unmapped {
        (
            Some(AuxWriter::Gz(open_gz(aux_out::aux_filename(
                &b1,
                prefix,
                base,
                AuxKind::Unmapped,
                fasta,
                Some(1),
            ))?)),
            Some(AuxWriter::Gz(open_gz(aux_out::aux_filename(
                &b2,
                prefix,
                base,
                AuxKind::Unmapped,
                fasta,
                Some(2),
            ))?)),
        )
    } else {
        (None, None)
    };
    let (ambiguous_1, ambiguous_2) = if config.ambiguous {
        (
            Some(AuxWriter::Gz(open_gz(aux_out::aux_filename(
                &b1,
                prefix,
                base,
                AuxKind::Ambiguous,
                fasta,
                Some(1),
            ))?)),
            Some(AuxWriter::Gz(open_gz(aux_out::aux_filename(
                &b2,
                prefix,
                base,
                AuxKind::Ambiguous,
                fasta,
                Some(2),
            ))?)),
        )
    } else {
        (None, None)
    };

    Ok(PeSinks {
        bam,
        ambig_bam,
        unmapped_1,
        unmapped_2,
        ambiguous_1,
        ambiguous_2,
    })
}

/// Re-read BOTH original FastQ files in lockstep (Perl 2600–2674) and run the PE
/// merge per pair, routing each `DecisionPaired` to its sink. The two genomic-seq
/// length guards run in order (R1 short-circuits before R2 — Perl 3864→3867).
#[allow(clippy::too_many_arguments)]
fn drive_merge_pe(
    read_1: &Path,
    read_2: &Path,
    streams: &mut [Option<PairedAlignerStream>],
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    dovetail: bool,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<()> {
    let mut r1 = open_reader(read_1)?;
    let mut r2 = open_reader(read_2)?;
    let directional = matches!(config.library, LibraryType::Directional);
    let fasta = matches!(config.format, ReadFormat::FastA);
    let (skip, upto, icpc) = (
        config.read_processing.skip,
        config.read_processing.upto,
        config.read_processing.icpc,
    );

    let (mut id1, mut seq1, mut plus1, mut qual1) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let (mut id2, mut seq2, mut plus2, mut qual2) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut count: u64 = 0;
    loop {
        for v in [
            &mut id1, &mut seq1, &mut plus1, &mut qual1, &mut id2, &mut seq2, &mut plus2,
            &mut qual2,
        ] {
            v.clear();
        }
        // FastQ = 4 lines/mate; FastA = 2 lines/mate (no `+`/qual — Perl
        // process_fastA_files_for_paired_end_methylation_calls 2484). Read r1 fully
        // then r2 fully (the per-mate-file order).
        let n_id1 = r1.read_until(b'\n', &mut id1)?;
        let n_seq1 = r1.read_until(b'\n', &mut seq1)?;
        if !fasta {
            let _ = r1.read_until(b'\n', &mut plus1)?;
            let _ = r1.read_until(b'\n', &mut qual1)?;
        }
        let n_id2 = r2.read_until(b'\n', &mut id2)?;
        let n_seq2 = r2.read_until(b'\n', &mut seq2)?;
        if !fasta {
            let _ = r2.read_until(b'\n', &mut plus2)?;
            let _ = r2.read_until(b'\n', &mut qual2)?;
        }
        // Break on a missing required line. FastQ guards the 6 data lines (the two
        // `+` lines are NOT guarded — Perl 2611); FastA guards id+seq per mate
        // (Perl 2484 `last unless ($id1 and $seq1 and $id2 and $seq2)`). For FastQ,
        // `qual{1,2}.is_empty()` ≡ the original `n_qual == 0` (buffers were cleared).
        let incomplete = if fasta {
            n_id1 == 0 || n_seq1 == 0 || n_id2 == 0 || n_seq2 == 0
        } else {
            n_id1 == 0
                || n_seq1 == 0
                || qual1.is_empty()
                || n_id2 == 0
                || n_seq2 == 0
                || qual2.is_empty()
        };
        if incomplete {
            break;
        }
        count += 1;
        if let Some(s) = skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = upto
            && u > 0
            && count > u
        {
            break;
        }
        counters.sequences_count += 1;

        // R1 id: fix_id + @-strip → the merge identifier (Perl 2640). R2 id: fix_id
        // + @-strip → the aux R2 id (R2 is never the merge key; Perl never strips R2's
        // @, but write_fastq_record re-adds the @, so we pass the @-stripped form).
        let id1_fixed = convert::fix_id(convert::chomp_newline(&id1), icpc);
        let id2_fixed = convert::fix_id(convert::chomp_newline(&id2), icpc);
        let id_prefix: &[u8] = if fasta { b">" } else { b"@" };
        let identifier =
            String::from_utf8_lossy(id1_fixed.strip_prefix(id_prefix).unwrap_or(&id1_fixed))
                .into_owned();
        let id2_stripped =
            String::from_utf8_lossy(id2_fixed.strip_prefix(id_prefix).unwrap_or(&id2_fixed))
                .into_owned();
        let seq1_uc: Vec<u8> = convert::chomp_newline(&seq1).to_ascii_uppercase();
        let seq2_uc: Vec<u8> = convert::chomp_newline(&seq2).to_ascii_uppercase();
        // FastA: per-mate Phred 40 (`'I'`) × that mate's read length (Perl
        // check_results_paired_end 3271–3280). FastQ: the chomped quality lines.
        let qual1_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq1_uc.len()]
        } else {
            convert::chomp_newline(&qual1).to_vec()
        };
        let qual2_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq2_uc.len()]
        } else {
            convert::chomp_newline(&qual2).to_vec()
        };
        let s1 = String::from_utf8_lossy(&seq1_uc).into_owned();
        let s2 = String::from_utf8_lossy(&seq2_uc).into_owned();

        let decision = check_results_paired_end(
            &identifier,
            &s1,
            &s2,
            streams,
            directional,
            config.score_model,
            config.ambig_bam,
            config.aligner,
            counters,
        )?;

        // Route each pair to its sink (Perl 2649–2674 + the per-outcome return
        // codes). Shared with the combined-index PE drive (`drive_merge_combined_pe`).
        route_pe_decision(
            decision,
            &identifier,
            &id2_stripped,
            &seq1_uc,
            &seq2_uc,
            &qual1_bytes,
            &qual2_bytes,
            &seq1,
            &plus1,
            &seq2,
            &plus2,
            fasta,
            genome,
            refid,
            dovetail,
            config,
            sinks,
            counters,
        )?;
    }
    Ok(())
}

/// Route one PE [`DecisionPaired`] to its sink (Perl 2649–2674 + the per-outcome
/// return codes). Extracted verbatim from [`drive_merge_pe`]'s per-pair body so the
/// combined-index PE drive ([`drive_merge_combined_pe`]) reuses the **byte-frozen**
/// output arm (PE genomic extraction → two `XM` calls → two BAM records, and the
/// `--ambig_bam`/`--ambiguous`/`--unmapped` routing) unchanged. `seq1`/`plus1`/`seq2`/
/// `plus2` are the raw (un-chomped) FastQ/FastA line buffers; `seq{1,2}_uc` the chomped
/// upper-cased reads; `qual{1,2}_bytes` the chomped qualities; `id2_stripped` the
/// `@`/`>`-stripped read-2 id for the aux files. (The faithful default path is
/// unchanged — a pure relocation, covered by the existing PE end-to-end tests + the
/// oxy gate, exactly as `route_se_decision` was extracted.)
#[allow(clippy::too_many_arguments)]
fn route_pe_decision(
    decision: DecisionPaired,
    identifier: &str,
    id2_stripped: &str,
    seq1_uc: &[u8],
    seq2_uc: &[u8],
    qual1_bytes: &[u8],
    qual2_bytes: &[u8],
    seq1: &[u8],
    plus1: &[u8],
    seq2: &[u8],
    plus2: &[u8],
    fasta: bool,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    dovetail: bool,
    config: &RunConfig,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<()> {
    match decision {
        DecisionPaired::UniqueBest(best) => {
            let ext = extract_corresponding_genomic_sequence_paired_end(&best, genome, counters)?;
            // R1 length guard first; on failure return BEFORE checking R2 (Perl
            // 3864→3867), each bumping the count by exactly 1.
            if ext.unmodified_genomic_sequence_1.len() != seq1_uc.len() + 2 {
                eprintln!(
                    "Chromosomal sequence could not be extracted for\t{identifier}\t{}\t{}",
                    best.chromosome, best.position_1
                );
                counters.genomic_sequence_could_not_be_extracted_count += 1;
                return Ok(());
            }
            if ext.unmodified_genomic_sequence_2.len() != seq2_uc.len() + 2 {
                eprintln!(
                    "Chromosomal sequence could not be extracted for\t{identifier}\t{}\t{}",
                    best.chromosome, best.position_2
                );
                counters.genomic_sequence_could_not_be_extracted_count += 1;
                return Ok(());
            }
            let mc1 = methylation_call(
                seq1_uc,
                &ext.unmodified_genomic_sequence_1,
                ext.read_conversion_1,
                false, // bisulfite polarity (frozen path)
                counters,
            );
            let mc2 = methylation_call(
                seq2_uc,
                &ext.unmodified_genomic_sequence_2,
                ext.read_conversion_2,
                false, // bisulfite polarity (frozen path)
                counters,
            );
            let barcode_umi = config.barcode_umi_tags();
            if barcode_umi.enabled() {
                let (bc, umi) = crate::aligner::output::parse_barcode_umi(identifier);
                if barcode_umi.add_barcode && bc.is_empty() {
                    counters.add_barcode_missing += 1;
                }
                if barcode_umi.add_umi && umi.is_empty() {
                    counters.add_umi_missing += 1;
                }
            }
            let (rec1, rec2) = paired_end_sam_output(
                identifier,
                seq1_uc,
                seq2_uc,
                qual1_bytes,
                qual2_bytes,
                &best,
                &ext,
                &mc1,
                &mc2,
                refid,
                config.phred64,
                dovetail,
                config.strand_id,
                barcode_umi,
            )?;
            write_record(&mut sinks.bam, &rec1)?;
            write_record(&mut sinks.bam, &rec2)?;
        }
        DecisionPaired::Ambiguous { first_ambig } => {
            if let Some(ab) = sinks.ambig_bam.as_mut()
                && let Some((l1, l2)) = first_ambig.as_ref()
            {
                write_raw_pe_ambig_lines(ab, l1, l2, refid)?;
            }
            // precedence: --ambiguous else --unmapped (Perl 2649/2663).
            let (route1, route2) = if sinks.ambiguous_1.is_some() {
                (sinks.ambiguous_1.as_mut(), sinks.ambiguous_2.as_mut())
            } else {
                (sinks.unmapped_1.as_mut(), sinks.unmapped_2.as_mut())
            };
            write_pe_aux(
                route1,
                route2,
                fasta,
                identifier,
                id2_stripped,
                seq1,
                plus1,
                qual1_bytes,
                seq2,
                plus2,
                qual2_bytes,
            )?;
        }
        DecisionPaired::NoAlignment => {
            write_pe_aux(
                sinks.unmapped_1.as_mut(),
                sinks.unmapped_2.as_mut(),
                fasta,
                identifier,
                id2_stripped,
                seq1,
                plus1,
                qual1_bytes,
                seq2,
                plus2,
                qual2_bytes,
            )?;
        }
        DecisionPaired::Rejected => {}
    }
    Ok(())
}

// ===========================================================================
// `--combined_index` (v2.x) paired-end directional path. Opt-in, never-silent,
// concordance-gated (NOT byte-identical). ONE both-strands Bowtie 2 `-1/-2` pass
// over the combined CT+GA index (`-k 2`, `Orientation::Both`) → `combined::select_pe`
// → the shared `route_pe_decision` (the byte-frozen PE output arm). PLAN
// 06102026_combined-index-v2x phase 2. Mirrors the SE combined block (run_se_combined
// / process_se_chunk_combined / drive_merge_combined) doubled for two mates.
// ===========================================================================

/// PE combined-index pipeline (single-core, directional Bowtie 2). Mirrors [`run_pe`]
/// but drives ONE both-strands instance over the combined index
/// ([`process_pe_chunk_combined`]) and announces the concordance-gated
/// mode (never-silent) on STDERR + in the report. The scope guard
/// (`reject_combined_index_unsupported`) guarantees directional Bowtie 2 here.
fn run_pe_combined(config: &RunConfig, mates1: &[String], mates2: &[String]) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, &config.command_line);
    let directional = matches!(config.library, LibraryType::Directional);
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();
    // The actual options Bowtie 2 is run with (faithful + `-k 2`) — shown in the
    // report header so it does not under-report the reporting mode.
    let combined_opts = combined_aligner_options(config);

    // Never-silent banner (STDERR). The resolve guard guarantees the index exists.
    if let Some(combined_basename) = &config.genome.combined_index_basename {
        eprintln!(
            ">>> Combined-index mode, paired-end (concordance-gated — NOT \
             byte-identical to the faithful per-strand path): one both-strands {} pass over \
             {} (-k 2) <<<",
            config.aligner.name(),
            combined_basename.display()
        );
    }
    if config.ambig_bam {
        eprintln!(
            "Note: combined-index mode does not populate --ambig_bam records in this phase \
             (ambiguous reads are still written to --ambiguous/--unmapped if requested)."
        );
    }

    for (read_1, read_2) in mates1.iter().zip(mates2) {
        let bam_path =
            derive_output_path(read_1, config, &format!("_bismark_{tok}_pe.bam"), "_pe.bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_pe_sinks(read_1, read_2, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_1,
            config,
            &format!("_bismark_{tok}_PE_report.txt"),
            "_PE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_1,
                sequence_file2: Some(read_2),
                genome_folder: &genome_folder,
                aligner_options: &combined_opts,
                aligner: config.aligner,
                library: config.library,
            },
        )?;
        // Never-silent: mark the report as combined-index mode.
        writeln!(
            report,
            "Combined-index mode (concordance-gated; NOT byte-identical to the \
             faithful per-strand path)"
        )?;

        let mut counters = Counters::default();
        // Directional PE combined: `-1 C→T_R1 -2 G→A_R2` (Ct, Ga) → OT/OB via select_pe.
        let converted = process_pe_chunk_combined(
            config,
            &genome,
            &refid,
            Path::new(read_1),
            Path::new(read_2),
            &opts,
            convert::ConvKind::Ct,
            convert::ConvKind::Ga,
            combined::select_pe,
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_paired_ends(&mut report, &counters, directional)?;
        // Combined-mode extra: the spurious-discard tally.
        writeln!(
            report,
            "Spurious alignments discarded (combined-index; wrong sub-genome for the orientation):\t{}",
            counters.combined_spurious_count
        )?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;
        sinks.finish()?;
        staging::commit()?;

        // Per-mode temp cleanup: delete both converted temp files (C→T R1, G→A R2).
        for cr in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }
        eprintln!("{}", counters_summary_pe(read_1, read_2, &counters));
    }
    Ok(())
}

/// PE combined-index pipeline, **PBAT** (single-core, Bowtie 2). Mirrors
/// [`run_pe_combined`] but the single both-strands PE pass is fed the **G→A-converted**
/// reads (`-1 G→A_R1 -2 C→T_R2`, `(Ga, Ct)`) → CTOT/CTOB, selected by
/// [`combined::select_pe_pbat`]. The report carries the `--pbat` library line
/// (`library = Pbat`) + the 4-strand final analysis (`directional=false`, only CTOT/CTOB
/// populated). PBAT-combined is the G→A-pass half of the non-directional PE path
/// (Phase 3) standalone — ONE pass, no union, no cross-pass desync guard. The scope
/// guard (`reject_combined_index_unsupported`) guarantees Bowtie 2 pbat here.
fn run_pe_combined_pbat(config: &RunConfig, mates1: &[String], mates2: &[String]) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, &config.command_line);
    // PBAT → the report prints the 4-strand split (only CTOT/CTOB populated).
    let directional = false;
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();
    let combined_opts = combined_aligner_options(config);

    // Never-silent banner (STDERR). The resolve guard guarantees the index exists.
    if let Some(combined_basename) = &config.genome.combined_index_basename {
        eprintln!(
            ">>> Combined-index mode, paired-end PBAT (concordance-gated — NOT \
             byte-identical to the faithful 2-instance path): one both-strands {} PE pass over \
             {} (-k 2) on the G->A-converted reads (-1 G->A_R1 -2 C->T_R2) → CTOT/CTOB <<<",
            config.aligner.name(),
            combined_basename.display()
        );
    }
    if config.ambig_bam {
        eprintln!(
            "Note: combined-index mode does not populate --ambig_bam records in this phase \
             (ambiguous reads are still written to --ambiguous/--unmapped if requested)."
        );
    }

    for (read_1, read_2) in mates1.iter().zip(mates2) {
        let bam_path =
            derive_output_path(read_1, config, &format!("_bismark_{tok}_pe.bam"), "_pe.bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_pe_sinks(read_1, read_2, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_1,
            config,
            &format!("_bismark_{tok}_PE_report.txt"),
            "_PE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_1,
                sequence_file2: Some(read_2),
                genome_folder: &genome_folder,
                aligner_options: &combined_opts,
                aligner: config.aligner,
                library: config.library,
            },
        )?;
        // Never-silent: mark the report as combined-index PBAT mode.
        writeln!(
            report,
            "Combined-index mode, PBAT (concordance-gated; NOT byte-identical to the \
             faithful 2-instance per-strand path)"
        )?;

        let mut counters = Counters::default();
        // PBAT PE combined: `-1 G→A_R1 -2 C→T_R2` (Ga, Ct) → CTOT/CTOB via select_pe_pbat.
        let converted = process_pe_chunk_combined(
            config,
            &genome,
            &refid,
            Path::new(read_1),
            Path::new(read_2),
            &opts,
            convert::ConvKind::Ga,
            convert::ConvKind::Ct,
            combined::select_pe_pbat,
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_paired_ends(&mut report, &counters, directional)?;
        // Combined-mode extra: the spurious-discard tally.
        writeln!(
            report,
            "Spurious alignments discarded (combined-index; wrong sub-genome for the orientation):\t{}",
            counters.combined_spurious_count
        )?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;
        sinks.finish()?;
        staging::commit()?;

        // Per-mode temp cleanup: delete both converted temp files (G→A R1, C→T R2).
        for cr in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }
        eprintln!("{}", counters_summary_pe(read_1, read_2, &counters));
    }
    Ok(())
}

/// Convert R1 and R2 per the given `(k1, k2)` conversion kinds, spawn ONE both-strands
/// Bowtie 2 instance over the combined index with `-k 2`, and drive the per-pair
/// classify→select→route with the given `select_fn`. Returns the converted temp files
/// for cleanup (none when streaming). Mirrors [`process_se_chunk_combined`] (also
/// `SelectFn`-parametrized) doubled for two mates. The two single-stream PE library
/// types pass:
/// - **directional**: `(Ct, Ga)` + [`combined::select_pe`] — `-1 C→T_R1 -2 G→A_R2` → OT/OB;
/// - **pbat**: `(Ga, Ct)` + [`combined::select_pe_pbat`] — `-1 G→A_R1 -2 C→T_R2` → CTOT/CTOB.
#[allow(clippy::too_many_arguments)]
fn process_pe_chunk_combined(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    opts: &convert::ConvertOptions,
    k1: convert::ConvKind,
    k2: convert::ConvKind,
    select_fn: SelectFnPe,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    if config.stream_converted.enabled {
        return process_pe_chunk_combined_streamed(
            config, genome, refid, read_1, read_2, opts, k1, k2, select_fn, sinks, counters,
        );
    }
    let bt2 = &config.detected_aligner.path;
    let fasta = matches!(config.format, ReadFormat::FastA);
    let td = &config.output.temp_dir;

    let [cr1, cr2]: [convert::ConvertedReads; 2] =
        convert_pe_pair(fasta, read_1, read_2, td, opts, &[(1, k1), (2, k2)])?
            .try_into()
            .map_err(|_| AlignerError::Validation("internal: expected 2 converted files".into()))?;
    eprintln!(
        "Created {} converted version of {} -> {} ({} sequences)",
        conv_label(&cr1.name),
        read_1.display(),
        cr1.path.display(),
        cr1.count
    );
    eprintln!(
        "Created {} converted version of {} -> {} ({} sequences)",
        conv_label(&cr2.name),
        read_2.display(),
        cr2.path.display(),
        cr2.count
    );

    let combined_basename = combined_basename(config)?;
    // Same option string the report header advertises (`combined_aligner_options`).
    let combined_opts = combined_aligner_options(config);

    // ONE both-strands PE instance: `Orientation::Both` emits no `--norc`/`--nofw`, so
    // the single pass searches both sub-genomes; `-k 2` surfaces the cross-sub-genome
    // runner-up for MAPQ + the spurious/ambiguity gate (PLAN §select_core_pe).
    let mut stream = PairedAlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &cr1.path,
        &cr2.path,
    )?;
    // `$dovetail` from config (NOT a scan of aligner_options — Bowtie 2 here, so they
    // agree, but be consistent with the faithful `process_pe_chunk`).
    let dovetail = config.dovetail;
    drive_merge_combined_pe(
        read_1,
        read_2,
        &mut stream,
        config,
        genome,
        refid,
        dovetail,
        select_fn,
        sinks,
        counters,
    )?;
    check_merged(
        [(stream.exit_failure(), stream.stopped_at())],
        &format!("{} and {}", read_1.display(), read_2.display()),
        true,
    )?;
    stream.finish()?;
    Ok(vec![cr1, cr2])
}

/// [`process_pe_chunk_combined`], with the converted mates streamed through FIFOs.
///
/// Returns an empty vector: there is nothing on disk for the caller to delete.
#[allow(clippy::too_many_arguments)]
fn process_pe_chunk_combined_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    opts: &convert::ConvertOptions,
    k1: convert::ConvKind,
    k2: convert::ConvKind,
    select_fn: SelectFnPe,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    let sources = [
        stream::ConvSource {
            input: read_1.to_path_buf(),
            shape: stream::ConvShape::Plain(k1),
            id_suffix: convert::pe_id_suffix(1)?,
        },
        stream::ConvSource {
            input: read_2.to_path_buf(),
            shape: stream::ConvShape::Plain(k2),
            id_suffix: convert::pe_id_suffix(2)?,
        },
    ];
    let combined_opts = combined_aligner_options(config);
    let specs = [InstanceSpec {
        options: &combined_opts,
        index: combined_basename(config)?,
    }];
    with_streamed_conversion(config, opts, &sources, &[0, 1], true, |streamed| {
        run_pe_streamed_combined(config, &specs, streamed, |streams| {
            drive_merge_combined_pe(
                read_1,
                read_2,
                &mut streams[0],
                config,
                genome,
                refid,
                config.dovetail,
                select_fn,
                sinks,
                counters,
            )
        })
    })?;
    Ok(Vec::new())
}

/// A temp file removed when this guard drops, on success and on every error path.
struct RemoveOnDrop(PathBuf);

impl Drop for RemoveOnDrop {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// A streamed sequential run's pass-1 spill ([`stream::spill_name`]), created empty
/// so a bad `--temp_dir` or name fails before pass 1 loads the index.
fn streamed_spill(
    config: &RunConfig,
    input: &Path,
    opts: &convert::ConvertOptions,
) -> Result<RemoveOnDrop> {
    let fasta = matches!(config.format, ReadFormat::FastA);
    let mut plain = opts.clone();
    plain.gzip = false;
    let converted = convert::converted_name(
        input,
        &plain,
        convert::file_base_for(convert::ConvKind::Ct),
        fasta,
    )?;
    let path = PathBuf::from(format!(
        "{}{}",
        convert::temp_dir_prefix(&config.output.temp_dir)?,
        stream::spill_name(&converted)
    ));
    File::create(&path).map_err(|e| {
        AlignerError::Validation(format!(
            "cannot create the pass-1 spill {}: {e}",
            path.display()
        ))
    })?;
    Ok(RemoveOnDrop(path))
}

/// [`process_se_chunk_combined_nondir`], with both converted streams sent through FIFOs.
#[allow(clippy::too_many_arguments)]
fn process_se_chunk_combined_nondir_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    use convert::ConvKind::{Ct, Ga};
    let sources = [
        stream::ConvSource::plain(input, Ct, b""),
        stream::ConvSource::plain(input, Ga, b""),
    ];
    let combined_opts = combined_aligner_options(config);
    let index = combined_basename(config)?;
    let spec = || InstanceSpec {
        options: &combined_opts,
        index,
    };
    with_streamed_conversion(config, opts, &sources, &[0, 1], false, |streamed| {
        run_se_streamed_combined(config, &[spec(), spec()], streamed, |streams| {
            let [ct, ga] = streams else {
                unreachable!("two instances were spawned")
            };
            drive_merge_combined_nondir(input, ct, ga, config, genome, refid, sinks, counters)
        })
    })?;
    Ok(Vec::new())
}

/// [`process_se_chunk_combined_nondir_sequential`], with each pass's converted reads
/// sent through a FIFO; only the pass-1 spill reaches the disk.
#[allow(clippy::too_many_arguments)]
fn process_se_chunk_combined_nondir_sequential_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    use convert::ConvKind::{Ct, Ga};
    let combined_opts = combined_aligner_options(config);
    let specs = [InstanceSpec {
        options: &combined_opts,
        index: combined_basename(config)?,
    }];
    let spill = streamed_spill(config, input, opts)?;
    // Pass 1's child is reaped and its conversion joined before pass 2 is spawned.
    let pass1 = [stream::ConvSource::plain(input, Ct, b"")];
    let spilled = with_streamed_conversion(config, opts, &pass1, &[0], false, |streamed| {
        run_se_streamed_combined(config, &specs, streamed, |streams| {
            spill_stream_to_file(&mut streams[0], &spill.0)
        })
    })?;
    eprintln!(
        "Sequential combined-index: spilled {spilled} pass-1 (C->T) alignment lines to {} and freed \
         the combined index before the G->A pass",
        spill.0.display()
    );
    let read_file = input.to_string_lossy();
    let pass2 = [stream::ConvSource::plain(input, Ga, b"")];
    with_streamed_conversion(config, opts, &pass2, &[0], false, |streamed| {
        run_se_streamed_combined(config, &specs, streamed, |streams| {
            let mut ct_file_stream = FileSamStream::open(&spill.0)?;
            drive_merge_combined_nondir(
                input,
                &mut ct_file_stream,
                &mut streams[0],
                config,
                genome,
                refid,
                sinks,
                counters,
            )?;
            check_merged([(None, ct_file_stream.stopped_at())], &read_file, false)
                .map_err(|e| stream::with_wrapper_hint(e, streamed.gzipped(), false))
        })
    })?;
    Ok(Vec::new())
}

/// [`process_se_chunk_combined_nondir_tagged`], with the tagged reads sent through a FIFO.
#[allow(clippy::too_many_arguments)]
fn process_se_chunk_combined_nondir_tagged_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    input: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut Sinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    let sources = [stream::ConvSource::tagged(
        input,
        convert::ConvKind::Ct,
        b"",
    )];
    let combined_opts = combined_aligner_options(config);
    let specs = [InstanceSpec {
        options: &combined_opts,
        index: combined_basename(config)?,
    }];
    with_streamed_conversion(config, opts, &sources, &[0], false, |streamed| {
        run_se_streamed_combined(config, &specs, streamed, |streams| {
            drive_merge_combined_nondir_tagged(
                input,
                &mut streams[0],
                config,
                genome,
                refid,
                sinks,
                counters,
            )
        })
    })?;
    Ok(Vec::new())
}

/// [`process_pe_chunk_combined_nondir`], with all four converted mates sent through FIFOs.
#[allow(clippy::too_many_arguments)]
fn process_pe_chunk_combined_nondir_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    use convert::ConvKind::{Ct, Ga};
    let (s1, s2) = (convert::pe_id_suffix(1)?, convert::pe_id_suffix(2)?);
    let sources = [
        stream::ConvSource::plain(read_1, Ct, s1),
        stream::ConvSource::plain(read_2, Ga, s2),
        stream::ConvSource::plain(read_1, Ga, s1),
        stream::ConvSource::plain(read_2, Ct, s2),
    ];
    let combined_opts = combined_aligner_options(config);
    let index = combined_basename(config)?;
    let spec = || InstanceSpec {
        options: &combined_opts,
        index,
    };
    with_streamed_conversion(config, opts, &sources, &[0, 1, 2, 3], true, |streamed| {
        run_pe_streamed_combined(config, &[spec(), spec()], streamed, |streams| {
            let [ct, ga] = streams else {
                unreachable!("two instances were spawned")
            };
            drive_merge_combined_pe_nondir(
                read_1,
                read_2,
                ct,
                ga,
                config,
                genome,
                refid,
                config.dovetail,
                sinks,
                counters,
            )
        })
    })?;
    Ok(Vec::new())
}

/// [`process_pe_chunk_combined_nondir_sequential`], with each pass's converted mates
/// sent through FIFOs; only the pass-1 spill reaches the disk.
#[allow(clippy::too_many_arguments)]
fn process_pe_chunk_combined_nondir_sequential_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    use convert::ConvKind::{Ct, Ga};
    let (s1, s2) = (convert::pe_id_suffix(1)?, convert::pe_id_suffix(2)?);
    let combined_opts = combined_aligner_options(config);
    let specs = [InstanceSpec {
        options: &combined_opts,
        index: combined_basename(config)?,
    }];
    let spill = streamed_spill(config, read_1, opts)?;
    // Pass 1's child is reaped and its conversion joined before pass 2 is spawned.
    let pass1 = [
        stream::ConvSource::plain(read_1, Ct, s1),
        stream::ConvSource::plain(read_2, Ga, s2),
    ];
    let spilled = with_streamed_conversion(config, opts, &pass1, &[0, 1], true, |streamed| {
        run_pe_streamed_combined(config, &specs, streamed, |streams| {
            spill_pe_stream_to_file(&mut streams[0], &spill.0)
        })
    })?;
    eprintln!(
        "Sequential combined-index: spilled {spilled} pass-1 (C->T) alignment pairs to {} and freed \
         the combined index before the G->A pass",
        spill.0.display()
    );
    let pair_label = format!("{} and {}", read_1.display(), read_2.display());
    let pass2 = [
        stream::ConvSource::plain(read_1, Ga, s1),
        stream::ConvSource::plain(read_2, Ct, s2),
    ];
    with_streamed_conversion(config, opts, &pass2, &[0, 1], true, |streamed| {
        run_pe_streamed_combined(config, &specs, streamed, |streams| {
            let mut ct_file_stream = PairedFileSamStream::open(&spill.0)?;
            drive_merge_combined_pe_nondir(
                read_1,
                read_2,
                &mut ct_file_stream,
                &mut streams[0],
                config,
                genome,
                refid,
                config.dovetail,
                sinks,
                counters,
            )?;
            check_merged([(None, ct_file_stream.stopped_at())], &pair_label, true)
                .map_err(|e| stream::with_wrapper_hint(e, streamed.gzipped(), true))
        })
    })?;
    Ok(Vec::new())
}

/// [`process_pe_chunk_combined_nondir_tagged`], with both tagged mates sent through FIFOs.
#[allow(clippy::too_many_arguments)]
fn process_pe_chunk_combined_nondir_tagged_streamed(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    use convert::ConvKind::{Ct, Ga};
    let sources = [
        stream::ConvSource::tagged(read_1, Ct, convert::pe_id_suffix(1)?),
        stream::ConvSource::tagged(read_2, Ga, convert::pe_id_suffix(2)?),
    ];
    let combined_opts = combined_aligner_options(config);
    let specs = [InstanceSpec {
        options: &combined_opts,
        index: combined_basename(config)?,
    }];
    with_streamed_conversion(config, opts, &sources, &[0, 1], true, |streamed| {
        run_pe_streamed_combined(config, &specs, streamed, |streams| {
            drive_merge_combined_pe_nondir_tagged(
                read_1,
                read_2,
                &mut streams[0],
                config,
                genome,
                refid,
                config.dovetail,
                sinks,
                counters,
            )
        })
    })?;
    Ok(Vec::new())
}

/// Re-read both original read files in lockstep and, per pair, gather the combined PE
/// stream's `-k` group (consecutive same-`seq_id` [`SamPair`]s — Bowtie 2 emits a
/// pair's k alignments contiguously), run the provided `select_fn` (`combined::select_pe`
/// for directional, `combined::select_pe_pbat` for pbat), and route the
/// [`DecisionPaired`] through the shared [`route_pe_decision`]. Generic over
/// [`PairedSamStream`] so it is unit-testable with a canned pair stream. Mirrors
/// [`drive_merge_combined`] (SE, also `SelectFn`-parametrized) doubled for two mates;
/// the FastQ/FastA read loop + `skip`/`upto`/`icpc`/per-mate-quality handling is copied
/// from [`drive_merge_pe`]. Parametrizing `select_fn` lets the directional + pbat
/// single-stream PE paths share this gather loop (the dual-driver back-port trap).
///
/// No desync sentinel (cf. [`drive_merge_combined`]): the whole contiguous same-id
/// run is drained in one pass, so a pair's lines cannot reappear at the head after we
/// move on; output order rests on the same Bowtie 2 `--reorder`-under-`-p` invariant
/// the faithful path relies on. A miss is one `(77,141)` pair, filtered by the selector.
#[allow(clippy::too_many_arguments)]
fn drive_merge_combined_pe<S: PairedSamStream>(
    read_1: &Path,
    read_2: &Path,
    stream: &mut S,
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    dovetail: bool,
    select_fn: SelectFnPe,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<()> {
    let mut r1 = open_reader(read_1)?;
    let mut r2 = open_reader(read_2)?;
    let fasta = matches!(config.format, ReadFormat::FastA);
    let (skip, upto, icpc) = (
        config.read_processing.skip,
        config.read_processing.upto,
        config.read_processing.icpc,
    );

    let (mut id1, mut seq1, mut plus1, mut qual1) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let (mut id2, mut seq2, mut plus2, mut qual2) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut count: u64 = 0;
    loop {
        for v in [
            &mut id1, &mut seq1, &mut plus1, &mut qual1, &mut id2, &mut seq2, &mut plus2,
            &mut qual2,
        ] {
            v.clear();
        }
        let n_id1 = r1.read_until(b'\n', &mut id1)?;
        let n_seq1 = r1.read_until(b'\n', &mut seq1)?;
        if !fasta {
            let _ = r1.read_until(b'\n', &mut plus1)?;
            let _ = r1.read_until(b'\n', &mut qual1)?;
        }
        let n_id2 = r2.read_until(b'\n', &mut id2)?;
        let n_seq2 = r2.read_until(b'\n', &mut seq2)?;
        if !fasta {
            let _ = r2.read_until(b'\n', &mut plus2)?;
            let _ = r2.read_until(b'\n', &mut qual2)?;
        }
        let incomplete = if fasta {
            n_id1 == 0 || n_seq1 == 0 || n_id2 == 0 || n_seq2 == 0
        } else {
            n_id1 == 0
                || n_seq1 == 0
                || qual1.is_empty()
                || n_id2 == 0
                || n_seq2 == 0
                || qual2.is_empty()
        };
        if incomplete {
            break;
        }
        count += 1;
        if let Some(s) = skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = upto
            && u > 0
            && count > u
        {
            break;
        }
        counters.sequences_count += 1;

        let id1_fixed = convert::fix_id(convert::chomp_newline(&id1), icpc);
        let id2_fixed = convert::fix_id(convert::chomp_newline(&id2), icpc);
        let id_prefix: &[u8] = if fasta { b">" } else { b"@" };
        let identifier =
            String::from_utf8_lossy(id1_fixed.strip_prefix(id_prefix).unwrap_or(&id1_fixed))
                .into_owned();
        let id2_stripped =
            String::from_utf8_lossy(id2_fixed.strip_prefix(id_prefix).unwrap_or(&id2_fixed))
                .into_owned();
        let seq1_uc: Vec<u8> = convert::chomp_newline(&seq1).to_ascii_uppercase();
        let seq2_uc: Vec<u8> = convert::chomp_newline(&seq2).to_ascii_uppercase();
        let qual1_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq1_uc.len()]
        } else {
            convert::chomp_newline(&qual1).to_vec()
        };
        let qual2_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq2_uc.len()]
        } else {
            convert::chomp_newline(&qual2).to_vec()
        };
        let s1 = String::from_utf8_lossy(&seq1_uc).into_owned();
        let s2 = String::from_utf8_lossy(&seq2_uc).into_owned();

        // Gather this pair's `-k` group: all consecutive same-`seq_id` pairs.
        let mut pairs: Vec<crate::aligner::align::SamPair> = Vec::new();
        while stream
            .current_pair()
            .is_some_and(|p| p.seq_id == identifier)
        {
            pairs.push(stream.current_pair().unwrap().clone());
            stream.advance_pair()?;
        }

        let decision = select_fn(&pairs, &s1, &s2, config.score_model, counters)?;
        route_pe_decision(
            decision,
            &identifier,
            &id2_stripped,
            &seq1_uc,
            &seq2_uc,
            &qual1_bytes,
            &qual2_bytes,
            &seq1,
            &plus1,
            &seq2,
            &plus2,
            fasta,
            genome,
            refid,
            dovetail,
            config,
            sinks,
            counters,
        )?;
    }
    Ok(())
}

// ===========================================================================
// `--combined_index` (v2.x) paired-end NON-DIRECTIONAL path (parallel model (a)).
// Opt-in, never-silent, concordance-gated (NOT byte-identical). TWO both-strands
// Bowtie 2 PE passes over the combined CT+GA index — C→T-converted reads
// (`-1 C→T_R1 -2 G→A_R2` → OT/OB) + G→A-converted reads (`-1 G→A_R1 -2 C→T_R2` →
// CTOT/CTOB) — unioned per read pair → `combined::select_pe_nondir` → the shared
// `route_pe_decision`. PLAN 06102026 phase 3. Mirrors the SE non-dir block
// (run_se_combined_nondir / process_se_chunk_combined_nondir /
// drive_merge_combined_nondir / select_and_route_se_nondir) doubled for two mates,
// reusing the Phase-2 `select_core_pe` (4-slot-ready) + `route_pe_decision` unchanged.
// ===========================================================================

/// PE combined-index pipeline, **non-directional** (single-core, parallel model (a)).
/// Mirrors [`run_pe_combined`] but drives TWO both-strands PE passes
/// ([`process_pe_chunk_combined_nondir`]); the report prints the 4-strand split
/// (`directional=false`).
fn run_pe_combined_nondir(config: &RunConfig, mates1: &[String], mates2: &[String]) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, &config.command_line);
    // Non-directional → the report prints the 4-strand (OT/OB/CTOT/CTOB) split.
    let directional = false;
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();
    let combined_opts = combined_aligner_options(config);

    if let Some(combined_basename) = &config.genome.combined_index_basename {
        eprintln!(
            ">>> Combined-index mode, paired-end NON-DIRECTIONAL (concordance-gated \
             — NOT byte-identical to the faithful 4-instance path): two both-strands {} passes \
             (C->T + G->A reads) over {} (-k 2), unioned per pair <<<",
            config.aligner.name(),
            combined_basename.display()
        );
    }
    if config.ambig_bam {
        eprintln!(
            "Note: combined-index mode does not populate --ambig_bam records in this phase \
             (ambiguous reads are still written to --ambiguous/--unmapped if requested)."
        );
    }

    for (read_1, read_2) in mates1.iter().zip(mates2) {
        let bam_path =
            derive_output_path(read_1, config, &format!("_bismark_{tok}_pe.bam"), "_pe.bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_pe_sinks(read_1, read_2, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_1,
            config,
            &format!("_bismark_{tok}_PE_report.txt"),
            "_PE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_1,
                sequence_file2: Some(read_2),
                genome_folder: &genome_folder,
                aligner_options: &combined_opts,
                aligner: config.aligner,
                library: config.library,
            },
        )?;
        writeln!(
            report,
            "Combined-index mode, non-directional (concordance-gated; NOT \
             byte-identical to the faithful 4-instance per-strand path)"
        )?;

        let mut counters = Counters::default();
        let converted = process_pe_chunk_combined_nondir(
            config,
            &genome,
            &refid,
            Path::new(read_1),
            Path::new(read_2),
            &opts,
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_paired_ends(&mut report, &counters, directional)?;
        writeln!(
            report,
            "Spurious alignments discarded (combined-index; wrong sub-genome for the orientation):\t{}",
            counters.combined_spurious_count
        )?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;
        sinks.finish()?;
        staging::commit()?;

        // Per-mode temp cleanup: the 4 converted files (R1/R2 × C→T/G→A).
        for cr in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }
        eprintln!("{}", counters_summary_pe(read_1, read_2, &counters));
    }
    Ok(())
}

/// Convert the 4 `(mate,kind)` files the non-dir two-pass model needs and spawn TWO
/// both-strands PE instances over the combined index with `-k 2`: **pass 1 (C→T reads)**
/// `-1 (R1,Ct) -2 (R2,Ga)` → OT/OB, **pass 2 (G→A reads)** `-1 (R1,Ga) -2 (R2,Ct)` →
/// CTOT/CTOB (the `pe_instance_plan` NonDirectional layout, collapsed to two both-strands
/// passes). Drive the per-pair UNION classify→select→route. Returns the 4 converted temp
/// files for cleanup. Mirrors [`process_se_chunk_combined_nondir`] doubled. The two
/// passes run concurrently → ~2× the combined index resident (model (a)'s RAM cost — the
/// number Phase 3 measures to gate Phase 6).
#[allow(clippy::too_many_arguments)]
fn process_pe_chunk_combined_nondir(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    if config.stream_converted.enabled {
        return process_pe_chunk_combined_nondir_streamed(
            config, genome, refid, read_1, read_2, opts, sinks, counters,
        );
    }
    let bt2 = &config.detected_aligner.path;
    let fasta = matches!(config.format, ReadFormat::FastA);
    let td = &config.output.temp_dir;

    // 4 converted files: pass 1 = (R1 C→T, R2 G→A); pass 2 = (R1 G→A, R2 C→T).
    let [r1_ct, r2_ga, r1_ga, r2_ct]: [convert::ConvertedReads; 4] = convert_pe_pair(
        fasta,
        read_1,
        read_2,
        td,
        opts,
        &[
            (1, convert::ConvKind::Ct),
            (2, convert::ConvKind::Ga),
            (1, convert::ConvKind::Ga),
            (2, convert::ConvKind::Ct),
        ],
    )?
    .try_into()
    .map_err(|_| AlignerError::Validation("internal: expected 4 converted files".into()))?;
    for (cr, src) in [
        (&r1_ct, read_1),
        (&r2_ga, read_2),
        (&r1_ga, read_1),
        (&r2_ct, read_2),
    ] {
        eprintln!(
            "Created {} converted version of {} -> {} ({} sequences)",
            conv_label(&cr.name),
            src.display(),
            cr.path.display(),
            cr.count
        );
    }

    let combined_basename = config
        .genome
        .combined_index_basename
        .as_ref()
        .ok_or_else(|| {
            AlignerError::Validation(
                "internal error: --combined_index reached alignment without a combined index"
                    .into(),
            )
        })?;
    let combined_opts = combined_aligner_options(config);

    // Two both-strands PE passes (`Orientation::Both` → no --norc/--nofw), differing only
    // by the converted-read inputs: ct_stream = C→T reads (→ OT/OB), ga_stream = G→A reads
    // (→ CTOT/CTOB). Two concurrent subprocesses → ~2× the combined index resident.
    let mut ct_stream = PairedAlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &r1_ct.path,
        &r2_ga.path,
    )?;
    let mut ga_stream = PairedAlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &r1_ga.path,
        &r2_ct.path,
    )?;
    let dovetail = config.dovetail;
    drive_merge_combined_pe_nondir(
        read_1,
        read_2,
        &mut ct_stream,
        &mut ga_stream,
        config,
        genome,
        refid,
        dovetail,
        sinks,
        counters,
    )?;
    check_merged(
        [
            (ct_stream.exit_failure(), ct_stream.stopped_at()),
            (ga_stream.exit_failure(), ga_stream.stopped_at()),
        ],
        &format!("{} and {}", read_1.display(), read_2.display()),
        true,
    )?;
    ct_stream.finish()?;
    ga_stream.finish()?;
    Ok(vec![r1_ct, r2_ga, r1_ga, r2_ct])
}

/// Never-silent desync check for one pass of the non-directional PE two-stream gather:
/// the pass's current head pair (if any) MUST belong to `identifier` (keyed on
/// `SamPair::seq_id`, the `/1`-stripped id — NOT `qname`). A `None` head (the pass is at
/// EOF / already past this read) is in-sync. Fails loud on a mismatch — the two-stream
/// gather has a larger blast radius than the directional single stream, so a desync from
/// the re-read input dies rather than silently mis-pairs every downstream read. Extracted
/// from [`drive_merge_combined_pe_nondir`] so it is unit-testable without a `PeSinks` mock.
fn assert_pe_pass_in_sync(
    head: Option<&crate::aligner::align::SamPair>,
    identifier: &str,
    pass: &str,
) -> Result<()> {
    if let Some(p) = head
        && p.seq_id != identifier
    {
        return Err(AlignerError::Validation(format!(
            "Combined non-directional PE desync: {pass} pass stream head is '{}' but expected '{identifier}'",
            p.seq_id
        )));
    }
    Ok(())
}

/// Re-read both original read files in lockstep and, per pair, gather the C→T pass's
/// `-k 2` `SamPair` run AND the G→A pass's run (each a contiguous same-`seq_id` group),
/// union-select ([`combined::select_pe_nondir`]), and route through the shared
/// [`route_pe_decision`]. Generic over TWO [`PairedSamStream`] params (mirrors the SE
/// non-dir `<C, G>` — so a future Phase-6 sequential PE variant can pass a file-backed
/// stream for one pass). Mirrors [`drive_merge_combined_nondir`] doubled; the read loop is
/// copied from [`drive_merge_combined_pe`].
#[allow(clippy::too_many_arguments)]
fn drive_merge_combined_pe_nondir<C: PairedSamStream, G: PairedSamStream>(
    read_1: &Path,
    read_2: &Path,
    ct_stream: &mut C,
    ga_stream: &mut G,
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    dovetail: bool,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<()> {
    let mut r1 = open_reader(read_1)?;
    let mut r2 = open_reader(read_2)?;
    let fasta = matches!(config.format, ReadFormat::FastA);
    let (skip, upto, icpc) = (
        config.read_processing.skip,
        config.read_processing.upto,
        config.read_processing.icpc,
    );

    let (mut id1, mut seq1, mut plus1, mut qual1) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let (mut id2, mut seq2, mut plus2, mut qual2) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut count: u64 = 0;
    loop {
        for v in [
            &mut id1, &mut seq1, &mut plus1, &mut qual1, &mut id2, &mut seq2, &mut plus2,
            &mut qual2,
        ] {
            v.clear();
        }
        let n_id1 = r1.read_until(b'\n', &mut id1)?;
        let n_seq1 = r1.read_until(b'\n', &mut seq1)?;
        if !fasta {
            let _ = r1.read_until(b'\n', &mut plus1)?;
            let _ = r1.read_until(b'\n', &mut qual1)?;
        }
        let n_id2 = r2.read_until(b'\n', &mut id2)?;
        let n_seq2 = r2.read_until(b'\n', &mut seq2)?;
        if !fasta {
            let _ = r2.read_until(b'\n', &mut plus2)?;
            let _ = r2.read_until(b'\n', &mut qual2)?;
        }
        let incomplete = if fasta {
            n_id1 == 0 || n_seq1 == 0 || n_id2 == 0 || n_seq2 == 0
        } else {
            n_id1 == 0
                || n_seq1 == 0
                || qual1.is_empty()
                || n_id2 == 0
                || n_seq2 == 0
                || qual2.is_empty()
        };
        if incomplete {
            break;
        }
        count += 1;
        if let Some(s) = skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = upto
            && u > 0
            && count > u
        {
            break;
        }
        counters.sequences_count += 1;

        let id1_fixed = convert::fix_id(convert::chomp_newline(&id1), icpc);
        let id2_fixed = convert::fix_id(convert::chomp_newline(&id2), icpc);
        let id_prefix: &[u8] = if fasta { b">" } else { b"@" };
        let identifier =
            String::from_utf8_lossy(id1_fixed.strip_prefix(id_prefix).unwrap_or(&id1_fixed))
                .into_owned();
        let id2_stripped =
            String::from_utf8_lossy(id2_fixed.strip_prefix(id_prefix).unwrap_or(&id2_fixed))
                .into_owned();
        let seq1_uc: Vec<u8> = convert::chomp_newline(&seq1).to_ascii_uppercase();
        let seq2_uc: Vec<u8> = convert::chomp_newline(&seq2).to_ascii_uppercase();
        let qual1_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq1_uc.len()]
        } else {
            convert::chomp_newline(&qual1).to_vec()
        };
        let qual2_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq2_uc.len()]
        } else {
            convert::chomp_newline(&qual2).to_vec()
        };
        let s1 = String::from_utf8_lossy(&seq1_uc).into_owned();
        let s2 = String::from_utf8_lossy(&seq2_uc).into_owned();

        // Never-silent desync guard (mirror `drive_merge_combined_nondir`): each pass
        // emits ≥1 pair per input pair (a `-k` run OR one `(77,141)` miss), both converted
        // from the same reads in the same order with the same skip/upto → each stream's
        // head pair MUST be this read pair (keyed on `SamPair::seq_id`). Die loud on
        // desync — the two-stream PE gather has a larger blast radius than Phase-2's
        // single stream. (Extracted to `assert_pe_pass_in_sync` so it's unit-testable.)
        assert_pe_pass_in_sync(ct_stream.current_pair(), &identifier, "C->T")?;
        assert_pe_pass_in_sync(ga_stream.current_pair(), &identifier, "G->A")?;

        // Drain BOTH passes' contiguous same-`seq_id` pair runs (incl. a lone `(77,141)`
        // miss — filtered by `select_pe_nondir`). Draining both before advancing keeps the
        // streams in lockstep with the re-read input.
        let mut ct_pairs: Vec<crate::aligner::align::SamPair> = Vec::new();
        while ct_stream
            .current_pair()
            .is_some_and(|p| p.seq_id == identifier)
        {
            ct_pairs.push(ct_stream.current_pair().unwrap().clone());
            ct_stream.advance_pair()?;
        }
        let mut ga_pairs: Vec<crate::aligner::align::SamPair> = Vec::new();
        while ga_stream
            .current_pair()
            .is_some_and(|p| p.seq_id == identifier)
        {
            ga_pairs.push(ga_stream.current_pair().unwrap().clone());
            ga_stream.advance_pair()?;
        }

        select_and_route_pe_nondir(
            &ct_pairs,
            &ga_pairs,
            &identifier,
            &id2_stripped,
            &s1,
            &s2,
            &seq1_uc,
            &seq2_uc,
            &qual1_bytes,
            &qual2_bytes,
            &seq1,
            &plus1,
            &seq2,
            &plus2,
            fasta,
            genome,
            refid,
            dovetail,
            config,
            sinks,
            counters,
        )?;
    }
    Ok(())
}

/// Shared per-pair tail of the non-directional PE combined driver: union-select the
/// C→T-pass + G→A-pass pair groups ([`combined::select_pe_nondir`]) and route the
/// [`DecisionPaired`] through the byte-frozen [`route_pe_decision`]. Extracted (one
/// caller today) so a future Phase-6 PE sequential/single-pass driver reuses the SAME
/// select+route contract (the dual-driver back-port trap). Mirrors
/// [`select_and_route_se_nondir`].
#[allow(clippy::too_many_arguments)]
fn select_and_route_pe_nondir(
    ct_pairs: &[crate::aligner::align::SamPair],
    ga_pairs: &[crate::aligner::align::SamPair],
    identifier: &str,
    id2_stripped: &str,
    s1: &str,
    s2: &str,
    seq1_uc: &[u8],
    seq2_uc: &[u8],
    qual1_bytes: &[u8],
    qual2_bytes: &[u8],
    seq1: &[u8],
    plus1: &[u8],
    seq2: &[u8],
    plus2: &[u8],
    fasta: bool,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    dovetail: bool,
    config: &RunConfig,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<()> {
    let decision =
        combined::select_pe_nondir(ct_pairs, ga_pairs, s1, s2, config.score_model, counters)?;
    route_pe_decision(
        decision,
        identifier,
        id2_stripped,
        seq1_uc,
        seq2_uc,
        qual1_bytes,
        qual2_bytes,
        seq1,
        plus1,
        seq2,
        plus2,
        fasta,
        genome,
        refid,
        dovetail,
        config,
        sinks,
        counters,
    )
}

/// Write a pair's two records to the routed `_1`/`_2` aux files (Perl 2649–2674).
/// FastQ = `@<id>\n<orig non-uc seq>\n<verbatim + line><qual>\n`; FastA = 2-line
/// `>id\nseq` (the `+`/qual args are ignored — Phase 9a).
#[allow(clippy::too_many_arguments)]
fn write_pe_aux(
    route1: Option<&mut AuxWriter>,
    route2: Option<&mut AuxWriter>,
    fasta: bool,
    id1: &str,
    id2: &str,
    seq1: &[u8],
    plus1: &[u8],
    qual1: &[u8],
    seq2: &[u8],
    plus2: &[u8],
    qual2: &[u8],
) -> Result<()> {
    if let Some(w) = route1 {
        let s = convert::chomp_newline(seq1).to_vec();
        write_se_aux_record(w, fasta, id1.as_bytes(), &s, plus1, qual1)?;
    }
    if let Some(w) = route2 {
        let s = convert::chomp_newline(seq2).to_vec();
        write_se_aux_record(w, fasta, id2.as_bytes(), &s, plus2, qual2)?;
    }
    Ok(())
}

/// Append the per-run never-silent notice for `--add_barcode`/`--add_umi` reads
/// whose QNAME lacked the expected field (tag omitted). A non-zero count implies
/// the flag was set, so no config is needed. STDERR only — never the byte-gated
/// report. Emitted from the end-of-run mapping summary, which every driver
/// (single-core SE/PE and the `--multicore` merge) funnels through.
fn push_barcode_umi_notice(s: &mut String, c: &Counters, unit: &str) {
    if c.add_barcode_missing > 0 {
        s.push_str(&format!(
            "\nWARNING: --add_barcode set, but {} {unit} had an empty barcode field \
             (QNAME field 0) — CB tag omitted",
            c.add_barcode_missing
        ));
    }
    if c.add_umi_missing > 0 {
        s.push_str(&format!(
            "\nWARNING: --add_umi set, but {} {unit} had an empty UMI field \
             (QNAME field 1) — UR tag omitted",
            c.add_umi_missing
        ));
    }
}

fn counters_summary_pe(read_1: &str, read_2: &str, c: &Counters) -> String {
    let mut s = format!(
        "Mapping summary for {read_1} / {read_2}:\n\
           sequence pairs analysed:  {}\n\
           unique best alignments:   {}\n\
           no alignment found:       {}\n\
           ambiguous (unsuitable):   {}\n\
           directional-rejected:     {}\n\
           could-not-extract genomic:{}\n\
           strand OT/CTOB/CTOT/OB:   {}/{}/{}/{}",
        c.sequences_count,
        c.unique_best_alignment_count,
        c.no_single_alignment_found,
        c.unsuitable_sequence_count,
        c.alignments_rejected_count,
        c.genomic_sequence_could_not_be_extracted_count,
        c.ct_ga_ct_count,
        c.ga_ct_ga_count,
        c.ga_ct_ct_count,
        c.ct_ga_ga_count,
    );
    push_barcode_umi_notice(&mut s, c, "read pair(s)");
    s
}

fn counters_summary(read_file: &str, c: &Counters) -> String {
    let mut s = format!(
        "Mapping summary for {read_file}:\n\
           sequences analysed:       {}\n\
           unique best alignments:   {}\n\
           no alignment found:       {}\n\
           ambiguous (unsuitable):   {}\n\
           directional-rejected:     {}\n\
           could-not-extract genomic:{}\n\
           strand OT/OB/CTOT/CTOB:   {}/{}/{}/{}",
        c.sequences_count,
        c.unique_best_alignment_count,
        c.no_single_alignment_found,
        c.unsuitable_sequence_count,
        c.alignments_rejected_count,
        c.genomic_sequence_could_not_be_extracted_count,
        c.ct_ct_count,
        c.ct_ga_count,
        c.ga_ct_count,
        c.ga_ga_count,
    );
    push_barcode_umi_notice(&mut s, c, "read(s)");
    s
}

// ===========================================================================
// `--combined_index` (v2.x) paired-end NON-DIRECTIONAL **low-RAM variants** (PLAN
// 06102026 phase 6). Both cut model (a)'s two-co-resident-index peak RSS (~15.71 GB)
// to ~half (one index resident at a time). NON-DIRECTIONAL + Bowtie 2-only (the config
// guard enforces both). PE analogs of the shipped SE variants:
//   1. SEQUENTIAL (`run_pe_combined_nondir_sequential`) — the FAITHFUL model: run model
//      (a)'s two both-strands PE passes one at a time (pass 1 spills + EXITS, freeing the
//      index, before pass 2 spawns), replaying pass 1 from disk. BYTE-IDENTICAL to model
//      (a) (the aligner's output for a pass is independent of *when* it runs; both feed
//      the SAME untagged converted files). PE analog of SE #959.
//   2. SINGLE-PASS model (b) (below) — ONE PE pass over conversion-TAGGED interleaved
//      reads. NON-FAITHFUL (the qname tag perturbs Bowtie 2's read-name RNG). PE analog
//      of SE #958.
// Both reuse the byte-frozen `drive_merge_combined_pe_nondir` (already generic over two
// `PairedSamStream`s — Phase-3 foresight) / `select_pe_nondir` / `select_and_route_pe_
// nondir` / `route_pe_decision` unchanged. Only the GATHER differs.
// ===========================================================================

/// PE combined-index pipeline, **non-directional SEQUENTIAL** (faithful low-RSS variant).
/// Mirrors [`run_pe_combined_nondir`] (parallel model (a)) but with the sequential
/// banner/marker + [`process_pe_chunk_combined_nondir_sequential`]. BYTE-IDENTICAL to
/// model (a) — its BAM gate is "same md5 as model (a)" + the RSS measurement, NOT a fresh
/// accuracy gate (see the section header / the PLAN assumptions).
fn run_pe_combined_nondir_sequential(
    config: &RunConfig,
    mates1: &[String],
    mates2: &[String],
) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, &config.command_line);
    // Non-directional → the report prints the 4-strand (OT/OB/CTOT/CTOB) split.
    let directional = false;
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();
    let combined_opts = combined_aligner_options(config);

    if let Some(combined_basename) = &config.genome.combined_index_basename {
        eprintln!(
            ">>> Combined-index mode, paired-end NON-DIRECTIONAL SEQUENTIAL (concordance-gated — \
             BAM byte-identical to the --combined_index_parallel model (a), \
             NOT to the faithful 4-instance path; the default since #1018): two both-strands {} PE \
             passes (C->T then G->A reads) over {} (-k 2) run ONE AT A TIME — pass 1 exits before \
             pass 2 starts, so one combined index is resident at a time (~half the peak RSS; wall \
             depends on the genome/core budget), unioned per pair <<<",
            config.aligner.name(),
            combined_basename.display()
        );
    }
    if config.ambig_bam {
        eprintln!(
            "Note: combined-index mode does not populate --ambig_bam records in this phase \
             (ambiguous reads are still written to --ambiguous/--unmapped if requested)."
        );
    }

    for (read_1, read_2) in mates1.iter().zip(mates2) {
        let bam_path =
            derive_output_path(read_1, config, &format!("_bismark_{tok}_pe.bam"), "_pe.bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_pe_sinks(read_1, read_2, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_1,
            config,
            &format!("_bismark_{tok}_PE_report.txt"),
            "_PE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_1,
                sequence_file2: Some(read_2),
                genome_folder: &genome_folder,
                aligner_options: &combined_opts,
                aligner: config.aligner,
                library: config.library,
            },
        )?;
        // Never-silent: mark the report as combined-index non-directional SEQUENTIAL.
        writeln!(
            report,
            "Combined-index mode, non-directional SEQUENTIAL (concordance-gated; \
             BAM byte-identical to the --combined_index_parallel model (a), one index resident at a \
             time; NOT byte-identical to the faithful 4-instance per-strand path; the default since #1018)"
        )?;

        let mut counters = Counters::default();
        let converted = process_pe_chunk_combined_nondir_sequential(
            config,
            &genome,
            &refid,
            Path::new(read_1),
            Path::new(read_2),
            &opts,
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_paired_ends(&mut report, &counters, directional)?;
        writeln!(
            report,
            "Spurious alignments discarded (combined-index; wrong sub-genome for the orientation):\t{}",
            counters.combined_spurious_count
        )?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;
        sinks.finish()?;
        staging::commit()?;

        for cr in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }
        eprintln!("{}", counters_summary_pe(read_1, read_2, &counters));
    }
    Ok(())
}

/// Convert the 4 `(mate,kind)` files model (a) needs (the SAME untagged files, so
/// byte-identity holds), then run the two both-strands PE passes SEQUENTIALLY: spawn
/// **pass 1 (C→T reads)** `-1 (R1,Ct) -2 (R2,Ga)`, **spill its pairs to a temp file and
/// `finish()` it** (its Bowtie 2 exits → the combined index is freed), THEN spawn
/// **pass 2 (G→A reads)** `-1 (R1,Ga) -2 (R2,Ct)` and drive the per-pair union with pass
/// 1 replayed from disk ([`PairedFileSamStream`]) against the live pass-2 stream — via the
/// byte-frozen (Phase-3-widened) [`drive_merge_combined_pe_nondir`]. ONE combined index
/// resident at a time (the ~−50% RSS win vs model (a)'s two co-resident loads). Returns
/// the 4 converted temp files for cleanup (the pass-1 spill is deleted here). The PE
/// analog of [`process_se_chunk_combined_nondir_sequential`] doubled.
#[allow(clippy::too_many_arguments)]
fn process_pe_chunk_combined_nondir_sequential(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    if config.stream_converted.enabled {
        return process_pe_chunk_combined_nondir_sequential_streamed(
            config, genome, refid, read_1, read_2, opts, sinks, counters,
        );
    }
    let bt2 = &config.detected_aligner.path;
    let fasta = matches!(config.format, ReadFormat::FastA);
    let td = &config.output.temp_dir;

    // 4 converted files: pass 1 = (R1 C→T, R2 G→A); pass 2 = (R1 G→A, R2 C→T) — IDENTICAL
    // to parallel model (a) (`process_pe_chunk_combined_nondir`), so the alignments — and
    // thus the BAM — are byte-identical regardless of the exec model.
    let [r1_ct, r2_ga, r1_ga, r2_ct]: [convert::ConvertedReads; 4] = convert_pe_pair(
        fasta,
        read_1,
        read_2,
        td,
        opts,
        &[
            (1, convert::ConvKind::Ct),
            (2, convert::ConvKind::Ga),
            (1, convert::ConvKind::Ga),
            (2, convert::ConvKind::Ct),
        ],
    )?
    .try_into()
    .map_err(|_| AlignerError::Validation("internal: expected 4 converted files".into()))?;
    for (cr, src) in [
        (&r1_ct, read_1),
        (&r2_ga, read_2),
        (&r1_ga, read_1),
        (&r2_ct, read_2),
    ] {
        eprintln!(
            "Created {} converted version of {} -> {} ({} sequences)",
            conv_label(&cr.name),
            src.display(),
            cr.path.display(),
            cr.count
        );
    }

    let combined_basename = config
        .genome
        .combined_index_basename
        .as_ref()
        .ok_or_else(|| {
            AlignerError::Validation(
                "internal error: sequential combined non-directional path reached alignment without a combined index"
                    .into(),
            )
        })?;
    let combined_opts = combined_aligner_options(config);

    // Spill path: a sibling of the C→T `-1` converted file (already in the resolved
    // temp_dir — reusing its path sidesteps the empty default `temp_dir`).
    let mut spill_path = r1_ct.path.clone();
    let mut spill_name = spill_path.file_name().unwrap_or_default().to_os_string();
    spill_name.push(".ct_pass.sam.gz"); // BGZF-compressed (issue #1019)
    spill_path.set_file_name(spill_name);
    let _spill = RemoveOnDrop(spill_path.clone());

    // ---- PASS 1 (C→T reads → OT/OB) -----------------------------------------
    // Spawn ONE both-strands PE pass over the C→T mate files, drain it to the spill file,
    // then FINISH it — `finish()` -> `child.wait()` blocks until pass-1 Bowtie 2 EXITS,
    // freeing the combined index. THE RSS INVARIANT: pass 2 must NOT spawn before this
    // returns (the `?` also aborts here on a non-zero pass-1 exit, before any pass-2
    // process exists). The gate's RSS ceiling is the primary guard; the co-residency
    // sampler corroborates.
    let mut ct_stream = PairedAlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &r1_ct.path,
        &r2_ga.path,
    )?;
    let spilled = spill_pe_stream_to_file(&mut ct_stream, &spill_path)?;
    ct_stream.finish()?;
    eprintln!(
        "Sequential combined-index: spilled {spilled} pass-1 (C->T) alignment pairs to {} and freed \
         the combined index before the G->A pass",
        spill_path.display()
    );

    // ---- PASS 2 (G→A reads → CTOT/CTOB) -------------------------------------
    // Now (and only now) spawn the second pass; replay pass 1 from disk against it.
    let mut ga_stream = PairedAlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &r1_ga.path,
        &r2_ct.path,
    )?;
    let mut ct_file_stream = PairedFileSamStream::open(&spill_path)?;
    let dovetail = config.dovetail;
    // The byte-frozen (body-unchanged, Phase-3-widened-generic) model-(a) PE driver, with
    // the C→T stream sourced from disk and the G→A stream live.
    drive_merge_combined_pe_nondir(
        read_1,
        read_2,
        &mut ct_file_stream,
        &mut ga_stream,
        config,
        genome,
        refid,
        dovetail,
        sinks,
        counters,
    )?;
    check_merged(
        [
            (None, ct_file_stream.stopped_at()),
            (ga_stream.exit_failure(), ga_stream.stopped_at()),
        ],
        &format!("{} and {}", read_1.display(), read_2.display()),
        true,
    )?;
    ga_stream.finish()?;
    Ok(vec![r1_ct, r2_ga, r1_ga, r2_ct])
}

/// PE combined-index pipeline, **non-directional SINGLE-PASS** (model (b), the
/// non-faithful low-RSS variant). Mirrors [`run_pe_combined_nondir`] but drives ONE
/// both-strands PE pass over the conversion-TAGGED interleaved reads
/// ([`process_pe_chunk_combined_nondir_tagged`]); the report prints the 4-strand split
/// (`directional=false`). NOT byte-identical AND NOT decision-equivalent (the qname tag
/// perturbs Bowtie 2's read-name RNG) → opt-in, never the default, own ground-truth gate.
fn run_pe_combined_nondir_tagged(
    config: &RunConfig,
    mates1: &[String],
    mates2: &[String],
) -> Result<()> {
    let started = Instant::now();
    let opts = convert::ConvertOptions::from_config(config);
    let genome = read_genome_into_memory(&config.genome.fastas)?;
    let refid = build_refid(&genome);
    let header = generate_sam_header(&genome, &config.command_line);
    // Non-directional → the report prints the 4-strand (OT/OB/CTOT/CTOB) split.
    let directional = false;
    let genome_folder = format!("{}/", config.genome.genome_dir.display());
    let tok = config.aligner.token();
    let combined_opts = combined_aligner_options(config);

    if let Some(combined_basename) = &config.genome.combined_index_basename {
        eprintln!(
            ">>> Combined-index mode, paired-end NON-DIRECTIONAL SINGLE-PASS (model b; EXPERIMENTAL \
             — NOT byte-identical AND NOT decision-equivalent to the model-(a) two-pass path: the \
             conversion tag perturbs Bowtie 2's read-name RNG; ground-truth-validated, never the \
             default): ONE both-strands {} PE pass over {} (-k 2) of conversion-tagged interleaved \
             read pairs (one index load instead of two) <<<",
            config.aligner.name(),
            combined_basename.display()
        );
    }
    if config.ambig_bam {
        eprintln!(
            "Note: combined-index mode does not populate --ambig_bam records in this phase \
             (ambiguous reads are still written to --ambiguous/--unmapped if requested)."
        );
    }

    for (read_1, read_2) in mates1.iter().zip(mates2) {
        let bam_path =
            derive_output_path(read_1, config, &format!("_bismark_{tok}_pe.bam"), "_pe.bam");
        eprintln!(
            ">>> Writing bisulfite mapping results to {} <<<",
            bam_path.display()
        );
        let mut sinks = open_pe_sinks(read_1, read_2, config, &header, &bam_path)?;

        let report_path = derive_output_path(
            read_1,
            config,
            &format!("_bismark_{tok}_PE_report.txt"),
            "_PE_report.txt",
        );
        let mut report = BufWriter::new(staging::create(&report_path)?);
        report::write_report_header(
            &mut report,
            &ReportHeader {
                sequence_file: read_1,
                sequence_file2: Some(read_2),
                genome_folder: &genome_folder,
                aligner_options: &combined_opts,
                aligner: config.aligner,
                library: config.library,
            },
        )?;
        // Never-silent: mark the report as combined-index model-(b) single-pass.
        writeln!(
            report,
            "Combined-index mode, non-directional SINGLE-PASS (model b; experimental, \
             concordance-gated; NOT byte-identical AND NOT decision-equivalent to the \
             model-(a) two-pass path)"
        )?;

        let mut counters = Counters::default();
        let converted = process_pe_chunk_combined_nondir_tagged(
            config,
            &genome,
            &refid,
            Path::new(read_1),
            Path::new(read_2),
            &opts,
            &mut sinks,
            &mut counters,
        )?;

        report::print_final_analysis_report_paired_ends(&mut report, &counters, directional)?;
        writeln!(
            report,
            "Spurious alignments discarded (combined-index; wrong sub-genome for the orientation):\t{}",
            counters.combined_spurious_count
        )?;
        report::write_completion_line(&mut report, started.elapsed().as_secs())?;
        report.flush()?;
        sinks.finish()?;
        staging::commit()?;

        for cr in &converted {
            let _ = std::fs::remove_file(&cr.path);
        }
        eprintln!("{}", counters_summary_pe(read_1, read_2, &counters));
    }
    Ok(())
}

/// Convert the read pairs to TWO conversion-tagged interleaved temp files (`-1`/`-2`,
/// [`convert::convert_pe_tagged_interleaved`]), spawn ONE both-strands PE instance over
/// the combined index with `-k 2`, and drive the per-pair split→union classify→select→
/// route. Returns the two converted temp files for cleanup. ONE subprocess → ONE combined
/// index resident (model (b)'s −50% RSS vs model (a)'s two co-resident loads). The PE
/// analog of [`process_se_chunk_combined_nondir_tagged`].
#[allow(clippy::too_many_arguments)]
fn process_pe_chunk_combined_nondir_tagged(
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    read_1: &Path,
    read_2: &Path,
    opts: &convert::ConvertOptions,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<Vec<convert::ConvertedReads>> {
    if config.stream_converted.enabled {
        return process_pe_chunk_combined_nondir_tagged_streamed(
            config, genome, refid, read_1, read_2, opts, sinks, counters,
        );
    }
    let bt2 = &config.detected_aligner.path;
    let fasta = matches!(config.format, ReadFormat::FastA);
    // TWO interleaved tagged converted files (-1/-2): per pair, `<id>__CT` (C→T-reads
    // pass) then `<id>__GA` (G→A-reads pass). count = N base pairs (2N emitted pairs).
    let (tagged1, tagged2) = convert::convert_pe_tagged_interleaved(
        read_1,
        read_2,
        &config.output.temp_dir,
        &opts.for_pair(read_1, read_2),
        fasta,
    )?;
    eprintln!(
        "Created conversion-tagged interleaved versions of {} / {} -> {} , {} ({} base pairs, 2x tagged pairs)",
        read_1.display(),
        read_2.display(),
        tagged1.path.display(),
        tagged2.path.display(),
        tagged1.count
    );
    let combined_basename = config
        .genome
        .combined_index_basename
        .as_ref()
        .ok_or_else(|| {
            AlignerError::Validation(
                "internal error: --combined_index_single_pass reached alignment without a combined index"
                    .into(),
            )
        })?;
    // `-k 2`; `Orientation::Both` emits no `--norc`/`--nofw`. ONE PE pass over the
    // combined index fed the tagged interleaved mate files.
    let combined_opts = combined_aligner_options(config);
    let mut stream = PairedAlignerStream::spawn(
        config.aligner,
        bt2,
        &combined_opts,
        Orientation::Both,
        combined_basename,
        &tagged1.path,
        &tagged2.path,
    )?;
    let dovetail = config.dovetail;
    drive_merge_combined_pe_nondir_tagged(
        read_1,
        read_2,
        &mut stream,
        config,
        genome,
        refid,
        dovetail,
        sinks,
        counters,
    )
    .map_err(|e| {
        stream
            .exit_failure_by(Instant::now() + MERGE_ERROR_WAIT)
            .unwrap_or(e)
    })?;
    check_merged(
        [(stream.exit_failure(), stream.stopped_at())],
        &format!("{} and {}", read_1.display(), read_2.display()),
        true,
    )?;
    stream.finish()?;
    Ok(vec![tagged1, tagged2])
}

/// Never-silent desync check for the model-(b) single tagged PE stream: the stream's
/// current head pair (if any) MUST belong to `identifier` AFTER its tag is stripped —
/// keyed on the TAG-STRIPPED [`SamPair::seq_id`] (NOT the raw qname; the Phase-3 B-1
/// lesson, and the tag must be stripped BEFORE the compare since the head always carries
/// one). A `None` head is in-sync. `strip_conv_tag` itself dies on an untagged record
/// (guard iii). Extracted from [`drive_merge_combined_pe_nondir_tagged`] so it is
/// unit-testable without a `PeSinks` mock (the Phase-3 `assert_pe_pass_in_sync` approach).
fn assert_pe_tag_in_sync(
    head: Option<&crate::aligner::align::SamPair>,
    identifier: &str,
) -> Result<()> {
    if let Some(p) = head {
        let (base, _) = strip_conv_tag(&p.seq_id)?;
        if base != identifier {
            return Err(AlignerError::Validation(format!(
                "Combined non-directional tagged PE desync: stream head base id is '{base}' (from \
                 seq_id '{}') but expected '{identifier}'",
                p.seq_id
            )));
        }
    }
    Ok(())
}

/// Re-read both original read files in lockstep and, per pair, drain the SINGLE tagged
/// stream's contiguous same-base-id run (each base id emits its `__CT` pairs then its
/// `__GA` pairs under the `--reorder`-under-`-p` invariant), partition by the
/// tag-stripped `seq_id` into `ct_pairs` / `ga_pairs`, then hand to the shared
/// [`select_and_route_pe_nondir`]. Generic over [`PairedSamStream`] for unit testing. The
/// PE analog of [`drive_merge_combined_nondir_tagged`] doubled; the read loop is copied
/// from [`drive_merge_combined_pe_nondir`].
///
/// **Never-silent contract** (the single-stream guard is weaker than model (a)'s two
/// per-stream checks — phase-8 A-Crit1/B-C2 analog): (i) the head pair's TAG-STRIPPED
/// `seq_id` must == `identifier` ([`assert_pe_tag_in_sync`]; a raw compare always fires —
/// the head carries a tag); (ii) after draining, BOTH `ct_pairs` AND `ga_pairs` must be
/// non-empty (every base id emits both tags, ≥1 pair each incl. a `(77,141)` miss) — a
/// missing half → die loud; (iii) `strip_conv_tag` dies on an untagged record.
#[allow(clippy::too_many_arguments)]
fn drive_merge_combined_pe_nondir_tagged<S: PairedSamStream>(
    read_1: &Path,
    read_2: &Path,
    stream: &mut S,
    config: &RunConfig,
    genome: &Genome,
    refid: &HashMap<String, usize>,
    dovetail: bool,
    sinks: &mut PeSinks,
    counters: &mut Counters,
) -> Result<()> {
    let mut r1 = open_reader(read_1)?;
    let mut r2 = open_reader(read_2)?;
    let fasta = matches!(config.format, ReadFormat::FastA);
    let (skip, upto, icpc) = (
        config.read_processing.skip,
        config.read_processing.upto,
        config.read_processing.icpc,
    );

    let (mut id1, mut seq1, mut plus1, mut qual1) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let (mut id2, mut seq2, mut plus2, mut qual2) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut count: u64 = 0;
    loop {
        for v in [
            &mut id1, &mut seq1, &mut plus1, &mut qual1, &mut id2, &mut seq2, &mut plus2,
            &mut qual2,
        ] {
            v.clear();
        }
        let n_id1 = r1.read_until(b'\n', &mut id1)?;
        let n_seq1 = r1.read_until(b'\n', &mut seq1)?;
        if !fasta {
            let _ = r1.read_until(b'\n', &mut plus1)?;
            let _ = r1.read_until(b'\n', &mut qual1)?;
        }
        let n_id2 = r2.read_until(b'\n', &mut id2)?;
        let n_seq2 = r2.read_until(b'\n', &mut seq2)?;
        if !fasta {
            let _ = r2.read_until(b'\n', &mut plus2)?;
            let _ = r2.read_until(b'\n', &mut qual2)?;
        }
        let incomplete = if fasta {
            n_id1 == 0 || n_seq1 == 0 || n_id2 == 0 || n_seq2 == 0
        } else {
            n_id1 == 0
                || n_seq1 == 0
                || qual1.is_empty()
                || n_id2 == 0
                || n_seq2 == 0
                || qual2.is_empty()
        };
        if incomplete {
            break;
        }
        count += 1;
        if let Some(s) = skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = upto
            && u > 0
            && count > u
        {
            break;
        }
        counters.sequences_count += 1;

        let id1_fixed = convert::fix_id(convert::chomp_newline(&id1), icpc);
        let id2_fixed = convert::fix_id(convert::chomp_newline(&id2), icpc);
        let id_prefix: &[u8] = if fasta { b">" } else { b"@" };
        let identifier =
            String::from_utf8_lossy(id1_fixed.strip_prefix(id_prefix).unwrap_or(&id1_fixed))
                .into_owned();
        let id2_stripped =
            String::from_utf8_lossy(id2_fixed.strip_prefix(id_prefix).unwrap_or(&id2_fixed))
                .into_owned();
        let seq1_uc: Vec<u8> = convert::chomp_newline(&seq1).to_ascii_uppercase();
        let seq2_uc: Vec<u8> = convert::chomp_newline(&seq2).to_ascii_uppercase();
        let qual1_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq1_uc.len()]
        } else {
            convert::chomp_newline(&qual1).to_vec()
        };
        let qual2_bytes: Vec<u8> = if fasta {
            vec![b'I'; seq2_uc.len()]
        } else {
            convert::chomp_newline(&qual2).to_vec()
        };
        let s1 = String::from_utf8_lossy(&seq1_uc).into_owned();
        let s2 = String::from_utf8_lossy(&seq2_uc).into_owned();

        // (i) desync guard on the TAG-STRIPPED head seq_id — every pair emits __CT + __GA,
        // so the head's base id MUST be this pair (cf. model (a)'s per-stream guard).
        assert_pe_tag_in_sync(stream.current_pair(), &identifier)?;

        // Drain the contiguous same-base-id run, partitioning by the tag. The tag is
        // stripped off the cloned pair's seq_id (cosmetic — downstream keys on
        // `identifier`, and `select_core_pe` classifies on flag/rname, never seq_id; the
        // read1/read2 qnames are likewise never read in combined mode, so the BAM is
        // tag-free regardless). Borrow ends before each `advance_pair`.
        let mut ct_pairs: Vec<crate::aligner::align::SamPair> = Vec::new();
        let mut ga_pairs: Vec<crate::aligner::align::SamPair> = Vec::new();
        loop {
            let parsed: Option<(String, ConvTag)> = match stream.current_pair() {
                Some(p) => {
                    let (base, tag) = strip_conv_tag(&p.seq_id)?;
                    if base != identifier {
                        None
                    } else {
                        Some((base.to_string(), tag))
                    }
                }
                None => None,
            };
            let (base, tag) = match parsed {
                Some(p) => p,
                None => break,
            };
            let mut pair = stream.current_pair().unwrap().clone();
            pair.seq_id = base;
            match tag {
                ConvTag::Ct => ct_pairs.push(pair),
                ConvTag::Ga => ga_pairs.push(pair),
            }
            stream.advance_pair()?;
        }

        // (ii) both halves must be present — a missing __CT or __GA half means the
        // tagged stream desynced from the re-read input (never-silent).
        if ct_pairs.is_empty() || ga_pairs.is_empty() {
            return Err(AlignerError::Validation(format!(
                "Combined non-directional tagged PE desync: read pair '{identifier}' is missing its \
                 __CT or __GA half (ct pairs={}, ga pairs={}); the tagged stream did not emit both \
                 conversion records for this read pair",
                ct_pairs.len(),
                ga_pairs.len()
            )));
        }

        select_and_route_pe_nondir(
            &ct_pairs,
            &ga_pairs,
            &identifier,
            &id2_stripped,
            &s1,
            &s2,
            &seq1_uc,
            &seq2_uc,
            &qual1_bytes,
            &qual2_bytes,
            &seq1,
            &plus1,
            &seq2,
            &plus2,
            fasta,
            genome,
            refid,
            dovetail,
            config,
            sinks,
            counters,
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(target_os = "linux")]
    #[test]
    fn gz_aux_finish_reports_a_failed_final_write() {
        use std::io::Write as _;
        let full = File::create("/dev/full").unwrap();
        let mut w = AuxWriter::Gz(GzEncoder::new(BufWriter::new(full), Compression::default()));
        w.write_all(b"@r1\nACGT\n+\nIIII\n").unwrap();
        assert!(w.finish().is_err());
    }

    #[test]
    fn reject_crlf_inputs_passes_empty_and_lf_files_and_names_a_crlf_one() {
        let dir = tempfile::TempDir::new().unwrap();
        let path = |name: &str| dir.path().join(name).to_string_lossy().into_owned();
        std::fs::write(path("empty.fq"), b"").unwrap();
        let gz = GzEncoder::new(Vec::new(), Compression::default())
            .finish()
            .unwrap();
        std::fs::write(path("empty.fq.gz"), gz).unwrap();
        std::fs::write(path("lf.fq"), b"@r\nAC\n+\nII\n").unwrap();
        std::fs::write(path("crlf.fq"), b"@r\r\nAC\r\n+\r\nII\r\n").unwrap();
        let se = |names: &[&str]| ReadLayout::SingleEnd {
            reads: names.iter().map(|n| path(n)).collect(),
        };
        reject_crlf_inputs(&se(&["empty.fq", "empty.fq.gz", "lf.fq"])).unwrap();
        let e = reject_crlf_inputs(&se(&["lf.fq", "crlf.fq"]))
            .unwrap_err()
            .to_string();
        assert!(e.starts_with(&path("crlf.fq")), "{e}");
        let e = reject_crlf_inputs(&se(&["missing.fq"]))
            .unwrap_err()
            .to_string();
        assert!(e.starts_with(&path("missing.fq")), "{e}");
    }

    // ---- #1092 in-process rammap preset wiring (feature-gated, hermetic) ----

    /// Bismark's presets map to rammap's, exhaustively.
    #[cfg(feature = "rammap-inprocess")]
    #[test]
    fn rammap_preset_bridge_maps_every_variant() {
        assert_eq!(rammap_preset(Mm2Preset::MapOnt), ::rammap::Preset::MapOnt);
        assert_eq!(rammap_preset(Mm2Preset::MapPb), ::rammap::Preset::MapPb);
        assert_eq!(rammap_preset(Mm2Preset::Sr), ::rammap::Preset::Sr);
    }

    /// Deterministic pseudo-random ACGT reference (fixed LCG → stable across platforms).
    #[cfg(feature = "rammap-inprocess")]
    fn preset_gate_reference() -> Vec<u8> {
        let bases = [b'A', b'C', b'G', b'T'];
        let mut x: u64 = 0x1092_1092_5EED_5EED;
        (0..20_000)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                bases[((x >> 33) % 4) as usize]
            })
            .collect()
    }

    /// 🔑 **The #1092 wiring gate.** Drives the PRODUCTION path — a real `.mmi` written by
    /// `rammap::Aligner::save_index`, a `RunConfig`, then `build_se_inprocess_streams` itself,
    /// so the assertion sees whatever preset actually reached `from_index`.
    ///
    /// A test that built its own aligner from the resolved preset would gate the *bridge* and
    /// pass even with the call site hard-coding a literal — the fault this exists to catch.
    ///
    /// The scores are pinned by running, not copied from the #1092 spike (whose index was
    /// `from_seqs` at k=15/w=10 rather than a saved one). Derivation for a 150 bp read with 3
    /// mismatches: `map-ont` = 2·150 − 3·(2+4) = 282; `sr` = 2·150 − 3·(2+8) = 270, the
    /// mismatch-penalty delta. `sr`'s `end_bonus = 10` does NOT appear in this cell — if a
    /// rammap bump moves these numbers, check which parameter changed before re-baselining.
    ///
    /// Covers `Sr` only: `map-pb` sets index parameters that `from_index` discards, so it is
    /// near-inert and not behaviourally distinguishable here (#1092 §3.5).
    #[cfg(feature = "rammap-inprocess")]
    #[test]
    fn inprocess_rammap_honours_the_resolved_preset() {
        use crate::aligner::config::run_config_stub;
        use std::io::Write;

        let reference = preset_gate_reference();
        let tmp = tempfile::TempDir::new().unwrap();

        // A real index, written by rammap itself — no external binary, no fixture placeholder.
        let ct_base = tmp.path().join("BS_CT");
        let ga_base = tmp.path().join("BS_GA");
        for (base, chr) in [
            (&ct_base, "chr1_CT_converted"),
            (&ga_base, "chr1_GA_converted"),
        ] {
            let a = ::rammap::Aligner::from_seqs(
                vec![(chr.to_string(), reference.clone())],
                ::rammap::Preset::MapOnt,
            );
            a.save_index(&format!("{}.mmi", base.display())).unwrap();
        }

        // A 150 bp read with 3 mismatches — both presets map it comfortably with the same
        // CIGAR, so the score gap is pure parameter arithmetic and not threshold-adjacent.
        let mut read = reference[5_000..5_150].to_vec();
        for i in [37usize, 75, 112] {
            read[i] = match read[i] {
                b'A' => b'C',
                b'C' => b'A',
                b'G' => b'T',
                _ => b'G',
            };
        }
        let fq_path = tmp.path().join("conv_C_to_T.fastq");
        let mut fq = std::fs::File::create(&fq_path).unwrap();
        writeln!(fq, "@r1").unwrap();
        fq.write_all(&read).unwrap();
        writeln!(fq, "\n+\n{}", "I".repeat(read.len())).unwrap();
        drop(fq);

        // A single converted file, read once per instance.
        let converted = convert::ConvertedReads {
            name: "conv_C_to_T.fastq".into(),
            path: fq_path,
            count: 1,
            seqid_tab_count: 0,
        };

        let score_for = |preset: Mm2Preset| -> i64 {
            let config = run_config_stub(
                Aligner::Rammap,
                preset,
                ct_base.clone(),
                ga_base.clone(),
                LibraryType::Directional,
                ReadLayout::SingleEnd {
                    reads: vec!["conv.fastq".into()],
                },
            );
            // One reader per instance (directional SE = 2), both over the same
            // converted file.
            let mut readers: Vec<Option<Box<dyn BufRead>>> = (0..2)
                .map(|_| {
                    let f = File::open(&converted.path).unwrap();
                    Some(Box::new(BufReader::new(f)) as Box<dyn BufRead>)
                })
                .collect();
            let streams = build_se_inprocess_streams(&config, &mut readers).unwrap();
            // EVERY stream, not just the first: directional SE loads BOTH indexes (CT for
            // the OT instance, GA for CTOB), so a preset reaching only one of them would
            // bias the merge's best-instance choice while a `streams[0]`-only assertion
            // stayed green (#1092).
            assert_eq!(
                streams.len(),
                2,
                "directional SE loads the CT and GA indexes"
            );
            let mut scores = Vec::new();
            for (i, stream) in streams.iter().enumerate() {
                let rec = stream.current().expect("a record");
                // The methylation length guard SILENTLY skips a record whose CIGAR does not
                // consume the whole read, so pin that too — `sr`'s local extension is a newly
                // reachable source of clipped CIGARs (#1092).
                assert_eq!(
                    crate::aligner::inprocess::consumed_read_len(&rec.cigar),
                    Some(read.len()),
                    "{preset:?} stream {i}: CIGAR {} does not consume the full read — it \
                     would be skipped",
                    rec.cigar
                );
                scores.push(rec.alignment_score.expect("AS"));
            }
            assert_eq!(
                scores[0], scores[1],
                "{preset:?}: the CT and GA index loads disagree — one of them did not get \
                 the resolved preset"
            );
            scores[0]
        };

        let ont = score_for(Mm2Preset::MapOnt);
        let sr = score_for(Mm2Preset::Sr);
        assert_eq!(ont, 282, "map-ont: 2*150 - 3*(2+4)");
        assert_eq!(
            sr, 270,
            "sr: 2*150 - 3*(2+8). Getting 282 means the resolved preset never reached \
             from_index — check that build_se_inprocess_streams passes config.mm2_preset"
        );
    }

    /// rammap under `sr` honours #1081's `AS <= 2 * read_length` bound, which the MAPQ
    /// denominator depends on. #1081's live gate (`tests/aligner_minimap2_as_bound.rs`) runs
    /// **minimap2 only**; nothing covered rammap, whose `sr` preset sets `end_bonus = 10` —
    /// and this fix is what makes that path reachable.
    #[cfg(feature = "rammap-inprocess")]
    #[test]
    fn rammap_sr_respects_the_as_upper_bound() {
        let reference = preset_gate_reference();
        let perfect = &reference[5_000..5_150];
        for preset in [::rammap::Preset::MapOnt, ::rammap::Preset::Sr] {
            let a = ::rammap::Aligner::from_seqs(
                vec![("chr1_CT_converted".to_string(), reference.clone())],
                preset,
            );
            let res = a.map_seq_with(
                "perfect",
                perfect,
                ::rammap::MapOpts {
                    cs: None,
                    md: Some(true),
                },
            );
            let m = res
                .mappings
                .iter()
                .find(|m| m.is_primary && !m.is_supplementary)
                .expect("mapped");
            assert_eq!(
                m.score, 300,
                "{preset:?}: a perfect 150 bp read must score exactly 2*len; a higher value \
                 means an additive bonus (sr's end_bonus = 10) reached the reported score, \
                 which would break #1081's MAPQ denominator"
            );
        }
    }

    // ---- #787 Illumina 5-Base per-record emission (hermetic, no aligner) ----

    fn five_base_genome(chr: &str, seq: &[u8]) -> Genome {
        let mut chromosomes = std::collections::HashMap::new();
        chromosomes.insert(chr.to_string(), seq.to_vec());
        Genome {
            chromosomes,
            sq_order: vec![chr.to_string()],
        }
    }

    /// A forward (FLAG 0) read with a read `T` at a genomic C (downstream G) is a
    /// METHYLATED CpG under 5-Base polarity → XM `Z` (the inverse of bisulfite, where
    /// a read T at C is unmethylated `z`). Genome "AACGAATTTT": read "TGAA" at POS 3
    /// (window "CGAATT") → i0 T vs C, downstream G → meCpG; i1..3 match/non-C → '.'.
    #[test]
    fn five_base_emit_forward_methylated_cpg() {
        let genome = five_base_genome("chr1", b"AACGAATTTT");
        let refid = build_refid(&genome);
        let rec = SamRecord::parse("r1\t0\tchr1\t3\t60\t4M\t*\t0\t0\tTGAA\tIIII\tAS:i:0").unwrap();
        let mut c = Counters::default();
        let out = five_base_emit_record(
            &rec, "r1", b"TGAA", b"IIII", &genome, &refid, false, 0, &mut c,
        )
        .unwrap()
        .expect("forward mapped read emits a record");
        let inner = out.inner();
        assert_eq!(u16::from(inner.flags()), 0); // forward
        let xm = crate::io::tags::xm(inner.data()).unwrap();
        assert_eq!(
            xm, b"Z...",
            "5-Base: read T at genomic C (CpG) = methylated Z"
        );
        assert_eq!(c.total_me_cpg, 1);
        assert_eq!(c.total_unme_cpg, 0);
        assert_eq!(c.unique_best_alignment_count, 1);
    }

    /// The same locus but the read keeps the C (read "CGAA") is UNMETHYLATED under
    /// 5-Base → lower-case `z` (the exact inverse of bisulfite's `Z`).
    #[test]
    fn five_base_emit_forward_unmethylated_cpg() {
        let genome = five_base_genome("chr1", b"AACGAATTTT");
        let refid = build_refid(&genome);
        let rec = SamRecord::parse("r1\t0\tchr1\t3\t60\t4M\t*\t0\t0\tCGAA\tIIII\tAS:i:0").unwrap();
        let mut c = Counters::default();
        let out = five_base_emit_record(
            &rec, "r1", b"CGAA", b"IIII", &genome, &refid, false, 0, &mut c,
        )
        .unwrap()
        .unwrap();
        let xm = crate::io::tags::xm(out.inner().data()).unwrap();
        assert_eq!(xm, b"z...");
        assert_eq!(c.total_unme_cpg, 1);
        assert_eq!(c.total_me_cpg, 0);
    }

    /// `mask_low_quality`: bases below the Phred threshold become `N`; `baseq=0` is a
    /// passthrough.
    #[test]
    fn mask_low_quality_masks_below_threshold() {
        // qual "!" = Phred 0, "I" = Phred 40 (Phred+33). threshold 20 → only the '!' masks.
        assert_eq!(mask_low_quality(b"ACGT", b"!III", 20, 33), b"NCGT");
        assert_eq!(mask_low_quality(b"ACGT", b"!III", 0, 33), b"ACGT"); // off
        assert_eq!(mask_low_quality(b"ACGT", b"IIII", 20, 33), b"ACGT"); // all high-Q
    }

    /// With `--five_base_baseq`, a low-quality read base at a methylated CpG is masked to
    /// a no-call (`.`) instead of `Z` — cutting the sequencing-error noise floor.
    #[test]
    fn five_base_emit_baseq_masks_low_quality_call() {
        let genome = five_base_genome("chr1", b"AACGAATTTT");
        let refid = build_refid(&genome);
        let rec = SamRecord::parse("r1\t0\tchr1\t3\t60\t4M\t*\t0\t0\tTGAA\t!III\tAS:i:0").unwrap();
        let mut c = Counters::default();
        let out = five_base_emit_record(
            &rec, "r1", b"TGAA", b"!III", &genome, &refid, false, 20, &mut c,
        )
        .unwrap()
        .unwrap();
        let xm = crate::io::tags::xm(out.inner().data()).unwrap();
        assert_eq!(xm, b"....", "low-Q CpG base is a no-call, not Z");
        assert_eq!(c.total_me_cpg, 0);
    }

    /// An unmapped primary (FLAG 4) yields no record and counts as no-alignment.
    #[test]
    fn five_base_emit_unmapped_is_none() {
        let genome = five_base_genome("chr1", b"AACGAATTTT");
        let refid = build_refid(&genome);
        let rec = SamRecord::parse("r1\t4\t*\t0\t0\t*\t*\t0\t0\tTGAA\tIIII").unwrap();
        let mut c = Counters::default();
        let out = five_base_emit_record(
            &rec, "r1", b"TGAA", b"IIII", &genome, &refid, false, 0, &mut c,
        )
        .unwrap();
        assert!(out.is_none());
        assert_eq!(c.no_single_alignment_found, 1);
        assert_eq!(c.unique_best_alignment_count, 0);
    }

    /// A proper FR pair (R1 forward FLAG 99, R2 reverse FLAG 147) → PE index 0 (OT);
    /// R1's window is identical to the SE index-0 case, so a read `T` at a genomic CpG
    /// C is methylated (`Z`) under 5-Base. Output FLAGs are the Bismark PE 99/147, and
    /// the pair counts as one unique-best alignment.
    #[test]
    fn five_base_emit_pe_forward_pair_methylated_and_flags() {
        let genome = five_base_genome("chr1", b"AACGAATTTTAACGAA"); // 16 bp
        let refid = build_refid(&genome);
        let r1 = SamRecord::parse("p\t99\tchr1\t3\t60\t4M\t=\t5\t6\tTGAA\tIIII\tAS:i:0").unwrap();
        let r2 = SamRecord::parse("p\t147\tchr1\t5\t60\t4M\t=\t3\t-6\tGAAT\tIIII\tAS:i:0").unwrap();
        let mut c = Counters::default();
        let (o1, o2) = five_base_emit_pe_record(
            &r1, &r2, "p", b"TGAA", b"IIII", b"GAAT", b"IIII", &genome, &refid, false, true, false,
            0, 0, &mut c,
        )
        .unwrap()
        .emitted()
        .expect("proper pair emits two records");
        assert_eq!(u16::from(o1.inner().flags()), 99); // R1 OT output FLAG
        assert_eq!(u16::from(o2.inner().flags()), 147); // R2 OT output FLAG
        let xm1 = crate::io::tags::xm(o1.inner().data()).unwrap();
        assert_eq!(
            xm1, b"Z...",
            "R1 5-Base: read T at genomic CpG C = methylated Z"
        );
        assert_eq!(c.unique_best_alignment_count, 1);
        assert_eq!(c.total_me_cpg, 1);
    }

    /// #1282: unmapped mate and same-strand pairs go to `--unmapped`; a contig-edge pair nowhere.
    #[test]
    fn five_base_emit_pe_classifies_each_outcome() {
        let genome = five_base_genome("chr1", b"AACGAATTTTAACGAA"); // 16 bp
        let refid = build_refid(&genome);
        let run = |a: &str, b: &str, s2: &[u8]| {
            let (r1, r2) = (SamRecord::parse(a).unwrap(), SamRecord::parse(b).unwrap());
            let mut c = Counters::default();
            let out = five_base_emit_pe_record(
                &r1, &r2, "p", b"TGAA", b"IIII", s2, b"IIII", &genome, &refid, false, true, false,
                0, 0, &mut c,
            )
            .unwrap();
            (out, c)
        };
        let (out, c) = run(
            "p\t73\tchr1\t3\t60\t4M\t*\t0\t0\tTGAA\tIIII\tAS:i:0",
            "p\t133\t*\t0\t0\t*\t*\t0\t0\tGAAT\tIIII",
            b"GAAT",
        );
        assert!(matches!(out, FiveBasePair::NoAlignment), "{out:?}");
        assert_eq!(c.no_single_alignment_found, 1);
        let (out, c) = run(
            "p\t67\tchr1\t3\t60\t4M\t=\t5\t6\tTGAA\tIIII\tAS:i:0",
            "p\t131\tchr1\t5\t60\t4M\t=\t3\t-6\tGAAT\tIIII\tAS:i:0",
            b"GAAT",
        );
        assert!(matches!(out, FiveBasePair::NoAlignment), "{out:?}");
        assert_eq!(c.five_base_pair_orientation_rejected, 1);
        let (out, c) = run(
            "p\t99\tchr1\t3\t60\t4M\t=\t13\t14\tTGAA\tIIII\tAS:i:0",
            "p\t147\tchr1\t13\t60\t4M\t=\t3\t-14\tCGAA\tIIII\tAS:i:0",
            b"CGAA",
        );
        assert!(matches!(out, FiveBasePair::Rejected), "{out:?}");
        assert_eq!(c.genomic_sequence_could_not_be_extracted_count, 1);
        assert_eq!(c.no_single_alignment_found, 0);
    }

    /// A non-proper pair (R1 not flagged 0x2, e.g. one mate unmapped) emits nothing and
    /// counts as no-alignment.
    #[test]
    fn five_base_emit_pe_improper_pair_is_none() {
        let genome = five_base_genome("chr1", b"AACGAATTTTAACGAA");
        let refid = build_refid(&genome);
        // R1 mapped but NOT a proper pair (no 0x2); R2 unmapped (0x4).
        let r1 = SamRecord::parse("p\t73\tchr1\t3\t60\t4M\t*\t0\t0\tTGAA\tIIII\tAS:i:0").unwrap();
        let r2 = SamRecord::parse("p\t133\t*\t0\t0\t*\t*\t0\t0\tGAAT\tIIII").unwrap();
        let mut c = Counters::default();
        let out = five_base_emit_pe_record(
            &r1, &r2, "p", b"TGAA", b"IIII", b"GAAT", b"IIII", &genome, &refid, false, true, false,
            0, 0, &mut c,
        )
        .unwrap()
        .emitted();
        assert!(out.is_none());
        assert_eq!(c.no_single_alignment_found, 1);
        assert_eq!(c.unique_best_alignment_count, 0);
    }

    /// Engines may set 0x2 on same-strand or cross-contig pairs; only opposite-strand,
    /// same-contig pairs with BOTH mates 0x2 are emitted.
    #[test]
    fn five_base_emit_pe_rejects_same_strand_cross_contig_and_one_sided_proper() {
        let genome = five_base_genome("chr1", b"AACGAATTTTAACGAA");
        let refid = build_refid(&genome);
        let cases = [
            // FF
            (
                "p\t67\tchr1\t3\t60\t4M\t=\t5\t6\tTGAA\tIIII",
                "p\t131\tchr1\t5\t60\t4M\t=\t3\t-6\tGAAT\tIIII",
            ),
            // RR
            (
                "p\t115\tchr1\t3\t60\t4M\t=\t5\t6\tTGAA\tIIII",
                "p\t179\tchr1\t5\t60\t4M\t=\t3\t-6\tGAAT\tIIII",
            ),
            // cross-contig
            (
                "p\t99\tchr1\t3\t60\t4M\tchr2\t5\t0\tTGAA\tIIII",
                "p\t147\tchr2\t5\t60\t4M\tchr1\t3\t0\tGAAT\tIIII",
            ),
            // R2 not flagged proper
            (
                "p\t99\tchr1\t3\t60\t4M\t=\t5\t6\tTGAA\tIIII",
                "p\t145\tchr1\t5\t60\t4M\t=\t3\t-6\tGAAT\tIIII",
            ),
        ];
        for (a, b) in cases {
            let (r1, r2) = (SamRecord::parse(a).unwrap(), SamRecord::parse(b).unwrap());
            let mut c = Counters::default();
            let out = five_base_emit_pe_record(
                &r1, &r2, "p", b"TGAA", b"IIII", b"GAAT", b"IIII", &genome, &refid, false, true,
                false, 0, 0, &mut c,
            )
            .unwrap()
            .emitted();
            assert!(out.is_none(), "{a} / {b}");
            assert_eq!(c.five_base_pair_orientation_rejected, 1, "{a} / {b}");
            assert_eq!(c.unique_best_alignment_count, 0, "{a} / {b}");
        }
    }

    /// A UMI the engine aligned instead of soft-clipping is never called: bwa-mem3 scores a
    /// read T at a genomic C as free, so it can extend into a UMI.
    #[test]
    fn five_base_umi_prefix_is_never_called() {
        // R1 "TGTG" fully aligned over genomic CGCG: unmasked it calls Z.Z.
        let genome = five_base_genome("chr1", b"AACGCGAATTTTAACGAA");
        let refid = build_refid(&genome);
        let r1 = SamRecord::parse("p\t99\tchr1\t3\t60\t4M\t=\t7\t8\tTGTG\tIIII\tAS:i:0").unwrap();
        let r2 = SamRecord::parse("p\t147\tchr1\t7\t60\t4M\t=\t3\t-8\tAATT\tIIII\tAS:i:0").unwrap();
        let call = |umi_len: usize| {
            let mut c = Counters::default();
            let (o1, _) = five_base_emit_pe_record(
                &r1, &r2, "p", b"TGTG", b"IIII", b"AATT", b"IIII", &genome, &refid, false, true,
                false, 0, umi_len, &mut c,
            )
            .unwrap()
            .emitted()
            .expect("proper pair");
            crate::io::tags::xm(o1.inner().data()).unwrap().to_vec()
        };
        assert_eq!(call(0), b"Z.Z.".to_vec(), "unmasked baseline");
        assert_eq!(call(2), b"..Z.".to_vec(), "the 2 UMI bases are no-calls");
    }

    fn sam(line: &str) -> SamRecord {
        SamRecord::parse(line).unwrap()
    }

    /// (R1 bases, R2 bases, aligned bases) past the mate's 5' end; R1 forward unless noted.
    #[test]
    fn five_base_overhang_lens_counts_bases_past_the_mates_5_prime_end() {
        let f = |pos: u32, cig: &str| sam(&format!("p\t99\tchr1\t{pos}\t60\t{cig}\t=\t1\t0\t*\t*"));
        let r =
            |pos: u32, cig: &str| sam(&format!("p\t147\tchr1\t{pos}\t60\t{cig}\t=\t1\t0\t*\t*"));
        let lens = |a: &SamRecord, b: &SamRecord| five_base_overhang_lens(a, b).expect("inward");
        // Dovetail both ways: F [10,20), R [7,17).
        assert_eq!(lens(&f(11, "10M"), &r(8, "10M")), (3, 3, 6));
        // R contained in F: F [0,10), R [2,6); F reads 4 bases past R's 5' end.
        assert_eq!(lens(&f(1, "10M"), &r(3, "4M")), (4, 0, 4));
        // Ordinary FR pair.
        assert_eq!(lens(&f(1, "10M"), &r(6, "10M")), (0, 0, 0));
        // R [7,15) with a leading soft clip and an insertion in the overhang: the clip is masked
        // with it but is not counted as aligned.
        assert_eq!(lens(&f(11, "10M"), &r(8, "2S2M1I6M")), (5, 6, 9));
        // A deletion in R's overhang: R [7,20) as 2M3D8M; only the 2 bases left of 10 overhang.
        assert_eq!(lens(&f(11, "10M"), &r(8, "2M3D8M")), (0, 2, 2));
        // An insertion exactly at R's end belongs to the inward side: F [10,20) as 5M2I5M, R [7,15).
        assert_eq!(lens(&f(11, "5M2I5M"), &r(8, "8M")), (5, 3, 8));
        // R1 reverse (OB), asymmetric: R1 [7,17) reverse, R2 [10,22) forward.
        let r1 = sam("p\t83\tchr1\t8\t60\t10M\t=\t11\t0\t*\t*");
        let r2 = sam("p\t163\tchr1\t11\t60\t12M\t=\t8\t0\t*\t*");
        assert_eq!(lens(&r1, &r2), (3, 5, 8));
    }

    /// Mates pointing apart (the reverse mate ends at or before the forward mate starts) are
    /// not a fragment.
    #[test]
    fn five_base_outward_pairs_have_no_overhang_geometry() {
        let f = sam("p\t99\tchr1\t11\t60\t10M\t=\t1\t0\t*\t*");
        for r in [
            "p\t147\tchr1\t1\t60\t5M\t=\t11\t0\t*\t*",
            "p\t147\tchr1\t6\t60\t5M\t=\t11\t0\t*\t*",
        ] {
            assert_eq!(five_base_overhang_lens(&f, &sam(r)), None, "{r}");
        }
    }

    /// A dovetail overhang is adapter read-through: its bases are never called.
    #[test]
    fn five_base_dovetail_overhang_is_never_called() {
        // CHH Cs at 3 and 9; every read base over them is T, which calls H.
        let genome = five_base_genome("chr1", b"TTTCTTTTTCTTTTTTTT");
        let refid = build_refid(&genome);
        let r1 = sam("p\t99\tchr1\t5\t60\t6M\t=\t3\t6\tTTTTTT\tIIIIII\tAS:i:0");
        let xm = |r2: &SamRecord| {
            let mut c = Counters::default();
            let (o1, o2) = five_base_emit_pe_record(
                &r1, r2, "p", b"TTTTTT", b"IIIIII", b"AAAAAA", b"IIIIII", &genome, &refid, false,
                true, false, 0, 0, &mut c,
            )
            .unwrap()
            .emitted()
            .expect("proper pair");
            let x1 = crate::io::tags::xm(o1.inner().data()).unwrap().to_vec();
            let x2 = crate::io::tags::xm(o2.inner().data()).unwrap().to_vec();
            (x1, x2, c.five_base_overhang_bases_masked)
        };
        // R1 [4,10), R2 [6,12): R2 calls the C at 9 too.
        let ordinary = sam("p\t147\tchr1\t7\t60\t6M\t=\t5\t-6\tTTTTTT\tIIIIII\tAS:i:0");
        assert_eq!(xm(&ordinary), (b".....H".to_vec(), b"...H..".to_vec(), 0));
        // R2 [2,8): R1's bases at 8, 9 and R2's at 2, 3 are each past the mate's 5' end.
        let dovetail = sam("p\t147\tchr1\t3\t60\t6M\t=\t5\t-6\tTTTTTT\tIIIIII\tAS:i:0");
        assert_eq!(xm(&dovetail), (b"......".to_vec(), b"......".to_vec(), 4));
    }

    /// The UMI is the 5' end of each mate in read orientation, so a reverse mate loses its
    /// rightmost reference positions.
    #[test]
    fn five_base_umi_mask_covers_the_reverse_mate_5_prime_end() {
        // A CHH C at 10, read as T by R2 over [6,12) at its 2nd read base.
        let genome = five_base_genome("chr1", b"TTTTTTTTTTCTTTTTTT");
        let refid = build_refid(&genome);
        let r1 = sam("p\t99\tchr1\t5\t60\t6M\t=\t7\t8\tTTTTTT\tIIIIII\tAS:i:0");
        let r2 = sam("p\t147\tchr1\t7\t60\t6M\t=\t5\t-8\tTTTTTT\tIIIIII\tAS:i:0");
        let xm2 = |umi_len: usize| {
            let mut c = Counters::default();
            let (_, o2) = five_base_emit_pe_record(
                &r1, &r2, "p", b"TTTTTT", b"IIIIII", b"AAAAAA", b"IIIIII", &genome, &refid, false,
                true, false, 0, umi_len, &mut c,
            )
            .unwrap()
            .emitted()
            .expect("proper pair");
            crate::io::tags::xm(o2.inner().data()).unwrap().to_vec()
        };
        assert_eq!(xm2(0), b"....H.".to_vec());
        assert_eq!(xm2(2), b"......".to_vec());
    }

    /// #1211 fixture: one molecule as an OT and an OB dovetailed pair over genome
    /// `TTTTTT CG TT CG TT CG TTTTTTTT`. Reverse mates span [6,14), forward mates [8,16), so
    /// the CpGs at 6 and 14 lie in a dovetail overhang and only the CpG at 10 is fragment;
    /// a 4-base inline UMI covers the CpG at 10 in every read too. Writes `<dir>/umi<n>.bam`.
    fn five_base_dovetail_duplex_bam(
        dir: &Path,
        umi_len: usize,
    ) -> (Genome, HashMap<String, usize>, PathBuf) {
        let genome = five_base_genome("chr1", b"TTTTTTCGTTCGTTCGTTTTTTTT");
        let refid = build_refid(&genome);
        let path = dir.join(format!("umi{umi_len}.bam"));
        let mut w = BamWriter::from_path(&path, generate_sam_header(&genome, "test")).unwrap();
        let (f, r) = ("TTCGTTCG", "CGTTCGTT"); // reference [8,16) and [6,14)
        for (q, f1, p1, s1, f2, p2, s2, t) in [
            ("ot", 99, 9, f, 147, 7, r, 10),
            ("ob", 83, 7, r, 163, 9, f, -10),
        ] {
            let line = |flag: u16, pos: u32, mpos: u32, seq: &str, tlen: i32| {
                sam(&format!(
                    "{q}\t{flag}\tchr1\t{pos}\t60\t8M\t=\t{mpos}\t{tlen}\t{seq}\tIIIIIIII\tAS:i:0"
                ))
            };
            let (r1, r2) = (line(f1, p1, p2, s1, t), line(f2, p2, p1, s2, -t));
            // The emit path takes each mate as sequenced (read orientation).
            let read = |rec: &SamRecord| {
                let s = rec.seq.as_bytes();
                if rec.flag & 0x10 != 0 {
                    crate::aligner::output::revcomp(s)
                } else {
                    s.to_vec()
                }
            };
            let mut c = Counters::default();
            let (o1, o2) = five_base_emit_pe_record(
                &r1,
                &r2,
                q,
                &read(&r1),
                b"IIIIIIII",
                &read(&r2),
                b"IIIIIIII",
                &genome,
                &refid,
                false,
                true,
                false,
                0,
                umi_len,
                &mut c,
            )
            .unwrap()
            .emitted()
            .expect("proper pair");
            write_record(&mut w, &o1).unwrap();
            write_record(&mut w, &o2).unwrap();
        }
        w.finish().unwrap();
        (genome, refid, path)
    }

    /// One OT pair over `TTCGTTCGTTCGTTCG…`, R1 on [0,8) and R2 on [8,16): no dovetail overhang.
    fn five_base_plain_pair_bam(dir: &Path, umi_len: usize) -> (Genome, PathBuf) {
        let genome = five_base_genome("chr1", b"TTCGTTCGTTCGTTCGTTTTTTTT");
        let refid = build_refid(&genome);
        let path = dir.join(format!("plain{umi_len}.bam"));
        let mut w = BamWriter::from_path(&path, generate_sam_header(&genome, "test")).unwrap();
        let line = |flag: u16, pos: u32, mpos: u32, tlen: i32| {
            sam(&format!(
                "pp\t{flag}\tchr1\t{pos}\t60\t8M\t=\t{mpos}\t{tlen}\tTTCGTTCG\tIIIIIIII\tAS:i:0"
            ))
        };
        let (r1, r2) = (line(99, 1, 9, 16), line(147, 9, 1, -16));
        let mut c = Counters::default();
        let (o1, o2) = five_base_emit_pe_record(
            &r1,
            &r2,
            "pp",
            b"TTCGTTCG",
            b"IIIIIIII",
            &crate::aligner::output::revcomp(b"TTCGTTCG"),
            b"IIIIIIII",
            &genome,
            &refid,
            false,
            true,
            false,
            0,
            umi_len,
            &mut c,
        )
        .unwrap()
        .emitted()
        .expect("proper pair");
        write_record(&mut w, &o1).unwrap();
        write_record(&mut w, &o2).unwrap();
        w.finish().unwrap();
        (genome, path)
    }

    /// `mk` is written only where bases are masked; an inline UMI marks both mates' 5' ends.
    #[test]
    fn five_base_mk_marks_inline_umi_on_a_pair_without_overhang() {
        let dir = tempfile::TempDir::new().unwrap();
        let mks = |umi_len: usize| {
            let (_, bam) = five_base_plain_pair_bam(dir.path(), umi_len);
            let mut reader = crate::io::BamReader::from_path_without_sort_check(&bam).unwrap();
            reader
                .records()
                .map(|r| crate::io::tags::mk(r.unwrap().inner().data()).unwrap())
                .collect::<Vec<_>>()
        };
        assert_eq!(mks(0), vec![None, None]);
        assert_eq!(mks(2), vec![Some((2, 0)), Some((2, 0))]);
    }

    /// Deconvolution drops exactly the sites under the inline UMI on a pair without overhang.
    #[test]
    fn five_base_deconvolution_skips_inline_umi_bases_only() {
        let dir = tempfile::TempDir::new().unwrap();
        let sites = |umi_len: usize| {
            let (genome, bam) = five_base_plain_pair_bam(dir.path(), umi_len);
            let report = dir.path().join(format!("plain_deconv{umi_len}.txt"));
            staging::scope(|| run_five_base_deconvolution(&genome, &bam, &report, 0)).unwrap();
            std::fs::read_to_string(&report)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| l.split('\t').nth(1).unwrap().parse::<u32>().unwrap())
                .collect::<std::collections::BTreeSet<u32>>()
        };
        let (all, masked) = (sites(0), sites(2));
        let dropped: Vec<u32> = all.difference(&masked).copied().collect();
        assert!(!dropped.is_empty(), "the UMI covers a CpG");
        // 1-based reference positions under R1's first 2 bases and R2's last 2.
        assert!(
            dropped.iter().all(|p| [1, 2, 15, 16].contains(p)),
            "{dropped:?}"
        );
        assert!(masked.is_subset(&all));
    }

    /// #1211: deconvolution counts no CpG from a dovetail overhang or an inline UMI.
    #[test]
    fn five_base_deconvolution_skips_overhang_and_umi_bases() {
        let dir = tempfile::TempDir::new().unwrap();
        let sites = |umi_len: usize| {
            let (genome, _, bam) = five_base_dovetail_duplex_bam(dir.path(), umi_len);
            let report = dir.path().join(format!("deconv{umi_len}.txt"));
            staging::scope(|| run_five_base_deconvolution(&genome, &bam, &report, 0)).unwrap();
            let mut pos: Vec<u32> = std::fs::read_to_string(&report)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| l.split('\t').nth(1).unwrap().parse().unwrap())
                .collect();
            pos.sort_unstable();
            pos
        };
        assert_eq!(sites(0), vec![11, 12], "only the fragment CpG (1-based)");
        assert!(sites(4).is_empty(), "the UMI covers the fragment CpG");
    }

    /// #1220: in a paired-end run the deconvolution counts R2 on its R1's strand, and a base
    /// both mates cover only once. One OT pair over `TT CG TTT CG TTTT CG TTTTT`: R1 on
    /// [0,10), R2 on [6,16), so the CpG at 2 is R1 only, 7 is in both mates, 13 is R2 only.
    #[test]
    fn five_base_deconvolution_counts_r2_once() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", b"TTCGTTTCGTTTTCGTTTTT");
        let refid = build_refid(&genome);
        let bam = dir.path().join("pe.bam");
        let mut w = BamWriter::from_path(&bam, generate_sam_header(&genome, "test")).unwrap();
        let r1 = sam("p\t99\tchr1\t1\t60\t10M\t=\t7\t16\tTTCGTTTCGT\tIIIIIIIIII\tAS:i:0");
        let r2 = sam("p\t147\tchr1\t7\t60\t10M\t=\t1\t-16\tTCGTTTTCGT\tIIIIIIIIII\tAS:i:0");
        let read2 = crate::aligner::output::revcomp(r2.seq.as_bytes());
        let (o1, o2) = five_base_emit_pe_record(
            &r1,
            &r2,
            "p",
            r1.seq.as_bytes(),
            b"IIIIIIIIII",
            &read2,
            b"IIIIIIIIII",
            &genome,
            &refid,
            false,
            true,
            false,
            0,
            0,
            &mut Counters::default(),
        )
        .unwrap()
        .emitted()
        .expect("proper pair");
        write_record(&mut w, &o1).unwrap();
        write_record(&mut w, &o2).unwrap();
        w.finish().unwrap();

        let report = dir.path().join("deconv.txt");
        staging::scope(|| run_five_base_deconvolution(&genome, &bam, &report, 0)).unwrap();
        let mut sites: Vec<(u32, String)> = std::fs::read_to_string(&report)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[1].parse().unwrap(), f[2..].join(" "))
            })
            .collect();
        sites.sort();
        let positions: Vec<u32> = sites.iter().map(|s| s.0).collect();
        assert_eq!(
            positions,
            vec![3, 4, 8, 9, 14, 15],
            "R2's CpG at 13 is counted"
        );
        let at = |p: u32| sites.iter().find(|s| s.0 == p).unwrap().1.clone();
        assert_eq!(
            at(8),
            at(3),
            "the CpG in both mates is counted once, like R1's own"
        );
        assert_eq!(at(14), at(3), "R2 counts as an OT read");
    }

    /// Emit one 5-Base pair from SAM-forward lines, reversing the mate that maps to `-`.
    fn emit_test_pair(
        genome: &Genome,
        name: &str,
        r1: &str,
        r2: &str,
        umi_len: usize,
    ) -> (crate::io::BismarkRecord, crate::io::BismarkRecord) {
        let refid = build_refid(genome);
        let (r1, r2) = (sam(r1), sam(r2));
        let read = |rec: &SamRecord| {
            let s = rec.seq.as_bytes();
            if rec.flag & 0x10 != 0 {
                crate::aligner::output::revcomp(s)
            } else {
                s.to_vec()
            }
        };
        let (q1, q2) = (vec![b'I'; r1.seq.len()], vec![b'I'; r2.seq.len()]);
        five_base_emit_pe_record(
            &r1,
            &r2,
            name,
            &read(&r1),
            &q1,
            &read(&r2),
            &q2,
            genome,
            &refid,
            false,
            true,
            false,
            0,
            umi_len,
            &mut Counters::default(),
        )
        .unwrap()
        .emitted()
        .expect("proper pair")
    }

    /// The `R2_GENOME` pair on [2,12) + [8,18): OT (99/147) or OB (83/163), named `name`.
    fn r2_genome_pair(
        genome: &Genome,
        name: &str,
        ot: bool,
        umi_len: usize,
    ) -> (crate::io::BismarkRecord, crate::io::BismarkRecord) {
        let left = "TTCGTTTCGT";
        let right = "TCGTTTTCGT";
        let (r1, r2) = if ot {
            (
                format!("{name}\t99\tchr1\t3\t60\t10M\t=\t9\t16\t{left}\tIIIIIIIIII\tAS:i:0"),
                format!("{name}\t147\tchr1\t9\t60\t10M\t=\t3\t-16\t{right}\tIIIIIIIIII\tAS:i:0"),
            )
        } else {
            (
                format!("{name}\t83\tchr1\t9\t60\t10M\t=\t3\t-16\t{right}\tIIIIIIIIII\tAS:i:0"),
                format!("{name}\t163\tchr1\t3\t60\t10M\t=\t9\t16\t{left}\tIIIIIIIIII\tAS:i:0"),
            )
        };
        emit_test_pair(genome, name, &r1, &r2, umi_len)
    }

    /// `rec` renamed, re-flagged and, with `pos1`, moved to that 1-based position.
    fn with_flags(
        rec: &crate::io::BismarkRecord,
        name: &str,
        flags: u16,
        pos1: Option<usize>,
    ) -> crate::io::BismarkRecord {
        let mut inner = rec.inner().clone();
        *inner.name_mut() = Some(name.into());
        *inner.flags_mut() = noodles_sam::alignment::record::Flags::from(flags);
        if let Some(p) = pos1 {
            *inner.alignment_start_mut() = noodles_core::Position::new(p);
        }
        crate::io::BismarkRecord::from_noodles_record(inner).unwrap()
    }

    /// `rec` with BAM QUAL (reference orientation) set to `qual`; empty means absent.
    fn with_qual(rec: &crate::io::BismarkRecord, qual: &[u8]) -> crate::io::BismarkRecord {
        let mut inner = rec.inner().clone();
        *inner.quality_scores_mut() = qual.to_vec().into();
        crate::io::BismarkRecord::from_noodles_record(inner).unwrap()
    }

    /// The deconvolution rows and the duplex report of `records`, written in that order.
    fn pass_outputs(
        genome: &Genome,
        dir: &Path,
        tag: &str,
        records: &[&crate::io::BismarkRecord],
        baseq: u8,
    ) -> (Vec<(u32, String)>, String) {
        let bam = dir.join(format!("{tag}.bam"));
        let mut w = BamWriter::from_path(&bam, generate_sam_header(genome, "test")).unwrap();
        for r in records {
            write_record(&mut w, r).unwrap();
        }
        w.finish().unwrap();
        let report = dir.join(format!("{tag}.duplex.txt"));
        staging::scope(|| run_five_base_duplex_pe(genome, &bam, &report, None, baseq)).unwrap();
        let deconv = bam.with_extension("deconv.txt");
        staging::scope(|| run_five_base_deconvolution(genome, &bam, &deconv, baseq)).unwrap();
        (
            report_rows(&deconv),
            std::fs::read_to_string(&report).unwrap(),
        )
    }

    /// Deconvolution report rows `(1-based pos, rest of the row)`, sorted.
    fn deconv_rows(genome: &Genome, bam: &Path) -> Vec<(u32, String)> {
        let report = bam.with_extension("deconv.txt");
        staging::scope(|| run_five_base_deconvolution(genome, bam, &report, 0)).unwrap();
        report_rows(&report)
    }

    /// Rows of a deconvolution report `(1-based pos, rest of the row)`, sorted.
    fn report_rows(report: &Path) -> Vec<(u32, String)> {
        let mut rows: Vec<(u32, String)> = std::fs::read_to_string(report)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[1].parse().unwrap(), f[2..].join(" "))
            })
            .collect();
        rows.sort();
        rows
    }

    const R2_GENOME: &[u8] = b"TTTTCGTTTCGTTTTCGTTTTTTT";

    /// A CTOB R2 counts as an OB read, once where it overlaps its R1.
    #[test]
    fn five_base_deconvolution_counts_a_ctob_r2_as_ob() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let bam = dir.path().join("ob.bam");
        let mut w = BamWriter::from_path(&bam, generate_sam_header(&genome, "test")).unwrap();
        let (o1, o2) = r2_genome_pair(&genome, "p", false, 0);
        write_record(&mut w, &o1).unwrap();
        write_record(&mut w, &o2).unwrap();
        w.finish().unwrap();
        let rows = deconv_rows(&genome, &bam);
        let positions: Vec<u32> = rows.iter().map(|r| r.0).collect();
        assert_eq!(positions, vec![5, 6, 10, 11, 16, 17]);
        let at = |p: u32| rows.iter().find(|r| r.0 == p).unwrap().1.clone();
        assert_eq!(at(5), at(16), "R2's CpG counts like R1's own");
        assert_eq!(at(10), at(16), "the overlap CpG is counted once");
    }

    /// With an inline UMI, an overlapping pair loses only the sites under the UMI.
    #[test]
    fn five_base_deconvolution_overlap_and_inline_umi() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let rows = |umi_len: usize| {
            let bam = dir.path().join(format!("umi{umi_len}.bam"));
            let mut w = BamWriter::from_path(&bam, generate_sam_header(&genome, "test")).unwrap();
            let (o1, o2) = r2_genome_pair(&genome, "p", true, umi_len);
            write_record(&mut w, &o1).unwrap();
            write_record(&mut w, &o2).unwrap();
            w.finish().unwrap();
            deconv_rows(&genome, &bam)
        };
        let (all, masked) = (rows(0), rows(2));
        let pos = |r: &[(u32, String)]| r.iter().map(|x| x.0).collect::<Vec<u32>>();
        let dropped: Vec<u32> = pos(&all)
            .into_iter()
            .filter(|p| !pos(&masked).contains(p))
            .collect();
        assert_eq!(
            dropped,
            vec![17],
            "R2's UMI covers the G at 17; R1's covers no CpG"
        );
        let at = |r: &[(u32, String)], p: u32| r.iter().find(|x| x.0 == p).unwrap().1.clone();
        assert_eq!(
            at(&masked, 10),
            at(&masked, 5),
            "the overlap CpG is still counted once"
        );
    }

    /// A pair skipped for a contig missing from the genome still pairs its R2.
    #[test]
    fn five_base_deconvolution_pairs_an_r2_whose_pair_is_skipped() {
        let dir = tempfile::TempDir::new().unwrap();
        let mut both = five_base_genome("chr1", R2_GENOME);
        both.chromosomes.insert("chr2".into(), R2_GENOME.to_vec());
        both.sq_order.push("chr2".into());
        let line = |n: &str, f: u16, chr: &str, pos: u32, mpos: u32, tlen: i32, seq: &str| {
            format!("{n}\t{f}\t{chr}\t{pos}\t60\t10M\t=\t{mpos}\t{tlen}\t{seq}\tIIIIIIIIII\tAS:i:0")
        };
        let (left, right) = ("TTCGTTTCGT", "TCGTTTTCGT");
        let bam = dir.path().join("skip.bam");
        let mut w = BamWriter::from_path(&bam, generate_sam_header(&both, "test")).unwrap();
        for chr in ["chr2", "chr1"] {
            let (o1, o2) = emit_test_pair(
                &both,
                chr,
                &line(chr, 99, chr, 3, 9, 16, left),
                &line(chr, 147, chr, 9, 3, -16, right),
                0,
            );
            write_record(&mut w, &o1).unwrap();
            write_record(&mut w, &o2).unwrap();
        }
        w.finish().unwrap();
        let mut chr1_only = five_base_genome("chr1", R2_GENOME);
        chr1_only.sq_order.push("chr2".into());
        let rows = deconv_rows(&chr1_only, &bam);
        assert_eq!(rows.len(), 6, "the chr1 pair's sites only");
    }

    /// #1237: an `N` at a CpG cytosine is no call.
    #[test]
    fn five_base_deconvolution_skips_n() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let line = |n: &str, f: u16, pos: u32, mpos: u32, tlen: i32, seq: &str| {
            format!("{n}\t{f}\tchr1\t{pos}\t60\t10M\t=\t{mpos}\t{tlen}\t{seq}\tIIIIIIIIII\tAS:i:0")
        };
        let right = line("p", 147, 9, 3, -16, "TCGTTTTCGT");
        let rows = |left: &str| {
            let (o1, o2) = emit_test_pair(&genome, "p", &line("p", 99, 3, 9, 16, left), &right, 0);
            pass_outputs(&genome, dir.path(), left, &[&o1, &o2], 0).0
        };
        let clean = rows("TTCGTTTCGT");
        let without =
            |p: u32| -> Vec<(u32, String)> { clean.iter().filter(|r| r.0 != p).cloned().collect() };
        // R1 alone reads the `+` cytosine at 0-based 4 and the `-` one at 5.
        assert_eq!(rows("TTNGTTTCGT"), without(5), "N at the + cytosine");
        assert_eq!(rows("TTCNTTTCGT"), without(6), "N at the - cytosine");
    }

    /// #1237: a base that is neither allele of the CpG cytosine is no call.
    #[test]
    fn five_base_deconvolution_and_duplex_skip_a_mismatch() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let (t1, t2) = r2_genome_pair(&genome, "t", true, 0);
        let (b1, b2) = r2_genome_pair(&genome, "b", false, 0);
        // An `A` at the `+` cytosine at 0-based 15, read by the top pair's R2 only.
        let mut seq = t2.inner().sequence().as_ref().to_vec();
        assert_eq!(seq[7], b'C');
        seq[7] = b'A';
        let mut inner = t2.inner().clone();
        *inner.sequence_mut() = seq.into();
        let t2a = crate::io::BismarkRecord::from_noodles_record(inner).unwrap();
        let (rows, duplex) = pass_outputs(&genome, dir.path(), "mm", &[&t1, &t2a, &b1, &b2], 0);
        let family = duplex.lines().find(|l| !l.starts_with('#')).unwrap();
        assert_eq!(family, "chr1\t2\t18\tNA\t2+2\t0\t5\t0", "{duplex}");
        let at = |p: u32| rows.iter().find(|r| r.0 == p).unwrap().1.clone();
        assert_eq!(
            at(16),
            "+ undetermined 0 0 NA",
            "only the opposite-strand read is left"
        );
    }

    /// #1237: an `N` at a `-` cytosine is no call in the duplex too.
    #[test]
    fn five_base_duplex_pe_skips_n_at_a_minus_cytosine() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let (t1, t2) = r2_genome_pair(&genome, "t", true, 0);
        let (b1, b2) = r2_genome_pair(&genome, "b", false, 0);
        // The bottom pair's R2 alone reads the `-` cytosine at 0-based 5 on its own strand.
        let mut seq = b2.inner().sequence().as_ref().to_vec();
        assert_eq!(seq[3], b'G');
        seq[3] = b'N';
        let mut inner = b2.inner().clone();
        *inner.sequence_mut() = seq.into();
        let b2n = crate::io::BismarkRecord::from_noodles_record(inner).unwrap();
        let (_, duplex) = pass_outputs(&genome, dir.path(), "minus", &[&t1, &t2, &b1, &b2n], 0);
        let family = duplex.lines().find(|l| !l.starts_with('#')).unwrap();
        assert_eq!(family, "chr1\t2\t18\tNA\t2+2\t0\t5\t0", "{duplex}");
    }

    /// #1237: with `--five_base_baseq`, a base below the threshold is no call.
    #[test]
    fn five_base_deconvolution_and_duplex_honour_baseq() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let (t1, t2) = r2_genome_pair(&genome, "t", true, 0);
        let (b1, b2) = r2_genome_pair(&genome, "b", false, 0);
        // Phred 2 at R1's `+` cytosine at 0-based 4 (R1 starts at 2).
        let mut q = vec![40u8; 10];
        q[2] = 2;
        let t1q = with_qual(&t1, &q);
        let run = |tag: &str, baseq: u8| {
            pass_outputs(&genome, dir.path(), tag, &[&t1q, &t2, &b1, &b2], baseq)
        };
        let clean = pass_outputs(&genome, dir.path(), "hi", &[&t1, &t2, &b1, &b2], 0);
        assert_eq!(run("q0", 0), clean, "off");
        assert_eq!(run("q2", 2), clean, "Phred 2 is not below 2");
        let (rows, duplex) = run("q20", 20);
        let family = duplex.lines().find(|l| !l.starts_with('#')).unwrap();
        assert_eq!(family, "chr1\t2\t18\tNA\t2+2\t0\t5\t0", "{duplex}");
        let at = |r: &[(u32, String)], p: u32| r.iter().find(|x| x.0 == p).map(|x| x.1.clone());
        assert_eq!(at(&clean.0, 5).as_deref(), Some("+ undetermined 0 1 0.00"));
        assert_eq!(at(&rows, 5).as_deref(), Some("+ undetermined 0 0 NA"));
    }

    /// #1237: a record without QUAL still has its bases called under `--five_base_baseq`.
    #[test]
    fn five_base_walk_counts_bases_without_qual() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let (t1, t2) = r2_genome_pair(&genome, "t", true, 0);
        let (b1, b2) = r2_genome_pair(&genome, "b", false, 0);
        let clean = pass_outputs(&genome, dir.path(), "q", &[&t1, &t2, &b1, &b2], 0);
        let bare: Vec<crate::io::BismarkRecord> = [&t1, &t2, &b1, &b2]
            .iter()
            .map(|r| with_qual(r, &[]))
            .collect();
        let refs: Vec<&crate::io::BismarkRecord> = bare.iter().collect();
        assert!(bare[0].inner().quality_scores().as_ref().is_empty());
        assert_eq!(pass_outputs(&genome, dir.path(), "noq", &refs, 20), clean);
    }

    /// A `R2_GENOME` pair: R1 `r1` on [2,12) (CIGAR `cigar1`), R2 `r2` on [8,18), top strand.
    fn r2_genome_top_pair(
        genome: &Genome,
        name: &str,
        cigar1: &str,
        r1: &str,
        r2: &str,
        umi_len: usize,
    ) -> (crate::io::BismarkRecord, crate::io::BismarkRecord) {
        let q1 = "I".repeat(r1.len());
        let q2 = "I".repeat(r2.len());
        emit_test_pair(
            genome,
            name,
            &format!("{name}\t99\tchr1\t3\t60\t{cigar1}\t=\t9\t16\t{r1}\t{q1}\tAS:i:0"),
            &format!("{name}\t147\tchr1\t9\t60\t10M\t=\t3\t-16\t{r2}\t{q2}\tAS:i:0"),
            umi_len,
        )
    }

    const R2_LEFT: &str = "TTCGTTTCGT";
    const R2_RIGHT: &str = "TCGTTTTCGT";

    /// #1238: where R1 reads an `N` in the overlap, R2's base fills the CpG.
    #[test]
    fn five_base_deconvolution_r2_fills_r1_n() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let (c1, c2) = r2_genome_top_pair(&genome, "p", "10M", R2_LEFT, R2_RIGHT, 0);
        let clean = pass_outputs(&genome, dir.path(), "clean", &[&c1, &c2], 0);
        // R1's `N` at the overlap `+` cytosine at 0-based 9.
        let (n1, n2) = r2_genome_top_pair(&genome, "p", "10M", "TTCGTTTNGT", R2_RIGHT, 0);
        assert_eq!(
            pass_outputs(&genome, dir.path(), "n", &[&n1, &n2], 0),
            clean
        );
    }

    /// #1238: where R1's base is below `--five_base_baseq` in the overlap, R2's base counts.
    #[test]
    fn five_base_duplex_pe_r2_fills_r1_low_quality() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let (t1, t2) = r2_genome_pair(&genome, "t", true, 0);
        let (b1, b2) = r2_genome_pair(&genome, "b", false, 0);
        let clean = pass_outputs(&genome, dir.path(), "clean", &[&t1, &t2, &b1, &b2], 20);
        // Phred 2 at R1's overlap `+` cytosine at 0-based 9 (R1 starts at 2).
        let mut q = vec![40u8; 10];
        q[7] = 2;
        let t1q = with_qual(&t1, &q);
        let low = pass_outputs(&genome, dir.path(), "low", &[&t1q, &t2, &b1, &b2], 20);
        let family = low.1.lines().find(|l| !l.starts_with('#')).unwrap();
        assert_eq!(family, "chr1\t2\t18\tNA\t2+2\t0\t6\t0", "{}", low.1);
        assert_eq!(low, clean);
    }

    /// #1238: a mismatching R1 base is information, so it still hides R2's base.
    #[test]
    fn five_base_r1_mismatch_still_blocks_r2() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let (c1, c2) = r2_genome_top_pair(&genome, "p", "10M", R2_LEFT, R2_RIGHT, 0);
        let clean = pass_outputs(&genome, dir.path(), "clean", &[&c1, &c2], 0).0;
        // A `C` at the overlap `-` cytosine at 0-based 10.
        let (m1, m2) = r2_genome_top_pair(&genome, "p", "10M", "TTCGTTTCCT", R2_RIGHT, 0);
        let rows = pass_outputs(&genome, dir.path(), "mm", &[&m1, &m2], 0).0;
        let without_11: Vec<(u32, String)> = clean.into_iter().filter(|r| r.0 != 11).collect();
        assert_eq!(rows, without_11);
    }

    /// #1238: where R1 has a deletion over an overlap CpG, R2's base fills it.
    #[test]
    fn five_base_deconvolution_r2_fills_r1_deletion() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let (c1, c2) = r2_genome_top_pair(&genome, "p", "10M", R2_LEFT, R2_RIGHT, 0);
        let clean = pass_outputs(&genome, dir.path(), "clean", &[&c1, &c2], 0);
        // R1 deletes the `+` cytosine at 0-based 9.
        let (d1, d2) = r2_genome_top_pair(&genome, "p", "7M1D2M", "TTCGTTTGT", R2_RIGHT, 0);
        assert_eq!(u16::from(d1.inner().flags()) & 0x40, 0x40);
        assert_eq!(
            pass_outputs(&genome, dir.path(), "del", &[&d1, &d2], 0),
            clean
        );
    }

    /// #1238: a masked inline UMI in R1 still hides the R2 bases under it.
    #[test]
    fn five_base_r1_masked_umi_still_blocks_r2() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let line = |f: u16, tlen: i32| {
            format!("p\t{f}\tchr1\t3\t60\t10M\t=\t3\t{tlen}\t{R2_LEFT}\tIIIIIIIIII\tAS:i:0")
        };
        // Both mates on [2,12); R1's 3-base UMI covers 0-based 2-4.
        let (r1, r2) = emit_test_pair(&genome, "p", &line(99, 10), &line(147, -10), 3);
        let rows = pass_outputs(&genome, dir.path(), "umi", &[&r1, &r2], 0).0;
        assert!(
            rows.iter().all(|r| r.0 != 5),
            "no call under R1's UMI: {rows:?}"
        );
    }

    /// #1238: a deletion next to R1's masked UMI is not between called bases, so it still
    /// hides R2's base.
    #[test]
    fn five_base_deletion_beside_r1_mask_still_blocks_r2() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        // Both mates on [2,12); R1 deletes the `+` cytosine at 0-based 4 inside its 3-base UMI.
        let (r1, r2) = emit_test_pair(
            &genome,
            "p",
            "p\t99\tchr1\t3\t60\t2M1D7M\t=\t3\t10\tTTGTTTCGT\tIIIIIIIII\tAS:i:0",
            &format!("p\t147\tchr1\t3\t60\t10M\t=\t3\t-10\t{R2_LEFT}\tIIIIIIIIII\tAS:i:0"),
            3,
        );
        let rows = pass_outputs(&genome, dir.path(), "mdel", &[&r1, &r2], 0).0;
        assert!(rows.iter().all(|r| r.0 != 5), "{rows:?}");
    }

    /// #1238: an R1's no-call positions do not carry over to the next pair.
    #[test]
    fn five_base_r1_gaps_reset_per_pair() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let (b1, b2) = r2_genome_top_pair(&genome, "b", "10M", R2_LEFT, R2_RIGHT, 0);
        // The duplex pass drops a record without a mate position: B's R1 but not its R2.
        let mut inner = b1.inner().clone();
        *inner.mate_alignment_start_mut() = None;
        let b1x = crate::io::BismarkRecord::from_noodles_record(inner).unwrap();
        let (c1, c2) = r2_genome_pair(&genome, "c", false, 0);
        let duplex = |a1_seq: &str, tag: &str| {
            // A lone R1 before pair B, in a family of its own (mate at 10).
            let (a1, _) = emit_test_pair(
                &genome,
                "a",
                &format!("a\t99\tchr1\t3\t60\t10M\t=\t10\t17\t{a1_seq}\tIIIIIIIIII\tAS:i:0"),
                "a\t147\tchr1\t10\t60\t10M\t=\t3\t-17\tCGTTTTCGTT\tIIIIIIIIII\tAS:i:0",
                0,
            );
            pass_outputs(&genome, dir.path(), tag, &[&a1, &b1x, &b2, &c1, &c2], 0).1
        };
        // `N`s at the overlap cytosines 9 and 10 in A's R1 must not open B's R1 span.
        let with_gaps = duplex("TTCGTTTNNT", "gaps");
        assert!(with_gaps.contains("\t1+2\t"), "{with_gaps}");
        assert_eq!(with_gaps, duplex(R2_LEFT, "clean"));
    }

    /// #1236: both passes ignore secondary and supplementary records.
    #[test]
    fn five_base_passes_skip_secondary_and_supplementary() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let (t1, t2) = r2_genome_pair(&genome, "t", true, 0);
        let (b1, b2) = r2_genome_pair(&genome, "b", false, 0);
        let clean = pass_outputs(&genome, dir.path(), "clean", &[&t1, &t2, &b1, &b2], 0);
        // A secondary copy of R1 outside R1's span, between R1 and its R2.
        let sec = with_flags(&t1, "t", 99 | 0x100, Some(13));
        let with_sec = pass_outputs(&genome, dir.path(), "sec", &[&t1, &sec, &t2, &b1, &b2], 0);
        assert_eq!(with_sec, clean, "secondary R1");
        // A supplementary record of another read between R1 and its R2.
        let sup = with_flags(&t2, "x", 147 | 0x800, None);
        let with_sup = pass_outputs(&genome, dir.path(), "sup", &[&t1, &sup, &t2, &b1, &b2], 0);
        assert_eq!(with_sup, clean, "supplementary R2");
        // A supplementary part of R1 outside R1's span, between R1 and its R2.
        let sup1 = with_flags(&t1, "t", 99 | 0x800, Some(13));
        let with_sup1 = pass_outputs(&genome, dir.path(), "sup1", &[&t1, &sup1, &t2, &b1, &b2], 0);
        assert_eq!(with_sup1, clean, "supplementary R1");
    }

    /// An R2 that does not directly follow its R1 stops the pass.
    #[test]
    fn five_base_deconvolution_rejects_an_r2_away_from_its_r1() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let bam = dir.path().join("interleaved.bam");
        let mut w = BamWriter::from_path(&bam, generate_sam_header(&genome, "test")).unwrap();
        let (a1, a2) = r2_genome_pair(&genome, "a", true, 0);
        let (b1, b2) = r2_genome_pair(&genome, "b", true, 0);
        for r in [&a1, &b1, &a2, &b2] {
            write_record(&mut w, r).unwrap();
        }
        w.finish().unwrap();
        let report = dir.path().join("x.txt");
        let err = staging::scope(|| run_five_base_deconvolution(&genome, &bam, &report, 0))
            .unwrap_err()
            .to_string();
        assert!(err.contains("R2 'a' does not follow its R1"), "{err}");
    }

    /// #1211: the duplex family pass counts no CpG from a dovetail overhang or an inline UMI.
    #[test]
    fn five_base_duplex_skips_overhang_and_umi_bases() {
        let dir = tempfile::TempDir::new().unwrap();
        let family = |umi_len: usize| {
            let (genome, _, bam) = five_base_dovetail_duplex_bam(dir.path(), umi_len);
            let report = dir.path().join(format!("duplex{umi_len}.txt"));
            staging::scope(|| run_five_base_duplex_pe(&genome, &bam, &report, None, 0)).unwrap();
            let text = std::fs::read_to_string(&report).unwrap();
            let line = text.lines().find(|l| !l.starts_with('#')).unwrap();
            let f: Vec<&str> = line.split('\t').collect();
            let sites: u32 = f[5..8].iter().map(|n| n.parse::<u32>().unwrap()).sum();
            (f[1..5].join(" "), sites)
        };
        let fam = "6 16 NA 2+2".to_string();
        assert_eq!(
            family(0),
            (fam.clone(), 2),
            "the fragment CpG's 2 cytosines"
        );
        assert_eq!(family(4), (fam, 0), "the UMI covers them");
    }

    /// #1222: in a PE duplex family, R2 counts on its molecule's strand. One molecule over
    /// `TTTTTTTTTTTTTTTT CG TTTTTTTT`, the top-strand C at 16 methylated, as a top-strand pair
    /// (R1 forward on [2,12), R2 reverse on [12,22)) and a bottom-strand pair (R1 reverse on
    /// [12,22), R2 forward on [2,12)). The CpG is read only by the top pair's R2 and the
    /// bottom pair's R1, both reverse.
    #[test]
    fn five_base_duplex_pe_counts_r2_on_its_molecule_strand() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", b"TTTTTTTTTTTTTTTTCGTTTTTTTT");
        let refid = build_refid(&genome);
        let bam = dir.path().join("pe.bam");
        let mut w = BamWriter::from_path(&bam, generate_sam_header(&genome, "test")).unwrap();
        let (left, top, bottom) = ("TTTTTTTTTT", "TTTTTGTTTT", "TTTTCGTTTT");
        for (q, f1, p1, s1, f2, p2, s2, t) in [
            ("top", 99, 3, left, 147, 13, top, 20),
            ("bot", 83, 13, bottom, 163, 3, left, -20),
        ] {
            let line = |flag: u16, pos: u32, mpos: u32, seq: &str, tlen: i32| {
                sam(&format!(
                    "{q}\t{flag}\tchr1\t{pos}\t60\t10M\t=\t{mpos}\t{tlen}\t{seq}\tIIIIIIIIII\tAS:i:0"
                ))
            };
            let (r1, r2) = (line(f1, p1, p2, s1, t), line(f2, p2, p1, s2, -t));
            let read = |rec: &SamRecord| {
                let s = rec.seq.as_bytes();
                if rec.flag & 0x10 != 0 {
                    crate::aligner::output::revcomp(s)
                } else {
                    s.to_vec()
                }
            };
            let (o1, o2) = five_base_emit_pe_record(
                &r1,
                &r2,
                q,
                &read(&r1),
                b"IIIIIIIIII",
                &read(&r2),
                b"IIIIIIIIII",
                &genome,
                &refid,
                false,
                true,
                false,
                0,
                0,
                &mut Counters::default(),
            )
            .unwrap()
            .emitted()
            .expect("proper pair");
            write_record(&mut w, &o1).unwrap();
            write_record(&mut w, &o2).unwrap();
        }
        w.finish().unwrap();

        let report = dir.path().join("duplex.txt");
        staging::scope(|| run_five_base_duplex_pe(&genome, &bam, &report, None, 0)).unwrap();
        let text = std::fs::read_to_string(&report).unwrap();
        let family = text.lines().find(|l| !l.starts_with('#')).unwrap();
        // Both cytosines of the CpG see their own strand and the opposite one: no variant,
        // two methylation-class sites (the `+` one methylated, the `-` one not).
        assert_eq!(family, "chr1\t2\t22\tNA\t2+2\t0\t2\t0", "{text}");
    }

    /// #1227: a CpG read by both mates of one pair counts once in the duplex totals.
    #[test]
    fn five_base_duplex_pe_counts_overlap_once() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let bam = dir.path().join("overlap.bam");
        let mut w = BamWriter::from_path(&bam, generate_sam_header(&genome, "test")).unwrap();
        for (name, ot) in [("t", true), ("b", false)] {
            let (o1, o2) = r2_genome_pair(&genome, name, ot, 0);
            write_record(&mut w, &o1).unwrap();
            write_record(&mut w, &o2).unwrap();
        }
        w.finish().unwrap();
        let report = dir.path().join("duplex.txt");
        let s =
            staging::scope(|| run_five_base_duplex_pe(&genome, &bam, &report, None, 0)).unwrap();
        let text = std::fs::read_to_string(&report).unwrap();
        let family = text.lines().find(|l| !l.starts_with('#')).unwrap();
        assert_eq!(family, "chr1\t2\t18\tNA\t2+2\t0\t6\t0", "{text}");
        // Six CpG cytosines, one own-strand call each; the overlap [8,12) is not doubled.
        assert_eq!((s.total_calls, s.methylated_calls), (6, 0));
    }

    /// #1227: in the overlap R1's call stands; a 5mC both mates show counts once.
    #[test]
    fn five_base_duplex_pe_overlap_keeps_r1s_call() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        // R1 reads a T (5mC) at the overlap CpG cytosine 9; R2 reads `r2_right` there.
        let totals = |r2_right: &str| {
            let bam = dir.path().join(format!("{r2_right}.bam"));
            let mut w = BamWriter::from_path(&bam, generate_sam_header(&genome, "test")).unwrap();
            let (t1, t2) = emit_test_pair(
                &genome,
                "t",
                "t\t99\tchr1\t3\t60\t10M\t=\t9\t16\tTTCGTTTTGT\tIIIIIIIIII\tAS:i:0",
                &format!("t\t147\tchr1\t9\t60\t10M\t=\t3\t-16\t{r2_right}\tIIIIIIIIII\tAS:i:0"),
                0,
            );
            let (b1, b2) = r2_genome_pair(&genome, "b", false, 0);
            for r in [&t1, &t2, &b1, &b2] {
                write_record(&mut w, r).unwrap();
            }
            w.finish().unwrap();
            let report = dir.path().join(format!("{r2_right}.txt"));
            let s = staging::scope(|| run_five_base_duplex_pe(&genome, &bam, &report, None, 0))
                .unwrap();
            (s.total_calls, s.methylated_calls)
        };
        assert_eq!(totals("TTGTTTTCGT"), (6, 1), "both mates show the 5mC");
        assert_eq!(totals("TCGTTTTCGT"), (6, 1), "R2 shows a C; R1's T stands");
    }

    /// #1227 with an inline UMI: the masked R2 end drops its site, the overlap still counts once.
    #[test]
    fn five_base_duplex_pe_overlap_with_inline_umi() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let bam = dir.path().join("umi.bam");
        let mut w = BamWriter::from_path(&bam, generate_sam_header(&genome, "test")).unwrap();
        for (name, ot) in [("t", true), ("b", false)] {
            let (o1, o2) = r2_genome_pair(&genome, name, ot, 2);
            write_record(&mut w, &o1).unwrap();
            write_record(&mut w, &o2).unwrap();
        }
        w.finish().unwrap();
        let report = dir.path().join("duplex.txt");
        let s =
            staging::scope(|| run_five_base_duplex_pe(&genome, &bam, &report, None, 0)).unwrap();
        let text = std::fs::read_to_string(&report).unwrap();
        let family = text.lines().find(|l| !l.starts_with('#')).unwrap();
        // The UMIs at the reverse mates' 5' ends cover the G at 16; it has no own-strand call.
        assert_eq!(family, "chr1\t2\t18\tNA\t2+2\t0\t5\t0", "{text}");
        assert_eq!((s.total_calls, s.methylated_calls), (5, 0));
    }

    /// An R2 that does not directly follow its R1 stops the PE duplex pass.
    #[test]
    fn five_base_duplex_pe_rejects_an_r2_away_from_its_r1() {
        let dir = tempfile::TempDir::new().unwrap();
        let genome = five_base_genome("chr1", R2_GENOME);
        let bam = dir.path().join("interleaved.bam");
        let mut w = BamWriter::from_path(&bam, generate_sam_header(&genome, "test")).unwrap();
        let (a1, a2) = r2_genome_pair(&genome, "a", true, 0);
        let (b1, b2) = r2_genome_pair(&genome, "b", true, 0);
        for r in [&a1, &b1, &a2, &b2] {
            write_record(&mut w, r).unwrap();
        }
        w.finish().unwrap();
        let report = dir.path().join("x.txt");
        let err = staging::scope(|| run_five_base_duplex_pe(&genome, &bam, &report, None, 0))
            .unwrap_err()
            .to_string();
        assert!(err.contains("R2 'a' does not follow its R1"), "{err}");
    }

    /// #1211: the duplex consensus calls no CpG from a dovetail overhang or an inline UMI.
    #[test]
    fn five_base_consensus_skips_overhang_and_umi_bases() {
        let dir = tempfile::TempDir::new().unwrap();
        let xms = |umi_len: usize| {
            let (genome, refid, bam) = five_base_dovetail_duplex_bam(dir.path(), umi_len);
            let out = dir.path().join(format!("cons{umi_len}.bam"));
            let header = generate_sam_header(&genome, "test");
            staging::scope(|| {
                run_five_base_consensus(
                    &genome,
                    &refid,
                    &[bam.as_path()],
                    EmitPaths::Duplex(&out),
                    &header,
                    None,
                    0,
                )
            })
            .unwrap();
            let mut reader = crate::io::BamReader::from_path_without_sort_check(&out).unwrap();
            reader
                .records()
                .map(|r| {
                    let r = r.unwrap();
                    String::from_utf8(crate::io::tags::xm(r.inner().data()).unwrap().to_vec())
                        .unwrap()
                })
                .collect::<Vec<_>>()
        };
        // Span [6,16): the `+` call of the fragment CpG at 10, the `-` call at 11.
        assert_eq!(xms(0), vec!["....z.....", ".....z...."]);
        assert_eq!(xms(4), vec![".........."; 2]);
    }

    /// Pointing-apart pairs are rejected and count as no alignment, like same-strand pairs.
    #[test]
    fn five_base_emit_pe_rejects_outward_pairs_and_counts_them_as_no_alignment() {
        let genome = five_base_genome("chr1", b"AACGAATTTTAACGAATTTT");
        let refid = build_refid(&genome);
        let r1 = sam("p\t99\tchr1\t11\t60\t4M\t=\t1\t0\tAACG\tIIII\tAS:i:0");
        let r2 = sam("p\t147\tchr1\t1\t60\t4M\t=\t11\t0\tAACG\tIIII\tAS:i:0");
        let mut c = Counters::default();
        let out = five_base_emit_pe_record(
            &r1, &r2, "p", b"AACG", b"IIII", b"CGTT", b"IIII", &genome, &refid, false, true, false,
            0, 0, &mut c,
        )
        .unwrap()
        .emitted();
        assert!(out.is_none());
        assert_eq!(c.five_base_pair_orientation_rejected, 1);
        assert_eq!(c.no_single_alignment_found, 1);
        assert_eq!(c.unique_best_alignment_count, 0);
    }

    /// `five_base_next_primary` skips `@` headers + secondary (0x100) / supplementary
    /// (0x800) lines and returns primaries in order.
    #[test]
    fn five_base_next_primary_skips_headers_and_secondary() {
        let sam = "@HD\tVN:1.0\n\
                   @SQ\tSN:chr1\tLN:10\n\
                   r1\t0\tchr1\t3\t60\t4M\t*\t0\t0\tTGAA\tIIII\n\
                   r1\t256\tchr1\t7\t0\t4M\t*\t0\t0\tTGAA\tIIII\n\
                   r2\t16\tchr1\t3\t60\t4M\t*\t0\t0\tTGAA\tIIII\n";
        let mut reader = std::io::BufReader::new(sam.as_bytes());
        let mut line = String::new();
        let a = five_base_next_primary(&mut reader, &mut line)
            .unwrap()
            .unwrap();
        assert_eq!(a.qname, "r1");
        assert_eq!(a.flag, 0);
        let b = five_base_next_primary(&mut reader, &mut line)
            .unwrap()
            .unwrap();
        assert_eq!(b.qname, "r2"); // the 0x100 secondary line was skipped
        assert_eq!(b.flag, 16);
        assert!(
            five_base_next_primary(&mut reader, &mut line)
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn barcode_umi_notice_emitted_when_fields_missing() {
        let mut c = Counters::default();
        // nothing missing → no warning in the end-of-run summary.
        assert!(!counters_summary("r.fq", &c).contains("WARNING:"));
        // umi missing only → exactly the UMI warning (count surfaced).
        c.add_umi_missing = 3;
        let s = counters_summary("r.fq", &c);
        assert!(s.contains("--add_umi set, but 3 read(s) had an empty UMI field"));
        assert!(!s.contains("--add_barcode set"));
        // both missing, PE summary path → both warning lines present, "read pair(s)" noun.
        c.add_barcode_missing = 1;
        let s = counters_summary_pe("r1.fq", "r2.fq", &c);
        assert!(s.contains("--add_barcode set, but 1 read pair(s)"));
        assert!(s.contains("--add_umi set, but 3 read pair(s)"));
    }

    #[test]
    fn strip_conv_tag_ct_ga_and_fail_loud() {
        // happy paths: the base id + which pass.
        assert_eq!(strip_conv_tag("read1__CT").unwrap(), ("read1", ConvTag::Ct));
        assert_eq!(strip_conv_tag("read1__GA").unwrap(), ("read1", ConvTag::Ga));
        // a base id that itself contains a double underscore is fine (strip ONE tag).
        assert_eq!(
            strip_conv_tag("r_a__b__GA").unwrap(),
            ("r_a__b", ConvTag::Ga)
        );
        // fail-loud: an untagged qname is NEVER silently mis-partitioned.
        let err = strip_conv_tag("read1").unwrap_err();
        assert!(format!("{err}").contains("__CT/__GA conversion tag"));
    }

    /// Epic 06152026: the SE in-process rammap selection predicate (V4 + V5). #995 dropped
    /// the `multicore` term (the in-process path is now N-threaded for ANY N — fork-worker
    /// safety is via the `pipeline()` short-circuit + the `aligner == Rammap` conjunct). Runs
    /// on BOTH builds — "selected" is true iff the feature is compiled in (`cfg!` first conjunct).
    #[test]
    fn inprocess_rammap_predicate_truth_table() {
        use crate::aligner::config::{Aligner, ReadFormat};
        // rev2 (Alt-1): rammap + NOT opted-out + FastQ selects in-process IFF the feature is on.
        let selected = cfg!(feature = "rammap-inprocess");
        assert_eq!(
            inprocess_rammap_selected(Aligner::Rammap, false, ReadFormat::FastQ),
            selected
        );
        // Opted OUT (`--rammap_subprocess`) → subprocess, on both builds.
        assert!(!inprocess_rammap_selected(
            Aligner::Rammap,
            true,
            ReadFormat::FastQ
        ));
        // Wrong aligner → subprocess even by default (no opt-out), on both builds.
        assert!(!inprocess_rammap_selected(
            Aligner::Bowtie2,
            false,
            ReadFormat::FastQ
        ));
        assert!(!inprocess_rammap_selected(
            Aligner::Hisat2,
            false,
            ReadFormat::FastQ
        ));
        assert!(!inprocess_rammap_selected(
            Aligner::Minimap2,
            false,
            ReadFormat::FastQ
        ));
        assert!(!inprocess_rammap_selected(
            Aligner::BwaMem3,
            false,
            ReadFormat::FastQ
        ));
        // FastA → subprocess even by default (the in-process stream is 4-line FastQ-only).
        assert!(!inprocess_rammap_selected(
            Aligner::Rammap,
            false,
            ReadFormat::FastA
        ));
    }

    /// A canned [`SamStream`] over a fixed record list — for `spill_stream_to_file`.
    struct VecStream {
        recs: Vec<crate::aligner::align::SamRecord>,
        idx: usize,
    }
    impl crate::aligner::align::SamStream for VecStream {
        fn current(&self) -> Option<&crate::aligner::align::SamRecord> {
            self.recs.get(self.idx)
        }
        fn advance(&mut self) -> Result<()> {
            self.idx += 1;
            Ok(())
        }
    }

    /// `spill_stream_to_file` writes every record's `raw_line` in stream order, and a
    /// `FileSamStream` replays them byte-identically — INCLUDING a FLAG-4 miss line
    /// (the common ~50%-per-pass case). This is the round-trip the sequential exec
    /// model relies on (pass 1 spilled to disk == pass 1 live).
    #[test]
    fn spill_stream_to_file_round_trips_incl_unmapped() {
        let dir = tempfile::TempDir::new().unwrap();
        let p = dir.path().join("ct_pass.sam");
        let lines = [
            "r1\t0\tchr1_CT_converted\t1\t255\t6M\t*\t0\t0\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
            "r2\t4\t*\t0\t0\t*\t*\t0\t0\tACGTAC\tFFFFFF", // FLAG-4 miss
            "r3\t16\tchr1_GA_converted\t5\t255\t6M\t*\t0\t0\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
        ];
        let recs: Vec<_> = lines
            .iter()
            .map(|l| crate::aligner::align::SamRecord::parse(l).unwrap())
            .collect();
        let mut stream = VecStream {
            recs: recs.clone(),
            idx: 0,
        };
        let n = spill_stream_to_file(&mut stream, &p).unwrap();
        assert_eq!(n, 3);

        let mut replay = crate::aligner::align::FileSamStream::open(&p).unwrap();
        for orig in &recs {
            assert_eq!(replay.current().unwrap(), orig);
            replay.advance().unwrap();
        }
        assert!(replay.current().is_none());
    }

    /// An empty stream spills a zero-record (empty) file → the replay is immediately
    /// at EOF (the empty-input edge of the sequential path).
    #[test]
    fn spill_stream_to_file_empty_stream() {
        let dir = tempfile::TempDir::new().unwrap();
        let p = dir.path().join("ct_pass.sam");
        let mut stream = VecStream {
            recs: Vec::new(),
            idx: 0,
        };
        assert_eq!(spill_stream_to_file(&mut stream, &p).unwrap(), 0);
        assert!(
            crate::aligner::align::FileSamStream::open(&p)
                .unwrap()
                .current()
                .is_none()
        );
    }

    /// A canned [`PairedSamStream`] over a fixed pair list — for `spill_pe_stream_to_file`.
    struct VecPairStream {
        pairs: Vec<crate::aligner::align::SamPair>,
        idx: usize,
    }
    impl PairedSamStream for VecPairStream {
        fn current_pair(&self) -> Option<&crate::aligner::align::SamPair> {
            self.pairs.get(self.idx)
        }
        fn advance_pair(&mut self) -> Result<()> {
            self.idx += 1;
            Ok(())
        }
    }

    /// `spill_pe_stream_to_file` writes both `raw_line`s of every pair (read1 then
    /// read2), and a `PairedFileSamStream` replays the identical pairs — INCLUDING a
    /// (77,141) miss pair. The PE analog of `spill_stream_to_file_round_trips_incl_
    /// unmapped`; the round-trip the sequential PE exec model relies on.
    #[test]
    fn spill_pe_stream_to_file_round_trips_incl_miss() {
        let dir = tempfile::TempDir::new().unwrap();
        let p = dir.path().join("ct_pass.sam");
        let mk = |l1: &str, l2: &str| crate::aligner::align::SamPair::from_lines(l1, l2).unwrap();
        let pairs = vec![
            mk(
                "a/1\t99\tchr1_CT_converted\t1\t40\t6M\t=\t1\t6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
                "a/2\t147\tchr1_CT_converted\t1\t40\t6M\t=\t1\t-6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
            ),
            // a (77,141) miss pair — the common ~50%-per-pass case.
            mk(
                "b/1\t77\t*\t0\t0\t*\t*\t0\t0\tACGTAC\tFFFFFF",
                "b/2\t141\t*\t0\t0\t*\t*\t0\t0\tACGTAC\tFFFFFF",
            ),
        ];
        let mut stream = VecPairStream {
            pairs: pairs.clone(),
            idx: 0,
        };
        let n = spill_pe_stream_to_file(&mut stream, &p).unwrap();
        assert_eq!(n, 2);

        let mut replay = PairedFileSamStream::open(&p).unwrap();
        for orig in &pairs {
            assert_eq!(replay.current_pair().unwrap(), orig);
            replay.advance_pair().unwrap();
        }
        assert!(replay.current_pair().is_none());
    }

    #[test]
    fn spill_stream_to_file_crosses_bgzf_blocks() {
        // A BGZF block holds <= 64 KiB; a spill larger than one block exercises the
        // cross-block `read_line` reassembly path the small fixtures above never reach
        // (the one BGZF-specific risk on the read side, issue #1019).
        let dir = tempfile::TempDir::new().unwrap();
        let p = dir.path().join("ct_pass.sam.gz");
        // ~2000 records × ~80 B ≈ 160 KB >> 64 KiB → several BGZF blocks.
        let lines: Vec<String> = (0..2000u32)
            .map(|i| {
                format!(
                    "r{i}\t0\tchr1_CT_converted\t{}\t255\t6M\t*\t0\t0\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
                    i + 1
                )
            })
            .collect();
        let recs: Vec<_> = lines
            .iter()
            .map(|l| crate::aligner::align::SamRecord::parse(l).unwrap())
            .collect();
        let mut stream = VecStream {
            recs: recs.clone(),
            idx: 0,
        };
        let n = spill_stream_to_file(&mut stream, &p).unwrap();
        assert_eq!(n, 2000);
        assert!(std::fs::metadata(&p).unwrap().len() > 0);

        let mut replay = crate::aligner::align::FileSamStream::open(&p).unwrap();
        for orig in &recs {
            assert_eq!(
                replay.current().unwrap(),
                orig,
                "record mismatch across BGZF block boundary"
            );
            replay.advance().unwrap();
        }
        assert!(replay.current().is_none());
    }

    #[test]
    fn spill_pe_stream_to_file_empty_stream() {
        // PE analog of `spill_stream_to_file_empty_stream`: a 0-pair spill must still write a
        // valid (EOF-block) BGZF file that replays as zero pairs.
        let dir = tempfile::TempDir::new().unwrap();
        let p = dir.path().join("ct_pass.sam.gz");
        let mut stream = VecPairStream {
            pairs: Vec::new(),
            idx: 0,
        };
        assert_eq!(spill_pe_stream_to_file(&mut stream, &p).unwrap(), 0);
        // Non-empty (the BGZF EOF block was written) yet zero pairs on replay.
        assert!(
            std::fs::metadata(&p).unwrap().len() > 0,
            "empty spill should still write a BGZF EOF block"
        );
        assert!(
            PairedFileSamStream::open(&p)
                .unwrap()
                .current_pair()
                .is_none()
        );
    }

    /// The non-directional PE desync guard: in-sync (head `seq_id` == identifier) and a
    /// `None` head both pass; a mismatched head fails loud with the pass label. (Covers
    /// `drive_merge_combined_pe_nondir`'s guard without a `PeSinks` mock — review B-2.)
    #[test]
    fn assert_pe_pass_in_sync_fires_on_mismatch() {
        let pair = crate::aligner::align::SamPair::from_lines(
            "rX/1\t99\tchr1_CT_converted\t1\t40\t6M\t=\t1\t6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
            "rX/2\t147\tchr1_CT_converted\t1\t40\t6M\t=\t1\t-6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
        )
        .unwrap();
        // in sync (head seq_id == identifier) → Ok; None head (pass past this read) → Ok.
        assert!(assert_pe_pass_in_sync(Some(&pair), "rX", "C->T").is_ok());
        assert!(assert_pe_pass_in_sync(None, "rX", "C->T").is_ok());
        // desync → fail loud, carrying the pass label.
        let err = assert_pe_pass_in_sync(Some(&pair), "rY", "G->A").unwrap_err();
        let msg = format!("{err}");
        assert!(msg.contains("desync"), "got: {msg}");
        assert!(msg.contains("G->A"), "got: {msg}");
    }

    /// The model-(b) PE desync guard: a head whose TAG-STRIPPED `seq_id` matches the
    /// identifier passes; a `None` head passes; a tag-stripped mismatch fails loud; and
    /// an UNTAGGED head fails loud via `strip_conv_tag` (guard iii). The tag must be
    /// stripped BEFORE the compare — the head always carries one.
    #[test]
    fn assert_pe_tag_in_sync_fires_on_mismatch_and_untagged() {
        // tagged head, base id == identifier → Ok.
        let tagged = crate::aligner::align::SamPair::from_lines(
            "rX__CT/1\t99\tchr1_CT_converted\t1\t40\t6M\t=\t1\t6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
            "rX__CT/2\t147\tchr1_CT_converted\t1\t40\t6M\t=\t1\t-6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
        )
        .unwrap();
        assert_eq!(tagged.seq_id, "rX__CT"); // seq_id carries the tag (from_lines strips only /1)
        assert!(assert_pe_tag_in_sync(Some(&tagged), "rX").is_ok());
        assert!(assert_pe_tag_in_sync(None, "rX").is_ok());
        // tag-stripped mismatch → fail loud.
        let err = assert_pe_tag_in_sync(Some(&tagged), "rY").unwrap_err();
        assert!(format!("{err}").contains("desync"), "got: {err}");
        // untagged head → `strip_conv_tag` fails loud (guard iii).
        let untagged = crate::aligner::align::SamPair::from_lines(
            "rX/1\t99\tchr1_CT_converted\t1\t40\t6M\t=\t1\t6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
            "rX/2\t147\tchr1_CT_converted\t1\t40\t6M\t=\t1\t-6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
        )
        .unwrap();
        let err = assert_pe_tag_in_sync(Some(&untagged), "rX").unwrap_err();
        assert!(
            format!("{err}").contains("__CT/__GA conversion tag"),
            "got: {err}"
        );
    }

    /// THE load-bearing tag-placement round-trip (rev-1 / reviews A-I1 + B-I1): the
    /// model-(b) PE qname `<base>__CT/1/1` survives the full path. Bowtie 2 strips the
    /// OUTER `/1`,`/2` (here we feed `<base>__CT/1` + `<base>__CT/2`, the post-strip
    /// form); `SamPair::from_lines` pairs by `.strip_suffix("/1")` → `seq_id =
    /// <base>__CT`; `strip_conv_tag(seq_id)` recovers `(<base>, Ct)`. A tag-AFTER-suffix
    /// qname (`<base>/1/1__CT` → post-strip `<base>/1__CT`) would have NO `/1` tail →
    /// `from_lines` would fail to identify read 1.
    #[test]
    fn modelb_pe_tag_before_suffix_round_trips() {
        // The post-Bowtie-strip form of `<base>__CT/1/1` / `<base>__CT/2/2`.
        let pair = crate::aligner::align::SamPair::from_lines(
            "base__CT/1\t99\tchr1_CT_converted\t1\t40\t6M\t=\t1\t6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
            "base__CT/2\t147\tchr1_CT_converted\t1\t40\t6M\t=\t1\t-6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
        )
        .unwrap();
        assert_eq!(pair.seq_id, "base__CT");
        assert_eq!(strip_conv_tag(&pair.seq_id).unwrap(), ("base", ConvTag::Ct));

        // The GA half likewise round-trips, regardless of which mate Bowtie 2 emits first.
        let ga = crate::aligner::align::SamPair::from_lines(
            "base__GA/2\t147\tchr1_CT_converted\t5\t40\t6M\t=\t5\t-6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
            "base__GA/1\t83\tchr1_CT_converted\t5\t40\t6M\t=\t5\t6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
        )
        .unwrap();
        assert_eq!(ga.seq_id, "base__GA");
        assert_eq!(strip_conv_tag(&ga.seq_id).unwrap(), ("base", ConvTag::Ga));

        // The BROKEN tag-after-suffix shape: `<base>/1/1__CT` post-Bowtie-strip is
        // `<base>/1__CT` — its tail is NOT `/1`, so neither line is identified as read 1
        // → from_lines dies (the failure mode the placement avoids).
        let broken = crate::aligner::align::SamPair::from_lines(
            "base/1__CT\t99\tchr1_CT_converted\t1\t40\t6M\t=\t1\t6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
            "base/2__CT\t147\tchr1_CT_converted\t1\t40\t6M\t=\t1\t-6\tACGTAC\tFFFFFF\tAS:i:0\tMD:Z:6",
        );
        assert!(broken.is_err(), "tag-after-suffix must fail to pair");
    }

    #[test]
    fn five_base_lockstep_accepts_mate_suffix_and_rejects_another_read() {
        let sam = |q: &str| {
            SamRecord::parse(&format!(
                "{q}\t99\tchr1\t100\t42\t4M\t=\t150\t54\tACGT\tFFFF\n"
            ))
            .unwrap()
        };
        assert!(five_base_check_lockstep("bwa-mem3", 7, "readA", &sam("readA"), "R1").is_ok());
        assert!(five_base_check_lockstep("bwa-mem3", 7, "readA", &sam("readA/2"), "R2").is_ok());
        let err = five_base_check_lockstep("bwa-mem3", 7, "readA", &sam("readB"), "R1")
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("read pair 7") && err.contains("'readA'") && err.contains("'readB'"),
            "{err}"
        );
    }

    fn five_base_stub() -> RunConfig {
        let mut c = config::run_config_stub(
            config::Aligner::BwaMem3,
            config::Mm2Preset::MapOnt,
            PathBuf::from("ct"),
            PathBuf::from("ga"),
            config::LibraryType::Directional,
            config::ReadLayout::PairedEnd {
                mates1: vec!["r1.fq".into()],
                mates2: vec!["r2.fq".into()],
            },
        );
        c.five_base = true;
        c.aligner_options =
            crate::aligner::options::bwamem3_options(config::FiveBaseChemistry::Illumina5Base);
        c.bowtie_threads = Some(4);
        c
    }

    #[test]
    fn five_base_sq_header_is_read_without_consuming_the_first_record() {
        let sam = "@HD\tVN:1.5\n@SQ\tSN:chr1\tLN:8\n@PG\tID:x\n\
                   p\t99\tchr1\t1\t60\t4M\t=\t1\t4\tACGT\tIIII\n";
        let mut r = std::io::BufReader::new(sam.as_bytes());
        assert_eq!(
            five_base_read_sq_header(&mut r).unwrap(),
            vec![("chr1".to_string(), 8)]
        );
        let mut line = String::new();
        let rec = five_base_next_primary(&mut r, &mut line).unwrap().unwrap();
        assert_eq!(rec.qname, "p");
    }

    #[test]
    fn bwa_ann_parse_and_contig_match_catches_length_mismatch() {
        let d = tempfile::tempdir().unwrap();
        let p = d.path().join("g.fa");
        std::fs::write(
            format!("{}.ann", p.display()),
            "18 2 11\n0 chr1 (null)\n0 8 0\n0 chr2 some comment\n8 10 0\n",
        )
        .unwrap();
        let ann = read_bwa_ann(&p).unwrap();
        assert_eq!(ann, vec![("chr1".to_string(), 8), ("chr2".to_string(), 10)]);

        let genome = vec![("chr1".to_string(), 8u64), ("chr2".to_string(), 10)];
        assert!(check_contigs_match(&genome, &ann, "bwa-mem3 index").is_ok());

        let same_names = vec![("chr1".to_string(), 8u64), ("chr2".to_string(), 11)];
        let e = check_contigs_match(&same_names, &ann, "bwa-mem3 index")
            .unwrap_err()
            .to_string();
        assert!(e.contains("chr2:10") && e.contains("chr2:11"), "{e}");

        let renamed = vec![("1".to_string(), 8u64), ("2".to_string(), 10)];
        assert!(check_contigs_match(&renamed, &ann, "bwa-mem3 index").is_err());

        std::fs::write(format!("{}.ann", p.display()), "18 2 11\n0 chr1\n").unwrap();
        assert!(read_bwa_ann(&p).is_err());
    }

    #[test]
    fn taps_bwamem3_options_append_threads() {
        let mut c = five_base_stub();
        c.five_base_chemistry = config::FiveBaseChemistry::Taps;
        c.aligner_options =
            crate::aligner::options::bwamem3_options(config::FiveBaseChemistry::Taps);
        c.five_base_index = Some(PathBuf::from("/idx/g.fa"));
        let opts = five_base_aligner_options(&c);
        assert!(opts.starts_with("mem --meth=taps "), "{opts}");
        assert!(opts.ends_with("-K 100000000 -t 4"), "{opts}");
    }

    #[test]
    fn bwamem3_options_append_threads_and_argv_is_prefix_then_mates() {
        let mut c = five_base_stub();
        c.five_base_index = Some(PathBuf::from("/idx/g.fa"));
        let opts = five_base_aligner_options(&c);
        assert!(opts.starts_with("mem --meth=5base"), "{opts}");
        assert!(opts.ends_with("-K 100000000 -t 4"), "{opts}");
        let argv: Vec<String> =
            five_base_build_argv(&c, &opts, [Path::new("r1.fq"), Path::new("r2.fq")])
                .into_iter()
                .map(|s| s.into_string().unwrap())
                .collect();
        assert_eq!(argv.first().map(String::as_str), Some("mem"));
        assert_eq!(&argv[argv.len() - 3..], ["/idx/g.fa", "r1.fq", "r2.fq"]);
    }

    #[test]
    fn five_base_threads_prefers_p_then_multicore_then_detected_cpus() {
        assert_eq!(five_base_threads(Some(8), 4, Some(16)), 8);
        assert_eq!(five_base_threads(None, 4, Some(16)), 4);
        assert_eq!(five_base_threads(None, 1, Some(16)), 16);
        assert_eq!(five_base_threads(None, 1, Some(1)), 1);
        assert_eq!(five_base_threads(None, 1, None), 2);
    }

    #[test]
    fn taps_notice_names_taps_and_bwamem3() {
        let n = five_base_notice(Aligner::BwaMem3, config::FiveBaseChemistry::Taps);
        assert!(
            n.starts_with("Note: --taps is the TAPS (mC->T) mode"),
            "{n}"
        );
        assert!(
            n.contains("aligned with bwa-mem3 to the UNCONVERTED genome"),
            "{n}"
        );
        assert!(
            n.ends_with(
                "NOT byte-identical (Perl Bismark has no TAPS oracle); validated on public TAPS \
                 data (see the TAPS guide)."
            ),
            "{n}"
        );
        assert!(
            !n.contains("5-Base") && !n.contains("DRAGEN") && !n.contains("rastair"),
            "{n}"
        );
        assert!(
            five_base_notice(Aligner::BwaMem3, config::FiveBaseChemistry::Illumina5Base)
                .contains("concordance-validated vs DRAGEN")
        );
    }

    #[test]
    fn five_base_notice_names_bwamem3() {
        let notice = five_base_notice(
            config::Aligner::BwaMem3,
            config::FiveBaseChemistry::Illumina5Base,
        );
        assert!(
            notice.contains("aligned with bwa-mem3 to the UNCONVERTED")
                && notice.contains("paired-end only")
                && !notice.contains("default")
                && !notice.contains("--minimap2"),
            "{notice}"
        );
    }

    #[test]
    fn five_base_summary_prints_the_options_that_run() {
        let config = five_base_stub();
        let summary = config.summary();
        assert!(
            summary.contains(&format!(
                "aligner_options: {}\n",
                five_base_aligner_options(&config)
            )),
            "{summary}"
        );
    }

    #[test]
    fn five_base_fastq_id_matches_aligner_qname_normalisation() {
        assert_eq!(five_base_fastq_id(b"@pair1/1\n"), "pair1");
        assert_eq!(five_base_fastq_id(b"@pair1 1:N:0:ACGT\n"), "pair1");
        assert_eq!(five_base_fastq_id(b"@pair1/2\t2:N:0:ACGT\n"), "pair1");
    }

    #[test]
    fn five_base_lockstep_tolerates_crlf_and_qname_cap() {
        let sam = |q: &str| {
            SamRecord::parse(&format!(
                "{q}\t99\tchr1\t100\t42\t4M\t=\t150\t54\tACGT\tFFFF\n"
            ))
            .unwrap()
        };
        assert!(five_base_check_lockstep("bwa-mem3", 1, "readA\r", &sam("readA"), "R1").is_ok());
        let long = "x".repeat(300);
        assert!(five_base_check_lockstep("bwa-mem3", 1, &long, &sam(&long[..254]), "R1").is_ok());
        let other = format!("y{}", &long[1..]);
        assert!(five_base_check_lockstep("bwa-mem3", 1, &other, &sam(&long[..254]), "R1").is_err());
    }

    #[test]
    fn five_base_pe_rejects_a_cigar_that_does_not_cover_its_read() {
        let genome = five_base_genome("chr1", b"AACGAATTTTAACGAA");
        let refid = build_refid(&genome);
        let r1 = SamRecord::parse("p\t99\tchr1\t3\t60\t6M\t=\t5\t6\tTGAA\tIIII\tAS:i:0").unwrap();
        let r2 = SamRecord::parse("p\t147\tchr1\t5\t60\t4M\t=\t3\t-6\tGAAT\tIIII\tAS:i:0").unwrap();
        let err = five_base_emit_pe_record(
            &r1,
            &r2,
            "p",
            b"TGAA",
            b"IIII",
            b"GAAT",
            b"IIII",
            &genome,
            &refid,
            false,
            true,
            false,
            0,
            0,
            &mut Counters::default(),
        )
        .unwrap_err()
        .to_string();
        assert!(
            err.contains("6M")
                && err.contains("R1")
                && err.contains("covers 6 read bases, but the read has 4"),
            "{err}"
        );
        assert!(five_base_check_cigar_covers_read("p", "R2", "2S2M", 4).is_ok());
        assert!(five_base_check_cigar_covers_read("p", "R2", "4Z", 4).is_err());
    }

    /// `output_stem` must name a binary input the way its transcoder does (#1260).
    fn assert_output_stem_matches_transcode(dec: &dyn InputDecoder, input: &Path) {
        let sub = input.parent().unwrap().join("decoded");
        let decoded = if dec.is_paired(input).unwrap() {
            dec.transcode_pe(input, &sub).unwrap().0
        } else {
            dec.transcode_se(input, &sub).unwrap()
        };
        let from_transcode = strip_fastq_suffix(&decoded.file_name().unwrap().to_string_lossy());
        assert_eq!(
            output_stem(input.to_str().unwrap(), true).unwrap(),
            from_transcode
        );
    }

    /// Rewrite the uBAM `src` as an unaligned CRAM at `dst` (no reference needed).
    fn write_unaligned_cram(src: &Path, dst: &Path) {
        use noodles_sam::alignment::io::Write as _;
        let mut reader =
            noodles_bam::io::Reader::new(std::io::BufReader::new(File::open(src).unwrap()));
        let header = reader.read_header().unwrap();
        let mut w = noodles_cram::io::writer::Builder::default()
            .build_from_path(dst)
            .unwrap();
        w.write_header(&header).unwrap();
        for rec in reader.record_bufs(&header) {
            w.write_alignment_record(&header, &rec.unwrap()).unwrap();
        }
        w.finish(&header).unwrap();
    }

    #[test]
    fn output_stem_matches_ubam_transcode_names() {
        let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/aligner");
        for (fixture, name, stem) in [
            (
                "tg_se_trimgalore.bam",
                "s.trimmed.unaligned.bam",
                "s.trimmed.unaligned",
            ),
            (
                "tg_pe_trimgalore.bam",
                "p.trimmed.unaligned.bam",
                "p.trimmed.unaligned_1",
            ),
            (
                "tg_se_trimgalore.bam",
                "s.trimmed.unaligned.cram",
                "s.trimmed.unaligned",
            ),
            (
                "tg_pe_trimgalore.bam",
                "p.trimmed.unaligned.cram",
                "p.trimmed.unaligned_1",
            ),
        ] {
            let dir = tempfile::TempDir::new().unwrap();
            let input = dir.path().join(name);
            if name.ends_with(".cram") {
                write_unaligned_cram(&fixtures.join(fixture), &input);
                assert!(matches!(
                    crate::io::AlignmentKind::from_path(&input),
                    Ok(crate::io::AlignmentKind::Cram)
                ));
            } else {
                std::fs::copy(fixtures.join(fixture), &input).unwrap();
            }
            assert_output_stem_matches_transcode(&UbamDecoder, &input);
            assert_eq!(output_stem(input.to_str().unwrap(), true).unwrap(), stem);
        }
    }

    #[cfg(feature = "binseq-input")]
    #[test]
    fn output_stem_matches_binseq_transcode_names() {
        use crate::aligner::binseq::SequencingRecordBuilder;
        use crate::aligner::binseq::write::{BinseqWriterBuilder, Format};

        for (format, paired, name, stem) in [
            (Format::Vbq, false, "s.trimmed.vbq", "s.trimmed"),
            (Format::Vbq, true, "p.trimmed.vbq", "p.trimmed_1"),
            (Format::Cbq, false, "s.trimmed.cbq", "s.trimmed"),
            (Format::Cbq, true, "p.trimmed.cbq", "p.trimmed_1"),
        ] {
            let dir = tempfile::TempDir::new().unwrap();
            let input = dir.path().join(name);
            let mut w = BinseqWriterBuilder::new(format)
                .paired(paired)
                .quality(true)
                .headers(true)
                .build(std::fs::File::create(&input).unwrap())
                .unwrap();
            let mut rec = SequencingRecordBuilder::default()
                .s_header(b"r1")
                .s_seq(b"ACGTAC")
                .s_qual(b"FFFFFF");
            if paired {
                rec = rec.x_header(b"r1").x_seq(b"TTGGCA").x_qual(b"FFFFFF");
            }
            assert!(w.push(rec.build().unwrap()).unwrap());
            w.finish().unwrap();
            assert_output_stem_matches_transcode(&BinseqDecoder, &input);
            assert_eq!(output_stem(input.to_str().unwrap(), true).unwrap(), stem);
        }
    }

    #[test]
    fn output_stem_plain_fastq_and_paired_layout() {
        assert_eq!(output_stem("/x/s.fq.gz", true).unwrap(), "s");
        let dir = tempfile::TempDir::new().unwrap();
        let bam = dir.path().join("s.bam");
        std::fs::copy(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/aligner/tg_se_trimgalore.bam"),
            &bam,
        )
        .unwrap();
        let bam = bam.to_str().unwrap();
        assert_eq!(output_stem(bam, true).unwrap(), "s");
        // `-1/-2` inputs are never decoded.
        assert_eq!(output_stem(bam, false).unwrap(), "s.bam");
    }
}
