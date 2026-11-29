//! Bisulfite read conversion — the C→T-converted temp FastQ that Bowtie 2 reads.
//!
//! Mirrors Perl `biTransformFastQFiles` (5489–5651) + `fix_IDs` (6235–6246) for
//! the v1 spine (FastQ, single-end, directional). The output temp file must be
//! **byte-identical** to Perl's so Bowtie 2 receives identical input. The
//! *original* (unconverted) read is deliberately NOT retained here — it is
//! re-read in lockstep during the later methylation-call loop.
//!
//! Per record (Perl order, 5577–5634): `count++` → chomp+`fix_id`+re-append `\n`
//! on the ID → skip/upto → uppercase → max-length guard (mm2-only, inert here)
//! → tab-detect → record-1 FastQ sanity (bypassed when skipping) → `C→T` +
//! write (`id2`/`qual` verbatim).

use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;

use crate::aligner::config::RunConfig;
use crate::aligner::error::{AlignerError, Result};

/// Options shaping the conversion (read from the [`RunConfig`] seam).
#[derive(Debug, Clone)]
pub struct ConvertOptions {
    /// `--prefix` (prepended as `<prefix>.<basename>`).
    pub prefix: Option<String>,
    /// `--gzip` (gzip the temp file; only its *decompressed* content is gated).
    pub gzip: bool,
    /// `--skip` (skip first N; `0`/None = no skip, Perl falsy).
    pub skip: Option<u64>,
    /// `--upto` (stop after N; `0`/None = no limit, Perl falsy).
    pub upto: Option<u64>,
    /// `--icpc` (truncate IDs at first space/tab instead of underscoring).
    pub icpc: bool,
    /// minimap2-only max read length; inert for Bowtie 2.
    pub maximum_length_cutoff: Option<u32>,
    /// Paired-end temp-file names carry the mate number (the pair's file names are equal).
    pub mate_in_name: bool,
}

impl ConvertOptions {
    /// Build from the resolved config: `gzip`/`prefix` come from `output`
    /// (single source of truth), the rest from `read_processing`.
    pub fn from_config(cfg: &RunConfig) -> Self {
        ConvertOptions {
            prefix: cfg.output.prefix.clone(),
            gzip: cfg.output.gzip,
            skip: cfg.read_processing.skip,
            upto: cfg.read_processing.upto,
            icpc: cfg.read_processing.icpc,
            maximum_length_cutoff: cfg.read_processing.maximum_length_cutoff,
            mate_in_name: false,
        }
    }

    /// These options for one pair: `mate_in_name` is set when the mates' file names are
    /// equal, ignoring ASCII case.
    pub(crate) fn for_pair(&self, read_1: &Path, read_2: &Path) -> ConvertOptions {
        let mate_in_name = match (read_1.file_name(), read_2.file_name()) {
            (Some(a), Some(b)) => a.eq_ignore_ascii_case(b),
            _ => false,
        };
        ConvertOptions {
            mate_in_name,
            ..self.clone()
        }
    }
}

/// The created C→T temp file.
#[derive(Debug, Clone)]
pub struct ConvertedReads {
    /// Relative file name (`<prefix.>?<basename>(_<mate>)?_C_to_T.fastq[.gz]`; the mate only
    /// for a paired-end pair with equal file names).
    pub name: String,
    /// Full path the file was written to (temp_dir + name).
    pub path: PathBuf,
    /// Number of records read (running count, incl. skipped — Perl `$count`).
    pub count: u64,
    /// Reads whose (post-`fix_id`) ID still contains a tab (Perl
    /// `$seqID_contains_tabs`, 5608). Surfaced for the Phase-6 report. NB: this
    /// is **effectively always 0** because `fix_id` removes tabs *before* the
    /// check — a faithful replica of Perl's likewise-dead detection.
    pub seqid_tab_count: u64,
}

/// `fix_IDs` (Perl 6235): default replaces every run of spaces/tabs with a
/// single `_`; `--icpc` truncates at the first space/tab. Byte-level so non-UTF-8
/// IDs are preserved; a `\r` (CRLF) is untouched (not space/tab).
pub fn fix_id(id: &[u8], icpc: bool) -> Vec<u8> {
    if icpc {
        match id.iter().position(|&b| b == b' ' || b == b'\t') {
            Some(pos) => id[..pos].to_vec(),
            None => id.to_vec(),
        }
    } else {
        let mut out = Vec::with_capacity(id.len());
        let mut in_ws = false;
        for &b in id {
            if b == b' ' || b == b'\t' {
                if !in_ws {
                    out.push(b'_');
                    in_ws = true;
                }
            } else {
                out.push(b);
                in_ws = false;
            }
        }
        out
    }
}

/// `uc` then `tr/C/T/` (Perl 5597 + 5625): ASCII-uppercase each byte, then map
/// `C`→`T`. Line endings (`\n`/`\r`) and non-bases are preserved. Net effect
/// incl. lowercase: `a→A, c→T, g→G, t→T, n→N, …`.
pub fn convert_seq_c_to_t(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .map(|&b| {
            let up = b.to_ascii_uppercase();
            if up == b'C' { b'T' } else { up }
        })
        .collect()
}

/// Strip a single trailing `\n` (Perl `chomp`, `$/ = "\n"`); a `\r` is kept.
pub(crate) fn chomp_newline(line: &[u8]) -> &[u8] {
    if line.last() == Some(&b'\n') {
        &line[..line.len() - 1]
    } else {
        line
    }
}

/// Normalize the temp dir to Perl's form (8211–31): empty → `""` (CWD-relative);
/// otherwise create it, make it absolute, and ensure a trailing separator, so
/// the raw concatenation `<temp_dir><name>` (Perl `${temp_dir}${name}`) is well
/// formed. Returns the prefix string to concatenate before the file name.
pub(crate) fn temp_dir_prefix(temp_dir: &Path) -> Result<String> {
    if temp_dir.as_os_str().is_empty() {
        return Ok(String::new());
    }
    std::fs::create_dir_all(temp_dir)?;
    let abs = std::fs::canonicalize(temp_dir)?;
    let mut s = abs.to_string_lossy().into_owned();
    if !s.ends_with(std::path::MAIN_SEPARATOR) {
        s.push(std::path::MAIN_SEPARATOR);
    }
    Ok(s)
}

/// Which bisulfite substitution a converted temp file applies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ConvKind {
    /// C→T (read 1 directional / SE).
    Ct,
    /// G→A (read 2 directional — Perl 5982).
    Ga,
}

/// `uc` then `tr/G/A/` (Perl 5982, the read-2 directional transform). Net incl.
/// lowercase: `a→A, c→C, g→A, t→T, n→N`.
pub fn convert_seq_g_to_a(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .map(|&b| {
            let up = b.to_ascii_uppercase();
            if up == b'G' { b'A' } else { up }
        })
        .collect()
}

fn convert_one(seq: &[u8], kind: ConvKind) -> Vec<u8> {
    match kind {
        ConvKind::Ct => convert_seq_c_to_t(seq),
        ConvKind::Ga => convert_seq_g_to_a(seq),
    }
}

/// Write the C→T-converted FastQ temp file for one single-end input (directional
/// + the C→T half of non-directional). Perl `biTransformFastQFiles` 5540–5573.
pub fn bisulfite_convert_fastq_se(
    input: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
) -> Result<ConvertedReads> {
    convert_fastq_impl(input, temp_dir, opts, ConvKind::Ct, b"", "_C_to_T")
}

/// Write the **G→A**-converted FastQ temp file for one single-end input — pbat
/// (the sole converted file, Perl 5523–5539) and the G→A half of non-directional
/// (Perl 5550–5573). No read-number ID suffix (SE), `_G_to_A` filename stem.
pub fn bisulfite_convert_fastq_se_ga(
    input: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
) -> Result<ConvertedReads> {
    convert_fastq_impl(input, temp_dir, opts, ConvKind::Ga, b"", "_G_to_A")
}

/// The temp-file filename stem for a conversion kind (Perl `_C_to_T` / `_G_to_A`).
pub(crate) fn file_base_for(kind: ConvKind) -> &'static str {
    match kind {
        ConvKind::Ct => "_C_to_T",
        ConvKind::Ga => "_G_to_A",
    }
}

/// Fail when two converted read files of the pair `read_1` / `read_2` have the same path,
/// ignoring ASCII case.
pub(crate) fn reject_shared_temp_path(read_1: &Path, read_2: &Path, paths: &[&Path]) -> Result<()> {
    for (i, path) in paths.iter().enumerate() {
        if paths[..i]
            .iter()
            .any(|earlier| earlier.as_os_str().eq_ignore_ascii_case(path.as_os_str()))
        {
            return Err(AlignerError::Validation(format!(
                "the converted reads of {} and {} share the temp file {}",
                read_1.display(),
                read_2.display(),
                path.display()
            )));
        }
    }
    Ok(())
}

/// A paired-end temp-file stem: `file_base`, after `_<read_number>` when
/// `opts.mate_in_name` is set.
fn pe_file_base(opts: &ConvertOptions, read_number: u8, file_base: &str) -> String {
    if opts.mate_in_name {
        format!("_{read_number}{file_base}")
    } else {
        file_base.to_string()
    }
}

/// The `/1/1` (R1) or `/2/2` (R2) read-number ID tag inserted before the ID's
/// trailing `\n` (Perl 5945–5960) — Bowtie 2 strips the outer `/1`,`/2`, leaving
/// `/1`,`/2`. Mode-independent: only the `tr` direction (`kind`) flips per library.
pub(crate) fn pe_id_suffix(read_number: u8) -> Result<&'static [u8]> {
    match read_number {
        1 => Ok(b"/1/1"),
        2 => Ok(b"/2/2"),
        _ => Err(AlignerError::Validation(format!(
            "invalid paired-end read number {read_number} (expected 1 or 2)"
        ))),
    }
}

/// Write the converted FastQ temp file for one paired-end **directional** mate
/// (Perl `biTransformFastQFiles_paired_end`, 5810–6025). Read 1 → **C→T**
/// (`_C_to_T`), read 2 → **forward G→A** (`_G_to_A`, NOT revcomp+C→T). Delegates
/// to [`bisulfite_convert_fastq_pe_kind`] with the directional read#→kind mapping.
pub fn bisulfite_convert_fastq_pe(
    input: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
    read_number: u8,
) -> Result<ConvertedReads> {
    // Directional: R1 = C→T, R2 = G→A (the mirror of pbat).
    let kind = match read_number {
        1 => ConvKind::Ct,
        2 => ConvKind::Ga,
        _ => {
            return Err(AlignerError::Validation(format!(
                "invalid paired-end read number {read_number} (expected 1 or 2)"
            )));
        }
    };
    bisulfite_convert_fastq_pe_kind(input, temp_dir, opts, read_number, kind)
}

/// Library-aware paired-end per-mate conversion (Perl 5810–6025). The `/1/1`,
/// `/2/2` ID tag is per-mate regardless of mode; only the substitution `kind`
/// flips with the library — directional R1=C→T/R2=G→A, **pbat R1=G→A/R2=C→T**,
/// non-directional = BOTH per mate. The caller passes the explicit `kind` so the
/// pbat inversion / non-dir doubling is never a silent reuse of the directional
/// read#→kind hardcoding (rev1 plan-review B I-1). The filename stem follows the
/// kind (`_C_to_T` / `_G_to_A`), after `_<read_number>` when `opts.mate_in_name` is set.
/// `read_number` ∈ {1, 2}.
pub(crate) fn bisulfite_convert_fastq_pe_kind(
    input: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
    read_number: u8,
    kind: ConvKind,
) -> Result<ConvertedReads> {
    let suffix = pe_id_suffix(read_number)?;
    let file_base = pe_file_base(opts, read_number, file_base_for(kind));
    convert_fastq_impl(input, temp_dir, opts, kind, suffix, &file_base)
}

/// The converted temp file's name, `<prefix.>?<basename><file_base>.<ext>` (Perl
/// `${temp_dir}${name}`). The streaming path names its FIFOs the same way.
pub(crate) fn converted_name(
    input: &Path,
    opts: &ConvertOptions,
    file_base: &str,
    fasta: bool,
) -> Result<String> {
    let basename = input.file_name().and_then(|n| n.to_str()).ok_or_else(|| {
        AlignerError::Validation(format!("could not derive a file name from input {input:?}"))
    })?;
    let mut name = match &opts.prefix {
        Some(p) => format!("{p}.{basename}"),
        None => basename.to_string(),
    };
    name.push_str(file_base);
    name.push_str(match (fasta, opts.gzip) {
        (false, false) => ".fastq",
        (false, true) => ".fastq.gz",
        (true, false) => ".fa",
        (true, true) => ".fa.gz",
    });
    Ok(name)
}

/// Open a read file for conversion, transparently decompressing a `.gz` one
/// (suffix-sniffed, as Perl does). Shared by the file and streaming paths.
pub(crate) fn open_reader(input: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(input)?;
    Ok(if input.to_string_lossy().ends_with(".gz") {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    })
}

/// Write the converted FastQ temp *file* for SE + PE. `kind` selects the
/// substitution, `id_suffix` the read-number tag (empty for SE), `file_base` the
/// filename stem (`_C_to_T` / `_G_to_A`). The per-record work (skip/upto, max-len
/// guard, record-1 sanity, verbatim id2/qual, truncated-tail drop) lives in
/// [`convert_fastq_into`]; this wrapper only opens the (optionally gzipped) file.
fn convert_fastq_impl(
    input: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
    kind: ConvKind,
    id_suffix: &[u8],
    file_base: &str,
) -> Result<ConvertedReads> {
    let name = converted_name(input, opts, file_base, false)?;
    let full_path = PathBuf::from(format!("{}{name}", temp_dir_prefix(temp_dir)?));
    let mut reader = open_reader(input)?;

    // ---- writer (gz or plain) ----------------------------------------------
    let out = File::create(&full_path)?;
    let mut writer: BufWriter<Box<dyn Write>> = BufWriter::new(if opts.gzip {
        Box::new(GzEncoder::new(out, Compression::default()))
    } else {
        Box::new(out)
    });

    let (count, seqid_tab_count) =
        convert_fastq_into(&mut reader, opts, kind, id_suffix, &mut writer)?;

    writer.flush()?;
    drop(writer);
    Ok(ConvertedReads {
        name,
        path: full_path,
        count,
        seqid_tab_count,
    })
}

/// The FastQ record loop, writing into any sink (the temp file above, or the
/// streaming path's FIFOs). Returns `(count, seqid_tab_count)`.
///
/// This is the only copy of the loop; both paths use it, so the bytes the aligner
/// receives cannot differ between them.
pub(crate) fn convert_fastq_into<W: Write + ?Sized>(
    reader: &mut dyn BufRead,
    opts: &ConvertOptions,
    kind: ConvKind,
    id_suffix: &[u8],
    writer: &mut W,
) -> Result<(u64, u64)> {
    let (mut id, mut seq, mut id2, mut qual) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut count: u64 = 0;
    let mut seqid_tab_count: u64 = 0;

    loop {
        id.clear();
        seq.clear();
        id2.clear();
        qual.clear();
        let n1 = reader.read_until(b'\n', &mut id)?;
        let n2 = reader.read_until(b'\n', &mut seq)?;
        let n3 = reader.read_until(b'\n', &mut id2)?;
        let n4 = reader.read_until(b'\n', &mut qual)?;
        // Perl `last unless ($id and $seq and $id2 and $qual)` — any missing
        // line ends the loop; a truncated final record is dropped.
        if n1 == 0 || n2 == 0 || n3 == 0 || n4 == 0 {
            break;
        }
        count += 1;

        // ID: chomp (\n only) → fix_id → (PE: insert /1/1 or /2/2) → re-append \n.
        let mut fixed_id = fix_id(chomp_newline(&id), opts.icpc);
        fixed_id.extend_from_slice(id_suffix);
        fixed_id.push(b'\n');

        // skip/upto (Perl falsy-0 semantics). The record-1 sanity below sits
        // after this, so a non-zero --skip bypasses it (Perl quirk).
        if let Some(s) = opts.skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = opts.upto
            && u > 0
            && count > u
        {
            break;
        }

        // max-length guard (mm2-only, 5598–5604; length incl. line terminator,
        // case-independent so measured on the raw seq line). Inert on the v1
        // Bowtie 2 spine — resolve() rejects --mm2_maximum_length there.
        if let Some(cutoff) = opts.maximum_length_cutoff
            && seq.len() as u64 > cutoff as u64
        {
            continue;
        }

        // tab-in-ID detection (5607; byte-neutral counter — effectively never
        // fires, since fix_id removed tabs above, matching Perl's dead check).
        if fixed_id.contains(&b'\t') {
            seqid_tab_count += 1;
        }

        // record-1-only FastQ sanity (5612–16).
        if count == 1 && (!fixed_id.starts_with(b"@") || !id2.starts_with(b"+")) {
            return Err(AlignerError::Validation(format!(
                "Input file doesn't seem to be in FastQ format at sequence {count}"
            )));
        }

        // uc + C→T + write (id2/qual verbatim). `convert_seq_c_to_t` uppercases
        // internally (Perl `uc` then `tr/C/T/`), so we pass the raw seq line.
        writer.write_all(&fixed_id)?;
        writer.write_all(&convert_one(&seq, kind))?;
        writer.write_all(&id2)?;
        writer.write_all(&qual)?;
    }

    Ok((count, seqid_tab_count))
}

// ===========================================================================
// FastA input (Phase 9a) — 2-line records (`>id` / `seq`, no quality line).
// Mirrors Perl `biTransformFastAFiles` (5169–5306) / `_paired_end` (5308+).
//
// Kept as a SEPARATE core (not a `RecordShape`-parameterised merge with
// `convert_fastq_impl`): the 2-vs-4-line read/write, the PER-RECORD `^>` sanity
// (vs FastQ's record-1-only `@`/`+`), and the ABSENT max-length guard diverge
// enough that a merged core would be more branches than shared code — and
// leaving the FastQ record loop UNMODIFIED guarantees the FastQ byte-freeze (its
// unit tests + the oxy gate). Shared logic is the existing helpers (`fix_id`,
// `convert_one`, `temp_dir_prefix`, `pe_id_suffix`, `file_base_for`,
// `converted_name`, `open_reader`).
//
// Each loop (`convert_fast[aq]_into`) is separate from its file wrapper so the
// streaming path can drive the same loop into a pipe.
// ===========================================================================

/// Write the **C→T**-converted FastA temp file for one single-end input
/// (directional + the C→T half of non-directional). Perl 5278–5287.
pub fn bisulfite_convert_fasta_se(
    input: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
) -> Result<ConvertedReads> {
    convert_fasta_impl(input, temp_dir, opts, ConvKind::Ct, b"", "_C_to_T")
}

/// Write the **G→A**-converted FastA temp file for one single-end input — pbat
/// (the sole file, Perl 5273–5276) + the G→A half of non-directional (5283–5286).
pub fn bisulfite_convert_fasta_se_ga(
    input: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
) -> Result<ConvertedReads> {
    convert_fasta_impl(input, temp_dir, opts, ConvKind::Ga, b"", "_G_to_A")
}

/// Library-aware paired-end per-mate **FastA** conversion (Perl 5308+). Same
/// `(library, read_number) → kind` contract as the FastQ PE converter (caller
/// passes the explicit `kind`), `/1/1`,`/2/2` tag per mate, `_C_to_T`/`_G_to_A`
/// stem (mate number as in [`bisulfite_convert_fastq_pe_kind`]). 🔴 **PE FastA does NOT
/// honor `--gzip`** — Perl warns and writes uncompressed `.fa` (5311–5314); SE FastA gzips. gzip is forced off here
/// (byte-invisible: the converted temp is intermediate, fed straight to Bowtie 2).
pub(crate) fn bisulfite_convert_fasta_pe_kind(
    input: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
    read_number: u8,
    kind: ConvKind,
) -> Result<ConvertedReads> {
    let suffix = pe_id_suffix(read_number)?;
    let opts_no_gzip = ConvertOptions {
        gzip: false,
        ..opts.clone()
    };
    let file_base = pe_file_base(opts, read_number, file_base_for(kind));
    convert_fasta_impl(input, temp_dir, &opts_no_gzip, kind, suffix, &file_base)
}

/// 2-line FastA conversion core (Perl 5169–5306). Per record: read `header` +
/// `sequence`; break if either is missing (truncated tail dropped, Perl
/// `last unless ($header and $sequence)`). `count++` → chomp+`fix_id`+suffix+`\n`
/// → skip/upto (falsy-0) → tab-detect → **PER-RECORD `^>` sanity** (die on every
/// non-skipped record, NOT record-1-only — Perl 5271) → write `header` +
/// `convert_one(seq, kind)` (2 lines; NO `+`/qual line, NO max-length guard).
/// Filename `<prefix.>?<basename><file_base>.fa[.gz]`.
fn convert_fasta_impl(
    input: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
    kind: ConvKind,
    id_suffix: &[u8],
    file_base: &str,
) -> Result<ConvertedReads> {
    let name = converted_name(input, opts, file_base, true)?;
    let full_path = PathBuf::from(format!("{}{name}", temp_dir_prefix(temp_dir)?));
    let mut reader = open_reader(input)?;

    // ---- writer (gz or plain) — same as the FastQ core ---------------------
    let out = File::create(&full_path)?;
    let mut writer: BufWriter<Box<dyn Write>> = BufWriter::new(if opts.gzip {
        Box::new(GzEncoder::new(out, Compression::default()))
    } else {
        Box::new(out)
    });

    let (count, seqid_tab_count) =
        convert_fasta_into(&mut reader, opts, kind, id_suffix, &mut writer)?;

    writer.flush()?;
    drop(writer);
    Ok(ConvertedReads {
        name,
        path: full_path,
        count,
        seqid_tab_count,
    })
}

/// The FastA record loop, writing into any sink; the [`convert_fastq_into`]
/// sibling, likewise shared by the file and streaming paths.
pub(crate) fn convert_fasta_into<W: Write + ?Sized>(
    reader: &mut dyn BufRead,
    opts: &ConvertOptions,
    kind: ConvKind,
    id_suffix: &[u8],
    writer: &mut W,
) -> Result<(u64, u64)> {
    let (mut id, mut seq) = (Vec::new(), Vec::new());
    let mut count: u64 = 0;
    let mut seqid_tab_count: u64 = 0;

    loop {
        id.clear();
        seq.clear();
        let n1 = reader.read_until(b'\n', &mut id)?;
        let n2 = reader.read_until(b'\n', &mut seq)?;
        // Perl `last unless ($header and $sequence)` — a truncated final record drops.
        if n1 == 0 || n2 == 0 {
            break;
        }
        count += 1;

        // header: chomp (\n only) → fix_id → (PE: insert /1/1 or /2/2) → re-append \n.
        let mut fixed_id = fix_id(chomp_newline(&id), opts.icpc);
        fixed_id.extend_from_slice(id_suffix);
        fixed_id.push(b'\n');

        // skip/upto (Perl falsy-0). The per-record sanity below sits AFTER skip,
        // so a skipped record is not sanity-checked (Perl `next` precedes 5271).
        if let Some(s) = opts.skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = opts.upto
            && u > 0
            && count > u
        {
            break;
        }

        // tab-in-ID detection (byte-neutral counter; dead like FastQ — fix_id
        // already removed tabs — matching Perl 5266).
        if fixed_id.contains(&b'\t') {
            seqid_tab_count += 1;
        }

        // PER-RECORD FastA sanity (Perl 5271): every non-skipped header must be `^>`.
        if !fixed_id.starts_with(b">") {
            return Err(AlignerError::Validation(format!(
                "Input file doesn't seem to be in FastA format at sequence {count}"
            )));
        }

        // Write 2 lines: header + converted seq (`convert_one` uppercases then
        // C→T/G→A, preserving the seq's own `\n`). No `+`/qual, no max-len guard.
        writer.write_all(&fixed_id)?;
        writer.write_all(&convert_one(&seq, kind))?;
    }

    Ok((count, seqid_tab_count))
}

// ===========================================================================
// Combined-index model (b) — single-pass conversion (PLAN 06072026 phase 8 §5.2).
//
// A NEW, dedicated interleaving core — NOT a near-copy of the single-kind
// converters (`convert_fastq_impl`/`convert_fasta_impl`), which write ONE record
// per input with ONE substitution. Model (b) emits, per input read, BOTH the
// C→T record (qname-tagged `__CT`) and the G→A record (`__GA`) to ONE file,
// interleaved CT-then-GA so each base-id's two reads are adjacent. The frozen
// single-kind cores are left untouched (byte-freeze); only their primitives
// (`fix_id`, `convert_seq_c_to_t`/`g_to_a`, `chomp_newline`, `temp_dir_prefix`)
// are reused. The `__CT`/`__GA` tag perturbs Bowtie 2's read-name-seeded RNG —
// that is the whole (validated-accurate, not-faithful) point of model (b).
// ===========================================================================

/// The temp-file stem of the single-pass tagged conversion.
pub(crate) const TAGGED_FILE_BASE: &str = "_CT_GA_tagged";

/// Per record, `<id>__CT<id_suffix>` converted with `ct_half`, then `__GA` with the other
/// conversion; `skip`/`upto` count input records. Returns `(records, tab-in-ID count)`.
pub(crate) fn convert_tagged_into<W: Write + ?Sized>(
    reader: &mut dyn BufRead,
    opts: &ConvertOptions,
    fasta: bool,
    ct_half: ConvKind,
    id_suffix: &[u8],
    writer: &mut W,
) -> Result<(u64, u64)> {
    let ga_half = match ct_half {
        ConvKind::Ct => ConvKind::Ga,
        ConvKind::Ga => ConvKind::Ct,
    };
    let what = if id_suffix.is_empty() {
        "read"
    } else {
        "read pair"
    };
    let (mut id, mut seq, mut id2, mut qual) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut count: u64 = 0;
    let mut seqid_tab_count: u64 = 0;

    loop {
        id.clear();
        seq.clear();
        id2.clear();
        qual.clear();
        let n1 = reader.read_until(b'\n', &mut id)?;
        let n2 = reader.read_until(b'\n', &mut seq)?;
        if fasta {
            if n1 == 0 || n2 == 0 {
                break;
            }
        } else {
            let n3 = reader.read_until(b'\n', &mut id2)?;
            let n4 = reader.read_until(b'\n', &mut qual)?;
            if n1 == 0 || n2 == 0 || n3 == 0 || n4 == 0 {
                break;
            }
        }
        count += 1;

        let fixed_id = fix_id(chomp_newline(&id), opts.icpc);

        if let Some(s) = opts.skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = opts.upto
            && u > 0
            && count > u
        {
            break;
        }

        if fixed_id.contains(&b'\t') {
            seqid_tab_count += 1;
        }

        if fasta {
            if !fixed_id.starts_with(b">") {
                return Err(AlignerError::Validation(format!(
                    "Input file doesn't seem to be in FastA format at sequence {count}"
                )));
            }
        } else if count == 1 && (!fixed_id.starts_with(b"@") || !id2.starts_with(b"+")) {
            return Err(AlignerError::Validation(format!(
                "Input file doesn't seem to be in FastQ format at sequence {count}"
            )));
        }

        // Checked on the post-`fix_id` ID, which is what Bowtie 2 reports back.
        if fixed_id.ends_with(b"__CT") || fixed_id.ends_with(b"__GA") {
            return Err(AlignerError::Validation(format!(
                "Read ID at sequence {count} ends with the reserved combined-index conversion \
                 tag (__CT/__GA): '{}'. --combined_index_single_pass cannot disambiguate the \
                 C->T and G->A halves of such a {what}. Rename the read, or drop \
                 --combined_index_single_pass.",
                String::from_utf8_lossy(&fixed_id)
            )));
        }

        for (tag, conv) in [(b"__CT".as_slice(), ct_half), (b"__GA".as_slice(), ga_half)] {
            let mut tagged = fixed_id.clone();
            tagged.extend_from_slice(tag);
            tagged.extend_from_slice(id_suffix);
            tagged.push(b'\n');
            writer.write_all(&tagged)?;
            writer.write_all(&convert_one(&seq, conv))?;
            if !fasta {
                writer.write_all(&id2)?;
                writer.write_all(&qual)?;
            }
        }
    }
    Ok((count, seqid_tab_count))
}

/// Model-(b) single-pass conversion for non-directional combined-index. Writes
/// ONE temp file: per input read, the C→T record `@<id>__CT` then the G→A record
/// `@<id>__GA` (FastA: `>` headers, 2-line records), interleaved + base-id
/// contiguous. `skip`/`upto` gate the BASE read count `N` (NOT the `2N` emitted
/// records — truncating at `2N` would split a pair). The returned `count` is `N`.
/// A read whose post-`fix_id` ID already ends with the reserved `__CT`/`__GA` tag
/// is a fatal error (it could not be split back unambiguously — never-silent).
pub fn convert_se_tagged_interleaved(
    input: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
    fasta: bool,
) -> Result<ConvertedReads> {
    // ---- output name + path (distinct stem so it never collides with the
    // single-kind temp files; raw concat, Perl-style) -----------------------
    let basename = input.file_name().and_then(|n| n.to_str()).ok_or_else(|| {
        AlignerError::Validation(format!("could not derive a file name from input {input:?}"))
    })?;
    let mut name = match &opts.prefix {
        Some(p) => format!("{p}.{basename}"),
        None => basename.to_string(),
    };
    name.push_str(TAGGED_FILE_BASE);
    name.push_str(match (fasta, opts.gzip) {
        (false, true) => ".fastq.gz",
        (false, false) => ".fastq",
        (true, true) => ".fa.gz",
        (true, false) => ".fa",
    });
    let full = format!("{}{name}", temp_dir_prefix(temp_dir)?);
    let full_path = PathBuf::from(&full);

    // ---- reader / writer (gz or plain) — same as the single-kind cores -----
    let mut reader = open_reader(input)?;
    let out = File::create(&full_path)?;
    let mut writer: BufWriter<Box<dyn Write>> = BufWriter::new(if opts.gzip {
        Box::new(GzEncoder::new(out, Compression::default()))
    } else {
        Box::new(out)
    });

    let (count, seqid_tab_count) =
        convert_tagged_into(&mut *reader, opts, fasta, ConvKind::Ct, b"", &mut writer)?;

    writer.flush()?;
    drop(writer);
    Ok(ConvertedReads {
        name,
        path: full_path,
        count,
        seqid_tab_count,
    })
}

/// Test oracle for [`convert_pe_tagged_interleaved`]: both mates read in lockstep,
/// stopping at the shorter file.
#[cfg(test)]
pub(crate) fn convert_pe_tagged_interleaved_lockstep(
    input1: &Path,
    input2: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
    fasta: bool,
) -> Result<(ConvertedReads, ConvertedReads)> {
    // PE FastA never gzips (mirror `bisulfite_convert_fasta_pe_kind`); FastQ honors --gzip.
    let gz = opts.gzip && !fasta;
    let ext = match (fasta, gz) {
        (false, true) => ".fastq.gz",
        (false, false) => ".fastq",
        (true, _) => ".fa",
    };
    let td_prefix = temp_dir_prefix(temp_dir)?;
    let build_name = |input: &Path, read_number: u8| -> Result<(String, PathBuf)> {
        let basename = input.file_name().and_then(|n| n.to_str()).ok_or_else(|| {
            AlignerError::Validation(format!("could not derive a file name from input {input:?}"))
        })?;
        let mut name = match &opts.prefix {
            Some(p) => format!("{p}.{basename}"),
            None => basename.to_string(),
        };
        name.push_str(&pe_file_base(opts, read_number, TAGGED_FILE_BASE));
        name.push_str(ext);
        Ok((name.clone(), PathBuf::from(format!("{td_prefix}{name}"))))
    };
    let (name1, path1) = build_name(input1, 1)?;
    let (name2, path2) = build_name(input2, 2)?;
    reject_shared_temp_path(input1, input2, &[&path1, &path2])?;

    let mut r1 = open_reader(input1)?;
    let mut r2 = open_reader(input2)?;
    let make_writer = |path: &Path| -> Result<BufWriter<Box<dyn Write>>> {
        let out = File::create(path)?;
        Ok(BufWriter::new(if gz {
            Box::new(GzEncoder::new(out, Compression::default()))
        } else {
            Box::new(out)
        }))
    };
    let mut w1 = make_writer(&path1)?;
    let mut w2 = make_writer(&path2)?;

    let suffix1 = pe_id_suffix(1)?; // /1/1
    let suffix2 = pe_id_suffix(2)?; // /2/2

    let (mut id1, mut seq1, mut plus1, mut qual1) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let (mut id2, mut seq2, mut plus2, mut qual2) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut count: u64 = 0; // BASE pairs, NOT the 2N emitted pairs
    let mut tab1: u64 = 0;
    let mut tab2: u64 = 0;

    loop {
        for v in [
            &mut id1, &mut seq1, &mut plus1, &mut qual1, &mut id2, &mut seq2, &mut plus2,
            &mut qual2,
        ] {
            v.clear();
        }
        // Mate 1 (2-line FastA / 4-line FastQ).
        let n_id1 = r1.read_until(b'\n', &mut id1)?;
        let n_seq1 = r1.read_until(b'\n', &mut seq1)?;
        let mate1_ok = if fasta {
            n_id1 != 0 && n_seq1 != 0
        } else {
            let n3 = r1.read_until(b'\n', &mut plus1)?;
            let n4 = r1.read_until(b'\n', &mut qual1)?;
            n_id1 != 0 && n_seq1 != 0 && n3 != 0 && n4 != 0
        };
        // Mate 2.
        let n_id2 = r2.read_until(b'\n', &mut id2)?;
        let n_seq2 = r2.read_until(b'\n', &mut seq2)?;
        let mate2_ok = if fasta {
            n_id2 != 0 && n_seq2 != 0
        } else {
            let n3 = r2.read_until(b'\n', &mut plus2)?;
            let n4 = r2.read_until(b'\n', &mut qual2)?;
            n_id2 != 0 && n_seq2 != 0 && n3 != 0 && n4 != 0
        };
        // A truncated record on either mate ends the loop (Perl `last unless …`).
        if !mate1_ok || !mate2_ok {
            break;
        }
        count += 1;

        // IDs: chomp (\n only) → fix_id. The tag + mate suffix + \n are appended PER
        // emitted record below (different tag for the CT vs GA half).
        let fixed_id1 = fix_id(chomp_newline(&id1), opts.icpc);
        let fixed_id2 = fix_id(chomp_newline(&id2), opts.icpc);

        // skip/upto gate the BASE count (Perl falsy-0). A skipped/over-limit base pair
        // emits NEITHER tagged pair (no mid-pair truncation).
        if let Some(s) = opts.skip
            && s > 0
            && count <= s
        {
            continue;
        }
        if let Some(u) = opts.upto
            && u > 0
            && count > u
        {
            break;
        }

        // tab-in-ID detection (byte-neutral counters; dead like the other cores).
        if fixed_id1.contains(&b'\t') {
            tab1 += 1;
        }
        if fixed_id2.contains(&b'\t') {
            tab2 += 1;
        }

        // Format sanity: FastA per-record `^>` (both mates); FastQ record-1-only `@`/`+`.
        if fasta {
            if !fixed_id1.starts_with(b">") || !fixed_id2.starts_with(b">") {
                return Err(AlignerError::Validation(format!(
                    "Input file doesn't seem to be in FastA format at sequence {count}"
                )));
            }
        } else if count == 1
            && (!fixed_id1.starts_with(b"@")
                || !plus1.starts_with(b"+")
                || !fixed_id2.starts_with(b"@")
                || !plus2.starts_with(b"+"))
        {
            return Err(AlignerError::Validation(format!(
                "Input file doesn't seem to be in FastQ format at sequence {count}"
            )));
        }

        // Tag-collision detect-and-die on the POST-`fix_id` ID of EITHER mate
        // (whitespace-collapse turns `foo __CT` into `foo___CT`, which a raw-header
        // check would miss): a real ID ending `__CT`/`__GA` could not be split back.
        for fid in [&fixed_id1, &fixed_id2] {
            if fid.ends_with(b"__CT") || fid.ends_with(b"__GA") {
                return Err(AlignerError::Validation(format!(
                    "Read ID at sequence {count} ends with the reserved combined-index conversion \
                     tag (__CT/__GA): '{}'. --combined_index_single_pass cannot disambiguate the \
                     C->T and G->A halves of such a read pair. Rename the read, or drop \
                     --combined_index_single_pass.",
                    String::from_utf8_lossy(fid)
                )));
            }
        }

        // Emit the `__CT` pair then the `__GA` pair (base-id contiguous). Per tag: mate 1
        // → `-1` file, mate 2 → `-2` file. The tag goes BEFORE the mate suffix
        // (`<base>__CT/1/1`). `convert_one` uppercases then
        // substitutes, preserving the seq's own \n; plus/qual are written verbatim (FastQ).
        //   __CT pass: mate1 C→T, mate2 G→A (→ OT/OB).
        //   __GA pass: mate1 G→A, mate2 C→T (→ CTOT/CTOB).
        for (tag, kind1, kind2) in [
            (b"__CT".as_slice(), ConvKind::Ct, ConvKind::Ga),
            (b"__GA".as_slice(), ConvKind::Ga, ConvKind::Ct),
        ] {
            let mut tagged1 = fixed_id1.clone();
            tagged1.extend_from_slice(tag);
            tagged1.extend_from_slice(suffix1);
            tagged1.push(b'\n');
            w1.write_all(&tagged1)?;
            w1.write_all(&convert_one(&seq1, kind1))?;
            if !fasta {
                w1.write_all(&plus1)?;
                w1.write_all(&qual1)?;
            }

            let mut tagged2 = fixed_id2.clone();
            tagged2.extend_from_slice(tag);
            tagged2.extend_from_slice(suffix2);
            tagged2.push(b'\n');
            w2.write_all(&tagged2)?;
            w2.write_all(&convert_one(&seq2, kind2))?;
            if !fasta {
                w2.write_all(&plus2)?;
                w2.write_all(&qual2)?;
            }
        }
    }

    w1.flush()?;
    w2.flush()?;
    drop(w1);
    drop(w2);
    Ok((
        ConvertedReads {
            name: name1,
            path: path1,
            count,
            seqid_tab_count: tab1,
        },
        ConvertedReads {
            name: name2,
            path: path2,
            count,
            seqid_tab_count: tab2,
        },
    ))
}

/// The single-pass tagged temp files, one per mate ([`convert_tagged_into`]); mate 1's
/// `__CT` half is C→T and mate 2's G→A, so each `__CT` pair is the OT/OB pass.
pub fn convert_pe_tagged_interleaved(
    input1: &Path,
    input2: &Path,
    temp_dir: &Path,
    opts: &ConvertOptions,
    fasta: bool,
) -> Result<(ConvertedReads, ConvertedReads)> {
    // PE FastA never gzips (mirror `bisulfite_convert_fasta_pe_kind`); FastQ honors --gzip.
    let gz = opts.gzip && !fasta;
    let ext = match (fasta, gz) {
        (false, true) => ".fastq.gz",
        (false, false) => ".fastq",
        (true, _) => ".fa",
    };
    let td_prefix = temp_dir_prefix(temp_dir)?;
    let build_name = |input: &Path, read_number: u8| -> Result<(String, PathBuf)> {
        let basename = input.file_name().and_then(|n| n.to_str()).ok_or_else(|| {
            AlignerError::Validation(format!("could not derive a file name from input {input:?}"))
        })?;
        let mut name = match &opts.prefix {
            Some(p) => format!("{p}.{basename}"),
            None => basename.to_string(),
        };
        name.push_str(&pe_file_base(opts, read_number, TAGGED_FILE_BASE));
        name.push_str(ext);
        Ok((name.clone(), PathBuf::from(format!("{td_prefix}{name}"))))
    };
    let (name1, path1) = build_name(input1, 1)?;
    let (name2, path2) = build_name(input2, 2)?;
    reject_shared_temp_path(input1, input2, &[&path1, &path2])?;

    let convert_mate = |input: &Path, path: &Path, ct_half: ConvKind, read_number: u8| {
        let mut reader = open_reader(input)?;
        let out = File::create(path)?;
        let mut writer: BufWriter<Box<dyn Write>> = BufWriter::new(if gz {
            Box::new(GzEncoder::new(out, Compression::default()))
        } else {
            Box::new(out)
        });
        let counts = convert_tagged_into(
            &mut *reader,
            opts,
            fasta,
            ct_half,
            pe_id_suffix(read_number)?,
            &mut writer,
        )?;
        writer.flush()?;
        Ok::<_, AlignerError>(counts)
    };
    let (count1, tab1) = convert_mate(input1, &path1, ConvKind::Ct, 1)?;
    let (count2, tab2) = convert_mate(input2, &path2, ConvKind::Ga, 2)?;
    Ok((
        ConvertedReads {
            name: name1,
            path: path1,
            count: count1,
            seqid_tab_count: tab1,
        },
        ConvertedReads {
            name: name2,
            path: path2,
            count: count2,
            seqid_tab_count: tab2,
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fix_id_default_underscores_whitespace_runs() {
        assert_eq!(fix_id(b"@R 1:N:0", false), b"@R_1:N:0");
        assert_eq!(fix_id(b"@R\t1", false), b"@R_1");
        assert_eq!(fix_id(b"@R  \t 1", false), b"@R_1"); // run collapses to one _
        assert_eq!(fix_id(b"@R1", false), b"@R1");
        assert_eq!(fix_id(b"@R\r", false), b"@R\r"); // CR kept
    }

    #[test]
    fn fix_id_icpc_truncates_at_first_whitespace() {
        assert_eq!(fix_id(b"@R 1:N:0", true), b"@R");
        assert_eq!(fix_id(b"@R\t1", true), b"@R");
        assert_eq!(fix_id(b"@R1", true), b"@R1");
    }

    #[test]
    fn convert_seq_uc_then_c_to_t() {
        // uc('ACGTacgtN') = 'ACGTACGTN', then C->T => 'ATGTATGTN'
        assert_eq!(convert_seq_c_to_t(b"ACGTacgtN\n"), b"ATGTATGTN\n");
        assert_eq!(convert_seq_c_to_t(b"ccCC\r\n"), b"TTTT\r\n"); // CR survives
    }

    #[test]
    fn chomp_strips_only_newline() {
        assert_eq!(chomp_newline(b"id\n"), b"id");
        assert_eq!(chomp_newline(b"id\r\n"), b"id\r");
        assert_eq!(chomp_newline(b"id"), b"id");
    }

    // ---- file-level conversion (calls bisulfite_convert_fastq_se) -----------

    use std::io::{Read, Write};
    use tempfile::TempDir;

    /// Golden: 2 records exercising a space-ID, a tab-ID, lowercase bases, and a
    /// non-bare `+`-line. Computed from the verified Perl transform (fix_IDs:
    /// ws→`_`; `uc` then `tr/C/T/`; id2/qual verbatim). The authoritative
    /// *Perl-generated* end-to-end check lives in the Phase-10 oxy gate.
    const GOLDEN_IN: &[u8] =
        b"@read1 1:N:0:ATCG\nACGTacgtNN\n+\nIIIIIIIIII\n@read2\tlane2\nccCCggTT\n+read2\nJJJJJJJJ\n";
    const GOLDEN_OUT: &[u8] =
        b"@read1_1:N:0:ATCG\nATGTATGTNN\n+\nIIIIIIIIII\n@read2_lane2\nTTTTGGTT\n+read2\nJJJJJJJJ\n";

    fn opts(gzip: bool, skip: Option<u64>, upto: Option<u64>, icpc: bool) -> ConvertOptions {
        ConvertOptions {
            prefix: None,
            gzip,
            skip,
            upto,
            icpc,
            maximum_length_cutoff: None,
            mate_in_name: false,
        }
    }

    /// Write `input` to a temp file named `name`, convert, return (ConvertedReads, output bytes).
    fn run(input: &[u8], name: &str, o: &ConvertOptions) -> (ConvertedReads, Vec<u8>) {
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join(name);
        std::fs::write(&inp, input).unwrap();
        let td = tmp.path().join("t");
        let cr = bisulfite_convert_fastq_se(&inp, &td, o).unwrap();
        let out = std::fs::read(&cr.path).unwrap();
        (cr, out)
    }

    fn gzip_bytes(data: &[u8]) -> Vec<u8> {
        let mut e = GzEncoder::new(Vec::new(), Compression::default());
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }
    fn gunzip_bytes(data: &[u8]) -> Vec<u8> {
        let mut d = MultiGzDecoder::new(data);
        let mut out = Vec::new();
        d.read_to_end(&mut out).unwrap();
        out
    }

    #[test]
    fn golden_plain_fastq() {
        let (cr, out) = run(GOLDEN_IN, "reads.fq", &opts(false, None, None, false));
        assert_eq!(out, GOLDEN_OUT);
        assert_eq!(cr.name, "reads.fq_C_to_T.fastq"); // extensions kept + suffix
        assert_eq!(cr.count, 2);
    }

    #[test]
    fn gzip_input_matches_plain() {
        let (cr, out) = run(
            &gzip_bytes(GOLDEN_IN),
            "reads.fq.gz",
            &opts(false, None, None, false),
        );
        assert_eq!(out, GOLDEN_OUT);
        assert_eq!(cr.name, "reads.fq.gz_C_to_T.fastq");
    }

    #[test]
    fn multi_member_gzip_input() {
        // two concatenated gzip members — only MultiGzDecoder reads both.
        let half = GOLDEN_IN.len() / 2; // split on a record boundary (4 lines each)
        let boundary = GOLDEN_IN[..half].iter().rposition(|&b| b == b'\n').unwrap() + 1;
        let mut concat = gzip_bytes(&GOLDEN_IN[..boundary]);
        concat.extend(gzip_bytes(&GOLDEN_IN[boundary..]));
        let (_, out) = run(&concat, "reads.fq.gz", &opts(false, None, None, false));
        assert_eq!(out, GOLDEN_OUT);
    }

    #[test]
    fn gzip_output_decompresses_to_plain() {
        let (cr, raw) = run(GOLDEN_IN, "reads.fq", &opts(true, None, None, false));
        assert_eq!(cr.name, "reads.fq_C_to_T.fastq.gz");
        assert_eq!(gunzip_bytes(&raw), GOLDEN_OUT); // raw .gz bytes NOT gated; content is
    }

    #[test]
    fn skip_and_upto_select_records() {
        let input =
            b"@r1\nAA\n+\nII\n@r2\nAA\n+\nII\n@r3\nAA\n+\nII\n@r4\nAA\n+\nII\n@r5\nAA\n+\nII\n";
        let (cr, out) = run(input, "r.fq", &opts(false, Some(2), Some(4), false));
        let s = String::from_utf8(out).unwrap();
        assert!(s.contains("@r3") && s.contains("@r4"));
        assert!(!s.contains("@r1") && !s.contains("@r2") && !s.contains("@r5"));
        // count runs over the UNSKIPPED numbering and stops once count > upto:
        // r5 increments count to 5, then the upto check breaks (Perl `last`).
        assert_eq!(cr.count, 5);
    }

    #[test]
    fn falsy_zero_disables_skip_and_upto() {
        let (_, out) = run(GOLDEN_IN, "r.fq", &opts(false, Some(0), Some(0), false));
        assert_eq!(out, GOLDEN_OUT); // Some(0) is Perl-falsy → no skip / no limit
    }

    #[test]
    fn skip_bypasses_record1_sanity() {
        // record 1 is malformed (id not '@'); --skip 1 must skip it → no error.
        let input = b"BAD\nACGT\n+\nIIII\n@r2\nACGT\n+\nIIII\n";
        let (_, out) = run(input, "r.fq", &opts(false, Some(1), None, false));
        let s = String::from_utf8(out).unwrap();
        assert!(s.starts_with("@r2\n"));
    }

    #[test]
    fn record1_malformed_errors_but_record_n_passes() {
        // record 1 malformed → die.
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join("bad.fq");
        std::fs::write(&inp, b"BAD\nACGT\n+\nIIII\n").unwrap();
        assert!(
            bisulfite_convert_fastq_se(
                &inp,
                &tmp.path().join("t"),
                &opts(false, None, None, false)
            )
            .is_err()
        );
        // a malformed record 2 (N>1) passes VERBATIM (sanity is count==1 only).
        let input = b"@r1\nACGT\n+\nIIII\nGARBAGE\nACGT\n+\nIIII\n";
        let (_, out) = run(input, "r.fq", &opts(false, None, None, false));
        assert!(String::from_utf8(out).unwrap().contains("\nGARBAGE\n"));
    }

    #[test]
    fn icpc_truncates_ids_end_to_end() {
        let (_, out) = run(
            b"@r1 comment\nACGT\n+\nIIII\n",
            "r.fq",
            &opts(false, None, None, true),
        );
        assert!(String::from_utf8(out).unwrap().starts_with("@r1\n"));
    }

    #[test]
    fn truncated_tail_record_dropped() {
        // one full record + a 2-line fragment → exactly one record out.
        let (cr, out) = run(
            b"@r1\nACGT\n+\nIIII\n@r2\nACGT\n",
            "r.fq",
            &opts(false, None, None, false),
        );
        assert_eq!(cr.count, 1);
        assert_eq!(out, b"@r1\nATGT\n+\nIIII\n");
    }

    #[test]
    fn empty_input_yields_empty_output() {
        let (cr, out) = run(b"", "r.fq", &opts(false, None, None, false));
        assert_eq!(cr.count, 0);
        assert!(out.is_empty());
    }

    #[test]
    fn crlf_line_endings_preserved_file_level() {
        // chomp strips only \n (keeps \r); seq C→T keeps \r\n; id2/qual verbatim.
        let (_, out) = run(
            b"@r1\r\nACGT\r\n+\r\nIIII\r\n",
            "r.fq",
            &opts(false, None, None, false),
        );
        assert_eq!(out, b"@r1\r\nATGT\r\n+\r\nIIII\r\n");
    }

    #[test]
    fn final_record_without_trailing_newline_written_verbatim() {
        // last qual line has no trailing \n — still a complete 4-line record;
        // written verbatim (no \n appended to qual).
        let (cr, out) = run(
            b"@r1\nACGT\n+\nIIII",
            "r.fq",
            &opts(false, None, None, false),
        );
        assert_eq!(cr.count, 1);
        assert_eq!(out, b"@r1\nATGT\n+\nIIII");
    }

    #[test]
    fn prefix_prepended_to_name() {
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join("reads.fq");
        std::fs::write(&inp, GOLDEN_IN).unwrap();
        let o = ConvertOptions {
            prefix: Some("pre".into()),
            ..opts(false, None, None, false)
        };
        let cr = bisulfite_convert_fastq_se(&inp, &tmp.path().join("t"), &o).unwrap();
        assert_eq!(cr.name, "pre.reads.fq_C_to_T.fastq");
    }

    // ---- paired-end conversion (Phase 7) -----------------------------------

    #[test]
    fn convert_g_to_a_uc_then_substitute() {
        // uc('ACGTacgtN') = 'ACGTACGTN', then G->A => 'ACATACATN'
        assert_eq!(convert_seq_g_to_a(b"ACGTacgtN\n"), b"ACATACATN\n");
        assert_eq!(convert_seq_g_to_a(b"ggGG\r\n"), b"AAAA\r\n");
    }

    fn run_pe(
        input: &[u8],
        name: &str,
        o: &ConvertOptions,
        read_number: u8,
    ) -> (ConvertedReads, Vec<u8>) {
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join(name);
        std::fs::write(&inp, input).unwrap();
        let td = tmp.path().join("t");
        let cr = bisulfite_convert_fastq_pe(&inp, &td, o, read_number).unwrap();
        let out = std::fs::read(&cr.path).unwrap();
        (cr, out)
    }

    #[test]
    fn pe_read1_c_to_t_with_slash_1_1_suffix() {
        let (cr, out) = run_pe(GOLDEN_IN, "r_1.fq", &opts(false, None, None, false), 1);
        assert_eq!(cr.name, "r_1.fq_C_to_T.fastq");
        assert_eq!(
            out,
            b"@read1_1:N:0:ATCG/1/1\nATGTATGTNN\n+\nIIIIIIIIII\n@read2_lane2/1/1\nTTTTGGTT\n+read2\nJJJJJJJJ\n".to_vec()
        );
    }

    #[test]
    fn pe_read2_g_to_a_with_slash_2_2_suffix() {
        let (cr, out) = run_pe(GOLDEN_IN, "r_2.fq", &opts(false, None, None, false), 2);
        assert_eq!(cr.name, "r_2.fq_G_to_A.fastq");
        assert_eq!(
            out,
            b"@read1_1:N:0:ATCG/2/2\nACATACATNN\n+\nIIIIIIIIII\n@read2_lane2/2/2\nCCCCAATT\n+read2\nJJJJJJJJ\n".to_vec()
        );
    }

    #[test]
    fn pe_suffix_inserted_before_newline_crlf() {
        // the /1/1 tag goes BEFORE the trailing \n; a CRLF id keeps its \r.
        let (_, out) = run_pe(
            b"@r1\r\nACGT\r\n+\r\nIIII\r\n",
            "r.fq",
            &opts(false, None, None, false),
            1,
        );
        assert_eq!(out, b"@r1\r/1/1\nATGT\r\n+\r\nIIII\r\n".to_vec());
    }

    #[test]
    fn pe_invalid_read_number_errors() {
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join("r.fq");
        std::fs::write(&inp, GOLDEN_IN).unwrap();
        assert!(
            bisulfite_convert_fastq_pe(
                &inp,
                &tmp.path().join("t"),
                &opts(false, None, None, false),
                3
            )
            .is_err()
        );
    }

    // ---- Phase 8: non-directional + pbat conversion variants ----------------

    /// G→A of `GOLDEN_IN` (uc then `tr/G/A/`): read1 ACGTACGTNN→ACATACATNN,
    /// read2 CCCCGGTT→CCCCAATT. id2/qual verbatim; fix_IDs ws→`_`.
    const GOLDEN_OUT_GA: &[u8] =
        b"@read1_1:N:0:ATCG\nACATACATNN\n+\nIIIIIIIIII\n@read2_lane2\nCCCCAATT\n+read2\nJJJJJJJJ\n";

    #[test]
    fn se_ga_entry_point_g_to_a_no_suffix() {
        // pbat SE + the G→A half of non-dir SE: G→A bytes, `_G_to_A` stem, no tag.
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join("reads.fq");
        std::fs::write(&inp, GOLDEN_IN).unwrap();
        let cr = bisulfite_convert_fastq_se_ga(
            &inp,
            &tmp.path().join("t"),
            &opts(false, None, None, false),
        )
        .unwrap();
        let out = std::fs::read(&cr.path).unwrap();
        assert_eq!(out, GOLDEN_OUT_GA);
        assert_eq!(cr.name, "reads.fq_G_to_A.fastq");
        assert_eq!(cr.count, 2);
    }

    fn run_pe_kind(
        input: &[u8],
        name: &str,
        o: &ConvertOptions,
        read_number: u8,
        kind: ConvKind,
    ) -> (ConvertedReads, Vec<u8>) {
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join(name);
        std::fs::write(&inp, input).unwrap();
        let td = tmp.path().join("t");
        let cr = bisulfite_convert_fastq_pe_kind(&inp, &td, o, read_number, kind).unwrap();
        let out = std::fs::read(&cr.path).unwrap();
        (cr, out)
    }

    #[test]
    fn pe_pbat_r1_is_g_to_a_with_slash_1_1() {
        // pbat INVERTS directional: R1 → G→A `/1/1` `_G_to_A` (not C→T).
        let (cr, out) = run_pe_kind(
            GOLDEN_IN,
            "r_1.fq",
            &opts(false, None, None, false),
            1,
            ConvKind::Ga,
        );
        assert_eq!(cr.name, "r_1.fq_G_to_A.fastq");
        assert_eq!(
            out,
            b"@read1_1:N:0:ATCG/1/1\nACATACATNN\n+\nIIIIIIIIII\n@read2_lane2/1/1\nCCCCAATT\n+read2\nJJJJJJJJ\n".to_vec()
        );
    }

    #[test]
    fn pe_pbat_r2_is_c_to_t_with_slash_2_2() {
        // pbat R2 → C→T `/2/2` `_C_to_T` (the mirror of directional R1).
        let (cr, out) = run_pe_kind(
            GOLDEN_IN,
            "r_2.fq",
            &opts(false, None, None, false),
            2,
            ConvKind::Ct,
        );
        assert_eq!(cr.name, "r_2.fq_C_to_T.fastq");
        assert_eq!(
            out,
            b"@read1_1:N:0:ATCG/2/2\nATGTATGTNN\n+\nIIIIIIIIII\n@read2_lane2/2/2\nTTTTGGTT\n+read2\nJJJJJJJJ\n".to_vec()
        );
    }

    #[test]
    fn pe_nondir_makes_both_kinds_per_mate() {
        // non-dir: each mate → BOTH C→T and G→A (4 temp files); the `/1/1`,`/2/2`
        // tag is per-mate regardless of kind, the stem follows the kind.
        let o = opts(false, None, None, false);
        let (ct1, _) = run_pe_kind(GOLDEN_IN, "r_1.fq", &o, 1, ConvKind::Ct);
        let (ga1, ga1_out) = run_pe_kind(GOLDEN_IN, "r_1.fq", &o, 1, ConvKind::Ga);
        let (ct2, ct2_out) = run_pe_kind(GOLDEN_IN, "r_2.fq", &o, 2, ConvKind::Ct);
        let (ga2, _) = run_pe_kind(GOLDEN_IN, "r_2.fq", &o, 2, ConvKind::Ga);
        assert_eq!(ct1.name, "r_1.fq_C_to_T.fastq");
        assert_eq!(ga1.name, "r_1.fq_G_to_A.fastq");
        assert_eq!(ct2.name, "r_2.fq_C_to_T.fastq");
        assert_eq!(ga2.name, "r_2.fq_G_to_A.fastq");
        // R1 G→A carries the `/1/1` tag; R2 C→T carries `/2/2`.
        assert!(ga1_out.starts_with(b"@read1_1:N:0:ATCG/1/1\nACATACATNN\n"));
        assert!(ct2_out.starts_with(b"@read1_1:N:0:ATCG/2/2\nATGTATGTNN\n"));
    }

    // ---- Phase 9a: FastA conversion (2-line records, `>` prefix, `.fa`) ------

    /// 2-line FastA: `>id` / seq, no `+`/qual. Same IDs/seqs as `GOLDEN_IN`.
    const GOLDEN_FA_IN: &[u8] = b">read1 1:N:0:ATCG\nACGTacgtNN\n>read2\tlane2\nccCCggTT\n";
    /// C→T (uc then tr/C/T/); `>` PRESERVED, fix_IDs ws→`_`; no qual lines.
    const GOLDEN_FA_OUT_CT: &[u8] = b">read1_1:N:0:ATCG\nATGTATGTNN\n>read2_lane2\nTTTTGGTT\n";
    /// G→A.
    const GOLDEN_FA_OUT_GA: &[u8] = b">read1_1:N:0:ATCG\nACATACATNN\n>read2_lane2\nCCCCAATT\n";

    fn run_fa(input: &[u8], name: &str, o: &ConvertOptions) -> (ConvertedReads, Vec<u8>) {
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join(name);
        std::fs::write(&inp, input).unwrap();
        let cr = bisulfite_convert_fasta_se(&inp, &tmp.path().join("t"), o).unwrap();
        let out = std::fs::read(&cr.path).unwrap();
        (cr, out)
    }

    #[test]
    fn fasta_se_c_to_t_golden() {
        let (cr, out) = run_fa(GOLDEN_FA_IN, "reads.fa", &opts(false, None, None, false));
        assert_eq!(out, GOLDEN_FA_OUT_CT);
        assert_eq!(cr.name, "reads.fa_C_to_T.fa"); // `.fa`, not `.fastq`
        assert_eq!(cr.count, 2);
    }

    #[test]
    fn fasta_se_g_to_a_golden() {
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join("reads.fa");
        std::fs::write(&inp, GOLDEN_FA_IN).unwrap();
        let cr = bisulfite_convert_fasta_se_ga(
            &inp,
            &tmp.path().join("t"),
            &opts(false, None, None, false),
        )
        .unwrap();
        assert_eq!(std::fs::read(&cr.path).unwrap(), GOLDEN_FA_OUT_GA);
        assert_eq!(cr.name, "reads.fa_G_to_A.fa");
    }

    fn run_fa_kind(
        input: &[u8],
        name: &str,
        o: &ConvertOptions,
        read_number: u8,
        kind: ConvKind,
    ) -> (ConvertedReads, Vec<u8>) {
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join(name);
        std::fs::write(&inp, input).unwrap();
        let cr = bisulfite_convert_fasta_pe_kind(&inp, &tmp.path().join("t"), o, read_number, kind)
            .unwrap();
        let out = std::fs::read(&cr.path).unwrap();
        (cr, out)
    }

    #[test]
    fn fasta_pe_pbat_r1_ga_r2_ct() {
        // pbat PE FastA: R1 → G→A `/1/1` `_G_to_A.fa`; R2 → C→T `/2/2` `_C_to_T.fa`.
        let (cr1, out1) = run_fa_kind(
            GOLDEN_FA_IN,
            "r_1.fa",
            &opts(false, None, None, false),
            1,
            ConvKind::Ga,
        );
        assert_eq!(cr1.name, "r_1.fa_G_to_A.fa");
        assert_eq!(
            out1,
            b">read1_1:N:0:ATCG/1/1\nACATACATNN\n>read2_lane2/1/1\nCCCCAATT\n".to_vec()
        );
        let (cr2, out2) = run_fa_kind(
            GOLDEN_FA_IN,
            "r_2.fa",
            &opts(false, None, None, false),
            2,
            ConvKind::Ct,
        );
        assert_eq!(cr2.name, "r_2.fa_C_to_T.fa");
        assert_eq!(
            out2,
            b">read1_1:N:0:ATCG/2/2\nATGTATGTNN\n>read2_lane2/2/2\nTTTTGGTT\n".to_vec()
        );
    }

    #[test]
    fn fasta_per_record_sanity_record2_dies() {
        // 🔴 rev1 A/B: FastA dies on EVERY record whose header is not `^>` (Perl
        // 5271), NOT record-1-only like FastQ. A malformed record 2 must die.
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join("bad.fa");
        std::fs::write(&inp, b">r1\nACGT\nNOT_A_HEADER\nACGT\n").unwrap();
        assert!(
            bisulfite_convert_fasta_se(
                &inp,
                &tmp.path().join("t"),
                &opts(false, None, None, false)
            )
            .is_err(),
            "FastA record-2 with a non-`>` header must die (per-record sanity)"
        );
        // contrast: the SAME malformed record-2 PASSES under FastQ (record-1-only).
        let fq = tmp.path().join("ok.fq");
        std::fs::write(&fq, b"@r1\nACGT\n+\nIIII\nNOT_A_HEADER\nACGT\n+\nIIII\n").unwrap();
        assert!(
            bisulfite_convert_fastq_se(
                &fq,
                &tmp.path().join("t2"),
                &opts(false, None, None, false)
            )
            .is_ok()
        );
    }

    #[test]
    fn fasta_record1_malformed_dies() {
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join("bad.fa");
        std::fs::write(&inp, b"@notfasta\nACGT\n").unwrap(); // `@` not `>`
        assert!(
            bisulfite_convert_fasta_se(
                &inp,
                &tmp.path().join("t"),
                &opts(false, None, None, false)
            )
            .is_err()
        );
    }

    #[test]
    fn fasta_se_gzip_decompresses_to_plain() {
        let (cr, raw) = run_fa(GOLDEN_FA_IN, "reads.fa", &opts(true, None, None, false));
        assert_eq!(cr.name, "reads.fa_C_to_T.fa.gz");
        assert_eq!(gunzip_bytes(&raw), GOLDEN_FA_OUT_CT); // SE FastA honors --gzip
    }

    #[test]
    fn fasta_pe_gzip_forced_off() {
        // PE FastA does NOT gzip even when --gzip is set (Perl warns + uncompressed).
        let (cr, out) = run_fa_kind(
            GOLDEN_FA_IN,
            "r_1.fa",
            &opts(true, None, None, false),
            1,
            ConvKind::Ct,
        );
        assert_eq!(cr.name, "r_1.fa_C_to_T.fa"); // NOT `.fa.gz`
        assert!(out.starts_with(b">read1_1:N:0:ATCG/1/1\n")); // plain text, not gzip
    }

    #[test]
    fn fasta_empty_and_crlf() {
        let (cr, out) = run_fa(b"", "r.fa", &opts(false, None, None, false));
        assert_eq!(cr.count, 0);
        assert!(out.is_empty());
        // CRLF: chomp strips \n (keeps \r) on the header; seq keeps \r\n.
        let (_, out2) = run_fa(b">r1\r\nACGT\r\n", "r.fa", &opts(false, None, None, false));
        assert_eq!(out2, b">r1\r\nATGT\r\n");
    }

    #[test]
    fn fasta_skip_and_upto() {
        let input = b">r1\nAA\n>r2\nAA\n>r3\nAA\n>r4\nAA\n>r5\nAA\n";
        let (cr, out) = run_fa(input, "r.fa", &opts(false, Some(2), Some(4), false));
        let s = String::from_utf8(out).unwrap();
        assert!(s.contains(">r3") && s.contains(">r4"));
        assert!(!s.contains(">r1") && !s.contains(">r2") && !s.contains(">r5"));
        assert_eq!(cr.count, 5); // count runs over unskipped numbering; upto breaks at 5
    }

    // ---- model (b) tagged interleaved conversion (phase 8) -----------------

    /// Write `input`, run `convert_se_tagged_interleaved`, return (ConvertedReads, bytes).
    fn run_tagged(
        input: &[u8],
        name: &str,
        o: &ConvertOptions,
        fasta: bool,
    ) -> (ConvertedReads, Vec<u8>) {
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join(name);
        std::fs::write(&inp, input).unwrap();
        let td = tmp.path().join("t");
        let cr = convert_se_tagged_interleaved(&inp, &td, o, fasta).unwrap();
        let out = std::fs::read(&cr.path).unwrap();
        (cr, out)
    }

    /// Reference single-end tagged bytes, without the input checks, over in-memory
    /// input; the oracle for the golden-bytes test below.
    fn se_tagged_reference(input: &[u8], o: &ConvertOptions, fasta: bool) -> Vec<u8> {
        let mut reader = input;
        let mut out = Vec::new();
        let (mut id, mut seq, mut id2, mut qual) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut count = 0u64;
        loop {
            id.clear();
            seq.clear();
            id2.clear();
            qual.clear();
            let n1 = reader.read_until(b'\n', &mut id).unwrap();
            let n2 = reader.read_until(b'\n', &mut seq).unwrap();
            if fasta {
                if n1 == 0 || n2 == 0 {
                    break;
                }
            } else {
                let n3 = reader.read_until(b'\n', &mut id2).unwrap();
                let n4 = reader.read_until(b'\n', &mut qual).unwrap();
                if n1 == 0 || n2 == 0 || n3 == 0 || n4 == 0 {
                    break;
                }
            }
            count += 1;
            let fixed_id = fix_id(chomp_newline(&id), o.icpc);
            if o.skip.is_some_and(|s| s > 0 && count <= s) {
                continue;
            }
            if o.upto.is_some_and(|u| u > 0 && count > u) {
                break;
            }
            for (tag, conv) in [(b"__CT", ConvKind::Ct), (b"__GA", ConvKind::Ga)] {
                out.extend_from_slice(&fixed_id);
                out.extend_from_slice(tag);
                out.push(b'\n');
                out.extend_from_slice(&convert_one(&seq, conv));
                if !fasta {
                    out.extend_from_slice(&id2);
                    out.extend_from_slice(&qual);
                }
            }
        }
        out
    }

    /// `convert_se_tagged_interleaved` writes the reference bytes for `--skip`,
    /// `--upto`, `--icpc`, gzipped input, `--gzip` output and FastA.
    #[test]
    fn se_tagged_matches_the_reference_loop() {
        let fq = b"@a 1\nACGTNacgt\n+\nIIIIIIIII\n@b  x\nGGCC\n+\nJJJJ\n@c\nTTTT\n+\nKKKK\n";
        let fa = b">a 1\nACGTNacgt\n>b  x\nGGCC\n>c\nTTTT\n";
        // (FastA, options, input name); a `.gz` name gzips the input.
        let cases = [
            (false, opts(false, None, None, false), "r.fq"),
            (false, opts(false, Some(1), None, false), "r.fq"),
            (false, opts(false, None, Some(2), false), "r.fq"),
            (false, opts(false, Some(1), Some(2), false), "r.fq"),
            (false, opts(false, None, None, true), "r.fq"),
            (false, opts(true, None, None, false), "r.fq"),
            (false, opts(false, None, None, false), "r.fq.gz"),
            (true, opts(false, None, None, false), "r.fa"),
            (true, opts(false, Some(1), None, true), "r.fa"),
        ];
        for (i, (fasta, o, name)) in cases.into_iter().enumerate() {
            let input: &[u8] = if fasta { fa } else { fq };
            let tmp = TempDir::new().unwrap();
            let p = tmp.path().join(name);
            if name.ends_with(".gz") {
                let mut enc = GzEncoder::new(Vec::new(), Compression::default());
                enc.write_all(input).unwrap();
                std::fs::write(&p, enc.finish().unwrap()).unwrap();
            } else {
                std::fs::write(&p, input).unwrap();
            }
            let td = tmp.path().join("t");
            std::fs::create_dir_all(&td).unwrap();
            let cr = convert_se_tagged_interleaved(&p, &td, &o, fasta).unwrap();
            let mut got = Vec::new();
            open_reader(&cr.path)
                .unwrap()
                .read_to_end(&mut got)
                .unwrap();
            assert_eq!(got, se_tagged_reference(input, &o, fasta), "case {i}");
        }
    }

    /// Each mate is converted on its own, so unequal mates keep their own counts.
    #[test]
    fn pe_tagged_converts_unequal_mates_in_full() {
        let tmp = TempDir::new().unwrap();
        let (p1, p2) = (tmp.path().join("r_1.fq"), tmp.path().join("r_2.fq"));
        std::fs::write(
            &p1,
            b"@a\nACGT\n+\nIIII\n@b\nACGT\n+\nIIII\n@c\nACGT\n+\nIIII\n",
        )
        .unwrap();
        std::fs::write(&p2, b"@a\nACGT\n+\nIIII\n@b\nACGT\n+\nIIII\n").unwrap();
        let td = tmp.path().join("t");
        std::fs::create_dir_all(&td).unwrap();
        let o = opts(false, None, None, false);
        let (m1, m2) = convert_pe_tagged_interleaved(&p1, &p2, &td, &o, false).unwrap();
        assert_eq!((m1.count, m2.count), (3, 2));
        let records = |cr: &ConvertedReads| {
            let lines = std::fs::read(&cr.path)
                .unwrap()
                .iter()
                .filter(|&&b| b == b'\n')
                .count();
            assert_eq!(lines % 4, 0, "{}", cr.name);
            lines / 4
        };
        assert_eq!(
            (records(&m1), records(&m2)),
            (6, 4),
            "two tagged records per read"
        );
    }

    #[test]
    fn tagged_fastq_interleaves_ct_then_ga_per_read() {
        // 2 reads → 4 records, CT then GA per base-id; C→T / G→A seqs; id2/qual
        // verbatim on BOTH halves; count = N base reads (NOT 2N).
        let input = b"@r1\nACGT\n+\nIIII\n@r2\nGGCC\n+\nJJJJ\n";
        let (cr, out) = run_tagged(input, "reads.fq", &opts(false, None, None, false), false);
        // ACGT: C→T=ATGT, G→A=ACAT ; GGCC: C→T=GGTT, G→A=AACC
        let expected: &[u8] = b"@r1__CT\nATGT\n+\nIIII\n@r1__GA\nACAT\n+\nIIII\n\
                                @r2__CT\nGGTT\n+\nJJJJ\n@r2__GA\nAACC\n+\nJJJJ\n";
        assert_eq!(out, expected);
        assert_eq!(cr.count, 2); // base reads
        assert_eq!(cr.name, "reads.fq_CT_GA_tagged.fastq");
    }

    #[test]
    fn tagged_fasta_pair() {
        let input = b">r1\nACGT\n>r2\nTTGG\n";
        let (cr, out) = run_tagged(input, "reads.fa", &opts(false, None, None, false), true);
        // ACGT: C→T=ATGT, G→A=ACAT ; TTGG: C→T=TTGG (no C), G→A=TTAA
        let expected: &[u8] = b">r1__CT\nATGT\n>r1__GA\nACAT\n>r2__CT\nTTGG\n>r2__GA\nTTAA\n";
        assert_eq!(out, expected);
        assert_eq!(cr.count, 2);
        assert_eq!(cr.name, "reads.fa_CT_GA_tagged.fa");
    }

    #[test]
    fn tagged_upto_gates_base_count_no_mid_pair_truncation() {
        // --upto 2: base reads r1,r2 each emit BOTH halves (4 complete records);
        // r3,r4 absent. Never truncates mid-pair (skip/upto gate the BASE count).
        let input = b"@r1\nA\n+\nI\n@r2\nC\n+\nI\n@r3\nG\n+\nI\n@r4\nT\n+\nI\n";
        let (_cr, out) = run_tagged(input, "reads.fq", &opts(false, None, Some(2), false), false);
        let s = String::from_utf8(out).unwrap();
        assert!(s.contains("@r1__CT") && s.contains("@r1__GA"));
        assert!(s.contains("@r2__CT") && s.contains("@r2__GA"));
        assert!(!s.contains("@r3") && !s.contains("@r4"));
        // exactly 4 header lines (2 base reads × 2 halves) → no half dropped.
        assert_eq!(s.matches("__CT\n").count(), 2);
        assert_eq!(s.matches("__GA\n").count(), 2);
    }

    #[test]
    fn tagged_id_ending_in_reserved_tag_dies() {
        // a read whose post-fix_id ID already ends with __CT/__GA cannot be split.
        for bad in [
            b"@r1__CT\nACGT\n+\nIIII\n".as_slice(),
            b"@x__GA\nACGT\n+\nIIII\n",
        ] {
            let tmp = TempDir::new().unwrap();
            let inp = tmp.path().join("reads.fq");
            std::fs::write(&inp, bad).unwrap();
            let td = tmp.path().join("t");
            let err =
                convert_se_tagged_interleaved(&inp, &td, &opts(false, None, None, false), false)
                    .unwrap_err();
            assert!(format!("{err}").contains("reserved combined-index conversion tag"));
        }
    }

    #[test]
    fn tagged_collision_after_whitespace_collapse_dies() {
        // `@foo __CT` → fix_id (default) collapses the space → `@foo___CT`, which
        // ends with __CT (the post-fix_id check, A-I3). Must die.
        let input = b"@foo __CT\nACGT\n+\nIIII\n";
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join("reads.fq");
        std::fs::write(&inp, input).unwrap();
        let td = tmp.path().join("t");
        let err = convert_se_tagged_interleaved(&inp, &td, &opts(false, None, None, false), false)
            .unwrap_err();
        assert!(format!("{err}").contains("reserved combined-index conversion tag"));
    }

    // ---- PE tagged interleaved (Phase 6, model (b) PE) ----------------------

    /// Write `input1`/`input2`, run `convert_pe_tagged_interleaved`, return
    /// `((cr1, bytes1), (cr2, bytes2))` for the `-1` and `-2` tagged files.
    fn run_pe_tagged(
        input1: &[u8],
        name1: &str,
        input2: &[u8],
        name2: &str,
        o: &ConvertOptions,
        fasta: bool,
    ) -> ((ConvertedReads, Vec<u8>), (ConvertedReads, Vec<u8>)) {
        let tmp = TempDir::new().unwrap();
        let inp1 = tmp.path().join(name1);
        let inp2 = tmp.path().join(name2);
        std::fs::write(&inp1, input1).unwrap();
        std::fs::write(&inp2, input2).unwrap();
        let td = tmp.path().join("t");
        let (cr1, cr2) = convert_pe_tagged_interleaved(&inp1, &inp2, &td, o, fasta).unwrap();
        let out1 = std::fs::read(&cr1.path).unwrap();
        let out2 = std::fs::read(&cr2.path).unwrap();
        ((cr1, out1), (cr2, out2))
    }

    /// The per-mate PE tagged converter writes the lockstep oracle's bytes for mates of
    /// equal length.
    #[test]
    fn pe_tagged_per_mate_matches_the_lockstep_converter() {
        let r1 = b"@a 1\nACGTNacgt\n+\nIIIIIIIII\n@b\nGGCC\n+\nJJJJ\n@c\nTTTT\n+\nKKKK\n";
        let r2 = b"@a 2\nTTAACCGG\n+\nKKKKKKKK\n@b\nCCGG\n+\nLLLL\n@c\nGGGG\n+\nMMMM\n";
        let f1 = b">a 1\nACGTNacgt\n>b\nGGCC\n>c\nTTTT\n";
        let f2 = b">a 2\nTTAACCGG\n>b\nCCGG\n>c\nGGGG\n";
        let same_name = ConvertOptions {
            mate_in_name: true,
            ..opts(false, None, None, false)
        };
        // (FastA, options, mate 1 name, mate 2 name); a `.gz` name gzips the input.
        let cases = [
            (false, opts(false, None, None, false), "r_1.fq", "r_2.fq"),
            (false, opts(false, Some(1), None, false), "r_1.fq", "r_2.fq"),
            (false, opts(false, None, Some(2), false), "r_1.fq", "r_2.fq"),
            (false, opts(false, None, None, true), "r_1.fq", "r_2.fq"),
            (false, opts(true, None, None, false), "r_1.fq", "r_2.fq"),
            (
                false,
                opts(false, None, None, false),
                "r_1.fq.gz",
                "r_2.fq.gz",
            ),
            (true, opts(false, None, None, false), "r_1.fa", "r_2.fa"),
            (false, same_name, "r.fq", "r.fq"),
        ];
        for (i, (fasta, o, n1, n2)) in cases.into_iter().enumerate() {
            let (in1, in2): (&[u8], &[u8]) = if fasta { (f1, f2) } else { (r1, r2) };
            let tmp = TempDir::new().unwrap();
            let (d1, d2) = (tmp.path().join("m1"), tmp.path().join("m2"));
            std::fs::create_dir_all(&d1).unwrap();
            std::fs::create_dir_all(&d2).unwrap();
            let (p1, p2) = (d1.join(n1), d2.join(n2));
            for (p, bytes) in [(&p1, in1), (&p2, in2)] {
                if p.to_string_lossy().ends_with(".gz") {
                    let mut enc = GzEncoder::new(Vec::new(), Compression::default());
                    enc.write_all(bytes).unwrap();
                    std::fs::write(p, enc.finish().unwrap()).unwrap();
                } else {
                    std::fs::write(p, bytes).unwrap();
                }
            }
            let read = |cr: &ConvertedReads| {
                let mut v = Vec::new();
                open_reader(&cr.path).unwrap().read_to_end(&mut v).unwrap();
                v
            };
            let (t_new, t_old) = (tmp.path().join("new"), tmp.path().join("old"));
            std::fs::create_dir_all(&t_new).unwrap();
            std::fs::create_dir_all(&t_old).unwrap();
            let new = convert_pe_tagged_interleaved(&p1, &p2, &t_new, &o, fasta).unwrap();
            let old = convert_pe_tagged_interleaved_lockstep(&p1, &p2, &t_old, &o, fasta).unwrap();
            for (a, b) in [(&new.0, &old.0), (&new.1, &old.1)] {
                assert_eq!(a.name, b.name, "case {i}");
                assert_eq!(a.count, b.count, "case {i}");
                assert_eq!(read(a), read(b), "case {i}: {}", a.name);
            }
        }
    }

    #[test]
    fn pe_tagged_interleaves_ct_then_ga_per_pair_fastq() {
        // 2 base pairs → 4 emitted pairs (2N), CT then GA per base id, base-id
        // contiguous. -1 file: mate1 C→T (__CT) then mate1 G→A (__GA); -2 file: mate2
        // G→A (__CT) then mate2 C→T (__GA). Tag goes BEFORE the /1/1,/2/2 mate suffix.
        let r1 = b"@a\nACGT\n+\nIIII\n@b\nGGCC\n+\nJJJJ\n";
        let r2 = b"@a\nTTAA\n+\nKKKK\n@b\nCCGG\n+\nLLLL\n";
        let ((cr1, out1), (cr2, out2)) = run_pe_tagged(
            r1,
            "reads_1.fq",
            r2,
            "reads_2.fq",
            &opts(false, None, None, false),
            false,
        );
        // -1 file (mate 1): ACGT C→T=ATGT / G→A=ACAT ; GGCC C→T=GGTT / G→A=AACC.
        let exp1: &[u8] = b"@a__CT/1/1\nATGT\n+\nIIII\n@a__GA/1/1\nACAT\n+\nIIII\n\
                            @b__CT/1/1\nGGTT\n+\nJJJJ\n@b__GA/1/1\nAACC\n+\nJJJJ\n";
        // -2 file (mate 2): __CT → G→A, __GA → C→T. TTAA G→A=TTAA / C→T=TTAA ;
        // CCGG G→A=CCAA(? no G→A: C→C,C→C,G→A,G→A = CCAA) / C→T=TTGG.
        let exp2: &[u8] = b"@a__CT/2/2\nTTAA\n+\nKKKK\n@a__GA/2/2\nTTAA\n+\nKKKK\n\
                            @b__CT/2/2\nCCAA\n+\nLLLL\n@b__GA/2/2\nTTGG\n+\nLLLL\n";
        assert_eq!(out1, exp1, "-1 tagged file");
        assert_eq!(out2, exp2, "-2 tagged file");
        assert_eq!(cr1.count, 2); // BASE pairs (not 2N)
        assert_eq!(cr2.count, 2);
        assert_eq!(cr1.name, "reads_1.fq_CT_GA_tagged.fastq");
        assert_eq!(cr2.name, "reads_2.fq_CT_GA_tagged.fastq");
    }

    #[test]
    fn pe_tagged_tag_goes_before_the_mate_suffix() {
        // The LOAD-BEARING placement (reviews A-I1/B-I1): the emitted qname is
        // `<base>__CT/1/1`, NOT `<base>/1/1__CT` — so Bowtie 2's `/1` strip leaves
        // `<base>__CT/1`, which SamPair::from_lines pairs and strip_conv_tag splits.
        let r1 = b"@base\nACGT\n+\nIIII\n";
        let r2 = b"@base\nACGT\n+\nIIII\n";
        let ((_c1, out1), (_c2, out2)) = run_pe_tagged(
            r1,
            "r_1.fq",
            r2,
            "r_2.fq",
            &opts(false, None, None, false),
            false,
        );
        let s1 = String::from_utf8(out1).unwrap();
        let s2 = String::from_utf8(out2).unwrap();
        assert!(s1.contains("@base__CT/1/1\n"), "got: {s1}");
        assert!(s1.contains("@base__GA/1/1\n"), "got: {s1}");
        assert!(s2.contains("@base__CT/2/2\n"), "got: {s2}");
        assert!(s2.contains("@base__GA/2/2\n"), "got: {s2}");
        // never the broken tag-after-suffix shape.
        assert!(!s1.contains("/1/1__CT"), "tag must precede the mate suffix");
        assert!(!s2.contains("/2/2__GA"), "tag must precede the mate suffix");
    }

    // ---- #1265: mates that share a file name --------------------------------

    #[test]
    fn for_pair_sets_mate_in_name_for_equal_file_names() {
        let o = opts(false, None, None, false);
        let flag = |a: &str, b: &str| o.for_pair(Path::new(a), Path::new(b)).mate_in_name;
        assert!(flag("a/r.fq", "b/r.fq"));
        assert!(flag("r.fq", "r.fq"));
        assert!(flag("a/R.fq", "b/r.fq"));
        assert!(!flag("r_1.fq", "r_2.fq"));
        assert!(!flag("a/r.fq", "a/r.fq.gz"));
        assert!(!flag("/", "b/r.fq"));
        let prefixed = ConvertOptions {
            prefix: Some("p".into()),
            ..o.clone()
        };
        assert!(
            prefixed
                .for_pair(Path::new("a/r.fq"), Path::new("b/r.fq"))
                .mate_in_name
        );
    }

    /// Convert `input` named `name` as mate `read_number` with `mate_in_name` set.
    fn run_pe_kind_mate_in_name(
        input: &[u8],
        name: &str,
        o: &ConvertOptions,
        read_number: u8,
        kind: ConvKind,
        fasta: bool,
    ) -> (ConvertedReads, Vec<u8>) {
        let tmp = TempDir::new().unwrap();
        let inp = tmp.path().join(name);
        std::fs::write(&inp, input).unwrap();
        let td = tmp.path().join("t");
        let o = ConvertOptions {
            mate_in_name: true,
            ..o.clone()
        };
        let cr = if fasta {
            bisulfite_convert_fasta_pe_kind(&inp, &td, &o, read_number, kind).unwrap()
        } else {
            bisulfite_convert_fastq_pe_kind(&inp, &td, &o, read_number, kind).unwrap()
        };
        let out = std::fs::read(&cr.path).unwrap();
        (cr, out)
    }

    #[test]
    fn pe_temp_names_carry_the_mate_when_mate_in_name() {
        let o = opts(false, None, None, false);
        let (cr1, out1) = run_pe_kind_mate_in_name(GOLDEN_IN, "r.fq", &o, 1, ConvKind::Ct, false);
        let (cr2, _) = run_pe_kind_mate_in_name(GOLDEN_IN, "r.fq", &o, 2, ConvKind::Ct, false);
        assert_eq!(cr1.name, "r.fq_1_C_to_T.fastq");
        assert_eq!(cr2.name, "r.fq_2_C_to_T.fastq");
        let (plain, plain_out) = run_pe_kind(GOLDEN_IN, "r.fq", &o, 1, ConvKind::Ct);
        assert_eq!(plain.name, "r.fq_C_to_T.fastq");
        assert_eq!(out1, plain_out, "the name changes, the content does not");

        let gz = opts(true, None, None, false);
        let (cr, _) = run_pe_kind_mate_in_name(GOLDEN_IN, "r.fq", &gz, 2, ConvKind::Ga, false);
        assert_eq!(cr.name, "r.fq_2_G_to_A.fastq.gz");
        let pre = ConvertOptions {
            prefix: Some("p".into()),
            ..o.clone()
        };
        let (cr, _) = run_pe_kind_mate_in_name(GOLDEN_IN, "r.fq", &pre, 1, ConvKind::Ga, false);
        assert_eq!(cr.name, "p.r.fq_1_G_to_A.fastq");
        let (cr, _) = run_pe_kind_mate_in_name(GOLDEN_FA_IN, "r.fa", &gz, 2, ConvKind::Ga, true);
        assert_eq!(cr.name, "r.fa_2_G_to_A.fa");
    }

    #[test]
    fn reject_shared_temp_path_names_the_pair() {
        let (r1, r2) = (Path::new("a/r.fq"), Path::new("b/r.fq"));
        let ct = Path::new("/t/r.fq_C_to_T.fastq");
        let ga = Path::new("/t/r.fq_G_to_A.fastq");
        assert!(reject_shared_temp_path(r1, r2, &[ct, ga]).is_ok());
        let err = reject_shared_temp_path(r1, r2, &[ct, ga, Path::new("/t/R.FQ_C_TO_T.FASTQ")])
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("a/r.fq and b/r.fq share the temp file /t/R.FQ_C_TO_T.FASTQ"),
            "{err}"
        );
    }

    #[test]
    fn pe_tagged_rejects_a_shared_name_before_writing() {
        let tmp = TempDir::new().unwrap();
        let (a, b) = (tmp.path().join("a"), tmp.path().join("b"));
        std::fs::create_dir_all(&a).unwrap();
        std::fs::create_dir_all(&b).unwrap();
        std::fs::write(a.join("r.fq"), b"@x\nACGT\n+\nIIII\n").unwrap();
        std::fs::write(b.join("r.fq"), b"@x\nTTGG\n+\nIIII\n").unwrap();
        let td = tmp.path().join("t");
        let o = opts(false, None, None, false);
        let err = convert_pe_tagged_interleaved(&a.join("r.fq"), &b.join("r.fq"), &td, &o, false)
            .unwrap_err()
            .to_string();
        assert!(err.contains("share the temp file"), "{err}");
        assert!(
            !td.join("r.fq_CT_GA_tagged.fastq").exists(),
            "nothing written"
        );
    }

    #[test]
    fn converted_name_ignores_mate_in_name() {
        let o = ConvertOptions {
            mate_in_name: true,
            ..opts(false, None, None, false)
        };
        assert_eq!(
            converted_name(Path::new("a/r.fq"), &o, "_C_to_T", false).unwrap(),
            "r.fq_C_to_T.fastq"
        );
    }

    #[test]
    fn pe_tagged_names_carry_the_mate_when_mate_in_name() {
        let tmp = TempDir::new().unwrap();
        let (a, b) = (tmp.path().join("a"), tmp.path().join("b"));
        std::fs::create_dir_all(&a).unwrap();
        std::fs::create_dir_all(&b).unwrap();
        std::fs::write(a.join("r.fq"), b"@x\nACGT\n+\nIIII\n").unwrap();
        std::fs::write(b.join("r.fq"), b"@x\nTTGG\n+\nIIII\n").unwrap();
        let o = opts(false, None, None, false);
        let (r1, r2) = (a.join("r.fq"), b.join("r.fq"));
        let (cr1, cr2) = convert_pe_tagged_interleaved(
            &r1,
            &r2,
            &tmp.path().join("t"),
            &o.for_pair(&r1, &r2),
            false,
        )
        .unwrap();
        assert_eq!(cr1.name, "r.fq_1_CT_GA_tagged.fastq");
        assert_eq!(cr2.name, "r.fq_2_CT_GA_tagged.fastq");
        assert!(
            String::from_utf8(std::fs::read(&cr2.path).unwrap())
                .unwrap()
                .contains("@x__CT/2/2\n")
        );
    }

    #[test]
    fn pe_tagged_fasta_pair_no_gzip() {
        // FastA: 2-line records, `>` headers, NO +/qual; PE FastA never gzips even with
        // gzip requested → `.fa` ext (cf. bisulfite_convert_fasta_pe_kind).
        let r1 = b">a\nACGT\n>b\nTTGG\n";
        let r2 = b">a\nCCAA\n>b\nGGTT\n";
        let ((cr1, out1), (cr2, out2)) = run_pe_tagged(
            r1,
            "reads_1.fa",
            r2,
            "reads_2.fa",
            &opts(true, None, None, false),
            true,
        );
        let exp1: &[u8] =
            b">a__CT/1/1\nATGT\n>a__GA/1/1\nACAT\n>b__CT/1/1\nTTGG\n>b__GA/1/1\nTTAA\n";
        // mate2: __CT→G→A, __GA→C→T. CCAA G→A=CCAA / C→T=TTAA ; GGTT G→A=AATT / C→T=GGTT.
        let exp2: &[u8] =
            b">a__CT/2/2\nCCAA\n>a__GA/2/2\nTTAA\n>b__CT/2/2\nAATT\n>b__GA/2/2\nGGTT\n";
        assert_eq!(out1, exp1);
        assert_eq!(out2, exp2);
        assert_eq!(cr1.name, "reads_1.fa_CT_GA_tagged.fa"); // never .fa.gz
        assert_eq!(cr2.name, "reads_2.fa_CT_GA_tagged.fa");
    }

    #[test]
    fn pe_tagged_upto_gates_base_pair_count_no_mid_pair_truncation() {
        // --upto 2: base pairs a,b each emit BOTH tagged pairs on BOTH mate files;
        // c,d absent. skip/upto gate the BASE count N (NOT 2N), never mid-pair.
        let r1 = b"@a\nA\n+\nI\n@b\nC\n+\nI\n@c\nG\n+\nI\n@d\nT\n+\nI\n";
        let r2 = b"@a\nT\n+\nI\n@b\nG\n+\nI\n@c\nC\n+\nI\n@d\nA\n+\nI\n";
        let ((_c1, out1), (_c2, out2)) = run_pe_tagged(
            r1,
            "reads_1.fq",
            r2,
            "reads_2.fq",
            &opts(false, None, Some(2), false),
            false,
        );
        for s in [
            String::from_utf8(out1).unwrap(),
            String::from_utf8(out2).unwrap(),
        ] {
            assert!(s.contains("@a__CT/") && s.contains("@a__GA/"));
            assert!(s.contains("@b__CT/") && s.contains("@b__GA/"));
            assert!(!s.contains("@c") && !s.contains("@d"));
            assert_eq!(s.matches("__CT/").count(), 2); // exactly 2 base pairs × 1 half
            assert_eq!(s.matches("__GA/").count(), 2);
        }
    }

    #[test]
    fn pe_tagged_id_ending_in_reserved_tag_dies() {
        // a read pair whose post-fix_id ID (either mate) already ends with __CT/__GA
        // cannot be split back → fatal (never-silent). Covers the R1-collision and the
        // whitespace-collapse `foo __GA`→`foo___GA` R2-collision.
        let cases: [(&[u8], &[u8]); 2] = [
            (b"@a__CT\nACGT\n+\nIIII\n", b"@a\nACGT\n+\nIIII\n"),
            (b"@a\nACGT\n+\nIIII\n", b"@a __GA\nACGT\n+\nIIII\n"),
        ];
        for (r1, r2) in cases {
            let tmp = TempDir::new().unwrap();
            let inp1 = tmp.path().join("reads_1.fq");
            let inp2 = tmp.path().join("reads_2.fq");
            std::fs::write(&inp1, r1).unwrap();
            std::fs::write(&inp2, r2).unwrap();
            let td = tmp.path().join("t");
            let err = convert_pe_tagged_interleaved(
                &inp1,
                &inp2,
                &td,
                &opts(false, None, None, false),
                false,
            )
            .unwrap_err();
            assert!(format!("{err}").contains("reserved combined-index conversion tag"));
        }
    }
}
