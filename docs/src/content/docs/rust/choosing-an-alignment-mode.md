---
title: "Choosing an alignment mode"
description: "A decision guide for the Bismark Rust aligner: which index and threading mode to use by library type, and whether you are optimising for speed, memory, scratch disk, or byte-identical-to-Perl output."
---

The Rust `bismark` aligner can run several ways. The faithful default reproduces Perl `v0.25.1`
byte-for-byte, apart from the version string; the opt-in **combined index** is usually faster and can be lighter, at the cost of being
*concordance-gated* rather than byte-identical. This page is a short decision guide — the numbers behind
it are on the [Benchmarks](/Bismark/rust/benchmarks/) page, and each flag is described under
[Alignment](/Bismark/usage/alignment/).

All combined modes need a one-time combined index:

```bash
bismark prepare --combined_genome /path/to/genome/
```

and they scale with Bowtie 2 threads (`-p`), not `--multicore` (which is rejected in combined mode).

## Quick guide

Pick your library row, then your priority:

| Library | ⚡ Fastest / least CPU | 🔒 Byte-identical to Perl | 💽 Memory- or disk-constrained |
|---|---|---|---|
| **Directional** | `--combined_index` (one pass, tune `-p`) | standard, 2 instances | combined is already light (+~1.3 GB, no spill) |
| **Non-directional** | `--combined_index_sequential` — fastest **and** leanest RAM | standard, 4 instances | **low RAM + have disk** → sequential · **low disk** → `--combined_index_single_pass`† or `--combined_index_parallel` |
| **PBAT** | `--combined_index` (one pass, tune `-p`) | standard, 2 instances | combined is already light |

† `--combined_index_single_pass` is *not* decision-equivalent — see [Correctness](#correctness--concordance).

:::note[The converted reads do not touch the disk with Bowtie 2 or minimap2]
Bismark converts your reads in silico before aligning them (`--illumina_5base` aligns them
unconverted). On the **standard** per-strand modes (Bowtie 2 and minimap2) and in **every Bowtie 2
`--combined_index` model**, those converted reads are streamed straight into the aligner and are never
written to `--temp_dir`, so they need no scratch space; as files they take roughly the uncompressed size
of your input per converted set. The only scratch a Bowtie 2 combined-index run writes is the sequential
model's small spill (see below). HISAT2 reads them as files. Pass `--no_stream_converted` to get files
everywhere; it is described under [Alignment options](/Bismark/options/alignment/).
:::

## Directional and PBAT

For directional and PBAT libraries the combined index is a clean win: one both-strands pass replaces the
two per-strand instances, so it is faster at every core budget and uses about 28 % less CPU, for a
*fixed* ~1.3 GB memory premium that does not grow with read count.

![Directional alignment: combined versus standard, wall time and peak memory at full-scale paired-end, 8-core budget](../../../assets/combined_modes_dir.png)

If you need output **byte-identical to Perl `v0.25.1`** (apart from the version string), use the standard per-strand index (omit
`--combined_index`).

## Non-directional

Non-directional has the most choices, because the combined index can run its two both-strands passes
three ways. They differ sharply on memory and disk:

![Non-directional alignment modes: wall time and peak memory for standard, combined parallel, single-pass and sequential, full-scale paired-end at a 16-core budget](../../../assets/combined_modes_nondir.png)

- **`--combined_index_sequential` (the non-directional default) — recommended.** Runs the two passes
  one at a time, so it is the **fastest** *and* uses the **least RAM** (~11 GB), and it is
  **byte-identical to the parallel combined run**. Its one cost is a small BGZF-compressed scratch
  spill (see the note below).
- **`--combined_index_single_pass`** — just as fast and light, with **no disk spill**, but **not
  decision-equivalent** (a read-name tag perturbs Bowtie 2's RNG, so ~1 read in 10,000 is placed
  differently). Use it when disk is tight and that tiny non-equivalence is acceptable.
- **`--combined_index_parallel`** — no disk spill, but keeps two combined indexes
  resident (~19 GB) and is the slowest combined mode. Use it when you have neither spare disk nor a reason
  to prefer the others.
- **standard (4 instances)** — the only **byte-identical-to-Perl** non-directional option.

:::note[`--combined_index_sequential` uses a small BGZF-compressed scratch spill]
Sequential spills its first pass to a temporary file in `--temp_dir`, then replays it against the second
pass. The spill is **BGZF-compressed — about 0.09 KB per read pair**, roughly **7× smaller than the raw
SAM**, so even the largest paired-end runs stay modest: on the order of **~95 GB for ~1 billion pairs**.
Any filesystem with that much fast scratch is fine — just point `--temp_dir` at it. If scratch is
genuinely tight, `--combined_index_single_pass` (no spill) and the standard index remain spill-free
alternatives.
:::

## Correctness / concordance

The combined index is **opt-in and never silent**; it trades exact reproduction for speed:

- **Byte-identical to Perl `v0.25.1`** (apart from the version string) → only the **standard** per-strand modes.
- **Concordance-gated** (with Bowtie 2 on directional and PBAT data it raises mapping efficiency by
  about 0.9 percentage points; see [Benchmarks](/Bismark/rust/benchmarks/#combined-index-modes)) →
  `--combined_index` for directional and PBAT
  libraries; for non-directional ones `--combined_index_sequential` (the default) and
  `--combined_index_parallel`, which are byte-identical *to each other*.
- **Not decision-equivalent** (the above, plus a tiny RNG-perturbed reassignment) →
  `--combined_index_single_pass`.

If your pipeline requires bit-for-bit reproduction of Perl Bismark output, stay on the standard index.
For everything else, the combined index is the faster choice.

## Illumina 5-Base libraries

5-Base reads align to the unconverted genome, so none of the modes above apply. Since 3.5.0 they
align with bwa-mem3 only: it covers methylated CpG islands, at the cost of a 23 GB index and
about 28 GiB of memory. The minimap2 and Bowtie 2 engines of 3.3.0 and 3.4.0 needed less but
under-covered those regions. See
[Engines before 3.5.0](/Bismark/rust/illumina-5-base/#engines-before-350).

## TAPS libraries

TAPS reads also align to the unconverted genome. `--taps` runs the same calling path with bwa-mem3 in
its TAPS mode, the only engine for TAPS, with the same index and memory cost. See the
[TAPS guide](/Bismark/rust/taps/).
