# annotate_repeats_with_library

Annotate interspersed repeats in a DNA sequence against a locally downloaded repeat-consensus library (Dfam / RepeatMasker format).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `annotate_repeats_with_library` |
| **Method ID** | `RepeatLibraryAnnotator.AnnotateRepeats` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Delegates to `RepeatLibrary.Load` (parser) and `RepeatLibraryAnnotator.AnnotateRepeats` (annotation). The wrapper only
validates the arguments: `dnaSequence` non-empty, `libraryPath` non-empty and the file must exist
(`ArgumentException`).

- **Library**: the caller supplies the path of a file on the server's disk — `Dfam-RepeatMasker.lib` (FASTA-like, headers
  `>name#Class/Family @species [S:stages]`, ~16 MB gzip) or a Dfam EMBL file (`Dfam-curated_only-1.embl`,
  `Dfam-1.embl`; `ID/NM/AC/KW/OS/SQ`), plain or gzip (detected by magic bytes). Dfam is CC0 1.0 but too large to ship, so
  **nothing is bundled or downloaded**: fetch the file from https://www.dfam.org/releases/current/families/ yourself.
- **Search**: every consensus is searched on both strands. Exact k-mer seeds (default 11) shared with the query are
  clustered by diagonal; a cluster needs ≥ `minSeedHits` seeds covering ≥ `minScore / match` consensus bases, then the
  region is aligned with the canonical affine-gap Smith-Waterman-Gotoh (`SequenceAligner.LocalAlignAffine`; a gap of
  length k scores `gapOpen + k·gapExtend`). Alignments scoring ≥ `minScore` are hits.
- **Overlaps** between consensuses are resolved as cross_match `-masklevel` (default 80): a hit is reported when at
  least `(100 − maskLevel)`% of it lies outside higher-scoring hits; candidates already covered by a retained hit that
  scores ≥ 1.5 × their ungapped lower bound are not aligned again (speed; may name a sibling subfamily — class/family
  label unaffected in the benchmark).
- **Defaults** (RepeatMasker "general search" recipe, 4.x): match 9, mismatch −12 (average of the 20p43g matrix),
  gapOpen −25 (= gap_init −30 with extension −5), `minScore` 225 (`-cutoff`). RepeatMasker's GC-dependent
  transition/transversion matrices, CpG adjustment, simple-repeat/low-complexity masking and fragment joining are **not**
  reproduced; this is an analogue, not RepeatMasker (see the Evidence file for measured recall/precision).

## Core Documentation Reference

- Algorithm: [Repeat_Library_Annotation.md](../../../algorithms/Annotation/Repeat_Library_Annotation.md)
- Source: [RepeatLibraryAnnotator.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/RepeatLibraryAnnotator.cs), [RepeatLibrary.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/RepeatLibrary.cs)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `dnaSequence` | string | Yes | — | DNA sequence (case-insensitive; non-ACGT never seeds) |
| `libraryPath` | string | Yes | — | Path of the library file (must exist) |
| `minScore` | integer | No | 225 | Minimum Smith-Waterman-Gotoh score (≥ 1) |
| `match` | integer | No | 9 | Match score (> 0) |
| `mismatch` | integer | No | −12 | Mismatch score |
| `gapOpen` | integer | No | −25 | Gap-open score |
| `gapExtend` | integer | No | −5 | Gap-extend score |
| `seedLength` | integer | No | 11 | Seed k-mer length (4–12) |
| `minSeedHits` | integer | No | 2 | Seeds per candidate region (≥ 1) |
| `maskLevel` | integer | No | 80 | cross_match `-masklevel` (0–101) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `libraryFamilies` | integer | Consensuses read from the library |
| `hits[].name` | string | Library family name |
| `hits[].repeatClass` / `family` / `label` | string | Class (SINE, LINE, LTR, DNA, …), sub-class or null, `Class/Family` |
| `hits[].accession` | string / null | Dfam accession (EMBL input only) |
| `hits[].start` / `end` | integer | 0-based start (inclusive), end (exclusive) in the query |
| `hits[].strand` | string | `+` or `-` (RepeatMasker "C") |
| `hits[].score` | integer | Smith-Waterman-Gotoh score |
| `hits[].percentIdentity` | number | 100 · identical columns / alignment columns |
| `hits[].libraryStart` / `libraryEnd` / `libraryLength` | integer | Aligned part of the consensus as written (0-based, end exclusive) and its length |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | libraryPath cannot be null or empty |
| 1001 | Repeat library file not found: '…' |
| – | Unrecognised library format / record without sequence (`FormatException`) |
| – | minScore < 1, seedLength outside 4–12, minSeedHits < 1, maskLevel outside 0–101 (`ArgumentOutOfRangeException`) |

## Examples

### Example 1: reverse-strand copy of an Alu consensus

Library `lib.fa` with `>AluDemo#SINE/Alu @Homo_sapiens` (150 bp) and a query holding the reverse complement of that
consensus at 300..450 → one hit `{ name: AluDemo, label: SINE/Alu, start: 300, end: 450, strand: "-", score: 1350,
percentIdentity: 100, libraryStart: 0, libraryEnd: 150 }`.

## Performance

- **Seeding:** O(total library length) k-mer look-ups (≈ 5 s for the 51 Mbp Dfam-RepeatMasker.lib on both strands).
- **Alignment:** O(window²) per candidate region (windows ≈ copy length + 200). Measured: 100 kb of an Alu/L1-rich
  human region against the full Dfam-RepeatMasker.lib (26,292 consensuses) ≈ 25 s with the default pruning, ≈ 150 s without.
- **Memory:** O(window²) per alignment (capped by `MaxAlignmentCells`; longer candidates are aligned in slices).

## See Also

- [classify_repeat](classify_repeat.md) - classify one repeat sequence against a supplied library
- [find_repetitive_elements](find_repetitive_elements.md) - tandem and inverted repeats
