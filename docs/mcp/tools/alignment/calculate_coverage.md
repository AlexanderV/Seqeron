# calculate_coverage

Align each read to the reference and return per-base coverage depth (samtools depth semantics) as an integer array of length reference.Length (one primary alignment per read, its tie-breaking random seed using the 0-based read index as the name, as bowtie2 does for unnamed reads; both strands by default as Bowtie 2/BWA). placementMode 'end-to-end' (default) or 'local': Bowtie 2 gapped placement with Bowtie 2's own heuristic search (exact / 1-mismatch hits, -L 22 -i S,1,1.15 seeds, -D 15 -R 2 extension, deterministic per-read random stream; equal to real bowtie2 2.5.2 on every compared axis; the default since R21b, so a read the real tool leaves unaligned adds no depth and tied loci are drawn as bowtie2 draws them); placementMode 'exhaustive' / 'exhaustive-local' = the exhaustive affine-gap DP within pigeonhole seed windows that was the default before R21b (aligns reads real bowtie2 leaves unaligned; ties at the leftmost locus). Gapped model: read gaps = deletions, reference gaps = insertions, --rdg 5,3 --rfg 5,3, --mp 6,2, --np 1, --n-ceil 0.15, --gbar 4, --score-min; local mode soft-clips, --ma 2); only aligned (M) columns count, deletion columns only with includeDeletions (samtools depth -J). placementMode 'ungapped' is the explicit opt-out: end-to-end without gaps at the minimum-Hamming position (placed when >= minOverlap bases match). Optionally skip multi-mapped reads, filter by Bowtie 2 mapping quality (`minMapq`, samtools depth -Q) and by base quality (`qualities` + `minBaseQuality`, samtools depth -q).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `calculate_coverage` |
| **Method ID** | `SequenceAssembler.CalculateCoverage` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Align each read to the reference and return per-base coverage depth (samtools depth semantics) as an integer array of length reference.Length (one primary alignment per read, its tie-breaking random seed using the 0-based read index as the name, as bowtie2 does for unnamed reads; both strands by default as Bowtie 2/BWA). placementMode 'end-to-end' (default) or 'local': Bowtie 2 gapped placement with Bowtie 2's own heuristic search (exact / 1-mismatch hits, -L 22 -i S,1,1.15 seeds, -D 15 -R 2 extension, deterministic per-read random stream; equal to real bowtie2 2.5.2 on every compared axis; the default since R21b, so a read the real tool leaves unaligned adds no depth and tied loci are drawn as bowtie2 draws them); placementMode 'exhaustive' / 'exhaustive-local' = the exhaustive affine-gap DP within pigeonhole seed windows that was the default before R21b (aligns reads real bowtie2 leaves unaligned; ties at the leftmost locus). Gapped model: read gaps = deletions, reference gaps = insertions, --rdg 5,3 --rfg 5,3, --mp 6,2, --np 1, --n-ceil 0.15, --gbar 4, --score-min; local mode soft-clips, --ma 2); only aligned (M) columns count, deletion columns only with includeDeletions (samtools depth -J). placementMode 'ungapped' is the explicit opt-out: end-to-end without gaps at the minimum-Hamming position (placed when >= minOverlap bases match). Optionally skip multi-mapped reads, filter by Bowtie 2 mapping quality (`minMapq`, samtools depth -Q) and by base quality (`qualities` + `minBaseQuality`, samtools depth -q).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3284](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3284)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Reference sequence. |
| `reads` | array<string> | Yes | Reads to map onto reference. |
| `minOverlap` | integer | No | Minimum matching bases required to map a read, >= 1. (default: 20) |
| `includeReverseComplement` | boolean | No | Also align each read's reverse complement (both strands, as Bowtie 2/BWA do by default; `false` = forward strand only, Bowtie 2 `--norc`). (default: true) |
| `excludeMultiMapped` | boolean | No | Skip reads whose best score is reached at more than one locus (equal best/second best = Bowtie 2 MAPQ <= 1; the tie part of `samtools depth -Q 2`). (default: false) |
| `minMapq` | integer | No | Minimum Bowtie 2 mapping quality (`BowtieMapq2`, `unique.h`; best/second-best scores of the placement model, `--mp 6,2`, constant Q40 without `qualities`) of a counted read = `samtools depth -Q`; 0 = no filter; 2 also drops low-score unique reads (MAPQ 0/1). (default: 0) |
| `qualities` | array<string> | No | Per-read FASTQ quality strings (same count/lengths as `reads`), decoded by the Core `QualitySequence`; set the mismatch penalty for `minMapq` and feed `minBaseQuality`. |
| `minBaseQuality` | integer | No | Minimum Phred base quality of a counted base = `samtools depth -q` (bases with quality < q skipped; reverse-strand reads use the reversed quality string); 0 = no filter; requires `qualities`. (default: 0) |
| `phredOffset` | integer | No | ASCII offset of `qualities`: 33 (default) or 64; any value in [33, 126]. (default: 33) |
| `placementMode` | string | No | `end-to-end` (default; Bowtie 2 `--end-to-end` with read/reference gaps, `--rdg 5,3 --rfg 5,3`, Bowtie 2 heuristic search since R21b), `ungapped` (explicit opt-out: end-to-end without gaps at the min-Hamming position), `local` (Bowtie 2 `--local`, soft clipping) or the explicit exhaustive models `exhaustive` / `exhaustive-local` (the default before R21b). |
| `readGapOpen`, `readGapExtend` | integer | No | Gapped modes: `--rdg 5,3`; a read gap (deletion, CIGAR D) of n columns costs open + n·extend. (default: 5, 3) |
| `refGapOpen`, `refGapExtend` | integer | No | Gapped modes: `--rfg 5,3`; a reference gap (insertion, CIGAR I) of n columns costs open + n·extend. (default: 5, 3) |
| `maxMismatchPenalty`, `minMismatchPenalty` | integer | No | Gapped modes: `--mp 6,2`; mismatch penalty 2 + ⌊4·min(Q,40)/40⌋ (constant Q40 without `qualities`). (default: 6, 2) |
| `nPenalty` | integer | No | Gapped modes: `--np`; a column with an N in the read or reference. N columns are capped at ⌊0.15·L⌋ (`--n-ceil`). (default: 1) |
| `gapBarrier` | integer | No | Gapped modes: `--gbar`, no gap within this many read positions of either read end (≥ 1). (default: 4) |
| `matchBonus` | integer | No | Gapped modes: `--ma`, local only (default 2); end-to-end is always 0 as in Bowtie 2. |
| `scoreMin` | string | No | Gapped modes: `--score-min` function `T,constant,coefficient` (T = C/L/S/G), valid iff score ≥ (long)f(L); default `L,-0.6,-0.6` end-to-end, `G,20,8` local. |
| `includeDeletions` | boolean | No | Gapped modes: count deletion columns (`samtools depth -J`; each takes the quality of the following read base under `-q`). (default: false) |
| `nCeilFraction` | number | No | Gapped modes: --n-ceil fraction, a read is dropped when its N count exceeds this fraction of its length (default 0.15 = Bowtie 2 --n-ceil L,0,0.15; >= 0). Omit for the default. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `coverage` | array<integer> | Per-base coverage depth; coverage[i] is the number of placed reads spanning reference position i. |

## Examples

### Example 1: Two reads

**Tool Call:**
```json
{
  "tool": "calculate_coverage",
  "arguments": {
    "reference": "ACGTACGTAC",
    "reads": [
      "ACGTA",
      "GTACG"
    ],
    "minOverlap": 5
  }
}
```

**Response:**
```json
{
  "coverage": [
    1,
    1,
    2,
    2,
    2,
    1,
    1,
    0,
    0,
    0
  ]
}
```

### Example 2: No reads

**Tool Call:**
```json
{
  "tool": "calculate_coverage",
  "arguments": {
    "reference": "ACGTACGTAC",
    "reads": [],
    "minOverlap": 5
  }
}
```

**Response:**
```json
{
  "coverage": [
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0
  ]
}
```

### Example 3: Reverse-strand read

`TTGACC` is the reverse complement of `GGTCAA` at [2,8).

```json
{ "tool": "calculate_coverage",
  "arguments": { "reference": "ACGGTCAATGCC", "reads": ["TTGACC"], "minOverlap": 6 } }
```

Response: `{ "coverage": [0,0,1,1,1,1,1,1,0,0,0,0] }` (both strands by default; with `"includeReverseComplement": false` the forward strand only gives all zeros).

## Errors

| Condition | Error |
|-----------|-------|
| `minOverlap` < 1, `minMapq` < 0, `minBaseQuality` < 0, `phredOffset` outside [33, 126] | ArgumentOutOfRangeException |
| `minBaseQuality` > 0 without `qualities`; `qualities` count/length mismatch or invalid character; unknown `placementMode`, malformed `scoreMin`, penalties outside their ranges | ArgumentException |

### Example 4: Mapping-quality and base-quality filters

```json
{ "tool": "calculate_coverage",
  "arguments": { "reference": "ACGTACGTAC", "reads": ["ACGTA", "GTACG"], "minOverlap": 5, "minMapq": 2 } }
```

Response: all zeros (both reads multi-map, Bowtie 2 MAPQ <= 1; `"minMapq": 1` keeps them, each at one locus: with `"placementMode": "exhaustive"` the leftmost one, `[1,1,2,2,2,1,1,0,0,0]`; the default Bowtie 2 model draws the locus). With `{ "reference": "ACGGTCAATGCC", "reads": ["TTGACC"], "minOverlap": 6, "qualities": ["I#I#I#"], "minBaseQuality": 6 }` the reverse-strand read's reversed qualities give `[0,0,0,1,0,1,0,1,0,0,0,0]` (pysam `samtools depth -a -q 6`).

### Example 5: Gapped placement (read gap)

The 90-base read `ref[10:55] + ref[56:101]` (R21b: Bowtie 2's seeds need 22 bases on one side of a gap, so the older 39-base form `ref[10:30] + ref[31:50]` is left unaligned by the default exactly as by the real tool and needs `"placementMode": "exhaustive"`) lacks the reference base at index 55 of this random 140-base reference (real bowtie2 2.5.2: POS 11, `45M1D45M`, AS -8):

```json
{ "tool": "calculate_coverage",
  "arguments": { "reference": "CAGTAGCTAACAGACATGGCAAGAGTCAGCGAAGAGTCTATGGCTCCGGACTAATGGTACTGAGTTCTGATTCTGGACTGTTAAATACTACCTTTCTTTTCCGCTTAAAGCGATTCCCCACGATGAGTATGGTTAATTCT", "reads": ["CAGACATGGCAAGAGTCAGCGAAGAGTCTATGGCTCCGGACTAATGTACTGAGTTCTGATTCTGGACTGTTAAATACTACCTTTCTTTTC"],
                 "minOverlap": 1, "includeReverseComplement": false, "placementMode": "end-to-end" } }
```

Placement CIGAR `45M1D45M` (score −(5+3) = −8, `--rdg 5,3`); depth 1 on [10,55) and [56,101) and 0 at index 55 (`samtools depth` does not count D); with `"includeDeletions": true` (`-J`) index 55 is 1 too. `"placementMode": "local"` soft-clips unalignable read ends (`--ma 2`, `--score-min G,20,8`). The CIGAR/score/second-best/MAPQ and the depth were cross-checked with an independent Python Bowtie 2 DP and pysam `samtools depth` (1000 cases, Evidence ASSEMBLY-COVER-001).

## Worked Example

Read `ACGTA` matches at positions 0 and 4 (and as its reverse complement `TACGT` at 3) and is counted once: at the leftmost locus (0, covers [0,5)) with `"placementMode": "exhaustive"`, at a locus drawn from the read's random stream by the default Bowtie 2 model; read `GTACG` places at position 2 (covers [2,7)) in the exhaustive model. Depths sum per position. With `excludeMultiMapped: true` the multi-mapped `ACGTA` is skipped: `[0,0,1,1,1,1,1,0,0,0]` (forward strand only, either model). All values cross-checked with `samtools depth -a` (Evidence ASSEMBLY-COVER-001).

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3284](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3284)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
