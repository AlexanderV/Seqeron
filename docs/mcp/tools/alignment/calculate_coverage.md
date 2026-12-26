# calculate_coverage

Align each read to the reference and return per-base coverage depth (samtools depth semantics) as an integer array of length reference.Length (one primary alignment per read; both strands by default as Bowtie 2/BWA). placementMode 'end-to-end' (default) or 'local': Bowtie 2 gapped placement (exhaustive affine-gap DP within pigeonhole seed windows; read gaps = deletions, reference gaps = insertions, --rdg 5,3 --rfg 5,3, --mp 6,2, --np 1, --n-ceil 0.15, --gbar 4, --score-min; local mode soft-clips, --ma 2); only aligned (M) columns count, deletion columns only with includeDeletions (samtools depth -J). placementMode 'ungapped' is the explicit opt-out: end-to-end without gaps at the minimum-Hamming position (placed when >= minOverlap bases match). Optionally skip multi-mapped reads, filter by Bowtie 2 mapping quality (`minMapq`, samtools depth -Q) and by base quality (`qualities` + `minBaseQuality`, samtools depth -q).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `calculate_coverage` |
| **Method ID** | `SequenceAssembler.CalculateCoverage` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Align each read to the reference and return per-base coverage depth (samtools depth semantics) as an integer array of length reference.Length (one primary alignment per read; both strands by default as Bowtie 2/BWA). placementMode 'end-to-end' (default) or 'local': Bowtie 2 gapped placement (exhaustive affine-gap DP within pigeonhole seed windows; read gaps = deletions, reference gaps = insertions, --rdg 5,3 --rfg 5,3, --mp 6,2, --np 1, --n-ceil 0.15, --gbar 4, --score-min; local mode soft-clips, --ma 2); only aligned (M) columns count, deletion columns only with includeDeletions (samtools depth -J). placementMode 'ungapped' is the explicit opt-out: end-to-end without gaps at the minimum-Hamming position (placed when >= minOverlap bases match). Optionally skip multi-mapped reads, filter by Bowtie 2 mapping quality (`minMapq`, samtools depth -Q) and by base quality (`qualities` + `minBaseQuality`, samtools depth -q).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3277](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3277)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Reference sequence. |
| `reads` | array<string> | Yes | Reads to map onto reference. |
| `minOverlap` | integer | No | Minimum matching bases required to map a read (≥ 1). With a gapped placementMode 1 imposes nothing beyond the score floor. (default: 20) |
| `includeReverseComplement` | boolean | No | Also align each read's reverse complement (both strands, as Bowtie 2/BWA do by default). Default true; false = forward strand only (Bowtie 2 --norc). (default: true) |
| `excludeMultiMapped` | boolean | No | Skip multi-mapped reads whose best score is reached at more than one locus (Bowtie 2 MAPQ ≤ 1; samtools depth -Q 2). Default false (counted once: at the leftmost locus in the exhaustive model, at a locus drawn like Bowtie 2 in the default model). (default: false) |
| `minMapq` | integer | No | Minimum Bowtie 2 mapping quality (BowtieMapq2, unique.h) of a counted read = samtools depth -Q (MAPQ >= INT). Default 0 = no filter; 2 also drops equal-best multi-mappers (and low-score unique reads with MAPQ 0/1). (default: 0) |
| `qualities` | array<string> | No | Optional per-read FASTQ quality strings (same count and lengths as reads), decoded by the Core QualitySequence; they set the Bowtie 2 mismatch penalty for minMapq and feed minBaseQuality. |
| `minBaseQuality` | integer | No | Minimum Phred base quality of a counted base = samtools depth -q (bases with quality < q are skipped). Default 0 = no filter; requires qualities. (default: 0) |
| `phredOffset` | integer | No | ASCII offset of qualities: 33 (Sanger/Illumina 1.8+, default) or 64; any value in [33, 126]. (default: 33) |
| `placementMode` | string | No | Placement model: 'end-to-end' (default; Bowtie 2 --end-to-end with gaps, --rdg 5,3 --rfg 5,3, heuristic search), 'ungapped' (end-to-end without gaps, minimum-Hamming position), 'local' (Bowtie 2 --local, soft clipping), or the explicit exhaustive models 'exhaustive' / 'exhaustive-local' (best alignment inside the pigeonhole windows, the default before R21b). |
| `readGapOpen` | integer | No | Gapped modes: --rdg constant, read gap (deletion) open penalty (default 5; a gap of n columns costs open + n·extend). |
| `readGapExtend` | integer | No | Gapped modes: --rdg linear term per deleted reference base (default 3). |
| `refGapOpen` | integer | No | Gapped modes: --rfg constant, reference gap (insertion) open penalty (default 5). |
| `refGapExtend` | integer | No | Gapped modes: --rfg linear term per inserted read base (default 3). |
| `maxMismatchPenalty` | integer | No | Gapped modes: --mp maximum mismatch penalty (Phred ≥ 40, default 6). (default: 6) |
| `minMismatchPenalty` | integer | No | Gapped modes: --mp minimum mismatch penalty (Phred 0, default 2). (default: 2) |
| `nPenalty` | integer | No | Gapped modes: --np penalty of a column with an N in the read or the reference (default 1). |
| `gapBarrier` | integer | No | Gapped modes: --gbar, no gap within this many read positions of either read end (default 4, ≥ 1). |
| `matchBonus` | integer | No | Gapped modes: --ma match bonus (local only; default 2; end-to-end always 0 as in Bowtie 2). Omit for the mode default. |
| `scoreMin` | string | No | Gapped modes: --score-min function 'T,constant,coefficient' with T = C/L/S/G (constant, linear, sqrt, ln), e.g. 'L,-0.6,-0.6' (end-to-end default) or 'G,20,8' (local default); omit for the mode default. |
| `includeDeletions` | boolean | No | Gapped modes: count the reference columns of deletions (samtools depth -J). Default false. (default: false) |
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

Response: all zeros (both reads multi-map, Bowtie 2 MAPQ <= 1; `"minMapq": 1` keeps them: `[1,1,2,2,2,1,1,0,0,0]`). With `{ "reference": "ACGGTCAATGCC", "reads": ["TTGACC"], "minOverlap": 6, "qualities": ["I#I#I#"], "minBaseQuality": 6 }` the reverse-strand read's reversed qualities give `[0,0,0,1,0,1,0,1,0,0,0,0]` (pysam `samtools depth -a -q 6`).

### Example 5: Gapped placement (read gap)

The read `ref[10:30] + ref[31:50]` lacks the reference base at index 30:

```json
{ "tool": "calculate_coverage",
  "arguments": { "reference": "GATCGGCTAAGCTTCGGATCCATGCAATTGCCGTAGGCTATCGACGGATTCAGCTAGGCT", "reads": ["GCTTCGGATCCATGCAATTGCGTAGGCTATCGACGGATT"],
                 "minOverlap": 1, "includeReverseComplement": false, "placementMode": "end-to-end" } }
```

Placement CIGAR `20M1D19M` (score −(5+3) = −8, `--rdg 5,3`); depth 1 on [10,30) and [31,50) and 0 at index 30 (`samtools depth` does not count D); with `"includeDeletions": true` (`-J`) index 30 is 1 too. `"placementMode": "local"` soft-clips unalignable read ends (`--ma 2`, `--score-min G,20,8`). The CIGAR/score/second-best/MAPQ and the depth were cross-checked with an independent Python Bowtie 2 DP and pysam `samtools depth` (1000 cases, Evidence ASSEMBLY-COVER-001).

## Worked Example

Read `ACGTA` matches at positions 0 and 4 and is counted once at the leftmost (0, covers [0,5)); read `GTACG` places at position 2 (covers [2,7)). Depths sum per position. With `excludeMultiMapped: true` the multi-mapped `ACGTA` is skipped: `[0,0,1,1,1,1,1,0,0,0]`. All values cross-checked with `samtools depth -a` (Evidence ASSEMBLY-COVER-001).

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3277](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3277)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
