# quality_trim_reads

Trim low-quality read ends with the BWA/cutadapt running-sum algorithm (cutadapt quality_trim_index), with optional separate 5'/3' cutoffs and Phred+33/Phred+64 decoding (auto-detected when `phredOffset` is omitted), cutadapt `--nextseq-trim` and `--poly-a`, returning the trimmed qualities too, dropping reads shorter than minLength after trimming. `bwaMinLength = 35` adds BWA's `BWA_MIN_RDLEN` floor (`bwa_trim_read` never examines the first 35 bases, so a read keeps at least min(35, length) bases at its 3' end).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `quality_trim_reads` |
| **Method ID** | `SequenceAssembler.QualityTrimReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Trim low-quality read ends with the BWA/cutadapt running-sum algorithm (cutadapt quality_trim_index), with optional separate 5'/3' cutoffs and Phred+33/Phred+64 decoding (auto-detected when `phredOffset` is omitted), cutadapt `--nextseq-trim` and `--poly-a`, returning the trimmed qualities too, dropping reads shorter than minLength after trimming.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3857](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3857)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<object> | Yes | Reads, each an object with sequence and a quality string of equal length (Phred+phredOffset ASCII). |
| `minQuality` | integer | No | Quality cutoff subtracted from each Phred score at the 3' end (values < 1 disable trimming; default 0 = off, as cutadapt `-q`, `cli.py` `default=None`; the 5' end uses `cutoffFront`). (default: 0) |
| `minLength` | integer | No | Minimum length after trimming for a read to be kept (cutadapt `-m`, default none). (default: 0) |
| `cutoffFront` | integer | No | Optional 5' cutoff (cutadapt `-q 5',3'`); default 0 = 5' end untrimmed (< 1 leaves the 5' end untrimmed). Set `cutoffFront: minQuality` for `-q C,C`. |
| `cutoffBack` | integer | No | Optional 3' cutoff overriding minQuality for the 3' end (< 1 leaves the 3' end untrimmed). Default = `minQuality`; with `cutoffFront` omitted this is cutadapt `-q 0,C` = single `-q C` / BWA `aln -q C` (3' only). |
| `phredOffset` | integer | No | ASCII offset of the quality encoding: 33 (Sanger/Illumina 1.8+) or 64 (Illumina 1.3-1.7), as cutadapt `--quality-base`. Omitted = auto-detected over all reads with the IO canonical `QualityScoreAnalyzer.DetectEncoding` (Cock et al. 2010; ASCII 64-74-only input is ambiguous and is rejected in Strict mode: pass the offset). |
| `bwaMinLength` | integer | No | BWA `BWA_MIN_RDLEN` floor of the 3' scan: 0 = none (cutadapt, default), 35 = BWA `bwa_trim_read` (never trims below min(35, length) bases). (default: 0) |
| `nextSeqCutoff` | integer | No | cutadapt `--nextseq-trim`: NextSeq two-colour 3' trim, G bases count as quality cutoff-1; applied before the quality trim. Default: off. |
| `polyA` | boolean | No | cutadapt `--poly-a`: trim a poly-A tail (>= 3 bases, error rate <= 0.2), applied after the quality trim. (default: false) |
| `polyTHead` | boolean | No | Trim a poly-T head (`poly_a_trim_index` revcomp, read-2 variant of `--poly-a`). (default: false) |
| `method` | string | No | `cutadapt` (default) or `seqtk_trimfq` = `seqtk trimfq`: the maximum-scoring segment of the running sum `s += trimfqErrorRate - 10^(-Q/10)` (Q floored at 3); a segment shorter than `trimfqMinLength` is replaced by the window of that length with the largest quality sum (the first `trimfqMinLength` bases when the segment is empty); a read not longer than `trimfqMinLength` is kept. In this mode only `reads`, `phredOffset` and the options below apply, and reads are never dropped (seqtk writes empty reads). Verified against seqtk 1.4: 45 option sets x 100 reads, 0 differences. (default: cutadapt) |
| `trimfqErrorRate` | number | No | `seqtk trimfq -q`. (default: 0.05) |
| `trimfqMinLength` | integer | No | `seqtk trimfq -l`. (default: 30) |
| `trimLeft` | integer | No | `seqtk trimfq -b`; non-zero `trimLeft` / `trimRight` / `retainLength` switches the quality rule off. (default: 0) |
| `trimRight` | integer | No | `seqtk trimfq -e`. (default: 0) |
| `retainLength` | integer | No | `seqtk trimfq -L`: at most this many bases from the 5' end after `trimLeft`. (default: 0) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `trimmed` | array<string> | Surviving trimmed sequences, in input order. |
| `qualities` | array<string> | The surviving reads' quality strings, cut identically to `trimmed`. |
| `phredOffset` | integer | The offset used (the explicit one, or the detected 33/64). |

## Errors

| Code | Message |
|------|---------|
| 1011 | sequence and quality must be the same length |
| 1012 | read is null |
| 1013 | quality character outside [phredOffset, '~'] or phredOffset outside [33, 126] |

## Examples

### Example 1: High quality kept

**Tool Call:**
```json
{
  "tool": "quality_trim_reads",
  "arguments": {
    "reads": [
      {
        "sequence": "ACGTACGTAC",
        "quality": "IIIIIIIIII"
      }
    ],
    "minQuality": 20,
    "minLength": 5,
    "phredOffset": 33
  }
}
```

**Response:**
```json
{
  "trimmed": [
    "ACGTACGTAC"
  ],
  "qualities": [
    "IIIIIIIIII"
  ],
  "phredOffset": 33
}
```

### Example 2: Low quality dropped

**Tool Call:**
```json
{
  "tool": "quality_trim_reads",
  "arguments": {
    "reads": [
      {
        "sequence": "ACGTACGTAC",
        "quality": "!!!!!!!!!!"
      }
    ],
    "minQuality": 20,
    "minLength": 5
  }
}
```

**Response:**
```json
{
  "trimmed": [],
  "qualities": [],
  "phredOffset": 33
}
```

### Example 3: cutadapt worked example in Phred+64

**Tool Call:**
```json
{
  "tool": "quality_trim_reads",
  "arguments": {
    "reads": [
      {
        "sequence": "ACGTACGTAC",
        "quality": "jhZ[GFJCAB"
      }
    ],
    "minQuality": 10,
    "minLength": 1,
    "phredOffset": 64
  }
}
```

**Response:**
```json
{
  "trimmed": [
    "ACGT"
  ],
  "qualities": [
    "jhZ["
  ],
  "phredOffset": 64
}
```

## Worked Example

Phred+33 `I` = 40 (>= cutoff 20) so the read is kept whole; `!` = 0 (< cutoff) so the read is fully trimmed and dropped for being under minLength.

Cutadapt documentation example: qualities 42,40,26,27,8,7,11,4,2,3 (Phred+64 `jhZ[GFJCAB`), cutoff 10. 3' pass accumulates cutoff − q from the end: 7, 15, 21, 20, 23, 25, then 25 − 17 = 8 and 8 − 16 < 0 stops the scan; the last strict maximum (25) is at index 4, so the read keeps bases [0, 4) = `ACGT` (cutadapt 5.2 `quality_trim_index` returns (0, 4)).

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3857](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3857)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
