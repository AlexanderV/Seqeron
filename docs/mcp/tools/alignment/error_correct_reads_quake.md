# error_correct_reads_quake

Quality-aware substitution error correction of Quake (Kelley, Schatz & Salzberg 2010, Genome Biology 11:R116; github.com/davek44/Quake). q-mer counts: every k-mer occurrence adds the product over its k bases of max(0.25, 1 - 10^(-Q/10)) (canonical k-mers; occurrences with N or weight <= 1e-4 skipped). Trusted cut-off: the explicit cutoff (Quake -c) or the Quake coverage model (cov_model_qmer.r: error gamma + zeta-copy-number Normal mixture fitted by R-compatible BFGS; cut-off where the error/true likelihood ratio is closest to ratio, default 200). Each read: BWA 3' trim by trimQuality (-t 3), then untrusted k-mers form overlapping components whose error regions are searched best-first by likelihood with the learned quality-dependent nt-to-nt error model; the most likely substitution set making all affected k-mers trusted is applied unless a second trusted set lies within likelihood ratio 0.1 (ambiguous: read trimmed before the region). Reads shorter than minReadLength after correction/trimming are removed (keepUncorrected = Quake -u emits them unchanged, status Removed). Corrected bases get quality Phred 2. Reads ACGTN; qualities must be below Phred 60 (Quake max_qual). perAtCutoffs = Quake --gc (a separate cut-off for each AT count 1..k-1 of the k-mer, cov_model.py model_q_gc_cutoffs, 15000 counts per bin; atCutoffs = the k+1 explicit values of correct -a); integerCounts = Quake --int (count-kmers integer counts without quality weights and the cov_model.r Pareto-error histogram model; not combinable with the per-AT mode). The cut-off sample is a deterministic subsample and the error model one in-order learning pass.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `error_correct_reads_quake` |
| **Method ID** | `SequenceAssembler.ErrorCorrectReadsQuake` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Quake.cs#L683](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Quake.cs#L683)
- Algorithm: [Error_Correction.md](../../../algorithms/Assembly/Error_Correction.md) section 5.3 (Quake)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Input reads (ACGTN, any case). |
| `qualities` | array | Yes | FASTQ quality strings, one per read. |
| `kmerSize` | integer | Yes | k-mer size (>= 3; Quake requires -k explicitly). |
| `phredOffset` | integer | No | ASCII offset of the qualities (33 or 64; any value in [33, 126]). (default: 33) |
| `cutoff` | number | No | Optional explicit trusted cut-off (Quake -c, >= 0). Omit to fit the Quake coverage model. |
| `ratio` | integer | No | Likelihood ratio of the model cut-off (quake.py --ratio). (default: 200) |
| `trimQuality` | integer | No | BWA trim parameter (Quake -t). (default: 3) |
| `minReadLength` | integer | No | Minimum returned read length (Quake -l). (default: 30) |
| `keepUncorrected` | boolean | No | Also return removed reads unchanged (Quake -u). (default: false) |
| `learnErrorModel` | boolean | No | Learn the quality-dependent error model; false = uniform 1/3 (Quake TESTING mode). (default: true) |
| `perAtCutoffs` | boolean | No | Quake `--gc`: fit one cut-off per AT count of the k-mer (cov_model.py model_q_gc_cutoffs, 15000 counts per bin). (default: false) |
| `integerCounts` | boolean | No | Quake `--int`: integer k-mer counts without quality weights and the cov_model.r histogram model; not combinable with the per-AT mode. (default: false) |
| `atCutoffs` | array | No | Explicit per-AT cut-offs, k+1 values indexed by the number of A/T in the k-mer (the `correct -a` file); implies the per-AT mode. |
| `gcModelSampleSize` | integer | No | Counts per AT bin given to the per-AT model (quake.py uses 15000). (default: 15000) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `reads` | array<object> | Output reads in input order: `index`, `sequence` (corrected / trimmed, upper case), `quality` (corrected bases Phred 2), `status` (`Validated`, `Corrected`, `Trimmed`, `CorrectedAndTrimmed`, `Removed`). Removed reads appear only with `keepUncorrected`. |
| `cutoff` | number | Trusted q-mer count cut-off used (explicit or modelled); 0 in the per-AT mode. |
| `atCutoffs` | array | The k+1 cut-offs indexed by AT count in the per-AT (`--gc`) mode, else null. |
| `trustedKmers` | integer | Number of distinct trusted canonical k-mers. |

## Errors

| Code | Message |
|------|---------|
| 1004 | k-mer size must be at least 3; cutoff must be >= 0; minReadLength at least 1 |
| 1014 | reads/qualities length mismatch, invalid base or quality character, quality >= Phred 60, or the coverage model found no reliable true-coverage peak (choose `cutoff`) |

## Examples

### Example 1: Explicit cut-off, no model

**Tool Call:**
```json
{
  "tool": "error_correct_reads_quake",
  "arguments": {
    "reads": ["ATATCACACCCAACCTTCAAATGCCGTGCC", "ATATCACACCCAACCTTCAAATGCCGTGCC", "ATATCACACCCAACCTTCAAATGCCGTGCC", "CAACCTTCAAATGCCGTGCCCTAACGCCCT", "CAACCTTCAAATGCCGTGCCCTAACGCCCT", "CAACCTTCAAATGCCGTGCCCTAACGCCCT", "ATGCCGTGCCCTAACGCCCTAATCCTGCGC", "ATGCCGTGCCCTAACGCCCTAATCCTGCGC", "ATGCCGTGCCCTAACGCCCTAATCCTGCGC", "CTAACGCCCTAATCCTGCGCTAGGGGTTGC", "CTAACGCCCTAATCCTGCGCTAGGGGTTGC", "CTAACGCCCTAATCCTGCGCTAGGGGTTGC", "CAACCTTCAAATGCGGTGCCCTAACGCCCT"],
    "qualities": ["IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII", "IIIIIIIIIIIIII#IIIIIIIIIIIIIII"],
    "kmerSize": 15,
    "cutoff": 2.0
  }
}
```

**Response:**
```json
{
  "reads": [
    {
      "index": 0,
      "sequence": "ATATCACACCCAACCTTCAAATGCCGTGCC",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 1,
      "sequence": "ATATCACACCCAACCTTCAAATGCCGTGCC",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 2,
      "sequence": "ATATCACACCCAACCTTCAAATGCCGTGCC",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 3,
      "sequence": "CAACCTTCAAATGCCGTGCCCTAACGCCCT",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 4,
      "sequence": "CAACCTTCAAATGCCGTGCCCTAACGCCCT",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 5,
      "sequence": "CAACCTTCAAATGCCGTGCCCTAACGCCCT",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 6,
      "sequence": "ATGCCGTGCCCTAACGCCCTAATCCTGCGC",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 7,
      "sequence": "ATGCCGTGCCCTAACGCCCTAATCCTGCGC",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 8,
      "sequence": "ATGCCGTGCCCTAACGCCCTAATCCTGCGC",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 9,
      "sequence": "CTAACGCCCTAATCCTGCGCTAGGGGTTGC",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 10,
      "sequence": "CTAACGCCCTAATCCTGCGCTAGGGGTTGC",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 11,
      "sequence": "CTAACGCCCTAATCCTGCGCTAGGGGTTGC",
      "quality": "IIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
      "status": "Validated"
    },
    {
      "index": 12,
      "sequence": "CAACCTTCAAATGCCGTGCCCTAACGCCCT",
      "quality": "IIIIIIIIIIIIII#IIIIIIIIIIIIIII",
      "status": "Corrected"
    }
  ],
  "cutoff": 2,
  "trustedKmers": 46
}
```

The last read is bases 10-39 of the sequence with one low-quality (`#`) substitution at position 14; the single trusted correction is applied.

