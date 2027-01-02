# error_correct_reads

Corrects substitution errors with the Musket k-mer spectrum corrector (Liu, Schmidt & Maskell 2013). k-mers with multiplicity ≥ `minKmerFrequency` are trusted; omit `minKmerFrequency` to estimate it from the k-mer histogram valley, as Musket's default `-minmulti -1` does (estimate ≥ 3). Default correction (`musket: true`): the full Musket 1.1 corrector at its command-line defaults (canonical both-strand k-mers, `-maxiter 2`, `-maxerr 4`: stage 1 two-sided, stage 2 aggressive one-sided, stage 3 voting). `musket: false` runs Musket stage 1 only (two-sided conservative correction — per iteration, the first untrusted position with exactly one alternative base making both its leftmost and rightmost covering k-mers trusted is substituted; ambiguous positions unchanged), iterated to convergence over a canonical (both-strand) k-mer spectrum as Musket counts it. `countReverseComplement: false` (forward-strand-only spectrum) / `maxIterations` / `maxErrorsPerKmer` override the chosen preset. `musketExact: true` reproduces the musket-1.1 program (full corrector) including its singleton-k-mer drop (cut-off acts as ≥ 2; cut-off 0 trusts everything), 255-base read limit and two code defects. Non-ACGT symbols (N, IUPAC codes, U) are read as A by the k-mer spectrum (Musket 2-bit encoding); a base no correction replaces keeps its upper-cased input symbol; reads are upper-cased as in Musket's reader.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `error_correct_reads` |
| **Method ID** | `SequenceAssembler.ErrorCorrectReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Corrects substitution errors with the Musket k-mer spectrum corrector (Liu, Schmidt & Maskell 2013). k-mers with multiplicity ≥ `minKmerFrequency` are trusted; omit `minKmerFrequency` to estimate it from the k-mer histogram valley, as Musket's default `-minmulti -1` does (estimate ≥ 3). Default correction (`musket: true`): the full Musket 1.1 corrector at its command-line defaults (canonical both-strand k-mers, `-maxiter 2`, `-maxerr 4`: stage 1 two-sided, stage 2 aggressive one-sided, stage 3 voting). `musket: false` runs Musket stage 1 only (two-sided conservative correction — per iteration, the first untrusted position with exactly one alternative base making both its leftmost and rightmost covering k-mers trusted is substituted; ambiguous positions unchanged), iterated to convergence over a canonical (both-strand) k-mer spectrum as Musket counts it. `countReverseComplement: false` (forward-strand-only spectrum) / `maxIterations` / `maxErrorsPerKmer` override the chosen preset. `maxTrim` = Musket `-maxtrim`, `multiKmerSizes` = Musket `-multik`. Omitted `minKmerFrequency` = automatic cut-off; `musketExact` = verbatim musket-1.1 behaviour.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L4462](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L4462)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input reads. |
| `kmerSize` | integer | No | K-mer size used to build the frequency table (>= 1); Musket `-k` default. (default: 21) |
| `minKmerFrequency` | integer | No | Trusted cut-off (>= 1; 0 with `musketExact`), Musket `-minmulti`. Omit to estimate it from the k-mer histogram valley (Musket default `-minmulti -1`, always >= 3). (default: automatic) |
| `musket` | boolean | No | Full Musket 1.1 corrector (both strands, `-maxiter 2`, `-maxerr 4`; the Musket command-line default); `false` = two-sided stage 1 only. (default: true) |
| `countReverseComplement` | boolean | No | Optional: canonical (both-strand) k-mer counting; overrides the preset. |
| `maxIterations` | integer | No | Optional: Musket `-maxiter` (>= 1); overrides the preset. |
| `maxErrorsPerKmer` | integer | No | Optional: Musket `-maxerr` (0 = two-sided stage only); overrides the preset. |
| `maxTrim` | integer | No | Musket `-maxtrim` (≥ 0): a read still not error-free after correction is cut to its longest run of trusted k-mers when at most this many bases are removed (read length then changes). (default: 0 = off) |
| `multiKmerSizes` | integer[] | No | Musket `-multik` k-mer sizes (non-empty, each ≥ 1), applied in the listed order until a k finds the read error-free; replaces `kmerSize`; per-k estimated cut-off (`minKmerFrequency` ignored); trimming uses the first k. |
| `musketExact` | boolean | No | Reproduce musket-1.1 exactly (implies the full Musket corrector): singleton k-mers dropped, reads over 255 bases neither counted nor corrected, the two code defects kept. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `corrected` | array<string> | Corrected reads, upper-cased, in input order (length and count preserved). |

## Errors

| Code | Message |
|------|---------|
| 1004 | k-mer size must be at least 1 |
| 1014 | minKmerFrequency must be at least 1 (0 with musketExact), maxIterations at least 1, maxErrorsPerKmer not negative |
| 1012 | read is null |

## Examples

### Example 1: Fix one error

**Tool Call:**
```json
{
  "tool": "error_correct_reads",
  "arguments": {
    "reads": [
      "ACGTACGT",
      "ACGTACGT",
      "ACGTACGT",
      "ACGTTCGT"
    ],
    "kmerSize": 4,
    "minKmerFrequency": 2
  }
}
```

**Response:**
```json
{
  "corrected": [
    "ACGTACGT",
    "ACGTACGT",
    "ACGTACGT",
    "ACGTACGT"
  ]
}
```

### Example 2: Empty input

**Tool Call:**
```json
{
  "tool": "error_correct_reads",
  "arguments": {
    "reads": [],
    "kmerSize": 4,
    "minKmerFrequency": 2
  }
}
```

**Response:**
```json
{
  "corrected": []
}
```

### Example 3: Reverse-strand reads need canonical k-mers (Musket)

**Tool Call:**
```json
{
  "tool": "error_correct_reads",
  "arguments": {
    "reads": ["GAAGCCTGTAATC", "GAAGCCTGTAATC", "GAAGCCTGTAATC", "GATTACGGGCTTC"],
    "kmerSize": 3,
    "minKmerFrequency": 2,
    "musket": true
  }
}
```

**Response:**
```json
{
  "corrected": ["GAAGCCTGTAATC", "GAAGCCTGTAATC", "GAAGCCTGTAATC", "GATTACAGGCTTC"]
}
```

The first three reads are the reverse complement of `GATTACAGGCTTC`. With canonical counting (the default;
`musket: true` is the default) every genomic 3-mer is trusted and the C→G error at index 6 is fixed. With the explicit opt-out
`countReverseComplement: false` the forward-only spectrum never sees the read's genomic k-mers, and the untrusted
`GAT` at index 0 is changed to `AAT` (`AATTACGGGCTTC`).

### Example 4: Automatic cut-off (omit `minKmerFrequency`)

**Tool Call:**
```json
{
  "tool": "error_correct_reads",
  "arguments": {
    "reads": ["CCAAGTTGTGGAGTCTACCCACGTTTCGG", "AGTTATGGAGTCTACCCA", "CGCCAAGTTATGGAGTCTACA", "AGTTATGGAGTCTACCCACGTGTCGGTTCC", "CCAAGTTATGGAGTCTA", "GTTATGGGGTCTACCCACGTTTCGGT", "GACGCCAAGTTATGGAGTCTACC", "TATGGAGTCTACCCACGT", "CCAAGTTATGGAGTCTACCCACGTTTCGGT", "GGAGTCTACCCACGTTTCGGTTCC", "GCCAAGTTATGGAGTCTACCCA", "GGAGTCTACCCACGTTTCGGT"],
    "kmerSize": 4
  }
}
```

**Response:**
```json
{
  "corrected": ["CCAAGTTGTGGAGTCTACCCACGTTTCGG", "AGTTATGGAGTCTACCCA", "CTCCAAGTTATGGAGTCTACC", "AGTTATGGAGTCTACCCACGTGTCGGTACC", "CCAAGTTATGGAGTCTA", "GTTATGGGGTCTACCCACGTTTCGGT", "GACTCCAAGTTATGGAGTCTACC", "TATGGAGTCTACCCACGT", "CCAAGTTATGGAGTCTACCCACGTTTCGGT", "GGAGTCTACCCACGTTTCGGTACC", "CCCAAGTTATGGAGTCTACCCA", "GGAGTCTACCCACGTTTCGGT"]
}
```

The 4-mer histogram valley gives cut-off 5 (Musket `findWatershed`); read 3 (`CGCCAAGTTATGGAGTCTACA`) becomes `CTCCAAGTTATGGAGTCTACC`, and read 11 (`GCCAAGTTATGGAGTCTACCCA`) becomes `CCCAAGTTATGGAGTCTACCCA`, whereas the fixed cut-off 3 gives `CGCCAAGTTATGGAGTCTACC` for read 3 (oracle `musket_cutoff_oracle.py`).

## Worked Example

Three copies of `ACGTACGT` make its 4-mers trusted (freq >= 2). The fourth read `ACGTTCGT` has one error at index 4; A is the only base making both its leftmost (`CGTT`→`CGTA`) and rightmost (`TCGT`→`ACGT`) covering 4-mers trusted, so it is corrected back to `ACGTACGT`.

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L4462](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L4462)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
