# find_protein_domains_hmm

SH3, PDZ and WD40 domains by Pfam profile HMMs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_protein_domains_hmm` |
| **Method ID** | `ProteinMotifFinder.FindDomainHitsByHmm` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Searches one protein with the three Pfam profiles bundled in the library: SH3 (PF00018), PDZ (PF00595) and WD40
(PF00400). The result is that of HMMER 3.4 `hmmsearch --cut_ga`: every domain above the curated gathering (GA) cutoffs of
its family, with its envelope, bit score and independent E-value. On 69 test sequences all 135 domains, scores and E-values
agree with the program.

Use it instead of [find_protein_domains](find_protein_domains.md) for these families: SH3 and PDZ have no PROSITE pattern, and
the WD40 pattern misses most repeats. For any other family pass its profile to [hmmsearch](hmmsearch.md).

`minBitScore` replaces the GA cutoffs by one bit score for the protein and its domains (`-T`, `--domT`). The speed filters of
`hmmsearch` stay on, so very weak hits are not reported however low it is. `databaseSize` only scales the E-values.

## Core Documentation Reference

- Source: [ProteinMotifFinder.cs#L1707](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs#L1707)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteinSequence` | string | Yes | Protein sequence (min length 1) |
| `minBitScore` | number | No | Lowest bit score of the protein and of each domain. Default: the GA cutoffs of each family |
| `databaseSize` | number | No | Number of sequences searched, Z ≥ 0 (default 1) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | Domains, families in the order SH3, PDZ, WD40, then by position: `{ name, accession, start, end, score, eValue, description }`. `start`/`end` is the envelope, 0-based inclusive; `score` in bits; `eValue` the HMMER i-Evalue |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | `databaseSize` must not be negative |
| 1003 | `minBitScore` must be a number (NaN is rejected) |

## Examples

### Example 1: SH3 domain of SRC

**User Prompt:**
> Which domain is this?

**Expected Tool Call:**
```json
{
  "tool": "find_protein_domains_hmm",
  "arguments": { "proteinSequence": "TFVALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPSNYVAP" }
}
```

**Response:**
```json
{
  "items": [
    {
      "name": "SH3",
      "accession": "PF00018",
      "start": 2,
      "end": 49,
      "score": 68.5407008761854,
      "eValue": 1.4528527606917095e-23,
      "description": "SH3 domain"
    }
  ]
}
```
`hmmsearch` prints 68.5 bits, 1.5e-23 and envelope 3-50 (1-based).

### Example 2: No domain

**User Prompt:**
> Domains in a poly-alanine peptide?

**Expected Tool Call:**
```json
{
  "tool": "find_protein_domains_hmm",
  "arguments": { "proteinSequence": "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA" }
}
```

**Response:**
```json
{ "items": [] }
```

## Performance

- **Time Complexity:** O(n · M) per profile of length M; most sequences without a domain stop at the first filter.
- **Space Complexity:** O(n · M).

## See Also

- [hmmsearch](hmmsearch.md) — any HMMER3 profile, many targets, all options
- [find_protein_domains](find_protein_domains.md) — zinc finger, WD, kinase and P-loop by PROSITE pattern
