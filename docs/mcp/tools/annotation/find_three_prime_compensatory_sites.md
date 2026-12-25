# find_three_prime_compensatory_sites

Find 3'-compensatory miRNA target sites (Friedman et al. 2009 Table 1): 7mer/8mer with one G:U wobble or mismatch opposite miRNA nt 2-7 and a 3'-pairing score >= 6.0 / 7.0; optional conservation filter (branch length) from a multi-species alignment and a tree.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_three_prime_compensatory_sites` |
| **Method ID** | `MiRnaAnalyzer.FindThreePrimeCompensatorySites` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds 3′-compensatory sites (Friedman et al. 2009, Genome Res 19:92, Table 1; Bartel 2009): a 7mer-m8, 7mer-A1 or 8mer seed match that carries exactly **one** imperfection — a G:U wobble or a single-nucleotide mismatch — opposite miRNA nt 2–7, compensated by 3′ pairing (Grimson et al. 2007 3′-pairing score, in the register of the equivalent canonical site) of at least `minScoreGu` (6.0) / `minScoreMismatch` (7.0). Bulged sites are not emitted. `start`/`end` (0-based, inclusive) are those of the canonical site of the same shape; `seedMatchLength` = Watson–Crick pairs in nt 2–8; `score` is 0 (no TargetScan coefficients). `find_mirna_target_sites` never returns these sites and `find_centered_sites` excludes them.

**Conservation filter (optional).** Friedman's Table 1 also requires a branch length ≥ 1.0. Give `alignedUtrs` (species → aligned 3′UTR, `-` gaps; the `referenceSpecies` row with gaps removed must equal `mRnaSequence`) and exactly one of `newick` / `targetScanBin`. A site is kept when the branch-length score ([compute_branch_length_score](compute_branch_length_score.md)) of the species whose aligned letters spell exactly the site is ≥ `minBranchLength`; `branchLengthScores` lists the score of every returned site. The wording of the Table 1 legend attaches the criterion to the G:U list; it is applied here to every returned site. **The default 1.0 is defined for Friedman's own tree** (UCSC 28-genome vertebrate alignments, DNAML branch lengths; 22 non-fish genomes in the 3′UTR analysis), which is not bundled. The bundled TargetScan trees (`targetScanBin`, 84 species) have a different scale, so `minBranchLength` must be chosen for the tree you give. TargetScan's 14-nt masking is not applied.

## Core Documentation Reference

- Source: [MiRnaAnalyzer.GrimsonContext.cs#L303](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.GrimsonContext.cs#L303)
- Conservation source: `MiRnaAnalyzer.CreateAlignedSiteBranchLengthScorer` (`MiRnaAnalyzer.TargetScanConservation.cs`)
- Algorithm: [Target_Site_Prediction.md](../../../algorithms/MiRNA/Target_Site_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `mRnaSequence` | string | Yes | mRNA / 3′UTR nucleotide sequence (T→U applied internally) |
| `miRna` | object | Yes | Query miRNA (`name`, `sequence`, `seedSequence`, `seedStart`, `seedEnd`; >= 8 nt) |
| `minScoreGu` | number | No (default 6.0) | Minimum 3′-pairing score of a G:U wobble site (>= 0) |
| `minScoreMismatch` | number | No (default 7.0) | Minimum 3′-pairing score of a mismatch site (>= 0) |
| `alignedUtrs` | object | No | Species → aligned 3′UTR; enables the conservation filter |
| `referenceSpecies` | string | No (default `9606`) | Species of `mRnaSequence`; must be a tree leaf |
| `newick` | string | with `alignedUtrs`* | Newick tree (multi-line accepted); exclusive with `targetScanBin` |
| `targetScanBin` | integer | with `alignedUtrs`* | Bundled TargetScan 7.0 bin tree 1–10; exclusive with `newick` |
| `minBranchLength` | number | No (default 1.0) | Minimum branch-length score of a kept site (>= 0); only with `alignedUtrs` |

\* exactly one of `newick` / `targetScanBin` when `alignedUtrs` is given; neither without it.

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sites[].start / end` | integer | 0-based inclusive span of the canonical-shape site |
| `sites[].type` | string | `ThreePrimeCompensatory` |
| `sites[].seedMatchLength` | integer | Watson–Crick pairs in nt 2–8 (5 or 6) |
| `sites[].score` | number | 0 |
| `sites[].targetSequence / alignment / freeEnergy` |  | Duplex fields as in find_mirna_target_sites |
| `branchLengthScores[]` | number or null | Branch-length score per returned site; null without `alignedUtrs` |

## Errors

| Code | Message |
|------|---------|
| 1001 | mRNA sequence cannot be null or empty |
| 1001 | miRNA cannot be null or empty |
| 1001 | minScoreGu / minScoreMismatch / minBranchLength must be a finite value >= 0 |
| 1001 | Provide exactly one of newick or targetScanBin (with alignedUtrs); the tree arguments need alignedUtrs |
| 1001 | The referenceSpecies row (gaps removed) differs from mRnaSequence / is not a tree leaf |

## Examples

### Example 1: let-7a, G:U wobble at nt 2 with extensive 3′ pairing

The reverse complement of let-7a nt 1–22 with the partner of nt 2 changed from C to U (wobble), 20 A on each side, gives one 8mer-shaped site, start 34, end 41.

**Request:**
```json
{"mRnaSequence": "AAAAAAAAAAAAAAAAAAAAAACUAUACAACCUACUACCUUAAAAAAAAAAAAAAAAAAAAA", "miRna": {"name": "let-7a", "sequence": "UGAGGUAGUAGGUUGUAUAGUU", "seedSequence": "GAGGUAG", "seedStart": 1, "seedEnd": 7}}
```

**Response (abridged):**
```json
{"sites": [{"start": 34, "end": 41, "type": "ThreePrimeCompensatory", "seedMatchLength": 6, "score": 0}], "branchLengthScores": null}
```

## Performance

- **Time Complexity:** O(n·m) for mRNA length n (plus O(species × site length) per site with the conservation filter)
- **Space Complexity:** O(n) for the alignment column map

## See Also

- [find_centered_sites](find_centered_sites.md)
- [find_mirna_target_sites](find_mirna_target_sites.md)
- [compute_branch_length_score](compute_branch_length_score.md)
