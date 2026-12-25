# analyze_hairpindex

HairpIndex hairpin annotation (Roden et al. 2017): apical pair, stem arms, stem base (basal junction), apical UGUG/UGU, basal UG and CNNC of every hairpin of a folded RNA.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `analyze_hairpindex` |
| **Method ID** | `MiRnaAnalyzer.AnalyzeHairpIndex` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

HairpIndex (Roden et al. 2017, RNA 23:1216; a literal port of the authors' MATLAB code, see [Pre_miRNA_Detection.md](../../../algorithms/MiRNA/Pre_miRNA_Detection.md)). The stem of every hairpin is walked down from the apical pair until an extended unpaired region, a stable side branch, a base-pair-free junction or the sequence end (unstable pairs are opened first); hairpins with a stem shorter than `minStemLength` (shorter arm) are dropped. Per hairpin: the apical pair (`apicalLoopStart`/`End`, 0-based; apical UGUG / UGU must start at the 5′ base of the apical pair), the arm lengths, the stem base `basalJunction5`/`3` (the ssRNA–dsRNA basal junction = the basal-most pair), the basal UG (`basalUgStart`, −1 if none: a U unpaired just 5′ of the stem base followed by the paired G) and the CNNC distances (CNNC starting 3–12 nt 3′ of the stem base).

The structure is the supplied `dotBracket` or the canonical MFE fold (Turner 2004). The authors used the RNAfold 2.1.9 fold; with ViennaRNA 2.8 folds the port reproduced their Supplemental Table S1 for 99.6 % of the apical-loop indices and 100 % of the UGUG / UGU / basal-UG / CNNC lists, with the library's own fold 98.8 % of hairpin counts and 94.1 % of the loop indices. HairpIndex is a hairpin **annotator**, not a Drosha locator: stem base + 11 bp equals the miRBase 5p start in 5.4 % of hairpins. For a Drosha cut and the position-based Auyeung UGU/GUG window use [predict_drosha_dicer_cleavage](predict_drosha_dicer_cleavage.md). Sequences below 8 nt have no hairpin; the folded input is capped at 1000 nt (10000 nt with a supplied structure).

## Core Documentation Reference

- Source: [MiRnaAnalyzer.HairpIndex.cs#L101](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.HairpIndex.cs#L101)
- Evidence: [MIRNA-CLEAVAGE-001-Evidence.md](../../../Evidence/MIRNA-CLEAVAGE-001-Evidence.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | RNA or DNA (A/C/G/U/T), case-insensitive |
| `dotBracket` | string | No | Structure in `().` notation (balanced, same length); default canonical MFE fold |
| `largeBubble` | integer | No (5) | `lrg_bub`, >= 1 |
| `combinedBubble` | integer | No (5) | `cmbnd_bub`, >= 1 |
| `distanceToTop` | integer | No (30) | `dtt`, >= 1 |
| `minStemLength` | integer | No (15) | `minLength`, >= 1 |
| `superBubble` | integer | No (12) | `super_bub`, >= 1 |
| `closeDistance` | integer | No (6) | `close_dist`, >= 1 |
| `cactusBreak` | integer | No (2) | `cactus_break`, >= 0 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `hairpinCount` | integer | Number of retained hairpins |
| `hairpins[].apicalLoopStart / apicalLoopEnd / loopSize` | integer | Apical pair (0-based) and the number of unpaired loop bases |
| `hairpins[].stem5Length / stem3Length / stemLength` | integer | Arm lengths and the shorter one |
| `hairpins[].basalJunction5 / basalJunction3` | integer | Basal-most pair of the stem (stem base) |
| `hairpins[].hasApicalUgug / hasApicalUgu` | boolean | UGUG / UGU starting at the apical pair |
| `hairpins[].basalUgStart / hasBasalUg` | integer / boolean | 0-based U of the basal UG (−1 = none) |
| `hairpins[].cnncDistances` | integer[] | Distances from `basalJunction3` to the first C of each CNNC |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | sequence contains a character other than A/C/G/U/T |
| 1001 | sequence too long (1000 nt when folded here, 10000 with dotBracket) |
| 1001 | Dot-bracket must be balanced, only '(' ')' '.', and as long as the sequence |
| 1001 | HairpIndex parameter out of range |

## Examples

### Example 1: a 20-bp stem with single-stranded flanks

10-nt 5′ tail (ending in U) | 20-nt arm | loop GUGAAA | complementary arm | 20-nt tail with C at 61 and 64 (1-based). Apical pair 30/37, stem base 11/56, UGUG and UGU at the apical pair, basal UG at 10/11, CNNC at distance 5.

**Request:**
```json
{"sequence": "AAAAAAAAAUGCAUCGGCAUGCCGAUCGAUGUGAAAAUCGAUCGGCAUGCCGAUGCAAAACAACAAAAAAAAAAAA", "dotBracket": "..........((((((((((((((((((((......))))))))))))))))))))...................."}
```

**Response (abridged):**
```json
{"hairpinCount": 1, "hairpins": [{"apicalLoopStart": 29, "apicalLoopEnd": 36, "loopSize": 6, "stem5Length": 20, "stem3Length": 20, "stemLength": 20, "basalJunction5": 10, "basalJunction3": 55, "hasApicalUgug": true, "hasApicalUgu": true, "basalUgStart": 9, "hasBasalUg": true, "cnncDistances": [5]}]}
```

## Performance

- **Time Complexity:** the MFE fold dominates (O(n³)) when no `dotBracket` is given; otherwise near-linear in the structure
- **Space Complexity:** O(n)

## See Also

- [predict_drosha_dicer_cleavage](predict_drosha_dicer_cleavage.md)
- [find_pre_mirna_hairpins](find_pre_mirna_hairpins.md)
