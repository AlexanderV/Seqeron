# assign_suprachromosomal_family

Assign the suprachromosomal family of an alpha-satellite array.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `assign_suprachromosomal_family` |
| **Method ID** | `ChromosomeAnalyzer.AssignSuprachromosomalFamily` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Every monomer is assigned to the closest class consensus of the bundled reference; the family of most monomers wins. Families: SF1-SF17 and the
archaic SF01 and SF02 (SF18 has no reference monomer). Pass one array: neighbouring pericentromeric layers belong to different families.

With a custom `reference` without families only the A/B box pattern is used. It cannot tell SF1 from SF2, so the result `Sf1OrSf2Dimeric` needs the
Permissive limitation mode (CHROM-CENT-001 in [LIMITATIONS.md](../../../Validation/LIMITATIONS.md)); otherwise the call fails.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.AlphaSatellite.cs#L617](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs#L617)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Sequence (not empty). |
| `reference` | object[] | No | `{ name, sequence, boxType, family }`: reference monomers instead of the 37 bundled human ones. `boxType` is `A`, `B` or `None`; `family` (default `Unknown`) is `Sf1` ... `Sf17`, `Sf01`, `Sf02`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `isAlphaSatellite` | boolean | At least one monomer matched the reference with 65 % identity or more. |
| `family` | string | `Sf1` ... `Sf17`, `Sf01`, `Sf02`, `Sf1OrSf2Dimeric` or `Unknown`. |
| `monomersPerUnit` | integer | Monomers per higher-order unit; 1 for a monomeric array, 0 when no monomer matched. |
| `boxTypePattern` | string[] | Box type (`A`, `B`, `None`) of the monomers of a unit. |
| `bestReferenceName` | string | Reference with the single best match. Absent when no monomer matched. |
| `meanReferenceIdentity` | number \| "NaN" | Mean percent identity of all monomers to their closest references. |
| `familySupport` | number \| "NaN" | Fraction (0-1) of the matched monomers that belong to the family; `"NaN"` when no monomer matched or the reference has no families. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Reference is empty, or a box type or family is unknown |
| 1003 | CHROM-CENT-001 is blocked in the current limitation mode |

## Example

Two monomers of family 3:

```json
{
  "sequence": "CATTCTCAGAAAATTCTTTGTGATGATTGAGTTTAACTCACAGAGCTGAACATTCCTTTAGATGGAGCAGTTTCCAAACACACTTTCTGTAGAATCTGCAAGTGGATATTTGGACCTCTCTGAGGATTTCGTTGGAAACGGGATAAACTTCCCAGAACTAAACGGAAGCATTCTGAGAAACTTCTTTGTGATGTTTGCATTCAACTCACAGAGTTGAACCTTGCTTTGATAGTTCAGGTTTCAAACACTCTTTTTGTAGAATCTGCAAGTGGATATTTGGACCACTTTGTGGCCTTCGTTCGAAACGGGTATATCTTCACATCAAACCTAGACAGAAG"
}
```

**Response:**
```json
{
  "isAlphaSatellite": true,
  "family": "Sf3",
  "monomersPerUnit": 1,
  "boxTypePattern": ["B"],
  "bestReferenceName": "W1",
  "meanReferenceIdentity": 100,
  "familySupport": 1
}
```

## References

- [ChromosomeAnalyzer.AssignSuprachromosomalFamily](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs#L617)
- [Centromere_Analysis.md](../../../algorithms/Chromosome_Analysis/Centromere_Analysis.md)
