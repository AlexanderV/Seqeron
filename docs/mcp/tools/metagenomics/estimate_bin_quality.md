# estimate_bin_quality

CheckM-style completeness, contamination and strain heterogeneity of a genome bin (Parks 2015). Give the bin as exactly one of genes (protein sequences, searched with the marker HMMs; names scaffold_number enable merging of adjacent-gene hits) or markerCounts (copy number per marker; no strain heterogeneity). Markers: the bundled domain-level CC0 Pfam sets (markerSet "bacteria" = 6 bac120, "archaea" = 35 ar122, "ribosomal" = 9) or caller-supplied HMMER3 profiles (hmmProfiles) / collocated sets (markerSets) or a CheckM marker file (checkmMarkerFile: taxon_set file or lineage.ms). No reference-tree placement is done here.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `estimate_bin_quality` |
| **Method ID** | `MetagenomicsAnalyzer.AssessBinFromGenes` |
| **Version** | 1.1.0 |
| **Stability** | Stable |

## Description

CheckM-style completeness, contamination and strain heterogeneity of a genome bin from its proteins (marker HMM search) or from marker copy numbers (`EstimateBinQualityFromMarkerCounts`). Bundled sets are domain-level CC0 Pfam (META-BIN-001). Lineage-specific collocated sets can be taken from CheckM's own marker files (`taxon_set` output, or `lineage.ms` of `checkm lineage_wf` with `selected_marker_sets.tsv`); the matching HMMs are caller-supplied.

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.CheckM.cs#L126](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.CheckM.cs#L126)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genes` | object[] | No | The bin's predicted proteins (unique gene id + amino-acid sequence). |
| `markerCounts` | object[] | No | Copy number of each marker found in the bin. |
| `markerSet` | string | No | Bundled set: "bacteria" (default), "archaea" or "ribosomal". Rejected (other than "bacteria") when hmmProfiles (genes) or markerSets / checkmMarkerFile (markerCounts) is given. |
| `hmmProfiles` | string[] | No | genes only: HMMER3 ASCII profile files (contents; each may hold several profiles), replacing the bundled HMMs. Marker id = accession, else name. |
| `markerSets` | string[][] | No | Collocated marker sets (lists of marker ids). Default: one set per marker. |
| `mergeAdjacentGenes` | boolean | No | genes only: merge hits to one marker on consecutive genes (CheckM default true). |
| `pfamClansText` | string | No | genes only: content of Pfam-A.hmm.dat, enabling CheckM's best-hit-per-clan filter. |
| `aaiStrainThreshold` | number | No | genes only: amino-acid identity above which two copies count as strain variation (CheckM 0.9). |
| `individualMarkers` | boolean | No | markerCounts only: CheckM --individual_markers (markers scored one by one, not averaged over sets). |
| `checkmMarkerFile` | string | No | Content of a CheckM marker file, instead of `markerSets`; with `genes` also `hmmProfiles`. TIGR00398 / TIGR00399 excluded. |
| `checkmBinId` | string | No | lineage.ms: bin id. |
| `checkmSelectedMarkerSets` | string | No | lineage.ms: content of `checkm_data/selected_marker_sets.tsv`. |

## Output Schema

| Field | Type |
|-------|------|
| `completeness` | number |
| `contamination` | number |
| `markerSetCount` | number |
| `markerCount` | number |
| `markersPresent` | number |
| `markers[].markerId` | string |
| `markers[].copies` | number |
| `markers[].geneIds` | string[] (gene input only) |
| `strainHeterogeneity` | number, omitted for marker counts |

## Errors

Both or neither of genes / markerCounts, unknown markerSet, duplicate ids, unparsable profiles, and options of the other input mode are rejected. Rejected under the Strict limitation policy (META-BIN-001).

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `markerSet` other than "bacteria" when profiles or marker sets replace the bundled set; `mergeAdjacentGenes` false or a non-default `aaiStrainThreshold` with `markerCounts`; `checkmBinId` / `checkmSelectedMarkerSets` with a taxon (not lineage) marker file.

## Example

**User Prompt:**
> How complete is a bin with one copy of PF00380 and two of PF00410?

**Expected Tool Call:**
```json
{"tool": "estimate_bin_quality", "arguments": {"markerCounts": [{"markerId": "PF00380", "count": 1}, {"markerId": "PF00410", "count": 2}]}}
```

**Response:**
```json
{"completeness": 33.333333333333336, "contamination": 16.666666666666668, "markerSetCount": 6, "markerCount": 6, "markersPresent": 2, "markers": [{"markerId": "PF00380", "copies": 1}, {"markerId": "PF00410", "copies": 2}]}
```

Six singleton bacterial marker sets: 2 present (33.3 %), one extra copy (16.7 %).
