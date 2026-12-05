# format_agp

Writes the scaffold structure of analyze_scaffolds as an NCBI AGP v2.1 file (tab-separated, 1-based inclusive): per scaffold the parts in order, components of type W (WGS contig, component id {scaffold}_contig{n}, component 1..length, orientation +) and gaps of type N (specified size) or U (unknown size: exactly 100 N) with the caller-supplied gap type (column 7b), linkage (8b) and linkage evidence (9b). The AGP specification defines no defaults for 7b/8b/9b and a FASTA carries no linkage evidence, so they are required. gapType: scaffold, contig, centromere, short_arm, heterochromatin, telomere, repeat, contamination. Valid combinations (NCBI 'Describing breaks and continuity'): scaffold/contamination with linkage true; contig and the biological types with false; repeat either. linkageEvidence: na (exactly when linkage is false), paired-ends, align_genus, align_xgenus, align_trnscpt, within_clone, clone_contig, map, pcr, proximity_ligation, strobe, unspecified (contamination), several joined with ';'. A scaffold starting or ending with a gap is refused unless the gap type is biological (centromere, short_arm, heterochromatin, telomere); an empty scaffold is refused.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `format_agp` |
| **Method ID** | `GenomeAssemblyAnalyzer.FormatAgp` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Writes the scaffold structure of analyze_scaffolds as an NCBI AGP v2.1 file (tab-separated, 1-based inclusive): per scaffold the parts in order, components of type W (WGS contig, component id {scaffold}_contig{n}, component 1..length, orientation +) and gaps of type N (specified size) or U (unknown size: exactly 100 N) with the caller-supplied gap type (column 7b), linkage (8b) and linkage evidence (9b). The AGP specification defines no defaults for 7b/8b/9b and a FASTA carries no linkage evidence, so they are required. gapType: scaffold, contig, centromere, short_arm, heterochromatin, telomere, repeat, contamination. Valid combinations (NCBI 'Describing breaks and continuity'): scaffold/contamination with linkage true; contig and the biological types with false; repeat either. linkageEvidence: na (exactly when linkage is false), paired-ends, align_genus, align_xgenus, align_trnscpt, within_clone, clone_contig, map, pcr, proximity_ligation, strobe, unspecified (contamination), several joined with ';'. A scaffold starting or ending with a gap is refused unless the gap type is biological (centromere, short_arm, heterochromatin, telomere); an empty scaffold is refused.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Agp.cs#L53](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Agp.cs#L53)
- Algorithm: [Gap And Scaffold Analysis](../../../algorithms/Assembly/Gap_And_Scaffold_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `scaffolds` | array | Yes | Scaffolds (id, sequence). |
| `gapType` | string | Yes | AGP column 7b of every gap line: scaffold, contig, centromere, short_arm, heterochromatin, telomere, repeat or contamination. |
| `linkage` | boolean | Yes | AGP column 8b: evidence of linkage across the gaps (true = yes, false = no). |
| `linkageEvidence` | string | Yes | AGP column 9b: linkage evidence (na when linkage is false), several joined with ';'. |
| `minGapLength` | integer | No | Minimum N-run length that is a gap (default 10). (default: SourceGa.DefaultScaffoldGapMinLength) |
| `nonAcgtAsGap` | boolean | No | QUAST correct_seq: treat every non-ACGT symbol as N (default true); false = only N/n. (default: true) |
| `includeVersionPragma` | boolean | No | Start with the '##agp-version 2.1' pragma line (default true). (default: true) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `agp` | string | see the tool description |
| `objects` | integer | see the tool description |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- NCBI AGP Specification v2.1 and example pages; oracle `tools/review/oracles/B10/agp_oracle.py`.
