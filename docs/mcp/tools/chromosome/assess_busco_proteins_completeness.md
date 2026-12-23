# assess_busco_proteins_completeness

BUSCO protein-mode completeness (busco -m proteins): every lineage profile HMM is searched against the given proteins with the hmmsearch-parity pipeline (filter cascade, null2, degenerate residues X/B/Z/J/U/O, Z = number of proteins) and the domain tables are classified by a port of BUSCO hmmer.py: score >= scores_cutoff, the length rule of datasetVersion (odb10 default: matched HMM length vs mean +/- 2 sigma of lengths_cutoff; odb12; odb12.2), duplicate removal and the 0.85 x best-score filter; the gene id of a hit is the protein id (no overlap check). release selects the hmmer.py row handling: 'busco6' (default, 6.1.0) or 'busco5' (5.5.0, classes, genes and scores verified equal to real `busco -m proteins` 5.5.0 runs; odb10 only). Returns the BUSCO summary (C/S/D/F/M, percentages, notation) and the per-profile calls with gene ids and best score (null when Missing). For nucleotide assemblies use assess_profile_completeness or assess_busco_genome_completeness.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `assess_busco_proteins_completeness` |
| **Method ID** | `GenomeAssemblyAnalyzer.AssessProfileProteinCompleteness` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

BUSCO protein-mode completeness (busco -m proteins): every lineage profile HMM is searched against the given proteins with the hmmsearch-parity pipeline (filter cascade, null2, degenerate residues X/B/Z/J/U/O, Z = number of proteins) and the domain tables are classified by a port of BUSCO hmmer.py: score >= scores_cutoff, the length rule of datasetVersion (odb10 default: matched HMM length vs mean +/- 2 sigma of lengths_cutoff; odb12; odb12.2), duplicate removal and the 0.85 x best-score filter; the gene id of a hit is the protein id (no overlap check). release selects the hmmer.py row handling: 'busco6' (default, 6.1.0) or 'busco5' (5.5.0, classes, genes and scores verified equal to real `busco -m proteins` 5.5.0 runs; odb10 only). Returns the BUSCO summary (C/S/D/F/M, percentages, notation) and the per-profile calls with gene ids and best score (null when Missing). For nucleotide assemblies use assess_profile_completeness or assess_busco_genome_completeness.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L255](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L255)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteins` | array<object> | Yes | Predicted proteins (id = first header token, unique; sequence = amino acids without '*'). |
| `profiles` | array<object> | Yes | Profile HMMs: id = BUSCO id, sequence = HMMER3 text of the model. |
| `scoresCutoff` | string | Yes | BUSCO scores_cutoff file content: one 'id score' per line. |
| `lengthsCutoff` | string | Yes | BUSCO lengths_cutoff file content: odb10 'id ? sd length', odb12.2 'id median scaled_MAD' per line; ignored (may be empty) for datasetVersion odb12. |
| `datasetVersion` | string | No | BUSCO 6.1.0 length rule: 'odb10' (default), 'odb12' (legacy, matched HMM length >= 0.8 x profile length) or 'odb12.2' (target length window from median and scaled MAD). (default: odb10) |
| `release` | string | No | BUSCO release of the hmmer.py row handling: 'busco6' (default, 6.1.0) or 'busco5' (5.5.0; datasetVersion must be odb10). (default: busco6) |
| `hmmerFilters` | boolean | No | Apply the hmmsearch filter cascade (default true = hmmsearch default; false = --max). (default: true) |

## Output Schema

Same as [classify_profile_domain_rows](classify_profile_domain_rows.md): `summary` (`totalGenes`, `complete`, `completeSingleCopy`, `completeDuplicated`, `fragmented`, `missing`, `completenessPercent`, `duplicationPercent`, `buscoNotation`) and `calls` (`profileId`, `class`, `geneIds`, `bestScore`; null when Missing).

## Errors

| Code | Message |
|------|---------|
| 1001 | Proteins cannot be null |
| 1002 | Profiles cannot be null |
| 1003 | Scores cutoff cannot be null |
| 1004 | Lengths cutoff cannot be null |
| 1005 | release must be 'busco6' or 'busco5' |
| 1006 | Protein ids must be unique non-empty tokens with a non-empty sequence; every profile needs a scores_cutoff (and lengths_cutoff) entry |

## References

- BUSCO `busco_tools/hmmer.py` (Manni et al. 2021). Real-binary oracle: `tools/review/oracles/B10/busco_proteins_real_oracle.py` (apt busco 5.5.0, hmmer 3.4; tests `BuscoProteinsToolTests`, `GenomeAssemblyAnalyzer_BuscoProteinsReal_Tests`).
- [assess_profile_completeness](assess_profile_completeness.md), [assess_busco_genome_completeness](assess_busco_genome_completeness.md)
