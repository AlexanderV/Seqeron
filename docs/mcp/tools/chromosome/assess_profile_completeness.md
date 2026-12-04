# assess_profile_completeness

Assess assembly completeness with BUSCO profile HMMs (HMMER3 text, one model per entry; the id is the BUSCO id): every profile is searched with the Plan7 hmmsearch-parity pipeline (Forward filter, null2-corrected sequence score, domain envelopes with HMM coordinates from the optimal-accuracy alignment) against the stop-delimited ORF segments of the six-frame translation of the assembly (BUSCO genome mode runs hmmsearch on Augustus proteins instead), and classified by a port of BUSCO hmmer.py with the odb10 rules (score >= scores_cutoff, matched HMM length vs mean +/- 2 sigma of lengths_cutoff: complete / very large / fragment, duplicate removal, 0.85 x best-score filter): single-copy, duplicated, fragmented, missing; BUSCO percentages and C:S:D:F:M notation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `assess_profile_completeness` |
| **Method ID** | `GenomeAssemblyAnalyzer.AssessProfileCompleteness` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Assess assembly completeness with BUSCO profile HMMs (HMMER3 text, one model per entry; the id is the BUSCO id): every profile is searched with the Plan7 hmmsearch-parity pipeline (Forward filter, null2-corrected sequence score, domain envelopes with HMM coordinates from the optimal-accuracy alignment) against the stop-delimited ORF segments of the six-frame translation of the assembly (BUSCO genome mode runs hmmsearch on Augustus proteins instead), and classified by a port of BUSCO hmmer.py with the odb10 rules (score >= scores_cutoff, matched HMM length vs mean +/- 2 sigma of lengths_cutoff: complete / very large / fragment, duplicate removal, 0.85 x best-score filter): single-copy, duplicated, fragmented, missing; BUSCO percentages and C:S:D:F:M notation.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L132](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L132)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly` | array<object> | Yes | Assembled nucleotide sequences (id, sequence). |
| `profiles` | array<object> | Yes | Profile HMMs: id = BUSCO id, sequence = HMMER3 text of the model. |
| `scoresCutoff` | string | Yes | BUSCO scores_cutoff file content: one 'id score' per line. |
| `lengthsCutoff` | string | Yes | BUSCO odb10 lengths_cutoff file content: 'id ? sd length' per line. |
| `minOrfLength` | integer | No | Shortest ORF segment searched in residues (default 1 = all). |
| `geneticCode` | integer | No | NCBI genetic code (translation table) number of the six-frame translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange. |

## Output Schema

Same as [assess_protein_completeness](assess_protein_completeness.md): `totalGenes`, `complete`, `completeSingleCopy`, `completeDuplicated`, `fragmented`, `missing`, `completenessPercent`, `duplicationPercent`, `buscoNotation`.

## Errors

| Code | Message |
|------|---------|
| 1001 | Assembly cannot be null |
| 1002 | Profiles cannot be null |
| 1003 | Scores cutoff cannot be null |
| 1004 | Lengths cutoff cannot be null |
| 1005 | Minimum ORF length must be at least 1 |

## References

- HMMER3 `generic_optacc.c`, `p7_domaindef.c`, `p7_alidisplay.c`, `p7_pipeline.c`; BUSCO `busco_tools/hmmer.py` (Manni et al. 2021). Oracle: `tools/review/oracles/B10/profile_hmm_completeness_oracle.py`.
- [assess_completeness](assess_completeness.md), [assess_protein_completeness](assess_protein_completeness.md)
