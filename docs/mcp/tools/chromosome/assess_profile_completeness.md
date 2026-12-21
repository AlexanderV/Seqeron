# assess_profile_completeness

Assess assembly completeness with BUSCO profile HMMs (HMMER3 text, one model per entry; the id is the BUSCO id): every profile is searched with the Plan7 hmmsearch-parity pipeline (the hmmsearch filter cascade MSV / bias filter / Viterbi / Forward with the F1 0.02, F2 1e-3, F3 1e-5 defaults, null2-corrected sequence score, domain envelopes with HMM coordinates from the optimal-accuracy alignment) against the stop-delimited ORF segments of the six-frame translation of the assembly (BUSCO's default genome mode instead maps the lineage proteins to the genome with miniprot and searches the translated hits: assess_busco_genome_completeness), and classified by a port of BUSCO hmmer.py with the length rule of datasetVersion (odb10 default: score >= scores_cutoff, matched HMM length vs mean +/- 2 sigma of lengths_cutoff: complete / very large / fragment; odb12: matched length >= 0.8 x profile length; odb12.2: target length window from the median and scaled MAD; then duplicate removal, 0.85 x best-score filter): single-copy, duplicated, fragmented, missing; BUSCO percentages and C:S:D:F:M notation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `assess_profile_completeness` |
| **Method ID** | `GenomeAssemblyAnalyzer.AssessProfileCompleteness` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Assess assembly completeness with BUSCO profile HMMs (HMMER3 text, one model per entry; the id is the BUSCO id): every profile is searched with the Plan7 hmmsearch-parity pipeline (the hmmsearch filter cascade MSV / bias filter / Viterbi / Forward with the F1 0.02, F2 1e-3, F3 1e-5 defaults, null2-corrected sequence score, domain envelopes with HMM coordinates from the optimal-accuracy alignment) against the stop-delimited ORF segments of the six-frame translation of the assembly (BUSCO's default genome mode instead maps the lineage proteins to the genome with miniprot and searches the translated hits: assess_busco_genome_completeness), and classified by a port of BUSCO hmmer.py with the length rule of datasetVersion (odb10 default: score >= scores_cutoff, matched HMM length vs mean +/- 2 sigma of lengths_cutoff: complete / very large / fragment; odb12: matched length >= 0.8 x profile length; odb12.2: target length window from the median and scaled MAD; then duplicate removal, 0.85 x best-score filter): single-copy, duplicated, fragmented, missing; BUSCO percentages and C:S:D:F:M notation.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L206](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L206)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly` | array<object> | Yes | Assembled nucleotide sequences (id, sequence). |
| `profiles` | array<object> | Yes | Profile HMMs: id = BUSCO id, sequence = HMMER3 text of the model. |
| `scoresCutoff` | string | Yes | BUSCO scores_cutoff file content: one 'id score' per line. |
| `lengthsCutoff` | string | Yes | BUSCO lengths_cutoff file content: odb10 'id ? sd length', odb12.2 'id median scaled_MAD' per line; ignored (may be empty) for datasetVersion odb12. |
| `minOrfLength` | integer | No | Shortest ORF segment searched in residues (default 1 = all). |
| `geneticCode` | integer | No | NCBI genetic code (translation table) number of the six-frame translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange. |
| `datasetVersion` | string | No | BUSCO 6.1.0 length rule: 'odb10' (default; zeta of the matched HMM length), 'odb12' (legacy, no lengths_cutoff: complete iff matched HMM length >= 0.8 x profile length) or 'odb12.2' (target length within [min(0.9 med, med - min(25, 2 smad), 0.8 profile length), 1.5 med]). (default: odb10) |
| `hmmerFilters` | boolean | No | Apply the hmmsearch filter cascade (MSV, bias filter, Viterbi, Forward; default true = hmmsearch default; false = --max). (default: true) |
| `f1` | number | No | hmmsearch --F1: MSV stage P-value threshold (default 0.02). (default: 0.02) |
| `f2` | number | No | hmmsearch --F2: Viterbi stage P-value threshold (default 0.001). (default: 0.001) |
| `f3` | number | No | hmmsearch --F3: Forward stage P-value threshold (default 1e-5). (default: 1e-5) |
| `biasFilter` | boolean | No | Use the biased-composition filter HMM (default true; false = hmmsearch --nobias). (default: true) |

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
