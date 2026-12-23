# classify_profile_domain_rows

BUSCO hmmer.py classification (length rule of datasetVersion: odb10 default, odb12, odb12.2) of per-profile hmmsearch domain tables, the second half of assess_profile_completeness for rows from any hmmsearch run: per profile the rows (domtblout fields target name, target length, query length, sequence score, hmm from/to, env from/to) are filtered by score >= scoreCutoff and the matched HMM length against meanLength +/- 2 sigma (complete / very large / fragment), overlapping genes are resolved, duplicates removed and matches below 0.85 x best score dropped; each profile ends Single, Duplicated, Fragmented or Missing. proteinsMode = BUSCO 'proteins' mode (gene id = target name, no overlap check); otherwise genome mode (target names |contig:start-end|strand). release selects the hmmer.py row handling: 'busco6' (default, 6.1.0: rows of a target grouped, matched HMM length = union of the HMM ranges + 1) or 'busco5' (5.5.0, verified against real `busco -m proteins` runs, odb10 only: every row at or above the score cut-off is one record, size = sum of hmmTo - hmmFrom over the rows). Scores are used as hmmsearch --domtblout prints them (one decimal): pass the printed value. Returns the BUSCO summary (C/S/D/F/M and percentages) and the per-profile calls.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `classify_profile_domain_rows` |
| **Method ID** | `GenomeAssemblyAnalyzer.ClassifyProfileDomainRows` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

BUSCO hmmer.py classification (length rule of datasetVersion: odb10 default, odb12, odb12.2) of per-profile hmmsearch domain tables, the second half of assess_profile_completeness for rows from any hmmsearch run: per profile the rows (domtblout fields target name, target length, query length, sequence score, hmm from/to, env from/to) are filtered by score >= scoreCutoff and the matched HMM length against meanLength +/- 2 sigma (complete / very large / fragment), overlapping genes are resolved, duplicates removed and matches below 0.85 x best score dropped; each profile ends Single, Duplicated, Fragmented or Missing. proteinsMode = BUSCO 'proteins' mode (gene id = target name, no overlap check); otherwise genome mode (target names |contig:start-end|strand). release selects the hmmer.py row handling: 'busco6' (default, 6.1.0: rows of a target grouped, matched HMM length = union of the HMM ranges + 1) or 'busco5' (5.5.0, verified against real `busco -m proteins` runs, odb10 only: every row at or above the score cut-off is one record, size = sum of hmmTo - hmmFrom over the rows). Scores are used as hmmsearch --domtblout prints them (one decimal): pass the printed value. Returns the BUSCO summary (C/S/D/F/M and percentages) and the per-profile calls.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L387](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProfileCompleteness.cs#L387)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `profiles` | array | Yes | Profiles in BUSCO's sorted-file order: {id, scoreCutoff, meanLength, sigma (0 becomes 1), rows: [{targetName, targetLength, queryLength, sequenceScore, hmmFrom, hmmTo, envFrom, envTo}]}. |
| `proteinsMode` | boolean | No | BUSCO 'proteins' mode (default false = genome mode). (default: false) |
| `datasetVersion` | string | No | BUSCO 6.1.0 length rule: 'odb10' (default), 'odb12' (matched HMM length >= 0.8 x queryLength; meanLength / sigma unused) or 'odb12.2' (meanLength = median, sigma = scaled MAD, window on targetLength). (default: odb10) |
| `release` | string | No | BUSCO release of the hmmer.py row handling: 'busco6' (default, 6.1.0) or 'busco5' (5.5.0; datasetVersion must be odb10). (default: busco6) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `summary` | object | see the tool description |
| `calls` | array | see the tool description |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- BUSCO `hmmer.py`; oracle `tools/review/oracles/B10/profile_hmm_completeness_oracle.py`; real `busco -m proteins` 5.5.0 runs: `tools/review/oracles/B10/busco_proteins_real_oracle.py`.
