# predict_compositional_bias_flps

fLPS compositional-bias detector (Harrison 2017): single-residue, multiple-residue and whole-sequence biases with binomial P-values.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_compositional_bias_flps` |
| **Method ID** | `DisorderPredictor.DetectCompositionalBiasFasta` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

fLPS (Harrison 2017, BMC Bioinformatics 18:476; port of fLPS.c, BSD-3): low-probability subsequences of single-residue (SINGLE), multiple-residue (MULTIPLE, merged) and whole-sequence (WHOLE) compositional bias with binomial P-values against a background composition (SCOP domains, equal 0.05 or a user composition), windows 15-500 by default (-m, -M), P-value threshold 1e-3 (-t). Accepts one sequence or FASTA text (several records); only the letters ACDEFGHIKLMNPQRSTVWXY count, other characters are dropped as in fLPS; input is curtailed to 20,000 characters. output: short (default), long or masked reproduces the program's text. Out-of-range windows / thresholds are replaced by the defaults as fLPS does.

The text in `output` equals the standard output of `fLPS.c` (BSD-3, github.com/pmharrison/flps) built with gcc -O2: byte-identical on 130 sequences x 17 option sets (`flps_oracle.txt.gz`) and on about 5,500 further yeast proteins per option set during the audit. Windows above 1000 residues (a merged region longer than 1000; the C program reads past its threshold table there) use thresholds computed with its own procedure; the long format never prints the stale residue the program reads one position past the C terminus.

## Core Documentation Reference

- Source: [DisorderPredictor.Fps.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Fps.cs), engine [DisorderPredictor.Fps.Engine.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Fps.Engine.cs)
- Algorithm: [Low_Complexity_Region_Detection.md](../../../algorithms/ProteinPred/Low_Complexity_Region_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence or FASTA text (several records allowed). |
| `outputFormat` | string | No | Output format of 'output': short (default), long or masked. |
| `minWindow` | integer | No | Minimum window (fLPS -m, 5-1000, default 15). |
| `maxWindow` | integer | No | Maximum window (fLPS -M, 5-1000, default 500). |
| `pValueThreshold` | number | No | Binomial P-value threshold (fLPS -t, > 0, at most 0.001; default 0.001). |
| `background` | string | No | Background composition: domains (default), equal, or user (then userComposition is required). |
| `userComposition` | string | No | For background=user: composition file text, one 'residue frequency' per line (as the COMPOSITION.awk output); residues not listed keep the domain frequency. |
| `singleResidueOnly` | boolean | No | Only SINGLE biases (fLPS -s): no merging, no WHOLE (default false). |
| `headerFooter` | boolean | No | Header and footer lines in 'output' (fLPS -d, default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequences` | array | One entry per record: `name`, `length`, and the `single`, `multiple`, `whole` biases (`start`, `end` 1-based inclusive, `residueCount`, `log10PValue`, `pValue`, `signature`, `sumLog10PValue`, long-format core / context fields) |
| `output` | string | The fLPS text for the chosen format |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Unknown output format / background |
| 1001 | background=user requires userComposition |
| 1001 | The P-value threshold must be above 0 |

## Example

`sequence` = `>polyS` + 50 x `S`: SINGLE 1-50 (50 S, P = 7.884e-58, core `SSSSSSSSSSSSSSS`) and WHOLE {S} 1-50; `output` = `polyS\tSINGLE\t1\t1\t50\t50\t7.884e-58\t{S}` and the WHOLE row (the unmodified fLPS prints the same).
