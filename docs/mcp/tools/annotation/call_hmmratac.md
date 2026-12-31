# call_hmmratac

ATAC-seq accessible regions with HMMRATAC (MACS3 hmmratac).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `call_hmmratac` |
| **Method ID** | `EpigeneticsAnalyzer.CallHmmRatac` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Ports `macs3 hmmratac` (3.1.0, `hmmratac_cmd.py`): the fragment-length EM (`HMMR_EM`), the short / mono- / di- / tri-nucleosomal signals (`HMMR_Signal_Processing`), fold-change training regions, the three-state hmmlearn `GaussianHMM` (full covariance, k-means++ start through numpy `RandomState`) or `PoissonHMM`, six-decimal posterior probabilities, the state path and the nucleosome-open-nucleosome accessible regions (`save_accessible_regions`, `refine_peaks`). The result equals every file `macs3 hmmratac` writes (narrowPeak, states, likelihood and digested bedGraphs, training regions, model JSON, cutoff analysis) on 14 simulated runs; the quirks of MACS3 are kept (reverse chromosome order within a decoding chunk, the last accessible region not reported, `exclude` never testing the last fragment of a chromosome, `--pileup-short` dividing the short signal in place). Binary BAM input (`-f BAMPE`, `bamBase64`) is decoded by `BamReader` and read with the `_bam_load_petrack` rule (`ParseBamFragments`); `macs3 hmmratac -f BAMPE` on the BAM of the fragments of the BEDPE oracle gives the same 14 accessible regions as the BEDPE run (R6-A1, F212-F214).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.HmmRatac.cs#L315](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.HmmRatac.cs#L315)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fragments` | string | No (default "") | Fragment file text (BEDPE or FRAG); ignored for BAMPE |
| `format` | string | No (default "BEDPE") | Format: BEDPE (default), FRAG or BAMPE (binary BAM in `bamBase64`) |
| `lowerCutoff` | number | No (default 10) | Lower fold-change cutoff of the training regions (-l); default 10 |
| `upperCutoff` | number | No (default 20) | Upper fold-change cutoff of the training regions (-u); default 20 |
| `fragmentMeans` | array | No | Four initial fragment-length means (--means); default 50 200 400 600 |
| `fragmentStandardDeviations` | array | No | Four initial fragment-length stddevs (--stddevs); default 20 20 20 20 |
| `skipFragmentEm` | boolean | No (default false) | Skip the fragment-length EM (--no-fragem); default false |
| `minFragmentProbability` | number | No (default 0.001) | Minimum fragment probability (--min-frag-p); default 0.001 |
| `emJump` | number | No (default 0.5) | EM jump factor (--jump); default 0.5 |
| `binSize` | integer | No (default 10) | HMM bin size (--binsize); default 10 |
| `maxTrainingRegions` | integer | No (default 1000) | At most this many training regions, picked with Python random seeded by randomSeed (--maxTrain); default 1000 |
| `trainingFlanking` | integer | No (default 1000) | Flanking added to the training and candidate regions, also the gap joining peaks (--training-flanking); default 1000 |
| `hmmType` | string | No (default "gaussian") | Emission model: gaussian (default) or poisson (--hmm-type) |
| `prescanCutoff` | number | No (default 1.2) | Fold-change cutoff of the pre-scan for candidate regions (-c), > 1; default 1.2 |
| `openRegionMinLength` | integer | No (default 100) | Minimum length of an accessible region (--minlen); default 100 |
| `pileupShort` | boolean | No (default false) | Use the short-fragment signal only for the fold-change track (--pileup-short); default false |
| `randomSeed` | integer | No (default 10151) | Random seed of the EM sample, the training pick and the HMM (--randomSeed); default 10151 |
| `decodingSteps` | integer | No (default 5000) | Candidate regions decoded together (--decoding-steps); default 5000 |
| `removeDuplicates` | boolean | No (default false) | Remove duplicate fragments (--remove-dup, BEDPE only); default false |
| `trainingRegions` | string | No | Training regions as 'chrom start end' lines (-t); used as given, no flanking |
| `blacklist` | string | No | Blacklist as 'chrom start end' lines (-e) |
| `modelJson` | string | No | Model JSON of a previous run (--model); training is skipped |
| `barcodes` | array | No | FRAG: keep only these barcodes (--barcodes) |
| `maxCount` | integer | No (default 0) | FRAG: cap on the count column (--max-count); default 0 = none |
| `cutoffAnalysisMax` | number | No (default 100) | Cutoff analysis range maximum (--cutoff-analysis-max); default 100 |
| `cutoffAnalysisSteps` | integer | No (default 100) | Cutoff analysis steps (--cutoff-analysis-steps); default 100 |
| `cutoffAnalysisOnly` | boolean | No (default false) | Return only the cutoff analysis table (--cutoff-analysis-only); default false |
| `includeLikelihoods` | boolean | No (default false) | Also return the posterior probability bedGraphs of the three states; default false |
| `includeBackgroundStates` | boolean | No (default false) | Also return the background state runs in states; default false (MACS3 writes open and nuc only) |
| `bamBase64` | string | No | The BAM file bytes as base64 (format BAMPE) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `cutoffAnalysis` | string | `score npeaks lpeaks avelpeak` table (`NAME_cutoff_analysis.tsv`) |
| `fragmentMeans`, `fragmentStandardDeviations` | array | The four fragment-length means / stddevs used (after EM, one decimal) |
| `fragmentCount` | integer | Fragments after duplicate and blacklist filtering |
| `modelJson` | string | The model as `NAME_model.json` (feed it back as `modelJson`) |
| `modelConverged` | boolean | Baum-Welch convergence; null when a model was given |
| `states` | array | `chromosome`, `start`, `end`, `state` (`open`, `nuc`; `bg` with `includeBackgroundStates`) |
| `accessibleRegions` | array | `chromosome`, `start`, `end`, `summit`, `score` (fold change at the summit) |
| `narrowPeak` | string | The `NAME_accessible_regions.narrowPeak` text |
| `trainingRegions` | array | The training regions (`state` = `training`) |
| `likelihoods` | object | `open`, `nucleosomal`, `background` bedGraph rows when `includeLikelihoods` |

With `cutoffAnalysisOnly` only `cutoffAnalysis` is set.

## Errors

| Code | Message |
|------|---------|
| 1001 | fragments is null or has no fragment |
| 1003 | format is not BEDPE or FRAG, hmmType is not gaussian or poisson, an option is out of range (prescanCutoff <= 1, lowerCutoff > upperCutoff, binSize <= 0, ...), removeDuplicates with FRAG, or no training region found |

## Examples

### Example: Cutoff analysis of ten fragments

```json
{"tool": "call_hmmratac", "arguments": {"fragments": "chr1\t100\t150\nchr1\t120\t310\nchr1\t130\t320\nchr1\t140\t330\nchr1\t300\t690\nchr1\t320\t350\nchr1\t800\t990\nchr1\t810\t860\nchr1\t820\t1000\nchr1\t830\t870\n", "cutoffAnalysisOnly": true, "cutoffAnalysisSteps": 5}}
```

**Response:**
```json
{"cutoffAnalysis": "score\tnpeaks\tlpeaks\tavelpeak\n2.13\t1\t720\t720.00\n1.60\t1\t740\t740.00\n1.07\t1\t870\t870.00\n0.53\t1\t900\t900.00\n0.00\t1\t900\t900.00\n", "fragmentMeans": null, "fragmentStandardDeviations": null, "fragmentCount": 0, "modelJson": null, "modelConverged": null, "states": null, "accessibleRegions": null, "narrowPeak": null, "trainingRegions": null, "likelihoods": null}
```
