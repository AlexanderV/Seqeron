# call_peaks

Call ATAC-/ChIP-seq narrow peaks from aligned reads (MACS3 callpeak).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `call_peaks` |
| **Method ID** | `EpigeneticsAnalyzer.CallPeaks` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Runs MACS3 3.1.0 `callpeak` (Zhang 2008) on aligned reads or fragments: duplicate filtering, the paired-peak fragment-size model
(or `noModel` extension), treatment pileup, local lambda (d, slocal, llocal and background), Poisson `-log10 p`, Benjamini-Hochberg
`-log10 q` and narrow peaks with summits, in single precision where MACS3 uses float32. Checked against `macs3 callpeak` on 21
parameter sets of simulated single-end and paired-end reads. `--call-summits` (sub-peaks `4a`, `4b`, ...), `--broad` with
`--broad-cutoff` (bdgbroadcall: broadPeak and gappedPeak fields), `--cutoff-analysis` and `--down-sample` with `--seed` (numpy
`RandomState` parity) are checked against 27 further `macs3 callpeak` runs (narrowPeak, broadPeak, gappedPeak and cutoff_analysis
files, field by field). `--ratio` (`ratio`: a custom treatment-to-control scaling that replaces the library-size ratio; needs a
control) and `--SPMR` (`spmr`: the returned `track` values divided by the depth in millions of the library both tracks were
scaled to; peaks and scores unchanged; needs `includeTrack`) are checked against 32 further `macs3 callpeak -B` runs (narrowPeak,
`treat_pileup.bdg`, `control_lambda.bdg`). MACS3 3.1.0 lists `--ratio` as "obsolete, no effect" in `--help` but applies it; this
tool follows the code and the output. BED, BEDPE, SAM, ELAND, ELANDMULTI, ELANDEXPORT and Bowtie text and the BAMPE rule on SAM text and binary BAM / BAMPE files (base64) are parsed by
`parse_alignment_reads`. With `outputFiles` the tool also returns the text of the files `macs3 callpeak` writes (`PeakCallingResult.OutputFiles`), byte-equal to macs3 3.1.0 on 90 runs (307 files). Not provided: FRAG input.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PeakCalling.cs#L304](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PeakCalling.cs#L304)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `treatment` | array | Yes | Treatment reads (0-based half-open, with strand) or, with pairedEnd, fragments |
| `control` | array | No | Control (input) reads or fragments; omit for no control |
| `effectiveGenomeSize` | number | No (default 2913022398) | Effective genome size (-g); default 2913022398 (hs) |
| `pairedEnd` | boolean | No (default false) | The intervals are sequenced fragments (-f BEDPE); default false |
| `noModel` | boolean | No (default false) | Skip the fragment-size model and extend reads to extensionSize (--nomodel); default false |
| `extensionSize` | integer | No (default 200) | Fragment length for noModel / fixBimodal (--extsize); default 200 |
| `shift` | integer | No (default 0) | Shift of the 5' ends (--shift); default 0 |
| `fixBimodal` | boolean | No (default false) | Fall back to extensionSize when the model cannot be built (--fix-bimodal); default false |
| `modelFoldLower` | integer | No (default 5) | Lower fold-enrichment bound of model peaks (-m); default 5 |
| `modelFoldUpper` | integer | No (default 50) | Upper fold-enrichment bound of model peaks (-m); default 50 |
| `bandWidth` | integer | No (default 300) | Model band width (--bw); default 300 |
| `qValueCutoff` | number | No (default 0.05) | q-value cutoff (-q); default 0.05 |
| `pValueCutoff` | number | No | p-value cutoff (-p); when given, replaces the q-value cutoff |
| `keepDuplicates` | integer | No (default 1) | Duplicates kept per position and strand (--keep-dup N); default 1 |
| `keepAllDuplicates` | boolean | No (default false) | Keep all duplicates (--keep-dup all); default false |
| `autoKeepDuplicates` | boolean | No (default false) | Choose the duplicate limit by the binomial rule (--keep-dup auto); default false |
| `tagSize` | integer | No | Tag size (-s); default: mean length of the first 10 treatment reads |
| `minLength` | integer | No | Minimum peak length (--min-length); default the fragment size |
| `maxGap` | integer | No | Maximum gap merged inside a peak (--max-gap); default the tag size |
| `smallLocal` | integer | No (default 1000) | Small local lambda window (--slocal); default 1000, 0 = off |
| `largeLocal` | integer | No (default 10000) | Large local lambda window (--llocal); default 10000, 0 = off |
| `noLambda` | boolean | No (default false) | Use the background lambda only (--nolambda); default false |
| `scaleToLarge` | boolean | No (default false) | Scale the smaller dataset to the larger (--scale-to large); default false |
| `foldEnrichmentCutoff` | number | No (default 1.0) | Minimum fold enrichment (--fe-cutoff); default 1.0 |
| `includeTrack` | boolean | No (default false) | Also return the pileup, lambda, p and q score tracks; default false |
| `callSummits` | boolean | No (default false) | Split regions at their pileup sub-summits (--call-summits); not with broad; default false |
| `broad` | boolean | No (default false) | Call broad regions (--broad: strong regions linked through weak ones; broadPeak and gappedPeak fields); default false |
| `broadCutoff` | number | No (default 0.1) | Weak-region cutoff of broad calling (--broad-cutoff, a q-value, or p-value when pValueCutoff is given); default 0.1 |
| `cutoffAnalysis` | boolean | No (default false) | Return the cutoff analysis table (--cutoff-analysis); default false |
| `downSample` | boolean | No (default false) | Down-sample the larger library to the size of the smaller (--down-sample; needs a control); default false |
| `seed` | integer | No | Random seed of the down-sampling (--seed); default none (0) |
| `ratio` | number | No | Custom treatment-to-control scaling ratio (--ratio, > 0) replacing the library-size ratio; needs a control; default none (1 = library sizes) |
| `spmr` | boolean | No (default false) | Signal per million reads (--SPMR): divide the returned track's treatment and lambda values by the depth in millions of the library both were scaled to; needs includeTrack; peaks and scores unchanged; default false |
| `outputFiles` | boolean | No (default false) | Also return the text of every file macs3 callpeak writes (`files`: file name -> text, byte-equal to macs3 3.1.0): `<name>_peaks.xls`, `<name>_peaks.narrowPeak` + `<name>_summits.bed` (or `<name>_peaks.broadPeak` + `<name>_peaks.gappedPeak` with broad), `<name>_model.r` when the fragment-size model was built, `<name>_treat_pileup.bdg` + `<name>_control_lambda.bdg` with includeTrack (-B) and `<name>_cutoff_analysis.txt` with cutoffAnalysis; default false |
| `name` | string | No (default NA) | The -n name: prefix of the file names and of the peak names (`<name>_peak_N`); only used with outputFiles; default NA (the macs3 default) |
| `commandLine` | string | No | Text recorded after `# Command line: ` in the `_peaks.xls` header (macs3 writes `sys.argv[1:]`); only used with outputFiles; default `callpeak -n <name>` |
| `treatmentFileNames` | string[] | No | Treatment file names recorded in the `_peaks.xls` header (`# ChIP-seq file = [...]`); only used with outputFiles; default `['treatment.bed']` |
| `controlFileNames` | string[] | No | Control file names recorded in the `_peaks.xls` header; used when a control is given; default `['control.bed']` |
| `inputFormat` | string | No | The -f format name recorded in the `_peaks.xls` header (BED, BEDPE, SAM, ...); only used with outputFiles; default BED, or BEDPE with pairedEnd |
| `trackLine` | boolean | No (default false) | --trackline: UCSC track lines at the top of the peak / summit / bedGraph files; only used with outputFiles; default false |
| `modelDotKernel` | string | No (default avx512) | Summation order of the model cross-correlation: `avx512` (OpenBLAS SKYLAKEX kernel inside NumPy, default) or `avx2` (HASWELL / ZEN kernel); only the last digits of `_model.r` depend on it (they depend on the CPU that ran NumPy), so it matters for byte equality with macs3 on the CPU that wrote the file |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `peaks[]` | object | `chromosome`, `start`, `end`, `summit` (absolute), `pileup`, `foldEnrichment`, `pValueScore`, `qValueScore`, `peakId` (narrowPeak name suffix, `4a` for a sub-peak) |
| `fragmentSize` | number | d used to extend reads (mean fragment length for paired-end) |
| `tagSize`, `treatmentTotal`, `controlTotal` | integer | Tag size and tags after duplicate filtering |
| `alternativeFragmentSizes` | integer[] | Other candidate d of the model |
| `track` | object[] or null | With `includeTrack`: pileup, lambda, p and q score segments (pileup and lambda per million reads with `spmr`) |
| `broadPeaks[]` | object or null | With `broad`: `chromosome`, `start`, `end`, `peakNumber`, `pileup`, `foldEnrichment`, `pValueScore`, `qValueScore`, `score`, `thickStart`, `thickEnd`, `blockSizes`, `blockStarts` (gappedPeak) |
| `cutoffAnalysis[]` | object or null | With `cutoffAnalysis`: `pValueScore`, `qValueScore`, `peakCount`, `totalLength`, `averageLength` (descending, as MACS3 writes) |
| `usedTreatmentTotal`, `usedControlTotal` | integer | Tags used after down-sampling (equal to the totals otherwise) |
| `files` | object or null | With `outputFiles`: file name -> exact text of the macs3 3.1.0 output file (`x_peaks.xls`, `x_peaks.narrowPeak`, `x_summits.bed`, `x_peaks.broadPeak`, `x_peaks.gappedPeak`, `x_model.r`, `x_treat_pileup.bdg`, `x_control_lambda.bdg`, `x_cutoff_analysis.txt`, as applicable) |

## Errors

| Code | Message |
|------|---------|
| 1001 | treatment (or control) is empty |
| 1003 | Invalid interval or option |
| 1005 | The fragment-size model cannot be built (fewer than 100 paired peaks); use noModel or fixBimodal |

## Examples

### Example 1: Three identical reads over background (no model, no control)

```json
{"tool": "call_peaks", "arguments": {"treatment": [{"chromosome": "chr1", "start": 1000, "end": 1036}, {"chromosome": "chr1", "start": 1000, "end": 1036}, {"chromosome": "chr1", "start": 1000, "end": 1036}], "effectiveGenomeSize": 3000, "noModel": true, "extensionSize": 100, "noLambda": true, "keepAllDuplicates": true}}
```

**Response:**
```json
{"peaks": [{"chromosome": "chr1", "start": 1000, "end": 1100, "summit": 1050, "pileup": 3, "foldEnrichment": 3.6363637447357178, "pValueScore": 5.414899826049805, "qValueScore": 2.373507022857666, "peakId": "1"}], "fragmentSize": 100, "tagSize": 36, "treatmentTotal": 3, "controlTotal": 0, "alternativeFragmentSizes": [], "usedTreatmentTotal": 3, "usedControlTotal": 0}
```

### Example 2: Broad calling (three identical reads, no model)

```json
{"tool": "call_peaks", "arguments": {"treatment": [{"chromosome": "chr1", "start": 1000, "end": 1036, "reverseStrand": false}, {"chromosome": "chr1", "start": 1000, "end": 1036, "reverseStrand": false}, {"chromosome": "chr1", "start": 1000, "end": 1036, "reverseStrand": false}], "effectiveGenomeSize": 3000, "noModel": true, "extensionSize": 100, "noLambda": true, "keepAllDuplicates": true, "broad": true, "broadCutoff": 0.5}}
```

**Response:**
```json
{"peaks": [], "fragmentSize": 100, "tagSize": 36, "treatmentTotal": 3, "controlTotal": 0, "alternativeFragmentSizes": [], "broadPeaks": [{"chromosome": "chr1", "start": 1000, "end": 1100, "peakNumber": 1, "pileup": 3, "foldEnrichment": 3.6363635063171387, "pValueScore": 5.414899826049805, "qValueScore": 2.373507022857666, "score": 23, "thickStart": 1000, "thickEnd": 1100, "blockSizes": [100], "blockStarts": [0]}], "usedTreatmentTotal": 3, "usedControlTotal": 0}
```
