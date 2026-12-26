# differential_peaks

Differential peaks between two conditions (MACS3 bdgdiff).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `differential_peaks` |
| **Method ID** | `EpigeneticsAnalyzer.CallDifferentialPeaks` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Ports `macs3 bdgdiff` (`bdgdiff_cmd.py`, `TwoConditionScores`): the treatment pileup and control lambda bedGraphs of two conditions (from `callpeak -B`, not `--SPMR`) are merged over their common chromosomes up to the end of the shortest track; for every segment three log10 likelihood ratios are computed in single precision on `(value + 0.01) x depth factor` (the larger library is scaled down to the smaller): treatment1 vs control1, treatment2 vs control2 (asymmetric) and treatment1 vs treatment2 (symmetric). Condition-1 regions have the first and third ratio >= `cutoff`, condition-2 regions the second >= `cutoff` and the third <= -`cutoff`, common regions both enrichments >= `cutoff` and |third| <= `cutoff`; flagged segments closer than `maxGap` are merged and kept when at least `minLength` long; the score is the length-weighted mean. MACS3 (and MACS2 2.2.9.1) store for each segment its start and the scores of the segment, and read a flagged row i as the interval pos[i-1]..pos[i], i.e. the interval of the preceding segment; this is reproduced because it defines the output. Checked against `macs3 bdgdiff` 3.1.0 on 12 runs (regions and the %.6g scores of the text outputs). The `...Text` fields are the files `macs3 bdgdiff` writes without the track line.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MacsCommands.cs#L626](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MacsCommands.cs#L626)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `treatment1` | string | Yes | Treatment pileup bedGraph of condition 1 |
| `control1` | string | Yes | Control lambda bedGraph of condition 1 |
| `treatment2` | string | Yes | Treatment pileup bedGraph of condition 2 |
| `control2` | string | Yes | Control lambda bedGraph of condition 2 |
| `cutoff` | number | No (default 3) | Log10 likelihood-ratio cutoff (-C); default 3 |
| `minLength` | integer | No (default 200) | Minimum region length (-l); default 200 |
| `maxGap` | integer | No (default 100) | Maximum gap merged inside a region (-g); must be below minLength; default 100 |
| `depth1` | number | No (default 1) | Sequencing depth of condition 1 (--d1); only the ratio to depth2 matters; default 1 |
| `depth2` | number | No (default 1) | Sequencing depth of condition 2 (--d2); default 1 |
| `namePrefix` | string | No (default "diff") | Prefix of the region names in the text outputs (--o-prefix); default 'diff' |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (object) | object | `condition1`, `condition2`, `common` (regions with `chromosome`, `start`, `end`, `score`) and `condition1Text`, `condition2Text`, `commonText` |

## Errors

| Code | Message |
|------|---------|
| 1001 | A bedGraph is empty |
| 1003 | Depth not positive, maxGap >= minLength, malformed bedGraph row, or no chromosome common to the four tracks |

## Examples

### Example: Condition 2 has a strong block over the flat control

```json
{"tool": "differential_peaks", "arguments": {"treatment1": "chr1\t0\t10\t1\nchr1\t10\t20\t1\nchr1\t20\t30\t1\nchr1\t30\t40\t1\nchr1\t40\t50\t1\nchr1\t50\t60\t1\nchr1\t60\t70\t1\nchr1\t70\t80\t1\nchr1\t80\t90\t1\nchr1\t90\t100\t1\nchr1\t100\t110\t1\nchr1\t110\t120\t1\nchr1\t120\t130\t1\nchr1\t130\t140\t1\nchr1\t140\t150\t1\nchr1\t150\t160\t1\nchr1\t160\t170\t1\nchr1\t170\t180\t1\nchr1\t180\t190\t1\nchr1\t190\t200\t1\nchr1\t200\t210\t1\nchr1\t210\t220\t1\nchr1\t220\t230\t1\nchr1\t230\t240\t1\nchr1\t240\t250\t1\nchr1\t250\t260\t1\nchr1\t260\t270\t1\nchr1\t270\t280\t1\nchr1\t280\t290\t1\nchr1\t290\t300\t1\nchr1\t300\t310\t1\nchr1\t310\t320\t1\nchr1\t320\t330\t1\nchr1\t330\t340\t1\nchr1\t340\t350\t1\nchr1\t350\t360\t1\nchr1\t360\t370\t1\nchr1\t370\t380\t1\nchr1\t380\t390\t1\nchr1\t390\t400\t1\nchr1\t400\t410\t1\nchr1\t410\t420\t1\nchr1\t420\t430\t1\nchr1\t430\t440\t1\nchr1\t440\t450\t1\nchr1\t450\t460\t1\nchr1\t460\t470\t1\nchr1\t470\t480\t1\nchr1\t480\t490\t1\nchr1\t490\t500\t1\nchr1\t500\t510\t1\nchr1\t510\t520\t1\nchr1\t520\t530\t1\nchr1\t530\t540\t1\nchr1\t540\t550\t1\nchr1\t550\t560\t1\nchr1\t560\t570\t1\nchr1\t570\t580\t1\nchr1\t580\t590\t1\nchr1\t590\t600\t1\n", "control1": "chr1\t0\t10\t1\nchr1\t10\t20\t1\nchr1\t20\t30\t1\nchr1\t30\t40\t1\nchr1\t40\t50\t1\nchr1\t50\t60\t1\nchr1\t60\t70\t1\nchr1\t70\t80\t1\nchr1\t80\t90\t1\nchr1\t90\t100\t1\nchr1\t100\t110\t1\nchr1\t110\t120\t1\nchr1\t120\t130\t1\nchr1\t130\t140\t1\nchr1\t140\t150\t1\nchr1\t150\t160\t1\nchr1\t160\t170\t1\nchr1\t170\t180\t1\nchr1\t180\t190\t1\nchr1\t190\t200\t1\nchr1\t200\t210\t1\nchr1\t210\t220\t1\nchr1\t220\t230\t1\nchr1\t230\t240\t1\nchr1\t240\t250\t1\nchr1\t250\t260\t1\nchr1\t260\t270\t1\nchr1\t270\t280\t1\nchr1\t280\t290\t1\nchr1\t290\t300\t1\nchr1\t300\t310\t1\nchr1\t310\t320\t1\nchr1\t320\t330\t1\nchr1\t330\t340\t1\nchr1\t340\t350\t1\nchr1\t350\t360\t1\nchr1\t360\t370\t1\nchr1\t370\t380\t1\nchr1\t380\t390\t1\nchr1\t390\t400\t1\nchr1\t400\t410\t1\nchr1\t410\t420\t1\nchr1\t420\t430\t1\nchr1\t430\t440\t1\nchr1\t440\t450\t1\nchr1\t450\t460\t1\nchr1\t460\t470\t1\nchr1\t470\t480\t1\nchr1\t480\t490\t1\nchr1\t490\t500\t1\nchr1\t500\t510\t1\nchr1\t510\t520\t1\nchr1\t520\t530\t1\nchr1\t530\t540\t1\nchr1\t540\t550\t1\nchr1\t550\t560\t1\nchr1\t560\t570\t1\nchr1\t570\t580\t1\nchr1\t580\t590\t1\nchr1\t590\t600\t1\n", "treatment2": "chr1\t0\t10\t1\nchr1\t10\t20\t1\nchr1\t20\t30\t1\nchr1\t30\t40\t1\nchr1\t40\t50\t1\nchr1\t50\t60\t1\nchr1\t60\t70\t1\nchr1\t70\t80\t1\nchr1\t80\t90\t1\nchr1\t90\t100\t1\nchr1\t100\t110\t1\nchr1\t110\t120\t1\nchr1\t120\t130\t1\nchr1\t130\t140\t1\nchr1\t140\t150\t1\nchr1\t150\t160\t1\nchr1\t160\t170\t1\nchr1\t170\t180\t1\nchr1\t180\t190\t1\nchr1\t190\t200\t1\nchr1\t200\t210\t40\nchr1\t210\t220\t40\nchr1\t220\t230\t40\nchr1\t230\t240\t40\nchr1\t240\t250\t40\nchr1\t250\t260\t40\nchr1\t260\t270\t40\nchr1\t270\t280\t40\nchr1\t280\t290\t40\nchr1\t290\t300\t40\nchr1\t300\t310\t40\nchr1\t310\t320\t40\nchr1\t320\t330\t40\nchr1\t330\t340\t40\nchr1\t340\t350\t40\nchr1\t350\t360\t40\nchr1\t360\t370\t40\nchr1\t370\t380\t40\nchr1\t380\t390\t40\nchr1\t390\t400\t40\nchr1\t400\t410\t1\nchr1\t410\t420\t1\nchr1\t420\t430\t1\nchr1\t430\t440\t1\nchr1\t440\t450\t1\nchr1\t450\t460\t1\nchr1\t460\t470\t1\nchr1\t470\t480\t1\nchr1\t480\t490\t1\nchr1\t490\t500\t1\nchr1\t500\t510\t1\nchr1\t510\t520\t1\nchr1\t520\t530\t1\nchr1\t530\t540\t1\nchr1\t540\t550\t1\nchr1\t550\t560\t1\nchr1\t560\t570\t1\nchr1\t570\t580\t1\nchr1\t580\t590\t1\nchr1\t590\t600\t1\n", "control2": "chr1\t0\t10\t1\nchr1\t10\t20\t1\nchr1\t20\t30\t1\nchr1\t30\t40\t1\nchr1\t40\t50\t1\nchr1\t50\t60\t1\nchr1\t60\t70\t1\nchr1\t70\t80\t1\nchr1\t80\t90\t1\nchr1\t90\t100\t1\nchr1\t100\t110\t1\nchr1\t110\t120\t1\nchr1\t120\t130\t1\nchr1\t130\t140\t1\nchr1\t140\t150\t1\nchr1\t150\t160\t1\nchr1\t160\t170\t1\nchr1\t170\t180\t1\nchr1\t180\t190\t1\nchr1\t190\t200\t1\nchr1\t200\t210\t1\nchr1\t210\t220\t1\nchr1\t220\t230\t1\nchr1\t230\t240\t1\nchr1\t240\t250\t1\nchr1\t250\t260\t1\nchr1\t260\t270\t1\nchr1\t270\t280\t1\nchr1\t280\t290\t1\nchr1\t290\t300\t1\nchr1\t300\t310\t1\nchr1\t310\t320\t1\nchr1\t320\t330\t1\nchr1\t330\t340\t1\nchr1\t340\t350\t1\nchr1\t350\t360\t1\nchr1\t360\t370\t1\nchr1\t370\t380\t1\nchr1\t380\t390\t1\nchr1\t390\t400\t1\nchr1\t400\t410\t1\nchr1\t410\t420\t1\nchr1\t420\t430\t1\nchr1\t430\t440\t1\nchr1\t440\t450\t1\nchr1\t450\t460\t1\nchr1\t460\t470\t1\nchr1\t470\t480\t1\nchr1\t480\t490\t1\nchr1\t490\t500\t1\nchr1\t500\t510\t1\nchr1\t510\t520\t1\nchr1\t520\t530\t1\nchr1\t530\t540\t1\nchr1\t540\t550\t1\nchr1\t550\t560\t1\nchr1\t560\t570\t1\nchr1\t570\t580\t1\nchr1\t580\t590\t1\nchr1\t590\t600\t1\n", "cutoff": 3, "minLength": 50, "maxGap": 20, "namePrefix": "run"}}
```

**Response:**
```json
{"condition1": [], "condition2": [{"chromosome": "chr1", "start": 0, "end": 200, "score": 46.99237823486328}], "common": [], "condition1Text": "", "condition2Text": "chr1\t0\t200\trun_cond2_1\t46.9924\n", "commonText": ""}
```
