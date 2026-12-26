# find_cpg_islands

Identify CpG islands (Takai & Jones search, EMBOSS `newcpgreport` or UCSC `cpgIslandExt`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_cpg_islands` |
| **Method ID** | `EpigeneticsAnalyzer.FindCpGIslands` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Implements the Takai & Jones (2002, PNAS 99:3740, Fig. 1) island search with the Gardiner-Garden & Frommer
(1987) criteria (GC fraction ≥ `minGc` **and** CpG O/E ≥ `minCpGRatio`): a 200-bp window is shifted 1 bp until
it qualifies, then window-length jumps extend it while windows qualify, the failed window is shifted back 1 bp
toward the 5′ end until it qualifies, the whole island is trimmed 1 bp per side until it meets the criteria,
islands closer than `joinGap` (100) bp are joined and re-trimmed (kept apart if the union cannot qualify), and
the `minLength` filter is applied last. Each island reports its 0-based inclusive start, exclusive end, GC
fraction (A/C/G/T/U denominator) and CpG O/E ratio (`CpG·N/(C·G)`, N = island length). The stricter Takai &
Jones set is `minLength 500, minGc 0.55, minCpGRatio 0.65`; the paper's "at least seven CpGs in these 200 bp"
condition is `minWindowCpGCount 7` (off by default).

Defaults follow the standard definition: `minLength = 200`, `minGc = 0.5`, `minCpGRatio = 0.6`.

### Methods, presets and expected-value models (audit R2-A8)

| `method` | Algorithm | Criteria |
|----------|-----------|----------|
| `takai_jones` (default) | Takai & Jones 2002 Fig. 1 search (above) | ≥ thresholds; `joinGap`, `windowLength`, `minWindowCpGCount` apply |
| `emboss` | EMBOSS 6.6.0 `newcpgreport` (`cpgplot` core): window `windowLength` (default 100) with step `embossShift` (default 1); C/G counts and O/E per window (`cx·cy/window`), then the mean over 10 window positions (the sum of 11 values divided by 10, as in the C source) | strict `>`: averaged O/E > `minCpGRatio`, averaged %(C+G) > `minGc`·100, run length ≥ `minLength`; a trailing island is reported one base short (EMBOSS quirk) |
| `ucsc` | UCSC kent `cpg_lh` (cpgIslandExt) running score: +17 at a CG, −1 elsewhere, floor 0; spans evaluated when the score returns to 0, recursion on the remainder | strict `>`: length > `minLength`, GC > `minGc`, O/E (G-G&F, single precision) > `minCpGRatio` |

`preset` sets the three thresholds (`gardiner_garden_frommer` 200/0.5/0.6, `takai_jones_2002` 500/0.55/0.65,
`takai_jones_2002_saxonov` = the latter with the Saxonov expected value); explicit `minLength`/`minGc`/`minCpGRatio`
override it. `expectedModel` (`takai_jones` only) selects the O/E expected value: `gardiner_garden_frommer`
(C·G/N, default) or `saxonov` (Saxonov, Berg & Brutlag 2006: (GC content/2)², O/E = 4·CpG·N/(C+G)²). Validated
against EMBOSS 6.6.0 `newcpgreport` (6 parameter sets on 200 random sequences, plus 183 truncated / lower-case variants: 1 774 islands, 0 mismatches) and the
the original `cpg_lh` program built from the kent source (32 sequences, 29 islands, 0 mismatches in coordinates, GC and obs/exp).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L531](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L531)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Nucleotide sequence (min length: 1) |
| `minLength` | integer | No | Minimum island length in nt (default 200, or the preset's) |
| `minGc` | number | No | Minimum GC fraction 0..1 (default 0.5, or the preset's); `emboss` uses it as percent (×100) |
| `minCpGRatio` | number | No | Minimum CpG O/E ratio (default 0.6, or the preset's) |
| `joinGap` | integer | No | Join islands separated by fewer than this many bp (default 100; 0 disables) |
| `windowLength` | integer | No | Search window in bp (`takai_jones`: default `min(minLength, 200)`; `emboss`: default 100) |
| `minWindowCpGCount` | integer | No | Minimum CpG count in every qualifying window (default 0 = off; Takai & Jones: 7) |
| `method` | string | No | `takai_jones` (default), `emboss` or `ucsc` |
| `preset` | string | No | `gardiner_garden_frommer`, `takai_jones_2002` or `takai_jones_2002_saxonov` |
| `expectedModel` | string | No | `gardiner_garden_frommer` or `saxonov` (method `takai_jones`; omit = the preset's) |
| `embossShift` | integer | No | Window step of method `emboss` (default 1) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `islands[].start` | integer | 0-based inclusive start |
| `islands[].end` | integer | Exclusive end |
| `islands[].gcContent` | number | GC fraction over the island (0..1) |
| `islands[].cpGRatio` | number | CpG observed/expected ratio over the island |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Unknown `method`, `preset` or `expectedModel` |

## Examples

### Example 1: Perfect CpG island

**User Prompt:**
> Find CpG islands in a 200 bp run of CG repeats.

**Response:**
```json
{ "islands": [ { "start": 0, "end": 200, "gcContent": 1.0, "cpGRatio": 2.0 } ] }
```

Every window is 100% GC with CpG O/E = 2.0, forming one island spanning 0–200.

### Example 2: Below minimum length

A 100 bp sequence is shorter than the default 200 bp minimum:

**Response:**
```json
{ "islands": [] }
```

### Example 3: EMBOSS and UCSC methods

`method: "ucsc"` on 150 × `CG` returns `[ { "start": 0, "end": 300, "gcContent": 1.0, "cpGRatio": 2.0 } ]`
(cpg_lh evaluates the span `[imn+1, imx+2)`; its length must exceed 200). `method: "emboss"` with `windowLength: 10`,
`minLength: 100` on the same sequence returns `0..299` — `newcpgreport -window 10 -minlen 100` prints
`CpG island 1..299` (1-based, the last base is not reported).

## Performance

- **Time Complexity:** O(n) window evaluations in O(1) each (prefix sums); trimming is O(island length)
- **Space Complexity:** O(n)

## See Also

- [cpg_observed_expected](cpg_observed_expected.md) — CpG O/E ratio for a single sequence
- [find_cpg_sites](find_cpg_sites.md) — CpG dinucleotide positions
