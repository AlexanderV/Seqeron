# CpG Site Detection

| Field | Value |
|-------|-------|
| Algorithm Group | Epigenetics |
| Test Unit ID | EPIGEN-CPG-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Production (Takai & Jones 2002 Fig. 1 island search; Gardiner-Garden & Frommer criteria) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

CpG site detection identifies every position in a DNA sequence where a cytosine is immediately followed by a guanine in the 5'→3' direction [1][4]. The repository also computes the canonical CpG observed/expected ratio and detects CpG islands using sequence length, GC content, and CpG-density criteria [1][2]. Site scanning is exact and deterministic; island detection follows the Takai & Jones stepwise search (200-bp window, 200-bp jumps, 1-bp back-off, symmetric trimming, joining of islands closer than 100 bp) [2]. The implementation exposes separate entry points for site enumeration, ratio calculation, and island detection in the same analyzer class.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

In single-stranded 5'→3' notation, a CpG site is a cytosine followed by guanine and must not be confused with GpC [1][4]. CpG islands are regions with elevated CpG density that are commonly formalized by minimum length, GC-content, and observed/expected CpG-ratio criteria [1][2].

### 2.2 Core Model

CpG site scanning evaluates each adjacent dinucleotide window and reports the 0-based position of the cytosine when the window is `CG` [4].

The CpG observed/expected ratio is defined as [1]:

$$
\mathrm{O/E} = \frac{\text{CpG count}}{\left(\frac{C_{\text{count}} \times G_{\text{count}}}{L}\right)}
$$

where CpG count is the number of `CG` dinucleotides, $C_{\text{count}}$ is the number of cytosines, $G_{\text{count}}$ is the number of guanines, and $L$ is the full sequence (window) length **including N / gap characters** [1][2]. This is the island criterion; it is not the dinucleotide relative abundance $\rho_{CG}$ of `SequenceStatistics.CalculateDinucleotideRatios` (Karlin / seqinr `rho`, normalised by the counted dinucleotides and ACGT-only base frequencies), which is a different quantity and is deliberately not merged.

The cited default CpG-island criteria are [1]:

1. Length at least 200 bp.
2. GC content at least 50%.
3. CpG observed/expected ratio at least 0.6.

Criteria are inclusive (Takai & Jones: "length ≥ 200 bp, ObsCpG/ExpCpG ≥ 0.6, and %GC ≥ 50%") [2]. The stricter Takai & Jones set is length ≥ 500, GC ≥ 55%, O/E ≥ 0.65 [2].

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every reported CpG site marks a `C` whose next nucleotide is `G`. | This is the defining predicate of a CpG dinucleotide [1][4]. |
| INV-02 | The observed/expected ratio is uniquely determined by CpG count, C count, G count, and sequence length. | The formula is fixed by the Gardiner-Garden and Frommer definition [1]. |
| INV-03 | Site detection is deterministic for a given input sequence. | The algorithm is a literal scan over adjacent dinucleotides with no heuristic branching. |
| INV-04 | Any reported CpG island satisfies the configured minimum length, GC-content threshold, and CpG-ratio threshold. | Island classification is defined by those three criteria [1][2]. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `sequence` | `string` | required | DNA sequence to scan. | `null` and empty input are accepted; methods normalize to uppercase before scanning. |
| `minLength` | `int` | `200` | Minimum island length (applied last, after joining). | Values < 1 yield no islands. |
| `minGc` | `double` | `0.5` | Minimum GC fraction (A/C/G/T/U denominator). | Inclusive. |
| `minCpGRatio` | `double` | `0.6` | Minimum CpG O/E. | Inclusive. |
| `joinGap` | `int` | `100` | Islands separated by fewer bp are joined (Fig. 1I). | `0` disables. |
| `windowLength` | `int?` | `min(minLength, 200)` | Search window of steps A–E and lower bound of trimming. | < 1 yields no islands. |
| `minWindowCpGCount` | `int` | `0` | Minimum CpG count of every qualifying window (Takai & Jones: 7). | Windows only, never the whole island. |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| CpG positions | `IEnumerable<int>` | 0-based positions of the cytosine in each detected `CG` dinucleotide. |
| Observed/expected ratio | `double` | CpG O/E ratio for the full input sequence; `0.0` when the sequence is null, empty, shorter than 2, or has zero expected CpG count. |
| CpG islands | `IEnumerable<(int Start, int End, double GcContent, double CpGRatio)>` | Candidate islands returned by `FindCpGIslands`, where `Start` is 0-based inclusive and `End` is the exclusive end position used by the implementation. |

### 3.3 Preconditions and Validation

`FindCpGSites` and `FindCpGIslands` yield no results for `null` or empty input. `CalculateCpGObservedExpected` returns `0.0` for `null`, empty, or length-1 input, and also returns `0.0` when the expected CpG count is zero. The implementation uppercases input before scanning but does not enforce a DNA alphabet; characters other than `C` and `G` simply do not contribute to CpG counts unless they appear in a literal `CG` pair after normalization. Positions are 0-based, and the island tuple uses an exclusive `End` coordinate because the implementation stores `i + windowSize` as the region boundary before slicing the final substring.

## 4. Algorithm

### 4.1 High-Level Steps

1. Normalize the sequence to uppercase.
2. For CpG site detection, scan adjacent nucleotide pairs and yield the current index whenever the pair is `CG`.
3. For the observed/expected ratio, count cytosines, guanines, and CpG dinucleotides, then apply the Gardiner-Garden and Frommer formula.
4. For CpG islands (Takai & Jones Fig. 1 [2]): (A) shift a window 1 bp until it meets the criteria; (B–D) shift it by the window length while the next window meets them; (E) shift the failed window 1 bp toward the 5′ end until it meets them; (G, H) evaluate the whole island and trim 1 bp from each side until it meets the criteria (dropped if it cannot stay ≥ window length); resume after the untrimmed end; (I, J) join islands separated by fewer than `joinGap` bp, trim the union again, and keep them apart if the union cannot meet the criteria; finally drop islands shorter than `minLength`.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `FindCpGSites` | `O(n)` | `O(1)` plus yielded output | Single pass over adjacent dinucleotides. |
| `CalculateCpGObservedExpected` | `O(n)` | `O(1)` | Counts `C`, `G`, and `CG` across the sequence. |
| `FindCpGIslands` | `O(n + trimming)` | `O(n)` | Prefix sums give O(1) window evaluation; trimming costs O(island length) per step. |
| `FindCpGIslandsEmboss` | `O(n·avwindow)` | `O(n)` | Prefix sums for the window counts; 11-value average per position. |
| `FindCpGIslandsUcsc` | `O(n)` plus recursion | `O(n)` | One running-score pass per span; recursion depth bounded by span nesting. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [EpigeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs)

- `EpigeneticsAnalyzer.FindCpGSites(string)`: Scans the normalized sequence and yields 0-based CpG positions.
- `EpigeneticsAnalyzer.CalculateCpGObservedExpected(string)`: Counts `C`, `G`, and `CG` and returns the CpG O/E ratio.
- `EpigeneticsAnalyzer.CalculateCpGObservedExpected(string, CpGExpectedModel)`: O/E with the Gardiner-Garden & Frommer or the Saxonov expected value.
- `EpigeneticsAnalyzer.FindCpGIslands(string, int, double, double, int, int?, int, CpGExpectedModel)` / `FindCpGIslands(string, CpGIslandCriteria)`: Takai & Jones island search; returns island tuples. `CpGIslandCriteria.GardinerGardenFrommer1987`, `.TakaiJones2002`, `.TakaiJones2002Saxonov` are the named presets.
- `EpigeneticsAnalyzer.FindCpGIslandsEmboss(...)` ([EpigeneticsAnalyzer.CpGIslandVariants.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.CpGIslandVariants.cs)): EMBOSS 6.6.0 `newcpgreport`.
- `EpigeneticsAnalyzer.FindCpGIslandsUcsc(...)`: UCSC `cpgIslandExt` (`cpg_lh`).

### 5.2 Current Behavior

`FindCpGSites`, `CalculateCpGObservedExpected` and `FindCpGIslands` fold case with the ASCII-only `SequenceCase.ToUpperAscii`. `FindCpGIslands` implements Fig. 1 as described in §4.1; `End` is exclusive; the GC fraction of an island is the canonical `CalculateGcFractionFast`. Interpretation choices where the paper is silent: the search resumes after the untrimmed end of the extended region; a join is attempted on the previous (possibly already joined) island; the length filter runs after joining so that two short islands may form a qualifying one (as in the independent TaJoCGI implementation).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Exact CpG-site scanning as adjacent `C` then `G` in the 5'→3' direction [1][4].
- CpG O/E = CpG·N/(C·G), N including N characters [1][2].
- Takai & Jones Fig. 1 steps A–J, default thresholds of Gardiner-Garden & Frommer, optional "≥ 7 CpGs per 200-bp window" condition [2].

**Intentionally simplified:**

- (none)

**Not implemented:**

- (none — the Saxonov expected value, named presets, EMBOSS `newcpgreport`/`cpgplot` and UCSC `cpgIslandExt` are provided, see §5.4)

### 5.4 Published variants (audit R2-A8)

**Saxonov expected value.** Saxonov, Berg & Brutlag (2006, PNAS 103:1412, Methods): "Normalized CpG fraction was
computed as (observed CpG)/(expected CpG), where expected CpG was calculated as (GC content/2)²." With observed CpG
fraction = CpG/N and GC content = (C+G)/N this is `O/E = 4·CpG·N/(C+G)²` (N = full length; the paper does not state
N vs N−1, N is used as in the Gardiner-Garden & Frommer formula and the TaJoCGI implementation of the same formula).
It is ≤ the G-G&F value (AM-GM) and equal when C = G. Check against the paper's Table 1 (GC 0.38 / observed 0.009 →
0.25; 0.53/0.042 → 0.60; 0.45/0.013 → 0.26; 0.50/0.028 → 0.45; 0.41/0.010 → 0.24). Selectable through `CpGExpectedModel`
in `CalculateCpGObservedExpected` and in the island search (all thresholds, window tests, trimming and the reported
ratio then use that model).

**Presets.** `CpGIslandCriteria`: `GardinerGardenFrommer1987` (200 bp / 50 % / 0.6, the defaults), `TakaiJones2002`
(500 bp / 55 % / 0.65, applied at every step with the length filter last — the TaJoCGI convention; add
`with { MinWindowCpGCount = 7 }` for the paper's per-window condition) and `TakaiJones2002Saxonov` (the same thresholds
with the Saxonov expected value, as TaJoCGI computes it).

**EMBOSS `newcpgreport` / `cpgplot`** (`FindCpGIslandsEmboss`; EMBOSS 6.6.0 `newcpgreport.c`): per window of 100 bases
(step `shift`) C, G and "C followed by G" counts (the G may be the first base after the window), `obsexp = CpG / (C·G /
window)` and `pc = 100·C/window + 100·G/window` stored at the window centre `i + window/2`; position `pos` is a hit when
the sum of the 11 values `pos … pos + 10·shift` divided by 10 (EMBOSS quirk) exceeds `minoe` (0.6) and `minpc` (50)
strictly; runs of hits ≥ `minlen` (200) are islands. Single-precision arithmetic as in the C source. The report prints
a trailing island one base short (`end = len − 1`), reproduced; EMBOSS' printed `/Percent CG` and `/ObsExp` are
computed on a region shifted by one base and are not reproduced (the statistics returned are the library formulas of
the reported region). `cpgplot` uses the same core with `shift = 1`.

**UCSC `cpgIslandExt`** (`FindCpGIslandsUcsc`; kent `src/utils/cpgIslandExt/cpg_lh.c`, Larsen et al. 1992 running
score as modified by Hillier and Hinrichs): `score += 17` at a `CG` start, `−1` elsewhere, floored at 0; when the
score returns to 0 (and at the end of a span) the stretch `[imn+1, imx+2)` — from the last zero-score position to the
position of the maximum score plus the CG pair — is accepted when its length is > 200, GC > 50 % and G-G&F O/E (single
precision) > 0.6; the search recurses on the remainder of the span. Output sorted by start (BED coordinates of the
program's own awk pipeline).

**Validation.** EMBOSS: the apt package `emboss 6.6.0` executed on 200 random island-bearing sequences and 183
truncated/lower-case variants with 6 parameter sets (window 100/60/200, shift 1/3/5, minlen 150–300, minoe 0.5–0.6,
minpc 45–50) and two window-10/20 tail cases: 1 774 islands, 0 mismatches. UCSC: statement-by-statement
transcription of `cpg_lh.c` (Python, single-precision O/E) on the same 200 sequences: 182 islands, 0 mismatches
(the original program was not compiled — building downloaded source was refused by the environment; see B15 R2-A8).

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| `null` or empty input | `FindCpGSites` and `FindCpGIslands` yield no results; `CalculateCpGObservedExpected` returns `0.0`. | Guard behavior implemented directly in the entry points. |
| Sequence length `< 2` | No CpG sites and ratio `0.0`. | A dinucleotide cannot be formed from fewer than two bases. |
| Sequence shorter than `minLength` or the window | `FindCpGIslands` yields no islands. | No window fits. |
| Sequence with no `C` or no `G` | Observed/expected ratio is `0.0`. | Expected CpG count becomes zero, so the implementation returns `0.0`. |
| Adjacent CpGs such as `CGCG` | Both CpG positions are reported. | The scan evaluates every adjacent dinucleotide window independently. |
| `GpC` without `CpG` | No CpG is reported for the `GC` window. | The definition requires `C` followed by `G`, not the reverse order [1][4]. |

### 6.2 Limitations

The island detector is a sequence-only classifier: it does not infer methylation state, chromatin context, or promoter status. Boundaries depend on the stepwise search (order-dependent by design), so they differ by design from the other published tools (EMBOSS, UCSC, TaJoCGI resumes after the trimmed end); those are provided as separate methods (§5.4).

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests: [EpigeneticsAnalyzer_CpGDetection_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/EpigeneticsAnalyzer_CpGDetection_Tests.cs)
- Test spec: [EPIGEN-CPG-001.md](../../../tests/TestSpecs/EPIGEN-CPG-001.md)
- Evidence: [EPIGEN-CPG-001-Evidence.md](../../../docs/Evidence/EPIGEN-CPG-001-Evidence.md)

## 8. References

1. Gardiner-Garden M, Frommer M. 1987. CpG islands in vertebrate genomes. Journal of Molecular Biology. https://doi.org/10.1016/0022-2836(87)90689-9
2. Takai D, Jones PA. 2002. Comprehensive analysis of CpG islands in human chromosomes 21 and 22. Proceedings of the National Academy of Sciences of the United States of America. https://doi.org/10.1073/pnas.052410099
3. Saxonov S, Berg P, Brutlag DL. 2006. A genome-wide analysis of CpG dinucleotides in the human genome. Proceedings of the National Academy of Sciences of the United States of America. https://doi.org/10.1073/pnas.0510310103
4. Wikipedia. 2026. CpG site. Wikipedia. https://en.wikipedia.org/wiki/CpG_site
