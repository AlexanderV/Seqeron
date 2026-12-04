# Assembly Local Quality and Suspicious-Region Screen

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-QC-001 |
| Related Projects | Seqeron.Genomics.Chromosome (uses Core `GcSkewCalculator`, `SequenceComplexity`) |
| Implementation Status | Production as a **sequence-only screen**; not a misassembly caller |
| Last Reviewed | 2026-12-03 |

## 1. Overview

`CalculateLocalQuality` reports per-window composition (GC, N count, linguistic complexity). `FindSuspiciousRegions` flags regions that look anomalous from sequence composition alone: N-rich windows, GC outliers and low-complexity intervals (symmetric DUST). Neither method uses reads or a reference, so neither can detect true misassemblies (§6.2).

## 2. Scientific / Formal Basis

### 2.1 Local quality

Windows start at 0, `stepSize`, 2·`stepSize`, … for every start < length; the last window(s) are truncated at the sequence end (Biopython `GC_skew` slicing `seq[i:i+window]`), so a sequence shorter than the window yields one truncated window and every base is covered. Per window:

- `GcContent` = G+C over A+C+G+T+U as a fraction (QUAST `GC_content`: N and IUPAC codes are not in the denominator; 0 for a window without any A/C/G/T/U base), from the canonical `GcSkewCalculator.CalculateWindowedGcContent(..., includePartialWindow)`;
- `NCount` = number of `N`/`n`;
- `Complexity` = canonical `SequenceComplexity.CalculateLinguisticComplexity(window)` (m = 10; LC = Σ Vᵢ / Σ min(aⁱ, N−i+1), a = 4 extended by every other symbol, e.g. N → 5; Troyanskaya et al. 2002; Orlov & Potapov 2004) [3].

`Position` is the 0-based window start; `WindowSize` is the actual (possibly truncated) length.

### 2.2 Suspicious regions

The union of three criteria; overlapping or adjacent flagged intervals of any criterion are merged into one region `[Start, End]` (0-based inclusive) with the measured value of every criterion that fired (0 otherwise):

1. **High N content**: window N fraction > `maxNFraction` (default 0.1). Exact gap intervals come from `FindGaps` ([Gap_And_Scaffold_Analysis.md](Gap_And_Scaffold_Analysis.md)).
2. **GC deviation**: |window GC − pooled assembly GC| > `gcDeviation` (default 0.15, an unsourced convenience default — a caller parameter); pooled GC = Σ(G+C)/Σ(A+C+G+T) over all sequences (the QUAST rule of ASSEMBLY-STATS-001) [2]. Windows are those of `CalculateLocalQuality` with step `windowSize/2` (default `windowSize` 500); a truncated trailing window is tested only if the previous window does not already cover it; a window without any A/C/G/T/U base has no GC and is not tested; no valid base anywhere → no GC test.
3. **Low complexity**: the perfect intervals of symmetric DUST (Morgulis et al. 2006; `SequenceComplexity.FindLowComplexityIntervals`, window 64, triplet words, score > `dustThreshold`, default 2.0 = dustmasker level 20), exact intervals; reported value = DUST score of the interval [1].

`Reason` joins the fired criteria in the fixed order `High N content; GC deviation; Low complexity`.

### 2.3 Invariants

| ID | Invariant |
|----|-----------|
| INV-1 | `CalculateLocalQuality` windows cover every base of every non-empty sequence; the last window may be shorter |
| INV-2 | Local GC equals the Core windowed GC profile (single canonical implementation) |
| INV-3 | Complexity equals the canonical linguistic complexity of the (upper-cased) window |
| INV-4 | Returned suspicious regions of one sequence are disjoint and non-adjacent |

## 3. Contract

| Method | Parameters (defaults) | Validation |
|--------|-----------------------|------------|
| `CalculateLocalQuality(sequences, windowSize 1000, stepSize null)` | step default `max(1, windowSize/2)` (a convention, not a published value) | `windowSize ≥ 1`, `stepSize ≥ 1` (`windowSize` 1 formerly never terminated); null collection → `ArgumentNullException` |
| `FindSuspiciousRegions(sequences, gcDeviation 0.15, dustThreshold 2.0, maxNFraction 0.1, windowSize 500, stepSize null)` | cut-offs are caller parameters; no published value defines "suspicious" for GC or N; step default `max(1, windowSize/2)` as `CalculateLocalQuality` | `gcDeviation`, `dustThreshold` finite ≥ 0; `maxNFraction` in [0,1]; `windowSize ≥ 1`; `stepSize ≥ 1`; NaN rejected |

Results: `(SequenceId, Position, WindowSize, GcContent, NCount, Complexity)` and `SuspiciousRegion(SequenceId, Start, End, Reason, MaxGcDeviation, MaxNFraction, MaxDustScore)`.

## 4. Algorithm and Complexity

One private window driver (`EnumerateCompositionWindows`) serves both methods: Core windowed GC with partial last window, plus per-window N count and valid-base count. `FindSuspiciousRegions` first pools GC over the assembly, then per sequence collects N / GC hits from the windows and DUST intervals, sorts by start and merges. Time O(L + L/step · window) for window enumeration plus the cost of linguistic complexity (per window) or DUST (per sequence); with the default 50 % overlap each base is visited about twice. Not benchmarked at genome scale.

## 5. Implementation Notes

**Location:** [GenomeAssemblyAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs), region "Quality Assessment". MCP: `local_quality` (with `stepSize`), `find_suspicious_regions`. The Core `includePartialWindow` overload of `GcSkewCalculator.CalculateWindowedGcContent` was added for this unit (additive).

**Verification.** Oracle `tools/review/oracles/B10/qc_oracle.py` (Biopython `gc_fraction`, LC from the formula, a line-by-line port of `sdust_core`; the lh3/sdust C source was read but not compiled). Reference rows: random 1500 bp, window 1000 → windows (0,1000) GC 0.529 LC 0.913347; (500,1000) 0.516 / 0.915410; (1000,500) 0.49 / 0.950924; `poly(A)600` → `[0,599]`, DUST 299 = 598·597/2/597; random + `N`×400 + random → `[1250,2249]` N fraction 0.8. All C# values agree to 1e-9.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Behaviour |
|------|-----------|
| Empty sequence | no windows, no regions |
| Sequence shorter than the window | one truncated window |
| All-N window | N-rich only (no GC, so not a GC outlier); GC 0 in `CalculateLocalQuality` |
| Lower-case / non-ASCII letters | ASCII fold; a non-ASCII letter is not a base (excluded from GC) |
| `windowSize` 1 | valid (step 1) |

### 6.2 Limitations

- **Not a misassembly caller.** QUAST / GAGE misassemblies are defined from alignments to a reference or read alignments; this sequence-only screen uses no reference or read evidence. The QUAST misassembly classes, NA50 / NGA50, genome fraction and duplication ratio are implemented separately for reference alignments (`AnalyzeReferenceAlignments`, see [Assembly_Comparison.md](Assembly_Comparison.md) section 6.3). The regions here are candidates for inspection only.
- The window (500), the default 50 % step (overridable by `stepSize`), the GC (0.15) and N (0.1) cut-offs have no published value; they are caller parameters and the defaults are unsourced convenience defaults, not a published rule (A20-20; the tests use explicit parameters; A14-2: the QUAST sources opened — `basic_stats.py`, `analyze_contigs.py` — define no GC/N outlier cut-off: QUAST reports whole-assembly GC and a GC histogram, and treats N runs only as scaffold gaps, so no data-driven cut-off can be sourced). Only the DUST criterion has a published algorithm (window 64, level 20).
- GC deviation is relative to the pooled assembly GC, so genomes with genuine GC heterogeneity (islands, plasmids) are flagged; there is no per-contig or coverage-based baseline.
- Coverage anomalies (depth drops, read-pair violations) are outside the scope of a sequence-only screen; see [Coverage_Calculation.md](Coverage_Calculation.md) for read-depth computation.

## 7. Examples and Related Material

```csharp
foreach (var w in GenomeAssemblyAnalyzer.CalculateLocalQuality(seqs, windowSize: 1000, stepSize: 500))
    Console.WriteLine($"{w.SequenceId}:{w.Position} GC={w.GcContent:F3} N={w.NCount} LC={w.Complexity:F3}");

var regions = GenomeAssemblyAnalyzer.FindSuspiciousRegions(seqs);   // e.g. poly(A)600 -> [0,599], "Low complexity"
```

- Tests: [GenomeAssemblyAnalyzer_QualityScreen_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/GenomeAssemblyAnalyzer_QualityScreen_Tests.cs); MCP `local_quality` / `find_suspicious_regions` tests in `Seqeron.Mcp.Chromosome.Tests`.
- Evidence: [ASSEMBLY-QC-001-Evidence.md](../../../docs/Evidence/ASSEMBLY-QC-001-Evidence.md); TestSpec: [ASSEMBLY-QC-001.md](../../../tests/TestSpecs/ASSEMBLY-QC-001.md).

## 8. References

1. Morgulis A, Gertz EM, Schäffer AA, Agarwala R. 2006. A fast and symmetric DUST implementation to mask low-complexity DNA sequences. J Comput Biol 13(5):1028-1040; lh3/sdust `sdust.c`. https://github.com/lh3/sdust
2. Gurevich A et al. 2013. QUAST. Bioinformatics 29(8):1072-1075; `basic_stats.GC_content`. https://github.com/ablab/quast
3. Troyanskaya OG et al. 2002. Sequence complexity profiles of prokaryotic genomic sequences. Bioinformatics 18(5):679-688. https://doi.org/10.1093/bioinformatics/18.5.679
