# Test Specification: RNA-ACCESS-001

**Test Unit ID:** RNA-ACCESS-001
**Area:** RnaStructure
**Algorithm:** McCaskill Unpaired (Accessibility) Probabilities
**Status:** ☑ Validated — Stage A PASS / Stage B PASS (re-reviewed against ViennaRNA 2.7.2, 2026-11-25; windowed RNAplfold W/L implemented 2026-12-03, F28 closed)
**Last Updated:** 2026-12-03

> Independently re-validated under the two-stage protocol. See
> `docs/Validation/reports/RNA-ACCESS-001.md` for the full Stage A/B report, the analytic
> derivations, and the cross-verification table.

---

## 1. Evidence Summary

| # | Source | Confirms |
|---|--------|----------|
| 1 | McCaskill JS (1990) *Biopolymers* 29:1105–1119 (PMID 1695107) | Z = Σ_S exp(−E(S)/RT); P(i,j); p(S)=exp(−E/RT)/Z |
| 2 | Bernhart, Hofacker, Stadler (2006) *Bioinformatics* 22:614 + RNAplfold man page | accessibility = P(length-L window ending at i is wholly unpaired) = Z_open/Z |
| 3 | Turner-2004 NN parameters (NNDB turner04) | loop-energy model E(S); RT = 0.61626805 kcal/mol at 37 °C |

## 2. Canonical Method(s)

`CalculateUnpairedProbabilities`, `CalculateRegionUnpairedProbability`, `CalculateWindowedPartition` / `CalculateWindowedUnpairedProbabilities` (RNAplfold `-W -L -u`)

Also `CalculateRegionOpeningEnergy` (−RT ln P) and MCP `rna_region_accessibility`, `rna_windowed_accessibility`.

- **Source file:** `RnaSecondaryStructure.PartitionFunction.cs` (inside/outside engine `FillPartitionInside` / `ComputeOutside` with band storage, shared with RNA-PARTITION-001), `RnaSecondaryStructure.WindowedPartition.cs` (window exterior `Q(a,b)`, window-summed outside weights, region probabilities)
- **Evidence:** `docs/Evidence/RNA-ACCESS-001-Evidence.md`
- **Test fixtures:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/RnaSecondaryStructure_UnpairedProbabilities_Tests.cs`, `…/RnaSecondaryStructure_RegionAccessibility_Tests.cs`, `…/RnaSecondaryStructure_WindowedAccessibility_Tests.cs`, `…/Fuzzing/RnaAccessibilityFuzzTests.cs`; MCP `tests/Seqeron/Seqeron.Mcp.Analysis.Tests/RnaRegionAccessibilityTests.cs`, `…/RnaWindowedAccessibilityTests.cs`
- **Scope:** `CalculateRegionUnpairedProbability` = whole-sequence ensemble `Z_open/Z` (= RNAplfold `-u` with W, L ≥ n); `CalculateWindowedPartition` = the sliding-window local average of Bernhart et al. 2006 (W, L < n), equal to the former for W = L = n (Evidence §5).

## 3. Contract / Invariants

- R: 0 ≤ P(i,j) ≤ 1; Σ_j P(i,j) ≤ 1; p_unpaired(i) = 1 − Σ_j P(i,j) ∈ [0,1]; Z > 0.
- ΔG_ensemble = −RT·ln Z ≤ MFE (same Turner-2004 model).
- MON: region accessibility is monotone non-increasing in window length (Bernhart 2006) for a single window (W ≥ n); with several windows the two regions are averaged over different window sets and need not be monotone.
- WIN: windowed probabilities = mean over all windows containing the pair / region of the window ensemble (pairs span ≤ L, loops scored on the whole sequence); W > n → n, L > W → W; u ≤ W; entries with u > y + 1 are NaN / null.
- CONS: region(L=1 @ i) = per-base p_unpaired(i); both = Z_forbid(i)/Z.
- D: deterministic.

Numerical range (unit tests in `RnaSecondaryStructure_NumericLimits_Tests`): `CalculateWindowedPartition` returns a result for every input within the length limit (no range exception at any temperature), equal to the whole-sequence ensemble for W = L = n, including inputs only the extended-exponent pass can hold; constrained (region-unpaired) fills never pair a forbidden base, the GGUC/CUGG three-stack included. The special GGUC/CUGG total replaces its three stacks in every dynamic program at every temperature (brute force over structures at 30 / 5 / 1 K).

## 4. Cross-check / Differential Oracle

- **Analytic two-state pins (hand-derived from Turner-2004):**
  - GAAAC: Z = 1.0001565052764922, P(0,4) = 0.00015648078642340854,
    p_unpaired(0) = 0.9998435192135765, ΔG = −9.64416549414892e-05, region(5@4) = 1/Z.
  - CAAAAG: Z = 1.0012902114608, P(0,5) = 0.0012885489601637966,
    p_unpaired(0) = 0.9987114510398362, ΔG = −0.0007946036078507769, region(6@5) = 1/Z.
- **Independent brute-force ensemble enumeration** reproduces the GAAAC ensemble (Z, pu, P) exactly.
- **Comparison:** equality to 1e-12…1e-15.

## 5. Test cases (locked to sourced/analytic values)

| ID | Case | Asserts |
|----|------|---------|
| MCC-001/002 | GAAAC analytic | Z, P(0,4), pu, ΔG exact |
| MCC-002b | CAAAAG analytic (4-nt loop, terminal mismatch) | Z, P(0,5), pu, ΔG exact |
| MCC-003 | invariants over 5 seqs | P∈[0,1], Σ_jP≤1, pu=1−ΣP |
| MCC-004 | EFE ≤ MFE | over 4 seqs |
| MCC-007 | single base | Z=1, pu=1, no pairs, ΔG=0 |
| MCC-008 | non-ACGU (GGGNNNCCC) | finite, deterministic, N pu=1, no N pair |
| empty/null, too-short, T≤0 | edge | Z=1 / throws |
| MCC-005/006 | region bounds + GAAAC=1/Z | ∈[0,1]; =1/Z; =1 when no pair |
| MCC-009 | region monotone in length | non-increasing over L=1..14 |
| MCC-010 | region(L=1) = per-base pu | cross-method consistency |
| region OOB / len 0 | edge | throws |
| RA-VIENNA (22 cases) | u = 1…14 at 20/37/60 °C vs ViennaRNA constrained ensemble (= `pfl_fold_up(W = L = n)`) | within max(0.0015, 2 %) |
| RA-ENUM (4 × ~17 cases) | u = 1…6 vs exhaustive enumeration, 20/37/70 °C, minLoop 3 and 5 | 1e-9 |
| RA-JOINT | joint ≠ product of per-base; min / Bonferroni bounds | holds |
| RA-EDGE | u = n = 1/Z; ends; invalid windows (null/empty, neg., > n, len ≤ 0, T ≤ 0); DNA/lower case; N; minLoop clamp / monotone | as specified |
| RA-OPEN | opening energy = −RT ln P; 0 when no pair possible | 1e-12 |
| MCP | `rna_region_accessibility` schema, Vienna values, delegation | — |
| WIN-VIENNA (58 cases) | windowed `P(u nt ending at y unpaired)` vs `RNA.pfl_fold_up(seq, u, W, L)`: 11 sequences, W ∈ {10, 20, 30, 50, 80}, L ∈ {10, 15, 30, 40, 50, W}, u up to 30, 20/37/60 °C, incl. the F28 repro (end 57/30/10 = 0.1364/0.3215/0.2862, mean-over-windows 0.2016/0.3287/0.2934) | within max(0.0015, 2 %) |
| WIN-F28 | local average ≠ mean over independent window folds | differs by > 0.007 |
| WIN-PAIR (10 + 3) | window-averaged pair probabilities vs `RNA.pfl_fold`; span ≤ L, hairpin ≥ 3, canonical pairs, P ∈ [0,1] | 0.001 |
| WIN-GLOBAL (4 + 3) | W = L = n equals `CalculatePartitionFunction` (pairs, per-base unpaired) and `CalculateRegionUnpairedProbability` (u ≤ 14) at 20/37/60 °C | 1e-9 |
| WIN-ENUM (44) | exhaustive enumeration of every window (window + 2 real flanks, `CalculateFreeEnergy`), 11 sequences × 37/20/60 °C, minLoop 3 and 5 | 1e-9 |
| WIN-NEUTRAL (5 + 1) | NNDB-neutral sequences (21-25 nt; no structure with an NNDB-only term in any window) vs `pfl_fold_up` / `pfl_fold` on every cell outside the windows that reach the 3' end; plus the 3' SMOOTH cell of `GACUGUCUGUCUACGAC` (0.005) | 1e-6 |
| WIN-PROP | probabilities ∈ [0,1], NaN where u > y+1; single-window monotone in u; span limit removes long-range pairs; poly-A = 1 | as specified |
| WIN-CONTRACT | null / empty / too short; W < 2, L < 2, u > W, u < 0, T ≤ 0 / NaN / ∞; W > n and L > W clamped; DNA / lower case; N never pairs | as specified |
| WIN-PERF | n = 1000, W = 80, L = 40, u = 14 completes (Debug < 30 s; Release 0.24 s) | — |
| MCP-WIN | `rna_windowed_accessibility` schema, Vienna values (F28), null for non-fitting regions, cutoff filter, delegation, W = L = n equals `rna_region_accessibility` | — |

Full unfiltered `dotnet test Seqeron.sln` — Failed: 0.
