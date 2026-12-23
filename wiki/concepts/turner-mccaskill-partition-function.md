---
type: concept
title: "Turner-2004 McCaskill partition function (ensemble accessibility & TargetScan SA)"
tags: [rna, algorithm]
sources:
  - docs/algorithms/RnaStructure/Turner_McCaskill_Partition_Function.md
  - docs/Evidence/RNA-ACCESS-001-Evidence.md
source_commit: 06bbc2f83
created: 2026-07-17
updated: 2026-12-23
---

# Turner-2004 McCaskill partition function (ensemble accessibility & TargetScan SA)

The **full-thermodynamic** McCaskill (1990) partition function evaluated on the **same Turner-2004
nearest-neighbour energy model** the library's Zuker–Stiegler [[rna-minimum-free-energy-folding|MFE
folder]] uses — not the base-pair-counting teaching model. Instead of taking the minimum free energy
over all pseudoknot-free structures, it Boltzmann-sums `exp(−E(S)/RT)` over the whole ensemble to
yield the partition function `Z`, the equilibrium base-pair probabilities `P(i,j)`, the **per-base
unpaired probabilities** `p_unpaired(i) = 1 − Σ_j P(i,j)`, the **ensemble free energy** `−RT·ln Z`,
and the **joint region-unpaired probability** (RNAplfold-style accessibility). That accessibility
feeds the TargetScan context++ **SA** (structural accessibility) feature used by the miRNA
target-site scorer. Test unit **MIRNA-TARGET-001** (SA wiring) / a new RNA-STRUCT capability,
implemented in `RnaSecondaryStructure.cs` in `Seqeron.Genomics.Analysis`. See
[[test-unit-registry]] for how the unit is tracked and [[algorithm-validation-evidence]] for the
artifact pattern.

## Relationship to the RNA-PARTITION-001 page (one engine, accessibility view)

This is the **accessibility / ensemble-projection view** of the McCaskill engine documented on
[[rna-partition-function-mccaskill]] (RNA-PARTITION-001, `CalculatePartitionFunction`). Both pages describe
the **same** engine: McCaskill's inside + outside recursion over the full **Turner-2004** nearest-neighbour
model (d2 dangles, shared `TurnerModel` evaluator with the MFE folder). The fixed-energy-per-pair
(`E_bp`, Freiburg teaching) model that once made the two pages different units was **removed**; this page keeps
what is specific here — per-base unpaired probabilities, ensemble free energy, **region accessibility**
(RNAplfold semantics, whole-sequence and windowed) and the miRNA **SA** feature:

| Aspect | This page | [[rna-partition-function-mccaskill]] |
|---|---|---|
| Entry points | `CalculateUnpairedProbabilities`, `CalculateRegionUnpairedProbability` / `CalculateRegionOpeningEnergy`, `CalculateWindowedPartition` / `CalculateWindowedUnpairedProbabilities` | `CalculatePartitionFunction`, `CalculateStructureProbability` |
| Outputs | `Z`, `P(i,j)`, **`p_unpaired`**, **`ΔG_ensemble`**, **region / windowed accessibility** | adds MFE structure + `P(MFE)`, ensemble diversity, centroid |
| Pair-prob method | McCaskill **outside recursion** (`P = V·Ōv/Z`), no per-pair refold | same |
| Temperature | every Turner parameter rescaled with its enthalpy (ViennaRNA `RESCALE_dG`) | same |
| Complexity | `O(n³)` for `Z`, `P(i,j)`, `p_unpaired`, accessibility | `O(n³)` |
| Application | miRNA **SA** feature (TargetScan context++) | ensemble / structure-probability queries |

## Boltzmann-weighted nearest-neighbour recurrences

The inside recursion mirrors the MFE Zuker recurrence under the substitution `min → Σ` and
`+ΔG → × exp(−ΔG/RT)`, reusing the **same** Turner-2004 loop-energy functions as the MFE `FillDp`:

- `Vexp(i,j)` — the sub-ensemble in which `i·j` are paired: Boltzmann-sums hairpin / stacking /
  internal / bulge / multibranch closings.
- `WMexp` — the multibranch (multiloop) region.
- `Wexp` — the external loop; the total partition function is `Z = Wexp(0, n−1)`.

Constants: `β = 1/(RT)`, `RT = R·T` with `R = 1.98717×10⁻³ kcal/(mol·K)` (ViennaRNA `GASCONST`), default `T = 310.15 K`
(37 °C, the Turner/NNDB standard) so `RT = 0.6163207755 kcal/mol`. Definitions:

```text
Z            = Σ_{s∈Ω} exp(−β·E(s))          (Ω = pseudoknot-free structures)
p(s)         = exp(−β·E(s)) / Z
P(i,j)       = (Σ_{s ∋ (i,j)} exp(−β·E(s))) / Z
p_unpaired(i)= 1 − Σ_j P(i,j)
ΔG_ensemble  = −RT·ln Z
P([a..b] unpaired) = Z_open(a,b) / Z
```

## Outside recursion (no constrained refolds)

`P(i,j)` comes from McCaskill's **outside recursion** on the same unambiguous grammar as the inside fill
(`P(i,j) = V(i,j)·Ōv(i,j)/Z`), and `p_unpaired(i) = 1 − Σ_j P(i,j)` (a small value is summed over the loops that can hold `i`), so `Σ_j P(i,j) + p_unpaired(i) = 1` to
floating-point precision (exhaustive-enumeration test 1e-9). `Z`, `P(i,j)` and `p_unpaired` are all `O(n³)` time,
`O(n²)` space — the earlier constrained-refold route (`Z_require/Z`, `O(n⁵)`) is gone. Details of the inside
matrices (`V`, `WM1`, `WM`, `W`), scaling (`pf_scale`) and temperature rescaling are on
[[rna-partition-function-mccaskill]].

## Region accessibility and the miRNA SA feature

`CalculateRegionUnpairedProbability(seq, windowEnd, windowLength, …)` returns the **joint**
probability that a whole window `[a..b]` is unpaired, `Z_open(a,b)/Z` (the same inside fill with every window
base forbidden from pairing) — RNAplfold's `_lunp` row `i`, column `L`, reports `P([i−L+1 .. i] unpaired)`.
`CalculateRegionOpeningEnergy` returns `−RT·ln P` (Kertesz 2007; MCP `rna_region_accessibility`). It is the
**whole-sequence** ensemble quantity (RNAplfold `-u` with `W, L ≥ n`), checked against ViennaRNA 2.7.2 (hard-constraint
ratio and `RNA.pfl_fold_up`: max |Δ| 0.0056 / 1.0e-3, the maximum being ViennaRNA's `SMOOTH()` end-dangle quirk); the
joint probability is **not** the product of per-base `p_unpaired`.

**Windowed (local) partition function — RNAplfold.** `CalculateWindowedPartition(seq, windowSize, maxBasePairSpan,
maxUnpairedLength)` / `CalculateWindowedUnpairedProbabilities` (MCP `rna_windowed_accessibility`) implement the Bernhart 2006 local
ensemble (ViennaRNA `pf_window.c`): per-window ensembles with pairs of span ≤ `L`, probabilities averaged over the windows that
contain the pair / region, in band storage `O(n·(L+W+u))` (n = 1000, W = 80, L = 40, u = 14 in 0.24 s). Oracle `RNA.pfl_fold_up` /
`pfl_fold` (240 random sequences, max |Δ| 0.0066); `W = L = n` equals the whole-sequence quantities. Numbers: Evidence RNA-ACCESS-001 §5
(no wiki source page yet).

`MiRnaAnalyzer.ScoreTargetSiteContextPlusPlus` wires accessibility into the TargetScan context++ **SA** term:
for a seed-matched site it reads the accessibility of the **14-nt window ending 7 nt 3′ of the seed-match start**
(7mer-A1 decrements the start by 1), `log10`-transforms it, and min-max scales by the verbatim Agarwal-2015 SA
coefficients. `MiRnaAnalyzer` reads that value from the windowed API (`CalculateWindowedUnpairedProbabilities`, `W = 80`, `L = 40`, on the
sub-sequence around the site; only a site longer than `W` falls back to the whole-sequence quantity).
When the SA window does not fit the UTR, SA contributes 0 and is reported in `OmittedFeatures`. This is the SA input
consumed by [[mirna-target-site-prediction]]'s context++ scorer.

## Contract

`CalculateUnpairedProbabilities(rnaSequence, minLoopSize = 3, temperature = 310.15)` returns an
`UnpairedProbabilityResult`:

| Field | Type | Meaning |
|---|---|---|
| `PartitionFunction` | `double` | `Z` |
| `BasePairProbabilities` | `IReadOnlyDictionary<(int,int),double>` | `P(i,j)` for 0-based `i<j` (only `P>0`) |
| `UnpairedProbabilities` | `IReadOnlyList<double>` | `p_unpaired(i)`, one per position |
| `EnsembleFreeEnergy` | `double` | `−RT·ln Z` (kcal/mol) |

`CalculateRegionUnpairedProbability(...)` returns a single `double` — `P(window unpaired) ∈ [0,1]`
(`CalculateRegionOpeningEnergy` its `−RT·ln P`; 0 when `P = 1`; computed from `ln P`, so finite even when `P` is below the double
range). Sequences over 46340 nt → `ArgumentException`.
Coordinates are **0-based inclusive**. Inputs: `minLoopSize` clamped to ≥ 3 (NNDB steric floor);
`temperature` in absolute K, must be `> 0` and finite; the accessibility window (0-based inclusive end +
length > 0) must fit the sequence. DNA is accepted (`T` read as `U`), upper-cased internally.

## Invariants (test oracles)

- **INV-01** `Z ≥ 1` (`> 0` always) — the open chain (`E = 0`) always contributes `exp(0) = 1`.
- **INV-02** `P(i,j) ∈ [0,1]` — a ratio of a non-negative sub-sum to `Z`.
- **INV-03** `Σ_j P(i,j) ≤ 1` — at most one pair involves position `i` in any nested structure.
- **INV-04** `p_unpaired(i) = 1 − Σ_j P(i,j) ∈ [0,1]`.
- **INV-05** `ΔG_ensemble = −RT·ln Z ≤ MFE` — the MFE structure is one term in `Z`.
- **INV-06** region accessibility `Z_open/Z ∈ [0,1]` (`Z_open` sums a subset of `Z`).

## Worked example (`GAAAC`)

`GAAAC` can adopt only the open chain or the single hairpin closed by G(0)–C(4) over the 3-nt loop
`AAA` (Turner hairpin energy 5.4 kcal/mol; G–C ⇒ no terminal-AU penalty), with `RT = 0.6163207755`:

- `Z = 1 + exp(−5.4/RT) = 1.0001566226391072` (`RT = 1.98717·310.15/1000 = 0.6163207755`)
- `P(0,4) = exp(−5.4/RT)/Z = 0.00015659811229750914`
- `p_unpaired(0) = p_unpaired(4) = 0.9998434018877025`; `p_unpaired(2) = 1`
- `ΔG_ensemble ≈ −9.652×10⁻⁵ ≤ MFE = 0`
- `CalculateRegionUnpairedProbability("GAAAC", 4, 5) = 1/Z` (only the open chain leaves the whole
  window unpaired).

## Edge cases and scope

null / empty → `Z = 1`, no pairs, `ΔG = 0` (only the empty structure); too short to pair → `Z = 1`,
all bases unpaired; `temperature ≤ 0` → `ArgumentOutOfRangeException`; an accessibility window that
does not fit → `ArgumentOutOfRangeException` (a window in a too-short sequence returns `1.0`); the
SA window off the UTR end → SA = 0, listed in `OmittedFeatures`.

**Modelling assumptions / limitations** — a [[scientific-rigor|research-grade]] ensemble method.
Nearest-neighbour additivity of the Turner-2004 model (ensemble probabilities inherit any model
error); **pseudoknot-free** only (crossing pairs are excluded from `Z` and accessibility — no NN
ensemble model includes them, see [[rna-pseudoknot-detection]]); probabilities are
**temperature-specific** (a different `T` re-weights the ensemble); memory is `O(n²)`. The SA path of `MiRnaAnalyzer` uses the RNAplfold
sliding-window average (`W = 80`, `L = 40`). PCT (conservation) is not part of this capability.

## Relationships

It is the **`alternative_to` / ensemble counterpart** of the single-optimum
[[rna-minimum-free-energy-folding]] MFE folder over the *same* Turner-2004 model, and the
**accessibility-side companion** of [[rna-partition-function-mccaskill]] (one engine, two views). It
Boltzmann-weights the [[rna-free-energy-turner-model]] nearest-neighbour free-energy terms, builds
on the [[rna-base-pairing]] Watson-Crick + G-U wobble rule, and shares the pseudoknot-free nesting
convention with the whole RNA secondary-structure family. Its region-accessibility output is the SA
input that [[mirna-target-site-prediction]]'s TargetScan context++ scorer consumes.

**Update 2026-12 (B12).** The gap to ViennaRNA `pf()` / `pfl_fold` is proven to come from NNDB-only terms (single-nt bulge degeneracy, special-C bulge, special GU closure, all-C hairpin) plus ViennaRNA's smoothed 3'-end dangle; the engine equals brute-force enumeration with its own energies.
