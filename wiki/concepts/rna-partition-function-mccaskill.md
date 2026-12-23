---
type: concept
title: "RNA partition function (McCaskill algorithm — base-pair probabilities & ensemble free energy)"
tags: [rna, algorithm]
sources:
  - docs/algorithms/RnaStructure/RNA_Partition_Function.md
  - docs/Evidence/RNA-PARTITION-001-Evidence.md
  - docs/Validation/reports/RNA-PARTITION-001.md
source_commit: 06bbc2f83
created: 2026-07-10
updated: 2026-12-23
graph:
  relationships:
    - predicate: relates_to
      object: concept:test-unit-registry
      source: rna-partition-001-evidence
      evidence: "Test Unit ID: RNA-PARTITION-001 ... Algorithm: RNA Partition Function (McCaskill) and Boltzmann Structure Probability"
      confidence: high
      status: current
    - predicate: alternative_to
      object: concept:rna-minimum-free-energy-folding
      source: rna-partition-001-evidence
      evidence: "McCaskill 1990 computes 'the full equilibrium partition function for secondary structure and the probabilities of various substructures' over the whole ensemble of probable alternative structures; ViennaRNA pf_fold p(s)=e^(−βE(s))/Z is the Boltzmann-weighted ensemble counterpart of MFE folding (a single optimal structure) — same pseudoknot-free structure space, probabilistic vs single-optimum output"
      confidence: high
      status: current
    - predicate: depends_on
      object: concept:rna-free-energy-turner-model
      source: rna-partition-001-evidence
      evidence: "Z = Σ_P exp(−E(P)/RT) Boltzmann-weights structure free energies; ViennaRNA's default folding temperature is 37°C = 310.15 K, the Turner/NNDB standard (RT = 0.61626805 kcal/mol). The canonical McCaskill partition function consumes the Turner nearest-neighbour terms — and Seqeron's implementation now runs on the full Turner 2004 model (fixed-per-pair E_bp model removed)"
      confidence: medium
      status: current
---

# RNA partition function (McCaskill algorithm)

The **probabilistic / ensemble layer** of the RNA secondary-structure family (test unit
**RNA-PARTITION-001**): the **McCaskill (1990)** algorithm computing the equilibrium **partition
function `Z`**, the **base-pair binding probability** `P(i,j)` for every pair, and the **Boltzmann
probability of a given structure**. Where [[rna-minimum-free-energy-folding|MFE folding]] returns the
*single* lowest-energy fold, the partition function Boltzmann-weights and sums over the *whole*
ensemble of pseudoknot-free structures — it is the probabilistic counterpart of MFE. The record is
[[rna-partition-001-evidence]]; [[test-unit-registry]] tracks the unit and
[[algorithm-validation-evidence]] describes the artifact pattern.

## 1. What the algorithm does

Given an RNA sequence, McCaskill's recursion computes both the total partition function and every
base-pair probability in **O(n³) time and O(n²) space** (after bounding interior-loop size), over all
nested (pseudoknot-free) structures. The partition function is the Boltzmann-weighted sum

```
Z = Σ_P exp(−E(P)/RT)
```

over all admissible structures `P`, with `E(P)` the **Turner 2004 nearest-neighbour loop energy** (d2
dangles, the same `TurnerModel` evaluator the MFE folder and `CalculateFreeEnergy` use) — **not** a fixed
energy per pair; the fixed-`E_bp` teaching model was **removed** (it only duplicated the engine). The
engine is detailed in [[turner-mccaskill-partition-function]]; `temperature` (K) rescales every Turner
parameter with its enthalpy (ViennaRNA `RESCALE_dG`). Numerical range: the double pass uses the ViennaRNA
`pf_scale` factor derived from the MFE and is accepted only if every mathematically positive recursion value lies in
[1e−150, 1e140]; otherwise, and below 200 K, the same recursions run in extended-exponent arithmetic. A small
`p_unpaired(i)` is summed over the loops that can hold `i` rather than formed as `1 − Σ_j P(i,j)`.

## 2. Inside recursion (`Q` / `Q^b`)

The skeleton below is the *unit-weight* McCaskill decomposition (every pair weight 1, so `Z` counts
structures); the shipped engine runs the same unambiguous decomposition over the Turner loop grammar
(`V`, `WM1`, `WM`, `W`) — see [[turner-mccaskill-partition-function]] and the algorithm doc §2.2.

With `Q_ij := Z(P_ij)` the partition function of the sub-ensemble on `[i,j]`, and
`Q^b_ij := Z(P^b_ij)` the sub-ensemble of structures in which `(i,j)` **is** paired:

```
Q_ij = Q_{i,j-1} + Σ_{i≤k<j-m} Q_{i,k-1} · Q^b_{kj},   with Q_ij = 1 for i ≥ j − m
```

The **total partition function is `Z = Q_{1n}`**. Correctness follows from a **disjoint (unambiguous)
and independent** decomposition (MIT 18.417 slides): every structure is counted exactly once.

## 3. Base-pair probabilities need the OUTSIDE recursion

The Boltzmann probability of a structure is `Pr[P|S] = Z⁻¹ exp(−βE(P))` and of a pair is
`Pr[(i,j)|S] = Z⁻¹ Σ_{P∋(i,j)} exp(−βE(P))` (β = 1/RT). The correct McCaskill pair probability is

```
p_kl = Q^b_kl · O_kl / Z
```

where the **outside partition function** `O_kl` accumulates the ensemble *outside* the pair:

```
O_kl = Q_{1,k-1}·Q_{l+1,n} + Σ_{i<k, j>l, CanPair(i,j), j−i>m} w·Q_{i+1,k-1}·Q_{l+1,j-1}·O_ij,  w = exp(−βE_bp)
```

**Correction (crucial; shown on the unit-weight skeleton):** the external-only term `p^E_kl = (Q_{1,k-1}·Q^b_kl·Q_{l+1,n})/Z` is **wrong
for nestable pairs** — a pair that can be enclosed by another gets probability strictly larger than its
external term. E.g. `GGGAAACCC` P(2,6) = 6/20 = 0.30, not the external 1/20 = 0.05; `GGGGCCCC` P(1,5) =
3/16, not 1/16. The outside recursion matches Boltzmann-weighted brute-force enumeration to machine
precision (max error 3.3e-16); a prior "external term suffices" claim was a since-fixed bug. The
two-stage validation verdict is recorded in [[rna-partition-001-report]] — **Stage A
PASS-WITH-NOTES / Stage B FAIL → FIXED, State ✅ CLEAN** (the external-only base-pair-probability
defect was corrected to the outside recursion, docs corrected, strict nested-pair tests added;
`Z` and the Boltzmann structure probability were already correct; full suite 6596/0).

## 4. Worked oracles

Current ViennaRNA-checked example (algorithm doc §7.1): `GGGAAAACCC` → MFE structure `(((....)))`, MFE
−2.02, ensemble free energy −2.1535 (ViennaRNA `pf` −2.1529), `P(MFE)` 0.805, ensemble diversity 1.32.
`Z`, every `P(i,j)`, MFE and `P(MFE)` are also checked against exhaustive enumeration scored by
`CalculateFreeEnergy` (sequences ≤ 25 nt, INV-05). The tables below are the **historical flat-model
(`E_bp`) oracles** that fixed the outside-recursion defect; the structure-count invariants are now
verified by enumeration on the Turner model.

**Structure counting (flat model, `E_bp = 0`, min-loop m = 3, WC + GU pairing):**

| Sequence | `Z` (= # admissible structures) |
|----------|--------------------------------|
| `AAAA` | 1 (no canonical pair exists) |
| `GC` | 1 (only pair has j−i ≤ 3 → forbidden) |
| `GGGGCCCC` | 16 |
| `GGGAAACCC` | 20 |

Each derived two independent ways — a standalone `Q`/`Q^b` re-implementation **and** exhaustive
non-crossing base-disjoint subset enumeration.

**Base-pair probabilities** (`E_bp = 0`): `GGGGCCCC` P(0,7)=4/16, **P(1,5)=P(2,6)=3/16**; `GGGAAACCC`
**P(2,6)=6/20**, **P(1,7)=4/20**. **Weighted** (`E_bp = −1`, RT = 0.61626805): `GGGGCCCC` Z ≈
180.0183, P(1,5) = 0.31334323, P(0,7) = 0.45594238.

**Boltzmann structure probability** (closed form, R = 1.987 cal/(mol·K), T = 310.15 K, RT = 0.61626805
kcal/mol): `p = 1` when structure energy = ensemble energy; `E_struct = −5`, `E_ensemble = −6` →
`p = exp(−1/RT) = 0.196817…`.

## 5. Invariants and edge cases

- **`Z ≥ 1` always** — the empty structure always contributes weight 1 (`Q_ij = 1` base case); `Z = 1`
  for any sequence with no admissible pair.
- **Every base-pair probability ∈ [0,1]** and symmetric `P[i,j] = P[j,i]` (one orientation stored).
- **Per-base pairing sum ≤ 1** — `Σ_{(i,j): i=p or j=p} P(i,j) ≤ 1` (a base pairs with ≤ 1 partner);
  verified over 300 random sequences (max single-base sum 0.983).
- **Monotonicity (flat model)** — lowering `E_bp` strictly increased `Z`; today the invariants are `G ≤ MFE`, `P(MFE) = exp((G − E_mfe)/RT) ∈ (0,1]` and `P_unpaired(i) + Σ_j P(i,j) = 1`.
- **Minimum loop** — pairs with `j − k ≤ m` are forbidden (`Q^b = 0`), preventing sterically
  impossible hairpins; only Watson-Crick (A-U, G-C) and GU pairs contribute, all others `Q^b = 0`.

## 6. Implementation surface (RNA-PARTITION-001 primary spec)

The canonical per-algorithm spec (`docs/algorithms/RnaStructure/RNA_Partition_Function.md`,
Implementation Status **Production**, Turner 2004 d2, counterpart of ViennaRNA 2.7.2 `pf()`/`bpp()`/
`mfe()`/`pr_structure()`/`mean_bp_distance()`/`centroid()`) pins the entry points in
`RnaSecondaryStructure.PartitionFunction.cs` and `TurnerModel.cs`:

- **`CalculatePartitionFunction(string sequence, int minLoopSize = 3, double temperature = 310.15)`** —
  McCaskill inside+outside DP on the Turner model (the `basePairEnergy` argument is gone); returns a
  `PartitionFunctionResult`: `PartitionFunction` (`Z ≥ 1`, +∞ beyond the double range),
  `BasePairProbabilities` (**0-based**, `i < j`, only `P > 0`), `EnsembleFreeEnergy` (`−RT·ln Z`),
  `LogPartitionFunction`, `UnpairedProbabilities`, `MfeStructure`/`MfeFreeEnergy`/`MfeProbability`,
  `EnsembleDiversity`, `CentroidStructure`. `temperature` is absolute K (**must be > 0**, finite),
  `RT = 1.98717·10⁻³·T`.
- **`CalculateStructureProbability(double structureEnergy, double ensembleEnergy, double temperature)`** —
  scalar Boltzmann probability `exp(−βE_S)/exp(−βE_ens)` in **O(1)** (two exponentials).
- **`GenerateRandomRna(int, double)` / `GenerateRandomRna(int, Random, double)`** — random RNA
  generation; the seeded `Random` overload is deterministic (test/oracle support).

**DP mechanics.** Matrices are filled by **increasing interval length** so every dependency precedes
its cell; `Z = Q[0,n-1]` in 0-based indexing. Base-pair probabilities use the **full outside recursion**
(processed **outermost-first** so each enclosing `O[k,l]` is ready before it is consumed). The
**external-only** term was an earlier bug that under-reported nestable-pair probabilities — **corrected
2026-06-16** to the outside recursion (see §3, [[rna-partition-001-report]]).

**Preconditions / edge behaviour (no silent failure).** `null sequence` → `ArgumentNullException`;
`temperature ≤ 0`, NaN or ∞ → `ArgumentOutOfRangeException`; T → 0 → ground-state ensemble
(below 0.001 K that of 0.001 K: `G = MFE`, `P(MFE) = 1` for a unique ground state); more than 46340 nt →
`ArgumentException`; **empty sequence → `Z = 1`** with an empty probability
map (only the empty structure); `"AAAA"` (no admissible pair) → `Z = 1`; `"GC"` (span ≤ m only) → `Z = 1`.
The sequence is upper-cased internally, `T` is treated as `U`, and only A-U, G-C, and G-U pairs are
admissible (N / IUPAC / gaps never pair).

**Reuse / non-use decisions.** The implementation deliberately does **not** use the repository suffix
tree — this is a numerical DP over base-pairing Boltzmann weights, not a substring search, so the suffix
tree is **N/A**. Not implemented: pseudoknotted ensembles (out of scope, see [[rna-pseudoknot-prediction]])
and ViennaRNA's `SMOOTH()` dangle weights (≤ 0.017 kcal/mol per exterior end). The sibling unit
[[turner-mccaskill-partition-function]] covers the same engine's per-base unpaired probabilities and
RNAplfold-style region/windowed accessibility.

**Performance baseline.** Measured (Release, one thread, MFE + inside + outside): n = 200 0.2 s, 500
1.3 s, 1000 6.5 s, 2000 52 s (ViennaRNA 2.7.2: 0.9 / 4.6 / 29 s for 500 / 1000 / 2000); memory is nine
`n×n` double arrays ≈ 290 MB at n = 2000.

## 7. Scope, relationships, and assumptions

A [[scientific-rigor|research-grade]] ensemble method. It is the **Boltzmann-weighted counterpart** of
[[rna-minimum-free-energy-folding]] — same pseudoknot-free structure space, but a *probability
distribution over all structures* (partition function + pair probabilities) rather than one optimal
fold. It Boltzmann-weights the folding free energies of [[rna-free-energy-turner-model]] (the canonical
McCaskill/ViennaRNA partition function consumes the Turner nearest-neighbour terms; ViennaRNA's default
37 °C = 310.15 K is the Turner/NNDB standard). It builds on the [[rna-base-pairing]] Watson-Crick + G-U
wobble pairing rule and shares the pseudoknot-free nesting convention with the whole family.

**No energy-model simplification remains.** The earlier fixed per-pair `E_bp` (Freiburg teaching model)
simplification was **removed** in the B12 review: `Z` is computed on the full Turner 2004 nearest-neighbour
model, so `G ≤ MFE` and `P(MFE)` hold at every temperature. Two documented reference differences remain
(algorithm doc §5.4): ViennaRNA `pf()` weights exterior dangles with `SMOOTH()` (`G` differs ≤ 0.017 kcal/mol per
sequence end), and ViennaRNA's default parameter file rounds NNDB tables to 0.1 (`G` differs ≈ 0.1 mean /
0.5 max from `fc.pf()` with that file). At `T ≠ 37 °C` the MFE is not truncated to 0.01 as ViennaRNA's is.

**No source contradictions** — McCaskill 1990, the MIT 18.417 slides, the Freiburg teaching tool, and
ViennaRNA agree on the recurrence, the Boltzmann probability form, and the O(n³)/O(n²) complexity. The
only historical item is the corrected external-vs-outside base-pair-probability claim (fixed 2026-06-16).
