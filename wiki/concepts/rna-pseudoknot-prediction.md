---
type: concept
title: "RNA pseudoknot prediction (canonical H-type, pknotsRG class)"
tags: [rna, algorithm]
sources:
  - docs/algorithms/RnaStructure/Pseudoknot_Prediction.md
  - docs/algorithms/RnaStructure/Pseudoknot_Prediction_Recursive.md
  - docs/Evidence/RNA-PKPREDICT-001-Evidence.md
  - docs/Evidence/RNA-PKRECURSIVE-001-Evidence.md
  - docs/Evidence/RNA-PSEUDOKNOT-001-Evidence.md
source_commit: 06bbc2f83
created: 2026-07-10
updated: 2026-12-23
graph:
  relationships:
    - predicate: relates_to
      object: concept:test-unit-registry
      source: rna-pkpredict-001-evidence
      evidence: "Test Unit ID: RNA-PKPREDICT-001 ... Algorithm: Pseudoknot Structure Prediction (canonical H-type, pknotsRG class)"
      confidence: high
      status: current
    - predicate: depends_on
      object: concept:rna-free-energy-turner-model
      source: rna-pkpredict-001-evidence
      evidence: "Energy model: Turner nearest-neighbour stacking for both pseudoknot helices, plus dangling/coaxial terms; pknotsRG Energy.lhs confirms helices use the SAME nearest-neighbour model as nested structures with no extra per-base-pair penalty (base pair inside pseudoknot: 0.0)"
      confidence: high
      status: current
    - predicate: depends_on
      object: concept:rna-minimum-free-energy-folding
      source: rna-pkpredict-001-evidence
      evidence: "Loops u/v/w fold with the existing pseudoknot-free MFE (CalculateMinimumFreeEnergy); invariant FreeEnergy ≤ CalculateMfeStructure(seq).FreeEnergy — the plain MFE is the always-available fallback baseline the predictor never underperforms"
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:rna-dot-bracket-notation
      source: rna-pkpredict-001-evidence
      evidence: "Designed canonical H-type sequence recovers the two-layer dot-bracket ((((..[[[[..))))..]]]] — crossing helices written with two independent bracket families"
      confidence: high
      status: current
---

# RNA pseudoknot prediction (canonical H-type, pknotsRG class)

The **crossing-helix layer** of the RNA secondary-structure family (test unit **RNA-PKPREDICT-001**):
predict the energetically optimal fold that may contain a single **pseudoknot** — two helices whose
base pairs **cross** (`i < k < j < l`, Antczak 2018). This is the one structural feature that every
**nested** predictor in the family is definitionally blind to: [[rna-minimum-free-energy-folding|MFE
folding]] and the [[rna-partition-function-mccaskill|McCaskill ensemble]] both enumerate only
**non-crossing** structures. Two test units realize this class: the **single**-knot predictor
`PredictStructurePseudoknot` (record [[rna-pkpredict-001-evidence]]) and its **recursive** extension
(record [[rna-pkrecursive-001-evidence]]) that composes **multiple / nested** knots
in one structure (§6). Both are **one exact engine** — the pknotsRG dynamic programme (O(n⁴) / O(n²)) hooked into the
shared Zuker `FillDp` / `TracebackMfe`; the recursive entry point only lifts the one-knot limit. MCP: `rna_pseudoknot_structure`
(`allowNestedKnots`). [[test-unit-registry]] tracks the units and [[algorithm-validation-evidence]]
describes the artifact pattern.

## 1. What a pseudoknot is (H-type geometry)

A **canonical simple recursive pseudoknot** (Reeder & Giegerich 2004) is "two crossing helices with
three intervening loops." In the standard **H-type** 5'→3' order (Rivas & Eddy 1999, via Wikipedia):

```
stem1-5' → loop1 → stem2-5' → loop2 → stem1-3' → loop3 → stem2-3'
```

Half of one stem is intercalated between the two halves of the other — that is what makes the pairs
cross. Written in [[rna-dot-bracket-notation|dot-bracket]] this needs a **two-layer** annotation,
using two independent bracket families: e.g. `((((..[[[[..))))..]]]]` — the `()` helix and the `[]`
helix interleave rather than nest. (A single-family notation cannot express a crossing; this is the
motivating example for WUSS's independent pairing systems.)

The pknotsRG grammar names the segments
`knot = a ~~~ u ~~~ b ~~~ v ~~~ a' ~~~ w ~~~ b'`: helix strand *a* pairs with *a'*, *b* with *b'*, and
*u*/*v*/*w* are the three separating loops (each may fold internally).

## 2. The canonical class (search space)

pknotsRG restricts the search to a **canonical** subclass (csr-PK), which is what makes the **exact** optimum
computable in **O(n⁴) time, O(n²) space** rather than the NP-hard general problem (general DPs are O(n⁶), Rivas & Eddy 1999).
The implementation follows the **pknotsRG-mfe program** (`Algebras.lhs`, `pknotsRG-mfe.lhs`), not only the paper text:

1. **Helices of ≥ 2 pairs, minimum energy:** of all bulge-free helices at an outer pair the one of *minimum energy*
   (`stack'`; ties: the longest) — this differs from the paper's "maximal extent" when an extension raises the energy.
2. **Relaxed class by default** (`relaxedHelices = true`, as pknotsRG-mfe): each helix may also carry **one 1-nt bulge**;
   `false` gives the strict bulge-free csr-PK (relaxed ≤ strict).
3. **`getbeta` cut-back:** where helix *b* would overlap *a′* its 5′ strand is cut back; bridging nucleotides (1 + 2) stay
   unpaired and *v* may be empty.

The former "maximal helix / fixed overlap boundary" enumeration and the "relaxed bulges not implemented" gap were
**closed** (2026-12-03). Out of the class: kissing hairpins, chained helices, larger bulges / interior loops, and a knot
directly enclosed by a single helix (interior loop).

## 3. Energy model and penalties (sourced verbatim)

Both pseudoknot helices are scored with the **same** [[rna-free-energy-turner-model|Turner 2004
nearest-neighbour model]] as nested structures — the pknotsRG `Energy.lhs` reference source confirms
there is **no** extra per-base-pair penalty inside the knot. The pseudoknot-specific terms
(`Energy.lhs`, kcal/mol) are:

| Term | Value | Meaning |
|------|-------|---------|
| Pseudoknot initiation | **9.0** | "creating a new pseudoknot" — the destabilizing entry cost |
| Unpaired loop nucleotide | **0.3** | each unpaired nt inside a pseudoknot loop, the 3 bridging nt and each bulged nt |
| Base pair inside pseudoknot | **0.0** | no extra penalty; scored by the NN model |
| Knot as a multiloop branch (recursive only) | **6.0** | pknotsRG `pkml`, instead of the branch term |

Every nested term (hairpin / interior / multiloop closings, exterior stems, d2 terminal mismatches, temperature rescaling) is
the shared `TurnerModel` (Turner 2004, ViennaRNA `-d2`); the pseudoknot constants do not rescale with `temperature`. Documented
deviations from pknotsRG (Turner 2004 instead of 1999 parameters, uniform d2 ends instead of `ul`/dangle terms, no `emptymid`
coaxial term, reported energy = energy of the returned pairs rather than the program's `stack_wb` quirk) are tabulated in the
algorithm doc §5.3.

The **9.0 kcal/mol initiation penalty is the anti-spurious-knot gate:** a pseudoknot is reported only
when the two crossing helices' stabilization outweighs both this penalty **and** the best
pseudoknot-free alternative. Reeder & Giegerich chose 9.0 empirically ("performs better").

## 4. Invariants and oracles

- **INV (MFE fallback bound):** `FreeEnergy ≤ CalculateMfeStructure(seq).FreeEnergy` — the plain
  [[rna-minimum-free-energy-folding|MFE fold]] is always in the search set, so the predictor never
  returns a worse structure.
- **INV (no spurious knot):** when a nested structure is more stable, `HasPseudoknot == false` and the
  output equals the plain MFE.
- **INV (validity):** when a knot is returned, every index is in range, each position is paired at
  most once, and `DetectPseudoknots` finds ≥1 genuine crossing (`i<k<j<l`). That crossing check is the
  standalone [[rna-pseudoknot-detection|pseudoknot-detection]] primitive (RNA-PSEUDOKNOT-001) — a pure
  O(n²) scan over a given base-pair set, the analysis-side sibling of this energy-driven predictor.
- **Designed H-type oracle:** `GGGGAACCCCAACCCCAAGGGG` (22 nt) → `HasPseudoknot==true`, stem 1
  (0,15)(1,14)(2,13)(3,12) + stem 2 (6,21)(7,20)(8,19)(9,18), two-layer dot-bracket
  `((((..[[[[..))))..]]]]`, ΔG **−13.56** (plain MFE −7.84). Bulged oracle
  `CCGAGCAACCGUAGGACUCGCCUCCACGGUA` → −12.91 relaxed (1-nt bulge in helix *b*) vs −9.42 strict (= plain MFE).
- **INV-PK-05:** recursive ≤ single ≤ MFE and relaxed ≤ strict (each is the optimum of a larger space).
- **Plain hairpin oracle:** `GGGGAAAACCCC` → `HasPseudoknot==false`, structure/ΔG equal MFE
  `((((....))))`.
- **Empty / null / too-short →** empty pseudoknot-free structure (no pairs, ΔG 0), parity with
  `CalculateMfeStructure`. DNA input (T→U) folds identically.

## 5. Scope, limitations, and relationships

A [[scientific-rigor|research-grade]] predictor — the **exact optimum** of the pknotsRG-mfe search space (relaxed csr-PK, min-energy
helices) over the shared Turner 2004 model, never worse than `CalculateMfeStructure`. Verification (algorithm doc §5.2): the compiled
pknotsRG-mfe program with the helix-decision energy model equals a literal Python port on 3 600 sequences (0.00); an independent
ViennaRNA 2.7.2-primitive oracle agrees on ≈ 3 900 comparable sequences of 11–64 nt (0 differences, both modes); in-tree exhaustive
enumeration (`PknotsRgBruteForce`) equals the DP to 0.006. Boundaries (neither an invented parameter):

1. **Class limits.** Knot classes outside relaxed csr-PK (§2) are never returned; the shortest knot is **11 nt**; sequences
   ≳ 500 nt are slow (O(n⁴)). Pseudoknot energy *constants* differ in model (Turner 2004 vs pknotsRG's 1999 set), so
   numbers are not comparable with pknotsRG output.
2. **Tertiary-stabilized knots are not recovered.** Real knots such as the **BWYV** frameshifting
   pseudoknot (PDB 437D, `GGCGCGGCACCGUCCGCGGAACAAACGG`) are held together by minor-groove triplexes
   and Mg²⁺ coordination — outside the secondary-structure NN model. The predictor reports S1 = 5 bp / S2 = 4 bp, ΔG −10.51
   (plain MFE −7.90); the published crystal pairing was not compared. A documented limit of all NN-only predictors.

Within the family this unit **depends on** [[rna-free-energy-turner-model]] (both helices are scored
with its Turner terms) and on [[rna-minimum-free-energy-folding]] (the plain MFE is the fallback
baseline and folds the internal loops); it emits a two-layer [[rna-dot-bracket-notation]] structure
and builds on the [[rna-base-pairing]] Watson-Crick + G-U wobble rule. It is the crossing-structure
complement of the nested [[rna-minimum-free-energy-folding|MFE folder]] and
[[rna-partition-function-mccaskill|McCaskill ensemble]]. **No source contradictions** — Reeder &
Giegerich 2004/2007, the pknotsRG `Energy.lhs` source, the Wikipedia/Rivas & Eddy H-type geometry, the
BWYV structural record, and Antczak 2018's crossing condition are mutually consistent.

## 5a. Implementation surface (RNA-PKPREDICT-001 primary spec)

`RnaSecondaryStructure.PredictStructurePseudoknot(string rnaSequence, int minLoopSize = 3, double temperature = 310.15,
bool relaxedHelices = true)` (`RnaSecondaryStructure.Pseudoknot.cs`, status **Implemented — exact optimum**; `minLoopSize` clamped
to ≥ 3) returns a **`PseudoknotStructure`**: `Sequence` (upper-cased, T→U), `DotBracket` rendered by the single shared
`ToDotBracket` (ViennaRNA `vrna_db_from_ptable` families: crossing helices on `[]`, `{}`, …), `BasePairs` as 0-based `(5'<3')`
tuples sorted by 5′ position, `FreeEnergy` (0.01-rounded at 37 °C) and `HasPseudoknot` (⇔ the pair set has a crossing pair). At most
**one** knot, standing in the exterior loop; its loops u′/v/w′ fold pseudoknot-free.

The earlier stem-start enumeration with `MaxHelixLength` / `EvaluateHType` / `ScoreLoop` helpers is **gone**. A `KnotLayer` is hooked
into the shared `FillDp` / `TracebackMfe` (no second energy engine): per interval `[i,j]`, after `V(i,j)`, `K(i,j)` minimises over
the free boundaries (k, l) and the ≤ 2 helix candidates of *a* and of *b* the knot energy

`9.0 + 3·0.3 + E(a) + E(b) + 0.3·(bulged nt) + C(u′) + C(v) + C(w′) + exterior / inner d2 end terms`,

where `C` is the best loop *segment* (closed stems plus 0.3 per unpaired nt). Time **O(n⁴)** (four free boundaries × ≤ 4 helix-candidate
pairs; ≈ 0.5 s at n = 200 in Debug), space O(n²). No suffix tree (thermodynamic DP, not exact-match search). Null / empty input →
empty structure (ΔG 0); more than 46340 nt → `ArgumentException`; an optional `CancellationToken` is honoured; n < 11 → plain MFE; a knot is reported only when it lowers ΔG (ties prefer the pseudoknot-free option).

## 6. Recursive extension — multiple / nested knots (RNA-PKRECURSIVE-001)

The **recursive** unit ([[rna-pkrecursive-001-evidence]]) is the *same engine, energy model and verification* with the
single-knot restriction removed (`KnotLayer` with `NestedKnots = true`): several knots side by side in the exterior loop, knots as
branches of multiloops (cost K + 6.0), and knots inside the loops u′/v/w′ of other knots. Reeder & Giegerich 2004 define the class
("the unpaired strands … fold internally in an arbitrary way, including simple recursive pseudoknots"); the 2007 paper supplies the
whole-sequence mechanism (the pseudoknot value "competes with values of unknotted foldings for the interval"). Interval tables
`K`, `C` (segment: `0.3 + C(i+1,j)` | stem `V + Ext` | knot `K + 6.0`), `WM ∋ K + 6.0`, `W(j) ∋ W(p−1) + K(p,j)`; every entry depends
on strictly smaller intervals, so it is a finite DP, O(n⁴) / O(n²).

The **former** memoised `RecursivePkFolder` (interval memo calling `CalculateMfeStructure`, anchored left knots, an
"over-arching helix over a knotted interior" production that is **not** part of the pknotsRG grammar, no multiloop knots, 6.9 s at
80 nt) and its duplicate scorers were **replaced**; the old over-arching oracle (`AAAAAAAAGGGGAACCCCAACCCCAAGGGGUUUUUUUU`, −14.37) belongs
to that removed model and no longer defines the class. Oracle-verified examples (ViennaRNA-primitive implementation of the grammar):

| Sequence | single | recursive | adds |
|---|---|---|---|
| `GGGGAACCCCAACCCCAAGGGGAAAGGGGAACCCCAACCCCAAGGGG` | −24.46 | **−27.52** | two knots side by side |
| `GCCAGCGGCCUUACGGGAUAGGCAUACCCGGGCAACGC` | −11.56 | **−12.15** | a knot in loop v of another knot |
| `CGCCCGGGCAAGGCGGGAAACCGCCAAGCGGGAGCCCCCCCCCGCCUGGGGGCAAGCCCGGGCG` | −43.46 (= MFE) | **−46.66** | a knot as a multiloop branch (6.0) |

Among 809 designed sequences the recursive optimum is strictly below the single-knot optimum for 98; all 95 oracle-comparable ones
agree to 0.00. Signature `PredictStructurePseudoknotRecursive(string, int minLoopSize = 3, double temperature = 310.15, bool
relaxedHelices = true)` returns the same `PseudoknotStructure`; `relaxedHelices = false` restricts to strict csr-PK. Outside the
grammar: kissing hairpins, chained helices, a knot directly enclosed by one helix (interior loop). Layer-wise / crossing analysis of
the result is [[rna-pseudoknot-detection]] (`DetectPseudoknots`, `AssignPseudoknotOrders`).ZZZEND