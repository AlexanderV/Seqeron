---
type: source
title: "Evidence: RNA-PKRECURSIVE-001 (Recursive pknotsRG pseudoknot prediction — multiple / nested knots)"
tags: [validation, rna]
doc_path: docs/Evidence/RNA-PKRECURSIVE-001-Evidence.md
sources:
  - docs/Evidence/RNA-PKRECURSIVE-001-Evidence.md
source_commit: 34cb07b19
ingested: 2026-07-10
created: 2026-07-10
updated: 2026-12-09
---

# Evidence: RNA-PKRECURSIVE-001

The validation-evidence artifact for test unit **RNA-PKRECURSIVE-001** — the **recursive-grammar
extension** of the canonical single-knot predictor: predict the energetically optimal RNA structure
that may contain **multiple** and **nested** pseudoknots (knots in the exterior loop, as multiloop branches, and inside knot loops), not just one. It is an
instance of the templated per-algorithm [[algorithm-validation-evidence|evidence artifact]] pattern;
the synthesizing concept is [[rna-pseudoknot-prediction]] (which this unit **enriches** — it is the
`PredictStructurePseudoknot` sibling `RnaSecondaryStructure` method that realizes the recursion the
single-knot unit explicitly did **not**). [[test-unit-registry]] tracks the unit.

This is the same **pknotsRG class** as [[rna-pkpredict-001-evidence|RNA-PKPREDICT-001]] — same energy
model, same 9.0 / 0.3 / 0.0 penalties, same canonization rules — but lifts the single-knot restriction:
it fills exactly the **PARTIAL-coverage gap** the single-knot evidence recorded.

## What "recursive" adds (the delta over RNA-PKPREDICT-001)

The pknotsRG grammar `knot = a ~~~ u ~~~ b ~~~ v ~~~ a' ~~~ w ~~~ b'` has three intervening loops
*u*, *v*, *w*. The single-knot predictor folds those loops **pseudoknot-free** (plain MFE). The
recursive class (Reeder & Giegerich 2004, verbatim) lets them "**fold internally in an arbitrary way,
including simple recursive pseudoknots**." The 2007 paper restates this and adds the whole-sequence
mechanism: the pseudoknot matrix value "**competes with values of unknotted foldings for the interval
(i, j)**" — per-interval competition is what lets the optimal structure carry **several** knots in
different regions and knots nested inside loops. Three realized capabilities:

1. **Recursion into loops** — a loop *u*/*v*/*w* may itself contain a further knot.
2. **Multiple knots** — the top level chains several knots along the sequence.
3. **Knot as a multiloop branch** (cost K + **pkml 6.0**) — a closed stem encloses a knot only through a multiloop with ≥ 2 components. *(The earlier "over-arching helix over a knotted interior"
   production is **not** part of the pknotsRG grammar and was removed.)*

## Sources (all as in RNA-PKPREDICT-001, re-used unchanged)

- **Reeder & Giegerich (2004)** *BMC Bioinformatics* 5:104 (rank 1, DOI 10.1186/1471-2105-5-104,
  PMC514697) — the recursive-class definition (loops fold internally including recursive knots),
  **O(n⁴) time / O(n²) space** (canonization reduces the independent boundaries from 8 → 4 versus
  Rivas & Eddy's O(n⁶)/O(n⁴)), the three canonization rules, and the penalties.
- **Reeder, Steffen & Giegerich (2007)** *Nucleic Acids Research* 35:W320 (rank 1, DOI
  10.1093/nar/gkm258, PMC1933184) — the per-interval **competition** with unknotted foldings and the
  restated recursive class (loops build secondary structure "including multiloops and pseudoknots").
- **pknotsRG reference source** `Energy.lhs` (rank 3, github.com/jensreeder/pknotsRG) — verbatim
  penalties **9.0 / 0.3 / 0.0**, same NN model for both helices, no extra per-pair penalty (unchanged
  from the single-knot unit).
- **Antczak et al. (2018)** *Bioinformatics* 34(8):1304 — the crossing condition `i < k < j < l`
  (`DetectPseudoknots`).

## Energy model and excluded classes

Energy is unchanged from the single-knot unit: the shared **Turner 2004** model for every nested term and both helices + **9.0** knot
initiation + **0.3** per unpaired loop / bridging / bulged nt + **0.0** per pair inside the knot + **6.0** for a knot as a multiloop branch. **Excluded** from this
canonical simple-recursive class (verbatim): "more complex knotted structures like **triple crossing
helices or kissing hairpins** are excluded"; also helices with more than a single 1-nt bulge (the relaxed class admits one per helix)
and chained / complex helix interactions.

## Review 2026-11-25 and audit WP-D — what changed

**Stage A.** The previous `RecursivePkFolder` was not the pknotsRG recursion: an anchored interval memo calling `CalculateMfeStructure` per interval (6.9 s at 80 nt), a third "enclosing helix over a knotted interior"
production that is not in `pknotsRG-mfe.lhs`, no knot as a multiloop branch (`pkml` +600, `Algebras.lhs`), the same energy omissions as RNA-PKPREDICT-001, and a duplicate knot scorer. The old "nested knot under an
A·U helix" datasets (`AAAAAAAAGGGGAACCCCAACCCCAAGGGGUUUUUUUU` −14.37 / single −13.05; the 80-nt two-clamped-knots −28.74 / −27.14) tested a class that is **not** pknotsRG's and were **replaced**. The recursive
mode is now the same `KnotLayer` engine with `NestedKnots = true`, on the shared `FillDp` / `TracebackMfe`, verified like the single-knot unit (0 energy differences in the recursive mode over 1 971 comparable
sequences + 2 multiloop-knot cases of 62–64 nt vs the ViennaRNA-primitive oracle; recursive strictly below single for **98 of 809** designed sequences, 95 comparable and all equal; helix rules re-aligned with the
compiled pknotsRG-mfe program in WP-D, relaxed 1-nt bulge default).

## Oracles (values from the ViennaRNA-primitive oracle)

| Case | Sequence | single | recursive |
|---|---|---|---|
| two knots side by side | `GGGGAACCCCAACCCCAAGGGGAAAGGGGAACCCCAACCCCAAGGGG` | −24.46 | **−27.52** (`((((..[[[[..))))..]]]]...((((..[[[[..))))..]]]]`) |
| two knots, different size | `CCGCUUGGAGUGCGGAAACUCCUUUCGGAAGCCGUCCGUACGGC` | −18.85 | **−22.38** |
| knot inside loop v | `GCCAGCGGCCUUACGGGAUAGGCAUACCCGGGCAACGC` | −11.56 | **−12.15** |
| knot as multiloop branch | `CGCCCGGGCAAGGCGGGAAACCGCCAAGCGGGAGCCCCCCCCCGCCUGGGGGCAAGCCCGGGCG` | −43.46 (= MFE) | **−46.66** |
| no knot pays off | `GGGGAAAACCCC` | −5.28 | −5.28 |

Plus the 27 rows of `PknotsRgOracleData` and the exhaustive equality "recursive = single-knot optimum for 11–16 nt".

## Invariants

- **MFE fallback bound:** recursive `FreeEnergy ≤ CalculateMfeStructure(seq).FreeEnergy` for any
  sequence — the plain MFE is always in the search set (verified 0 violations on the random sweep).
- **No spurious knot:** the 9 kcal/mol initiation penalty gates a knot only when its two crossing
  helices beat both the penalty and the best pseudoknot-free alternative **for that interval**; plain
  inputs report `HasPseudoknot == false`.
- **Validity:** every index in range, each position paired ≤ once, reported knots have ≥1 genuine
  crossing (`i<k<j<l`).
- **Edge cases:** null / empty / too-short → empty pseudoknot-free structure (parity with the
  single-knot method); DNA spelling (T→U) folds identically; `minLoopSize < 3` clamps to 3.

## Deviations and assumptions

The two earlier assumptions (PARTIAL coverage via an anchored scan + enclosing-helix production; engineered two-knot test cases) are **superseded**: the engine is the exact optimum of the full pknotsRG csr-PK grammar
(relaxed class by default) over the shared Turner 2004 model, O(n⁴) / O(n²). Out of the grammar: kissing hairpins, chained helices, larger bulges, and a knot directly enclosed by a single helix (interior loop).

**No source contradictions** — Reeder & Giegerich 2004/2007, the pknotsRG `Energy.lhs` source, and
Antczak 2018 agree on the recursive class, the 9.0 / 0.3 / 0.0 penalties, the same-NN-model helix
scoring, and the excluded complex classes. The only recorded items are the two PARTIAL / engineered
scope notes above.
