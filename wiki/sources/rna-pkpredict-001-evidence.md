---
type: source
title: "Evidence: RNA-PKPREDICT-001 (Pseudoknot structure prediction — canonical H-type, pknotsRG class)"
tags: [validation, rna]
doc_path: docs/Evidence/RNA-PKPREDICT-001-Evidence.md
sources:
  - docs/Evidence/RNA-PKPREDICT-001-Evidence.md
source_commit: 34cb07b19
ingested: 2026-07-10
created: 2026-07-10
updated: 2026-12-09
---

# Evidence: RNA-PKPREDICT-001

The validation-evidence artifact for test unit **RNA-PKPREDICT-001** — **pseudoknot structure
prediction** of the canonical **H-type** (pknotsRG class): predict the energetically optimal RNA
secondary structure that may contain a single simple recursive pseudoknot (two crossing helices).
It is one instance of the templated per-algorithm [[algorithm-validation-evidence|evidence artifact]]
pattern; the synthesizing concept is [[rna-pseudoknot-prediction]]. [[test-unit-registry]] tracks the
unit.

This is the **crossing-helix layer** of the RNA secondary-structure family — it goes **beyond** the
nested (pseudoknot-free) structure space of [[rna-minimum-free-energy-folding|MFE folding]] and
[[rna-partition-function-mccaskill|the McCaskill ensemble]], both of which enumerate only non-crossing
folds. A pseudoknot is exactly a pair of **crossing** helices that no nested predictor can represent.

## What this file records

- **Algorithm:** canonical **simple recursive pseudoknot** prediction — "two crossing helices with
  three intervening loops" (Reeder & Giegerich 2004, pknotsRG). The grammar motif is
  `knot = a ~~~ u ~~~ b ~~~ v ~~~ a' ~~~ w ~~~ b'`: segment *a* pairs with *a'*, *b* with *b'*, and
  *u*/*v*/*w* are the three loops separating the helices (each can fold internally). Full pknotsRG is
  **O(n⁴) time, O(n²) space**.

- **Authoritative sources:**
  - **Reeder & Giegerich (2004)** *BMC Bioinformatics* 5:104 (rank 1, DOI 10.1186/1471-2105-5-104,
    PMC514697) — the pknotsRG algorithm: canonical simple recursive pseudoknots, O(n⁴)/O(n²), the
    canonization rules, and the pseudoknot penalties.
  - **pknotsRG reference source** `Energy.lhs` / `Foldingspace.lhs` (rank 3, github.com/jensreeder/
    pknotsRG) — verbatim penalties and the confirmation that helices use the **same** Turner NN model
    as nested structures with **no** extra per-base-pair penalty inside the knot.
  - **Wikipedia — Pseudoknot** (rank 4, cites Rivas & Eddy 1999) — the H-type 5'→3' order and
    two-layer `()`/`[]` annotation.
  - **RCSB PDB 437D / Su et al. (1999)** *Nat Struct Biol* 6(3):285 (rank 1–5) — the BWYV
    frameshifting pseudoknot (28-nt real H-type) whose tertiary stabilization sits **outside** the NN
    secondary-structure model.
  - **Antczak et al. (2018)** *Bioinformatics* 34(8):1304 — the crossing condition `i < k < j < l`.

- **Energy model (sourced, not invented):** every nested term is the shared Turner 2004 `TurnerModel` (d2, temperature rescaling) — helices, closed stems, d2 exterior / inner-pair end terms (the pknotsRG
  1999 dangle / `ul` / coaxial terms are *not* used) — plus pseudoknot-specific penalties verbatim from `Energy.lhs` / `Algebras.lhs`: **pkinit 9.0**, **npp 0.3** per unpaired nucleotide (loops, the 3 bridging nt and each
  bulged nt), **pbp 0.0**, and for the recursive mode **pkml 6.0** (knot as a multiloop branch). Sourced pknotsRG penalties:
  - **pseudoknot initiation** (creating a new pseudoknot): **9.0 kcal/mol** (Reeder & Giegerich
    "setting this value to 9 kcal/mole performs better").
  - **unpaired nucleotide inside a pseudoknot loop:** **0.3 kcal/mol** each.
  - **base pair inside the pseudoknot:** **0.0** (no extra per-pair penalty; scored with the same NN
    model as nested pairs).

- **Canonization rules (define the class; revised 2026-12-03 against the compiled pknotsRG-mfe program):**
  1. Paper: both strands of a helix have equal length, no bulges (csr-PK). The program is "slightly more general": pknotsRG-mfe also admits **one 1-nt bulge per helix**
     ("relaxed csr-PK", 146/212 = 68 % of PseudoBase knots in the paper's count) — on by default here (`relaxedHelices`).
  2. Paper: facing helices have **maximal extent**. Program (`stack'` … `emin`): the **minimum-energy** bulge-free helix of an outer pair (≥ 2 pairs, innermost pair encloses ≥ 3 nt; ties: the longest).
  3. Where helix *b* would overlap *a′* it is cut back (`getbeta`, including the bulge cases); a candidate whose w′ would be negative is discarded; one nt after *a* and two nt before *b′* stay unpaired.

- **H-type geometry (Wikipedia / Rivas & Eddy):** 5'→3' order stem1-5' → loop1 → stem2-5' → loop2 →
  stem1-3' → loop3 → stem2-3'; half of one stem is intercalated between the two halves of the other,
  producing the crossing arrangement written as a **two-layer** dot-bracket (`()` + `[]`).

## Oracles and datasets

- **Designed canonical H-type (fully derivable; oracle value −13.56 kcal/mol, plain MFE −7.84 — the earlier −8.76 omitted the bridging nt, helix-end terms and loop exteriors):** `GGGGAACCCCAACCCCAAGGGG` (22 nt) — layout
  S1a=`GGGG`[0–3] · L1=`AA` · S2a=`CCCC`[6–9] · L2=`AA` · S1b=`CCCC`[12–15] · L3=`AA` ·
  S2b=`GGGG`[18–21]. Stem 1 = (0,15)(1,14)(2,13)(3,12) four G·C; stem 2 = (6,21)(7,20)(8,19)(9,18)
  four C·G. Crossing check: S2a (6–9) lies inside S1's span (0–15), S2b (18–21) lies outside →
  `i<k<j<l`. Two-layer dot-bracket **`((((..[[[[..))))..]]]]`**; pseudoknot ΔG strictly below the
  plain-MFE ΔG of the same sequence (knot accepted).
- **Plain hairpin (no spurious pseudoknot):** `GGGGAAAACCCC` → `HasPseudoknot == false`; returned
  structure and ΔG equal the plain MFE `((((....))))`.
- **BWYV real knot (documented limit):** `GGCGCGGCACCGUCCGCGGAACAAACGG` (28 nt, PDB 437D). With the corrected full model the optimum **does** contain a knot (S1 = 5 bp, S2 = 4 bp, ΔG −10.51
  vs −7.90 for the pseudoknot-free MFE) — the earlier "NN optimum is the hairpin" held only because the old knot energy omitted terms; the published crystal pairing (tertiary-stabilized: minor-groove
  triplex, ion coordination) was **not compared**. A limit of all NN-only pseudoknot predictors, prevents over-claiming.
- **Bulged / flanked oracles:** `CCGAGCAACCGUAGGACUCGCCUCCACGGUA` relaxed −12.91 (`.((((..[[[[[.[[[))))..]]]]]]]].`, 1-nt bulge in helix *b*) vs strict −9.42 (= plain MFE);
  `GGGCGAAAGCCCAAGGGGAACCCCAACCCCAAGGGG` −21.70 (hairpin + knot; before the fix: no knot, −15.98, knot-only −8.76 vs MFE −15.98).

## Invariants and edge cases

- **MFE fallback bound:** for any sequence, `FreeEnergy ≤ CalculateMfeStructure(seq).FreeEnergy` — the
  predictor never returns a structure worse than the plain MFE (the always-available baseline).
- **No spurious knot:** the 9 kcal/mol initiation penalty exists so a pseudoknot is reported only when
  the two crossing helices' stabilization outweighs both the penalty and the best pseudoknot-free
  alternative. When a nested structure is more stable, `HasPseudoknot == false`.
- **Validity when a knot is returned:** every index in range, each position paired at most once, and
  `DetectPseudoknots` finds ≥1 genuine crossing (`i<k<j<l`, Antczak 2018; canonization rule 1).
- **Null / empty / too-short → empty pseudoknot-free structure** (no pairs, all dots, ΔG 0) — contract
  parity with `CalculateMfeStructure`.
- **DNA input** (T read as U) folds identically to the RNA spelling (module parity, COULD-test).

## Review 2026-11-25 and audit round 1 WP-D (2026-12-03)

**Stage A findings.** The old code folded only the span [i, r] of the knot (flanks 5′ of *a* and 3′ of *b′* unfolded and unscored: knot-only −8.76 vs MFE −15.98 → "no knot"; with the hairpin folded
−21.70); the knot energy omitted the three bridging nucleotides, helix-end terms and loop exteriors; the search space was narrower than pknotsRG's (loops v, w ≥ 1 vs v ≥ 0, w ≥ 2; overlapping maximal
helices discarded instead of cut back by rule 3); the "O(n³)" complexity claim was wrong (four free boundaries → O(n⁴)). **Stage B.** A Python oracle built from ViennaRNA 2.7.2 primitives (`E_Hairpin`,
`E_IntLoop`, `E_MLstem`, `E_ExtLoop`) with explicit enumeration of knots: **1 971 comparable sequences, 0 energy differences** (≤ 0.005; 2 explained 1-nt-bulge NNDB terms; 106 excluded), 386 of 809 designed
sequences carry a knot; exhaustive in-tree enumeration (`PknotsRgBruteForce`) = DP to 0.006 on 70 sequences of 11–16 nt; old code missed a knot on 28 of the first 120 designed sequences. Audit WP-D: the
compiled **pknotsRG-mfe program** (GHC 9.4.7) with the energy model reduced to the helix decisions equals a literal Python port of `stack'`, `stack`, `getbeta`, `pknot` on **3 600 sequences (0.00)**; ≈ 3 900
comparable sequences of 11–64 nt vs the ViennaRNA-primitive oracle, relaxed and strict: 0 differences. Seven documented deviations from pknotsRG (Turner 2004 vs 1999 parameters, uniform d2 ends, no `emptymid`,
cut-back energy = energy of the returned pairs, GGUC/CUGG three-stack …) are tabulated in the algorithm doc §5.3. MCP tool `rna_pseudoknot_structure`.

## Deviations and assumptions

1. **The former PARTIAL-coverage deviation is closed.** The single-knot unit is the exact optimum of the pknotsRG-mfe search space with **at most one knot** (loops fold pseudoknot-free); the recursive
   sibling [[rna-pkrecursive-001-evidence]] lifts the limit on the same engine. Remaining boundaries: classes outside relaxed csr-PK (kissing hairpins, larger bulges, chained helices) are not generated,
   and tertiary-stabilised knots are not recovered as the crystal pairing.

**No source contradictions** — Reeder & Giegerich 2004, the pknotsRG `Energy.lhs` reference source,
the Wikipedia/Rivas & Eddy H-type geometry, and the BWYV structural record agree on the canonical
class, the 9.0 / 0.3 / 0.0 penalties, the same-NN-model helix scoring, and the documented
tertiary-stabilization limit; the paper-vs-program helix-rule differences (minimum-energy vs maximal helices, relaxed bulge) are recorded above.
