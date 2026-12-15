---
type: source
title: "Evidence: RNA-STRUCT-001 (Secondary Structure Prediction — Zuker MFE traceback + stem-loop candidates)"
tags: [validation, rna]
doc_path: docs/Evidence/RNA-STRUCT-001-Evidence.md
sources:
  - docs/Evidence/RNA-STRUCT-001-Evidence.md
source_commit: 34cb07b19
ingested: 2026-07-10
created: 2026-07-10
updated: 2026-12-09
---

# Evidence: RNA-STRUCT-001

The validation-evidence artifact for test unit **RNA-STRUCT-001** — **Secondary Structure Prediction**
(area `RnaStructure`): the **top-level structure-prediction umbrella** on `RnaSecondaryStructure` whose
canonical methods are `CalculateMfeStructure` / `PredictStructureMfe` (the **Zuker–Stiegler V/WM/W recursion over the Turner 2004
loop decomposition, kcal/mol, with traceback**) and `PredictStructure` (stem-loop-candidate prediction), plus **dot-bracket I/O conversion**
(`ToDotBracket(length, pairs)` / `ParseDotBracket`). The earlier `Predict` / `PredictWithConstraints` / `FromDotBracket` Nussinov surface is superseded. It is one instance of the templated per-algorithm
[[algorithm-validation-evidence|evidence artifact]] pattern; the synthesizing concept is
[[rna-secondary-structure-prediction]]. [[test-unit-registry]] tracks the unit.

## Relationship to RNA-MFE-001 (naming correction)

This is a **distinct sibling** of [[rna-minimum-free-energy-folding|RNA-MFE-001]], **not** an alias.
Prior RNA ingests, before this artifact was ingested, assumed the generic id *RNA-STRUCT-001* denoted
the same folder as RNA-MFE-001. The now-ingested artifact shows otherwise: RNA-STRUCT-001's headline
algorithm was once described as **Nussinov base-pair maximization** (`Predict`); the current artifact documents the **Turner-2004
kcal/mol Zuker–Stiegler recursion** with traceback, while RNA-MFE-001 owns the scalar optimum
(`CalculateMinimumFreeEnergy`). Both units exercise the same `RnaSecondaryStructure`
class and share its Zuker MFE machinery: **deviation D5** of *this* artifact added
`CalculateMfeStructure` / `PredictStructureMfe` (a Zuker–Stiegler traceback over the same V/W/WM
matrices as the scalar MFE), and `PredictStructure` is now the exact exterior-loop recursion over stem-loop candidates.
So the two ids are **two test units in one area**, exercising overlapping code, with different headline
algorithms — not two names for one unit.

## What this file records

- **Algorithm(s):**
  - **Zuker–Stiegler V/WM/W recursion** over the Turner 2004 loop decomposition (kcal/mol), ViennaRNA 2.7.2 d2 dangle model and interior-loop rules
    (Evidence §12); O(n³) time (MAXLOOP = 30), O(n²) space. *(Replaces the earlier Nussinov & Jacobson 1980 weighted-pair model — WC −2.0 / wobble −1.0,
    "relative stability, not physical energy" — which survives only as background.)*
  - **Stem-loop energy model:** Turner 2004 nearest-neighbor stacking (NNDB), terminal AU/GU penalty
    (+0.45 per helix end), hairpin-loop initiation (3–30 from NNDB, Jacobson–Stockmayer beyond 30), special
    tri/tetra/hexaloop total-energy overrides, first-mismatch bonuses (UU/GA −0.9, GG −0.8), all-C loop
    penalty (+1.5 for 3 nt, 0.3n+1.6 for n>3).
  - **Zuker traceback** (`CalculateMfeStructure` / `PredictStructureMfe`, deviation D5) — the reconstructed structure's energy equals
    `CalculateMinimumFreeEnergy` for the same input. Pseudoknotted optima remain excluded (pseudoknot-free by construction).

- **Method coverage:** `CalculateMfeStructure` / `PredictStructureMfe` (canonical, Zuker MFE structure), `PredictStructure(sequence)` (stem-loop-candidate
  prediction, exterior-loop DP), `ToDotBracket(length, pairs)` (notation output), `ParseDotBracket(notation)` (notation input).

- **Authoritative sources:** Nussinov & Jacobson 1980 (*PNAS* 77(11):6309, original O(n³) base-pair-max
  DP); Zuker & Stiegler 1981 (*NAR* 9(1):133, MFE + W/V matrices + traceback); MIT 6.047 Lecture 08
  (Washietl 2012 — explicit Zuker F/C/M/M¹ recurrences, `F_ij = min{F_{i+1,j}, min_k C_ik + F_{k+1,j}}`,
  `C_ij = min{hairpin, interior, multiloop}`); Turner 2004 / NNDB (nearest-neighbor parameters);
  Mathews et al. 2004 (*PNAS* 101(19):7287, chemical-modification/constraint DP); Wikipedia (Nucleic
  acid structure prediction, Nussinov algorithm, Nucleic acid secondary structure). Secondary: Rosetta
  Code, ViennaRNA docs, MFOLD server.

- **Structural motifs classified:** stem (helix), hairpin loop, internal loop, bulge, multi-loop
  (junction), pseudoknot (crossing pairs — detection only, not predicted).

- **Reference oracles:**
  - Simple hairpin `GGGGAAAACCCC` → `((((....))))`, 4-bp stem + 4-nt loop, MFE negative.
  - GNRA tetraloop `GCGCGAAACGCGC` (G-GAAA-C closing) → GA first-mismatch bonus −0.9; with G-C closing
    the standard model + GA bonus applies (NNDB special table is C-G-closing only).
  - tRNA-like `GCGGAUUUAGCUCAGUUGG…GAAUUCGCA` (72 nt) → multiple stem-loops, cloverleaf, valid
    dot-bracket.
  - Poly-A `AAAAAAAAAAAA` → no base pairs, MFE = 0, all-dots dot-bracket (A cannot pair with A).

- **Base-pairing invariants (shared [[rna-base-pairing]] rule):** Watson-Crick {A-U, U-A, G-C, C-G} +
  wobble {G-U, U-G} pair; A-A/A-G/A-C/U-U/U-C/C-C/G-G do not.

- **Structural invariants:** dot-bracket balance (openers = closers); MFE sign ≤ 0; WC stacking always negative; loop initiation always positive (destabilizing); stem-loops chosen by `PredictStructure`
  occupy disjoint spans; each base in ≤ 1 pair. Probability invariants: structure P ∈ [0,1], MFE
  structure highest probability, Boltzmann `exp(−E/RT)/Z`.

- **Pseudoknot detection oracles:** non-crossing (0,5)+(1,4) → none; crossing (0,6)+(3,9) → detected;
  nested (0,10)+(2,8)+(4,6) → none (the `i<k<j<l` crossing test shared with [[rna-pseudoknot-detection]]).

- **Edge / corner cases:** empty `""` and null → empty structure, MFE = 0; too-short `"GC"` → no
  stem-loop; case-insensitive (`gggaaaaccc` ≡ uppercase); invalid characters handled gracefully or
  rejected; minimum hairpin = 3-bp stem + 3-nt loop (steric floor); wobble-only stems fold if wobble
  enabled; poly-A / poly-U → no structure.

## Deviations and assumptions

- **Resolved:** D1 single-nucleotide-bulge degeneracy `−RT·ln(states)` added (verified NNDB Example 1: 3 C's → −0.68 kcal/mol); D2 dangling ends
  (now the d2 exterior / multiloop stem model); D5 Zuker traceback `CalculateMfeStructure`/`PredictStructureMfe`; **D3 / D4** the 1×2 `int21` and 2×2 `int22`
  internal-loop tables — **fixed 2026-11** (generated `Turner2004InteriorLoopTables.cs` from ViennaRNA 2.7.2 `intl21.h` / `intl22.h`; 2304/2304 and 9216/9216
  canonical entries identical to NNDB; the earlier "BLOCKED — too large" status was not a valid reason). The open-deviation list is now **empty**.
- **Design decisions (not deviations):** no pseudoknot prediction in these paths (O(n³) DP cannot; see [[rna-pseudoknot-prediction]]); single sequence only; minimum loop size 3.

## Validation 2026-11 (B12, Evidence §12)

Oracle ViennaRNA 2.7.2 (`md.dangles = 2`), default file and an NNDB-precision file (b) that isolates algorithm from parameter rounding. Findings: **F-A** int21/int22 missing
and generic-loop rules wrong (`CalculateInternalLoopEnergy(2,2,'G','C','G','C','G','G','G','G')` −1.30 → **+0.80** = `eval_int_loop` 80; function = ViennaRNA on 39 116 loops, 0
mismatches vs file b); **F-B** exterior / multiloop dangles reversed and wrong model (`GGGAAACCCA` −2.22 → **−2.82** = `RNA.eval_structure`; fix = d2 stems, ≥ 2-branch multiloop, a/b/c =
9.3/0/−0.9); **F-C** A-U-closed special hexaloops got +0.45 on top of the measured total (`AGACUGAGUGACAGCAGCAUAUAGUCGUACAGUACUACGAC` −8.58 → **−9.03** = `RNA.fold`); **F-D** special-C
bulge accepted a C on the opposite strand (new `bulgeOn5PrimeStrand`); **F-E** partition-function grammar summed overlapping WM options (rewritten to the unambiguous McCaskill/ViennaRNA
decomposition; max |ΔG_ens| 0.0028 vs `fc.pf()`). Numbers (400 random 20–200-nt RNAs): max/mean |ΔMFE vs RNA.fold| 4.42/0.966 → 3.33/0.350 (default file); file b 400/400 exact.

**No source contradictions** — Nussinov & Jacobson 1980, Zuker & Stiegler 1981, MIT 6.047, Turner 2004 /
NNDB, and Mathews 2004 agree on the DP decompositions and the worked energies (the Evidence records the 27 places where ViennaRNA's default file departs from NNDB). The one **wiki reconciliation** is the RNA-STRUCT-001 ≠ RNA-MFE-001 distinction
noted above (the earlier alias assumption is superseded now that this artifact is ingested).
</content>
</invoke>
