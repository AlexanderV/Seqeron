---
type: source
title: "Evidence: RNA-MFE-001 (Minimum Free Energy RNA folding — Zuker–Stiegler DP)"
tags: [validation, rna]
doc_path: docs/Evidence/RNA-MFE-001-Evidence.md
sources:
  - docs/Evidence/RNA-MFE-001-Evidence.md
source_commit: faf3e9b47
ingested: 2026-07-10
created: 2026-07-10
updated: 2026-12-22
---

# Evidence: RNA-MFE-001

The validation-evidence artifact for test unit **RNA-MFE-001** — **Minimum Free Energy (MFE) RNA
secondary-structure prediction**: the **Zuker–Stiegler dynamic-programming folder** that searches
structure space for the fold of lowest folding free energy (`CalculateMinimumFreeEnergy` /
`CalculateMfeStructure` on `RnaSecondaryStructure`; `PredictStructure` is a different, restricted stem-loop-candidate contract). It is one instance of the templated per-algorithm
[[algorithm-validation-evidence|evidence artifact]] pattern; the synthesizing concept is
[[rna-minimum-free-energy-folding]]. [[test-unit-registry]] tracks the unit.

This is the **folding / search** layer of the RNA secondary-structure family — the unit that
**consumes** the [[rna-free-energy-turner-model|Turner 2004 nearest-neighbor terms]] (summing them
over candidate structures) and **produces** a [[rna-dot-bracket-notation|dot-bracket]] structure as
output. Prior RNA ingests, before the RNA-STRUCT-001 artifact was ingested, flagged it as "the
not-yet-ingested MFE folder that consumes the Turner energy terms" and referred to it generically as
*RNA-STRUCT-001*; this Evidence file records the unit under its own id **RNA-MFE-001**. That alias
assumption is now superseded — RNA-STRUCT-001 is a **distinct sibling** test unit
([[rna-secondary-structure-prediction|the top-level structure-prediction unit: MFE traceback + stem-loop candidates]]) that
shares this unit's `RnaSecondaryStructure` Zuker MFE machinery, not another name for it (see
[[rna-struct-001-evidence]]).

## What this file records

- **Algorithm:** MFE folding by the **Zuker–Stiegler (1981)** dynamic-programming decomposition with
  **Turner 2004** nearest-neighbor parameters. RNA structures are decomposed into distinct loop types —
  **hairpin loops**, **stacking regions** (stacked pairs), **bulge / interior loops**, and
  **multibranched (junction) loops** — and the total free energy is the sum of these loop
  contributions; the DP finds the decomposition of minimum total ΔG°.

- **Authoritative sources:**
  - **Zuker & Stiegler (1981)** *Nucleic Acids Research* 9(1):133–148 (rank 1, primary) — the original
    MFE DP; demonstrated on a 459-nt immunoglobulin mRNA fragment and *E. coli* 16S rRNA (polynomial,
    not exponential).
  - **Lorenz et al. (2011)** ViennaRNA Package 2.0, *Algorithms for Molecular Biology* 6:26 (rank 3) —
    ViennaRNA's MFE fold is "derived from the decomposition scheme … by Zuker and Stiegler [1981]";
    standard thermodynamic MFE folding runs in **O(n³)**.
  - **Ward, Datta, Wise, Mathews (2017)** *Nucleic Acids Research* 45(14):8541–8552 (rank 1) — the
    multiloop recurrences and complexity: the **standard affine (linear) multiloop Turner model runs in
    O(n³) time and O(n²) space**; the logarithmic multiloop model raises it to O(n⁴)/O(n³). Their title
    finding: *the simplest (affine) model is best*.
  - **NNDB Turner 2004** hairpin worked Examples 1 & 2, Watson-Crick helix example, and the
    stacking / loop-initiation / end-penalty parameter tables (rank 2) — the constants consumed by the
    folder, independently verified for the sibling unit RNA-HAIRPIN-001.
  - **Mathews et al. (2004)** PNAS 101:7287–7292 — primary parameter source.

- **DP matrices (Ward et al. 2017):** for every subsequence `(i,j)` compute **C(i,j)** = min free
  energy of the substructure *closed* by base pair `(i,j)` = `min(hairpin, interior/bulge over an inner
  pair, multiloop)`; multiloop fragment matrices **M** (≥1 component) and **M1** (exactly one
  component); and an exterior-loop matrix **F**. Seqeron implements the **standard linear multiloop
  model** with the sourced Turner 2004 DP values **a = 9.3, b = 0 per unpaired, c = −0.9 per branch**
  (ViennaRNA 2.7.2 `default.c` `ML_closing37 / ML_BASE37 / ML_intern37`) → O(n³) time / O(n²) space. Hairpin initiation
  10–30 is read from NNDB `loop.txt` (six entries 0.1 below the rounded formula), n > 30 by ΔG(9) + 1.75·R·T·ln(n/9).

- **Oracles (full single-hairpin MFE, from NNDB worked examples):**
  - `CalculateMinimumFreeEnergy("CACAAAAAAAUGUG")` = **−1.41 kcal/mol** (NNDB Example 1; NNDB rounds to
    −1.4). Unique optimal fold = 4-bp stem + 6-nt loop; `PredictStructure` yields dot-bracket
    `((((......))))` with pairs C-G / A-U / C-G / A-U.
  - `CalculateMinimumFreeEnergy("CACAGAAAGUGUG")` = **−1.91 kcal/mol** (NNDB Example 2, GG first
    mismatch; NNDB rounds to −1.9).

- **Boundary / corner cases:**
  - **Empty / null** sequence → **MFE = 0** (no structure).
  - **Unfoldable** input (homopolymer `AAAAAAAA`, no complementary bases) → **0** — the empty open-chain
    structure with ΔG° = 0 is always available, so the optimum is never positive.
  - Sequence **shorter than `minLoopSize + 2`** (e.g. `GCGC`, length < 5) → **0** — a hairpin must
    enclose ≥ **3** unpaired nt; pairs `(i,j)` with `j − i − 1 < 3` cannot close a hairpin.
  - **Intramolecular ⇒ no helix-initiation constant** — the bimolecular helix-initiation term is *not*
    added for a unimolecular fold (NNDB hairpin-example-1 note).

- **Invariants (property-based):**
  - **INV-01:** MFE ≤ 0 for every input (the 0-energy empty structure is always in the search set).
  - **INV-02:** monotonic non-increase under suffix extension — `MFE(s) ≤ MFE(prefix of s)`; extending
    a sequence only adds folding options.
  - **INV-03:** the MFE is **deterministic** (repeated evaluation gives the identical value and structure); the former internal
    fixed-per-pair "classic" baseline (an unsourced second energy model) was removed in audit A7 and the benchmark now compares the
    scalar MFE with `CalculateMfeStructure` of the same engine.

## Deviations and assumptions

The earlier assumption "multiloop per-unpaired cost `c = 0` (a = 9.25, helix −0.63)" is **withdrawn (2026-11-25)**: it described the
pre-RNA-STRUCT-001 model; the DP now uses the sourced ViennaRNA linear model above (the NNDB efn2 form is not decomposable by an O(n³)
recursion and is kept for `CalculateMultibranchLoopEnergy` only). One item remains: **Rounding** — NNDB tabulates final ΔG°37 to one decimal;
the implementation rounds to two (`Math.Round(.., 2)`). Tests assert the exact two-decimal arithmetic sum with `.Within(1e-9)` **and** that
`Math.Round(mfe, 1)` equals the one-decimal NNDB total.

## Review 2026-11-25 (B12, Stage A + Stage B vs ViennaRNA 2.7.2)

Oracle: Python `RNA` 2.7.2 (`md.dangles = 2`, `noLP = 0`) with the default parameter file (a) and an NNDB-precision file (b). On file (b): 300 + 200 random
20–200-nt sequences without repeated neighbours give MFE = `RNA.fold` on **500/500** (499 identical structures, 1 tie), 20 × 400–800 nt 20/20, minLoopSize 0 / 6 150/150;
unrestricted sets differ only by the sourced NNDB-only terms ViennaRNA omits (special GU closure, all-C, GGUC 3-stack, 1-nt bulge degeneracy). On the default file the
difference is parameter rounding only (max 0.84–2.59, mean 0.15–0.37 kcal/mol). Contracts equal `RNA.fold`: lower case / T / N / IUPAC / gaps; `minLoopSize` 0–2 behave as 3;
MAXLOOP 30 (a 30-nt bulge forms, 31 does not); lonely pairs allowed; deterministic tie-breaking. Performance (Release): n = 200 / 500 / 1000 / 2000 → 0.33 / 0.82 / 3.6 / 17.7 s,
≈ 3–4× RNAfold, growth ×4.4–4.7 per doubling (O(n²·MAXLOOP²) interior term dominant).

**`PredictStructure` finding (Stage B).** It is not the MFE: it assembles `FindStemLoops` candidates. Before, a greedy energy-sorted pass could accept positive-energy
stem-loops and its energy was the sum of isolated energies (own-structure eval matched 1/304; `ACAAAUACACAGGUUAAU` reported +2.91 vs open chain 0). Fix: the exact
exterior-loop recursion over the candidates with in-context energies (brute force on 60 sequences), energy = `CalculateFreeEnergy` of the returned structure (304/304),
never > 0, ≥ MFE. The MFE structure is exposed through the new MCP tool `rna_mfe_structure` (→ `PredictStructureMfe`).

**No source contradictions** — Zuker & Stiegler 1981, Lorenz 2011 (ViennaRNA), Ward 2017, and NNDB
Turner 2004 / Mathews 2004 are mutually consistent on the DP decomposition, the O(n³)/O(n²) linear-multiloop
complexity, and the worked-example energies.

**Update 2026-12 (B12).** `CalculateWindowMfe` (MCP `rna_window_mfe`) gives every window's MFE in one pass; window structures are traced back from the shared tables.
