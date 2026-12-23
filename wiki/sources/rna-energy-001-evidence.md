---
type: source
title: "Evidence: RNA-ENERGY-001 (RNA free-energy calculation — Turner 2004 nearest-neighbor terms)"
tags: [validation, rna]
doc_path: docs/Evidence/RNA-ENERGY-001-Evidence.md
sources:
  - docs/Evidence/RNA-ENERGY-001-Evidence.md
source_commit: 06bbc2f83
ingested: 2026-07-10
created: 2026-07-10
updated: 2026-12-23
---

# Evidence: RNA-ENERGY-001

The validation-evidence artifact for test unit **RNA-ENERGY-001** — **Free Energy Calculation**, the
**thermodynamic (energy) layer of the RNA secondary-structure family** (`CalculateStemEnergy`,
`CalculateHairpinLoopEnergy`, `CalculateMinimumFreeEnergy` (the Evidence's `CalculateStackingEnergy` row has no method in code;
stacks are scored by `CalculateStemEnergy`) on
`RnaSecondaryStructure`, extended in the 2026-11 B12 review by one public evaluator per remaining NNDB term and `CalculateFreeEnergy` / MCP `rna_structure_energy`). It is one instance of the templated per-algorithm
[[algorithm-validation-evidence|evidence artifact]] pattern; the synthesizing concept is
[[rna-free-energy-turner-model]]. [[test-unit-registry]] tracks the unit.

The energies are assigned to adjacent RNA base-pair stacks, so the unit sits directly on the
base-pairing chemistry primitive [[rna-base-pairing]] (Watson-Crick {A-U, G-C} + the single G-U
wobble), and it is the energy the folding units consume — the [[pre-mirna-hairpin-detection|pre-miRNA
hairpin]] `FreeEnergy` and the RNA-STRUCT-001 MFE folder both sum these Turner terms over a
[[rna-dot-bracket-notation|dot-bracket]] structure.

## What this file records

- **Nearest-neighbor (NN) model** — total folding free energy is
  `ΔG°total = ΔG°initiation + Σ ΔG°stacking + Σ ΔG°loops`: an initiation cost for the first pair,
  stabilizing (negative) stacking from each adjacent base-pair stack, and destabilizing (positive)
  loop terms for unpaired regions (hairpin / internal / bulge).

- **Authoritative sources (all reference-implementation / curated-database / primary literature):**
  - **NNDB — Nearest Neighbor Database (Turner 2004)**, rna.urmc.rochester.edu/NNDB/turner04/ — the
    definitive parameter tables at 37 °C: WC stacking (16 entries), G-U stacking (20, incl. notes a/b),
    hairpin-loop initiation (`loop.txt`), terminal mismatch (`tm-parameters.html`, 96 entries), special
    tri/tetra/hexaloop total energies (`tloop.txt`/`triloop.txt`/`hexaloop.txt`, 22 entries), hairpin
    bonuses/penalties (`hairpin-mismatch-parameters.html`).
  - **Turner (2004)** *Thermodynamics of RNA* (RNA World, 3rd Ed.); **Mathews et al. (2004)** PNAS
    101(19):7287-7292; **Xia et al. (1998)** Biochemistry 37(42):14719-35; **SantaLucia (1998)** PNAS
    95(4):1460-5; **Heus & Pardi (1991)** Science 253:191-194; Wikipedia nucleic-acid thermodynamics /
    secondary structure.
  - **Reference implementations:** ViennaRNA (Turner parameters), MFOLD, RNAstructure (Mathews Lab).

- **Parameter tables (exact values worth pinning):**
  - **Watson-Crick stacking ΔG°37 (kcal/mol), all negative:** most stable `GC/CG` −3.42 and `GG/CC`
    −3.26 (GC-rich stacks); least stable `AA/UU` −0.93, `AU/UA` −1.10, `UA/AU` −1.33.
  - **G-U wobble stacking is variable** — mostly negative (e.g. `GU/CG` −2.51) but **two are
    destabilizing (positive)**: `UG/GU` +0.30 and `GU/UG` +1.29. Note a: `GG/UU` set to −0.5 for
    prediction. **Note b special context:** `5'GGUC/3'CUGG` (GU/UG flanked by GC and CG) — the total
    for all 3 stacking interactions is **−4.12 kcal/mol**, replacing the individual sum (−1.77).
  - **Per AU end and per GU end:** +0.45 kcal/mol (terminal / inner AU-GU penalty; same value for both).
  - **Hairpin-loop initiation is positive and NOT monotonic** in loop size: 3→+5.4, 4→+5.6, 5→+5.7,
    6→+5.4, 7→+6.0, 8→+5.5, 9→+6.4 (size 6 is more stable than size 4). 10–30 are NNDB table values; for n > 30,
    `ΔG°37(n) = ΔG°37(9) + 1.75·R·T·ln(n/9)` (Jacobson-Stockmayer; R = 1.987 cal/mol·K, T = 310.15 K).
  - **Special hairpins** (tri/tetra/hexaloops, e.g. UNCG/GNRA tetraloops) use **NNDB total experimental
    energies keyed by closing pair + loop** (e.g. `CCUCGG` 2.5, most stable UNCG) that **replace** the
    model calculation.
  - **All-C loop penalty** (electrostatic repulsion): 3-nt flat +1.5; >3-nt `0.3n + 1.6`.

- **Datasets / oracles:**
  - **GC stem (3 bp)** `GCG…CGC`: `GC/CG`(−3.42) + `CG/GC`(−2.36) = **−5.78**.
  - **NNDB hairpin example 1** `GGGAUAAAUCCC` (4-bp stem GC,GC,GC,AU + UAAA loop): stacking
    `GG/CC`(−3.26)+`GG/CC`(−3.26)+`GA/CU`(−2.35) = −8.87; hairpin init(4) 5.6 + terminal-mismatch
    (AUAU −0.6) = 5.0; inner AU-end +0.45 → total **−3.42 kcal/mol**.
  - **GGUC/CUGG special 3-stack:** total **−4.12** (vs −1.77 without the special context).

- **Edge cases / invariants:** empty sequence, single base pair, and poly-A (no structure) all give
  **ΔG° = 0** (stacking needs ≥2 adjacent pairs — a single pair contributes 0); all-C loop → penalty;
  very long loop (>30) → Jacobson-Stockmayer extrapolation; DNA T / lower case read as U; an unknown base (N, IUPAC, gap) in a mismatch / dangle position takes the
  maximum over A/C/G/U (ViennaRNA 'N' entries); a non-canonical closing pair gives 0 for mismatch / dangle / coaxial terms. Invariants: WC stacking all negative;
  hairpin-loop initiation always positive and **not** monotonic (the old "monotonic loop penalty" invariant was corrected); GNRA tetraloops more stable than random; poly-C less stable
  than poly-A.

## B12 review 2026-11 — remaining energy terms (Evidence §8)

Oracle ViennaRNA 2.7.2 (default and NNDB-precision files) plus NNDB pages opened directly. Findings (all fixed): **F13** unknown bases / T / case in terminal mismatches and dangles
(`GetTerminalMismatchEnergy('C','G','N','N')` 0 → −0.8; `CalculateMinimumFreeEnergy("NGGGAAACCCN")` −1.12 → −1.92 = `RNA.fold`; 1 950 table checks, 0 mismatches; 404 random RNAs
13 % N: structure energy = `eval_structure` + NNDB-only terms 404/404). **F14** bulge special C: a null strand now applies the −0.9 only when it holds on both strands
(`(1,'C','G','C','A','U')` 0.55 → 1.45 = ViennaRNA), optional `bulgeOn5PrimeStrand` in the MCP tool, `bulgeSize < 1` throws; 19 008 calls vs `eval_int_loop` + NNDB special C, 0 mismatches.
**F15** multibranch: two sourced models — linear 9.3 / 0 / −0.9 (engine = ViennaRNA `eval_structure_verbose`: 660, 570, 250 cases) and the new NNDB efn2 overload (9.25 + 0.91·asymmetry −
0.63·helices + 3.14 strain; NNDB §9.3: 8.55 → 2.65 total). **F16** coaxial stacking: the mismatch-mediated bonus is chosen by the mismatch (−0.4 WC / −0.2 GU), not the closing pair (NNDB §8.4:
A·U + GG −3.3 → −2.9); 256 calls, 0 mismatches. **F17** `Turner2004Parameters` (StackingEnergies 36, HairpinLoopInitiation 3–30, TerminalMismatchEnergies 96/96 vs NNDB). **F18**
`CalculateFreeEnergy(rnaSequence, dotBracket)` added (MCP `rna_structure_energy`; GGGAAACCC −1.12, GGGAUAAAUCCC −3.42, `(((...))).(((...)))` −4.14 = `eval_structure`).
Verdicts: Stage A PASS-WITH-NOTES; Stage B FAIL (fixed).

**Temperature (audits A5/A6).** The scalar evaluators, `FindStemLoops` and `PredictStructure` take an optional `temperature` (K) and route through `TurnerModel` (ViennaRNA `RESCALE_dG`;
`GGGAAAACCC (((....)))` = −5.00 / −2.99 / −2.02 / −0.14 / +2.30 kcal/mol at 273.15 / 298.15 / 310.15 / 333.15 / 363.15 K, per-term agreement ≤ 0.03). NNDB-only terms (special GU closure
−14.8, all-C 3.4 / 7.6 / 18.6, C3 18.6, special-C bulge 0, GGUC/CUGG −30.80, efn2 multibranch 38.9 / 12.9 / −11.9 / 27.1, discontinuous coaxial −8.46) are rescaled with the NNDB-published
enthalpies (Lu, Turner & Mathews 2006), cross-checked against the RNAstructure 6.5 data tables; at 37 °C values are bit-identical to before.

## Deviations and assumptions

Recorded as **not-assumptions** — every parameter is sourced from NNDB Turner 2004, so the file states
"No assumptions remain":

- **Standard conditions 37 °C (310.15 K)** — defined by Turner 2004, not chosen.
- **Precision 2 decimal places** — follows NNDB parameter precision.
- **Unknown / non-canonical stacking pairs contribute 0.0 kcal/mol** — outside the NN model scope.

**No source contradictions** — all parameter sets verified as exact matches against NNDB Turner 2004
(WC 16, GU 20, hairpin initiation 28, terminal mismatch 96, special hairpins 22, bonuses/penalties 6).

**Update 2026-12 (B12).** Loop evaluation by positions: `CalculateLoopEnergy` / `LoopEvaluator`.
