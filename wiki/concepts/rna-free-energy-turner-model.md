---
type: concept
title: "RNA free-energy model (Turner 2004 nearest-neighbor terms)"
tags: [rna, algorithm]
mcp_tools:
  - terminal_mismatch_energy
  - rna_structure_energy
  - stem_energy
  - hairpin_loop_energy
  - internal_loop_energy
  - bulge_loop_energy
  - multibranch_loop_energy
  - dangling_end_energy
sources:
  - docs/algorithms/RnaStructure/RNA_Free_Energy.md
  - docs/algorithms/RnaStructure/Hairpin_Energy_Calculation.md
  - docs/Evidence/RNA-ENERGY-001-Evidence.md
  - docs/Evidence/RNA-HAIRPIN-001-Evidence.md
source_commit: 06bbc2f83
created: 2026-07-10
updated: 2026-12-23
graph:
  relationships:
    - predicate: relates_to
      object: concept:test-unit-registry
      source: rna-energy-001-evidence
      evidence: "Test Unit: RNA-ENERGY-001 ... Title: Free Energy Calculation ... Area: RnaStructure"
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:rna-base-pairing
      source: rna-energy-001-evidence
      evidence: "Stacking energy parameters are assigned per adjacent base-pair stack; Watson-Crick stacking (16 entries) and G-U wobble stacking (20 entries) tables key off the WC {A-U,G-C} + G-U wobble pairing set"
      confidence: high
      status: current
---

# RNA free-energy model (Turner 2004 nearest-neighbor terms)

The **thermodynamic (energy) layer** of the RNA secondary-structure family (test unit
**RNA-ENERGY-001**): the individual **Turner 2004 nearest-neighbor free-energy terms** — stacking,
hairpin-loop initiation, terminal mismatch, dangling ends, special-hairpin totals, and AU/GU-end
penalties — that are summed to give the folding free energy `ΔG°` (kcal/mol at 37 °C). The records are
[[rna-energy-001-evidence]] (the aggregate energy layer) and [[rna-hairpin-001-evidence]] (a focused
deep-dive on the hairpin-loop + stem terms `CalculateHairpinLoopEnergy` / `CalculateStemEnergy`, with
NNDB worked Examples 1 and 2); [[test-unit-registry]] tracks the units, and
[[algorithm-validation-evidence]] describes the artifact pattern.

This is the **energy** layer, distinct from its two neighbours: the **chemistry** of *which* bases
pair ([[rna-base-pairing]] — Watson-Crick {A-U, G-C} + the single G-U wobble) and the **notation** a
fold is written in ([[rna-dot-bracket-notation]]). Stacking energies are assigned *to* the base pairs
of [[rna-base-pairing]], and these terms are what the folding units consume: the
[[pre-mirna-hairpin-detection|pre-miRNA hairpin]] `FreeEnergy` and the RNA-STRUCT-001 MFE folder both
sum them over a dot-bracket structure. Exposed methods on `RnaSecondaryStructure`:
`CalculateStemEnergy` (a stem's stacks; a single stack is a two-pair stem — there is no per-stack public method), `CalculateHairpinLoopEnergy`
(loop destabilization), `CalculateMinimumFreeEnergy` (total MFE) — plus one public evaluator per remaining NNDB term (interior, bulge,
multibranch, dangling end, terminal mismatch, flush / mismatch-mediated coaxial stacking) and `CalculateFreeEnergy` (energy of a given
dot-bracket structure, MCP `rna_structure_energy`).

## 1. The nearest-neighbor model

Total folding free energy is a sum of local contributions:

```
ΔG°total = ΔG°initiation + Σ ΔG°stacking + Σ ΔG°loops
```

- **Stacking** — stabilizing (negative) energy from each pair of *adjacent* base pairs. **A single
  base pair has no stacking contribution (ΔG° = 0); stacking requires ≥2 adjacent pairs.**
- **Loops** — destabilizing (positive) energy from unpaired regions (hairpin, internal, bulge).
- **Initiation / ends** — cost of forming the first pair plus per-end AU/GU penalties.

All parameters are the **NNDB Turner 2004** tables at standard conditions **37 °C (310.15 K)** — a
defined condition, not an assumption. Precision is 2 decimal places (NNDB precision). Unknown /
non-canonical stacks contribute **0.0** (outside the NN model scope).

## 2. Stacking energies

**Watson-Crick stacks are all negative (stabilizing), and GC-rich stacks are the most stable:**

| Extreme | Stack (5'→3'/3'→5') | ΔG°37 (kcal/mol) |
|---------|---------------------|------------------|
| most stable | `GC/CG` | −3.42 |
| | `GG/CC` | −3.26 |
| least stable | `UA/AU` | −1.33 |
| | `AA/UU` | −0.93 |

**G-U wobble stacks are variable** — mostly negative (e.g. `GU/CG` −2.51, `CU/GG` −2.11) but **two are
destabilizing (positive)**: `UG/GU` **+0.30** and `GU/UG` **+1.29**. Two NNDB exceptions:

- **Note a:** `GG/UU` is set to **−0.5** for prediction.
- **Note b — special 3-stack context:** when `GU/UG` is flanked by GC and CG (`5'GGUC/3'CUGG`), the
  total for all three stacking interactions is **−4.12 kcal/mol**, *replacing* the individual sum
  (−1.53 + 1.29 + −1.53 = −1.77). Detected from the sequence.

## 3. Loop and end terms

- **Hairpin-loop initiation is positive and NOT monotonic in loop size** — an important invariant
  correction: 3→+5.4, 4→+5.6, 5→+5.7, **6→+5.4** (more stable than size 4), 7→+6.0, **8→+5.5**, 9→+6.4.
  n = 3..30 is read from the NNDB `loop.txt` table (measured ≤ 9, NNDB extrapolation 10..30 = ViennaRNA `hairpin37`; not always the
  rounded formula, e.g. n = 15: 6.9 vs 6.95); for **n > 30**: `ΔG°37(n) = ΔG°37(9) + 1.75·R·T·ln(n/9)` (Jacobson-Stockmayer;
  R = 1.987 cal/mol·K, T = 310.15 K), within 0.01 kcal/mol of ViennaRNA's `hairpin[30] + ⌊lxc·ln(n/30)⌋`.
- **Special hairpins** (tri/tetra/hexaloops — e.g. **UNCG** and **GNRA** tetraloops) are poorly fit by
  the model, so NNDB supplies **total experimental energies keyed by closing pair + loop** (e.g.
  `CCUCGG` 2.5, the most stable UNCG) that **replace** the model calculation. GNRA tetraloops are more
  stable than random tetraloops.
- **All-C (poly-C) loops** carry an extra penalty from electrostatic repulsion: 3-nt flat **+1.5**;
  >3-nt **`0.3n + 1.6`**. Poly-C loops are less stable than equivalent poly-A loops.
- **Terminal mismatch** (96 NNDB entries) stabilizes the first unpaired pair adjacent to a helix end.
- **AU/GU-end penalty:** **+0.45 kcal/mol per AU end and per GU end** (same value for both), applied
  terminally and to inner AU/GU closures per the NNDB examples.

## 4. Worked oracles

- **GC stem (3 bp)** `GCG…CGC`: `GC/CG`(−3.42) + `CG/GC`(−2.36) = **−5.78 kcal/mol**.
- **NNDB hairpin example 1** `GGGAUAAAUCCC` (4-bp stem GC,GC,GC,AU + UAAA loop): stacking
  `GG/CC`(−3.26)+`GG/CC`(−3.26)+`GA/CU`(−2.35) = −8.87; hairpin init(4) 5.6 + terminal mismatch
  (AUAU −0.6) = 5.0; inner AU-end +0.45 → total **−3.42 kcal/mol**.
- **GGUC/CUGG special 3-stack:** **−4.12** (vs −1.77 without the special context).
- **NNDB hairpin example 1** (closing A-U, 6-nt loop A…A): loop +4.6 (init(6) 5.4 + terminal mismatch
  A·A −0.8) + helix −6.01 (3 stacks + AU-end) = total **−1.4** (RNA-HAIRPIN-001).
- **NNDB hairpin example 2** (closing A-U, 5-nt loop G…G): loop +4.1 (init(5) 5.7 − 0.8 tm − 0.8 GG
  first-mismatch bonus) + helix −6.01 = total **−1.9**. **3-nt loops get no first-mismatch term**;
  loops < 3 nt are prohibited; a stem of P pairs has P−1 stacks (P ≤ 1 ⇒ 0) (RNA-HAIRPIN-001).

## 5. Implementation surface (RNA-HAIRPIN-001 primary spec)

The hairpin-loop + stem terms are `RnaSecondaryStructure.CalculateHairpinLoopEnergy` /
`CalculateStemEnergy` in
`src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs` (status **Production**);
their canonical algorithm spec is `docs/algorithms/RnaStructure/Hairpin_Energy_Calculation.md`.

- **`CalculateHairpinLoopEnergy(string loopSequence, char closingBase5, char closingBase3, bool specialGUClosure = false)` → `double`** (ΔG°37, kcal/mol, 2-dp; optional `temperature`): uppercases the loop, builds the
  special-loop key `closing5' + loop + closing3'` and, if the tri/tetra/hexaloop table has it,
  **returns its tabulated total** (overriding the additive model). Otherwise it sums
  `initiation(n)` + (for **n ≥ 4** only) `terminal mismatch` + the first-mismatch bonuses
  (**UU or GA −0.9**, **GG −0.8**) + the **special-GU closure −2.2** + the all-C penalty. Case-insensitive and
  **T is read as U**; an unknown base (N / IUPAC / gap) as first-mismatch base takes the **maximum over A/C/G/U** (ViennaRNA 'N'
  rows). The closing-pair +0.45 AU/GU penalty is **not** included (NNDB counts it in the helix); the folding engines add it for every
  hairpin except a special loop. The −2.2 context is a 5′ closing G preceded by two Gs (engines read it from the sequence).
  Cost **O(n)**, O(1) space.
- **`CalculateStemEnergy(string sequence, IReadOnlyList<BasePair> basePairs)` → `double`** (2-dp):
  sums nearest-neighbor stacking over the `P−1` consecutive-pair steps (`BasePair` = Base1 5' /
  Base2 3' / Type, indexed outer helix-end → inner loop-end), applies the **GGUC/CUGG special
  three-stack context (−4.12)** where present, then adds **+0.45 per helix terminus** closing with
  an AU/UA or GU/UG pair. Empty `basePairs` → **0**; unknown stacking keys → **0**. The `sequence`
  arg is kept for API parity (unused for the energy). Cost **O(P)**.
- **Loops < 3 nt return a deliberately prohibitive `100.0`** (not a normal low value) — a sentinel
  so a downstream optimizer never selects them (the NN model gives no value for such loops).
- **Special-GU closure is G(5')-U(3') only, preceded by two Gs.** The `specialGUClosure` flag is
  **ignored for a U-G closing pair** — the −2.2 bonus never applies there.
- **Stem energy is the *unimolecular* helix contribution only** — the intermolecular initiation and
  the self-complementary symmetry correction of the full duplex equation are excluded (correct
  component inside a folded structure). Coaxial stacking, stem dangling ends, and
  multibranch/exterior-loop terms are **not** part of the stem term; they have their own evaluators (§6) and whole-structure energies
  come from `CalculateFreeEnergy` / the [[rna-minimum-free-energy-folding|RNA-MFE-001 MFE folder]].

## 6. Energy layer as a whole (RNA-ENERGY-001 aggregate spec)

The canonical algorithm spec for the aggregate energy layer is
`docs/algorithms/RnaStructure/RNA_Free_Energy.md` (test unit **RNA-ENERGY-001**), status **Complete** (Turner 2004 NNDB values,
ViennaRNA 2.7.2 conventions; reviewed 2026-11-25). The folding engines call the **same** public evaluators (one energy path), so a
term's public value is the value MFE, traceback and partition function use. The whole-sequence summation
`CalculateMinimumFreeEnergy(string rnaSequence, int minLoopSize = 3)` has its DP contract on the
[[rna-minimum-free-energy-folding|RNA-MFE-001 MFE folder]] (**not duplicated here**).

One evaluator per NNDB term: helix (`CalculateStemEnergy`), hairpin, interior (int11/int21/int22 tables + 1×n, 2×3, generic rules, Ninio
min(3.0, 0.6·|n1−n2|); the earlier "exact for 1×1 only, int21/int22 not implemented" gap is **closed**), bulge (n = 1: init 3.8 + stack across the
bulge, special-C −0.9; n > 1: init + AU/GU closure penalties), terminal mismatch and dangling ends (= ViennaRNA `mismatchExt37` / `mismatchM37`,
`dangle3_37` / `dangle5_37`), flush and mismatch-mediated coaxial stacking (NNDB §8.2–8.3), and **two sourced multibranch models**: the linear DP
model **9.3 + 0·unpaired − 0.9·helices** (ViennaRNA `default.c` — what the engines use; the earlier "free-base cost fixed at 0.0" note is the
sourced `ML_BASE37 = 0`, not a reduction) and the NNDB **efn2** overload (9.25 + 0.91·asymmetry − 0.63·helices + 3.14 strain + stacking). Conventions:
case-insensitive, T read as U; unknown bases take the maximum over A/C/G/U; a non-canonical closing pair makes mismatch / dangle / coaxial terms 0; hairpins < 3 nt
are rejected by `CalculateFreeEnergy` (`ArgumentException`) and return the sentinel 100.0 from the loop evaluator.

**Temperature.** Every scalar evaluator, `FindStemLoops` and `PredictStructure` take an optional `temperature` (K, default 310.15) and evaluate through
`TurnerModel`, rescaling each term with its ViennaRNA 2.7.2 enthalpy, ΔG(T) = ΔH − (ΔH − ΔG₃₇)·T/310.15; NNDB-only terms ViennaRNA lacks use NNDB enthalpies
(special G·U closure −14.8, all-C hairpins 3.4 / 7.6 / 18.6, GGUC/CUGG three-stack −30.80, efn2 multibranch, discontinuous coaxial stack −8.46).

**Cross-verification (algorithm doc §4, Evidence §8):** terminal mismatch / dangles vs ViennaRNA default tables 1 950 checks, 0 mismatches (mismatch table vs NNDB 96/96);
bulge loops vs `eval_int_loop` 19 008 checks, 0 mismatches; coaxial 256 checks; 404 random RNAs (13 % N): structure energy = `RNA.eval_structure` + NNDB-only
terms, MFE = `RNA.fold` where no NNDB-only motif occurs; linear multibranch vs `eval_structure_verbose` on 1 480 loops; 160 500 hairpins vs an independent NNDB model and
ViennaRNA `eval_hp_loop`. ViennaRNA's default file differs from NNDB in documented places (no special-GU / all-C terms, AU/GU penalty 0.5, one `mismatchH` entry) —
the NNDB values are implemented. Pseudoknot thermodynamics are out of scope for this unit.

Complexity: `CalculateStemEnergy` **O(b)/O(1)**, `CalculateHairpinLoopEnergy` **O(l)/O(1)**, `CalculateMinimumFreeEnergy` **O(n³)/O(n²)** (MAXLOOP = 30).

## Invariants and edge cases

- **INV:** all Watson-Crick stacking energies are negative; hairpin-loop initiation is always positive;
  loop initiation is non-monotonic in size; GNRA tetraloops beat random tetraloops; poly-C < poly-A.
- **Empty sequence, single base pair, and poly-A (no structure) all give ΔG° = 0** — stacking needs ≥2
  adjacent pairs, so one pair (or none) contributes nothing.
- Null / empty input → 0 (graceful); unknown bases (N / IUPAC / gap) take the maximum over A/C/G/U in mismatch / dangle positions; very long
  loops (>30) use the Jacobson-Stockmayer extrapolation.

## Scope and limitations

A [[scientific-rigor|research-grade]] reference for the **energy terms**, not a folder — assigning the
Turner ΔG° to a *given* structure is what these methods do; searching structure space for the minimum
is the [[rna-minimum-free-energy-folding|RNA-MFE-001 MFE folder]]'s job (which reuses these very terms). **No source contradictions** —
every parameter set is an exact match against **NNDB Turner 2004** (WC 16, GU 20 incl. notes a/b,
hairpin initiation 28, terminal mismatch 96, special tri/tetra/hexaloops 22, bonuses/penalties 6), and
Turner 2004, Mathews et al. 2004, Xia et al. 1998, and SantaLucia 1998 are mutually consistent. The
only recorded items are three **defined conditions** (37 °C standard state; 2-dp precision; unknown
stacks → 0.0), not assumptions.

**Update 2026-12 (B12).** `CalculateLoopEnergy` and the reusable `RnaSecondaryStructure.LoopEvaluator` (sequence encoded once) evaluate one loop by positions; MCP `rna_loop_energy` wraps the single call.
