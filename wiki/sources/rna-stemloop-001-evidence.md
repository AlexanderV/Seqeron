---
type: source
title: "Evidence: RNA-STEMLOOP-001 (stem-loop / hairpin enumeration)"
tags: [validation, rna]
doc_path: docs/Evidence/RNA-STEMLOOP-001-Evidence.md
sources:
  - docs/Evidence/RNA-STEMLOOP-001-Evidence.md
source_commit: 06bbc2f83
ingested: 2026-07-10
created: 2026-07-10
updated: 2026-12-23
---

# Evidence: RNA-STEMLOOP-001

The validation-evidence artifact for test unit **RNA-STEMLOOP-001** — **Stem-Loop (Hairpin)
Detection** (area `RnaStructure`). One instance of the templated per-algorithm
[[algorithm-validation-evidence|evidence artifact]] pattern; the synthesizing concept is
[[rna-stem-loop-enumeration]]. [[test-unit-registry]] tracks the unit.

This unit is a **sequence-scanning enumerator** of stem-loops — it *finds* every hairpin a sequence
can form under size constraints. That makes it distinct from its RNA-family neighbours: it is **not**
the hairpin *energy* calculator [[rna-hairpin-001-evidence|RNA-HAIRPIN-001]] (which scores one given
hairpin), **not** the single-optimal-fold [[rna-minimum-free-energy-folding|MFE folder]] (RNA-MFE-001,
DP over structure space), and **not** the miRNA-specific [[pre-mirna-hairpin-detection|pre-miRNA
precursor detector]]. It builds on the shared [[rna-base-pairing]] {A-U, G-C} + G-U wobble primitive
and emits [[rna-dot-bracket-notation|dot-bracket]] structures.

## What this file records

- **Methods under test:** `FindStemLoops(sequence, minStem, minLoop, maxLoop, allowWobble, maxInternalLoopSize = 0)` (canonical, Must). The Evidence's `FindHairpins(sequence, params)` and
  `FindPseudoknots(sequence)` rows **do not exist in code** (corrected 2026-11); crossing pairs are detected by `DetectPseudoknots` on a given pair set.
- **Definition.** A stem-loop = a **stem** (antiparallel Watson-Crick/wobble double-stranded helix) +
  a single-stranded **loop** at its apex. Loop must be **≥ 3 nt** (loops < 3 are sterically
  impossible), optimal **4-8 nt** (Wikipedia). Valid pairs: A-U, U-A, G-C, C-G, G-U, U-G.
- **Enumeration algorithm.** Scan candidate loop positions; for each loop size in
  `[minLoopSize, maxLoopSize]`, extend the stem outward on both sides while base pairs remain valid
  (WC or, if `allowWobble`, wobble); collect stems meeting `minStemLength`. **Complexity O(n² · L)**
  (n = sequence length, L = max loop size) — revised 2026-11: one candidate per hairpin loop; perfect stems O(n·L·s), opt-in unbranched stems (bulges / internal loops, `maxInternalLoopSize` M) O(n²·M²).
- **Tetraloops (special 4-nt loops).** `GNRA` (N=any, R=purine — GAAA/GCAA/GGAA/GUAA), `UNCG`
  (UACG/UCCG/UGCG/UUCG), `CUUG`. **~70 %** of 16S-rRNA tetraloops are UUCG/GNRA (Woese 1990);
  **UUCG is the most stable** tetraloop (Antao 1991). **Corrected 2026-11:** the earlier "~3.0 kcal/mol stability bonus for GNRA/UNCG" had no source — NNDB gives *measured total loop energies* for 18
  tetraloops (with closing pair, e.g. CUUCGG +3.7, CCUCGG +2.5), 2 triloops, 4 hexaloops; GNRA has no special entry and only the generic GA first-mismatch bonus (−0.9 kcal/mol).
- **Pseudoknot detection.** Pairs (i,j),(k,l) cross when `i < k < j < l`; in code this is `DetectPseudoknots` on a given pair set
  ([[rna-pseudoknot-detection]]) — there is no sequence-level `FindPseudoknots`. Prediction of
  pseudoknots from *sequence* is out of scope here (see [[rna-pseudoknot-prediction]]).

### Authoritative sources

Wikipedia (Stem-loop, Tetraloop, Pseudoknot); Woese et al. 1990 (PNAS 87:8467); Heus & Pardi 1991
(Science 253:191); Antao et al. 1991 (NAR 19:5901, UUCG most stable); Svoboda & Cara 2006 (CMLS
63:901); Rivas & Eddy 1999 (JMB 285:2053, pseudoknot algorithm). Tetraloop energetics reconciled
against NNDB Turner 2004 hairpin-special-parameters.

## Datasets / oracles

| Sequence | Expected |
|----------|----------|
| `GGGAAAACCC` | 3-bp stem (GGG:CCC) + 4-nt loop (AAAA) → `(((....)))` |
| `GGGCGAAAGCCC` | 4-bp stem + GAAA GNRA tetraloop; GA first-mismatch bonus (−0.9); no NNDB special-loop entry for GNRA with C-G closing (stability from GA mismatch + tertiary interactions) |
| `AAAAAAAAAAAAAAA` | no stem-loops (no complementary bases) |
| `GCAUC` / `GC` | too short — cannot form |
| base pairs (0,6)+(3,9) | `0<3<6<9` → crossing → pseudoknot |

## Corner cases

- **Empty `""` / null** → empty result (or exception for null) — no throw contract for empty.
- **No complement (`AAAA`)** → empty. **Too short (`GC`)** → none.
- **Lowercase (`gggaaaaccc`)** → same as uppercase (case-insensitive).
- **Wobble-only stem (all G-U)** → valid iff `allowWobble = true`.
- **Loops > 30 nt / all-C loops** → higher Turner 2004 energy penalty.

## Invariants

1. Within one stem-loop pairs are properly nested; **candidates may overlap each other** (the method returns all of them; the old "stem-loops must not overlap" claim had no source). 2. Each base participates in **≤ 1**
base pair of a given candidate. 3. Loop is **contiguous**. 4. Stem regions are **antiparallel** (5'→3' pairs with 3'→5').

## Known limitations (revised 2026-11, B12 RNA-STEMLOOP-001)

1. **No pseudoknot prediction from sequence** in this method (see `PredictStructurePseudoknot`, a separate unit).
2. **Energy model:** identical to ViennaRNA 2.7.2 `eval_structure` of the isolated motif plus sourced NNDB-only terms (the former "simplified energy model" claim is withdrawn); hairpin loops > 30 nt differ by ≤ 0.01.
3. **Bulges / internal loops:** opt-in (`maxInternalLoopSize`, MFE unbranched stem = Zuker–Stiegler `V` without multiloops); multiloops are out of scope. Example `GGGACAGGAAACUGCCC`: perfect `(((....)))` −1.09; M = 1 →
   `(((.(((....))))))` −7.23 = `RNA.fold` MFE (NNDB-precision file).
4. **Isolated-motif energy:** no exterior dangles.

## Validation 2026-11 (B12, Evidence §11)

NNDB hairpin pages and ViennaRNA 2.7.2 (`eval_hairpin.c`, `default.c`: every 'N' row / column = max over A/C/G/U, verified 54/54 + 54/54 + 54/54 + 12/12; `alphabet.c` T ≡ U) opened. Findings: **SL-F1** A-U-closed hexaloops
got +0.45 on top of the measured total; **SL-F2** N-containing mismatches (ViennaRNA N convention); **SL-F3** `CalculateHairpinLoopEnergy` ignored DNA T (`("TTCG",'C','G')` 5.6 → 3.7 = `eval_hp_loop("CUUCGG")`);
**SL-F4** `CalculateStemEnergy` (MCP `stem_energy`) read case-sensitive U-only keys and trusted `BasePair.Type` (lower-case g·c 0 → −3.26; A·T,A·T 0 → −0.03); **SL-F5** perfect-stem-only simplification → opt-in unbranched stems.
Numbers: 156 286 perfect-stem candidates (random ACGU 15–60 nt, ACGUN) and 35 155 unbranched optima equal ViennaRNA `eval_structure` (NNDB-precision file) plus NNDB-only terms, 0 mismatches after the fixes.

**Audit iteration 5 (2026-12).** The opt-in unbranched stems now take the special G·U closure into account when choosing the chain
(e.g. `AGGGGGGGGUCACGGUCAGG`, M = 30: 3.02 → 1.36); brute force over 205 065 stems, no mismatch.

**Defaults:** wobble allowed, `minLoopSize = 3` (steric), `minStemLength = 3` (stability). No source
contradictions — Wikipedia, Woese 1990, Antao 1991, Heus & Pardi 1991, and NNDB Turner 2004 are
mutually consistent.
</content>
</invoke>
