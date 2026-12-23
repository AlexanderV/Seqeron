---
type: concept
title: "RNA secondary-structure prediction (Zuker MFE traceback + stem-loop-candidate prediction)"
tags: [rna, algorithm]
sources:
  - docs/algorithms/RnaStructure/RNA_Secondary_Structure.md
  - docs/Evidence/RNA-STRUCT-001-Evidence.md
source_commit: 06bbc2f83
created: 2026-07-10
updated: 2026-12-23
graph:
  relationships:
    - predicate: relates_to
      object: concept:test-unit-registry
      source: rna-struct-001-evidence
      evidence: "Test Unit: RNA-STRUCT-001 ... Title: Secondary Structure Prediction ... Area: RnaStructure"
      confidence: high
      status: current
    - predicate: alternative_to
      object: concept:rna-minimum-free-energy-folding
      source: rna-struct-001-evidence
      evidence: "RNA-STRUCT-001 now documents the Zuker–Stiegler V/WM/W recursion over the Turner 2004 loop decomposition (kcal/mol, ViennaRNA 2.7.2 d2) with a traceback (CalculateMfeStructure/PredictStructureMfe) sharing the same V/W/WM matrices as RNA-MFE-001 (D5); the earlier Nussinov weighted-pair framing is superseded"
      confidence: high
      status: current
    - predicate: depends_on
      object: concept:rna-base-pairing
      source: rna-struct-001-evidence
      evidence: "Must Test 1 'Base pairing correctness (Watson-Crick, Wobble)'; Base Pairing Invariants: Watson-Crick pairs A-U/U-A/G-C/C-G, Wobble G-U/U-G — the folding recursions pair over exactly these"
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:rna-dot-bracket-notation
      source: rna-struct-001-evidence
      evidence: "Method coverage ToDotBracket(length, pairs) (Notation — Output format) and ParseDotBracket(notation) (Parse — Input format parsing); Must Test 4 'Dot-bracket notation correctness'"
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:rna-free-energy-turner-model
      source: rna-struct-001-evidence
      evidence: "Stem-Loop Energy Model uses Turner 2004 nearest-neighbor stacking parameters from NNDB (terminal AU/GU +0.45, hairpin-loop initiation 3–30, special tri/tetra/hexaloop overrides, UU/GA −0.9 & GG −0.8 mismatch bonuses, all-C loop penalty) — §3.3 Energy Parameters (Turner 2004 — NNDB)"
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:rna-pseudoknot-detection
      source: rna-struct-001-evidence
      evidence: "§6.3 Pseudoknot Detection: crossing (0,6),(3,9) → pseudoknot detected; nested (0,10),(2,8),(4,6) → none — the same i<k<j<l crossing test RNA-PSEUDOKNOT-001 scans (prediction is out of scope: 'No pseudoknot prediction — O(n³) DP inherently cannot find pseudoknots; correct by design')"
      confidence: high
      status: current
---

# RNA secondary-structure prediction (Zuker MFE traceback + stem-loop-candidate prediction)

The **top-level structure-prediction umbrella** of the RNA secondary-structure family (test unit
**RNA-STRUCT-001**, area `RnaStructure`, status **Production**): given an RNA sequence, return a secondary
structure as base pairs and a [[rna-dot-bracket-notation|dot-bracket]] string. Two prediction paths share one
Turner 2004 energy model (ViennaRNA 2.7.2 d2 parity): the **MFE-optimal Zuker–Stiegler traceback**
(`CalculateMfeStructure` / `PredictStructureMfe`, MCP `rna_mfe_structure`) and the restricted **stem-loop-candidate**
predictor `PredictStructure` (§7). The record is [[rna-struct-001-evidence]], [[test-unit-registry]] tracks the unit,
and [[algorithm-validation-evidence]] describes the artifact pattern.

## 1. Relationship to RNA-MFE-001

The two test units share one engine (the same V/W/WM matrices): [[rna-minimum-free-energy-folding|RNA-MFE-001]] is the
**scalar** optimum ΔG° (`CalculateMinimumFreeEnergy`) and the physical-energy contract, while this unit adds the
**structure** — the traceback whose energy equals that scalar (INV-05, deviation D5) — and the stem-loop-candidate
predictor. They are separate units on overlapping code, not two names for one unit.

The earlier framing of this unit — a **Nussinov base-pair-maximising** DP with weighted pair scores (WC −2.0 /
wobble −1.0), `Predict` / `PredictWithConstraints` / `FromDotBracket` — is **superseded**: the Evidence now lists
`CalculateMfeStructure` / `PredictStructureMfe`, `PredictStructure`, `ToDotBracket(length, pairs)` and `ParseDotBracket`
as the surface, and the Zuker–Stiegler V/WM/W recursion over the Turner 2004 loop decomposition (kcal/mol) as the model.
Nussinov & Jacobson (1980) remains a cited background reference only (the algorithm doc contrasts it with the
repository's folding).

## 2. The algorithms

- **Zuker–Stiegler recursion** — `V(i,j)` (pair `i·j` closes a hairpin, stack, interior/bulge loop or multiloop),
  `WM(i,j)` (multiloop region with ≥ 1 branch; a multiloop closed by `(i,j)` needs ≥ 2 branches: `Mclose + min_k WM(i+1,k) +
  WM(k+1,j−1)`), `W(j)` (exterior prefix). Interior loops use the Turner 2004 int11 / int21 / int22 tables and the 1×n, 2×3 and
  generic mismatch rules exactly as ViennaRNA `vrna_E_internal`; exterior and multiloop stems use d2 dangles / terminal mismatch;
  multiloop `a/b/c = 9.3 / 0 / −0.9`. With NNDB-precision parameters MFE and structure equal `RNA.fold` (Evidence §12).
- **Traceback** (D5) — re-derives at each cell which option attained the stored optimum and records a pair whenever a `V(i,j)`
  cell is entered, so the structure's energy equals the scalar MFE (INV-05) and is pseudoknot-free (INV-06).
- **Stem-loop-candidate assembly** — `FindStemLoops` candidates (perfect stems ≥ `minStemLength`, loops `minLoopSize..maxLoopSize`,
  wobble allowed) combined by the exact exterior recursion `W(j) = min{W(j−1), min_c W(c.Start−1) + E(c)}` (§7).
- **Energy terms** — [[rna-free-energy-turner-model]] (stacking, +0.45 per AU/GU end, hairpin initiation, special loops,
  first-mismatch bonuses UU/GA −0.9, GG −0.8, all-C penalty), shared across the family.

## 3. Method surface

`CalculateMfeStructure(seq)` / `PredictStructureMfe(seq)` (optimal fold), `PredictStructure(seq, …)` (stem-loop candidates),
`FindStemLoops`, `ToDotBracket(length, pairs)` (notation; ViennaRNA family rendering, see [[rna-pseudoknot-detection]]),
`ParseDotBracket(notation)` (notation → pairs) — the round-trip bridge to [[rna-dot-bracket-notation]]. Structural motifs are
stem / hairpin loop / internal loop / bulge / multi-loop / pseudoknot (the last **detected**, never predicted here).

## 4. Worked oracles

| Sequence | Expected | Note |
|----------|----------|------|
| `GGGGAAAACCCC` | `((((....))))`, 4-bp stem + 4-nt loop, MFE −5.28 | simple hairpin |
| `GGGAAACCC` | MFE −1.12 | manual Turner 2004 calculation |
| `GCGCGAAACGCGC` | GNRA (GAAA) with G-C closing → standard model + GA first-mismatch bonus −0.9 | no NNDB special entry for GNRA/C-G |
| `GCGGAUUUAGCUCAGUUGG…GAAUUCGCA` (72 nt) | multiple stem-loops, cloverleaf, valid dot-bracket | tRNA-like |
| `AAAAAAAAAAAA` | no pairs, MFE = 0, all-dots | A cannot pair with A |
| `GGGAAACCCA` | −2.82 (before the d2 fix −2.22) | 3′ dangle orientation; = `RNA.eval_structure` (NNDB-precision file) |
| `CalculateInternalLoopEnergy(2,2,'G','C','G','C','G','G','G','G')` | **+0.80** (before −1.30) | NNDB int22 = ViennaRNA 80 |

Pseudoknot **detection** oracles: crossing (0,6)+(3,9) → detected; non-crossing (0,5)+(1,4) → none; nested (0,10)+(2,8)+(4,6) → none —
the `i<k<j<l` crossing test shared with [[rna-pseudoknot-detection]].

Parity numbers (Evidence §12.4, 400 random 20–200-nt RNAs): against ViennaRNA's NNDB-precision parameter file the MFE equals `RNA.fold`
on 400/400 sequences without repeated neighbours (399/400 identical structures; 1 degenerate tie); with ViennaRNA's default file the
difference is rounding only (max 0.53, mean 0.136 kcal/mol; 343/400 identical structures).

## 5. Invariants and edge cases

- **Dot-bracket balance:** openers = closers; each base in ≤ 1 pair; stem-loops chosen by `PredictStructure` occupy disjoint spans.
- **MFE sign ≤ 0**; WC stacking always negative; loop initiation always positive (destabilizing).
- **Base pairing:** WC {A-U, U-A, G-C, C-G} + wobble {G-U, U-G} pair; all other combinations do not (shared [[rna-base-pairing]] rule).
- **No structure ⇒ 0:** empty `""` / null → empty structure, MFE = 0; too-short `"GC"` → no stem-loop; poly-A / poly-U → no structure.
  **Minimum hairpin** = 3 nt loop (steric floor). Case-insensitive, T read as U; N / IUPAC never pair.

## 6. Scope, limitations, relationships

A [[scientific-rigor|research-grade]] predictor. Accepted scope boundaries (not bugs): **no pseudoknot prediction in the nested
paths** (the O(n³) recurrences cannot represent crossings — detection via [[rna-pseudoknot-detection]]; the energy-based crossing
predictor is [[rna-pseudoknot-prediction]]); **single sequence only** (no comparative/covariance folding); **minimum loop size 3**.
The earlier open items D3/D4 (int21 / int22 tables "too large", BLOCKED) were **fixed** in the 2026-11 review — both tables are
implemented from ViennaRNA 2.7.2 `intl21.h` / `intl22.h`, identical to NNDB on all canonical entries (2304/2304, 9216/9216) —
and the deviation list is now empty. Where ViennaRNA's default file departs from NNDB (27 entries), the NNDB values are used.

Within the family it builds on [[rna-base-pairing]], converts to/from [[rna-dot-bracket-notation]], consumes the
[[rna-free-energy-turner-model]] terms, shares its engine with [[rna-minimum-free-energy-folding|the MFE folder]] and its
crossing test with [[rna-pseudoknot-detection]]. **No source contradictions** — Zuker & Stiegler 1981, MIT 6.047, Turner 2004 / NNDB,
Mathews 2004 and ViennaRNA 2.7.2 are mutually consistent; the Evidence records where the ViennaRNA default file differs from NNDB.

## 7. Implementation surface (RNA-STRUCT-001 primary spec)

The canonical algorithm spec is `docs/algorithms/RnaStructure/RNA_Secondary_Structure.md`; the code lives in
`RnaSecondaryStructure` in `src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs` (status **Production**):

- **`CalculateMfeStructure(string rnaSequence, int minLoopSize = 3, double temperature = 310.15)` → `MfeStructure`** — the **MFE-optimal** fold: fills V/W/WM via the
  shared `FillDp` (identical to [[rna-minimum-free-energy-folding|`CalculateMinimumFreeEnergy`]], into non-pooled arrays that survive the
  fill) then runs the Zuker–Stiegler traceback. Returns sequence, dot-bracket, base pairs and energy `W(0,n−1)`.
- **`PredictStructureMfe(string, int minLoopSize = 3, double temperature = 310.15)` → `SecondaryStructure`** — the same fold in the `SecondaryStructure` record shape;
  its `Pseudoknots` field is empty (INV-06).
- **`PredictStructure(string, int minStemLength = 3, int minLoopSize = 3, int maxLoopSize = 10, double temperature = 310.15)` → `SecondaryStructure`** — the
  **stem-loop-candidate** predictor: `FindStemLoops` candidates, each scored in context, combined by the exact exterior recursion; the
  former greedy energy-sorted overlap-marking pass (which could select destabilising stem-loops) is **gone**. Chosen spans are disjoint, so
  `Pseudoknots` is always empty; the reported `MinimumFreeEnergy` is `CalculateFreeEnergy` of the returned structure (≤ 0, ≥ the global
  MFE; the search space has no multiloops / bulges / interior loops). A candidate with ΔG ≥ 0 in context is never selected.
  `minStemLength < 1` → `ArgumentOutOfRangeException`.
- **`FindStemLoops(string, int minStemLength, int minLoopSize, int maxLoopSize, bool allowWobble, int maxInternalLoopSize, double temperature)`** — candidate generator (`allowWobble` defaults `true`, ASM-02).

**`SecondaryStructure` record contract** — `Sequence` (uppercased, INV-01), `DotBracket` (`(`/`)`/`.` only, length = `Sequence.Length`,
INV-02), `BasePairs` ordered by ascending 5′ position (INV-04), `StemLoops`, `Pseudoknots`, `MinimumFreeEnergy`. **INV-05**
`CalculateMfeStructure(s).FreeEnergy == CalculateMinimumFreeEnergy(s)`; **INV-06** the traceback structure is pseudoknot-free.

**Complexity** — `PredictStructure` is `O(C + h·n)` (each of `h` candidates scored in context in O(n)), `O(n + h + b)` space; the MFE
traceback is the `O(n³)` fill plus an `O(n²)`-order traceback in `O(n²)` space (baseline in `RnaSecondaryStructure_MFE_Benchmark`). The square
tables cap the input at 46340 nt (`ArgumentException`).

**Not implemented** (accepted scope): pseudoknotted optima in these paths (→ [[rna-pseudoknot-prediction]]); comparative / consensus
prediction; modified bases.
