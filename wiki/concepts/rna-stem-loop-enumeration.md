---
type: concept
title: "RNA stem-loop / hairpin enumeration (sequence scan, tetraloops)"
tags: [rna, algorithm]
mcp_tools:
  - find_stem_loops
  - hairpin_loop_energy
sources:
  - docs/algorithms/RnaStructure/RNA_Stemloop.md
  - docs/Evidence/RNA-STEMLOOP-001-Evidence.md
source_commit: 06bbc2f83
created: 2026-07-10
updated: 2026-12-23
graph:
  relationships:
    - predicate: relates_to
      object: concept:test-unit-registry
      source: rna-stemloop-001-evidence
      evidence: "Test Unit: RNA-STEMLOOP-001 ... Title: Stem-Loop Detection ... Area: RnaStructure"
      confidence: high
      status: current
    - predicate: depends_on
      object: concept:rna-base-pairing
      source: rna-stemloop-001-evidence
      evidence: "Stem-loops form via Watson-Crick and wobble base pairing; Valid base pairs A-U, U-A, G-C, C-G, G-U, U-G; the enumerator checks CanPair (WC or, if allowWobble, wobble) when extending the stem"
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:rna-dot-bracket-notation
      source: rna-stemloop-001-evidence
      evidence: "Test category 7 (Must): Dot-bracket notation generation; GGGAAAACCC -> (((....))) (3 opening brackets, 4 dots, 3 closing brackets)"
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:rna-pseudoknot-detection
      source: rna-stemloop-001-evidence
      evidence: "DetectPseudoknots reports crossing base pairs of a given pair set: for pairs (i,j) and (k,l), pseudoknot if i < k < j < l — the same crossing condition RNA-PSEUDOKNOT-001 scans (FindStemLoops itself detects none)"
      confidence: high
      status: current
    - predicate: alternative_to
      object: concept:rna-minimum-free-energy-folding
      source: rna-stemloop-001-evidence
      evidence: "The enumerator scans the sequence for ALL stem-loops meeting size constraints (O(n^2*L)), whereas the MFE folder searches for the single optimal fold via O(n^3) DP; Known Limitation 4: 'Single structure: does not enumerate suboptimal structures'"
      confidence: medium
      status: current
---

# RNA stem-loop / hairpin enumeration (sequence scan, tetraloops)

The **enumeration layer** of the RNA secondary-structure family (test unit **RNA-STEMLOOP-001**, area
`RnaStructure`): given a sequence, **scan it for every stem-loop (hairpin) it can form** under
size constraints — a stem of antiparallel [[rna-base-pairing|Watson-Crick + G-U wobble]] pairs capped
by a single-stranded apical loop. The record is [[rna-stemloop-001-evidence]], [[test-unit-registry]]
tracks the unit, and [[algorithm-validation-evidence]] describes the artifact pattern. Prior RNA
ingests flagged a "general RNA secondary-structure (stem-loop) concept" as a future neighbour of
[[pre-mirna-hairpin-detection]]; this is that page.

## 1. What distinguishes this unit

A stem-loop is a **stem** (double-stranded helix, antiparallel WC/wobble pairing) plus a
**loop** (single-stranded apex). This unit **enumerates** them from a raw sequence — which sets it
apart from three sibling units that touch hairpins but do a different job:

| Unit | Job | Input | Cost |
|------|-----|-------|------|
| **RNA-STEMLOOP-001** (this) | *enumerate* one stem-loop per hairpin loop under size constraints, scored as an isolated motif | sequence | O(n·L·s) perfect stems; O(n²·M²) with bulges / internal loops |
| [[rna-hairpin-001-evidence\|RNA-HAIRPIN-001]] | *score* one given hairpin's ΔG° | one hairpin | — |
| [[rna-minimum-free-energy-folding\|RNA-MFE-001]] | *find the single optimal fold* (DP) | sequence | O(n³) |
| [[pre-mirna-hairpin-detection\|MIRNA-PRECURSOR-001]] | *detect miRNA precursor* stem-loops | sequence | — |

It is the **general, sequence-agnostic** hairpin finder — not miRNA-specific, not a single-answer
optimizer, and not a separate energy model (it scores every candidate with the shared Turner 2004 evaluator).

## 2. The enumeration algorithm

`FindStemLoops(sequence, minStemLength = 3, minLoopSize = 3, maxLoopSize = 10, allowWobble = true, maxInternalLoopSize = 0)`
yields **one candidate per hairpin loop**: every loop of the allowed size closed by a canonical pair, with the stem that closes it.

1. Scan loop positions and sizes `[minLoopSize, maxLoopSize]`, the loop closed by a canonical pair `(p,q)` (pair set A·U, G·C, G·U, T ≡ U;
   N / IUPAC / gaps never pair; wobble only if `allowWobble`).
2. **Perfect stem (default):** the NNDB *helix* — consecutive stacked pairs grown outward while the next outer pair can form.
3. **Opt-in (`maxInternalLoopSize = M > 0`):** the **minimum-free-energy unbranched stem** — a chain of pairs whose consecutive pairs enclose only
   stacks, bulges or internal loops with n1 + n2 ≤ M (Zuker–Stiegler `V` without the multiloop branch), found by one outside DP per call. A G·U closing pair after GG earns the special closure bonus on the isolated motif only when the
   stem reaches two nucleotides 5′ of the pair, so both chains are compared (fixed in audit iteration 5).
4. Drop stems with fewer than `minStemLength` pairs; emit the local [[rna-dot-bracket-notation|dot-bracket]] — `GGGAAAACCC` → `(((....)))`.

**Energy.** `TotalFreeEnergy` is the energy of the motif as an **isolated structure** — the shared evaluator
(`EvaluateStructureEnergy`, ViennaRNA `eval_structure` counterpart): stacks, bulge / internal loops, hairpin loop, and the AU/GU penalty of both helix ends, no
dangles. For a perfect stem this is the NNDB worked-example sum helix + hairpin loop. Validation: 156 286 perfect-stem candidates and 35 155 unbranched
optima equal ViennaRNA 2.7.2 on NNDB-precision parameters (plus the sourced NNDB-only terms), 0 mismatches.

**Complexity:** `O(n·L·s)` for perfect stems (`s` = motif span), `O(n²·M²)` time / `O(n²)` space for the unbranched mode. The stem grows against the
[[rna-base-pairing]] pair lookup. **Defaults:** wobble allowed, `minLoopSize = 3` (steric), `minStemLength = 3`.

## 3. Loop-size constraints (steric)

- **Minimum 3 nt** — loops < 3 nt are **sterically impossible** and do not form (Wikipedia).
- **Optimal 4-8 nt** (Wikipedia). Loops > ~30 nt carry a higher Turner 2004 energy penalty.

This is the biophysical basis for the family-wide floor that also appears in the
[[rna-minimum-free-energy-folding|MFE folder]] (a pair `(i,j)` with `j − i − 1 < 3` cannot close a
hairpin) and the [[rna-free-energy-turner-model|Turner energy model]] (no ΔG° defined for loops < 3).

## 4. Tetraloops — the distinctive biological surface

Four-nucleotide loops are the most common and best-characterised hairpin loops, and three families
are exceptionally stable:

- **GNRA** — G, any N, purine R, A: GAAA, GCAA, GGAA, GUAA.
- **UNCG** — UACG, UCCG, UGCG, **UUCG** (the single most stable tetraloop, Antao et al. 1991).
- **CUUG** — CUUG, CCUG.

**UUCG + GNRA make up ~70 % of all tetraloops in 16S rRNA** (Woese et al. 1990). A **~3.0 kcal/mol**
stability bonus applies to GNRA/UNCG loops; the closing GA first mismatch contributes −0.9 kcal/mol
via the standard [[rna-free-energy-turner-model|Turner 2004]] model. **Correction (2026-11):** the earlier "~3.0 kcal/mol stability bonus for GNRA/UNCG" had
no source — NNDB gives *measured total loop energies* for 18 special tetraloops (with their closing pair, e.g. CUUCGG +3.7, CCUCGG +2.5), 2 triloops and 4
hexaloops, and GNRA has no special entry. Worked oracle: `GGGCGAAAGCCC` →
4-bp stem + `GAAA` GNRA tetraloop (no NNDB special-loop entry exists for GNRA with a C-G closing pair,
so its stability comes from the GA mismatch bonus and tertiary interactions rather than a table
override — the NNDB special tetraloops are all UNCG-family with C-G closing).

## 5. Pseudoknot detection (shared primitive)

Crossing base pairs — pairs (i,j) and (k,l) with `i < k < j < l` — are detected from a given pair set by `DetectPseudoknots`
(see [[rna-pseudoknot-detection]], RNA-PSEUDOKNOT-001; Antczak 2018, Rivas & Eddy 1999); the Evidence's `FindPseudoknots(sequence)` /
`FindHairpins` names do **not** exist in code. Oracle: pairs (0,6)+(3,9) give `0<3<6<9` → crossing. **Pseudoknot prediction from sequence is out of
scope here** — the family's energy-based crossing-helix predictor is [[rna-pseudoknot-prediction]] (`PredictStructurePseudoknot`).

## 6. Invariants and edge cases

- **INV-01:** within one stem-loop each base pairs at most once and pairs are properly nested; candidates may **overlap each other** (all are returned).
- **INV-03 (contiguous loop):** the loop is a single unbroken single-stranded run; **INV-04 (antiparallel stem):** stem pairs read 5'→3' against 3'→5'.
- **No structure ⇒ empty:** a homopolymer (`AAAA…`, no complement) or a too-short sequence
  (`GC`, `GCAUC`) yields no stem-loops. Empty `""` → empty result; null → empty or exception.
- **Case-insensitive:** `gggaaaaccc` ≡ `GGGAAAACCC`. **Wobble-only stems** (all G-U) accepted iff
  `allowWobble = true`.

## 7. Scope, limitations, relationships

A [[scientific-rigor|research-grade]] enumerator, status **Complete**. Documented scope (design, not simplification): **no pseudoknot prediction from
sequence** (see §5); energies **identical to ViennaRNA 2.7.2** for the isolated motif plus sourced NNDB-only terms (hairpin loops > 30 nt differ by ≤ 0.01
kcal/mol, ViennaRNA truncating the Jacobson–Stockmayer term); **bulges / internal loops opt-in** (`maxInternalLoopSize`), multiloops out of scope (not a single
stem-loop); **isolated-motif energy** (no exterior dangles); a non-overlapping or globally optimal set is the job of the MFE folder. It builds on
[[rna-base-pairing]], emits [[rna-dot-bracket-notation]], shares its crossing test with
[[rna-pseudoknot-detection]], and is the general-purpose complement to the single-optimal-fold
[[rna-minimum-free-energy-folding|MFE folder]], the [[rna-hairpin-001-evidence|hairpin energy unit]],
and the miRNA-specific [[pre-mirna-hairpin-detection|precursor detector]]. **No source
contradictions** — Wikipedia, Woese 1990, Antao 1991, Heus & Pardi 1991, Rivas & Eddy 1999, and NNDB
Turner 2004 are mutually consistent.

## 8. Implementation surface (RNA-STEMLOOP-001 primary spec)

The canonical algorithm spec is `docs/algorithms/RnaStructure/RNA_Stemloop.md`; the code lives in
`RnaSecondaryStructure` in `src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs`
(Implementation Status **Complete** — perfect-stem enumeration plus opt-in bulge / internal-loop stems; a local motif detector, *not* a global structure optimizer). The
spec pins the concrete surface behind the Evidence-level enumeration description:

- **`FindStemLoops(string rnaSequence, int minStemLength = 3, int minLoopSize = 3, int maxLoopSize = 10,
  bool allowWobble = true, int maxInternalLoopSize = 0, double temperature = 310.15)`** — the candidate generator (negative `maxInternalLoopSize` →
  `ArgumentOutOfRangeException`, as are `minStemLength < 1` and a temperature that is not positive and finite;
  `maxInternalLoopSize > 0` with more than 46340 nt → `ArgumentException`). Enumerates loop-start positions, then loop
  sizes in `[minLoopSize, maxLoopSize]`, then **extends the stem outward** from the loop boundaries while
  `GetBasePairType` returns a valid pair (Watson-Crick always; G-U wobble only if `allowWobble`, otherwise a
  wobble pair *stops* extension — ASM-02). Accepted pairs are **reversed to 5′→3′ order** before the result
  is built. Candidates below `minStemLength` are discarded.
- **`DetectPseudoknots(IReadOnlyList<BasePair>)`** — the crossing-pair detector (`i<k<j<l`) described in §5; it consumes an *already-assembled*
  base-pair set, and does **not** predict pseudoknots from sequence.

**`StemLoop` output contract** — `Start` / `End` (inclusive 5′/3′ bounds of the detected span), `Stem`
(coordinates, base pairs, stem free energy), `Loop` (coordinates, `Size`, sequence), `TotalFreeEnergy`, and
`DotBracketNotation` — a **local** dot-bracket covering *only the detected span* (INV-04 below), not the
whole input sequence.

**Scoring** — `TotalFreeEnergy = EvaluateStructureEnergy(seq[Start..End], DotBracketNotation)` (INV-05): the shared evaluator over the
[[rna-free-energy-turner-model|Turner 2004]] loop functions (`HairpinTerm`, `InteriorTerm`, GGUC/CUGG three-stack, AU/GU end penalty). For a perfect stem
this equals `Stem.FreeEnergy` (`CalculateStemEnergy`) plus the hairpin-loop energy; with `M > 0` the total is the minimum over unbranched stems closing the
same hairpin loop (INV-06).

**Preconditions** — the sequence is **uppercased internally** and `T` is read as `U`; `minLoopSize < 3` is **clamped up to 3**; a
sequence that is empty or shorter than `minStemLength * 2 + minLoopSize` yields **no candidates**.

**Spec invariants** — **INV-01** `Loop.Size >= 3` (min-loop clamp); **INV-02** `Stem.Length >=
minStemLength`; **INV-03** the returned loop type is **always `Hairpin`** (this API constructs only apical
hairpins); **INV-04** `DotBracketNotation.Length == End - Start + 1` (the helper allocates exactly the
detected span).

**Overlap policy.** `FindStemLoops` performs **no overlap suppression** — it yields every qualifying candidate (spec §6.1). Selection among overlapping
candidates is done one layer up by [[rna-secondary-structure-prediction|`PredictStructure`]], which now runs the **exact exterior recursion** over the candidates
(disjoint spans, minimum total in-context energy) instead of the former greedy energy-sorted overlap marking.

**Complexity** — perfect stems `O(n·L·s)`, unbranched mode `O(n²·M²)` time / `O(n²)` space; `O(k)` result space (`k` = returned stem-loops), as in §2.
</content>
