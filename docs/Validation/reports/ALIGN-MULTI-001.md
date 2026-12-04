# Validation Report: ALIGN-MULTI-001 — Multiple Sequence Alignment (star + progressive + consistency, full re-validation)

- **Validated:** 2026-06-24   **Area:** Alignment
- **Canonical method(s):**
  - `SequenceAligner.MultipleAlign(IEnumerable<DnaSequence>, ScoringMatrix?)` — star / center-star, SP score
  - `Seqeron.Genomics.ClustalW.ClustalWAligner.MultipleAlignProgressive(IEnumerable<DnaSequence>, ScoringMatrix?)` — UPGMA guide-tree progressive (Feng-Doolittle / Clustal-style)
  - `Seqeron.Genomics.TCoffee.TCoffeeAligner.MultipleAlignConsistency(IEnumerable<DnaSequence>, ScoringMatrix?)` — T-Coffee primary library + triplet extension + library-scored progressive DP
  - (sibling `MultipleAlignIterative` also exercised for additivity; covered by its own addendum)
- **Stage A verdict:** PASS
- **Stage B verdict:** PASS
- **End-state:** ✅ CLEAN

This re-validation independently re-confirms **all three** MSA variants named in the unit (star,
progressive, consistency), with emphasis on the newest variant `MultipleAlignConsistency`
(commit `5b7a9f37`) not covered by the prior 2026-06-17 report. The implementer's code and tests were
treated as untrusted: theory was checked against the actual papers (the T-Coffee PDF was opened and
read page-by-page), and all cross-check numbers were recomputed against the live code via a temporary
probe (since removed), not read out of the repo's own assertions.

---

## B09 current state (2026-11-19) - supersedes the original verdict lines above and below

- **Stage A:** PASS-WITH-NOTES. **Stage B:** PASS-WITH-NOTES. **State:** FIXED, with DOABLE items still open (see Open items); not CLEAN.
- **Fixes (B09.md, F-numbers):** F4-F10 (first pass: exact k = 2 star, anchored aligner, T-Coffee extension, ClustalW distance, MCP tools), F48, F51-F56, F58, F60-F76 (audit round 1: exact ClustalW 2.1 pairwise / multiple / protein stages, MUSCLE 3.8.1551, T-Coffee 13.41, affine MSA, NJ guide tree, exact sum-of-pairs MSA, protein / matrix MSA); audit round 2 (A2-14b / c / e: F104 guide-tree files + `-OUTORDER` 3 300 / 3 300, F105 seven output formats + command line 2 611 / 2 611 files byte for byte, F106 secondary-structure masks 1 200 / 1 200): F81-F84 (input contract, size guards, parallel exceptions), F89 (MUSCLE round 3), F92 / F101 (ClustalW `-TYPE` guess, `-CLUSTERING=UPGMA`: 600 / 600 user-run sets), F93 (T-Coffee paper-path library options), F100 (MCP stage tools), F102 (`-ITERATION` / `-NUMITER`: 700 / 700), F103 (`-PROFILE` / `-SEQUENCES`: 1 200 / 1 200).
- **Oracle numbers:** ClustalW 2.1: 3 600 pairs (full DP), 8 257 pairs (quick), 1 000 DNA sets, protein pair stages 4 204 + 3 774, 240 + 800 matrix-file sets, 340 sets x 4 end-gap modes, 360 matrix sets; T-Coffee 13.41: 800 progressive sets, 820 libraries + 1 480 trees, 430 RNA sets, 4 715 option sets (4 712 equal); ClustalW 2.1 UPGMA 600 / 600 user-run sets, `-ITERATION` 700 / 700, `-PROFILE` / `-SEQUENCES` 1 200 / 1 200; MUSCLE 3.8.1551 (round 1 420 / 420 and round 2 630 / 630 user-run Docker sets; round 3 60 / 60 run locally with the Debian muscle3 package + a fresh sample of 1 800 / 1 800); exact MSA = two independent Python programs + exhaustive enumeration.
- **Open items:** A2-14d (UPGMA with `-ITERATION` / profile commands: DONE, 800 / 800 sets of the user-run `-O0` build, F297), A2-14f (ClustalW `-TREE` / `-BOOTSTRAP` / `-OUTPUTTREE` / `-KIMURA` / `-TOSSGAPS` / `-PIM` / `-STATS`), A2-14g (PIR / MSF / RSF / EMBL / PHYLIP / NEXUS input, RSF / EMBL feature-table masks). (A1-10c a3 done by A2-1, F89: 60 / 60 locally run sets of round 3 equal, `-matrix` for nucleotides implemented, fresh sample 1 800 / 1 800); A1-13d (rest): fasta heuristics / `fast_pair` / `-quicktree` ports (DOABLE); A1-13d BLOCKED methods needing external programs / databases (blast, 3D-coffee, sap) - proof in B09.md. The two 2026-06 'CLEAN' statements below describe the first pass only.
- The unit's TestSpec (`tests/TestSpecs/ALIGN-MULTI-001.md`), Evidence (`docs/Evidence/ALIGN-MULTI-001-Evidence.md`) and algorithm document carry the same state; where the original text below says CLEAN / no defects / no code changes, that was the state of the first pass only.

## Stage A — Description

### Sources opened this session (URLs recorded)

| Source | URL | What it confirms |
|--------|-----|------------------|
| Wikipedia "UPGMA" | https://en.wikipedia.org/wiki/UPGMA | Proportional size-weighted update **d((A∪B),X) = (|A|·d(A,X) + |B|·d(B,X)) / (|A|+|B|)**; "unweighted" = equal weight to the original distances. Matches the code's averaging verbatim. |
| Notredame, Higgins & Heringa (2000) T-Coffee, J Mol Biol 302:205-217 (full PDF, pp.208-210 read) | https://web.stanford.edu/class/gene211/pdfs/Notredame-Tcoffee.pdf | GARFIELD worked example (Fig 2 + p.209 text): direct A(G)/B(G) primary weight **88** = percent identity of the A–B pair; through C, W1=W(A(G),C(G))=**77**, W2=W(C(G),B(G))=**100**, triplet = min(77,100)=**77**; "added to the previous one to give a total weight of **165** (i.e. 77+88)"; through D = 0 (uninformative); "the weight … will be the **sum of all the weights** gathered through … all the triplets." p.210: progressive DP is Gotoh (1982) with "gap-opening penalties and gap-extension penalties set to zero"; group-vs-group: "the **average** library scores in each column of existing alignment are taken." |
| Wikipedia "Multiple sequence alignment" / "Clustal" (prior session, re-checked) | https://en.wikipedia.org/wiki/Multiple_sequence_alignment | MSA definition (length L ≥ max nᵢ, no all-gap column, reversibility); SP = "sum of all the pairs of characters at each position"; progressive = guide tree (NJ/UPGMA) + most-similar-first + once-a-gap. |
| Feng & Doolittle (1987), J Mol Evol 25:351-360 (citation; method) | PubMed 3118049 | Progressive alignment along a guide tree; "once a gap, always a gap" preservation across fusions. |

### Formula / convention check

- **Star:** center selection (max total similarity to others) → pairwise NW to center → gap reconciliation
  into one MSA coordinate space → majority consensus → SP score. SP convention: match/mismatch from
  matrix, residue-gap = GapExtend, **gap-gap = 0** (standard, documented). ✔
- **Progressive distance:** d = 1 − identities / min(len1, len2) (the ClustalW `pairalign.c` distance; corrected from the first-pass "1 − fractional identity (identical columns / alignment length)" in F8, audit A1-17: the tool description, comments and docs now state the exact formula).
  Standard Clustal-style conversion. ✔
- **UPGMA:** smallest distance merged first, lowest-index tie-break, **proportional size-weighted**
  averaging — matches the Wikipedia formula symbol-for-symbol. ✔
- **Once a gap, always a gap:** existing columns copied verbatim; merges insert only whole all-gap
  columns; inserted gaps never residue-filled (leaf and profile level). Matches Feng-Doolittle. ✔
- **Consistency primary library:** each aligned residue pair weighted by pairwise **percent identity**
  (integer, ×100), global (NW) + local (SW) combined by **signal addition** (sum of weights for
  duplicate pairs). Matches T-Coffee p.207. ✔
- **Consistency extension:** extended = direct primary + Σ over intermediates Sₖ of **min(W1,W2)**;
  uninformative triplets contribute 0 ⇒ extension never lowers a weight. Matches T-Coffee p.209
  (GARFIELD 88 → 165). ✔
- **Consistency progressive DP:** column score = library weight of cross-profile residue pairs,
  **zero gap penalty**; once-a-gap enforced. Matches T-Coffee p.210. ✔

### Edge-case semantics

Empty → `Empty`; single → verbatim, SP 0; null → `ArgumentNullException`; two empty → distance 0;
empty vs non-empty → distance 1; k=2 consistency → extended = primary (no triplets) = pairwise global;
identical inputs → gap-free exact MSA. All defined and sourced/standard, consistent across all variants. ✔

### Documented minor divergence (carried, not a defect)

The T-Coffee paper says group-vs-group columns use the **average** library score; the code **sums** the
cross-profile pair weights (`ColumnLibraryScore`). The evidence doc records this as an assumption: the
sum is the same objective up to a per-merge constant scaling, so the DP's argmax (the chosen alignment)
is unaffected for fixed group sizes within a single merge. The reported `TotalScore` is deliberately the
SP score (for cross-aligner comparability), not the consistency objective — also documented. Sound; PASS.

**Stage A verdict: PASS.** All three abstract methods (center-star SP; distance→UPGMA→profile NW with
once-a-gap; T-Coffee primary-library + min-triplet extension + library-scored zero-gap progressive DP)
match the sources opened this session.

---

## Stage B — Implementation

### Code path reviewed (`src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAligner.cs`)

- **Star:** `MultipleAlign` L702; `SelectCenterSequence` L791; gap reconciliation L902-1044;
  `BuildConsensus` L1046 (majority, gap participates, nucleotide-over-gap tie); `ComputeSumOfPairsScore`
  L1078 (gap-gap=0, residue-gap=GapExtend). ✔
- **Progressive:** `MultipleAlignProgressive` L1170; `PairwiseIdentityDistance` L1232 (1−id);
  `BuildProgressiveGuideTree` L1275 (UPGMA, proportional averaging L1331 = `(dIK·sizes[i]+dJK·sizes[j])/newSize`,
  lowest-index tie-break); `AlignProfileSubtree`/`AlignProfiles` L1362/1385 (column NW; gaps as new
  columns only). ✔
- **Consistency:** `MultipleAlignConsistency` L1918; `BuildExtendedLibrary` L1990 (primary global+local
  signal-add L2004-2010; triplet extension `extended[key] += min(w1,w2)` over intersected neighbours
  L2036-2046); `PercentIdentity` L2116 (`round(100·identical/len)`); `ColumnLibraryScore` L2299 (sum of
  cross-profile extended weights, gap=0); `AlignConsistencyProfiles` L2203 (zero-gap NW over columns,
  once-a-gap via column-map append). ✔

### Independent hand/probe derivations (verified against the CODE, then probe removed)

**Star vs progressive discriminator `["AAGAA","AACAA","GGTGG","GGTGG"]`** — probe output:
- STAR: `AAG-AA / -AACAA / -GGTGG / -GGTGG`, len 6, SP **−13**.
- PROG: `AAGAA / AACAA / GGTGG / GGTGG`, len 5, gap-free, SP **−12**.
- Methods genuinely differ; progressive is the better (a gap can only cost here). ✔

**Progressive `["ACGT","ACGT","AGT"]`** — probe: rows `ACGT / ACGT / A-GT`, SP **8**
(col0 AAA +3, col1 {C,C,−} −1, col2 GGG +3, col3 TTT +3 = 8). Hand-derivation matches code. ✔

**Consistency `["ACGT","ACGT","AGT"]`** — probe: degaps to inputs, rows `ACGT / ACGT / A-GT`, SP **8**;
consistency reaches the same MSA as progressive on this easy case. ✔

**Consistency library, distinct sequences `["ACGT","ACGT","ACGA"]`** (probe via internal `GetLibraryWeights`):
- Pair (S0.0='A', S1.0='A'): primary = **200** (global gapless 100%id=100 + local SW whole-seq 100%id=100,
  signal-added), extended = **375** = 200 + min-triplet 175 through S2.0 (where S2's global pos0 'A' weight 75
  + local "ACG" 100 = 175). Independently reproduces the GARFIELD relation `extended = primary + Σ min(W1,W2)`
  and `extended > primary` for a consistency-supported pair. ✔
- Pair (S0.3='T', S1.3='T') primary 200, extended 275 — strictly less third-party support (S2.3='A'
  mismatches and the local segment "ACG" excludes pos3). Supported pair > less-supported pair. ✔

These independently confirm the paper's worked numbers (88→165 ⇒ here 200→375) over the DNA alphabet —
the integer relation `extended = primary + Σ min-triplet` is alphabet-independent.

### MSA correctness traps (probes + tests)

Equal-length rows ✔; degap recovers each input ✔; no all-gap column ✔; deterministic (byte-identical on
repeat) ✔; once-a-gap at leaf and profile level ✔; k=2 consistency = pairwise global (length match) ✔.

### Test-quality audit

- **Star/progressive** tests (`SequenceAligner_MultipleAlign_Tests.cs`, `…Progressive_Tests.cs`): exact
  rows + hand-computed SP (SP=8, SP=24, the discriminator), strict, mutation-checked per the prior report.
- **Consistency** tests (`SequenceAligner_MultipleAlignConsistency_Tests.cs`, 12 tests): TM04 pins the
  GARFIELD relation with exact integers (200→400 for identical seqs; my distinct-seq probe gives 200→375,
  same relation); the consistency objective (TM08) is recomputed independently via `GetLibraryWeights`,
  not echoed from the DP; TM05 supported>unsupported; TM06 identical→gapless; TM07/TS02 validity
  invariants; TM09 k=2=global; TM10 determinism; TS01 sibling additivity. Assertions check exact
  sourced values, not "no-throw". Not green-washed.
- All 96 MultipleAlign-family tests pass (star + progressive + iterative + consistency + properties +
  benchmark).

### Variant / additivity consistency

All four aligners reuse `GlobalAlignCore`/`LocalAlignCore`, `BuildProgressiveGuideTree`, `BuildConsensus`,
`ComputeSumOfPairsScore`. The consistency aligner adds no perturbation: star/progressive/iterative remain
byte-for-byte unchanged (TS01 + full green suite).

**Stage B verdict: PASS.** The code faithfully realises the three validated descriptions; every
hand/probe-derived value matches the live code; tests are strict, deterministic, and not tautological.

---

## Verdict & follow-ups

- **Stage A: PASS · Stage B: PASS · End-state: ✅ CLEAN.**
- **No code changed.** Only a temporary probe test was added and removed.
- One documented minor divergence (group columns summed vs the paper's "average"; same argmax; SP reported
  as TotalScore for comparability) — already recorded as an assumption in the evidence doc; not a defect.
- **Full unfiltered suite: 18208 passed, 0 failed** (build 0 warnings / 0 errors).
- All three MSA variants are correct and optimal on the derived discriminating cases; NOT LIMITED.

### Sources (this session)
1. Notredame C, Higgins DG, Heringa J (2000) "T-Coffee." J Mol Biol 302:205-217 — full PDF pp.208-210 read.
2. Wikipedia "UPGMA" — https://en.wikipedia.org/wiki/UPGMA
3. Wikipedia "Multiple sequence alignment" / "Clustal".
4. Feng DF, Doolittle RF (1987) J Mol Evol 25:351-360. PubMed 3118049.


---

# Re-validation 2026-11-04 (campaign 2026-09, batch B09) — supersedes the verdicts above

- **Stage A verdict:** PASS-WITH-NOTES · **Stage B verdict:** PASS-WITH-NOTES after fixes (four defects found and fixed, see below) · **End-state:** ✅ FIXED (declared deviations remain in the algorithm doc §5.3).

## Stage A — description

Sources opened this time: the T-Coffee paper PDF (tcoffee.org, pp.207-210), the T-Coffee sources `evaluate.c` / `aln_convertion_util.c`, ClustalW 1.83 `pairalign.c`, Abouelhoda & Ohlebusch 2005 (PDF), Gusfield 1993 and Higgins & Sharp 1988 (bibliographic records via WebSearch). Findings against the previous description: (1) the "star" method was described as the Gusfield/Wikipedia center-star but its pairwise stage was a suffix-tree anchored heuristic, so the claim "pairwise alignments of a center-star" did not hold; (2) the Clustal-style distance claimed in the progressive description is not the ClustalW distance (ClustalW divides identities by the *shorter sequence length*, not by the alignment length); (3) T-Coffee extension was described as applying to "each pair of residues", implemented only for pairs of the primary library; (4) the T-Coffee weight "percent identity" was taken over the full alignment length (including gap columns) whereas the reference implementation counts aligned residue pairs only.

## Stage B — implementation, defects and fixes

| # | Defect | Evidence | Fix |
|---|---|---|---|
| F4 | `MultipleAlign` (k = 2) was not an optimal pairwise alignment: anchors constrain the path | 4/2000 random related pairs; e.g. SP 9 vs Biopython 24, 22 vs 27, −35 vs −3 | exact center-star (Gusfield): canonical NW for every pair, center = best total pair score; anchored variant kept as `MultipleAlignAnchored` |
| F5 | `AnchorBasedAligner`: overlapping anchors discarded by a greedy filter, LIS maximised the *count* of anchors, one-sided gaps scored affinely while DP gaps were linear (inconsistent `Score`), > 5000-base segments aligned by a diagonal heuristic, comments claimed "all MEMs" | unit tests (chain of overlapping anchors 10 vs 16 bases; Score ≠ re-scored rows) | weighted colinear chain with overlap trimming, linear scoring everywhere, exact Hirschberg for big gaps, comments corrected |
| F6 | `SelectCenterSequence` counted 4-mers with a private hash | B06 request | Core `CountKmersSpan` (identical counts) |
| F7 | T-Coffee extension only for primary pairs and percent identity over gap columns | 170/300 rows differ from the independent T-Coffee reference | on-demand extension for every residue pair; weight = ⌊100·identical/aligned⌋ |
| F8 | Progressive distance not the ClustalW distance; UPGMA ties decided by floating-point noise | `pairalign.c`; 1/300 random sets differ between exact-rational and double ties | identities / min length; ties within 1e-9 |

Cross-verification: independent Python implementations of all five methods reproduce the rows of 300 random sets exactly (see Evidence addendum); MCP tools added for every method; GapOpen is documented as unused by the linear-gap MSA family.

## Verdict

PASS-WITH-NOTES / PASS-WITH-NOTES, FIXED. Full fast tier: see `docs/Validation/review-2026-09/B09.md`.


## Audit r1 addendum (A1-15, B09 F51)

`MultipleAlignProgressive/Iterative/Consistency` accept `MsaOptions.Distance`; `ClustalWAffine` takes the guide-tree distance from ClustalW 2.1's own pairwise stage (`Seqeron.Genomics.ClustalW.ClustalWAligner.ClustalWPairwiseAlign`, an exact port of `FullPairwiseAlign`: affine local Smith-Waterman-Gotoh + Myers-Miller, IUB ×100, gaps 15/6.66). 3 600 pairs equal `clustalw -ALIGN` "Score:"; progressive/iterative rows equal an independent Python implementation on 140 sets. Default stays `Linear`. Tests: `SequenceAligner_ClustalWDistance_Tests` (17) + 2 MCP tests.


## Audit r1 addendum (A1-10, B09 F52)

Additive `MsaOptions.GapModel = MsaGapModel.Affine` on all five multiple aligners (MCP `gapModel=affine` honours `gapOpen`): exact natural affine sum-of-pairs objective (`SequenceAligner.SumOfPairsScore`), exact affine pairwise stage for the star methods, Gotoh three-state affine profile DP for the progressive / iterative methods (heuristic for k ≥ 3, equal to `GlobalAlignAffine` for k = 2), affine pair library for the consistency method. Oracles: independent Python (objective, exact optimum of 260 tiny sets, star/progressive/iterative/consistency rows). Tests: `SequenceAligner_MultipleAlignAffine_Tests` (16) + 2 MCP tests. Default stays linear.


## Audit r1 addendum (A1-12 / A1-16, B09 F53 / F54)

A1-12: the private UPGMA copy is gone (`Phylogenetics` never used `Alignment`; the reference was removed and `Alignment` now calls the canonical `PhylogeneticAnalyzer` builders through `TreeBuildOptions`); additive `MsaOptions.GuideTree` (`Upgma` default / `NeighborJoining` = ClustalW's tree, MCP `guideTree=upgma|nj`). The NJ tree and the progressive merge order equal the installed `clustalw` 2.1 (`.dnd` and "Group n" lines) on 420 DNA sets; the canonical NJ/UPGMA equal Biopython 1.88 NJ / scipy average linkage on 400 random matrices. A1-16: `ChainAnchors` is a range-maximum sparse DP (O(a log² a)) identical to the O(a²) scan on > 1 900 random, MEM-like and adversarial sets; the dead internal `MultipleAlignClassic` baseline is removed (the explicit benchmark fixture compares `MultipleAlign` with `MultipleAlignAnchored`).


## Audit r1 addendum (A1-15b / A1-10b, B09 F55 / F56)

`MsaDistanceMode.ClustalWQuick` (+ `MsaOptions.QuickPairwise`, public `Seqeron.Genomics.ClustalW.ClustalWAligner.ClustalWQuickPairwiseAlign`): exact port of ClustalW 2.1's fast k-tuple pairwise stage (`-QUICKTREE`), printed `Score:` equal on 8 257 pairs of the installed binary (k-tuple 1-4, window / topdiags / pairgap / absolute-score variants, IUB-N, partial-alignment cases); MCP `distance = linear | clustalw | clustalw-quick` with `ktuple / window / topDiagonals / pairGap`. New `Seqeron.Genomics.ClustalW.ClustalWAligner.MultipleAlignClustalW(sequences, ClustalWOptions?)` (+ MCP `multiple_align_clustalw`): step-by-step port of ClustalW 2.1's multiple-alignment stage for DNA (NJ guide tree with ClustalW's arithmetic and rooting, tree-derived sequence weights, tree similarities, delayed divergent sequences, position-specific gap penalties, shifted IUB matrix with `-TRANSWEIGHT`, Myers-Miller profile alignment); every row equal to `clustalw -TYPE=DNA -ALIGN -OUTPUT=FASTA -OUTORDER=INPUT` on 1 000 committed sets (+ 2 500 development sets) covering `-GAPOPEN -GAPEXT -TRANSWEIGHT -MAXDIV -NOWEIGHTS -NEGATIVE -QUICKTREE -KTUPLE -WINDOW -TOPDIAGS -PAIRGAP -PWGAPOPEN -PWGAPEXT`. Not ported (recorded as audit items): MUSCLE profile score (A1-10c), protein stage and protein-only penalties (A1-14).


## Audit r1 addendum (A1-13, B09 F58)

`Seqeron.Genomics.TCoffee.TCoffeeAligner.MultipleAlignTCoffee` (+ `TCoffeeLibrary`, `TCoffeeTreeNode`, `MsaOptions.ConsistencyEngine = TCoffeeLinked`, MCP `consistencyEngine`): exact port of the T-Coffee 13.41 program's progressive stage (library relaxation + sparse linked pair-wise DP, gap open = gap extend = 0) for an explicit primary library and guide tree: 800 / 800 committed random DNA sets equal `t_coffee` (relax 1 and 0; libraries from this repository and from the program). The earlier explanation (F7: `-extend_mode`, extension rescale) was wrong - `-extend_mode` has no effect with this DP. Default behaviour unchanged (`PaperExtension`). Remaining (A1-13b, DOABLE): the program's own primary libraries (`slow_pair` Myers-Miller + `dna_idmat`, `lalign_id_pair` SIM top-10, default `proba_pair`) and its k-tuple NJ guide tree; end to end today 21 / 150 sets equal `t_coffee -method slow_pair,lalign_id_pair`.


## Audit r1 addendum (A1-11, B09 F60)

"Not implemented: exact optimal MSA" is lifted for small k: `MultipleAlignExact` (k = 2 = `GlobalAlign*`; k >= 3 exact k-dimensional DP with natural-affine gap-history states and the Carrillo-Lipman bound, complexity guard `MsaOptions.ExactMaxStateCells`, <= 8 sequences linear / 6 affine; MCP `multiple_align_exact`). Equal to two independent Python exact programs, exhaustive enumeration and Biopython (k = 2) on 804 / 804 sets; the heuristic aligners never exceed it and reach it on 86-92 % of the small related sets measured (algorithm doc §4.7).


## Audit r1 addendum (A1-14, B09 F61)

Protein / substitution-matrix multiple alignment: every aligner except `MultipleAlignClustalW` has `ProteinSequence` / `string` + `MatrixScoring` overloads (BLOSUM62, PAM250, EDNAFULL; linear and affine; fractional gap scores) that share all dynamic programs, merge, profile, refinement, library, lattice and anchor code with the DNA overloads through the exact-integer `PairScoring` (the scalar scoring is its scale-1 case; all pre-existing DNA tests unchanged); `MatrixSumOfPairsScore`, `MultipleAlignmentResult.ExactTotalScore`, `ExactMsaResult.ScoreScale`; MCP `type = dna | protein`, `matrix` on `multiple_align*`. Rows equal an independent Python implementation on 238 sets, the exact optimum equals the lattice DP / Biopython / enumeration on 308 sets, 320 rows of the `t_coffee` progressive stage on protein equal, see Evidence. Not covered: ClustalW's protein profile stage (A1-10c(b)).


## Audit r1 addendum (A1-15b part b, B09 F62)

ClustalW 2.1's PROTEIN pairwise stages are exact ports: `ClustalWPairwiseAlign(a, b, ClustalWProteinPairwiseOptions)` (matrix GONNET250 / BLOSUM30 / PAM350 / identity x intScale, length-dependent gap opening `2 * matrixAvg * (PWGAPOPEN + ln MIN(len))`, `PWGAPEXT * intScale` in single precision) and `ClustalWQuickPairwiseAlign(..., ClustalWSequenceType.Protein, ...)` (k-tuple 1-2 over 25 residue codes, defaults 1 / 5 / 5 / 3); `SubstitutionMatrix.ClustalWGonnet250 / ClustalWBlosum30 / ClustalWPam350 / ClustalWIdentity` (canonical references: EMBOSS EBLOSUM30, Biopython GONNET1992); `MsaOptions.ClustalWProtein` feeds `MsaDistanceMode.ClustalWAffine | ClustalWQuick` for protein matrices; MCP `pwMatrix`, `pwGapOpen`, `pwGapExtend`. Printed `Score:` of the installed `clustalw -TYPE=PROTEIN` equal on 4 204 full-stage and 3 774 quick-stage pairs, protein MSA rows equal an independent Python implementation on 60 sets x 3 methods. Not covered: ClustalW's protein profile stage / `MultipleAlignClustalW` for protein (A1-10c(b)).

## Audit r1 addendum (A1-10c part b, B09 F63)

ClustalW 2.1's PROTEIN multiple-alignment stage is a step-by-step port: `Seqeron.Genomics.ClustalW.ClustalWAligner.MultipleAlignClustalW(IEnumerable<ProteinSequence> | IEnumerable<string>, ClustalWProteinOptions, MatrixScoring?)` = the DNA stage (F56) with the protein branches of `profileAlign` / `getProfileAlignMatrix` / `calcGapCoeff`: the matrix series chosen by the percent identity of the two profiles (GONNET80 / 250 / 120 / 350 / 160, BLOSUM80 / 62 / 45 / 30, PAM20 / 60 / 120 / 350, ID; `-NEGATIVE` = one matrix), the matrix- and length-scaled gap opening (`scale * matrixAvg * (float)(GAPOPEN / (logdiff * logmin))`), the residue-specific (Pascarella & Argos), hydrophilic-run and variable-region (`-NOVGAP`) gap penalties and the gap-separation distance (`-GAPDIST`), the protein pairwise stages of F62, and the options `-MATRIX -PWMATRIX -GAPOPEN -GAPEXT -PWGAPOPEN -PWGAPEXT -MAXDIV -NOWEIGHTS -NEGATIVE -QUICKTREE -KTUPLE -WINDOW -TOPDIAGS -PAIRGAP -NOPGAP -NOHGAP -NOVGAP -GAPDIST -HGAPRESIDUES`. Additive: `ClustalWProteinOptions`, `ClustalWProfileMatrix`, `SubstitutionMatrix.ClustalWBlosum40 / 45 / 80 / Pam20 / 60 / 120 / Gonnet40 / 80 / 120 / 160 / 350` (the BLOSUM / PAM tables are EMBOSS data files cell for cell), MCP `multiple_align_clustalw type=protein` (+ `matrix pwMatrix noPreferredGaps noHydrophilicGaps variableRegionGaps gapDist hydrophilicResidues scoreMatrix`); the DNA behaviour and every existing test are unchanged.

Oracle: 1 000 committed protein sets (2-25 sequences, <= 365 residues, 20 option variants, B/Z/X/O/U, duplicates, tiny sets): every row of `clustalw -TYPE=PROTEIN -ALIGN -OUTPUT=FASTA -OUTORDER=INPUT` identical (two `-NOVGAP` sets with the forced `gdist` below), two development panels (700 + 3 000 sets, other seeds) equal except 5 residual `-NOVGAP` sets. Residual and its source: with `-NOVGAP` and a two-sequence profile of > 60 % identity ClustalW reads the uninitialised member `ProfileBase::gdist` (undefined behaviour); the value is whatever the recycled heap chunk held (0, the user's `-GAPDIST`, or a stale residue code). The port emulates the usual value and `ClustalWProteinOptions.UninitialisedGapDistances` reproduces a specific run; 7 of 4 700 sets (0.15 %) are affected, all with `-NOVGAP`.

Not done (registered, A1-10d): user matrix files `-MATRIX=file` / `-PWMATRIX=file` (series files with limits), the interactive-menu end-gap options (`endGapPenalties`, `useEndGaps = true`; the command-line `-ENDGAPS` is a verified no-op), for which a Docker oracle package is prepared.


## Audit r1 addendum (A1-10d file part, B09 F64)

ClustalW's user-defined matrices are ported: `ClustalWUserMatrix.Parse` / `ClustalWMatrixFile.Parse` read the files of `-MATRIX=file` (one matrix or a `CLUSTAL_SERIES` file, at most 10 entries, scale `0.5 + (pcid - llimit) / ((ulimit - llimit)·2)`) and `-PWMATRIX=file` exactly as `SubMatrix::readUserMatrix` / `readMatrixSeries` do (NCBI / EMBOSS and unlabelled layouts, per-row x10 floating-point scale, lower triangle only, `letters + 1` rows, quirks of unknown header letters), through the same `getMatrix` port that serves the built-in tables (`ClustalWProteinOptions.UserMatrix / UserMatrixSeries`, `ClustalWProteinPairwiseOptions.UserMatrix`; `ClustalWUserMatrix.FromSubstitutionMatrix` accepts a canonical matrix); MCP `matrixFile` / `matrixFiles` / `pwMatrixFile`. Oracle: 240 committed sets (rows and 2 000+ pairwise `Score:` lines of the installed `clustalw` equal; 800-set development run: only the two documented `-NOVGAP` residuals differ).

Closed by the addenda below: A1-10d part 2 (end-gap options, F67) and part 3 (nucleotide matrices, F68).

## Audit r1 addendum (A1-10d part 2, B09 F67)

`ClustalWOptions` / `ClustalWProteinOptions` gained `UseEndGaps` (`UserParameters::useEndGaps`) and `EndGapPenalties` (`endGapPenalties`), the program's menu-only end-gap options (the command-line `-ENDGAPS` is a no-op); MCP `multiple_align_clustalw` `useEndGaps` / `endGapPenalties`. The program's silent abort (a negative first-pass profile score with end-gap penalties: no output file, exit status 0) is an explicit contract, `ClustalWAbortedException`. Oracle = the user-run Docker package `handoff/A1-10d` (patched `-ENDGAPS` handler; control = installed binary 340 / 340): 340 sets x 4 modes equal (306 + 306 aligned rows, 34 + 34 aborts, 340 + 340 control / useendgaps rows).

## Audit r1 addendum (A1-10d part 3, B09 F68)

ClustalW's nucleotide matrices are ported: `-DNAMATRIX` / `-PWDNAMATRIX` = IUB (default), CLUSTALW (`clustalvdnamt`, profile gap scale 0.66, pairwise 0.6667 / 0.751) or a user file (the F64 reader), `-TRANSWEIGHT` through the matrix' own Xref (profile) / the residue codes (pairwise); `ClustalWOptions.DnaMatrix / PairwiseDnaMatrix / UserDnaMatrix / PairwiseUserDnaMatrix / UserDnaMatrixUse`, `ClustalWDnaPairwiseOptions` + `Seqeron.Genomics.ClustalW.ClustalWAligner.ClustalWPairwiseAlign(.., options)`, MCP `dnaMatrix` / `pwDnaMatrix` / `dnaMatrixFile` / `pwDnaMatrixFile` / `userDnaMatrixUse`. Finding: `clustalw -DNAMATRIX=file -PWDNAMATRIX=file` reads and validates the file and then registers it under the PROTEIN slot, so the option has no effect on a DNA alignment (a defect of the program); the interactive menu applies the file - both behaviours are ported (`UserDnaMatrixUse.CommandLine` / `Applied`). Oracle: 360 sets (125 command-line runs, 235 interactive-menu runs): every row, 3 485 pairwise scores and 1 393 group-score lines equal; undefined behaviour with headers of fewer than 13 residues (writes outside the C++ matrix: 8 of 37 menu runs crashed) is documented, not modelled.

## Audit r1 addendum (A1-10c part a + a2, B09 F65 / F69 / F70)

`SequenceAligner.MultipleAlignMuscle` (+ `MuscleOptions`, MCP `multiple_align_muscle`) is a step-by-step port of MUSCLE **3.8.1551** (k-mer distance, UPGMB tree, ClustalW weights, log-expectation / SPN profile-profile DP with position-specific gap penalties, Kimura-distance tree refinement of changed subtrees; §4.9 of the algorithm doc). The installed `muscle` is 5.x (a different program), so the oracle is the MUSCLE v3.8.1551 binary built from the same source by the **Docker hand-off package `handoff/A1-10c-muscle`, run by the user: rows and output order equal on 420 / 420 sets (F69)**, no defect found. Audit part a2 (F70, F76) adds, implemented from the program's source and **verified against the binary on the second oracle round** (`handoff/A1-10c-muscle-r2`, run by the user: 630 recorded sets of 638, rows in the written order, trees / distance / weight files, `SP=` / `Score=` and the program's refusals **equal on 630 / 630 after six defects of the port found by the oracle were fixed**: the `kbit20_3` bit count, `-brenner` after the tree refinement, the leaf-index / sequence-id weight lookup of `-usetree`, negative zero in the files, `-maketree` ignoring `-distance2`, a one-sequence profile re-rooted; `SequenceAligner_MuscleOracleRound2_Tests`; 8 `-matrix blosum62nostar` sets could not be recorded by the round-2 harness and are re-run in `handoff/A1-10c-muscle-r3`, with `-matrix` for nucleotides and corner cases - awaiting the user's run): iterations >= 3 (`RefineHoriz` / `RefineVert` with anchors), the objective scores `-objscore sp/ps/dp/xp/spf/spm`, the weightings `none/henikoff/henikoffpb/gsc/clustalw/threeway`, `-termgaps`, the distances `kmer20_3/kmer20_4/kbit20_3/pwkimura/pwscoredist` and `pctid_kimura/pctid_log/edit/scoredist`, neighbour joining and `-root1/-root2`, `-brenner`, `-matrix`, `-usetree`, the files `-tree1/-tree2/-distmx1/-distmx2/-computeweights`, `-clusteronly`, and the command lines `-profile`, `-refine`, `-spscore`, `-ppscore`, `-maketree`, `-refinew`, `-sw` (MCP `muscle_msa_command`); the options the 3.8.1551 source compiles out (`-diags*`, `-hydro*`, `-gapopen2/-gapextend2/-gapambig`) are accepted with no effect. They are also tested against the published definitions and hand traces of the source (`SequenceAligner_MuscleOptions_Tests`, 41 tests).

## Audit r1 addendum (A1-13b, B09 F66): the T-Coffee 13.41 program's own libraries, guide tree and default method

`Seqeron.Genomics.TCoffee.TCoffeeAligner.MultipleAlignTCoffeeProgram` (+ MCP `multiple_align_tcoffee`) reproduces `t_coffee` 13.41 end to end: its `proba_pair` default (ProbCons pair-HMM), `slow_pair` (Myers-Miller with `idmat`, GOP -10 / GEP -1, or BLOSUM62), `lalign_id_pair` (Huang-Miller SIM top 10, residues mapped to the sequence by a second Myers-Miller alignment), the way the program merges several methods (a forked merge that returns list positions and therefore loses and duplicates entries), the k-tuple neighbour-joining guide tree (slow / fast NJ, rooting shared with the ClustalW port) and the progressive stage of A1-13. Verified against the installed program: 820 / 820 primary libraries (pairs, weights, counts), 1 480 / 1 480 guide trees and row sets (DNA and protein; plain, `slow_pair,lalign_id_pair`, single methods, reverse order, three methods), 100 / 101-sequence sets (fast NJ). F58's description of the primary library was corrected (`dna_idmat` is +10 / 0; the "gop -11" fit was `g + h k`). Open: RNA `proba_pair` (A1-13c), other `-method`s / tree modes / `-seq_weight` (A1-13d). Details: Evidence file, algorithm doc §4.10.


## Audit r1 addendum (A1-13c / A1-13d, B09 F71-F75): RNA `proba_pair` and the command-line options of the T-Coffee 13.41 program

`MultipleAlignTCoffeeProgram` now reproduces, row for row against the installed `t_coffee` 13.41 on 4 715 committed sets: RNA input (separate pair-HMM and `get_tot_prob`), `-relax_lib N`, `-filter_lib`, `-gapopen`, `-gapext`, `-cosmetic_penalty`, `-nomatch`, `-do_normalise`, `-tree_mode upgma`, `-distance_matrix_mode ktup / fast / idscore / no` with the `-distance_matrix_sim_mode` measures, `-seq_weight t_coffee` / weight files, `-weight no`, `-matrix`, `method@EP@GOP|GEP|MATRIX@value`, `clustalw_pair`, and the name sort of `-inorder aligned` (the "name-prefix quirk") with `-outorder`. Options are properties of `TCoffeeProgramOptions` or a flag string (`FromCommandLine`, MCP `options`, `names`). Open (DOABLE, B09.md A1-13d): the fasta-heuristic methods and `-quicktree`, `clean_slow_pair`, `hash_pair`, `biphasic_pair`, `exon*`, `promo_pair`, `blastr_pair`, `lalign_rs_s_pair`, `subop*`, `-dp_mode` variants, the `slow` / `cscore` distance modes. Blocked with proof: BLAST / PDB / structure methods.

## Audit r2 addendum (A2-38 ... A2-42, B09 F81-F86): input contract, size guards, parallel exceptions, cancellation

One input contract for every multiple-alignment entry point: null element -> `ArgumentNullException` (it was `NullReferenceException` on the ClustalW / MUSCLE DNA overloads and the Seqeron aligners' `DnaRows`), malformed text of a user tree / T-Coffee value -> `ArgumentException`; the three program ports share one empty-member message (the programs refuse empty input), the Seqeron aligners keep the all-gap row. T-Coffee `proba_pair` refuses pairs above 2^28 pair-HMM floats and the MUSCLE profile DP above 1e9 cells with a clear `ArgumentException` (both programs have no limit of their own and wrap / abort). The star aligners rethrow the original exception of a parallel pair stage (never `AggregateException`) and take `MsaOptions.MaxDegreeOfParallelism`. Every long-running aligner is cancellable (ambient token polled at row / iteration boundaries; `MsaOptions` / `ClustalWOptions` / `ClustalWProteinOptions` / `MuscleOptions` / `TCoffeeProgramOptions.CancellationToken`, `SequenceAligner.WithCancellation`; MCP tools take the request token). Tests: `SequenceAligner_InputContract_Tests`, `SequenceAligner_Cancellation_Tests`; TestSpec / Evidence sections of this unit.

## Audit r2 addendum (A2-3 / A2-4 / A2-6 / A2-7 / A2-8 / A2-45a, B09 F107-F109): residual differences, further pair-wise methods, distance sim modes

`MultipleAlignTCoffeeProgram` now equals the installed `t_coffee` 13.41 on all 7 715 committed sets (`tcoffee_program_options_oracle.tsv`; the 3 `KnownDifferences` and the `crashed <= 5` tolerance of the test were removed). The causes: the single-precision pair-list sums run over the sequences of a group in ASCENDING index order (`recode_tree`), and the external clustalw of `clustalw_pair` guesses the type of every pair file itself. New: `-method biphasic_pair | lalign_rs_s_pair | promo_pair | blastr_pair` (1 345 sets equal), the program's refusals `clean_slow_pair` / `hash_pair` / `subop1_pair` / `subop2_pair` / `cfast_pair` as `TCoffeeAbortedException` (160 / 160), every group mode of `-distance_matrix_sim_mode` and `idscore` (segmentation fault of the program on a gap in the first aligned row: `TCoffeeAbortedException`, exit status 11, heap dependent after the first 12 pair alignments). The "rooting tie that crashes the program" is not reachable (144 identical-sequence sets + 4 000 tie-rich sets: 0 crashes). Open (DOABLE, B09.md): A2-2 fasta heuristics, A2-4 `exon*_pair`, A2-5 `-dp_mode` variants, A2-6 `slow` / `cscore` / `clustalw` / `geometric` distance modes (`random` is not reproducible: the program's `rand` is seeded differently on every run; `aln`, `ktup2`, unknown distance modes and `cwph` / `kmeans` / unknown tree modes are reproduced as the program's refusals). A2-14f / A2-14g are registered cross-batch requests (B16 / B20), not B09 leftovers.

## Audit r2 addendum (A2-2 / A2-4 / A2-5 / A2-6, B09 F110-F113, WP29): FASTA heuristics, library-stage distance modes, exon pairs, generic dynamic programs

`MultipleAlignTCoffeeProgram` equals the installed `t_coffee` 13.41 on 14 443 of the 14 451 committed sets of `tcoffee_program_options_oracle.tsv` (the others are undefined-behaviour aborts of the program, below). New since the previous addendum: `-method fast_pair` (510 sets), `-distance_matrix_mode slow / cscore / clustalw / very_fast / geometric` and `-quicktree` (1 906; the guide tree and the sequence weights are computed after the relaxation, before the re-weighting), `exon_pair / exon2_pair / exon3_pair` with `_G_` templates (640), the dynamic programs of the progressive stage `-dp_mode gotoh_pair_wise / myers_miller_pair_wise / fasta_pair_wise / cfasta_pair_wise / very_fast_pair_wise / biphasic_pair_wise / glocal_pair_wise` with the column scores of `-extend_mode` (2 620), the program's refusals of 14 dp modes and 6 extend modes (720). Undefined behaviour of the program (proofs in B09.md F111 / F113): `idscore` identity after 12 pair alignments (heap before the matrix: exit 0 / 11 / 6 by working-directory path length for the same input), one-byte heap overflow of the row writer of `gotoh_pair_wise` / `biphasic_pair_wise` / `glocal_pair_wise` when an alignment has 8 mod 16 columns (8 oracle sets, exit 6 / -6, once the output lost its last column), `-extend_mode relative_triplet` (reads past a library list; `NotSupportedException`). `-distance_matrix_mode random` stays blocked. Not ported (B09.md A2-5): the remaining dp modes that run in the program (`lgp`, `ktup`, `viterbi*`, `procoffee`, `co`, `sw`, ...) and the extend modes `pc`, `mixt`, `quadruplet`, `g_coffee*`, `rna1-4`, `test` on a generic dp mode.

---

## Audit r2 addendum (A2-5 / A2-9 / A2-10 / A2-11 / A2-12, B09 F114-F117, WP30): `muscle_pair`, more dynamic programs, structure and BLAST methods

`MultipleAlignTCoffeeProgram` additionally reproduces, against the installed `t_coffee` 13.41: `-method muscle_pair` (460 / 460 sets; the old "rc 1" of `mafft_pair` / `muscle_pair` was the private plug-in directory the program points `MAFFT_BINARIES` / `PATH` at, not an impossibility; the 460 `mafft_pair` oracle sets are committed and wait for the MAFFT port, A2-19), the dp modes `gotoh_pair_wise_lgp` (618 / 620), `ktup_pair_wise` (250 / 250), `precomputed_pair_wise` (220 / 220 and 120 / 120 stops), `gotoh_pair_wise_sw` (450 / 500, the rest heap overflow with valgrind proof) and `test_pair_wise` (null allocation = deterministic abort 98 / 98, 50 / 50 equal without overflow, 272 overflow sets = undefined behaviour with proof), `procoffee_pair_wise` (460 / 460), `viterbi_pair_wise` (419 / 420) and the extend modes `pc` / `mixt` / `g_coffee` / `g_coffee_quadruplets` (754 / 760), `quadruplet` (359 / 360), `test` and `rna` / `rna1-4` without a contact library (467 / 470; the unequal sets are the row-writer overflow of F113), and, with T-Coffee's side of the interface ported and the external program's output as input, `TMalign_pair` (160 / 160), `mustang_pair` (160 / 160), `sap_pair` (150 / 150: SAP is not installed, the program switches to TM-align), `dali_pair` / `fugue_pair` (120 / 120 stops), `blastp_msa` (170 / 170 rows, 85 / 85 libraries from the BLAST XML) and `tblastx_msa` (101 / 101 rows, the libraries, 5 empty-library stops). New API: `TCoffeePairMethod.MusclePair / MafftPair / TMalignPair / MustangPair / SapPair / DaliPair / FuguePair / BlastpMsa`, `TCoffeeDpMode.GotohLgp / Ktup / Precomputed / GotohSw / Test`, `TCoffeeProgramOptions.StructureTemplates / StructureAlignerOutputs / BlastXml`, `Seqeron.Genomics.TCoffee.TCoffeeAligner.TCoffeeTMalignAlignment / TCoffeeMustangAlignment / TCoffeeBlastMsaLibraryEntries`; MCP `multiple_align_tcoffee` parameters `structureTemplates`, `structureAlignerOutputs`, `blastXml`. Registered remainders (B09.md): `viterbiL` / `viterbiD`, `linked_pair_wise_collapse`, `sim_pair_wise_lalign`, `co_pair_wise` (A2-21), the rna contact libraries, `blastp_o2a` / `tblastpx_msa` / psicoffee, `-mode 3dcoffee` (7 / 8), `-mode expresso` (BLOCKED, network), real SAP / DaliLite (Docker package `handoff/A2-12-sap-dali`, awaiting the user), FUGUE (BLOCKED, no source).

## Audit r2 addendum (A2-20, B09 F118, WP31): Kalign 3.3.5

`Seqeron.Genomics.Kalign.KalignAligner.MultipleAlignKalign` / `KalignRun` and `KalignProgram` (command line) port Kalign 3.3.5 (Myers bit-parallel distances, UPGMA / bisecting k-means guide tree, affine profile alignment in linear space, the program's matrices and gap options); MCP `multiple_align_kalign`, `kalign_command`. Rows equal the installed Debian `kalign` 1:3.3.5-1 on 526 / 526 runs (DNA / RNA / protein, every `--type` and gap option, 1 / 2 / 4 threads, long sets, up to 1 000 sequences) and 83 / 83 command lines. Quirks of 3.3.5 reproduced (tgpe only with gpe, `--type internal` = RNA, no profile gap-open flags, serial versus OpenMP recursion). MSF / Clustal formats of the command line, the non-quiet output and several inputs were added in A2-20b (F222): 251 / 251 further command lines equal the program (`KalignIo.cs`, `kalign_formats_oracle.tsv`).

## Audit r2 addendum (A2-19, B09 F119, WP31): MAFFT 7.505, stage 1

`SequenceAligner.MultipleAlignMafft` / `MafftOptions` and MCP `multiple_align_mafft` port the alignment of two sequences of MAFFT 7.505 (front end `replaceu` / `getnumlen`, the BLOSUM / Kimura scoring matrices and integer penalties of `constants.c`, `G__align11` with free end gaps); T-Coffee `mafft_pair` is wired to it. Rows equal the installed `mafft` on 884 / 884 pairs and the program's `mafft_pair` library on 460 / 460 T-Coffee sets. Registered DOABLE: three or more sequences and the progressive strategies (A2-19b), iterative refinement and the pair-library strategies (A2-19c).

## Audit r2 addendum (A2-27, B09 F120): EMBOSS alignment output formats

`EmbossAlignmentWriter` writes the 29 EMBOSS `-aformat` formats byte for byte (pairwise layouts with the program header and statistics, sequence-set layouts of any number of rows); MCP `write_alignment`. See `docs/algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md`.

## Audit r2 addendum (A2-27b, B09 F126): Biopython Bio.Align text formats

`AlignmentFormats` writes / reads fasta, a2m, clustal, phylip, nexus, stockholm as Biopython 1.88 (210 sets per format written byte for byte; readers equal on every file Biopython reads); MCP `format` / `names` parameters on the pairwise and multiple-alignment tools (canonical writers: `AlignmentFormats` and `EmbossAlignmentWriter`). Registered DOABLE: genomic-coordinate formats, EMBOSS-format readers, `.score_ascii`, 3+ row pair markup (A2-27c).

## Audit r2 addendum (A2-27c, B09 F224, WP52): Biopython coordinate formats bed, psl, chain

`AlignmentCoordinateFormats` (`Write` / `Format` / `Parse`, JSON description of a pairwise alignment) writes and reads the `Bio.Align` formats bed (`bedN` 3 - 12), psl (header, mask, wildcard, PSLX of nucleotides, translated-protein strands) and chain; MCP `write_coordinate_alignment` / `parse_coordinate_alignment`. 1 480 / 1 480 oracle rows equal Biopython 1.88 (620 writer rows byte for byte, 860 reader rows incl. the refusals; maf added in F226, mauve in F227). Registered (A2-27d): sam, exonerate, bigbed, bigmaf, bigpsl, readers msf / emboss / hhr / tabular, `.score_ascii`, `cons` pair markup, the CDS feature of protein PSLX.

## Audit r2 addendum (A2-23, B09 F127, WP34): ProbCons 1.12

`Seqeron.Genomics.TCoffee.ProbConsAligner.MultipleAlignProbCons` / `ProbConsRun` / `ProbConsPairs` / `ProbConsTrain`, `ProbConsParameters` and `ProbConsProgram` port ProbCons 1.12 (pair-HMM posteriors shared with T-Coffee's `proba_pair`, consistency transformation, expected-accuracy tree, progressive maximum-expected-accuracy alignment, glibc-`rand` iterative refinement, EM pre-training / training, annotation, all-pairs / Viterbi output, Clustal writer, MSF / Clustal readers); MCP `multiple_align_probcons`, `probcons_command`. Exit code, stdout, stderr and files equal the installed Debian `probcons` 1.12-14 on 407 / 407 command lines. Reproduced program defects: `-go` / `-ge` heap overflow for unequal profiles, gapped MSF input overflow (not in the oracle). Registered DOABLE: none for the algorithm.

## Audit r2 addendum (A2-26, B09 F128, WP34): POA 2.0

`Seqeron.Genomics.PartialOrderAlignment.PoaAligner.MultipleAlignPoa` / `PoaRun`, `PoaScoreMatrix` and `PoaProgram` port Lee's POA V2 (graph DP with the program's gap model, fusion into align rings, iterative / progressive / pair-score merging, `-fuse_all`, heaviest bundle, PO / PIR / CLUSTAL writers); MCP `multiple_align_poa`, `poa_command`. Exit code, standard output and the PO / PIR / CLUSTAL files equal the installed Debian `poa` 2.0+20060928 on 359 / 359 command lines. Registered DOABLE: MSA / PO input (`-read_msa*`, `-subset*`, `-remove*`, A2-26b), spoa and abPOA as separate programs (A2-26c).



## Audit r2 addendum (A2-26b, B09 F223, WP52): POA MSA / PO file input

`PoaProgram.Run` reads `-read_msa`, `-read_msa2`, `-read_msa_list` (PO, FASTA-PIR and CLUSTAL files, format detected from the first line) with `-subset` / `-subset2` / `-remove` / `-remove2`; exit code, standard output, the Read / Wrote lines and the PO / PIR / CLUSTAL files equal the installed `poa` on 687 / 687 command lines (random families aligned by the program, hand-made files, error exits). The `...Wrote n sequences` count of `-hb` runs now includes the bundle consensus sequences, as the program prints.
## Audit r3 addendum (WP35, A3-1 ... A3-7, B09 F129 - F135)

Input contract: ProbCons drops gap characters like the program's reader, POA reads non-ASCII text as UTF-8 bytes; empty list: six ports refuse with one message, MAFFT returns empty and writes one sequence back; resource limits with one exception style for needle / water / supermatcher / POA / ProbCons / MAFFT / ksw2 and the format readers; NaN / Infinity / overflowing penalties refused (EMBOSS ports, stretcher, ksw2, dual affine); cancellation polls in the ported pairwise programs, ksw2, T-Coffee DPs, MUSCLE refinement, anchors and distmat; `MuscleOptions.ProgramDefaults` (`-maxiters 8`, the program's real default); `-distance_matrix_mode random` with `TCoffeeProgramOptions.RandomSeed` (default 10 = `DEBUG_SRAND`), 310 sets equal.

- **Audit r3 (A3-9a, F150):** nucmer's `mgaps` clustering ported (`NucmerClusters.Cluster`, `GenomicAnalyzer.FindNucmerClusters`, MCP `nucmer_clusters`): 758 / 758 mgaps inputs and 700 / 700 `mummer | mgaps` pipelines equal; semantic differences to `AnchorBasedAligner` documented; postnuc / delta-filter / show-aligns (A3-9b) and the minimap2 chaining (A3-9c) registered.
- **Audit r3 (A3-9c, F151):** minimap2 2.26 seeding and chaining ported (`Minimap2Chaining`, MCP `minimap2_chains`): 450 / 450 chain sets, anchor arrays and PAF chain scores equal; the klib in-place radix sort (unstable) ported; base-level `-c` alignment registered.

- **Audit A4-4 (F156):** option boundaries measured on the programs: `OptionBoundaries_Oracle_Tests` (`option_boundary_oracle.json`, `generate_option_boundary_oracle.py`); the programs accept almost every value the audit listed (only k <= 0 / k > 28 rejected; etandem -threshold int.MinValue is a SIGFPE of the program, not "0 hits").

- **Audit A4-1 (F157):** `Minimap2Chaining.Chain` / `CollectAnchors`, `NucmerClusters.Cluster` poll the ambient cancellation token (mid-run cancel tests); MCP tools take the request token.

- **Audit A4-2 (F158):** resource guards: `Minimap2Chaining.CollectAnchors` / `Chain` (`MinimapMaxAnchors`), `NucmerClusters.Cluster` (`NucmerMaxClusterMatches`).
- **Audit A4-7 (F165 / F166):** minimap2 seeding options and the mapping stage ported: frequent minimizers (`mid_occ`, `mm_seed_select`, `rl`), `-f` / `-U` / `-e`, `-H`, `-T` (sdust), `-X`, `--for-only` / `--rev-only`; `Minimap2Chaining.Map` (primary / secondary marking, `-r b,B` long join via `mg_lchain_rmq` and the krmq AVL tree, `--rmq`, `dv`, mapq): 1 980 seed cases and 1 320 PAF cases equal the installed minimap2 2.26; MCP `minimap2_chains` gets the options and a `paf` mode. `-c` stays A3-9c2.

- **Audit r5 (A5-1 ... A5-3, A5-7, A5-9, A5-10; F167 - F169, F172 - F174):** minimap2 `X31Hash` sign extension and the C-string end of the query name (330 qname cases equal); resource guards and cancellation polls of the T-Coffee pair DPs (`TCoffeePairDpMaxBytes`, `PollCancellation`); the null / out-of-range contract of the secondary public entry points (`SequenceAligner_NullContract_Tests`); the EMBOSS sequence-input qualifiers `-sbegin -send -sreverse -slower -supper -scircular -snucleotide -sprotein` of the 16 programs (`emboss_seqopts_oracle.tsv`, 2 880 rows); minimap2 `-x` presets / `-F` / `-G` / the spliced chaining / the PAF text (2 420 / 2 420 PAF texts); Mash `bounds`, `dist` filters / table and `triangle` (660 / 660 byte-equal).
- **Audit r6 (A6-1 ... A6-10; F177 - F183):** the sequence-qualifier TEXT is resolved by a port of the ACD resolver over the qualifier universe of each program (`-sbegin1 5` of a one-input program, `-sbegin 3` after the files = `-sbegin2 3`, `=` forms, unique abbreviations, ambiguity errors: 2 080 ACD-log rows + 640 report rows equal); matcher `-gapopen` below `-gapextend` and the ACD integer rules (872 rows); null contract of the EMBOSS sets / report layer; supermatcher `-wordlen` above the targets (`Error: no kmers found`, 260 rows); minimap2 `-x PRESET` + an option equal to the default (`MinimapOverrides`, 2 860 PAF texts); streaming MinHash sketches (20 Mbp: 0.83 s / 0.5 MB, was 40 s / 4.1 GB) and the Mash refusals (80 error rows); the `[Explicit]` MSA benchmark replaced by deterministic scenario tests + `apps/Seqeron.Alignment.Benchmarks`.
- **Audit A3-9c2 / A5-9b / A5-9c / A5-9d (F187 - F190, WP45):** minimap2 2.26 as a program: the base-level alignment `-c` / `-a` (`align.c`, `Ksw2Aligner.ExtendS2` / `LocalScore` new, `ExtendZ2` / `ExtendD2` reused), the SAM writer, `--cs` / `--MD` / `--eqx`, spliced alignment with `--junc-bed`, the multi-segment paired-read mode (`mm_select_sub_multi`, `mm_seg_gen`, `mm_pair`), the program options (`ketopt`, `mm_check_opt`, `-x` cumulative, index parts `-I`, `--split-prefix`, `--alt`, `--qstrand`, `kseq` reader) and the `minimap2_map` MCP tool: 7 201 whole outputs of the installed program equal (2 700 + 2 100 + 2 401) and the four ksw2 SIMD kernels equal the C functions on 2 000 random inputs ([Minimap2_Base_Alignment.md](../../algorithms/Alignment/Minimap2_Base_Alignment.md)).

- **Audit A3-9b (F199, WP48):** nucmer `postnuc` ported (`NucmerPostnuc`, `NucmerSwAlign`, `LibstdcxxSort`, `GenomicAnalyzer.Nucmer`, MCP `nucmer`): the whole `.delta` / `.cluster` text of 434 installed-nucmer runs equal (multi-record, both strands, all option families, the abort paths); see docs/algorithms/Alignment/Nucmer_And_Delta_Programs.md.
- **Audit A3-9b (F200 - F202, WP48):** the MUMmer delta toolchain ported: `delta-filter`, `show-coords`, `show-aligns`, `show-snps`, `show-diff`, `show-tiling`, `dnadiff` (MCP `delta_filter`, `show_coords`, `show_aligns`, `show_snps`, `show_diff`, `show_tiling`, `dnadiff`): 2 442 / 2 442 oracle runs equal; dnadiff's perl-hash-ordered lines are non-deterministic in the program (documented, compared as sets).
- **Audit A3-9d / A3-9e / A3-9f (F204 - F209, WP49):** the rest of the MUMmer 3.23 package ported and compared with the installed binaries: `mummer` (700 + 2 500 runs), `promer` (320 + 1 920) and PROMER data in `show-aligns` / `show-snps` (and verified for `delta-filter`, `show-coords`, `show-diff`, `show-tiling`: 7 458 + 1 281 runs), `gaps`, `delta2blocks`, `mummer-annotate`, `run-mummer1`, `delta2maf`, `nucmer2xfig`, and the file naming / standard error of `nucmer -p` (MCP `mummer`, `promer`, `mummer_gaps`, `delta2blocks`, `mummer_annotate`, `run_mummer1`, `delta2maf`, `nucmer2xfig`; 576 tools); registered: `combineMUMs` + `run-mummer3`, `repeat-match` + `exact-tandems`, `mapview`, `mummerplot` (A3-9e2 - A3-9e4); see docs/algorithms/Alignment/Mummer_Package_Programs.md.
- **Audit A3-9e2 / A3-9e3 / A3-9e4 (F210 - F213, WP50):** the last programs of the MUMmer 3.23 package ported and compared with the installed programs: `combineMUMs` + `run-mummer3`, `repeat-match` + `exact-tandems` (the broken installed script and the intended pipeline), `mapview`, `mummerplot` (MCP `combine_mums`, `run_mummer3`, `repeat_match`, `exact_tandems`, `mapview`, `mummerplot`; 582 tools); see docs/algorithms/Alignment/Mummer_Package_Programs.md.
- **Audit A2-27d (F228 - F231, WP53):** Biopython `Bio.Align` sam and exonerate writers + readers, the readers msf / emboss / hhr / tabular and the CDS feature of protein PSLX (3 332 oracle rows, every format >= 200 rows equal to Biopython 1.88; the readers' inputs are EMBOSS / HH-suite / BLAST+ / fasta36 outputs); MCP `write_coordinate_alignment` / `parse_coordinate_alignment` extended. Registered: bigbed / bigmaf / bigpsl, T-Coffee `.score_ascii`, EMBOSS multi-row simple / srs / multiple.
- **Audit A2-26c (F232, WP53):** `spoa` 4.0.8 ported (`SpoaProgram` / `SpoaGraph` / `SpoaEngine`: the SIMD engine emulated lane by lane, getopt_long loop, bioparser parsers, all result modes, DOT): 441 / 441 command lines equal the installed program, MCP `spoa_command` (586 tools); `abpoa` registered.
- **Audit A2-27d (F233, WP53):** EMBOSS `unknown` / `multiple` / `simple` / `srs` of three or more rows (`alignConsStats` consensus markup, `EmbossMultiAlignment`, MCP `write_alignment`) equal the installed `aligncopy` on 800 outputs, and the pair-markup formats refuse more than two rows with the program's message (400 / 400).
- **Audit A2-27d (F234 - F237, WP53):** Biopython `Bio.Align` bigBed / bigMaf / bigPsl writers + readers (445 + 1 194 + 846 oracle rows, writers byte for byte with Biopython's zlib calls fed back) and the T-Coffee 13.41 `score_ascii` evaluation (300 / 300 alignments equal), MCP `write_big_alignment` / `parse_big_alignment` / `tcoffee_evaluate` (589 tools). The EMBOSS `tcoffee` format of three or more rows (F238, 240 / 240).


## Audit r2 addendum (A2-19b, B09 F283, WP64): MAFFT 7.505, stage 2 - three and more sequences

`SequenceAligner.MultipleAlignMafft` / `RunMafft` (and MCP `multiple_align_mafft`, now with 28 parameters and the program's standard error in the result) port the progressive strategies of MAFFT 7.505 for any number of sequences: the script's option mapping, `disttbfast` (6-mer / 10-mer distance, UPGMA of MUSCLE with mixed linkage, branch-length weights, `treebase`), `A__align` with the profile history, `Falign` with `fft.c` and `blockAlign2`, `G__align11`, the scoring models BLOSUM / JTT / TM / Kimura, and the second tree from the first alignment. The pair path of F119 runs through the same engine. Rows equal the installed `mafft` on 6 530 / 6 530 committed sets (28 strategy groups, at least 210 sets each: protein and DNA, 3 - 45 sequences, unusual symbols, every option) and the standard error on 6 310 / 6 310 sets without `--thread`; 884 / 884 pairs and T-Coffee `mafft_pair` 460 / 460 unchanged. Registered DOABLE: `--parttree` family, `--retree 0` outputs, `--add` / `--merge` / `--seed`, `--allowshift`, the memory-saving mode, `--aamatrix` / `--text`, and A2-19c (iterative, pair-library strategies).

## Audit r2 addendum (A2-19c, B09 F284, WP64): MAFFT 7.505, stage 3 - `--maxiterate`

`SequenceAligner.MultipleAlignMafft` / `RunMafft` accept `MafftOptions.MaxIterate` (FFT-NS-i / NW-NS-i with `--nofft`) and `ThreadsIterate`. Verified against the installed `mafft` 7.505-1 on 5 360 sets in 23 strategy groups: rows 5 360 / 5 360, standard error 5 140 / 5 140 (the `--thread` sets rows only). The threaded iterative step of the program is non-deterministic (10 runs, 10 outputs): refused with `NotSupportedException`; `--thread 4 --threadit 0` equals the single-thread result. Code commit `3eb16b8a5`. Still registered (DOABLE): `--localpair` / `--globalpair` / `--genafpair`, `--auto`, `--add` / `--addfragments` / `--keeplength` / `--seed` / `--merge`, `--clustalout` / `--inputorder`, `--parttree` family.

## Audit r2 addendum (A2-19c, B09 F285, WP64): MAFFT 7.505, stage 4 - the pair-library methods

`SequenceAligner.MultipleAlignMafft` / `RunMafft` accept `MafftOptions.PairLibrary` (`Global`, `Local`, `Genaf` = G-INS-1, L-INS-1, E-INS-1; `--maxiterate 0`) with `WeightI` and the pair stage's gap options. Verified against the installed `mafft` 7.505-1 on 13 386 sets in 57 strategy groups: rows 13 386 / 13 386, standard error 12 726 / 12 726 (the `--thread` sets rows only). Quirk found by the oracle and reproduced: `tbfast` shifts the matrix of every step by the offset of the distance from the tips, which is not zero for the negative distances that a pair library can give. Code commit `318f514a0`. Still registered (DOABLE): the iterative refinement with the pair library (G-INS-i, L-INS-i, E-INS-i), `--auto`, `--add` / `--addfragments` / `--keeplength` / `--seed` / `--merge`, `--clustalout` / `--inputorder`, the `parttree` family.

## Audit r2 addendum (A2-19c, B09 F286, WP64): MAFFT 7.505, stage 5 - the iterative pair-library methods

`SequenceAligner.MultipleAlignMafft` / `RunMafft` accept `MafftOptions.MaxIterate` together with `PairLibrary` (`--maxiterate N` with `--globalpair` / `--localpair` / `--genafpair` = G-INS-i, L-INS-i, E-INS-i). Verified against the installed `mafft` 7.505-1 on 13 620 sets in 60 strategy groups: rows 13 620 / 13 620, standard error 12 960 / 12 960 (the `--thread` sets rows only). Code commit `4a1176ff0`. Still registered (DOABLE): `--auto`, `--weighti 0`, `--add` / `--addfragments` / `--keeplength` / `--seed` / `--merge`, `--clustalout` / `--inputorder`, the `parttree` family, `--retree 0`.

## Audit r2 addendum (A2-19c, B09 F287, WP64): MAFFT 7.505, stage 6 - `--auto`

`MafftOptions.Auto` = `mafft --auto`: the strategy follows from the number of sequences and the longest sequence (L-INS-i, `--localpair --maxiterate 2`, FFT-NS-i, FFT-NS-2; 20 000 sequences and more refused). Verified against the installed `mafft` 7.505-1 on 2 508 sets in 11 strategy groups (every branch): rows 2 508 / 2 508, standard error 2 288 / 2 288. Code commit `791157446`. Still registered (DOABLE): `--weighti 0`, `--add` / `--addfragments` / `--keeplength` / `--seed` / `--merge`, `--clustalout` / `--inputorder`, the `parttree` family, `--retree 0`.

## Audit r2 (A2-12, B09 F296): `sap_pair` with the real SAP

`TCoffeeProgramOptions.StructureAlignerOutputs[SapPair]` (the raw `.sap_results` of SAP 1.1.3) switches `sap_pair` from the TM-align replacement to the program's own glue `sap_pair` (util_dp_drivers.c L2049): one library entry of weight 100 per aligned residue pair, mapped with `fix_seq_seq` (matrix blosum62mt for the typed library-file set). 130 / 130 user-run sets equal `t_coffee` 13.41 (115 rows, 15 stops). MCP `multiple_align_tcoffee` accepts `sap_pair` items. DaliLite and the reason of the stop where SAP left no file: `handoff/A2-12b-dali-sap-stderr` (awaiting the user's run).


## Audit r2 addendum (A2-19c stage 4, B09 F312 - F314, WP69): MAFFT 7.505 - the tree-splitting family, `--retree 0`, the tree and distance files

`--parttree`, `--dpparttree` (installed `mafft`: rows, names, tree files and standard error equal on every committed set), `--fastaparttree` (the scoring of FASTA 3.4 ported; 60 / 60 rows equal the user's run of the real `fasta34`; the raw battery of the user's Docker run is integrated in WP71 (F323 / F324: 340 raw outputs, 4 931 printed lines equal, 200 sets without `--quiet` equal)), `--retree 0`, `--treeout`, `--nodeout`, `--distout` (1 029 / 1 029). Tree / distance files with a pair library or `--maxiterate`, `--treein`, `--pileup`, `--randomchain` and `--large` remain registered (B09.md A2-19c-s4b / s4c).
- **Audit A2-19c stage 4 / A2-19c-s4b (F315 - F321, WP70):** the script `mafft` of MAFFT 7.505 as a command line (`MafftProgram.Run`: every option parsed and checked as the script does, the strategy derivation, the pipeline of ported programs, FASTA / CLUSTAL / PHYLIP output, `.tree` / `.hat2` / `.map` files, the standard error of the programs) with the tree / distance files for every strategy, `--weighti 0`, the option families of weighting, penalty, model and output, program failures and odd inputs, `--add` / `--keeplength` / `--mapout` / `--compactmapout`: 3 036 / 3 036 command lines equal the installed program (MCP `mafft_command`, 662 tools). Registered: `--skipiterate`, `--merge`, the `--addfragments` family, `--seed`, `--text`, `--allowshift`, `--memsave`, `--sp` ... (B09.md Leftovers, A2-19c-s5).
- **Audit A2-12b-s5 / A2-19c fasta34 battery (F322 - F325, WP71):** the user's run 10 (real t_coffee 13.41 + real DaliLite 3.3 on full-backbone structures, 60 sets, 272 calls) is integrated: DaliLite writes the `Query` / `Sbjct` alignment to HTML files, never to the standard output the glue reads, so `dali_pair` adds no library entry and the 15 sets with structures for every pair stop (exit status 1); the port equals 60 / 60 rows. The raw `fasta34` battery (340 outputs, 4 931 printed lines) and 200 `--fastaparttree` sets without `--quiet` equal the port (no engine change). Registered as Docker packages for the user: `A2-12b-s5-stderr`, `A2-12b-s6-dalilite-old`, `A2-19c-fastapair` (`--fastapair` / `--fastswpair`: the battery does not contain the alignment blocks `dndfast7` reads).
- **Audit A2-19c-s4c (F326 - F329, WP72):** the guide trees of MAFFT 7.505 beyond the UPGMA of the full matrix - `--treein` (`loadtree`), `--pileup`, `--randomchain` (`createchain`), `--large` / `--memsavetree` / `--memsavetreex` / `--stepadd` / `--youngestlinkage` (`compacttree`, with a pair library `nodepair`) -, `--memsave` and the switch to the memory-saving alignment for groups of more than 30 000 columns (`MSalignmm`, `Falign_udpari_long`), `--auto` for 20 000 sequences and `--skipiterate` are ported from the source: 3 414 + 636 + 7 + 1 sets (and a 100 000-sequence run) equal the installed program in return code, standard output, files and standard error. A nucleotide pair of 30 779 columns exposed that `Falign_udpari_long` codes a nucleotide as a complex number (the first 636 sets did not reach the ties of the correlation); corrected. Refused with proof: `--distout` where the script's `cp` names a random temporary directory (3 recorded runs each) or the program segfaults with a process id, and the undefined behaviour of `varpairscore`. Open (Leftovers): NaN / infinite branch lengths with `--genafpair`, `--add` with a pair library.
- **Audit A2-19c-s5 (F330 - F333, WP72):** `--skipiterate` (`dvtditr -E`: fixed subalignments of the guide tree, the warning for a value above the tree), `--core` / `--coreext` / `--corethr` / `--corewin` (`setcore`: the core of the alignment from the file `hat2`) and `--aamatrix` (a user-defined matrix: `loadaamtx`) are ported and equal the installed `mafft` on 210 + 209 + 209 sets, `--add` / `--addprofile` with `--maxiterate` (`dvtditr -K`) and `--addprofile` alone on 210 + 210 sets (return code, standard output, files, whole standard error); `--core` without a file `hat2` stops at "Make hat2." with an empty output, as the program does. One matrix file (a header and no row) makes the program read behind its line buffer (valgrind): refused. Registered (DOABLE): `--core --anysymbol` with a forced `--nuc` / `--amino` on letters outside the alphabet, and the rest of the list in B09.md Leftovers.
- **Audit A2-19c-s4c / s5 (F334 - F339, WP73):** the NaN / infinite branch lengths of a guide tree (the shared trace-back matrix `commonIP` of all dynamic programs, `--weighti 0` pair stage without matrix, the `dvtditr` stop, `sscanf` of `nan(...)`), `--core --anysymbol` with a forced alphabet, `--add` / `--addprofile` with a pair library (`tbfast -K -I`) and with `--large` / `--memsavetree` / `--stepadd` (`nodepair`), `--smoothing`: 324 + 240 + 330 + 330 + 323 sets equal the installed `mafft` in return code, standard output, files and the whole standard error; `--lhlimit` with a divided node equal on one heavy case (not in the fast tier). Registered, none blocked: `--merge`, the `--addfragments` family / `--hybridpair` / `--multipair` (`addsingle`), `--seed`, `--text`, `--allowshift` / `--unalignlevel`, `--sp`, `--anchors`, `--adjustdirection`, `--dash` (B09.md Leftovers).
- **Audit A2-19c-s5 (F340 - F341, WP74):** `--merge table` (subalignments: `readsubalignmentstable`, the constrained UPGMA tree with the inconsistent-pair loop, the checks of the groups in `disttbfast` / `tbfast` / `dvtditr`, the stop of `disttbfast` with exit status 0 and the file `GuideTree`) equals the installed `mafft` on 1 620 sets (a table number behind the block of the program's `calloc` is refused: valgrind invalid read / write); `--text` / `--textmatrix` (the 256-letter alphabet: `extendedmtx`, `overridematrix`, `calcfreq_extended`, `charfilter`, `f2cl -E`, `setcore` reading in the plain mode) equals it on 1 256 sets (`--text --oneiteration` is a segmentation fault of the program: refused). Open: `--seed` / `--seedtable` and the other options of B09.md Leftovers.
- **Audit A2-19c-s5 (F342, WP74):** `--seed file` / `--seedtable file` (`multi2hat3s`: the seeds as `_seed_` rows and the blocks of every pair of them; `disttbfast -E 1`, `tbfast -J` with the distances from the alignment and the structure weights, `dvtditr -l`; with a pair library and with `nodepair`) equals the installed `mafft` on 1 298 sets (return code, standard output, files, whole standard error); the oracle found five defects of the port (the `CU` group of `f2cl`, the empty `tbfast -J` after a stopped `disttbfast`, the stops of `disttbfast` and `tbfast -J -M`, the first character of `hat3.seed` in the `nodepair` branch). A hat3 line with fewer than nine fields uses uninitialised variables of the program (valgrind): refused. Open: the other options of B09.md Leftovers.
- **Audit A2-19c-s5 (F343, WP74):** `--shiftpenalty x` with `--globalpair` (the "trywarp" jump of `A__align`, `G__align11` and `partA__align`, `-Q` of every program) equals the installed `mafft` on 260 sets (return code, standard output, files, whole standard error). `--allowshift` and `--unalignlevel x` follow in F344.
- **Audit A2-19c-s5 (F344, WP74):** `--unalignlevel x` and `--allowshift` with `--globalpair` and no iterative refinement (the second pairwise alignment with the matrix shifted by the offset of the distance, the matrix of every step of the guide tree, the distances along a user tree) equal the installed `mafft` on 300 sets. Open (DOABLE, registered): the combination with `--maxiterate` (scoring matrices by distance class in `dvtditr`).
- **Audit A2-19c-s5 (F345, WP74):** `--unalignlevel x` / `--allowshift` with `--globalpair` and `--maxiterate` (`dvtditr -s`: one scoring matrix per class of distance, `partA__align_variousdist`) equals the installed `mafft` on 330 sets. Open (DOABLE, registered): the combination with `--sp`.

- **Audit A2-12b-s5-stderr (F351, WP76):** the standard error of the 15 stopped `dali_pair` sets (user-run, t_coffee 13.41) is the program's "You have not provided any method or enough Sequences[FATAL]" block in all 15 (sets 18, 29, 38 included); the port's message and `NoMethodStandardError` equal it. Open (DOABLE-awaiting-user): `handoff/A2-12b-s6b-dalilite-snapshots` (older DaliLite releases).

- **Audit A2-19c-addsingle (F352 - F354, WP76):** the program `addsingle` (`--addfragments` / `--addfull` / `--addlong` / `--addtotop`) with every pair option of the script, the programs of its chains (`dndpre -M 2`, `pairlocalalign -Y` / `-L`, `disttbfast -T -y`), `--treein` and `--codonpos` / `--codonscore` equal the installed `mafft` on 1 730 / 1 730 sets (return code, standard output, files, whole standard error). Open (DOABLE): `--lastpair` / `--lastmultipair` need `lastal` (the script stops with "Install LAST", as the reference does).
- **Audit A2-19c-adjustdirection / A2-19c-anchors (F355 - F356, WP76):** `--adjustdirection` / `--adjustdirectionaccurately` (with `--add*` and `--merge`) and `--anchors` equal the installed `mafft` on 840 / 840 sets (return code, standard output, files, whole standard error). Open (DOABLE): `--sp` (`D__align`, `D__align_variousdist`).
- **Audit A2-19c-s5 / A2-19c-last (F357 - F358, WP77):** `--sp` (`D__align`, `D__align_variousdist`, `D__align_ls`: the gap penalty of every cell weighted by the probability that the gap is new, from the table of the gap lengths of both groups; the progress and the check of the score on the standard error) equals the installed `mafft` on 1523 / 1523 sets (`sp` 210, `sp-opt` 210, `sp-iter` 227, `sp-pair` 210, `sp-tree` 210, `sp-unalign` 210, `sp-add` 246); refused with valgrind proof: `--sp --add` (`mtx[-1]`), `--maxiterate n --scoreout` (a freed block); `distFromABranch` of two sequences fixed for `--unalignlevel` / `--allowshift`. `--lastpair` / `--lastmultipair`: Docker package `handoff/A2-19c-last` (184 sets, every `lastdb` / `lastal` call logged) and `scripts/alignment/convert_last_returned.py`; integration plan in B09.md Leftovers (DOABLE-awaiting-user).
- **Audit A2-19c-hybrid / R14-16 (F359, F362, WP78):** `--hybridpair` without a fragment option equals the installed `mafft` on 1 199 / 1 199 sets (every `tbfast -S` and `pairlocalalign -Y` with threads and nothing added refused with valgrind proof; the zero `hat2` of `constraint == 0`; the `cat:` messages of missing parameter files); the guide-tree multiple aligners: exact speed-ups equal to the code before them (117 families), a k-tuple distance above `MsaOptions.FastDistanceCells` (400 million cells), parallel ProbCons posteriors: Progressive 30 x 1 500 bp 14.8 s -> 1.0 s, Consistency 12 x 600 12.3 s -> 1.3 s, ProbCons 10.8 s -> 5.4 s.
- **Audit A2-19c-fastapair2 run 3 (F373, WP82):** the complete `mafft` runs of the 253 sets equal the port (exit status 253 / 253, rows + names 47 / 47, standard error 253 / 253); the package script fixed (non-FASTA output, per-set error handling), run 4 (sets 254 - 288) needed.
- **Audit A2-19c-fastapair2 run 4 (F375, WP84):** sets 254 - 288 (CLUSTAL / PHYLIP / FASTA output, `--add` family, `--seed`, `--merge`, `--treein`, `--parttree`, `--text`, `--core`, `--thread 2`) equal the port: exit status 35 / 35, raw standard output 35 / 35, output file 1 / 1, direct `dndfast7` 35 / 35, raw `fasta34` calls 144 / 144, standard error 35 / 35 after the port of the threaded progress text of `tbfast` (`treebasethread`); all 288 sets of the package are compared, package finished.
- **Audit A2-19c-fastapair2 / A2-12b-s6b / A2-19c-rna / A2-19c-last (F369 - F372, WP81):** the second `--fastapair` run (253 sets) equals the port (551 / 551 raw calls, 253 / 253 direct runs, 253 / 253 standard errors; the complete-run rows need run 3); the three other returned packages were defective (rate-limited probe, `non-free` ViennaRNA, LAST selection by a wrong criterion + a heap overflow in `pairlocalalign -R`) and were corrected with their run-2 commands in the READMEs.
- **Audit A2-19c-last run 2 (F376, WP85):** LAST 1256 is ported (`Seqeron.Genomics.Last`, GPL-3.0-or-later: `lastdb`, `lastal`; 724 / 724 `lastal` calls and 827 / 827 `lastdb` calls of the user's package equal byte for byte) and `mafft --lastpair` / `--lastmultipair` (`pairlocalalign -R`, `readlastresx`, `block2reg`, `putlocalhom_last`, hat2 / hat3, `tbfast`, the stops of the script and of `dndpre`) equals the oracle in 104 of 204 sets (return code, standard output, files, standard error); the 100 sets in which `pairlocalalign -R` overflows its heap (a pair with i >= 1 and j >= n - i that has an alignment; valgrind invalid writes in 100 / 100) are refused. MCP `mafft_command_last` (new GPL server `Seqeron.Mcp.Last`); the MIT `mafft_command` is unchanged.
- **Audit A2-19c-rna run 2 (F374, WP83):** 150 sets analysed (families, refusals, determinism) and converted (`mafft_rna_oracle.tsv.gz`); the stops of the extended installation (51 sets with rc 1: DAFS / CONTRAfold missing, `--scarnapair` without `hat4`, protein `--mccaskill`) equal the port (`MafftInstallation`); 98 computed runs (`--mccaskill` 73, `--rnaalifold` 25) refused, DOABLE port open; 100 sandbox `--rnaalifold` sets added (the sandbox versions equal the archive); package run 3 (CONTRAfold + DAFS) needed.
- **Audit A2-19c-rna run 3 (F377, WP86):** 150 sets analysed and converted; `--contrafold` ported (`ContrafoldProgram`, `contrafoldwrap`, the RNA step of `tbfast`: `foldrna`, `Lalignmm_hmout`) and equal on 16 / 16 real runs and 138 / 138 sandbox runs with a structure weight (`--contrafold` 96, `--mccaskill` 42 with `mccaskillwrap`); `--dafs` 8 / 8 and `--dafspair` 8 / 8 stops equal (the public DAFS has no MAFFT interface); CONTRAfold is BSD 3-clause (MIT assembly + NOTICE); open: `mxscarnamod` (owner decision on its licence), RNAalifold partition function (ViennaRNA licence), `dvtditr` RNA branch; package run 4 (probes of CONTRAfold / MXSCARNA, DAFS diagnosis) needed.
- **Audit A2-12b-s6b run 2 (F378, WP87):** the user's run 2 (stopped after ~17 h) analysed: 1 539 / 1 539 name probes 404 (77 names x 20 bases), two archives kept - `DaliLite_3.3` (2017 capture) and `DaliLite.v4.1` (2024 capture) - read as text: neither holds code older than 3.3 (3.3 `CHANGES` is a version history from 2.3, Aug 2004); `Query` / `Sbjct` occur only in the HTML writers (`html.pl` / `htmljs.pl`), the shipped `-pairwise` logs have 0 such lines (as run 10: 0 / 272); the 2003 help page has no `-pairwise` (only `-align` -> `.dccp`). The 60 `dali_pair` sets and `TCoffeeDaliLiteAlignment` stay as locked in F351 / F322; the item is NOT closed as BLOCKED (truncated CDX of `ekhidna.../dali/`, Helsinki `v1 ... v5/` directories and CDX-listed text pages unasked): run 3 with the corrected package (nine script defects fixed, mock self-test). DaliLite 3.3 is under an academic licence (no redistribution; no extraction of modules), 4.1 is GPL-3.0-or-later but bundles DSSP-CMBI ("do not redistribute"): the tarballs are removed from the stored zip; the history of the public repository still holds them (owner decision).
- **Audit A2-19c-dash run 3 (F379, WP88):** the user's run 3 (127 `mafft --dash` runs, 37 direct client runs, 4 210 HTTP exchanges logged by a proxy) analysed and converted (`mafft_dash_oracle.jsonl.gz`); `mafft --dash` and the Go client `dash_client` ported (`MafftDashClient`, `IDashService`, `MafftInstallation.WithDash`, the `--dash` stage of the script, `f2cl -d`): equal on 35 / 35 client runs and 122 / 122 `mafft` runs; 5 + 2 runs refused with proof, 45 unlogged live runs derived from their logged sibling (39 equal, 6 by the server); the server is never contacted by the library (injected interface, no switch in MCP); package part 4 registered (`DASH_PART=4 ./run.sh`).

- **Audit A2-19c-dash part 4 (F382, WP91):** the user's part 4 (100 `mafft --dash` runs on 5 sets, 36 direct client runs with 12 flag sets, 2 828 exchanges) merged into `mafft_dash_oracle.jsonl.gz`; 134 of 136 runs equal, 2 refused with proof (tbfast heap overflow, process id in the message); the 599 + empty-body retry of `lookaround2.mix-00` modelled as recorded; `--originalseqonly` with `--clustalout` / `--phylipout` ported (stale bytes of `f2cl`, 288 outputs of the installed f2cl); the flags of the client read like Go's `flag` package (575 strings checked against Go); the chain of the programs for ONE input sequence ported (160 command lines of the installed mafft). Nothing more is needed from the user. See B09.md F382.
- **Audit A2-19c-rna run 4 (F380, WP89):** the 111 probes of `out/probes.json` compared with the port of CONTRAfold 2.02: output file of `contrafold predict --posteriors 0.01` **111 / 111 equal** (one defect fixed: `T` is read and printed as `U`, SStruct.cpp `FilterSequence`), standard output of `contrafold predict` (new `PredictStructure`, MEA decoding with gamma 6) **111 / 111 equal**; replay oracle with the real tables for `--weightr` > 0 (`mafft --contrafold` 72 + `mafft --mccaskill` 28 sets) **100 / 100 equal**; DAFS binary proof (`--mafft-out` / `--mafft-in` unrecognized, no "mafft" string); mxscarnamod outputs stored as oracle data, MXSCARNA / RNAalifold ports owner-gated (`LICENSES.md` section 5). See B09.md F380.
- **Audit A2-12b-s6b run 3 (F381, WP90):** the user's run 3 analysed: 2 548 / 2 548 (base, name) pairs answered (failed 0, nothing truncated), the two kept archives are again DaliLite 3.3 and 4.1, 93 REJECT + 5 TOO-LARGE are no release, the pages naming 2.4 / 2.4.1 / 3.1 link only `DaliLite.tar.gz` (licence-gated, never captured: 404); one script defect found (a silent cap of 150 of 189 CDX pages and a path filter: 146 captured pages never read), so A2-12b-s6 is NOT closed; run 4 (`run4_pages.tsv`, `DALI_MODE=run4`) is the next user command; no code change, the 60 `dali_pair` sets and `TCoffeeDaliLiteAlignment` stay as locked in F351 / F322.
- **Audit A2-12b-s6b run 4 (F383, WP92):** the user's run 4 analysed: 519 requests recounted (failed 0, nothing capped), 444 pages read, no archive kept, every archive link of 637 saved pages probed (404 / data file); newer releases 4.1 / 5 write `<query>.txt` and have no `DaliLite -pairwise` (cannot serve the glue); the 2005 service's `-pairwise` log has 0 `Query` / `Sbjct` lines (HTML only); the two `DaliLite.pdf` (87 998 bytes) were downloaded but not readable and not kept, and four linked hosts were never asked, so A2-12b-s6 is NOT closed; run 5 (`DALI_MODE=run5`, `./run.sh`) is the next user command; no code change, the 60 `dali_pair` sets and `TCoffeeDaliLiteAlignment` stay as locked in F351 / F322.
- **Audit A2-12b-s6b run 5 (F384, WP93):** the user's run 5 analysed: 1 743 requests recounted (failed 0), 910 name probes + the archive links all 404, 0 rows for the 9 archive CDX queries, no archive kept; the 7 PDFs read (the 2000 DaliLite application note and four tutorials of the Dali web server: no release number, no option, no standard-output format), 800 pages read (770 per-chain result pages without any link; 30 pages naming the releases 2.1 / 2.3 / 2.4 / 2.4.1 / 3.1, all licence-gated, undated archive link 404): no document says that any release prints the alignment to standard output; 888 of the 1 688 CDX-listed pages (199 not per-chain) were never read, so A2-12b-s6 is NOT closed; run 6 (`./run.sh`, about 2.5 - 3 h) reads all of them, the unasked links and 637 further name probes; no code change, the 60 `dali_pair` sets and `TCoffeeDaliLiteAlignment` stay as locked in F351 / F322.
- **Audit A2-12b-s6b run 6 repairs (F385, WP94):** the package script of the DaliLite-snapshot audit retried a malformed link (`.../casp5.html `, `.../Andreas Heger`: curl rc=3) for about 33 minutes (every curl error was read as transient) and could not be resumed; repaired: hrefs normalised before queueing (raw href logged), curl rc classified (`BADURL` final, `UNRESOLVED`, `GIVEUP` after at most 3 retries and listed as unanswered), `./run.sh run6 resume` (skips the final answers of the interrupted run, asks the rest, zip holds both parts), analysis script `--run6` reads a two-part run; `selftest_mock.py` SELFTEST OK with new scenarios 10 - 14. The audit item stays DOABLE-awaiting-user (run 6 to be completed with the resume); no product code changed.

