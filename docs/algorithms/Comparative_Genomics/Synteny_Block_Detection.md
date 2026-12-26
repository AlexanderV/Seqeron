# Synteny / Collinearity Block Detection

| Field | Value |
|-------|-------|
| Algorithm Group | Comparative Genomics |
| Test Unit ID | COMPGEN-SYNTENY-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Full (MCScanX pairwise collinearity, between two genomes and within one) |
| Last Reviewed | 2026-12-25 |

## 1. Overview

Synteny block detection finds chromosomal regions whose orthologous genes occur in the same order
(collinearity) between two genomes, or duplicated segments within one. `FindSyntenicBlocks` follows the pairwise stage of MCScanX [1][2]:
locally repeated anchors are collapsed, anchors are chained by dynamic programming in both orientations,
chains above a score cutoff are extracted without overlap, and each block must pass a collinearity E-value
test.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Synteny originally denoted homologous genes co-located on a chromosome; in modern comparative
genomics it denotes preservation of gene order across genomes descended from a common
ancestor [3]. *Collinearity* is the stricter form: "Collinearity, a more specific form of
synteny, requires conserved gene order." [1]. Anchors are homologous (orthologous or
paralogous) gene pairs; "anchor genes are more likely to be homologs" [1].

### 2.2 Core Model

MCScanX detects collinear blocks per pair of sequences (chromosomes) [1][2]. Each gene is replaced by its
rank along its sequence (sorted by start). Matches that share a gene and whose partners are at most
`OVERLAP_WINDOW = 5` genes apart are collapsed to one representative. Anchors are then chained:

```
Score(v) = max( MatchScore, max_u ( Score(u) + MatchScore + GapPenalty × NumberofGaps(u,v) ) )
NumberofGaps(u,v) = max(Δx − 1, Δy − 1),  both ≥ 0 and ≤ MAX_GAPS
```

with `MatchScore = 50`, `GapPenalty = −1`, `MAX_GAPS = 25` (a predecessor is rejected when either gap is
`> 25`). Chains with score ≥ `MATCH_SCORE × MATCH_SIZE = 250` are extracted by descending score; if a chain
runs into anchors already used, the DP is repeated on the unused anchors. A second pass with the genome-2
axis reversed yields inverted blocks. Each chain is kept only when

```
E = 2 · N!/(N−m)! · Π_i (l1_i · l2_i) / (L1 · L2)^(m−1)  <  E_VALUE = 1e-5
```

(`m` anchors in the chain, `N` collapsed matches inside its region, `l` base-pair distances between
successive anchors, `L` region lengths). For an isolated, evenly spaced run this gives E = 3.7e-3 (5 pairs),
1.5e-4 (6), 4.6e-6 (7), 1.2e-7 (8): **with the defaults at least 7 pairs are needed**, although the score
cutoff alone would admit 5.

The paper states "fewer than 25" intervening genes; the reference program (`mcscan.cc`, `dagchainer.cc`)
accepts exactly 25, and this implementation follows the program.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Supplied anchors are true orthologs (homologs). | Spurious anchors produce false collinear blocks. |
| ASM-02 | `Gene.Start` is a real coordinate and `Gene.GenomeId` names the sequence. | Gene order and the E-value come from coordinates; identical starts give a degenerate E-value. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every reported block has `GeneCount ≥ minAnchors`. | score ≤ 50 × anchors and score ≥ 50 × minAnchors. |
| INV-02 | Every reported block has score ≥ 50 × `minAnchors` and E-value < `maxEValue`. | Cutoff and `is_significant` [2]. |
| INV-03 | Within a block both gene ranks are monotone and each step has gaps ≤ `maxGap` on both genomes. | DP transition rule [2]. |
| INV-04 | `IsInverted = true` iff the genome-2 order decreases along the block. | Reverse pass [2]. |
| INV-05 | `Start1 ≤ End1`, `Start2 ≤ End2`; coordinates lie within parent gene spans. | min/max of parent gene coordinates. |
| INV-06 | Within one sequence pair and orientation, an anchor belongs to at most one block. | Used anchors are excluded [2]. |

### 2.5 Comparison with the reference

| Aspect | This implementation | MCScanX [2] |
|--------|---------------------|-------------|
| Anchor generation | caller (`orthologMap` or anchor pairs) | BLASTP hit list given by the user |
| Collapsing, DP, extraction, E-value | `CollinearityChainer.FindChains` (Infrastructure, port of [2]) | reference |
| Sequence pairs compared | `FindSyntenicBlocks`: genome-1 × genome-2 (`-b 2`); `FindSyntenicBlocksWithinGenome`: all pairs of one genome (`-b 1`) | `-b 0/1/2` |
| Multiple alignment across blocks (`.html`) | not produced | downstream of pairwise blocks |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `genome1Genes` | `IReadOnlyList<Gene>` | required | Genome-1 genes (any order) | non-null |
| `genome2Genes` | `IReadOnlyList<Gene>` | required | Genome-2 genes | non-null |
| `orthologMap` | `IReadOnlyDictionary<string,string>` | required | genome-1 gene id → genome-2 gene id | non-null |
| `anchorPairs` (`FindSyntenicBlocksFromAnchorPairs`) | `IEnumerable<(string,string)>` | required | many-to-many anchors | non-null |
| `genes`, `paralogPairs` (`FindSyntenicBlocksWithinGenome`) | `IReadOnlyList<Gene>`, `IEnumerable<(string,string)>` | required | one genome and its internal homologs, either order | non-null |
| `minAnchors` | `int` | 5 | `MATCH_SIZE`; score cutoff 50 × value | ≥ 1 |
| `maxGap` | `int` | 25 | `MAX_GAPS` (inclusive) | ≥ 0 |
| `maxEValue` | `double` | 1e-5 | `E_VALUE`; `+∞` disables the test | ≥ 0 |
| `overlapWindow` | `int` | 5 | `OVERLAP_WINDOW` | ≥ 0 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `SyntenicBlock.Start1/End1` | `int` | Genome-1 coordinate span (min..max parent gene positions) |
| `SyntenicBlock.Start2/End2` | `int` | Genome-2 coordinate span |
| `SyntenicBlock.IsInverted` | `bool` | True when genome-2 order is reversed |
| `SyntenicBlock.GeneCount` | `int` | Number of anchored gene pairs in the block |
| `SyntenicBlock.Identity` | `double?` | Mean `OrthologPair.Identity` of the block's anchor pairs (`CompareGenomes`); null when anchors are bare ids. MCScanX itself reports no block identity; the scale is that of the method that made the pairs (alignment identity, or 5-mer Jaccard similarity for k-mer RBH) |
| `SyntenicBlock.Score` | `double` | MCScanX chain score |
| `SyntenicBlock.EValue` | `double` | MCScanX block E-value |

### 3.3 Preconditions and Validation

Null arguments throw `ArgumentNullException`; a parameter outside the constraints of §3.1 throws
`ArgumentOutOfRangeException` (validated by `CollinearityChainer`). An
empty genome, or a sequence pair with fewer than `minAnchors` distinct anchors, yields no block. Anchors that
name an unknown gene id are skipped. Output order: by sequence pair, forward before inverted, by descending
score (as in the `.collinearity` file).

## 4. Algorithm

### 4.1 High-Level Steps

1. Rank genes along each sequence by (start, id); group anchors by sequence pair (the sequence whose name
   sorts first is the x axis, as in `read_data.cc`; on one sequence of one genome the earlier gene is x).
2. Skip pairs with fewer than `minAnchors` anchors.
3. `CollinearityChainer.FindChains`: collapse local repeats, DP chaining, extraction of non-overlapping
   chains, E-value test (forward, then reversed axis); for one sequence compared with itself, drop
   forward chains whose two segments overlap (`check_overlap`, tandem arrays).
4. Report `SyntenicBlock`s (coordinates, orientation, gene count, identity, score, E-value).

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

| Constant | Value | Source |
|----------|-------|--------|
| `Options.MatchScore` | 50 | `mcscan.cc` `MATCH_SCORE` |
| `Options.GapPenalty` | −1 | `mcscan.cc` `GAP_PENALTY` |
| `DefaultMaxGaps` | 25 | `mcscan.cc` `MAX_GAPS` |
| `DefaultMinAnchors` | 5 | `mcscan.cc` `MATCH_SIZE` |
| `DefaultMaxEValue` | 1e-5 | `mcscan.cc` `E_VALUE` |
| `DefaultOverlapWindow` | 5 | `mcscan.cc` `OVERLAP_WINDOW` |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `FindSyntenicBlocks` | O(n log n + a·w) per DP pass | O(n + a) | n genes, a anchors, w anchors within `maxGap` on x (worst case O(a²)); the DP is repeated when chains collide. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ComparativeGenomics.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs)

- `ComparativeGenomics.FindSyntenicBlocks(...)`: collinear blocks from a one-to-one anchor map.
- `ComparativeGenomics.FindSyntenicBlocksFromAnchorPairs(...)`: the same from many-to-many anchors.
- `ComparativeGenomics.FindSyntenicBlocksWithinGenome(...)`: duplicated segments inside one genome.
- Chaining and E-value: `Seqeron.Genomics.Infrastructure.CollinearityChainer` (also used by
  `ChromosomeAnalyzer`; MCP exposure of the intra-genome mode is `find_collinear_blocks_within_genome`).
- `ComparativeGenomics.VisualizeSynteny(blocks)`: renders one text line per block.

### 5.2 Current Behavior

Anchor generation (homology search) is the caller's task, as in MCScanX, which reads a finished BLASTP table;
`FindOrthologs`/`FindReciprocalBestHits` can supply it. The repository suffix tree is not used: the unit
chains gene positions and performs no substring search.

### 5.3 Conformance to Theory / Spec

**Reference confirmation (2026-12-25):** MCScanX (`github.com/wyp1125/MCScanX`, master) was compiled and
compared on random multi-chromosome inputs (random `-s`, `-m`, `-e`, `-w`): 1500 two-genome (`-b 2`) and
1500 one-genome (`-b 1`) cases, comparing sequences, gene count, score, E-value (to the printed precision),
orientation and coordinates. With the tie order of equal-score chain heads fixed in the reference
(`std::sort` leaves it unspecified) all 2932 + 1670 blocks are identical; the only extra blocks are those of
the deviations in §5.4. With the unmodified binary 3 of the 1500 two-genome cases differ through that tie
order. The delegation to `CollinearityChainer` changed no block on the two-genome inputs.

**Not implemented:** the multiple-alignment HTML output and the downstream analysis programs.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Equal-score chain heads are taken in ascending x order | Deviation | Only where `std::sort` order is unspecified | accepted | deterministic |
| 2 | Within one sequence, inverted blocks are not tested for segment overlap | Deviation | Blocks MCScanX drops are reported | accepted | MCScanX applies `check_overlap` to mirrored ranks; the real segments of an inverted chain cannot overlap |
| 3 | A single anchor has E ≥ 2 (reported only with `minAnchors = 1` and a permissive `maxEValue`) | Deviation | Degenerate settings only | accepted | MCScanX evaluates 0·log 0 = NaN and drops it |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty genome list / empty map | empty result | no anchors |
| 5–6 isolated collinear pairs | empty with defaults | E ≥ 1e-5 |
| < `minAnchors` anchors on a sequence pair | empty result | `feed_dag` condition |
| Gap > `maxGap` on either genome | chain breaks | `MAX_GAPS` |
| Reversed genome-2 order | inverted block | reverse pass |
| Tandem array within one genome (overlapping segments) | no block | `check_overlap` |
| Null argument | `ArgumentNullException` | input validation |
| Unknown gene id in an anchor | anchor skipped | `read_data.cc` |

### 6.2 Limitations

Pairwise (two genomes, or one against itself); no multi-genome alignment; block identity only when ortholog
pairs carry one; the E-value needs real base-pair coordinates.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var blocks = ComparativeGenomics.FindSyntenicBlocks(
    genome1Genes, genome2Genes, orthologMap).ToList();
// 7 adjacent forward anchors -> 1 block: Score=350, EValue=4.6e-6
string text = ComparativeGenomics.VisualizeSynteny(blocks);
```

**Numerical walk-through:** seven adjacent anchors, genes 100 bp apart: score = 7 × 50 = 350;
`L1 = L2 = 600`, `l = 100`, `N = m = 7`, so `E = 2 · 5040 · (100·100)^6 / (600·600)^6 = 10080 / 6^12 =
4.6e-6 < 1e-5`.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ComparativeGenomics_FindSyntenicBlocks_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ComparativeGenomics_FindSyntenicBlocks_Tests.cs) — covers `INV-01`..`INV-06`
- Evidence: [COMPGEN-SYNTENY-001-Evidence.md](../../../docs/Evidence/COMPGEN-SYNTENY-001-Evidence.md)

## 8. References

1. Wang Y, Tang H, DeBarry JD, Tan X, Li J, Wang X, Lee T-H, Jin H, Marler B, Guo H, Kissinger JC, Paterson AH. 2012. MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. *Nucleic Acids Research* 40(7):e49. https://doi.org/10.1093/nar/gkr1293 (full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC3326336)
2. MCScanX reference implementation, `mcscan.cc`, `read_data.cc`, `dagchainer.cc`, `permutation.cc`: https://github.com/wyp1125/MCScanX (accessed 2026-12-23)
3. Wikipedia contributors. Synteny. https://en.wikipedia.org/wiki/Synteny (accessed 2026-06-13).
