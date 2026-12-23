# Phylogenetic Bootstrap Analysis

| Field | Value |
|-------|-------|
| Algorithm Group | Phylogenetics |
| Test Unit ID | PHYLO-BOOT-001 |
| Related Projects | Seqeron.Genomics.Phylogenetics |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Phylogenetic bootstrap analysis estimates how strongly the data support each grouping (clade) in an inferred tree. It is a probabilistic resampling procedure: the alignment columns are resampled with replacement many times, a tree is rebuilt on each pseudo-alignment, and the support of a branch is the proportion of replicate trees that recover it [1][2]. It is the standard way to attach confidence values to a phylogeny and should be used whenever a tree's branches need a quantitative support measure. The result is not exact but converges with the number of replicates; for fixed inputs and a fixed RNG seed it is reproducible.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A multiple sequence alignment has rows (taxa) and columns (homologous sites/characters). A distance-based tree (UPGMA or Neighbor-Joining) summarizes the pairwise distances into a branching topology. Each internal branch of a tree separates the taxa into two sets; the set of taxa below an internal node is a *clade* [2]. Bootstrap analysis asks: if we had sampled a slightly different set of characters, would we still recover the same clades?

### 2.2 Core Model

Given an alignment of length L over n taxa and a tree-building function T:

1. Build the reference tree T₀ from the original alignment and record its set of non-trivial clades C(T₀) [2].
2. For each replicate r = 1..B: draw L column indices uniformly with replacement from {0..L−1}, assemble a pseudo-alignment of the **same length L** keeping all taxa, and build a replicate tree Tᵣ [1][3]. Felsenstein (1985): the method "involves resampling points from one's own data, with replacement, to create a series of bootstrap samples of the same size as the original data" and one should "keep all of the original species while sampling characters with replacement" [1].
3. For each clade c ∈ C(T₀), its bootstrap support is

   support(c) = ( #{ r : c ∈ C(Tᵣ) } ) / B

   i.e. the fraction of replicate trees that contain the branch [2]. A branch of a **rooted** tree (UPGMA) is a clade; a branch of an **unrooted** tree (Neighbor-Joining) is a bipartition (split) of the taxa, wherever the replicate tree happens to be drawn from. ape `boot.phylo` chooses the same way (`rooted = is.rooted(phy)`) [4]. Lemoine et al.: "measure the support of every branch in the reference tree as the proportion of pseudo-trees containing that branch" [2]. Biopython's `get_support` computes `(count) * 100 / size` over `find_clades(terminal=False)` comparing clades by their terminal bitstring [3].

A group appearing in 100% of replicates has support 1.0 [1].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Characters (columns) are independent and identically distributed draws | Resampling distribution misestimates error; support values are biased [1] |
| ASM-02 | The reference tree's clades are the entities of interest; replicate-only clades are not scored | Support is undefined for groupings absent from the original-data tree [2] |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | 0 ≤ support(c) ≤ 1 for every reported clade c | support = count/B with 0 ≤ count ≤ B [2][3] |
| INV-02 | support(c) = k/B for some integer k | count is an integer number of matching replicate trees [3] |
| INV-03 | The reported clades equal exactly the non-trivial clades of the reference tree | only `C(T₀)` is scored [2][3] |
| INV-04 | For fixed (alignment, B, methods, seed), the result is identical across runs | resampling is the only randomness and is seeded |
| INV-05 | A clade recovered in every replicate has support 1.0 | count = B ⇒ B/B = 1 [1] |

### 2.5 Comparison with Related Methods

| Aspect | Felsenstein bootstrap (this) | Transfer bootstrap (TBE) |
|--------|------------------------------|--------------------------|
| Branch match | exact leaf-set identity (binary) [2] | gradual transfer distance [2] |
| Behavior on large trees | support drops with a single misplaced taxon | more robust to rogue taxa |

**TBE (Lemoine et al. 2018 [2]; `supportType: TransferBootstrapExpectation`).** For a reference split b with p taxa on its smaller side, the transfer distance to a replicate split b* is `min(H, n − H)` (H = Hamming distance of the side vectors), `φ(b)` its minimum over **all** replicate branches, leaf branches included (so φ ≤ p − 1), and `TBE(b) = 1 − mean(φ)/(p − 1)`. All trees are read as unrooted; splits with p < 2 have no value. For a rooted reference tree (UPGMA) the two branches below the root are one split: each is reported under its own clade key with the same value, as `booster`, which keeps the root and writes a support on both branches.

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `sequences` | `IReadOnlyDictionary<string,string>` | required | Named aligned sequences | non-null, ≥2 entries, equal length |
| `replicates` | `int` | 100 | Number of bootstrap replicates B | ≥ 1 |
| `distanceMethod` | `DistanceMethod` | `JukesCantor` | Pairwise distance model | — |
| `treeMethod` | `TreeMethod` | `UPGMA` | Tree-construction method | UPGMA or NeighborJoining |
| `seed` | `int` | 42 | RNG seed for resampling | any int; fixed ⇒ reproducible |
| `jumble` | `bool` | `true` | Randomize the taxon order in each replicate (ape `boot.phylo`: "to avoid artificially too large bootstrap values associated with very short branches" [4]) | — |
| `blockSize` | `int` | 1 | Adjacent columns resampled together (ape `boot.phylo(block = )`; 3 = codons): L/blockSize blocks are drawn with replacement | ≥ 1, L a multiple of it |
| `supportType` | `BootstrapSupportType` | `Felsenstein` | `Felsenstein` or `TransferBootstrapExpectation` | — |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| return | `IReadOnlyDictionary<string,double>` | Map from clade key to support proportion in [0,1]. A key is the leaf names below that node of the reference tree, in ordinal order, joined by `\|`; a name containing `\|` or starting with `'` is single-quoted with inner quotes doubled |

### 3.3 Preconditions and Validation

- `sequences == null` → `ArgumentNullException`.
- `sequences.Count < 2` → `ArgumentException` (a tree needs ≥2 taxa).
- `replicates < 1` → `ArgumentException` (the denominator must be ≥1).
- `blockSize < 1` or an undefined `supportType` → `ArgumentOutOfRangeException`; L not a multiple of `blockSize` → `ArgumentException` (for such lengths ape drops trailing columns or, via R recycling, repeats them).
- A null sequence or unequal sequence lengths raise `ArgumentException` (from `BuildTree`).
- Distance computation uppercases bases and ignores gaps/ambiguous characters (per `CalculatePairwiseDistance`); clade comparison is by leaf-name set, case-sensitive on taxon names.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate inputs; build the reference tree T₀ and collect its non-trivial branches (clades for UPGMA, splits for NJ).
2. Initialize a support counter to 0 for each reference branch.
3. For B replicates: resample L column indices with replacement (seeded RNG), randomize the taxon order (`jumble`), build the replicate tree, and increment the counter of every reference branch present in it.
4. Return counter/B for each clade.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Branch identity (Day 1985, the canonical `CollectClusters` also used by Robinson–Foulds): leaves are numbered along the reference tree, so each reference cluster is an interval of numbers; a replicate cluster is the same set iff it has that interval and size. For NJ both trees are read from the first input taxon, which turns a split into the cluster on the other side. Names are compared ordinally; branch lengths and labels are ignored.
- Only non-trivial branches are scored: clades of 2..n−1 taxa (UPGMA), splits with at least 2 taxa on each side (NJ). NJ with fewer than 4 taxa therefore returns an empty map.
- Ties: UPGMA and NJ break ties by taxon order. NJ ties are frequent (with 4 taxa, Q(A,B) = Q(C,D) always, which is the same split), and programs may resolve them differently.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Bootstrap(B replicates, n taxa, L sites) | O(B · (n·L + n³)) | O(n² + n·L) | Each replicate resamples L columns (n·L) and rebuilds an O(n³) distance tree; clade matching is O(n) per internal node |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [PhylogeneticAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs)

- `PhylogeneticAnalyzer.Bootstrap(sequences, replicates, distanceMethod, treeMethod, seed, jumble, blockSize, supportType)`: runs the resampling, returns clade→support values.
- `PhylogeneticAnalyzer.TransferBootstrapSupport(referenceTree, replicateTrees)`: TBE for trees built elsewhere (the interface of `booster`); O(n²) per replicate.
- `PhylogeneticAnalyzer.TransferBootstrapStatistics(referenceTree, replicateTrees, distanceCutoff = 0.3)`: booster's auxiliary outputs, the depth p and average transfer distance of every internal branch and the transfer index of every taxon (`-S`, `-d`); see 5.5.
- `PhylogeneticAnalyzer.ConsensusTree(trees, method, p, rooted)` (`PhylogeneticAnalyzer.Consensus.cs`): strict, majority-rule (p) and extended majority-rule consensus of a set of trees; see 5.6.
- Reuses `BuildTree` / `CalculateDistanceMatrix` / `BuildTreeFromMatrix` (reference and replicate trees) and `CollectClusters` (branch matching).

### 5.2 Current Behavior

- The reference tree is built once from the original data in input order; its non-trivial branches define the keys of the result. Branches unique to replicates are never reported.
- One `Random(seed)` instance drives column resampling and jumbling.
- **Search reuse:** the repository suffix tree was evaluated and is **not used** — this unit has no substring/pattern search.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Resampling alignment columns with replacement to a pseudo-alignment of the same length L, keeping all taxa [1][3].
- Support = proportion of replicate trees containing the branch [2][3].
- Clades for rooted (UPGMA) trees, splits for unrooted (NJ) trees; randomized taxon order per replicate (ape `boot.phylo` [4]). Biopython `get_support` compares clades only [3], which for an NJ tree depends on where each replicate is drawn from.
- Checked against ape 5.7.1: on 5000 identical replicate trees per data set (12 data sets, NJ and UPGMA, 102 branches) the counts equal `prop.clades` exactly.

**Intentionally simplified:**

- Support is returned as a **proportion in [0,1]** rather than a percentage; **consequence:** multiply by 100 to obtain the value reported in Felsenstein (1985)/Lemoine (2018) [1][2].

**Not implemented:**

- (none) - the consensus tree is `ConsensusTree` (5.6) and booster's auxiliary outputs are `TransferBootstrapStatistics` (5.5).

**Checks.** Block resampling: ape 5.7.1 `boot.phylo(block = 3, B = 100000)`, NJ and UPGMA, within Monte Carlo error. TBE: `booster -a tbe` (built from the authors' source; no code copied) on 300 random reference/replicate tree sets (5–40 taxa, polytomies), 5497 branches, maximum difference 5e-7 (booster prints 6 decimals).

### 5.5 Booster auxiliary outputs (R3-WP-F)

`TransferBootstrapStatistics` returns, per internal reference branch with p >= 2 (p = taxa on the smaller side, booster's `topo_depth`), the **average transfer distance** (booster `-S` column `MeanMinDist`, `-r` `avgdist`) and the TBE support `1 - average/(p - 1)`, and per taxon the **transfer index** (`-S` section `Taxon / tIndex`). The index follows `tbe()` in booster.c: in one replicate, for every branch with `norm = distance/(p - 1) <= c` and `p >= ceil(1/c + 1)` (c = `-d`, default 0.3), the taxa that must move between the reference split and its closest replicate split (`species_to_move`: the smaller of the differing and the agreeing sets; ties for the closest replicate branch go to the first one in the post-order of the replicate tree, here as booster) are counted once; the count of a taxon is divided by the number of such branches (0/0 = NaN, as in booster, so a replicate without a close branch makes every index NaN), summed over the replicates, times 100 / number of replicates. The two branches at a bifurcating root are listed separately and both enter the index (as booster, see the root note in 4.2). Oracle: `booster -a tbe -S -d c` built from the authors' source on 600 random reference/replicate sets (9-40 taxa, polytomies, c in {0.1, 0.2, 0.3, 0.5, 1}): 11,731 branches (depth and average distance identical) and 14,382 taxon indices (5,877 finite, the others NaN in both) with a maximum difference of 5e-7 (printed digits). Locked in `PhylogeneticAnalyzer_Consensus_Tests.TransferBootstrapStatistics_MatchesBooster`. MCP: `transfer_bootstrap_statistics`.

### 5.6 Consensus tree (R3-WP-D)

`ConsensusTree` builds the strict (clades in every tree), majority-rule M_l (Margush & McMorris 1981: clades in more than half of the trees, or in at least p times the number of trees for p > 0.5; ape `consensus(p = )`, PHYLIP CONSENSE `MR`/`Ml`) or **extended majority-rule** (CONSENSE `MRe`: the majority clades, then the other clades by decreasing frequency while compatible, i.e. nested or disjoint, with all already taken) consensus of trees on one taxon set. Unrooted (default, as ape and CONSENSE) compares splits and roots the result next to the first leaf of the first tree (keys name the side without it); `rooted: true` compares clades (ape `rooted = TRUE`, Biopython). Clades are the canonical `CollectClusters` clusters (Day 1985), counted once per tree; the result tree is assembled from the nested family, internal nodes carry their frequency (ape `node.label`) and no branch lengths. The extended rule is not unique when incompatible clades have equal frequency (PHYLIP's order follows its hash table); ties are taken in ordinal clade-key order, and the result was checked to be a valid greedy consensus in those cases. Oracle: ape 5.7.1 on 3 x 300 random tree sets (4-14 taxa, binary and multifurcating, 1-20 trees) for strict and p = 0.5/0.7/0.8, rooted and unrooted: 2,400 consensus trees per seed with identical split frequencies; PHYLIP 3.697 `consense` for strict, MR and MRe (1,800 trees per seed; MRe equal up to the tie rule); Biopython strict/majority (rooted). Locked in `PhylogeneticAnalyzer_Consensus_Tests`. MCP: `consensus_tree`. Because every branch is identified by its leaf list, `ConsensusTree` and the transfer-bootstrap methods reject trees whose keys would exceed `MaxCladeKeyCharacters` (5e7) with `ArgumentException`.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Support as proportion [0,1] vs percentage | Assumption | Units/labeling only | accepted | ×100 = published percentage |
| 2 | NJ ties may be resolved differently from ape | Deviation | ≤0.01 on tie-rich short alignments (7 taxa, 80 columns: 0.853 vs 0.861; all 277 of 20000 differing replicate topologies had an exact Q tie) | accepted | Tie resolution is not defined by the method |

`Bootstrap(sequences, DistanceOptions, ...)` applies complete deletion / gamma rates to the reference and every replicate matrix (as ape `boot.phylo` with a tree function passing them to `dist.dna`). MCP `bootstrap_support` exposes `seed` (42), `completeDeletion`, `gammaShape` and limits `replicates` to 10000.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| `sequences == null` | `ArgumentNullException` | input contract |
| fewer than 2 sequences | `ArgumentException` | cannot build a tree |
| `replicates < 1` | `ArgumentException` | denominator must be ≥1 |
| all-identical sequences | ties are broken at random: an arbitrary reference clade of k of n taxa gets about 1/C(n,k) under UPGMA; 1.0 only with `jumble: false` | ape `boot.phylo` jumble [4] |
| two well-separated groups | support 1.0 for each group | distances invariant under column resampling (Evidence Dataset 1) |

### 6.2 Limitations

- Distance-based bootstrap inherits UPGMA's molecular-clock assumption; support reflects the chosen distance/tree method, not maximum-likelihood or parsimony.
- Support is sampling-noise sensitive for small B; the value is only reproducible for a fixed seed.
- `Bootstrap` itself returns only per-branch support of the reference tree; build a consensus of replicate trees with `ConsensusTree`.

**Undefined distances.** When a pair in the alignment, or in any resampled replicate, has no finite distance (no comparable site, or saturated JC69/K80, e.g. p ≥ ¾ under the default `JukesCantor`), no tree exists for it and `Bootstrap` throws `ArgumentException` (as ape `nj`/`boot.phylo` and SciPy `linkage` reject non-finite distances). Use `PDistance` for very divergent or very short alignments.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var sequences = new Dictionary<string, string>
{
    ["A"] = "AAAAAAAAAA",
    ["B"] = "AAAAAAAAAA",
    ["C"] = "GGGGGGGGGG",
    ["D"] = "GGGGGGGGGG",
};
var support = PhylogeneticAnalyzer.Bootstrap(
    sequences, replicates: 100, distanceMethod: PhylogeneticAnalyzer.DistanceMethod.PDistance, seed: 42);
// support["A|B"] == 1.0 and support["C|D"] == 1.0
// (every resampled column set leaves d(A,B)=d(C,D)=0 and the A/B-vs-C/D p-distance 1,
//  so every replicate recovers the same {A,B},{C,D} topology — Felsenstein 1985)
```

### 7.2 Performance Baseline

This is an O(B·n³) algorithm (B replicates, each an O(n³) tree build). Measured baseline (informal, `dotnet test --no-build`, .NET runtime, Apple-silicon dev machine, 2026-06-13): the PHYLO-BOOT-001 fixture of 10 tests — which includes runs of 100, 50, 40, 30, 25, 20 and 10 replicates on 3–4 taxon alignments — completes in ≈10 ms total. The property-based invariant `Bootstrap_KnownReplicateCount_SupportsAreQuantizedToCountOverReplicates` (INV-2) is the O(n²)+ property test required by the Definition of Done.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [PhylogeneticAnalyzer_Bootstrap_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Phylogenetics/PhylogeneticAnalyzer_Bootstrap_Tests.cs) — covers `INV-01`..`INV-05`
- Evidence: [PHYLO-BOOT-001-Evidence.md](../../../docs/Evidence/PHYLO-BOOT-001-Evidence.md)
- Related algorithms: [Tree_Construction](Tree_Construction.md), [Tree_Comparison](Tree_Comparison.md)

## 8. References

1. Felsenstein, J. 1985. Confidence Limits on Phylogenies: An Approach Using the Bootstrap. Evolution 39(4):783–791. https://doi.org/10.1111/j.1558-5646.1985.tb00420.x (text retrieved via https://www.osti.gov/biblio/6044842).
2. Lemoine, F., et al. 2018. Renewing Felsenstein's phylogenetic bootstrap in the era of big data. Nature 556:452–456. https://pmc.ncbi.nlm.nih.gov/articles/PMC6030568/
3. Biopython contributors. Bio.Phylo.Consensus (`bootstrap`, `bootstrap_trees`, `get_support`). https://raw.githubusercontent.com/biopython/biopython/master/Bio/Phylo/Consensus.py (accessed 2026-06-13).
4. Paradis, E. et al. ape 5.8-1: `R/dist.topo.R` (`boot.phylo`, `prop.clades`), `man/boot.phylo.Rd`, `R/nj.R`. https://raw.githubusercontent.com/cran/ape/master/ (accessed 2026-12-23).
