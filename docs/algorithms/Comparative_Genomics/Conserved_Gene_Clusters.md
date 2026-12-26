# Conserved Gene Clusters (Common Intervals)

| Field | Value |
|-------|-------|
| Algorithm Group | Comparative Genomics |
| Test Unit ID | COMPGEN-CLUSTER-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Production |
| Last Reviewed | 2026-12-25 |

## 1. Overview

Conserved gene clusters are groups of genes that occur together (as a contiguous block) in several genomes, a strong signal of shared regulation or functional association. This algorithm formalises a cluster as a **common interval** of the genomes' ortholog-group orderings: a set of ortholog-group labels that forms a contiguous window in *every* genome [1][2]. The result is exact (not heuristic): a set is reported iff it is an interval of all input genomes. With `maxGap > 0` the gap-tolerant model, **gene teams** [5][6], is used instead. `Gene.GenomeId` names the chromosome; no cluster occurrence spans two chromosomes. Chromosomes listed in `circularChromosomes` are circular.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A genome is read as the sequence of its genes in chromosomal order; each gene is mapped to an ortholog-group label so that homologous genes across genomes share a label. Genomes then become permutations (or, with paralogs, sequences) over the alphabet of group labels. Genes occurring in neighbouring locations in several genomes tend to be functionally related, and such clusters have highly conserved *content* even when internal *order* differs [1].

### 2.2 Core Model

An **interval** `[i,j]` of a permutation `Pk` (with `1 ≤ i < j ≤ n`) is the set of all elements located between positions `i` and `j` inclusive [1, §2]. A **common interval** of a family `P = {P1,…,PK}` is "a set of integers that is an interval of each `Pk`, `k ∈ [K]`" [1, Definition 1, citing Uno & Yagiura [3]]. Equivalently, a set of group labels is a conserved cluster iff in every genome some contiguous window contains exactly that set of labels (and nothing else) [1][2].

For sequences with repeated labels (paralogs/duplications), an interval is `I = Set(T[i..j])` for some window, and a common interval is a set that is an interval of every sequence — any matching window ("location") suffices [2, §2, Example 1].

Worked Example 1 [1]: for `P1 = Id7 = (1 2 3 4 5 6 7)` and `P2 = (7 2 1 3 6 4 5)`, the common intervals are `{1,2}, {1,2,3}, {3,4,5,6}, {4,5}, {4,5,6}, {1..6}, {1..7}`.

### 2.3 Gene teams (max-gap clusters)

Definitions of He & Goldwasser [6], which reduce to those of Béal et al. [5] when every family occurs once per chromosome. With δ > 0 and ∆ the position difference: a δ-subsequence has adjacent members at most δ apart; a set of families Σ' is a **δ-set** if each genome has a δ-subsequence whose families are exactly Σ'; a δ-set is a **δ-team** if it has a witness that no larger δ-set's witness contains. Here positions are gene ranks within a chromosome and δ = `maxGap` + 1. Example 12 of [6]: `C = <c**eda*b*ed>`, `D = <ab*ba**c*dee*a>`, δ = 2 (`maxGap` = 1) has non-trivial teams {a,b}, {d,e}, {a,d,e}; {a,d} is not even a δ-set.

### 2.4 Circular chromosomes

On a circular chromosome the genes are arranged on a circle, so a window may continue from the last gene to the first. **Common intervals** [8, §5–6]: a set is a common interval of circular, multichromosomal or mixed genomes if every genome has one chromosome on which it occurs uninterruptedly. For single circular permutations the complement of a common interval is one too [8, Lemma 3]; with several chromosomes this no longer holds [8, Example 5]. **Gene teams** [5, §5.2]: the distance is also measured across the end of the chromosome, a δ-chain is a δ-chain of some rotation, and a chain may go all around the circle (circular δ-chain). Example 4 of [8]: (123456), (245613), (641325) have, besides N and N minus one element, the common intervals {123}, {1234}, {1456}, {23}, {456}, {56}.

### 2.5 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | With `maxGap` = 0 every reported cluster is a label set contiguous in **every** genome | Common-interval definition [1, Def. 1] |
| INV-02 | Every cluster has size ≥ `minClusterSize` and ≥ 2 | Interval defined only for `i < j` [1, §2] |
| INV-03 | A set contiguous in some but not all genomes is excluded | "interval of *each* Pk" [1, Def. 1] |
| INV-04 | Fewer than 2 genomes ⇒ empty result | Common interval is a family (K ≥ 2) notion [1, §2] |
| INV-05 | Output is deterministic and order-independent | Enumeration over well-defined sets [3] |

### 2.6 Comparison with Related Methods

| Aspect | Common intervals (this) | Gene teams [Bergeron et al. 2002] |
|--------|-------------------------|-----------------------------------|
| Gaps inside a cluster | none (strict contiguity) | up to δ − 1 intervening genes allowed |
| Output | all conserved sets (nested ones included) | maximal δ-teams |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `genomes` | `IReadOnlyList<IReadOnlyList<Gene>>` | required | Genomes, each a gene list in chromosomal order | non-null |
| `orthologGroups` | `IReadOnlyDictionary<string,string>` | required | gene id → ortholog-group id | non-null |
| `minClusterSize` | `int` | 3 | Min distinct groups per cluster | raised to ≥ 2 internally |
| `maxGap` | `int` | 0 | Other genes allowed between neighbouring members; 0: common intervals, > 0: gene teams | ≥ 0 |
| `circularChromosomes` | `IReadOnlyCollection<string>?` | null | `Gene.GenomeId` values that are circular, in any genome | null or empty: all linear |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| return | `IEnumerable<IReadOnlyList<string>>` | Conserved clusters; each is the sorted list of its ortholog-group labels; clusters ordered by size then lexicographically |

### 3.3 Preconditions and Validation

`genomes` and `orthologGroups` must be non-null (else `ArgumentNullException`). Genes whose id is absent from `orthologGroups` are treated as window-breaking non-members. With fewer than two genomes the result is empty. Group labels are compared ordinally (case-sensitive). A negative `maxGap` throws `ArgumentOutOfRangeException`.

## 4. Algorithm

### 4.1 High-Level Steps

Common intervals (`maxGap` = 0):

1. Encode each genome as group numbers, chromosome by chromosome (missing genes and chromosome ends → non-members). A circular chromosome of n genes is followed by its first n − 1 genes, so every cyclic window is a linear one (at most twice the length).
2. For every other genome tabulate the number of distinct groups in each window (table of Algorithm CI [7]).
3. From each start in genome 0, grow the window to the right. For each newly seen group, mark its positions in every other genome and merge marked runs; the set of c groups is an interval of a genome iff one of its runs holds c distinct groups.
4. Report the distinct sets found in all genomes, sorted deterministically.

Gene teams (`maxGap` > 0, `FindGeneTeams`) [5][6]: restrict every genome to the groups common to all current parts and cut a genome at gaps larger than δ, recursing on each piece, until nothing changes; each fixed point is a team. On a circular chromosome the last and first piece are one when the distance across the end is at most δ.

### 4.2 Decision Rules

A window may not contain a foreign group: an interval is the set of *all* elements of the window [1, §2], so any non-member label encountered while extending a window terminates that location.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Common intervals | O(K · n²) + output | O(n²) | n = genes per genome, K = genomes; output alone can reach Θ(n³) characters (identical orders) |
| Gene teams | O(n²) for two genomes [6] | O(n · depth) | [6] reaches O(mn) time, O(m + n) space with in-place bookkeeping; here each subproblem holds its own index arrays |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ComparativeGenomics.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs)

- `ComparativeGenomics.FindConservedClusters(genomes, orthologGroups, minClusterSize, maxGap, circularChromosomes)`: common intervals, or gene teams when `maxGap > 0`.
- `ComparativeGenomics.FindGeneTeams(genomes, orthologGroups, maxGap, minClusterSize, circularChromosomes)`: gene teams (`maxGap` = 0 gives the maximal contiguous teams).

### 5.2 Current Behavior

Cluster identity is the *set* of labels (deduplicated, ordinal-sorted). Output is sorted by size then joined-label order. Within a chromosome the list order of the genes is used. The repository suffix tree is not used: the operation is set membership over windows, not substring search.

Verification: 12,000 random inputs (2–4 genomes, paralogs, ungrouped genes, several chromosomes, `maxGap` 0–3) agree with a Python brute force written from the definitions (all windows; δ-sets and witness maximality of [6]), 4,249 common intervals and 4,438 teams, no mismatch; the brute force reproduces Example 12 of [6]. Circular chromosomes: 25,000 further random inputs (2–4 genomes, 1–3 chromosomes, about two thirds circular, paralogs, ungrouped genes, plain permutations, `maxGap` 0–3; cyclic windows and cyclic δ-runs enumerated directly) agree, 4,964 common intervals and 10,799 teams.

### 5.3 Conformance to Theory / Spec

**Implemented:** common interval [1, Def. 1; 3]; sequences with duplicates [2]; δ-teams with homology families [6, Def. 7–11], generalised to K genomes and several linear chromosomes as noted in [5].

Circular chromosomes: common intervals [8, §5–6] and gene teams [5, §5.2]. The results are those of the published definitions; the algorithms are not the published ones for circles (the doubled sequence replaces the complement construction of [8], same O(n²) bound as the linear case here).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Positions | Choice | Distances are counted in genes, not base pairs ([6] allows either) | accepted | `maxGap` = intervening genes |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| < 2 genomes | empty | Family notion, K ≥ 2 [1, §2] |
| gene without ortholog group | never a member; breaks windows, counts as a gap gene for teams | interval = set of all window elements [1, §2]; [6] §3 |
| two chromosomes | no window or chain spans them | [6] Def. 1 (a chromosome is one gene sequence) |
| repeated group label | any matching window counts | sequence common interval [2] |
| no conserved set ≥ minClusterSize | empty | no common interval |
| null genomes / orthologGroups | `ArgumentNullException` | defensive contract |

### 6.2 Limitations

Ortholog grouping quality is the user's responsibility. With `maxGap` > 0 only maximal teams are reported.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// Two genomes, ortholog groups labelled "1".."7"; expects the common intervals of Example 1.
var clusters = ComparativeGenomics.FindConservedClusters(genomes, orthologGroups, minClusterSize: 2);
// => {1,2},{4,5},{1,2,3},{4,5,6},{3,4,5,6},{1..6},{1..7}
```

**Numerical walk-through:** P1=(1 2 3 4 5 6 7), P2=(7 2 1 3 6 4 5). The set {3,4,5,6} is positions 3–6 in P1 and positions 4,6,5,? — in P2 the labels 3,6,4,5 occupy positions 4–7, a contiguous window with exactly {3,4,5,6}, so it is a common interval. The set {2,3} is contiguous in P1 but 2 (pos 2) and 3 (pos 4) are not adjacent in P2, so it is excluded.

### 7.2 Performance Baseline

The algorithm is O(K·n²) plus output size. Release build, two unrelated 4,000-gene orders: about 0.2 s for common intervals (the previous implementation needed 108 s at 1,000 genes and ran out of memory at 2,000).

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ComparativeGenomics_FindConservedClusters_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ComparativeGenomics_FindConservedClusters_Tests.cs) — covers `INV-01`–`INV-05`
- Evidence: [COMPGEN-CLUSTER-001-Evidence.md](../../../docs/Evidence/COMPGEN-CLUSTER-001-Evidence.md)
- Related algorithms: [Reciprocal_Best_Hits](../Comparative_Genomics/Reciprocal_Best_Hits.md)

## 8. References

1. Bui-Xuan B-M, Habib M, Paul C. 2013. MinMax-Profiles: A Unifying View of Common Intervals, Nested Common Intervals and Conserved Intervals of K Permutations. arXiv:1304.5140. https://arxiv.org/abs/1304.5140
2. Didier G, Schmidt T, Stoye J, Tsur D. 2013. Extending Common Intervals Searching from Permutations to Sequences. arXiv:1310.4290. https://arxiv.org/abs/1310.4290
3. Uno T, Yagiura M. 2000. Fast Algorithms to Enumerate All Common Intervals of Two Permutations. Algorithmica 26(2):290–309. https://doi.org/10.1007/s004539910014
4. Heber S, Stoye J. 2001. Finding All Common Intervals of k Permutations. CPM 2001, LNCS 2089:207–218. https://doi.org/10.1007/3-540-48194-X_19
5. Béal M-P, Bergeron A, Corteel S, Raffinot M. 2004. An algorithmic view of gene teams. Theor Comput Sci 320:395–418 https://hal.science/hal-00619206
6. He X, Goldwasser MH. 2005. Identifying conserved gene clusters in the presence of homology families. J Comput Biol 12:638–656. https://cs.slu.edu/~goldwasser/publications/JCB2005.pdf
7. Schmidt T, Stoye J. 2004. Quadratic time algorithms for finding common intervals in two and more sequences. CPM 2004, LNCS 3109:347–358 (cited through [2] and [6]).
8. Heber S, Stoye J. 2001. Algorithms for Finding Gene Clusters. WABI 2001, LNCS 2149:252–263. https://www.techfak.uni-bielefeld.de/~stoye/files/wabi2001final.pdf
