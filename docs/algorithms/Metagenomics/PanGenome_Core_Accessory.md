# Pan-Genome Construction (Core / Accessory / Unique)

| Field | Value |
|-------|-------|
| Algorithm Group | Metagenomics / PanGenome |
| Test Unit ID | PANGEN-CORE-001 |
| Related Projects | Seqeron.Genomics.Metagenomics |
| Implementation Status | Complete (clustering per PANGEN-CLUSTER-001) |
| Last Reviewed | 2026-09-28 |

## 1. Overview

Pan-genome construction partitions the gene-cluster (ortholog group) repertoire of a set of genomes into the **core** genome (gene families present in essentially all genomes), the **accessory / dispensable** genome (present in some but not all), and the **unique / strain-specific** genome (present in exactly one genome) [1][2]. It additionally summarises gene-level diversity with **genome fluidity** [3] and classifies the pan-genome as **open** or **closed** using the Heaps'-law decay exponent of newly observed gene clusters per added genome [2][6]. The partitioning is exact given a cluster occupancy table; the openness call delegates to the canonical Heaps' law fit averaged over all genome orderings (`FitHeapsLaw`, micropan `heaps()`).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

The pan-genome of a clade is the union of all gene families across its genomes; the core genome is their intersection [1][2]. Because rare gene families and rare genomes are hard to estimate, gene-level similarity is also summarised by genome fluidity, a metric robust to sampling [3]. Whether continued sequencing keeps revealing new genes (open) or saturates (closed) is assessed with Heaps' law [2][6].

### 2.2 Core Model

Let there be `N` genomes and a set of gene-family clusters, each cluster having an *occupancy* = number of distinct genomes containing it.

- **Core:** present in at least `coreFraction` of the genomes, i.e. `occupancy / N ≥ coreFraction` (Roary `-cd 99`: "a gene being in at least 99% of samples" [4]). This is a fractional (percentage) test — **not** `floor(coreFraction · N)`: e.g. a 2-of-3 (66.7%) cluster is *not* core under a 0.99 threshold.
- **Unique (strain-specific / cloud):** occupancy = 1 [1][2].
- **Accessory (dispensable / shell):** all remaining clusters [2].

**Genome fluidity** [3]:

```
φ = ( 2 / (N(N−1)) ) · Σ_{k<l} (U_k + U_l) / (M_k + M_l)
```

where `U_k`, `U_l` are the numbers of gene families found only in genome `k` and only in genome `l`, and `M_k`, `M_l` are the total numbers of gene families in `k` and `l` [3]. The per-pair term `(U_k+U_l)/(M_k+M_l)` is the symmetric difference over the union (by size) of the two genomes' family sets.

**Fluidity variance** [3] (`EstimateGenomeFluidity`, MCP `genome_fluidity`): the jackknife estimate

```
σ² = ((N−1)/N) · Σ_i (φ⁽ⁱ⁾ − φ)²,   φ⁽ⁱ⁾ = ( 2 / ((N−1)(N−2)) ) · Σ_{k<l; k,l≠i} (U_k + U_l) / (M_k + M_l)
```

(Eqs. 2-3; the printed Eq. 2 sets the exponent outside the sum, which would make σ² identically zero because the deviations of a leave-one-out U-statistic sum to zero; it is the sum of squares of the Efron–Stein jackknife). Undefined (NaN) for N < 3.

**Pan-genome size power law** [2][7] (`FitPanGenomePowerLaw`, MCP `fit_pan_genome_power_law`): the number of gene families in N genomes follows `P(N) = κ · N^γ`. For every N = 1..G the pan-genome size is taken over the genome combinations and the law is fitted by (unweighted, linear-scale) least squares to the **medians** of these distributions ([7] Fig. 3b: "a least-squares fit of the power-law pangenome function to medians. The exponent γ > 0 indicates an open pangenome species"). All C(G,N) combinations are used up to `maxCombinations` (default 1000, a choice of this library), otherwise that many random ones (fixed seed). Median sizes never decrease with N, so γ > 0 whenever they grow at all, also for curves that level off; the new-gene exponent α below is the sharper criterion.

**Open vs closed (Heaps' law)** [2][5][6]: the number of *new* gene clusters contributed by the `k`-th genome, observed over **random genome orderings**, follows `n_new(k) = K · k^(−α)`; micropan `heaps()` samples the new-cluster counts over `n.perm` random orderings at `k = 2..N` (Seqeron averages over all orderings in closed form, the n.perm → ∞ limit) and minimises `J = sqrt(Σ(y − K·x^(−α))²)/|x|` over `K ∈ [0,10000]`, `α ∈ [0,2]`. The pan-genome is **open** when `α < 1` and **closed** when `α > 1` [2][5]. Because the fit averages over orderings, the call is independent of the order in which genomes are supplied; clusters seen in a single genome contribute a flat expected curve (each appears first at any position with probability 1/N).

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Gene families (clusters) are well defined and stable across genomes | Mis-clustering shifts occupancy and therefore the core/accessory/unique partition |
| ASM-02 | The new-gene curve follows a power law in genome index | The α estimate (and open/closed call) is unreliable for non-power-law accumulation |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | core, accessory, unique are pairwise disjoint and partition all clusters | each cluster is classified by exactly one branch on its occupancy |
| INV-02 | CoreGeneCount + AccessoryGeneCount + UniqueGeneCount = TotalGenes | direct consequence of INV-01 |
| INV-03 | core ⟺ occupancy / N ≥ coreFraction (present in ≥ coreFraction of genomes); unique ⟺ occupancy = 1 | Tettelin/Roary definition [1][2][4] |
| INV-04 | 0 ≤ GenomeFluidity ≤ 1 | each pair term ∈ [0,1]; φ is their convex average [3] |
| INV-05 | identical gene content ⇒ φ = 0; pairwise-disjoint ⇒ φ = 1 | U_k = 0 for all pairs (resp. U_k + U_l = M_k + M_l) [3] |
| INV-06 | CoreFraction = CoreGeneCount / TotalGenes (0 if TotalGenes = 0) | definitional |
| INV-07 | open ⟺ Heaps decay exponent α < 1 (N ≥ 3, else Closed) | Tettelin/micropan [2][6] |

### 2.5 Comparison with Related Methods

| Aspect | Genome fluidity [3] | Pan/core size curves [2] |
|--------|---------------------|--------------------------|
| Sensitivity to rare genes/genomes | robust | sensitive |
| Output | single 0..1 dissimilarity | growth curves + open/closed call |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| genomes | `IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>>` | required | genome id → its genes (id + sequence) | null or empty → empty result |
| identityThreshold | double | 0.9 | CD-HIT global identity for clustering (delegated to `ClusterGenes`) | 0..1 |
| coreFraction | double | 0.99 | fraction of genomes a cluster must occupy to be core | 0..1; Roary default 0.99 [4] |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| CoreGenes / AccessoryGenes / UniqueGenes | `IReadOnlyList<string>` | cluster IDs per partition |
| Statistics.CoreFraction | double | CoreGeneCount / TotalGenes |
| Statistics.GenomeFluidity | double | Kislyuk fluidity φ ∈ [0,1] |
| Statistics.Type | `PanGenomeType` | Open or Closed |

### 3.3 Preconditions and Validation

`null` or empty `genomes` returns an all-empty `PanGenomeResult` (no exception). Sequences are clustered by the CD-HIT greedy model in `ClusterGenes` (PANGEN-CLUSTER-001); case is ignored, the alphabet is detected and nucleotide genes are compared on both strands (cd-hit-est `-r 1`). With `N < 3` the open/closed exponent is not estimable and the result is `Closed`. With `N < 2` there are no genome pairs and fluidity is 0.

## 4. Algorithm

### 4.1 High-Level Steps

1. Cluster all genes into ortholog groups (`ClusterGenes`), giving each cluster an occupancy (distinct genome count).
2. For each cluster: core if `occupancy / N ≥ coreFraction` (present in ≥ coreFraction of genomes), else unique if occupancy = 1, else accessory.
3. Compute genome fluidity over all genome pairs from each genome's cluster-ID set [3].
4. Build the presence/absence matrix of the clusters (`CreatePresenceAbsenceMatrix`, membership by the genome each member came from) and fit Heaps' law with the canonical `FitHeapsLaw` (all-orderings mean curve, micropan objective); Open if α<1, else Closed; N<3 → Closed [2][5].

### 4.2 Decision Rules, Scoring, Reference Tables

- coreFraction default 0.99; clustering identity default 0.9; Roary uses BLASTP identity default 95% and core 99% [4].
- α threshold = 1.0 (open below, closed at/above); minimum genomes for the fit = 3 [2][6].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| ConstructPanGenome | O(g²·s) | O(g) | g = total genes, s = sequence length (all-vs-all clustering dominates) |
| Genome fluidity | O(N²·C) | O(N·C) | N genomes, C clusters; pairwise set differences |
| Heaps α fit | O(N·C + N²) | O(N·C) | closed-form mean over all orderings (delegated to `FitHeapsLaw`) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [PanGenomeAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.cs)

- `PanGenomeAnalyzer.ConstructPanGenome(genomes, identityThreshold, coreFraction)`: clusters genes, partitions into core/accessory/unique, computes fluidity and open/closed type.
- `PanGenomeAnalyzer.GetCoreGeneClusters(clusters, totalGenomes, threshold)`: core-gene identification (the Registry `IdentifyCoreGenes` referent) — filters clusters with occupancy / totalGenomes ≥ threshold (fractional, Roary).
- `PanGenomeAnalyzer.EstimateGenomeFluidity(matrix | genomes)`: Kislyuk φ and its jackknife variance.
- `PanGenomeAnalyzer.FitPanGenomePowerLaw(matrix | genomes, …, maxCombinations)`: κ·N^γ fit to the median pan-genome sizes (`PanGenomeAnalyzer.SizeEstimators.cs`).
- `PanGenomeAnalyzer.DeterminePanGenomeType` (private): delegates to `FitHeapsLaw(CreatePresenceAbsenceMatrix(...))` (PANGEN-HEAP-001).
- `PanGenomeAnalyzer.CreatePresenceAbsenceMatrix`, `AnalyzeAccessoryGenes` (strict 1 < occupancy < N), `FindGenomeSpecificGenes` (occupancy = 1).

### 5.2 Current Behavior

Clustering uses the in-repo CD-HIT greedy clusterer (PANGEN-CLUSTER-001), not BLAST. The repository **suffix tree was evaluated and not used**: this unit performs set-occupancy counting and arithmetic over already-formed clusters, not substring/occurrence search, so the suffix tree does not apply (exact-match occurrence enumeration is irrelevant here). The open/closed exponent is obtained from the canonical `FitHeapsLaw` (micropan `heaps()` objective over the all-orderings mean curve); the former single dictionary-order log-log regression (with zero-novelty steps floored to 1) was removed in the 2026-09 review.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Core = occupancy / N ≥ coreFraction (present in ≥ coreFraction of genomes); unique = occupancy 1; accessory = remainder [1][2][4].
- Genome fluidity φ = (2/(N(N−1)))·Σ_{k<l}(U_k+U_l)/(M_k+M_l) [3].
- Open ⟺ Heaps decay exponent α < 1, α from the permutation-averaged micropan `heaps()` fit [2][5].

**Intentionally simplified:**

- Gene clustering: CD-HIT global identity (port of its band alignment) instead of BLAST all-vs-all (see PANGEN-CLUSTER-001); **consequence:** cluster boundaries (and thus occupancy) may differ from a BLAST-based pipeline for divergent homologs.

**Companion estimators:**

- The jackknife variance [3] is `EstimateGenomeFluidity`, the size power law κ·N^γ [2][7] is `FitPanGenomePowerLaw`. The two-sample z-test of [3] is not part of this unit (compare `Fluidity` and `Variance` of two sets).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Open/closed previously used unsourced `uniqueFraction > 0.1` heuristic | Deviation | wrong classification vs literature | fixed | replaced with Heaps decay-exponent criterion (α<1 ⇒ open) [2][6] |
| 2 | Open/closed fit used one dictionary-order curve + log-log OLS (order-dependent: same pan-genome Closed for novelty 4,2,1 and Open for 1,2,4) | Deviation | order-dependent, non-micropan result | fixed 2026-09 | delegates to canonical `FitHeapsLaw` (permutation-averaged micropan `heaps()`) [5] |
| 3 | Presence/absence matrix matched clusters by gene id, so a gene name reused in two genomes marked unrelated clusters present | Defect | wrong matrix, wrong Heaps input | fixed 2026-09 | membership by the member's genome (`GeneCluster.GenomeIds`), as micropan `panMatrix()` [5] |
| 4 | Fluidity pair with M_k+M_l = 0 (two empty genomes) | Convention | only with empty genomes | documented | pair excluded from the average (undefined term; micropan would give NaN) |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| null / empty genomes | empty result, all stats 0, Type Closed | no data |
| single genome (N=1) | all clusters core (occupancy = N), fluidity 0 | intersection over 1 genome; no pairs [1][3] |
| N < 3 | Type Closed | decay exponent not estimable [2][6] |
| identical gene content | fluidity 0 | no unique families [3] |
| pairwise-disjoint content | fluidity 1 | every family unique per pair [3] |

### 6.2 Limitations

Cluster quality is bounded by the CD-HIT-style clusterer (no protein-level homology). The open/closed call is a Heaps' law fit to the mean new-gene curve over all genome orderings; like micropan it assumes independent sampling of genomes.

## 7. Examples and Related Material

### 7.1 Worked Example

**Numerical walk-through (fluidity):** A={c1,c2,c3}, B={c1,c2,c4}, C={c1,c5,c6}. Pairs: (A,B)=2/6, (A,C)=4/6, (B,C)=4/6. φ = (1/3)(2/6+4/6+4/6) = 10/18 ≈ 0.5555556 [3].

**API usage example:**

```csharp
var genomes = new Dictionary<string, IReadOnlyList<(string, string)>> { /* genomeId -> genes */ };
var result = PanGenomeAnalyzer.ConstructPanGenome(genomes, coreFraction: 0.99);
// result.Statistics.CoreGeneCount, .GenomeFluidity, .Type
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [PanGenomeAnalyzer_ConstructPanGenome_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/PanGenomeAnalyzer_ConstructPanGenome_Tests.cs) — covers INV-01..INV-07
- Evidence: [PANGEN-CORE-001-Evidence.md](../../../docs/Evidence/PANGEN-CORE-001-Evidence.md)

## 8. References

1. Tettelin H, et al. 2005. Genome analysis of multiple pathogenic isolates of *Streptococcus agalactiae*: implications for the microbial "pan-genome". *PNAS* 102(39):13950–13955. https://doi.org/10.1073/pnas.0506758102
2. Tettelin H, Riley D, Cattuto C, Medini D. 2008. Comparative genomics: the bacterial pan-genome. *Curr Opin Microbiol* 11(5):472–477. https://doi.org/10.1016/j.mib.2008.09.006
3. Kislyuk AO, Haegeman B, Bergman NH, Weitz JS. 2011. Genomic fluidity: an integrative view of gene diversity within microbial populations. *BMC Genomics* 12:32. https://doi.org/10.1186/1471-2164-12-32
4. Page AJ, et al. 2015. Roary: rapid large-scale prokaryote pan genome analysis. *Bioinformatics* 31(22):3691–3693. https://doi.org/10.1093/bioinformatics/btv421
5. Lagesen K, et al. micropan: Microbial Pan-Genome Analysis — `heaps()` / `fluidity()`. CRAN. https://rdrr.io/cran/micropan/man/heaps.html (source opened 2026-09-28: https://raw.githubusercontent.com/larssnip/micropan/master/R/powerlaw.R `heaps()`, `R/panmat.R` `panMatrix()`, `R/genomedistances.R` `fluidity()`)
6. Wikipedia contributors. Pan-genome. https://en.wikipedia.org/wiki/Pan-genome (accessed 2026-06-13)
7. Medini D, Donati C, Rappuoli R, Tettelin H. 2020. The pangenome: a data-driven discovery in biology. In: Tettelin H, Medini D (eds) *The Pangenome*, Springer, pp. 3–20. https://doi.org/10.1007/978-3-030-38281-0_1 (open access; source opened 2026-12-25: https://library.oapen.org/bitstream/handle/20.500.12657/37707/2020_Book_ThePangenome.pdf)

Reference checks (2026-12-25): [3] opened as Europe PMC full text PMC3030549; fluidity and jackknife variance on random matrices equal brute force and `astropy.stats.jackknife_stats`; medians, κ, γ and standard errors equal brute-force enumeration with `scipy.optimize.curve_fit` (397 matrices). [2] itself is not open access; its fit is taken from [7] (same authors) and the least-squares wording of EDGAR 2.0 (Blom et al. 2016, PMC4987874).
