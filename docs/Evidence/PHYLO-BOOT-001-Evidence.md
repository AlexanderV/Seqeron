# Evidence Artifact: PHYLO-BOOT-001

**Test Unit ID:** PHYLO-BOOT-001
**Algorithm:** Phylogenetic Bootstrap Analysis (Felsenstein's Bootstrap Proportions)
**Date Collected:** 2026-06-13

---

## Online Sources

### Felsenstein, J. (1985) — "Confidence Limits on Phylogenies: An Approach Using the Bootstrap" (Evolution 39(4):783–791)

**URL:** https://onlinelibrary.wiley.com/doi/10.1111/j.1558-5646.1985.tb00420.x (DOI 10.1111/j.1558-5646.1985.tb00420.x); abstract/text also via https://www.osti.gov/biblio/6044842
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed primary paper — origin of the method)

**Retrieval method:** WebSearch query `Felsenstein 1985 Confidence limits on phylogenies bootstrap approach Evolution`; the Wiley DOI page returned HTTP 403, so the abstract and procedure statements were fetched from the OSTI bibliographic record (WebFetch of https://www.osti.gov/biblio/6044842) and cross-checked against the WebSearch snippet of the Wiley/ZJU PDF.

**Key Extracted Points:**

1. **Bootstrap definition (verbatim from OSTI abstract):** "It involves resampling points from one's own data, with replacement, to create a series of bootstrap samples of the same size as the original data." — sample size of each replicate equals the original data size.
2. **What is resampled (verbatim):** "keep all of the original species while sampling characters with replacement, under the assumption that the characters have been independently drawn by the systematist and have evolved independently." — taxa (rows) are kept; characters/columns (sites) are resampled with replacement.
3. **Support proportion P:** Each replicate is analyzed and the variation among the resulting estimates indicates the error. Monophyletic groups appearing in a majority of the bootstrap samples are shown; P for a group is the fraction of bootstrap samples in which that group appears.
4. **Significance threshold (verbatim):** "If a group shows up 95% of the time or more, the evidence for it is taken to be statistically significant." — descriptive threshold; not a parameter of the computation.

### Lemoine et al. (2018) — "Renewing Felsenstein's Phylogenetic Bootstrap in the Era of Big Data" (Nature; PMC review)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC6030568/
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed; restates the formal FBP procedure)

**Retrieval method:** WebSearch query `Felsenstein 1985 bootstrap phylogenies pdf ...`; WebFetch of the PMC article URL.

**Key Extracted Points:**

1. **Resampling (verbatim):** "resample, with replacement, the sites of the alignment to obtain pseudo-alignments of the same length" — pseudo-alignment length equals the reference alignment length.
2. **Support computation (verbatim):** "measure the support of every branch in the reference tree as the proportion of pseudo-trees containing that branch." Support is a binary per-replicate assessment: a branch either appears in a bootstrap tree (counted) or does not.
3. **Branches as bipartitions (verbatim):** "Any branch of an X-tree defines a bipartition of X." A clade is the cluster of taxa on one side. The reference tree's internal branches are the entities scored.
4. **Term:** the values are "Felsenstein's bootstrap proportions (FBPs)" / bootstrap support values; practitioners use thresholds such as 70%.

### Biopython `Bio.Phylo.Consensus` — reference implementation (`bootstrap`, `bootstrap_trees`, `get_support`)

**URL:** https://raw.githubusercontent.com/biopython/biopython/master/Bio/Phylo/Consensus.py (source); docs https://biopython.org/docs/latest/api/Bio.Phylo.Consensus.html
**Accessed:** 2026-06-13
**Authority rank:** 3 (reference implementation in an established library, Biopython master)

**Retrieval method:** WebSearch query `Biopython Phylo Consensus bootstrap get_support ...`; WebFetch of the raw GitHub source file.

**Key Extracted Points:**

1. **Column resampling (verbatim code):** `for j in range(length): col = random.randint(0, length - 1)` then the column `alignment[:, col:col+1]` is appended. The number of resampled columns equals the original alignment length.
2. **Support counting (verbatim code):** for each non-terminal clade of the target tree a bitstring of its terminals is stored with count 0; for each bootstrap tree, every non-terminal clade whose terminal set matches increments the count: `c.confidence = (t + 1) * 100.0 / size`. Support = (number of bootstrap trees containing a clade with the identical terminal set) / (number of trees), here expressed as a percentage.
3. **Clade identity:** clades are compared by their set of terminal (leaf) names, not by branch length or internal labels. Only non-terminal clades (`find_clades(terminal=False)`) are scored — trivial single-leaf clades are not bootstrap entities.

---

## Documented Corner Cases and Failure Modes

### From Felsenstein (1985) / Lemoine et al. (2018)

1. **Reference tree provides the entity set:** support is measured only for clades present in the reference (original-data) tree; clades that appear only in bootstrap replicates are not reported. (Lemoine §FBP, point 2.)
2. **Binary per-replicate scoring:** a clade in a replicate either matches exactly (counted) or does not; there is no partial credit. (Lemoine §FBP, point 2.)
3. **Same-length resampling:** each pseudo-alignment must have the same number of columns as the original; otherwise the resampling distribution is wrong. (Felsenstein abstract; Lemoine.)

### From Biopython `Consensus.py`

1. **Clade equality by terminal set:** two clades match iff their leaf-name sets are identical; ordering and branch lengths are irrelevant.
2. **Non-trivial clades only:** terminal (leaf) clades are excluded from scoring.

---

## Test Datasets

### Dataset: Two-group deterministic alignment (reproducible support via fixed seed)

**Source:** Constructed to exercise the procedure of Felsenstein (1985); resampling made reproducible with a fixed RNG seed (mirrors Biopython's column-index resampling). Expected support values are derived analytically (see below), not copied from a code run.

| Parameter | Value |
|-----------|-------|
| Taxa | A, B, C, D |
| A | `AAAAAAAAAA` |
| B | `AAAAAAAAAA` |
| C | `GGGGGGGGGG` |
| D | `GGGGGGGGGG` |
| Alignment length | 10 |
| Tree method | UPGMA |
| Distance method | JukesCantor |
| Replicates | 100 |
| Seed | 42 (documented, fixed) |

**Derivation of expected support for clade {A,B} (and {C,D}):** Every column is either an all-`A`/all-`A` vs all-`G`/all-`G` site. After resampling *any* multiset of these 10 columns with replacement, the pairwise distances are unchanged: d(A,B)=0, d(C,D)=0, d(A,C)=d(A,D)=d(B,C)=d(B,D)=JC(p=1)=+∞ (saturated). Every bootstrap replicate therefore yields the same UPGMA topology grouping {A,B} and {C,D}. Hence support({A,B}) = support({C,D}) = 100/100 = **1.0** for all replicates and all seeds. (Felsenstein 1985: groups that appear in every replicate have P = 1.0.)

### Dataset: All-identical alignment

**Source:** ape 5.7.1 `boot.phylo` on 4 identical sequences, UPGMA (`hclust` "average"), 6000 replicates.

| Parameter | Value |
|-----------|-------|
| Taxa | A, B, C, D, each `ACGT` |
| ape, `jumble = TRUE` | {A,B} 0.165, {A,B,C} 0.246 (analytic 1/6, 1/4) |
| ape, `jumble = FALSE` | 1.0, 1.0 |

---

## Assumptions

1. **ASSUMPTION: Support reported as a proportion in [0,1] rather than a percentage.** Units only.

(The earlier assumption that NJ trees could be scored by rooted clades was wrong; see the ape section below.)

---

## ape `boot.phylo` (reference implementation, added 2026-12-23)

**URL:** https://raw.githubusercontent.com/cran/ape/master/R/dist.topo.R, `man/boot.phylo.Rd`, `R/nj.R` (ape 5.8-1 source opened; numbers from installed ape 5.7.1).

1. `boot.phylo(..., rooted = is.rooted(phy), jumble = TRUE)`: unrooted (NJ) trees are scored by bipartitions, rooted trees by clades.
2. `jumble`: "By default, the rows of x are randomized to avoid artificially too large bootstrap values associated with very short branches."
3. `nj` stops on missing and infinite distances, so a replicate with an undefined or saturated distance aborts the bootstrap.
4. Cross-check: identical replicate trees counted by `prop.clades` and by `Bootstrap`: 102/102 branches equal. 4-taxon, 200-column alignment (test R1): ape NJ split support 1.0; rooted-clade counting gave 0.793.

---

## Recommendations for Test Coverage

1. **MUST Test:** Two-group alignment with a fixed seed yields support 1.0 for clades {A,B} and {C,D} (every replicate reproduces the topology). — Evidence: Felsenstein (1985) "group shows up 100% → P=1"; derivation above.
2. **MUST Test:** All reported support values lie in [0,1]. — Evidence: support = count/replicates, count ∈ [0,replicates] (Biopython `get_support`; Lemoine "proportion").
3. **MUST Test:** Determinism — same seed and inputs give identical results across runs (resampling is RNG-driven). — Evidence: bootstrap is randomized (Felsenstein 1985); reproducibility requires a fixed seed.
4. **MUST Test:** Keys of the returned dictionary equal exactly the non-trivial clades of the reference tree built from the original data. — Evidence: Biopython scores `target_tree.find_clades(terminal=False)`; Lemoine "support of every branch in the reference tree".
5. **MUST Test:** Increasing/decreasing replicates changes the denominator; a support value is always `k/replicates` for integer k. — Evidence: Biopython `(t+1)*100/size`; proportion definition.
6. **SHOULD Test:** All-identical sequences → tie-broken clades get about 1/C(n,k) (jumble), 1.0 without jumble. — Evidence: ape `boot.phylo`.
7. **SHOULD Test:** Input validation — null sequences, fewer than 2 sequences, replicates < 1 throw `ArgumentException`/`ArgumentNullException`. — Rationale: `BuildTree` requires ≥2 sequences; a bootstrap with <1 replicate is undefined.
8. **COULD Test:** Resampled alignment length equals the original alignment length (each replicate uses exactly `alignmentLength` columns). — Rationale: Felsenstein/Biopython same-length requirement.

---

## References

1. Felsenstein, J. (1985). Confidence Limits on Phylogenies: An Approach Using the Bootstrap. Evolution 39(4):783–791. https://doi.org/10.1111/j.1558-5646.1985.tb00420.x (abstract/text retrieved via https://www.osti.gov/biblio/6044842).
2. Lemoine, F., Domelevo Entfellner, J.-B., Wilkinson, E., Correia, D., Dávila Felipe, M., De Oliveira, T., Gascuel, O. (2018). Renewing Felsenstein's phylogenetic bootstrap in the era of big data. Nature 556:452–456. https://pmc.ncbi.nlm.nih.gov/articles/PMC6030568/
3. Biopython contributors. Bio.Phylo.Consensus module (`bootstrap`, `bootstrap_trees`, `get_support`). Biopython, master branch. https://raw.githubusercontent.com/biopython/biopython/master/Bio/Phylo/Consensus.py (accessed 2026-06-13).

---

## Change History

- **2026-06-13**: Initial documentation.
- **2026-12-23**: ape `boot.phylo` cross-check; splits for NJ, jumble, unambiguous ordinal keys.

## B16 WP6/WP7: block resampling and TBE

- ape 5.7.1 `boot.phylo` (R source printed in session): `block > 1` samples whole blocks `1:block, ...` with replacement. Oracle values (B = 100000, `set.seed(1)`) locked in `Bootstrap_BlockSize_MatchesApeBootPhylo`.
- Lemoine et al. 2018, Nature 556:452; reference implementation `evolbioinfo/booster` (`src/booster.c`, raw.githubusercontent.com): `bootstrap_val = 1 - avg_dist/(topo_depth - 1)`, `topo_depth` = smaller side. Built with gcc and run as an oracle only (no code copied): 300 random cases, 5497 branches, max |Δ| = 5e-7.

## Distance options in tree building and bootstrap (2026-12-23)

ape `dist.dna(model="JC69", gamma=0.5, pairwise.deletion=TRUE/FALSE)` + `nj`: matrices and path lengths locked in `PhylogeneticAnalyzer_TreeDistanceOptions_Tests.cs`.

## R3-WP-D / R3-WP-F: consensus trees and booster auxiliary outputs (2026-12-23)

- Margush T, McMorris FR (1981) Consensus n-trees. Bull Math Biol 43:239-244 (M_l family: clades in more than a proportion l >= 1/2 of the trees). Implementations opened: ape 5.7.1 `consensus` (R source printed: `p == 0.5` becomes 0.5000001, `sel <- bs >= p * ntree`), PHYLIP 3.697 `cons.c` / `consense.c` (source of the Ubuntu `phylip` package: `censor()` keeps `2*timesseen > ntrees` for MR, `eliminate()` drops groups incompatible with preceding ones sorted by frequency for MRe), Biopython 1.89 `Bio.Phylo.Consensus.strict_consensus` / `majority_consensus`.
- Oracles run: ape `consensus` (3 x 300 random tree sets, strict and p = 0.5/0.7/0.8, rooted and unrooted: identical), PHYLIP `consense` binary (3 x 300 sets, strict / MR / MRe: identical except equal-frequency incompatible clades in MRe, where PHYLIP's hash order decides and the library's result was verified to be a valid greedy consensus), Biopython strict/majority (rooted).
- booster (evolbioinfo/booster, built from source): `tbe()` in `src/booster.c` for `MeanMinDist`, `tIndex`, `species_to_move()`; 600 random sets agree to the printed 6 digits (see Bootstrap_Analysis.md 5.5).
- Decision: the extended majority rule is not unique for equal-frequency incompatible clades; ordinal clade-key order is used (documented, no source defines it).
