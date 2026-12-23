# Evidence Artifact: ONCO-EXPR-001

**Test Unit ID:** ONCO-EXPR-001
**Algorithm:** Tumor Gene Expression Outlier (z-score) and Signature Score
**Date Collected:** 2026-06-15

---

## Online Sources

### cBioPortal — mRNA expression z-score normalization specification

**URL:** https://docs.cbioportal.org/z-score-normalization-script/
**Accessed:** 2026-06-15
**Retrieved how:** WebSearch query `cBioPortal z-score threshold 2.0 mRNA expression altered overexpression underexpression default cutoff`, then WebFetch of the page above.
**Authority rank:** 5 (well-maintained bioinformatics database / platform specification) — formula corroborated by the reference implementation source (rank 3, below).

**Key Extracted Points:**

1. **Z-score formula (verbatim):** "`(r - mu)/sigma` where `r` is the raw expression value, and `mu` and `sigma` are the mean and standard deviation" of the reference base population.
2. **Reference (base) population:** Two methods. Method 1 (diploid): mean/sd from samples where the gene's copy-number value is 0 ("the expression distribution for unaltered copies of the gene"). Method 2 (all samples): mean/sd from "all samples with expression values."
3. **Zero-variance handling:** "Z-Score ← NA when standard deviation = 0"; diploid method reports NA when "the gene has no diploid samples."

### cBioPortal — NormalizeExpressionLevels.java (reference implementation)

**URL:** https://github.com/cBioPortal/cbioportal-core/blob/master/src/main/java/org/mskcc/cbio/portal/scripts/NormalizeExpressionLevels.java
**Accessed:** 2026-06-15
**Retrieved how:** `gh search code NormalizeExpressionLevels --repo cBioPortal/cbioportal-core`, then `gh api repos/cBioPortal/cbioportal-core/contents/.../NormalizeExpressionLevels.java` (base64-decoded) and inspected the `avg()` / `std()` / `getZ()` methods.

**Key Extracted Points:**

1. **Formula (verbatim comment):** `(r - mu)/sigma` … `zScore <- (value - mean)/sd`.
2. **Mean (`avg`):** `avg = (Σ vᵢ) / v.length` — arithmetic mean over the reference values.
3. **Standard deviation divisor (`std`):** `std = Σ(vᵢ-avg)² ; std = std/(double)(v.length-1) ; std = sqrt(std)` — i.e. **sample standard deviation, divisor (n−1)**. This authoritatively resolves the n-vs-(n−1) question that the prose spec leaves unstated.
4. **Zero standard deviation:** `getZscore` calls `getZ` only when `0.0d < std` and otherwise returns null, for which `computeZScoreXP` writes `NA` for every sample and continues with the next gene. The `fatalError` inside `getZ` carries the comment "this should not happen" and is not reachable. (Corrected 2026-12-23; the earlier note said the program aborts.)
5. **Missing values:** `NA`, `NaN` and `null` are left out of the diploid values and get no z-score.
6. **Minimum diploids:** 10 by default (`DEFAULT_MIN_NUM_DIPLOIDS`), at least 3; below it the gene is NA.

### cBioPortal — FAQ: default z-score threshold

**URL:** https://docs.cbioportal.org/user-guide/faq/
**Accessed:** 2026-06-15
**Retrieved how:** WebSearch (same query as source 1), then WebFetch of the FAQ page.

**Key Extracted Points:**

1. **Default outlier threshold (verbatim):** "By default, samples with expression z-scores >2 or <-2 in any queried genes are considered altered." z > 2 ⇒ overexpressed; z < −2 ⇒ underexpressed.
2. **Statistical basis:** a z-score of 2 = "a difference of two standard deviations from the mean"; ±2 ≈ 95th percentile of a normal distribution.

### Lee E., Chuang H-Y., Kim J-W., Ideker T., Lee D. (2008) — combined z-score (signature/pathway activity score)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC2563693/ (PLoS Comput Biol 4(11):e1000217)
**Accessed:** 2026-06-15
**Retrieved how:** WebSearch `combined z-score gene signature Lee 2008 inferring pathway activity average of z-scores divided by sqrt number of genes`, then WebFetch of the PMC article.

**Key Extracted Points:**

1. **Per-gene standardization (verbatim):** "expression values *gij* are normalized to z-transformed scores *zij* which for each gene *i* have mean μi = 0 and standard deviation σi = 1 over all samples *j*." (i.e. zᵢⱼ = (gᵢⱼ − μᵢ)/σᵢ.)
2. **Combined z-score / activity (verbatim):** "The individual *zij* of each member gene in the gene set are averaged into a combined *z*-score which is designated the activity *aj* (the square root of the number of member genes is used in the denominator to stabilize the variance of the mean)." ⇒ for a gene set of k members, activity **a = (Σᵢ zᵢ) / √k**.

### GSVA package vignette — corroboration of the combined-z-score definition

**URL:** https://bioconductor.org/packages/devel/bioc/vignettes/GSVA/inst/doc/GSVA.html
**Accessed:** 2026-06-15
**Retrieved how:** appeared in WebSearch results for the Lee-2008 query; used to corroborate that the "combined z-score" method (Lee et al. 2008) computes a per-gene z-score then sums over the gene set divided by √k.

**Key Extracted Points:**

1. **Corroboration:** GSVA lists the "combined z-score" (`zscore`) method attributed to Lee et al. (2008), standardizing each gene to a z-score and combining gene-set members by Σz/√k.

---

### Sources added 2026-12-23

All opened directly unless noted; User-Agent `Seqeron-review/1.0`.

1. **NormalizeExpressionLevels.java** (cbioportal-core, raw.githubusercontent.com) compiled with stubs for the gene database and run: published RPS11 example reproduced for all 18 samples; missing value → left out of μ and σ; constant gene → NA; 9 diploid samples → NA (with minimum 9: 1.0337, 0.9138, ...).
2. **NormalizeExpressionLevels_allsampleref.py** (datahub-study-curation-tools), run with every combination of `-l` and `-e`. `calculate_std` divides by **n**, not n − 1. Published `-l` example reproduced (1.2879, 1.1378, 0.1177, ...). With `-l` a constant row prints 1.0 (σ ≈ 1e-16 from rounding) although the documentation says NA.
3. **Tibshirani & Hastie 2007** (full PDF): Eq. 2.2-2.4, two-sided form, COPA definition with r = 0.75, 0.90, 0.95.
4. **Wu 2007** (full PDF): COPA and OS restated with MAD factor 1.4826 (Eq. 2.3-2.6), ORT Eq. 2.8-2.9, down-expressed form in section 5.
5. **Lian 2008** (arXiv 0709.1307, full text): MOST Eq. 6-8.
6. **Lee et al. 2008** (PLoS XML, full text): combined z-score and greedy CORG search; t cites Fisher 1925.
7. **GSVA** devel `R/ssgsea.R`, `R/zscore.R`; **singscore** `R/rankAndScoring.R`; **copa** 1.82.0 `R/copa.R`: original functions run by `tools/review/oracles/B25/expr_outlier_oracle.R` (R 4.3.3; no package code stored).
8. Tomlins 2005 and Bhuva 2020 were **not** opened; their methods are taken from 3, 4 and 7.
9. **Barbie 2009** (PMC2783335, NCBI BioC JSON; the equations are images there): list ordered from the highest rank N to 1, score = sum over the list of the difference between the weighted ECDF of the signature and the ECDF of the remaining genes, rank exponent α = 1/4. Agrees with the implementation. The signature values were "normalized using the entire set" of samples, without a formula; the division by the range is that of GSVA.
10. **Foroutan 2018** (PMC6219008; equations from the page at bmcbioinformatics.biomedcentral.com): directed sets S_min = (k + 1)/2, S_max = (2N − k + 1)/2, centred and added: agrees. Undirected sets, Eq. 5-8: distance from the rank ⌈N/2⌉, S_min = (⌈k/2⌉ + 1)/2, S_max = (N − ⌈k/2⌉ + 1)/2. The package of the same authors takes the distance from ⌈median rank⌉ (one rank higher for even N) and bounds with ⌊k/2⌋ and 2⌈N/2⌉ (`singleSingscore`, `calcBoundsUnknownDir`), so the scores differ, e.g. ranks 19 and 20 of 20: 0.944 (paper), 0.833 (package). Neither form spans 0 to 1 exactly (all sets of 5 of 20: −0.114 to 0.971 and −0.038 to 0.913). The package is followed, because its values can be checked.

**Comparison:** 60 random matrices (12-59 genes, 8-23 samples, half of them rounded to one decimal so that ties occur), 26 085 values: COPA, singscore and CORG genes identical to at most 5e-16; combined z-score 9e-16; OS 4e-15; ORT and ssGSEA 1.4e-14 (largest absolute differences). OS, ORT and CORG were compared with R code written from the equations, because no original program was found.

**Outlier pairs (added 2026-12-23):** Bioconductor `copa` 1.82.0 (`copa`, `copaPerm`, `do.copaFilter`) installed and run by `tools/review/oracles/B25/copa_pairs_oracle.R` on 60 random matrices (15-59 genes, half rounded to one decimal, some genes with a MAD of 0; cutoffs 3 and 5, overlaps 0-2, 25 permutations with `set.seed`): pairs, order, permuted counts, p and FDR identical, largest difference 5e-15. In one matrix a single pair is left and the package stops with an indexing error. `CreateClassPermutations` gives the labels of `set.seed` + `sample`.

**singscore permutation test (added 2026-12-23).** Foroutan 2018, Methods: "Under the null hypothesis that members of the expected up-regulated genes are not enriched within high-abundance transcripts … a permutation test with random gene sets can be performed." Package: 1.22.0 installed and run unmodified; its `generateNull` and `getPvals` are identical to those of 1.29.0 (GitHub master). `expr_singscore_permutation_oracle.R`: five matrices (12-2000 genes, 27 samples in all, 8-300 random signatures; up, up + down, stable genes, undirected). The sets drawn by the package were passed to `TestSingscore`: 16 064 null scores equal to at most 8e-16; 106 of 108 p-values identical. The other two are ties that the package counts as higher because of rounding (0.38 / 0.375 and 0.62 / 0.61). For undirected sets the comparison uses `simpleScore(knownDirection = FALSE)` on the drawn sets, because `generateNull` ignores that argument; its own p-values differ in 23 of 27 samples. `CreateRandomSignatures` gives the sets of `set.seed` + `sample` of R 4.3.3.

**Permutation significance (added 2026-12-23).** Opened: Tusher et al. 2001 (PMC33173: "The estimated number of falsely significant genes was the average of the number of genes called significant from all 36 permutations"), Storey & Tibshirani 2003 (PMC170937, remark C: p-values from permuted labels), Tibshirani & Hastie 2007 section 4 (OS within SAM), Lian 2008 (MOST with "the SAM approach"), source of Bioconductor `qvalue` 2.46.0 `empPvals`. `outlier_permutation_oracle.R` takes the labels from `copa:::perm.mat` and the p-values from `qvalue::empPvals`, counts the SAM FDR and checks that it equals `p.adjust(pooled p, "BH")`. 24 random matrices, all four statistics in both directions, 4840 rows: identical (at most 5e-13). `empPvals(pool = TRUE)` counts null values equal to the observed one as smaller although its documentation says "greater than or equal"; the oracle lowers the observed values by 1e-9 to get the documented result.

**OUTRIDER, test without control for confounders (added 2026-12-23).** Opened: Brechtmann et al. 2018, Material and Methods (PMC6288422, full text; Eq. 1-12), and the source of Bioconductor `OUTRIDER` 1.32.0 (licence CC BY-NC 4.0; only run and read). The package was installed in R 4.3.3; its import `txdbmaker::makeTxDbFromGFF` (gene lengths from a GTF, not used here) was redirected to `GenomicFeatures`. `outrider_oracle.R` runs it on the two count tables shipped with it (770 genes x 119 samples and 89 x 50 after removing genes without reads; not stored here), with the package's likelihood functions and strict optimiser settings:

| | 770 x 119 | same, 3 samples excluded | 89 x 50 |
|---|---|---|---|
| size factors, largest absolute difference | 8e-15 | 8e-15 | 6e-15 |
| θ, largest relative difference | 2.1e-5 | 2.2e-5 | 6.2e-6 |
| log10 p, largest difference | 1.2e-4 | 6.4e-5 | 6.2e-5 |
| z-scores | 5.2e-9 | 3.1e-9 | 1.3e-8 |
| events with FDR ≤ 0.05 | 108 = 108 | 116 = 116 | 3 = 3 |

**OUTRIDER, control for confounders.**

- `StatisticsHelper.MinimizeLbfgsb` against R `optim(method = "L-BFGS-B")`: 120 random problems with several minima (`lbfgsb_oracle.R`, 2 to 30 variables, bounds active at the solution in 84): 104 agree within 1e-8. Three deviate because the original program reuses an outdated matrix after an iteration that puts all variables at a bound (its trace prints "Nonpositive definiteness"; found in these three and in none of the agreeing cases). For the other 13: in 8 R itself changes by a similar amount when the data rows are reordered; in one (seed 84) repeated reordering moved both programs between the same end points; in 4 the difference is below 4e-7, larger than that of R after reordering, and was not studied further.
- First decoder step of the 770 x 119 table, gene by gene: 768 of 770 fits agree to rounding, with the same number of evaluations. The other two also change in R when the start moves by 3e-16.
- 16 x 12 table of the tests, q = 2: autoencoder θ within 2.8e-6 (relative), log10 p within 5.2e-6; principal components θ within 1.9e-6, log10 p within 2.2e-6. With 2 samples excluded: autoencoder θ within 0.5 %, principal components as before.
- 89 x 50 table, q = 5, principal components: log10 p within 2.1e-5.
- Autoencoder on the larger tables, compared with the reproducibility of the package (samples reordered, 4 times):

| | median difference of log10 p | 99th percentile | events of the package found again |
|---|---|---|---|
| 770 x 119, q = 10: package, reordered | 0.014-0.025 | 0.17-0.32 | 25, 21, 22, 18 of 28 |
| same: C#, reordered | 0.017-0.024 | 0.21-0.31 | 20, 23, 22, 22 of 28 |
| 89 x 50, q = 5: package, reordered | 0.003-0.006 | 0.04-0.08 | 2 of 2 |
| same: C#, reordered | 0.001-0.007 | 0.02-0.11 | 2 of 2 |

**OUTRIDER, encoding dimension.** Opened: Gavish and Donoho 2014 (arXiv 1305.5870), Eq. 3-5, section III-E, Table IV. `outrider_dimension_oracle.R` runs the package.

- ω(β): equal to a 25-digit evaluation (mpmath) at 6 values of β; the published table differs from it by up to 3.3e-4 (its script stops the search for the median at 0.001).
- Hard threshold: same dimension on the 16 x 12, 30 x 15 (tests), 89 x 50 and 770 x 119 tables (2, 6, 4, 16); singular values within 1.7e-12.
- Outliers added after `set.seed`: identical positions and counts, z-scores within 1.5e-14, in 6 runs (up to 882 outliers).
- Area under the precision-recall curve: identical to `PRROC` for the same p-values (3 runs, within 2e-16).
- Search: same best dimension in 6 of 6 runs (16 x 12, 89 x 50, 770 x 119; principal components and autoencoder). The areas themselves differ by up to 0.002 on the larger tables with principal components, 0.012 with the autoencoder, and 0.1 on the 16 x 12 table, because the package does not limit θ to 1000 for principal components (θ up to 88535 there); with θ limited in the package its p-values agree.

**OUTRIDER, filter, genes of interest and events** (`outrider_results_oracle.R`; principal components, random gene lengths; 16 x 12, 770 x 119 twice, 89 x 50):

- expressed genes: identical (16 of 16, 588 and 430 of 770, 29 of 89);
- FDR within every third (or second, fifth) gene: same missing values, largest difference 2.5e-4 (the package's default fit stops a little early);
- events with FDR ≤ 0.2 and |z| ≥ 2: identical sets (0, 109, 109, 14); z, log2 fold change and normalised count within 1e-13.

With the default settings of the package 55 of 770 genes differ in θ by more than 1e-4 (θ above 1000, or fits that stopped early) and p by up to 0.024; the 108 events are the same.

**MOST:** μ_k, σ_k against the closed forms for m = 2 and 3 and scipy `dblquad` of the joint density of the two largest values (m = 5: 1.657983444098262, 1.098960845632998), and 4 000 000 simulated samples of m = 20 (k = 4: 5.3277, 1.3515; computed 5.3270, 1.3521).

---

## Documented Corner Cases and Failure Modes

### From cBioPortal NormalizeExpressionLevels.java / spec

1. **Zero standard deviation reference:** the reference implementation writes NA for the gene and continues. The single z-score method throws; the outlier method leaves the gene out; the cohort methods return NaN.
2. **Empty / single-sample reference:** the (n−1) divisor is undefined for n ≤ 1 (a single reference value has no spread); the sample SD requires at least 2 reference samples.
3. **Threshold boundary:** the rule is strict `> 2` / `< -2`; a z of exactly ±2 is **not** an outlier.

### From Lee et al. (2008)

1. **Single-gene signature (k = 1):** a = z₁/√1 = z₁ (well defined).
2. **Empty signature (k = 0):** Σz/√0 is undefined — invalid input.

---

## Test Datasets

### Dataset: Hand-derived reference cohort (clean n−1 statistics)

**Source:** derived directly from the cBioPortal formula z = (r−μ)/σ with σ the sample SD (divisor n−1) per NormalizeExpressionLevels.java `std()`.

| Parameter | Value |
|-----------|-------|
| Reference cohort (gene G) | {2, 2, 4, 6, 6} |
| Mean μ | (2+2+4+6+6)/5 = 4 |
| Σ(rᵢ−μ)² | 4+4+0+4+4 = 16 |
| Sample variance | 16/(5−1) = 4 |
| Sample SD σ | √4 = 2 |
| z for x = 10 | (10−4)/2 = **3.0** (outlier, over; |z|>2) |
| z for x = 8 | (8−4)/2 = **2.0** (boundary, NOT outlier; rule is strict >2) |
| z for x = 4 | 0.0 |
| z for x = −1 | (−1−4)/2 = **−2.5** (outlier, under; z<−2) |

### Dataset: Hand-derived signature (combined z-score)

**Source:** Lee et al. (2008) a = (Σ zᵢ)/√k.

| Parameter | Value |
|-----------|-------|
| Member-gene z-scores | {3, 1, −1, 1} |
| k | 4 |
| Σ zᵢ | 4 |
| √k | 2 |
| Activity a | 4/2 = **2.0** |
| Single-gene set z = {2.5} | a = 2.5/√1 = **2.5** |

---

## Assumptions

1. **ASSUMPTION: Caller supplies the reference cohort and signature gene set.** Per the unit scope, reference distributions and signatures are caller-supplied (not fabricated). The algorithm computes z and a from caller-provided normalized expression; it does not bundle any specific cohort or signature. This is an API/scope decision, not a correctness-affecting numeric assumption.
2. **ASSUMPTION: Inputs are already on a normalization scale where a z-score is meaningful** (e.g. log-transformed TPM/FPKM/microarray intensity), matching cBioPortal's "raw expression value `r`" being whatever expression matrix is supplied. The z-score formula itself is scale-agnostic; this does not change any computed output for given inputs.

---

## Recommendations for Test Coverage

1. **MUST Test:** per-gene z-score equals (x−μ)/σ with σ the sample SD (n−1), on the hand-derived cohort {2,2,4,6,6} (μ=4, σ=2): x=10→3.0, x=4→0.0, x=−1→−2.5. — Evidence: cBioPortal formula + NormalizeExpressionLevels.java `std()`.
2. **MUST Test:** outlier classification uses strict thresholds >2 / <−2: x=10 over, x=−1 under, x=8 (z=2.0) and x=4 NOT outlier. — Evidence: cBioPortal FAQ "z-scores >2 or <-2 … considered altered".
3. **MUST Test:** combined signature score a = Σz/√k = 2.0 for z={3,1,−1,1}; a=2.5 for single-gene {2.5}. — Evidence: Lee et al. (2008).
4. **MUST Test:** zero-SD reference (constant cohort): the single z-score throws, the outlier method skips the gene. — Evidence: NormalizeExpressionLevels.java writes NA.
5. **SHOULD Test:** null/empty cohort, reference of size 1 (SD undefined), empty signature — argument validation. — Rationale: (n−1) divisor and √k undefined for these inputs.
6. **COULD Test:** symmetry/monotonicity property (z increases with x for fixed cohort; sign flips). — Rationale: invariant check.

---

## References

1. cBioPortal. 2024. mRNA Expression Z-Scores normalization. cBioPortal documentation. https://docs.cbioportal.org/z-score-normalization-script/
2. cBioPortal core. NormalizeExpressionLevels.java (reference implementation; `avg`, `std` divisor n−1, `getZ`). https://github.com/cBioPortal/cbioportal-core/blob/master/src/main/java/org/mskcc/cbio/portal/scripts/NormalizeExpressionLevels.java
3. cBioPortal. FAQ — default z-score threshold ±2 for altered mRNA expression. https://docs.cbioportal.org/user-guide/faq/
4. Lee E, Chuang H-Y, Kim J-W, Ideker T, Lee D. 2008. Inferring Pathway Activity toward Precise Disease Classification. PLoS Comput Biol 4(11):e1000217. https://doi.org/10.1371/journal.pcbi.1000217 (PMC2563693)
5. Hänzelmann S, Castelo R, Guinney J. 2013. GSVA: gene set variation analysis (combined z-score method, Lee et al. 2008). Bioconductor vignette. https://bioconductor.org/packages/devel/bioc/vignettes/GSVA/inst/doc/GSVA.html

---

## Change History

- **2026-06-15**: Initial documentation.
- **2026-12-23**: Review B25: NA handling corrected; cohort z-score programs, outlier statistics and signature scores added.
- **2026-12-23** (audit R2-B4): Barbie 2009 and Foroutan 2018 read and compared.
- **2026-12-23** (audit R2-B6): singscore permutation test added.
