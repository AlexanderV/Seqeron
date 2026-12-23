# Evidence Artifact: ONCO-IMMUNE-001

**Test Unit ID:** ONCO-IMMUNE-001
**Algorithm:** Immune Infiltration Estimation
**Date Collected:** 2026-03-06

---

## Online Sources

### 1. Wikipedia — CIBERSORT

**URL:** https://en.wikipedia.org/wiki/CIBERSORT
**Accessed:** 2026-03-06 · re-fetched 2026-10-14 (SRC citation audit: see corrections below)
**Authority rank:** 4 (Wikipedia with primary source citations)

**Key Extracted Points:**

1. **Definition:** CIBERSORT and CIBERSORTx are bioinformatics tools used to deconvolute cell type proportions and gene expression profiles from bulk RNA sequencing datasets.
2. **Method:** (not stated on this Wikipedia stub — it only defines the tool and cites Newman 2015) ν-support vector regression (ν-SVR) with the LM22 signature matrix of 547 genes distinguishing 22 human hematopoietic cell types — per Newman et al. 2015 / Chen et al. 2018 (source 8, point 4).
3. **Core model:** The deconvolution problem is formulated as: m = S × f, where m is the mixture expression vector, S is the signature matrix, and f is the fraction vector.
4. **Constraint:** Cell type fractions must be non-negative and sum to ≤ 1.0.
5. **Primary citation:** Newman AM et al. (2015). Nature Methods 12(5):453-457. DOI: 10.1038/nmeth.3337

### 2. Newman et al. (2015) — CIBERSORT Original Paper

**URL:** https://doi.org/10.1038/nmeth.3337
**Accessed:** 2026-03-06
**Authority rank:** 1 (Peer-reviewed paper, Nature Methods)

**Key Extracted Points:**

1. **Signature matrix LM22:** Contains 547 genes that distinguish 22 human hematopoietic cell phenotypes: naive B cells, memory B cells, plasma cells, CD8+ T cells, naive CD4+ T cells, resting memory CD4+ T cells, activated memory CD4+ T cells, follicular helper T cells, regulatory T cells (Tregs), gamma delta T cells, resting NK cells, activated NK cells, monocytes, M0 macrophages, M1 macrophages, M2 macrophages, resting dendritic cells, activated dendritic cells, resting mast cells, activated mast cells, eosinophils, and neutrophils.
2. **Deconvolution algorithm:** Linear model: m = S × f; solved using ν-SVR or alternatively non-negative least squares (NNLS).
3. **NNLS formulation:** min ||m - S·f||² subject to f ≥ 0, then normalize f so sum(f) = 1.
4. **Validation:** Tested against flow cytometry ground truth; CIBERSORT outperformed other methods (NNLS, QP, LLSR) in benchmarks.
5. **Statistical significance:** Uses Monte Carlo permutation to generate a p-value for each deconvolution result.

### 3. Yoshihara et al. (2013) — ESTIMATE Algorithm

**URL:** https://doi.org/10.1038/ncomms3612
**Accessed:** 2026-03-06
**Authority rank:** 1 (Peer-reviewed paper, Nature Communications)

**Key Extracted Points:**

1. **ESTIMATE:** Estimation of STromal and Immune cells in MAlignant Tumor tissues using Expression data.
2. **Method:** Uses single-sample GSEA (ssGSEA) to compute enrichment scores for immune and stromal gene signatures.
3. **Immune signature:** 141 genes representing immune cell infiltration markers.
4. **Stromal signature:** 141 genes representing stromal cell markers.
5. **Outputs:** Immune score, stromal score, ESTIMATE score (sum of immune + stromal), tumor purity estimate.
6. **Tumor purity formula:** Purity = cos(0.6049872018 + 0.0001467884 × ESTIMATE_score).
7. **ssGSEA enrichment score:** For each sample, rank genes by expression, compute running sum statistic similar to GSEA but at single-sample level.

**Re-retrieval (2026-06-24) — verbatim purity transform + domain (for `EstimateTumorPurity`):**

- **Search:** `Yoshihara 2013 ESTIMATE tumor purity cos(0.6049872018 + 0.0001467884 ESTIMATEScore) formula`. Snippet (Nature Communications / Verhaak Lab): *"The tumor purity was estimated by the formula: Tumor_purity = cos (0.6049872018 + 0.0001467884\*ESTIMATEScore)."*
- **Fetched** `https://search.r-project.org/CRAN/refmans/hacksig/html/hack_estimate.html` (R `hacksig::hack_estimate` doc, a re-implementation of the ESTIMATE transform). Verbatim: **"Purity = cos(0.6049872018 + 0.0001467884 * ESTIMATE)"**. No additional domain restriction stated there.
- **Fetched** `https://www.aging-us.com/article/203714/text` (Aging journal). Verbatim: **"Tumor_purity = cos (0.6049872018 + 0.0001467884\*ESTIMATEScore)"** — coefficients confirmed identical, third independent source.
- **Search + fetch** of the ESTIMATE/`tidyestimate` reference implementation. The biostars / open-source-biology discussion states: *"This formula was derived using only Affymetrix data, and therefore cannot be used to convert RNAseq-based ESTIMATE score to tumor purity."* The PMC full text confirms: *"established a regression curve for ESTIMATE score and tumor purity based on ABSOLUTE in the TCGA data set by applying the nonlinear least squares method."*
- **Fetched** `https://raw.githubusercontent.com/KaiAragaki/tidyestimate/main/R/estimate_score.R` (reference implementation source). Verbatim R:
  ```r
  if (is_affymetrix) {
      scores <- scores |>
          dplyr::mutate(purity = cos(0.6049872018 + 0.0001467884 * .data$estimate),
                        purity = ifelse(.data$purity < 0, NA, .data$purity))
  }
  ```
  → **Decisive domain rule:** the reference implementation computes `cos(a + b·score)` and sets the purity to **NA when it is negative** (out of the calibrated domain), and only computes it at all when `is_affymetrix = TRUE`. The `tidyestimate` vignette states: *"As the data used to train the model to convert ESTIMATE scores to purity scores were produced by Affymetrix, it is unwise to infer a tumor purity score using the same method for RNAseq data."*
8. **Domain/calibration (for the opt-in absolute-purity method):** the cosine model is fit by nonlinear least squares against ABSOLUTE purity on TCGA Affymetrix data; valid only for Affymetrix-derived scores; negative cosine values are out of domain → NA (mirrored as `double.NaN`). cos is monotone-decreasing on [0, π], so purity strictly decreases with ESTIMATE score over the calibrated range.

### 4. Wikipedia — Tumor Microenvironment

**URL:** https://en.wikipedia.org/wiki/Tumor_microenvironment
**Accessed:** 2026-03-06 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (Wikipedia with primary source citations)

**Key Extracted Points:**

1. **Immune cell types in TME:** CD8+ cytotoxic T cells, CD4+ T helper cells, regulatory T cells (Tregs), B cells, NK cells, tumor-associated macrophages (M1 pro-inflammatory, M2 anti-inflammatory), myeloid-derived suppressor cells (MDSCs), neutrophils, dendritic cells.
2. **Functional significance:** High CD8+ T cell infiltration generally associated with good prognosis; high Tregs and M2 macrophages associated with immune evasion and poor prognosis.
3. **Primary cited sources:** Anderson & Simon (2020), Joyce & Fearon (2015), Lei et al. (2020).

### 5. Wikipedia — Gene Set Enrichment Analysis

**URL:** https://en.wikipedia.org/wiki/Gene_set_enrichment_analysis
**Accessed:** 2026-03-06 · re-fetched 2026-10-14 (SRC citation audit: see corrections below)
**Authority rank:** 4 (Wikipedia with primary source citations)

**Key Extracted Points:**

1. **GSEA method:** Ranks genes by expression, computes enrichment score as Kolmogorov-Smirnov-like statistic.
2. **ssGSEA variant:** Single-sample extension for scoring individual samples — NOT on this page (re-checked 2026-10-14, SRC citation audit); ssGSEA here rests on Yoshihara et al. (2013), source 3.
3. **Enrichment score formula:** ES = max deviation of running sum = Phit(S,i) - Pmiss(S,i).
4. **Primary citation:** Subramanian A et al. (2005). PNAS 102(43):15545-15550. DOI: 10.1073/pnas.0506580102

### 6. Becht et al. (2016) — MCP-counter

**URL:** https://doi.org/10.1186/s13059-016-1070-5
**Accessed:** 2026-03-06
**Authority rank:** 1 (Peer-reviewed paper, Genome Biology)

**Key Extracted Points:**

1. **Method:** Uses transcriptomic markers specific to immune and stromal cell populations.
2. **Cell types scored:** CD3+ T cells, CD8+ T cells, cytotoxic lymphocytes, NK cells, B lineage, monocytic lineage, myeloid dendritic cells, neutrophils, endothelial cells, fibroblasts.
3. **Scoring:** Computes geometric mean of marker gene expression values for each cell type.
4. **Interpretation:** Produces abundance scores (not proportions); scores are relative within a cell type across samples.

---

### 7. Schölkopf, Smola, Williamson & Bartlett (2000) — ν-SVR formulation

**URL:** https://pubmed.ncbi.nlm.nih.gov/10905814/ (citation + abstract); ν-SVR equations from the Smola & Schölkopf (2004) tutorial PDF https://alex.smola.org/papers/2003/SmoSch03b.pdf (eqs (60)–(62), retrieved and read page-by-page this session)
**Accessed:** 2026-06-25
**Authority rank:** 1 (Peer-reviewed: Neural Computation 12(5):1207-1245, doi:10.1162/089976600300015565)

**How retrieved:** WebSearch ("Schölkopf New Support Vector Algorithms 2000 nu-SVR dual quadratic program"); fetched the PubMed page for the citation; downloaded the Smola/Schölkopf tutorial PDF and read pages 1, 3–8, 12–14 directly for the verbatim equations.

**Key Extracted Points:**

1. **ν-SVR primal (eq 60–61):** minimise `R_ν[f] := R_emp[f] + (λ/2)‖w‖² + νε`, equivalently `min ½‖w‖² + C·(Σ_i(c̃(ξ_i)+c̃(ξ_i*)) + ℓ·ν·ε)` subject to `y_i − ⟨w,x_i⟩ − b ≤ ε + ξ_i`, `⟨w,x_i⟩ + b − y_i ≤ ε + ξ_i*`, `ξ_i, ξ_i* ≥ 0`. The accuracy parameter ε becomes a variable to be minimised, traded off by ν.
2. **ν-SVR dual (eq 62):** maximise `−½ Σ_{i,j}(α_i−α_i*)(α_j−α_j*)·k(x_i,x_j) + Σ_i y_i(α_i−α_i*)` subject to `Σ_i(α_i−α_i*) = 0`, `Σ_i(α_i+α_i*) ≤ C·ν·ℓ`, and `α_i, α_i* ∈ [0, C]`. (Identical to the ε-SVR dual except ε drops out of the objective and the extra ν-budget constraint is added.)
3. **Primal recovery:** `w = Σ_i(α_i−α_i*)·x_i` and `f(x) = Σ_i(α_i−α_i*)·k(x_i,x) + b` (tutorial, after eq 18). For the linear kernel `k(x_i,x_j)=⟨x_i,x_j⟩`.
4. **Theorem 9 (Schölkopf et al. 2000), tutorial p.12:** (1) ν is an upper bound on the fraction of errors; (2) ν is a lower bound on the fraction of support vectors; (3) asymptotically, ν equals both the fraction of SVs and the fraction of errors.

---

### 8. Newman et al. (2015) + CIBERSORT protocol (Chen et al., 2018) — ν-SVR deconvolution method

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC5895181/ (Chen B et al., "Profiling Tumor Infiltrating Immune Cells with CIBERSORT", Methods Mol Biol 2018; 1711:243-259)
**Accessed:** 2026-06-25
**Authority rank:** 1 (Peer-reviewed protocol of the Newman 2015 method)

**How retrieved:** WebFetch of the PMC article with a prompt extracting the ν sweep, selection metric, post-processing, and LM22 dimensions.

**Key Extracted Points:**

1. **ν sweep:** "CIBERSORT uses a set of ν values (0.25, 0.5, 0.75) and chooses the value producing the best performance."
2. **Selection metric:** the ν chosen is the one giving "the lowest root mean square between **m** and the deconvolution result **f** × **B**" (RMSE between observed mixture and reconstruction).
3. **Output:** "by default, deconvolution results are expressed as relative fractions normalized to 1" — i.e. the regression coefficients are zero-clipped (negatives → 0) and the remaining coefficients normalised to sum 1.
4. **LM22 dimensions:** "a signature matrix file consisting of 547 genes that accurately distinguish 22 mature human hematopoietic populations" → 547 genes × 22 cell types.
5. **Standardisation:** the mixture is z-scored with its own mean and sample sd, the signature matrix with ONE mean and ONE sample sd for the whole matrix (CIBERSORT.R v1.04; re-verified 2026-12-23, see `IMMUNE-NUSVR-001-Evidence.md`).

---

### 9. CIBERSORT / LM22 LICENCE (decisive for data handling)

**URL:** https://cibersort.stanford.edu (registration gate); licence text verbatim from the archived CIBERSORT licence https://gist.github.com/dhimmel/58dcd9b512e669f20a65ddf73997b733 ; corroborated by immunedeconv `set_cibersort_mat` docs (LM22 must be downloaded by the user from the CIBERSORT website).
**Accessed:** 2026-06-25
**Authority rank:** 1 (the licence governing the artifact)

**How retrieved:** WebSearch ("CIBERSORT LM22 license terms"); WebFetch of the licence gist extracting the restrictive clauses verbatim.

**Key Extracted Points (verbatim licence clauses):**

1. **No redistribution:** *"RECIPIENT shall not distribute the Program or transfer it to any other person or organization without prior written permission from STANFORD."*
2. **Non-commercial only:** *"RECIPIENT shall not use the Program on behalf of any organization that is not a non-profit organization. RECIPIENT shall not use the Program for commercial advantage, or in the course of for-profit activities."*
3. **No modification:** *"RECIPIENT shall NOT make modifications to the Program."*
4. **Access gate:** LM22 (`LM22.txt`) is only obtainable after registration at https://cibersort.stanford.edu; it is not publicly downloadable as plaintext.

**LICENCE DECISION:** LM22 is **NOT redistributable** (contrast Pfam/CC0). Per the mission-critical data-handling rule, LM22 is therefore **not embedded** in this library. Instead: the ν-SVR algorithm and an **LM22-format loader** (`LoadSignatureMatrix`) are implemented; the caller supplies `LM22.txt` under their own CIBERSORT licence. Only a small synthetic/representative signature matrix is bundled (the pre-existing 5-marker `DefaultSignatureMatrix`), used for tests and as a non-LM22 default.

### 10. Monaco et al. (2019) — ABIS-Seq immune signature matrix (bundled, CC BY 4.0)

**URL (paper):** https://pmc.ncbi.nlm.nih.gov/articles/PMC6367568/ (PubMed Central, open access)
**URL (data):** PMC6367568 supplementary `mmc6.xlsx` = Table S5, retrieved via the Europe PMC supplementaryFiles endpoint https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6367568/supplementaryFiles
**DOI:** 10.1016/j.celrep.2019.01.041   **PMID:** 30726743
**Accessed:** 2026-06-25
**Authority rank:** 1 (peer-reviewed paper) + 5 (published dataset; the signature matrix itself)

**How retrieved:** WebSearch ("Monaco 2019 ABIS sigmatrixRNAseq signature matrix Cell Reports supplementary"); WebFetch of PMC6367568 (licence + dimensions + supplementary file map: Table S5 = `mmc6.xlsx`); `curl` of the Europe PMC `supplementaryFiles` ZIP → extracted `mmc6.xlsx` → parsed sheet "ABIS-Seq" (the RNA-seq signature matrix) into a TSV with a Python `zipfile`/`ElementTree` reader. The GitHub repo `giannimonaco/ABIS` (`data/sigmatrixRNAseq.txt`) carries the same values rounded to 2 d.p.; the GitHub API reports **no declared LICENSE** on that repo, so the matrix was taken from the **CC BY 4.0 paper supplementary**, not the repo.

**Key Extracted Points (verbatim where quoted):**

1. **Licence (verbatim, from PMC6367568):** *"© 2019 The Authors. This is an open access article under the CC BY license (http://creativecommons.org/licenses/by/4.0/)."* → **CC BY 4.0 = permissive-with-attribution = OK to bundle** with attribution.
2. **Citation:** Monaco G, Lee B, Xu W, et al. "RNA-Seq Signatures Normalized by mRNA Abundance Allow Absolute Deconvolution of Human Immune Cell Types." *Cell Reports* 26(6):1627–1640.e7, 2019.
3. **Matrix dimensions (from `mmc6.xlsx`, sheet "ABIS-Seq"):** header = `Gene symbol` + **17 immune cell types** (Monocytes C, NK, T CD8 Memory, T CD4 Naive, T CD8 Naive, B Naive, T CD4 Memory, MAIT, T gd Vd2, Neutrophils LD, T gd non-Vd2, Basophils LD, Monocytes NC+I, B Memory, mDCs, pDCs, Plasmablasts); **1296 gene rows**; values are mRNA-abundance-normalised expression. (The study profiled 29 cell types; the well-conditioned RNA-seq deconvolution matrix merges them into 17.)
4. **Exact values (verbatim from the sheet):** `S1PR3` / Monocytes C = `45.720735005602499`; `CD8A` / T CD8 Memory = `1060.1507652944399`; `MS4A1` / B Naive = `3220.5650656491198`; `S1PR3` / mDCs = `3.9962058331855701`.

**BUNDLE DECISION:** ABIS-Seq is bundled as `Resources/ABIS_sigmatrixRNAseq.tsv` (embedded resource) with a provenance/licence header citing Monaco 2019 + CC BY 4.0, exposed via `ImmuneAnalyzer.LoadBundledAbisSignatureMatrix()`. This makes `DeconvoluteImmuneCellsNuSvr` work out-of-the-box. It does **not** replace LM22 (different cell-type set / scale); exact CIBERSORT-LM22 parity is not claimed and LM22 remains caller-supplied.

---

## Documented Corner Cases and Failure Modes

### From Newman et al. (2015) — CIBERSORT

1. **Low signal-to-noise:** When expression profiles have high noise, deconvolution accuracy degrades significantly.
2. **Missing signature genes:** If a substantial fraction of signature genes are missing from the expression profile, deconvolution results become unreliable.
3. **Collinear cell types:** Closely related cell types (e.g., resting vs. activated NK cells) are harder to distinguish.
4. **Non-hematopoietic content:** CIBERSORT estimates only hematopoietic fractions; non-immune cells are represented in the residual.

### From Yoshihara et al. (2013) — ESTIMATE

1. **Low purity tumors:** ESTIMATE score may exceed the valid range for tumor purity calculation at extreme values.
2. **Non-solid tumors:** ESTIMATE was designed for solid tumors; hematological malignancies are not appropriate inputs.

### General

1. **Empty expression profile:** No genes → no scores can be computed.
2. **No overlapping genes:** If signature genes don't overlap with the input expression profile, all scores should be zero/undefined.
3. **Negative expression values:** Log-transformed expression data may contain negative values; these are valid inputs.
4. **Single gene overlap:** Minimal overlap should produce minimal but non-zero scores.

---

## Test Datasets

### Dataset 1: Synthetic Pure Immune Cell Type

**Source:** Derived from CIBERSORT LM22 concept — pure cell type should deconvolve to 100% that type.

| Parameter | Value |
|-----------|-------|
| Cell type | CD8 T cells |
| Gene count | 5 marker genes |
| Expected fraction | 1.0 for CD8 T cells, 0.0 for others |

### Dataset 2: Equal Mixture of Two Cell Types

**Source:** Mathematical derivation — average of two signature columns.

| Parameter | Value |
|-----------|-------|
| Cell types | B cells + T cells |
| Mixture ratio | 50:50 |
| Expected fractions | 0.5 each |

### Dataset 3: ESTIMATE-like Immune Scoring

**Source:** Derived from Yoshihara et al. (2013) ssGSEA concept.

| Parameter | Value |
|-----------|-------|
| Gene set | Immune signature genes |
| High immune sample | High expression of immune markers |
| Low immune sample | Low expression of immune markers |
| Expected | High sample immune score > Low sample immune score |

---

### Dataset 4: ν-SVR planted-truth recovery (synthetic mixture)

**Source:** Constructed this session per the CIBERSORT linear-mixture model `m = B·f` (Newman et al., 2015).

| Parameter | Value |
|-----------|-------|
| Signature B | bundled 5-marker × 22-cell-type `DefaultSignatureMatrix` |
| Planted fractions f | T_cells_CD8 = 0.60, B_cells_naive = 0.30, Monocytes = 0.10 |
| Bulk m | `m = B·f` (85 overlapping genes) |
| Expected / Observed (R e1071, 2026-12-23) | the real CIBERSORT core algorithm returns CD8 0.60001, B_naive 0.29999, Monocytes 0.09998 (ν = 0.5; absent types ≤ 1.2e-5); the C# implementation equals R to 1e-15 (planted-truth recovery of 22 types is only as exact as SMO's tolerance 1e-3 allows). Superseded: the earlier "within ≈0.005; CD8 0.5971" came from the previous custom solver. |

### Dataset 5: e1071 (LIBSVM) CIBERSORT-core reference — SUPERSEDED the scikit-learn dataset (2026-12-23)

**Source:** R 4.3.3 `e1071::svm(type = "nu-regression", kernel = "linear", nu, cost = 1, scale = FALSE)` on the globally standardised problem (`tools/review/oracles/B26/cibersort_toy_oracle.R`, case `toy_all`).
The scikit-learn reference of 2026-06-25 (0.508497 / 0.179491 / 0.312012, ν = 0.75) used a *per-column* z-score of the signature matrix, which is not what CIBERSORT does; with CIBERSORT's standardisation the answer is different (ν = 0.25).

| Parameter | Value |
|-----------|-------|
| Signature (3 cell types × 3 disjoint markers each) | TypeA {a1:10,a2:8,a3:6}, TypeB {b1:9,b2:7,b3:5}, TypeC {c1:11,c2:4,c3:8} |
| Planted f | TypeA 0.5, TypeB 0.2, TypeC 0.3 |
| Standardisation | `X <- (X − mean(X)) / sd(X)` (one mean, one sample sd); `y <- (y − mean(y)) / sd(y)` |
| Selected ν (lowest RMSE, `which.min`) | 0.25 (ν = 0.75 alone: 0.50007 / 0.19998 / 0.29995) |
| R normalised fractions | TypeA 0.5908624569000885, TypeB 0.10964913584442743, TypeC 0.299488407255484; correlation 0.9852599454718438; RMSE 0.4898460706624863 |
| This implementation | identical to 1e-15 |

### Dataset 6: Bundled ABIS-Seq planted-truth recovery (Monaco 2019, CC BY 4.0)

**Source:** the bundled `Resources/ABIS_sigmatrixRNAseq.tsv` (Online Source 10), 1296 genes × 17 cell types. Synthetic bulk `m = ABIS·f`.

| Parameter | Value |
|-----------|-------|
| Dimensions | 1296 genes × 17 cell types |
| Reference values (exact, from Table S5) | S1PR3/Monocytes C = 45.720735005602499; CD8A/T CD8 Memory = 1060.1507652944399; MS4A1/B Naive = 3220.5650656491198 |
| Planted f (two well-separated lineages) | NK 0.60, Monocytes C 0.40 |
| Recovered (R e1071 = this implementation to 1e-15) | NK 0.59999087, Monocytes C 0.39999570 (ν = 0.5); the 15 absent types 0 … 2.9e-6; correlation 0.99999999999 |
| Planted f (single population) | Monocytes C 1.0 |
| Recovered (R e1071 = this implementation) | Monocytes C = 0.99998745 (absent types ≤ 3.0e-6), correlation 0.99999999998 — the real algorithm does not return an exact one-hot |

Note on recovery quality: ABIS has 1296 shared genes spanning ~4 orders of magnitude; after z-standardisation the ε-insensitive ν-SVR recovers well-separated lineages to within a small bounded deviation and pure single-population mixtures exactly. Highly collinear T-cell-heavy mixtures recover the correct support but looser proportions (a documented property of the unmodified engine, consistent with Newman 2015 corner case 3 — collinear cell types are harder to distinguish), so the planted-truth test uses well-separated lineages + a one-hot case.

---

## Assumptions

1. **PARTIALLY RESOLVED (2026-06-25): a permissive signature matrix is now bundled.** The default `DefaultSignatureMatrix` remains a simplified 5-marker × 22-cell-type matrix, but a real, published signature matrix now ships out-of-the-box: the **ABIS-Seq** matrix (Monaco et al., 2019, CC BY 4.0; 1296 genes × 17 immune cell types) is bundled as an embedded resource and exposed via `LoadBundledAbisSignatureMatrix()`, feeding the existing ν-SVR. **Residual:** the **CIBERSORT LM22** matrix specifically (547 genes × 22 cell types) is still caller-supplied — Stanford forbids its redistribution (Online Source 9) — and exact LM22/CIBERSORT parity is not claimed.

2. **RESOLVED (2026-06-25): ν-SVR now implemented.** The CIBERSORT ν-support-vector-regression deconvolution (Newman et al., 2015; Schölkopf et al., 2000) is implemented as the opt-in `DeconvoluteImmuneCellsNuSvr` (sweeps ν ∈ {0.25, 0.5, 0.75}, selects lowest-RMSE, zero-clips and normalises to sum 1). `DeconvoluteImmuneCells` retains the NNLS/LLSR baseline (Abbas et al., 2009) unchanged. The ν-SVR solver was verified by (a) planted-truth recovery and (b) a cross-implementation match against scikit-learn 1.6.1 `NuSVR` (libsvm). **Residual:** the LM22 matrix itself is caller-supplied (Stanford licence forbids redistribution — see Online Source 9); exact reproduction of CIBERSORT's published per-sample fractions also requires LM22 + the tool's full quantile-normalisation pipeline, which is out of scope.

3. **RESOLVED (2026-12-23): ssGSEA is now the ESTIMATE algorithm** — per-sample ranks with average ties, rank^0.25 hit weights, integral of the running sum (verified against an independent base-R re-expression of ESTIMATE's `estimateScore()`; see "B26 review" below). The earlier "simplified ssGSEA" wording described a pre-June version.

---

## Recommendations for Test Coverage

1. **MUST Test:** Empty/null expression profile → returns zero/empty results — Evidence: Standard robustness
2. **MUST Test:** Single cell type signature → deconvolves to 100% that type — Evidence: CIBERSORT mathematical identity (Newman et al., 2015)
3. **MUST Test:** Equal mixture of two cell types → ~50:50 fractions — Evidence: CIBERSORT linear model property (Newman et al., 2015)
4. **MUST Test:** Cell fractions sum to 1.0 (invariant) — Evidence: CIBERSORT normalization (Newman et al., 2015)
5. **MUST Test:** All fractions ≥ 0 (invariant) — Evidence: NNLS non-negativity constraint (Newman et al., 2015)
6. **MUST Test:** Immune score ordering: high-immune > low-immune sample — Evidence: ESTIMATE concept (Yoshihara et al., 2013)
7. **MUST Test:** No overlapping genes → zero scores — Evidence: Mathematical definition
8. **SHOULD Test:** Unequal mixture → proportional fractions — Rationale: Validates linearity of deconvolution
9. **SHOULD Test:** Expression profile with genes not in signature → ignored — Rationale: Robustness to extra genes
10. **COULD Test:** Large number of cell types → all fractions computed — Rationale: Scalability
11. **MUST Test (ν-SVR):** Planted-truth `m = B·f` → `DeconvoluteImmuneCellsNuSvr` recovers f — Evidence: Newman et al. (2015) linear mixture (Dataset 4)
12. **MUST Test (ν-SVR):** Match R `e1071::svm` (LIBSVM; CIBERSORT's solver) on planted problems — Evidence: Dataset 5; `IMMUNE-NUSVR-001-Evidence.md`; Schölkopf et al. (2000)
13. **MUST Test (ν-SVR):** Selected ν ∈ {0.25, 0.5, 0.75} by lowest RMSE — Evidence: CIBERSORT protocol (Chen et al., 2018)
14. **MUST Test (ν-SVR):** Fractions ≥ 0 and Σ = 1 (zero-clip + normalise) — Evidence: Newman et al. (2015)
15. **MUST Test (loader):** LM22-format TSV parses to cellType→(gene→value); rejects empty/ragged/non-numeric — Evidence: LM22 file format (Newman et al., 2015)
16. **MUST Test (ABIS):** `LoadBundledAbisSignatureMatrix()` loads the published dimensions (1296 genes × 17 cell types) and exact reference values — Evidence: Monaco et al. (2019), Table S5 (Dataset 6, Online Source 10)
17. **MUST Test (ABIS):** Planted-truth `m = ABIS·f` → `DeconvoluteImmuneCellsNuSvr` recovers f (well-separated lineages within tolerance; pure single population exactly) — Evidence: Dataset 6; Newman et al. (2015)

---

## References

1. Newman AM, Liu CL, Green MR, et al. (2015). Robust enumeration of cell subsets from tissue expression profiles. Nature Methods 12(5):453-457. https://doi.org/10.1038/nmeth.3337
2. Yoshihara K, Shahmoradgoli M, Martínez E, et al. (2013). Inferring tumour purity and stromal and immune cell admixture from expression data. Nature Communications 4:2612. https://doi.org/10.1038/ncomms3612
3. Becht E, Giraldo NA, Lacroix L, et al. (2016). Estimating the population abundance of tissue-infiltrating immune and stromal cell populations using gene expression. Genome Biology 17(1):218. https://doi.org/10.1186/s13059-016-1070-5
4. Subramanian A, Tamayo P, Mootha VK, et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. PNAS 102(43):15545-15550. https://doi.org/10.1073/pnas.0506580102
5. Newman AM, Steen CB, Liu CL, et al. (2019). Determining cell type abundance and expression from bulk tissues with digital cytometry. Nature Biotechnology 37(7):773-782. https://doi.org/10.1038/s41587-019-0114-2
6. Schölkopf B, Smola AJ, Williamson RC, Bartlett PL (2000). New support vector algorithms. Neural Computation 12(5):1207-1245. https://doi.org/10.1162/089976600300015565 (PMID 10905814). ν-SVR equations from Smola AJ, Schölkopf B (2004), A tutorial on support vector regression, Statistics and Computing 14:199-222, eqs (60)–(62): https://alex.smola.org/papers/2003/SmoSch03b.pdf
7. Chen B, Khodadoust MS, Liu CL, Newman AM, Alizadeh AA (2018). Profiling Tumor Infiltrating Immune Cells with CIBERSORT. Methods Mol Biol 1711:243-259. https://pmc.ncbi.nlm.nih.gov/articles/PMC5895181/
8. CIBERSORT licence (Stanford University). Verbatim clauses: https://gist.github.com/dhimmel/58dcd9b512e669f20a65ddf73997b733 ; registration/download gate: https://cibersort.stanford.edu
9. Pedregosa F, et al. (2011). Scikit-learn: Machine Learning in Python (NuSVR, libsvm backend). JMLR 12:2825-2830. Used as the ν-SVR reference until 2026-12-23; replaced by the real R `e1071`/LIBSVM (its fork differs from LIBSVM master in the solver and matched R only in robust cases).
10. Monaco G, Lee B, Xu W, Mustafah S, Hwang YY, Carré C, Burdin N, et al. (2019). RNA-Seq Signatures Normalized by mRNA Abundance Allow Absolute Deconvolution of Human Immune Cell Types. Cell Reports 26(6):1627-1640.e7. https://doi.org/10.1016/j.celrep.2019.01.041 (PMID 30726743; open access, CC BY 4.0; PMC6367568). Bundled ABIS-Seq signature matrix = Table S5, sheet "ABIS-Seq" (`mmc6.xlsx`).

---

## Change History

- **2026-03-06**: Initial documentation.
- **2026-06-25**: Added Online Sources 7–9 (ν-SVR formulation per Schölkopf 2000 / Smola tutorial eqs 60–62; CIBERSORT ν sweep + RMSE selection + zero-clip/sum-to-1; LM22 licence decision — caller-supplied, not redistributable). Resolved Assumption 2 (ν-SVR implemented as opt-in `DeconvoluteImmuneCellsNuSvr` + `LoadSignatureMatrix`). Added planted-truth + scikit-learn `NuSVR` cross-check datasets.
- **2026-06-25**: Bundled the ABIS-Seq immune signature matrix (Monaco et al., 2019, CC BY 4.0; 1296 genes × 17 cell types) as an embedded resource, exposed via `LoadBundledAbisSignatureMatrix()` feeding the existing ν-SVR — deconvolution now works out-of-the-box. Added Online Source 10, Dataset 6 (ABIS planted-truth), and test recommendations 16–17. Partially resolved Assumption 1: the residual is now the **CIBERSORT-LM22-specific** matrix only (still caller-supplied; no exact-CIBERSORT parity claim). Defaults unchanged.
- **2026-12-23 (B26 full review):** ν-SVR / CIBERSORT evidence moved to `IMMUNE-NUSVR-001-Evidence.md` (real e1071/preprocessCore/R-RNG comparison, solver replaced); Datasets 4–6 and Assumption 3 corrected; ESTIMATE ssGSEA and NNLS re-verified (section below).

---

## B26 review (2026-12-23) — ESTIMATE ssGSEA and NNLS

### Sources opened

1. **ESTIMATE R package `estimateScore()`** (R-Forge `estimate` 1.0.13, GPL-2; read via rdrr.io/rforge/estimate/src/R/estimateScore.R) and **tidyestimate** (github.com/KaiAragaki/tidyestimate, `R/estimate_score.R`, `gene_sets`, `common_genes`; GPL ≥ 2) — both only read.
   Facts: per sample `rank(ties.method = "average")`, `10000 * rank / N` (N = number of genes **after `filterCommonGenes`**, the 10 412 genes shared by the Affymetrix, Agilent and RNA-seq platforms), genes ordered by decreasing value (ties keep the input order),
   hit weight `|rank|^0.25` normalised over the hits, miss penalty `1 / N_miss`, `ES = sum(cumsum(P_hit) − cumsum(P_miss))`; ESTIMATE score = stromal + immune; Affymetrix purity `cos(0.6049872018 + 0.0001467884 · score)`, NA when negative.
2. **Yoshihara et al. (2013)** Nat Commun 4:2612, https://www.nature.com/articles/ncomms3612 (opened 2026-12-23; "Rights and permissions": Creative Commons Attribution-NonCommercial-ShareAlike 3.0). Methods: "we extracted 10,412 common genes" shared by the six expression platforms; the supplementary information lists Supplementary Data 1 ("A gene list of stromal and immune signatures"), Supplementary Data 2 (scores in TCGA), Supplementary Note 1 (TCGA contributors) and Supplementary Fig. S1 (flowchart) — **the 10,412-gene list is not published in the paper**.
   **BLOCKED proof for embedding the common-gene list:** the list ships only inside the ESTIMATE R package (`rdrr.io/rforge/estimate/`, DESCRIPTION `License: GPL-2`, version 1.0.13) and `tidyestimate` (`DESCRIPTION` of github.com/KaiAragaki/tidyestimate, `License: GPL (>= 2)`); this repository is MIT-licensed, so a GPL data table cannot be bundled. Sources tried: the paper and its supplementary listing (no list), ESTIMATE on R-Forge (HTTP 403; the rdrr.io mirror is readable), tidyestimate (GPL). Consequence: the `commonGenes` overload takes the list from the caller; without it N is the number of genes of the profile.
3. **scipy.optimize.nnls 1.18.1** (SciPy; Lawson & Hanson 1995, ch. 23) as the NNLS reference — executed; its C source `scipy/optimize/src/nnls.c` (https://raw.githubusercontent.com/scipy/scipy/main/scipy/optimize/src/nnls.c, BSD-3, opened 2026-12-23) was read for the algorithm only: entering variable = largest positive dual; the candidate is rejected ("Reject j as a candidate to be moved from set z to set p. Set w(j)=0., and loop back to test dual coeffs again") when its coefficient in the enlarged fit is not positive (`ztest > 0` test, plus a column-independence test); inner loop with the alpha interpolation; QR (Householder) updates for the passive-set fit.
4. **tidyestimate `gene_sets`**: the HGNC-updated lists differ from the repository's default lists (the symbols of the original `SI_geneset.gmt`) in exactly six same-position renames — FYB→FYB1, WISP1→CCN4, GPR124→ADGRA2, LPPR4→PLPPR4, TXNDC3→NME8, ODZ4→TENM4; every old symbol is a listed synonym of the new one in tidyestimate's `common_genes` table.
   `ImmuneAnalyzer.SignatureGeneSymbolAliases` records them, and a signature gene is matched under either symbol. 
5. **Yoshihara 2013 Supplementary Data 1** (xlsx, sheet "signatures", rows `Stromal141_UP` and `Immune141_UP`; https://static-content.springer.com/esm/art%3A10.1038%2Fncomms3612/MediaObjects/41467_2013_BFncomms3612_MOESM488_ESM.xlsx, opened 2026-12-23): 141 distinct genes per list. `DefaultStromalSignatureGenes` and `DefaultImmuneSignatureGenes` are **identical to these lists in content and order** (`tools/review/oracles/B26/estimate_signature_check.py`; `python3 -I`, standard library only); the paper uses the original symbols (`WISP1`, `GPR124`, `LPPR4`, `TXNDC3`, `ODZ4` in the stromal list at positions 22, 27, 42, 125, 135; `FYB` at position 2 of the immune list, 0-based), i.e. the six renames are exactly the symbols the lists keep and the aliases resolve. No change to the lists was necessary.

### Findings and reference numbers

| Check | Reference (R / scipy) | Result |
|-------|----------------------|--------|
| ESTIMATE ssGSEA, 982 genes, integer (massively tied) values, 3 samples, default lists (alias-resolved, overlap 141 / 141) | `estimate_oracle.R` (base-R re-expression; `LC_ALL=C` tie order = gene symbol) | stromal / immune / ESTIMATE / purity within 5e-12: S1 −61.99499519 / 316.43799078 / 254.44299559 / 0.80069823; S2 310.33916334 / −11.30601439 / 299.03314895 / 0.79676002; S3 72.44994745 / 47.89639103 / 120.34633848 / 0.81233431 |
| Same with `commonGenes` = signature genes + 300 fillers | `estimate_oracle.R` on the filtered matrix | S1 144.06197826, S2 147.26310272, S3 83.06351727 (ESTIMATE score), equal to 1e-9 |
| Superseded implementation (position ranks, dictionary-order ties) | — | ESTIMATE scores 273.43 / 319.42 / 144.41 instead of 254.44 / 299.03 / 120.35 (+7.5 % / +6.8 % / +20 %) on tied data |
| `SolveNnls` vs `scipy.optimize.nnls`, 280 random systems of 7 kinds (full, noisy, signed, rank-deficient, wide, ill-conditioned 1e-4, negative rhs) | `nnls_systems.py` (N = 280) | worst absolute residual excess 3.6e-15, worst \|Δx\| on unique-solution systems 1.1e-14, no system worse than scipy (before the iterative refinement of the passive-set solve: 2.2e-13 and 1.3e-14) |
| 12 ABIS mixtures (1296 × 17, κ(A) = 214) | scipy | worst absolute residual excess 5.7e-14 (relative 5.9e-16; before the refinement 1.4e-13) |
| Harsher collinearity (columns equal to within 1e-6 / 1e-7 / 1e-8), 60 systems | `nnls_harsh_systems.py` | amp 1e-6: 4.6e-15; amp 1e-7: worst excess 7.6e-8; amp 1e-8: 1.2e-8; 6 of 60 systems worse than scipy, worst relative 1.6e-5 (before the rejection of dependent candidates: 8 of 60, worst 1.2e-7 / 2.5e-5). Limit: the normal equations cannot resolve columns differing by ~1e-7 that scipy's QR still resolves — documented |

Hand-computed tie case (unit test): profile A = 2, B = 2, C = 1, D = 0; average ranks D 1, C 2, A = B = 3.5; immune {B, D}: score `2p − 2`, stromal {A, D}: `3p − 1.5`, `p = 3.5^¼ / (3.5^¼ + 1)`.

### Behaviour decisions

- **NaN expression** = not measured: the gene takes no rank and does not count towards N (±Infinity is an ordinary extreme value). Previously NaN produced an undefined sort order.
- Equal values are ordered by gene symbol (ordinal) so the score does not depend on the dictionary enumeration order (the R package keeps the input order; its input is sorted by symbol in the oracle).
- The score is a sum over N positions: it scales with the number of ranked genes. Without the common-gene filter the number is profile-specific; the documentation says so and `EstimateTumorPurity` remains the Affymetrix-only transform.
- **NNLS (`SolveNnls`), two changes (2026-12-23, both reference-confirmed above):** (1) *Candidate rejection.* The old loop had no Lawson–Hanson step 6: when the entering variable got the coefficient 0 in the passive-set fit it was dropped again, the gradient was recomputed, and the same variable was chosen again until `maxIterations` — blocking every lower-dual candidate. Trace of harsh system 31 (5 columns equal to within 1e-7): iteration 1 enters column 4 with dual 2.2e-10, `z = [0, 0, 2.5267, 0, 0]` (z[4] exactly 0), repeated at iterations 3, 5, 7, … Now the candidate is rejected (`w = 0`) as in `nnls.c`; harsh system 23 (25 × 4): residual excess over scipy 5.8e-8 → −3e-16 (test `SolveNnls_NearlyDependentCandidate_IsRejectedAndTheNextCandidateEnters`). With `z == 0` the old alpha ratio `0/0` was also `NaN`. (2) *Guarded iterative refinement* of the passive-set solve (`z += (AᵀA)⁻¹Aᵀ(b − Az)`, accepted only if the residual norm decreases, at most 3 steps): the 280-system sweep improves from 2.2e-13 to 3.6e-15 and the consistent 15 × 8 system from 5.8e-14 to 4e-15 (test `SolveNnls_ConsistentSystem_ReachesTheRoundOffResidualOfScipy`); ABIS 1.4e-13 → 5.7e-14. **Remaining limit:** for columns equal to within ~1e-7 the normal equations (condition number squared) cannot resolve a column that scipy's QR accepts (scipy: `z > 0`; here: `z[q] ≤ 0`, 6 of 60 harsh systems, worst excess 7.6e-8). Checked in long double: the residual of the C# solution equals the exact least-squares residual on its own support (so the per-support solve is exact; only the support differs). Tried and not adopted (no gain on the 60 harsh systems): column equilibration of the normal equations (10 of 60 worse, worst 1.7e-7) and a scale-free stopping tolerance `n·eps·max|A|·max|b|` instead of the absolute `1e-15`. A Householder-QR passive-set solve would remove the limit but would leave `SolveLinearSystem` unused (kept by decision, B26 post-completion note).
- `DeconvoluteImmuneCells` (Abbas-style NNLS): `Rmse` is computed from the *normalised* fractions against the raw mixture, so it also contains the scale ratio between mixture and signature; `Correlation` is scale-free. Documented in the XML docs; not changed (no reference defines this RMSE).
- `DefaultSignatureMatrix` is an illustrative 22 × 5-marker toy (cell-type names from LM22, hand-assigned weights), not LM22: documented.
