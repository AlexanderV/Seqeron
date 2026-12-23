# Test Specification: ONCO-IMMUNE-001

**Test Unit ID:** ONCO-IMMUNE-001
**Area:** Oncology
**Algorithm:** Immune Infiltration Estimation (ESTIMATE ssGSEA, NNLS deconvolution, CIBERSORT core algorithm + pipeline)
**Status:** ☑ Complete — B26 full review 2026-12-23 (Stage A PASS-WITH-NOTES, Stage B FIXED; reference-verified against R / scipy)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Newman et al. (2015). Robust enumeration of cell subsets from tissue expression profiles. Nature Methods. | 1 (Peer-reviewed) | https://doi.org/10.1038/nmeth.3337 | 2026-03-06 |
| 2 | Yoshihara et al. (2013). Inferring tumour purity and stromal and immune cell admixture from expression data. Nature Communications. | 1 (Peer-reviewed) | https://doi.org/10.1038/ncomms3612 | 2026-03-06 |
| 3 | Barbie et al. (2009). Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. Nature. | 1 (Peer-reviewed) | https://doi.org/10.1038/nature08460 | 2026-03-06 |
| 4 | Subramanian et al. (2005). Gene set enrichment analysis. PNAS. | 1 (Peer-reviewed) | https://doi.org/10.1073/pnas.0506580102 | 2026-03-06 |
| 5 | Abbas et al. (2009). Deconvolution of blood microarray data identifies cellular activation patterns in systemic lupus erythematosus. PLoS One. | 1 (Peer-reviewed) | https://doi.org/10.1371/journal.pone.0006098 | 2026-03-06 |
| 6 | Lawson & Hanson (1995). Solving Least Squares Problems. SIAM Classics in Applied Mathematics. | 2 (Textbook) | ISBN 978-0-89871-356-5 | 2026-03-06 |
| 7 | Wikipedia — CIBERSORT | 4 (Wikipedia) | https://en.wikipedia.org/wiki/CIBERSORT | 2026-03-06 |
| 8 | Becht et al. (2016). Estimating the population abundance of tissue-infiltrating immune and stromal cell populations using gene expression. Genome Biology. | 1 (Peer-reviewed) | https://doi.org/10.1186/s13059-016-1070-5 | 2026-03-06 |
| 9 | Hänzelmann et al. (2013). GSVA: gene set variation analysis for microarray and RNA-Seq data. BMC Bioinformatics. | 1 (Peer-reviewed) | https://doi.org/10.1186/1471-2105-14-7 | 2026-03-06 |
| 10 | Schölkopf et al. (2000). New support vector algorithms. Neural Computation 12(5):1207-1245 (ν-SVR dual). | 1 (Peer-reviewed) | https://doi.org/10.1162/089976600300015565 ; eqs 60–62: https://alex.smola.org/papers/2003/SmoSch03b.pdf | 2026-06-25 |
| 11 | Chen et al. (2018). Profiling Tumor Infiltrating Immune Cells with CIBERSORT. Methods Mol Biol 1711:243-259. | 1 (Peer-reviewed protocol) | https://pmc.ncbi.nlm.nih.gov/articles/PMC5895181/ | 2026-06-25 |
| 12 | CIBERSORT licence (Stanford). No-redistribution, non-commercial terms; LM22 registration gate. | 1 (governing licence) | https://gist.github.com/dhimmel/58dcd9b512e669f20a65ddf73997b733 ; https://cibersort.stanford.edu | 2026-06-25 |
| 13 | Monaco et al. (2019). RNA-Seq Signatures Normalized by mRNA Abundance Allow Absolute Deconvolution of Human Immune Cell Types. Cell Reports 26(6):1627-1640.e7 (CC BY 4.0; bundled ABIS-Seq matrix = Table S5). | 1 (Peer-reviewed) + 5 (dataset) | https://doi.org/10.1016/j.celrep.2019.01.041 ; PMC6367568 (mmc6.xlsx, sheet "ABIS-Seq") | 2026-06-25 |
| 14 | R 4.3.3 `e1071::svm` (LIBSVM), `preprocessCore::normalize.quantiles`, base-R `set.seed`/`sample` and the CIBERSORT R script v1.04 (read only) — the reference implementation of the CIBERSORT core algorithm and pipeline; supersedes the scikit-learn `NuSVR` reference of 2026-06-25 (per-column standardisation, not CIBERSORT's). | 3 (reference implementation) | `tools/review/oracles/B26/cibersort_oracle.R`, `cibersort_toy_oracle.R`, `libsvm_small_oracle.R`; github.com/cjlin1/libsvm; github.com/bmbolstad/preprocessCore | 2026-12-23 |
| 15 | ESTIMATE R package `estimateScore()` (R-Forge, GPL — read only) and `tidyestimate` (github.com/KaiAragaki/tidyestimate) — ssGSEA with average ranks, common-gene filter; re-expressed in base R as the oracle | 3 (reference implementation) | `tools/review/oracles/B26/estimate_oracle.R` | 2026-12-23 |
| 16 | SciPy 1.18.1 `scipy.optimize.nnls` (Lawson–Hanson) — NNLS reference | 3 (reference implementation) | `tools/review/oracles/B26/nnls_unit_cases.py`, `nnls_systems.py`, `nnls_harsh_systems.py`, `nnls_testdata.py` (writes the two embedded gz data files), `nnls_abis_mixtures.py` (12 ABIS mixtures), `nnls_iteration_limit.py` (inner-iteration need); `scipy/optimize/src/nnls.c` v1.18.1 and `nnls.f` v1.11.4 (read) | 2026-12-23 |

### 1.2 Key Evidence Points

1. **NNLS deconvolution**: The NNLS/LLSR approach solves min ||m - S·f||² s.t. f ≥ 0 to estimate proportions of 22 immune cell types from bulk RNA expression — Abbas et al. (2009), Lawson & Hanson (1995). Newman et al. (2015) benchmarked this as one of several deconvolution methods alongside their ν-SVR-based CIBERSORT.
2. Cell fractions must satisfy: f ≥ 0 and Σf = 1 after normalization — Newman et al. (2015)
3. Deconvolution model: m = S × f, solved as min ||m - S·f||² s.t. f ≥ 0 — Lawson & Hanson (1995), Abbas et al. (2009)
4. ESTIMATE computes immune/stromal scores using ssGSEA enrichment, then derives tumor purity via cos(a + b × estimateScore) — Yoshihara et al. (2013)
5. ssGSEA enrichment score: integral (sum) of the weighted running sum across all ranked positions, with hit weighting by rank^τ (τ=0.25, rank = N−i for gene at descending-sorted position i; **equal values share the average rank**, `rank(ties.method = "average")` of the ESTIMATE package) — Barbie et al. (2009), Hänzelmann et al. (2013), ESTIMATE `estimateScore()`. The GSVA ssGSEA function weights hits by rank (integer position), not by expression value.
6. Tumor purity coefficients: a = 0.6049872018, b = 0.0001467884 — Yoshihara et al. (2013)
7. **ν-SVR deconvolution (CIBERSORT)**: linear-kernel ν-SVR of `y` on the columns of `X` solved as LIBSVM/e1071 solve it (`type = "nu-regression", kernel = "linear", cost = 1, tolerance = 0.001, scale = FALSE`); dual: maximise `−½Σ(α_i−α_i*)(α_j−α_j*)⟨x_i,x_j⟩ + Σy_i(α_i−α_i*)` s.t. `Σ(α_i−α_i*)=0`, `Σ(α_i+α_i*) = Cνℓ` (LIBSVM equality form), `α_i,α_i*∈[0,C]`; `w = Σ(α_i−α_i*)x_i` — Schölkopf et al. (2000), eqs 60–62; Chang & Lin (2011). Standardisation is global (`X ← (X−mean(X))/sd(X)`, one mean, sample sd), `y ← (y−mean(y))/sd(y)` — CIBERSORT R script v1.04.
8. **ν sweep + selection**: CIBERSORT sweeps ν ∈ {0.25, 0.5, 0.75}, zero-clips negative weights, normalises to sum 1 and keeps the ν with the lowest RMSE of `X·w` against the standardised mixture (`which.min`, NaN skipped) — Chen et al. (2018), Newman et al. (2015), CIBERSORT R script. `RunCibersort` adds `max<50 ⇒ 2^Y`, quantile normalisation, permutation P-value and absolute modes of the script.
9. **LM22 dimensions + licence**: LM22 = 547 genes × 22 cell types; Stanford licence forbids redistribution ("RECIPIENT shall not distribute the Program …"), so LM22 is caller-supplied — Newman et al. (2015); CIBERSORT licence (source 12).

### 1.3 Documented Corner Cases

1. **Empty expression profile**: No genes → no enrichment/deconvolution possible — Mathematical definition
2. **No overlapping genes**: If signature genes don't overlap with input, scores should be zero — Mathematical definition
3. **Collinear cell types**: Closely related cell types (e.g., resting/activated NK) are harder to distinguish via NNLS — Newman et al. (2015), Abbas et al. (2009)
4. **ESTIMATE score extremes**: the purity cosine is never above 1; where it is negative (score above 6579.60 or below −14822.58, only with N ≳ 6580 ranked genes) ESTIMATE / tidyestimate report NA — mirrored as `NaN`, never clamped to 0 — Yoshihara et al. (2013); ESTIMATE `estimateScore()`; tidyestimate `estimate_score()`

### 1.4 Known Failure Modes / Pitfalls

1. **Low signal-to-noise**: High noise degrades deconvolution accuracy — Newman et al. (2015)
2. **Too few overlapping genes**: If most signature genes are missing, deconvolution becomes underdetermined — Newman et al. (2015)
3. **Non-hematopoietic content**: NNLS deconvolution only estimates hematopoietic fractions; residual represents non-immune cells — Newman et al. (2015), Abbas et al. (2009)

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `EstimateInfiltration` | `ImmuneAnalyzer` | **Canonical** | ssGSEA-based immune/stromal scoring (integral form, τ=0.25; per-sample ranks, nothing cohort-normalised) + the Affymetrix purity cosine of `EstimateTumorPurity` per Yoshihara et al. (2013), Barbie et al. (2009), Hänzelmann et al. (2013). Three overloads: (profile, immune?, stromal?), (… , commonGenes) and (profile, `bool isAffymetrix`, …) — the last is the platform-explicit form of tidyestimate `estimate_score(df, is_affymetrix)`; `false` leaves `TumorPurity` NaN. All call `LimitationPolicy.Enforce("ONCO-IMMUNE-001")` after the argument check |
| `EstimateTumorPurity` | `ImmuneAnalyzer` | **Canonical** | Opt-in absolute-purity transform `cos(0.6049872018 + 0.0001467884 × score)` with NaN-on-negative domain handling per Yoshihara et al. (2013) + ESTIMATE/tidyestimate reference implementation |
| `DeconvoluteImmuneCells` | `ImmuneAnalyzer` | **Canonical** | NNLS-based immune cell type deconvolution per Lawson & Hanson (1995), Abbas et al. (2009) |
| `DeconvoluteImmuneCellsNuSvr` | `ImmuneAnalyzer` | **Canonical** | CIBERSORT core algorithm (`CoreAlg`) for one profile — global standardisation, LIBSVM ν-SVR (ν sweep), zero-clip, sum-to-1, lowest-RMSE — equal to R `e1071` per Newman et al. (2015), Chang & Lin (2011) |
| `RunCibersort` | `ImmuneAnalyzer` | **Canonical** (new 2026-12-23) | The CIBERSORT pipeline for a matrix of samples: anti-log detection, quantile normalisation, core algorithm, permutation P-value (R random stream), absolute modes — equal to the R script |
| `EstimateInfiltration` (4-argument overload with `commonGenes`) | `ImmuneAnalyzer` | **Canonical** (new 2026-12-23) | ESTIMATE ranking restricted to the supplied common genes (`filterCommonGenes`) |
| `LoadSignatureMatrix` | `ImmuneAnalyzer` | **Canonical** | LM22-format TSV loader (caller-supplied LM22 — not bundled, Stanford licence) per Newman et al. (2015) |
| `LoadBundledAbisSignatureMatrix` | `ImmuneAnalyzer` | **Canonical** | Loads the bundled ABIS-Seq signature matrix (Monaco et al., 2019, CC BY 4.0; 1296 genes × 17 cell types) feeding the existing ν-SVR; out-of-the-box deconvolution |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | All cell fractions ≥ 0 | Yes | Lawson & Hanson (1995): NNLS non-negativity constraint |
| INV-2 | Sum of cell fractions = 1.0 (when any overlap exists) | Yes | Abbas et al. (2009): normalization step |
| INV-3 | Tumor purity is `cos(a + b·EstimateScore)`: in [0, 1] (a cosine is ≤ 1), `NaN` where it is negative (never clamped) and `NaN` with `isAffymetrix = false`; `InfiltrationResult.TumorPurity` equals `EstimateTumorPurity(EstimateScore)` bit for bit | Yes | Yoshihara et al. (2013); ESTIMATE / tidyestimate: `ifelse(purity < 0, NA, purity)`, computed only for Affymetrix |
| INV-4 | ESTIMATE score = Immune score + Stromal score | Yes | Yoshihara et al. (2013): definition |
| INV-5 | OverlappingGenes ≥ 0 and ≤ total signature genes | Yes | Mathematical property |
| INV-6 | `EstimateTumorPurity` is monotone-decreasing in the ESTIMATE score over the valid domain | Yes | Yoshihara et al. (2013): cos is decreasing on [0, π] |
| INV-7 | ν-SVR cell fractions ≥ 0 | Yes | Newman et al. (2015): negative weights clipped to 0 |
| INV-8 | ν-SVR cell fractions sum to 1 (when post-clip mass > 0) | Yes | Newman et al. (2015): normalisation step |
| INV-9 | `BestNu` ∈ {0.25, 0.5, 0.75} | Yes | Chen et al. (2018): CIBERSORT ν sweep |
| INV-10 | ν-SVR deconvolution is deterministic | Yes | LIBSVM `Solver_NU` has no randomness (the permutation null uses the seeded R-compatible stream) |
| INV-11 | ESTIMATE scores do not depend on the enumeration order of the profile or of the gene lists | Yes | Average ranks; ties ordered by ordinal gene symbol |
| INV-12 | The LIBSVM port equals R `e1071` coefficients and ρ; the ν-SVR dual constraints hold (`Σcoef = 0`, `abs(coef) ≤ C`, `Σ abs(coef) ≤ Cνℓ`) | Yes | Chang & Lin (2011); R e1071 reference |
| INV-13 | NNLS result satisfies the KKT conditions and reaches the `scipy.optimize.nnls` residual (relative deviation <= 1e-14, solution <= 5e-14 for unique minimisers) | Yes | Lawson & Hanson (1995); scipy 1.18.1 |
| INV-14 | NNLS is scale-equivariant: A and b multiplied by the same factor (1e-12 … 1e12) give the same x, and `DeconvoluteImmuneCells` the same fractions and correlation (RMSE scales with the units of the profile) | Yes | Algebra: the active-set path depends only on the sign pattern of `Aᵀ(b − Ax)`; the canonical solver stops at `w <= 0`, no absolute tolerance |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Empty expression → zero scores | `EstimateInfiltration({})` | ImmuneScore=0, StromalScore=0, TumorPurity=cos(a) | Mathematical definition |
| M2 | Empty expression → zero deconvolution | `DeconvoluteImmuneCells({})` | All fractions=0, Correlation=0, RMSE=0 | Mathematical definition |
| M3 | No overlapping genes → zero enrichment | Expression has no immune/stromal genes | ImmuneScore=0, StromalScore=0 | Mathematical definition |
| M4 | No overlapping genes → zero deconvolution | Expression genes not in signature | All fractions=0, OverlappingGenes=0 | Mathematical definition |
| M5 | Single cell type → 100% fraction | Expression = pure CD8 T cell signature | T_cells_CD8 = 1.0, others = 0 (exact, unique genes CD8A/CD8B) | Abbas et al. (2009): linear identity |
| M6 | Two cell types equal mix → 50:50 | Expression = average of B naive + CD8 T | B_naive = 0.5, CD8 = 0.5 (exact, unique genes force solution) | Abbas et al. (2009): linearity |
| M9 | Tumor purity in [0, 1] + formula | Any valid infiltration | 0 ≤ TumorPurity ≤ 1 AND purity = cos(a + b × estimateScore) | Yoshihara et al. (2013) |
| M10 | ESTIMATE score = immune + stromal | Any valid infiltration | EstimateScore = ImmuneScore + StromalScore | Yoshihara et al. (2013) |
| M11 | High immune > low immune ordering | High-immune vs low-immune profiles | HighProfile.ImmuneScore > LowProfile.ImmuneScore | ESTIMATE concept (Yoshihara et al., 2013) |
| M12 | Null expression throws ArgumentNullException | `EstimateInfiltration(null)` | ArgumentNullException | Robustness |
| M13 | Null expression throws for deconvolution | `DeconvoluteImmuneCells(null)` | ArgumentNullException | Robustness |
| M14 | ssGSEA exact value against hand-computed reference | Custom genes, rank-based integral | (a) score = (3^(1/4)−1)/(3^(1/4)+1); (b) top hit = 1.5; (c) bottom hit = −1.5 | Barbie et al. (2009), Hänzelmann et al. (2013): rank-based ssGSEA |
| E1 | `EstimateTumorPurity(0)` exact | Yoshihara transform at score 0 | cos(0.6049872018) = 0.8225093766958238 | Yoshihara et al. (2013); hacksig/tidyestimate |
| E2 | `EstimateTumorPurity(1000)` exact | mid-range score | cos(0.7517756018) = 0.7304773970805112 | Yoshihara et al. (2013) |
| E3 | `EstimateTumorPurity(3000)` exact | high score | cos(1.0453524018) = 0.5015970942006772 | Yoshihara et al. (2013) |
| E4 | Out-of-domain → NaN | `EstimateTumorPurity(7000)` (cos arg > π/2 → negative) | `double.NaN` | tidyestimate `estimate_score()`: `ifelse(purity<0, NA, purity)` |
| E5 | Negative-cosine cutoff boundary | score 6000 (defined) vs 6600 (NaN); cutoff at (π/2−a)/b ≈ 6579.6 | 6000 → 0.0849761233112934; 6600 → NaN | tidyestimate reference impl |
| E6 | Monotone decreasing (INV-6) | increasing scores −2000…6000 | purity strictly decreases | Yoshihara et al. (2013): cos decreasing on [0, π] |
| E7 | Closed-form identity | score 2500 | equals `cos(a + b × 2500)` | Yoshihara et al. (2013) |
| E8 | `EstimateInfiltration` at the two ends of the cosine, scores and purity vs R | 7 profiles of N = 4200 … 16000 genes (signature on top / bottom; `estimate_purity_cases.py`) | e.g. N=4200 bottom: score −4044.4365811014927, purity 0.99993603327646230 (≤ 1, no clamp); N=6200 top: 6055.8554869366417, 0.076804076794839485; N=8000 top: 7856.5756913247642 → NaN (old code: 0.0); N=16000 bottom: −15848.080975598506 → NaN | R 4.3.3 `estimate_oracle.R`; tidyestimate `estimate_score()` |
| E9 | One cosine: `TumorPurity` ≡ `EstimateTumorPurity(EstimateScore)` | 3 tied profiles, 3 large-N profiles, empty profile | bit-identical (NaN included) | A1-6b |
| E10 | `isAffymetrix = false` | the 3 tied profiles; empty profile | scores / overlaps identical to `true`; `TumorPurity` NaN; `true` equals the overloads without the argument; null profile → ArgumentNullException | tidyestimate: purity only `if (is_affymetrix)` |
| E11 | Limitation guard on every overload (`LimitationPolicy_Strict_Tests`) | profile only / commonGenes / `isAffymetrix` true / false | Strict → `SeqeronLimitationException(ONCO-IMMUNE-001)`; Moderate, Permissive → result; null profile → ArgumentNullException even under Strict | A1-6a; `EstimateTumorPurity_ThrowsStrict_AllowedModerate` pattern |
| NSVR-M1 | ν-SVR planted-truth recovery | bulk = B·f, f={CD8:0.60, B_naive:0.30, Monocytes:0.10} on default (illustrative) matrix | recovers each planted fraction within 0.025; absent types < 0.025 (R e1071: 0.60001 / 0.29999 / 0.09998, absent ≤ 1.2e-5) | Newman et al. (2015): linear mixture; R e1071 run (Dataset 4) |
| NSVR-M2 | Match the R `e1071` CIBERSORT core on the 3×3 toy | disjoint 3×3 matrix, planted 0.5/0.2/0.3 | R e1071: ν=0.25; fractions [TypeA 0.5908624569000885, TypeB 0.10964913584442743, TypeC 0.299488407255484], correlation 0.9852599454718438, RMSE 0.4898460706624863 (all within 1e-9) | R 4.3.3 e1071 `cibersort_toy_oracle.R` (Dataset 5); the sklearn values of 2026-06-25 (0.508497/…, ν=0.75) were not CIBERSORT's |
| NSVR-M3 | ν-SVR fractions ≥ 0 and Σ = 1 | mixture of 3 cell types | all fractions ≥ 0; Σ = 1 (within 1e-9) | Newman et al. (2015): zero-clip + normalise (INV-7/8) |
| NSVR-M4 | Selected ν ∈ {0.25,0.5,0.75} | any valid mixture | `BestNu` ∈ CibersortNuValues | Chen et al. (2018) (INV-9) |
| NSVR-M5 | Reconstruction correlation near 1 | exact planted mixture | correlation > 0.95 | Newman et al. (2015): m=B·f is linear |
| NSVR-S1 | Determinism | same input twice | identical fractions and BestNu | No randomness (INV-10) |
| NSVR-S2 | No overlapping genes → zeros | genes absent from signature | all fractions=0, OverlappingGenes=0, BestNu=0 | Mathematical definition |
| NSVR-S3 | Null profile → throws | `DeconvoluteImmuneCellsNuSvr(null)` | ArgumentNullException | Robustness |
| NSVR-S4 | LM22-format loader parses TSV | header + gene rows | cell types from header; values parsed (incl. zeros) | Newman et al. (2015): LM22 TSV format |
| NSVR-S5 | Loaded matrix drives deconvolution | load disjoint matrix, deconvolve planted mix | recovered ordering A>B>C; Σ=1 | end-to-end loader→ν-SVR |
| NSVR-C1 | Loader rejects empty input | `LoadSignatureMatrix([])` | FormatException | Format validation |
| NSVR-C2 | Loader rejects header w/o cell types | header = "Gene symbol" only | FormatException | Format validation |
| NSVR-C3 | Loader rejects ragged row | row with wrong column count | FormatException | Format validation |
| NSVR-C4 | Loader rejects non-numeric value | value = "NOT_A_NUMBER" | FormatException | Format validation |
| NSVR-C5 | Loader rejects null lines | `LoadSignatureMatrix(null)` | ArgumentNullException | Robustness |
| ABIS-B1 | Bundled ABIS matrix has published dimensions | `LoadBundledAbisSignatureMatrix()` | 17 cell types, 1296 genes; cell-type names match Table S5 (Monocytes C, NK, T CD8 Memory, …, Plasmablasts) | Monaco et al. (2019), Table S5 (Src 13) |
| ABIS-B2 | Bundled ABIS matrix has exact reference values | `LoadBundledAbisSignatureMatrix()` | S1PR3/Monocytes C = 45.720735005602499; CD8A/T CD8 Memory = 1060.1507652944399; MS4A1/B Naive = 3220.5650656491198; S1PR3/mDCs = 3.9962058331855701 (within 1e-10) | Monaco et al. (2019), Table S5 (Src 13) |
| ABIS-B3 | Planted-truth recovery on bundled ABIS matrix | bulk = ABIS·f, f={NK:0.60, Monocytes C:0.40} | R e1071: NK 0.5999908702350415, Monocytes C 0.39999570045324323 (within 1e-9); the 15 absent types ≤ 1e-5 (R: ≤ 2.9e-6, not exactly 0); NK>Monocytes C; Σ=1; correlation>0.99 | R e1071 run (Dataset 6); Newman et al. (2015) |
| ABIS-B4 | Single-population planted truth | bulk = ABIS·(Monocytes C=1.0) | R e1071: Monocytes C 0.99998744596872158, correlation 0.99999999998257494 (within 1e-9); others ≤ 1e-5 | R e1071 run (Dataset 6) |
| ABIS-B6 | ABIS gene names | `LoadBundledAbisSignatureMatrix()` | `MARCH3` and `MARC2` present; `43161`/`43162` and any all-digit symbol absent | Monaco et al. authors' `sigmatrixRNAseq.txt` (Excel date-serial corruption fixed) |
| NSVR-L1…L6 | Loader hardening (`LoadSignatureMatrix_*` strict-parsing region) | duplicate gene, duplicate / empty cell-type name, empty gene symbol, NaN / ±Infinity value, quoted fields, case-sensitive genes | `FormatException` / quotes removed / genes matched exactly | LM22.txt format; documented behaviour |
| ABIS-B5 | Bundled ABIS matrix is deterministic | two `LoadBundledAbisSignatureMatrix()` calls | identical cell-type count and sampled values | Embedded resource is immutable |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Unequal mixture → exact proportional fractions | 75% CD8 + 25% B naive | CD8 = 0.75, B_naive = 0.25 (exact, unique genes) | Validates linearity |
| S2 | Extra genes ignored in deconvolution | Profile has 100 extra genes + signature genes | Same result as signature-only profile | Robustness |
| S3 | Perfect reconstruction for pure profile | Pure cell type deconvolution | correlation = 1.0, RMSE = 0 | Quality metric |
| S4 | Custom gene sets accepted | User-provided immune/stromal gene lists | Uses custom sets, not defaults | API flexibility |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | 22 cell types all resolved | Full LM22-like signature | All 22 fractions computed | Scalability |
| C2 | Negative expression values handled | Log-transformed data with negatives | No exception, valid scores | Robustness |
| C3 | Default signature matrix has 22 types | Check DefaultSignatureMatrix.Count | Count = 22 | Completeness |

---

### 4.4 Reference-verification tests (B26 review, 2026-12-23)

Expected values are copied from R / scipy outputs (oracle scripts under `tools/review/oracles/B26/`); none is computed by the code under test.

| ID | Test (file) | Reference | Tolerance |
|----|-------------|-----------|-----------|
| REF-CIB-1 | `RunCibersort_SmallCase_MatchesRCibersort` — 8 configurations (QN on/off, permutations 50/100/200 with `set.seed`, `sig.score`, `no.sumto1`, log input, linear input without anti-log, anti-log off) on a 60-gene × 6-type case (`ImmuneAnalyzer_CibersortReference_Tests`) | CIBERSORT R script re-expressed with real `e1071` + `preprocessCore` | fractions 1e-10, P-values 1e-12, ν exact |
| REF-CIB-2 | `DeconvoluteImmuneCellsNuSvr_PlantedCase_MatchesRE1071` — 11 planted cases (toy, default, loaded, ABIS NK/Monocytes, pure Monocytes; ν lists) | R `e1071` | 1e-9 |
| REF-SVM-1 | `LibSvmNuSvr_Fit_MatchesE1071` — 14×3 problem, 5 (ν, shrinking) configurations; dual-constraint, tiny-cache and invalid-argument tests | R `e1071` coefficients, ρ | 1e-12 |
| REF-RNG-1 | `RDefaultRandom_*` (canonical `Infrastructure/RDefaultRandom`) — seven (seed, n, k), stream continuity, oversize | R `set.seed(s); sample(n, k)` | exact |
| REF-QN-1 | `QuantileNormalize_*` — no ties, ties at several ranks, three-way tie, distribution property | `preprocessCore::normalize.quantiles` | 1e-12 |
| REF-CIB-3 | `RunCibersort_*` validation and degenerate inputs; strict/moderate LimitationPolicy | contract | exact |
| REF-EST-1 | `EstimateInfiltration_DefaultGeneLists_MatchesRSsGsea`, `_ExplicitCurrentSymbolLists_`, `_CommonGenesOverload_` — three tied-integer 982-gene profiles (`ImmuneAnalyzer_EstimateReference_Tests`) | base-R re-expression of ESTIMATE `estimateScore()` | 1e-9 |
| REF-EST-2 | Hand-computed tie case; alias table = six renames; original vs current symbol; NaN = not measured; ±Infinity ordinary; default lists 141+141 distinct and disjoint; enumeration-order independence; `DefaultSignatureGeneLists_AreThePublishedSupplementaryData1Lists_InPublishedOrder` (first/last genes and the six renamed symbols at their published positions; full equality by `estimate_signature_check.py`) | derivation (A=B=2, C=1, D=0 ⇒ immune `2p−2`, stromal `3p−1.5`, `p = 3.5^¼/(3.5^¼+1)`) | 1e-12 |
| REF-NNLS-1 | `SolveNnls_*` — eight scipy systems (signed, noisy, rank-deficient, wide, negative rhs, near-collinear, consistent 15 × 8, harsh collinear 25 × 4) plus 280 random (7 kinds), 60 harsh near-collinear and 12 ABIS-sized (1296 × 17) systems: relative residual, solution (fitted values for non-unique minimisers), KKT, x >= 0, each also scaled together by 1e-12 and 1e12; rejection of a dependent candidate; inner-iteration limit (throws `InvalidOperationException`; `<= 0` selects 3n); argument validation; `DeconvoluteImmuneCells_*` on the noisy / consistent / near-collinear systems, three single-gene cell types (hand-derived), the bundled ABIS matrix at scales 1, 1e-12, 1e12; row-order independence (`ImmuneAnalyzer_NnlsReference_Tests`) | `scipy.optimize.nnls` 1.18.1 | residual 1e-14, solution 5e-14 (2e-9 for the random ill-conditioned kind), KKT 3e-14 (about 10 x the worst observed, WP2 section of the Evidence) |
| REF-KER-1 | `Standardize_*`, `StandardizeMatrix_*` (`ImmuneAnalyzer_NumericKernels_Tests`) | R `scale()`, `mean`, `sd` | 1e-12 |
| REF-DEDUP-1 | `ComputePearsonCorrelation_IsTheCanonicalStatisticsHelperCorrelation_WithZeroForUndefined` | `StatisticsHelper.PearsonCorrelation` | exact |

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No existing tests found for `ImmuneAnalyzer` anywhere in the codebase.
- No file named `*Immune*Tests*` exists.
- The `Seqeron.Genomics.Oncology` project did not exist prior to this Test Unit processing.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M6 (MUST) | ✅ Covered | M5: exact CD8=1.0 (unique genes proof); M6: exact 0.5:0.5 (unique genes proof) |
| M7 | 🔁 Merged | Subsumed by INV-1/2 parametric (Monocytes case) |
| M8 | 🔁 Merged | Subsumed by INV-1/2 parametric (NK_cells_activated case) |
| M9–M13 (MUST) | ✅ Covered | M9: strengthened with purity formula verification |
| M14 (MUST) | ✅ Covered | NEW: ssGSEA rank-based exact reference (3 sub-tests) |
| S1 | ✅ Covered | Strengthened: exact 0.75:0.25 (unique genes proof) |
| S2–S4 (SHOULD) | ✅ Covered | S3: strengthened to correlation=1.0, RMSE=0 |
| C1–C3 (COULD) | ✅ Covered | C2 has 2 sub-tests (EstimateInfiltration + DeconvoluteImmuneCells) |
| INV-1, INV-2 | ✅ Covered | 6 parameterized cases (includes former M7/M8 cell types) |
| INV-3, INV-4 | ✅ Covered | 4 parameterized cases; strengthened with purity formula check |
| INV-5 | ✅ Covered | Range check on overlapping genes |
| INV-6 | 🔁 Merged | Subsumed by M1 + M2 (empty profile tests) |
| NSVR-M1–M5 (MUST) | ❌ Missing | NEW this session: ν-SVR planted-truth, R `e1071` (LIBSVM) reference (first written against scikit-learn, replaced 2026-12-23), INV-7/8/9, reconstruction |
| NSVR-S1–S5 (SHOULD) | ❌ Missing | NEW: determinism, no-overlap, null, loader parse, loader→deconvolution |
| NSVR-C1–C5 (loader validation) | ❌ Missing | NEW: empty / no-cell-types / ragged / non-numeric / null |
| INV-7, INV-8, INV-9, INV-10 | ❌ Missing | NEW: covered by NSVR-M3 (≥0, Σ=1), NSVR-M4 (ν set), NSVR-S1 (determinism) |
| ABIS-B1–B5 (MUST) | ❌ Missing | NEW this session: bundled ABIS dimensions, exact values, planted-truth (multi + single population), determinism |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Genomics.Tests/ImmuneAnalyzer_ImmuneInfiltration_Tests.cs` — all tests for ONCO-IMMUNE-001
- **Remove:** Nothing (no existing tests to remove)

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `ImmuneAnalyzer_ImmuneInfiltration_Tests.cs` | Canonical | 55 |

### 5.5 Phase 7–8 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1 | ❌ Missing | Created | ✅ Done |
| 2 | M2 | ❌ Missing | Created | ✅ Done |
| 3 | M3 | ❌ Missing | Created | ✅ Done |
| 4 | M4 | ❌ Missing | Created | ✅ Done |
| 5 | M5 | ⚠ Weak | Strengthened: exact CD8=1.0 (unique genes CD8A/CD8B proof) | ✅ Done |
| 6 | M6 | ⚠ Weak | Strengthened: exact B=0.5, CD8=0.5 (unique genes proof) | ✅ Done |
| 7 | M7 | 🔁 Duplicate | Removed: subsumed by INV-1/2 parametric (Monocytes case) | 🗑 Removed |
| 8 | M8 | 🔁 Duplicate | Removed: subsumed by INV-1/2 parametric (NK_activated case) | 🗑 Removed |
| 9 | M9 | ⚠ Weak | Strengthened: added purity = cos(a + b × estimateScore) formula check | ✅ Done |
| 10 | M10 | ✅ Covered | No change (exact identity check) | ✅ Done |
| 11 | M11 | ✅ Covered | No change (ordering test) | ✅ Done |
| 12 | M12 | ✅ Covered | No change (exception test) | ✅ Done |
| 13 | M13 | ✅ Covered | No change (exception test) | ✅ Done |
| 14 | M14 | ❌ Missing | NEW: 3 sub-tests verifying ssGSEA rank-based integral values | ✅ Done |
| 15 | S1 | ⚠ Weak | Strengthened: exact CD8=0.75, B=0.25 (unique genes proof) | ✅ Done |
| 16 | S2 | ✅ Covered | No change (exact comparison) | ✅ Done |
| 17 | S3 | ⚠ Weak | Strengthened: correlation=1.0, RMSE=0 (unique genes proof) | ✅ Done |
| 18 | S4 | ✅ Covered | No change (API contract test) | ✅ Done |
| 19 | C1 | ✅ Covered | No change | ✅ Done |
| 20 | C2 | ✅ Covered | No change (C2 + C2b) | ✅ Done |
| 21 | C3 | ✅ Covered | No change | ✅ Done |
| 22 | INV-1/2 | ✅ Covered | No change (6 parameterized, now also covers former M7/M8) | ✅ Done |
| 23 | INV-3/4 | ⚠ Weak | Strengthened: added purity formula verification | ✅ Done |
| 24 | INV-5 | ✅ Covered | No change | ✅ Done |
| 25 | (legacy INV-6 dup) | 🔁 Duplicate | Removed: subsumed by M1 + M2 | 🗑 Removed |
| 26 | E1 | ❌ Missing | NEW: exact `EstimateTumorPurity(0)` = 0.8225093766958238 | ✅ Done |
| 27 | E2 | ❌ Missing | NEW: exact `EstimateTumorPurity(1000)` = 0.7304773970805112 | ✅ Done |
| 28 | E3 | ❌ Missing | NEW: exact `EstimateTumorPurity(3000)` = 0.5015970942006772 | ✅ Done |
| 29 | E4 | ❌ Missing | NEW: out-of-domain (negative cosine) → NaN | ✅ Done |
| 30 | E5 | ❌ Missing | NEW: negative-cosine cutoff boundary (6000 defined, 6600 NaN) | ✅ Done |
| 31 | E6 | ❌ Missing | NEW: monotone-decreasing purity (INV-6) | ✅ Done |
| 32 | E7 | ❌ Missing | NEW: closed-form cosine identity at score 2500 | ✅ Done |
| 33 | NSVR-M1 | ❌ Missing | NEW: planted-truth recovery on 5-marker matrix (within 0.025) | ✅ Done |
| 34 | NSVR-M2 | ❌ Missing | NEW: R `e1071` (LIBSVM) `nu-regression` cross-check on the CIBERSORT-standardised toy, BestNu=0.25 (first written against scikit-learn `NuSVR`, BestNu=0.75; superseded 2026-12-23, see 5.7) | ✅ Done |
| 35 | NSVR-M3 | ❌ Missing | NEW: fractions ≥ 0 and Σ=1 (INV-7/8) | ✅ Done |
| 36 | NSVR-M4 | ❌ Missing | NEW: BestNu ∈ {0.25,0.5,0.75} (INV-9) | ✅ Done |
| 37 | NSVR-M5 | ❌ Missing | NEW: reconstruction correlation > 0.95 | ✅ Done |
| 38 | NSVR-S1 | ❌ Missing | NEW: determinism (INV-10) | ✅ Done |
| 39 | NSVR-S2 | ❌ Missing | NEW: no-overlap → zeros, BestNu=0 | ✅ Done |
| 40 | NSVR-S3 | ❌ Missing | NEW: null profile → ArgumentNullException | ✅ Done |
| 41 | NSVR-S4 | ❌ Missing | NEW: LM22-format TSV parses correctly | ✅ Done |
| 42 | NSVR-S5 | ❌ Missing | NEW: loaded matrix drives deconvolution end-to-end | ✅ Done |
| 43 | NSVR-C1 | ❌ Missing | NEW: empty input → FormatException | ✅ Done |
| 44 | NSVR-C2 | ❌ Missing | NEW: header without cell types → FormatException | ✅ Done |
| 45 | NSVR-C3 | ❌ Missing | NEW: ragged row → FormatException | ✅ Done |
| 46 | NSVR-C4 | ❌ Missing | NEW: non-numeric value → FormatException | ✅ Done |
| 47 | NSVR-C5 | ❌ Missing | NEW: null lines → ArgumentNullException | ✅ Done |
| 48 | ABIS-B1 | ❌ Missing | NEW: bundled ABIS dimensions (1296×17) + cell-type names | ✅ Done |
| 49 | ABIS-B2 | ❌ Missing | NEW: bundled ABIS exact reference values (within 1e-10) | ✅ Done |
| 50 | ABIS-B3 | ❌ Missing | NEW: ABIS planted-truth (NK/Monocytes within 0.06; absent=0; corr>0.99) | ✅ Done |
| 51 | ABIS-B4 | ❌ Missing | NEW: ABIS single-population planted truth recovers exactly (corr=1) | ✅ Done |
| 52 | ABIS-B5 | ❌ Missing | NEW: bundled ABIS matrix is deterministic across loads | ✅ Done |

**Implementation fix (prior session):** ssGSEA `ComputeSsGseaScore` changed from expression-value weighting (`|expr|^τ`) to rank-based weighting (`rank^τ`, rank = N−i) per Barbie et al. (2009) / GSVA package (Hänzelmann et al. 2013). Previous weighting produced scores on wrong scale for ESTIMATE purity coefficients.

**Implementation addition (prior session):** added opt-in public `EstimateTumorPurity(double)` applying the Yoshihara (2013) `cos(a + b·score)` transform with NaN-on-negative-cosine domain handling (mirrors ESTIMATE/tidyestimate `ifelse(purity<0, NA, purity)`). Default 5-marker/ssGSEA `EstimateInfiltration` path unchanged.

**Implementation addition (2026-06-25):** added opt-in public `DeconvoluteImmuneCellsNuSvr(...)` — CIBERSORT-style linear-kernel ν-SVR deconvolution (ν ∈ {0.25,0.5,0.75} sweep, lowest-RMSE selection, z-score standardisation, zero-clip + sum-to-1) per Schölkopf et al. (2000) / Newman et al. (2015), plus `LoadSignatureMatrix(...)` (LM22-format TSV loader). The ν-SVR dual is solved by SMO-style coordinate ascent; verified by planted-truth recovery and a scikit-learn/libsvm `NuSVR` cross-check (agreement < 2e-3; **superseded 2026-12-23**: the SMO and the scikit-learn cross-check are gone, the reference is R `e1071`, see 5.7). The LM22 matrix itself is **not** bundled (Stanford no-redistribution licence) — caller-supplied via the loader. Default `EstimateInfiltration`, `EstimateTumorPurity`, and `DeconvoluteImmuneCells` (NNLS) paths unchanged.

**Implementation addition (2026-06-25):** bundled the ABIS-Seq immune signature matrix (Monaco et al., 2019, *Cell Reports*, CC BY 4.0; 1296 genes × 17 immune cell types) as an embedded resource `Resources/ABIS_sigmatrixRNAseq.tsv` with a provenance/licence header, exposed via `LoadBundledAbisSignatureMatrix()` feeding the existing ν-SVR. Matrix taken from the CC BY 4.0 paper supplementary (Table S5, sheet "ABIS-Seq", PMC6367568 `mmc6.xlsx`), NOT from the licence-less GitHub repo. Verified by exact-value checks and planted-truth recovery (`m = ABIS·f`). Default `EstimateInfiltration`, `EstimateTumorPurity`, `DeconvoluteImmuneCells`, and `DeconvoluteImmuneCellsNuSvr` (null-default) paths unchanged — additive only. Residual: the CIBERSORT-**LM22**-specific matrix remains caller-supplied (Stanford no-redistribution); no exact-CIBERSORT parity claim.

**Total items:** 52
**✅ Done:** 49 | **🗑 Removed:** 3 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| M1–M6 (MUST) | ✅ Covered | 6 tests; M5/M6 strengthened with exact values (unique genes proof) |
| M7, M8 | 🗑 Removed | Subsumed by INV-1/2 parametric (same cell types, same invariants) |
| M9–M13 (MUST) | ✅ Covered | 5 tests; M9 strengthened with purity formula verification |
| M14 (MUST) | ✅ Covered | NEW: 3 sub-tests — rank-based ssGSEA exact references |
| S1–S4 (SHOULD) | ✅ Covered | 4 tests; S1 strengthened (exact 0.75:0.25), S3 strengthened (corr=1.0, RMSE=0) |
| C1–C3 (COULD) | ✅ Covered | 4 tests (C2 has 2 sub-tests), all passing |
| INV-1, INV-2 | ✅ Covered | 6 parameterized cases (also covers former M7/M8 scope) |
| INV-3, INV-4 | ✅ Covered | 4 parameterized cases; strengthened with formula verification |
| INV-5 | ✅ Covered | 1 test |
| INV-6 (monotone purity) | ✅ Covered | E6 |
| E1–E7 (`EstimateTumorPurity`) | ✅ Covered | NEW: 7 tests — exact cosine values, NaN domain handling, boundary, monotonicity, closed-form identity |
| E8–E10 (`EstimateInfiltration` purity, A1-6b/c) | ✅ Covered | `ImmuneAnalyzer_EstimateReference_Tests`: 7 R cases of the cosine's ends, `TumorPurity` ≡ `EstimateTumorPurity` (bit-identical), reference scores through `EstimateTumorPurity`, `isAffymetrix` false / true, empty and null profile |
| E11 (guard, A1-6a) | ✅ Covered | `LimitationPolicy_Strict_Tests.EstimateInfiltration_ThrowsStrict_AllowedModerate` (4 overloads) + `EstimateInfiltration_NullProfile_ThrowsArgumentNull_BeforeTheGuard` |
| NSVR-M1–M5 (MUST) | ✅ Covered | 5 tests; M2 = R `e1071` (LIBSVM) reference (decisive; replaced the scikit-learn/libsvm reference on 2026-12-23), M1 = planted-truth recovery |
| NSVR-S1–S5 (SHOULD) | ✅ Covered | 5 tests; determinism, no-overlap, null, loader parse, loader→deconvolution |
| NSVR-C1–C5 (loader validation) | ✅ Covered | 5 tests; empty / no-cell-types / ragged / non-numeric / null |
| INV-7, INV-8, INV-9, INV-10 | ✅ Covered | via NSVR-M3 (≥0, Σ=1), NSVR-M4 (ν set), NSVR-S1 (determinism) |
| ABIS-B1–B5 (MUST) | ✅ Covered | 5 tests; B1 dimensions, B2 exact values, B3 multi-population planted truth, B4 single-population exact, B5 determinism |

**Total test methods:** 60 (prior 55 + 5 for the bundled ABIS matrix `LoadBundledAbisSignatureMatrix`)

---

### 5.7 B26 full-review audit (2026-12-23)

| Area | Finding | Resolution |
|------|---------|------------|
| NSVR-M2, `NuParameterChangesSolution`, ABIS-B3/B4, metamorphic recovery (`OncologyMetamorphicTests`) | Expected values came from scikit-learn with per-column standardisation (not CIBERSORT); "absent types exactly 0" is not what the real algorithm returns | Re-sourced from R `e1071` (values above); tolerance of the metamorphic recovery 0.06 → 0.10 (R gives 0.5909/0.1096/0.2995 for planted 0.5/0.2/0.3) with ordering assertions |
| `StandardizeColumns`, population z-score tests (`NumericKernels`) | Locked a pipeline CIBERSORT does not use | Replaced by R-sourced `Standardize` (sample sd) and `StandardizeMatrix` (global) tests |
| ESTIMATE ssGSEA | No test with tied values; position ranks (not average ranks) gave scores 7–20 % off R | Three tied profiles vs the base-R oracle; hand-computed tie case; fix in `ImmuneAnalyzer` |
| NNLS | Only exact-identity cases; no external reference | Eight scipy systems (six small, one random, one harsh near-collinear) + 280 random, 60 harsh and 12 ABIS-sized systems, all in the test suite (embedded gz data / LCG rebuild), at three scales |
| Fuzz tests (`OncologyNuSvrFuzzTests`, `OncologyImmuneFuzzTests`) | Comments claimed per-column standardisation / `SolveNuSvrLinear` | Comments updated; NaN-expression fuzz tests keep their contract (NaN = not measured) |
| New public API | `RunCibersort`, `EstimateInfiltration(…, commonGenes)`, `SignatureGeneSymbolAliases` had no tests | Covered by REF-CIB-*, REF-EST-* |

**Test counts (attribute count, `[Test]`/`[TestCase]`/`[TestCaseSource]`):** `ImmuneAnalyzer_ImmuneInfiltration_Tests` 65 → 74; `ImmuneAnalyzer_NumericKernels_Tests` 11 → 14; new `ImmuneAnalyzer_CibersortReference_Tests` 42, `ImmuneAnalyzer_EstimateReference_Tests` 13, `ImmuneAnalyzer_NnlsReference_Tests` 13 (TestCaseSource cases expand further at run time).

**Test counts after WP2 (2026-12-23, attribute count):** `ImmuneAnalyzer_NnlsReference_Tests` 13 → 50 (57 cases at run time; 27 before); `ImmuneAnalyzer_NumericKernels_Tests` 14 → 11 (the three `SolveLinearSystem` tests are deleted with the method).

### 5.8 Audit round 1, WP3 (2026-12-23) — A1-6, A1-11

| Area | Finding | Resolution |
|------|---------|------------|
| `EstimateInfiltration` guard (A1-6a) | No `LimitationPolicy.Enforce("ONCO-IMMUNE-001")`, unlike every other member of the unit | Guard added (after argument validation) to the core overload; E11 in `LimitationPolicy_Strict_Tests` |
| Two purity cosines (A1-6b) | `InfiltrationResult.TumorPurity` clamped to [0, 1] (0.0 where the cosine is negative), `EstimateTumorPurity` returned NaN | One implementation: the field is `EstimateTumorPurity(EstimateScore)`; E8, E9 (R numbers at N = 4200 … 16000); tests that used `Math.Clamp` as oracle (`ImmuneAnalyzer_ImmuneInfiltration_Tests` M9 / INV-3, `OncologyProperties`, `OncologyImmuneFuzzTests`) now use the sourced rule (NaN below 0, no clamp) |
| Doc claims (A1-6c) | "cohort-/rank-normalised", "relative value" | Corrected in the XML docs, the algorithm doc, the Evidence, `LimitationPolicy` / `LIMITATIONS.md` text; new `isAffymetrix` overload (E10) |
| Stale scikit-learn rows (A1-11) | 3 rows named scikit-learn although R `e1071` is the reference | Renamed (this file), Evidence Assumption 2 marked superseded |

## 6. Assumption Register

**Total assumptions:** 0

_No assumptions. All algorithms and data structures are precisely documented with external source references._
_Default immune and stromal gene sets are the complete 141+141 ESTIMATE signatures from Yoshihara et al. (2013),_
_extracted from the official ESTIMATE R package v1.0.11 (inst/extdata/SI\_geneset.gmt)._
_Deconvolution offers two engines: the NNLS/LLSR baseline per Lawson & Hanson (1995) / Abbas et al. (2009), and the opt-in CIBERSORT ν-SVR per Schölkopf et al. (2000) / Newman et al. (2015)._
_Signature matrices and gene sets are configurable via API parameters._

---

## 7. Open Questions / Decisions

1. **LM22 not bundled (DECISION, resolved).** The CIBERSORT LM22 signature matrix is distributed by Stanford under a non-commercial licence that forbids redistribution ("RECIPIENT shall not distribute the Program …") and is gated behind registration. Decision: do NOT embed LM22; implement the algorithm + an LM22-format loader (`LoadSignatureMatrix`) and require the caller to supply `LM22.txt` under their own CIBERSORT licence. `DefaultSignatureMatrix` is an illustrative toy (22 LM22 cell-type names × 5 hand-assigned markers), not LM22.
2. **CIBERSORT parity (resolved 2026-12-23).** The previous residual ("no parity with the CIBERSORT tool; verified by planted truth and scikit-learn") is closed for the algorithm: the core algorithm and the pipeline equal R `e1071` / `preprocessCore` / `set.seed`+`sample` to the solver tolerance on synthetic, ABIS and real PBMC data (worst fraction difference 5.6e-17 on real data; `docs/Evidence/IMMUNE-NUSVR-001-Evidence.md`). What cannot be verified here is a run with LM22 itself (not obtainable under its licence); the algorithm does not depend on the matrix.
3. **Permissive signature matrix bundled (DECISION, 2026-06-25).** The ABIS-Seq matrix (Monaco et al., 2019, *Cell Reports*) is published under CC BY 4.0 and bundled (Table S5); two gene names corrupted to Excel date serials were restored from the authors' own file (2026-12-23).
4. **ESTIMATE common-gene list (DECISION, 2026-12-23).** The 10,412 common genes are GPL data of the ESTIMATE package and are not embedded; `EstimateInfiltration(..., commonGenes)` accepts them. Without the list, N is the number of genes of the profile and the scores are profile-specific (the score is a sum over N positions; both reference packages rank each sample on its own, nothing is cohort-normalised). The purity cosine was fitted on Affymetrix scores only and the packages compute it only for Affymetrix data, hence the `isAffymetrix` overload (2026-12-23, A1-6c); the older overloads keep returning the cosine.
5. **NNLS (RESOLVED 2026-12-23, audit round 1 WP2 / A1-5).** `ImmuneAnalyzer.SolveNnls` is now a thin shape-validating wrapper over the canonical Householder-QR Lawson–Hanson solver `OncologyAnalyzer.SolveNonNegativeLeastSquares`; the Cholesky / normal-equations loop with absolute tolerances (1e-15), the passive-set refinement and the Gaussian-elimination helper `SolveLinearSystem` (and its 3 tests) are deleted. Defects of the former solver, reproduced by the new tests on a verbatim copy: (a) not scale-free — the dual `w = Aᵀb` scales with the square of the unit, so data of about 1e-9 gave `w < 1e-15`, x = 0 and every fraction 0 (237 of 280 random, 60 of 60 harsh and 12 of 12 ABIS systems deviated by up to 100 % at scale 1e-12); (b) normal equations squared the condition number (9 of 60 harsh systems at scale 1: relative residual up to 2.1e-9 above scipy's and another support; random ill-conditioned kind 4.5e-6 in x). CONTRACT CHANGE: reaching `maxIterations` (inner iterations; `<= 0` selects the reference default 3 × cell types) throws `InvalidOperationException` instead of returning the partial result silently (tests `*_IterationLimit*`). Below the superseded text of 2026-12-23 (B26 review): Two changes, both against `scipy.optimize.nnls` / `nnls.c`: (a) a candidate whose coefficient in the enlarged passive-set fit is not positive is rejected (`w = 0`, Lawson–Hanson step 6) instead of being re-selected until `maxIterations`; (b) the normal-equations solve is followed by guarded iterative refinement (kept only if the residual norm decreases). Result: 280 random systems 2.2e-13 → 3.6e-15, ABIS-sized 1.4e-13 → 5.7e-14, harsh near-collinear set 8 → 6 of 60 worse than scipy. Remaining limit: on near-collinear signature columns (agreeing to ~1e-7) the normal equations cannot resolve a column that scipy's QR accepts, residual up to 7.6e-8 above scipy's (1.6e-5 relative); irrelevant for real signature matrices (ABIS: cond(A) = 214). (The 2026-12-21 B13 decision to keep `SolveLinearSystem` covered only a Cholesky replacement; nothing calls it any more, so it is removed.)
