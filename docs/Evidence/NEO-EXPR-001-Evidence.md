# Evidence Artifact: NEO-EXPR-001

**Test Unit ID:** NEO-EXPR-001
**Algorithm:** Expression filtering and weighting of neoantigen candidates: gene/transcript TPM, variant RNA allele support (RNA VAF, RNA depth), allele expression, tumour-purity-based clonality, expression tiering and expression ranking, median/lowest top-score scheme (pVACtools 7.1.1). Gap-analysis item 54.
**Date Collected:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

Phase U1/U2 of batch B31 (sources and oracle data; no production code). Oracle: pVACtools 7.1.1 itself (`tools/review/oracles/B31/neo_expr_oracle.py`), corpus `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Pvactools/neo_expr_pvactools_7_1_1.jsonl.gz` (2146 rows, 20 KB).

---

## Online Sources

### 1. pVACtools 7.1.1 source (reference implementation, run as oracle)

**URL:** https://pypi.org/project/pvactools/7.1.1/ (wheel `pvactools-7.1.1-py3-none-any.whl`, `pip download pvactools --no-deps`); shipped test data `https://raw.githubusercontent.com/griffithlab/pVACtools/v7.1.1/tests/test_data/...`; licence file `LICENSE` (BSD 3-Clause Clear, (c) 2018-2020 Washington University in St. Louis) - redistribution of small extracts permitted with notice.
**Retrieved by:** U1 subagent, `pip download` + `curl` (User-Agent `Seqeron-review/1.0`), wheel unzipped and read; modules imported and executed in a private venv.
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation; the version of the tool that defines the behaviour). Exact version: **pvactools 7.1.1**.

**Key Extracted Points (all verbatim from the files opened):**

1. **Coverage filter** (`pvactools/tools/pvacseq/coverage_filter.py`, `main`): description "Filter variants processed by IEDB by coverage, vaf, and gene expression"; defaults `--normal-cov 5`, `--tdna-cov 10`, `--trna-cov 10`, `--normal-vaf 0.02`, `--tdna-vaf 0.25`, `--trna-vaf 0.25`, `--expn-val 1.0`. Criteria list built in code: `Normal Depth >= normal_cov`, `Normal VAF <= normal_vaf`, `Tumor DNA Depth >= tdna_cov`, `Tumor DNA VAF >= tdna_vaf`, `Tumor RNA Depth >= trna_cov`, `Tumor RNA VAF >= trna_vaf`, `Gene Expression >= expn_val`, `Transcript Expression >= expn_val`. The help text says "above this cutoff" / "BELOW this cutoff" but the operators are inclusive (`>=`, `<=`): **code and docs disagree at equality; the code (and the shipped expected output) is the reference**. Verified by the oracle: a row with every value exactly on its cutoff is kept.
2. **Filter semantics** (`pvactools/lib/filter.py`, class `Filter`): a row is dropped if ANY criterion is violated (`filter_strategy="AND"` -> `any(process_criterion)`); a criterion is evaluated only when the cell is not the string `NA` (NA never filters), the string `inf` is replaced by `sys.maxsize` before the comparison.
3. **Allele expression** (`pvactools/lib/aggregate_all_epitopes.py`, `calculate_allele_expr`): `NA` if `Gene Expression` or `Tumor RNA VAF` is `NA`, else `round(float(Gene Expression) * float(Tumor RNA VAF), 3)` (Python `round`, 3 decimals). Docs: "Allele Expr: RNA Expr * RNA VAF"; "RNA Expr: Gene expression value for the annotated gene containing the variant."
4. **Allele-expression cutoff** (`aggregate_all_epitopes.py` and `update_tiers.py` `__init__`): `allele_expr_threshold = trna_vaf * expn_val * 10` (defaults 0.25 x 1.0 x 10 = 2.5). Help text of `--trna-vaf`: "This parameter is also used in combination with the --expn-val cutoff for tiering candidates ... This allele expression cutoff is calculated as --trna-vaf * --expn-val * 10."
5. **Clonal VAF** (`aggregate_all_epitopes.py`, `calculate_clonal_vaf`): with `--tumor-purity` p: `vaf_clonal = p * 0.5`; without purity: take the unique `Tumor DNA VAF` values, keep those `< 0.6` ("assumption is that these are CN-neutral"), `vaf_clonal` = the largest, capped at 0.5; if none is below 0.6, `vaf_clonal = 0.6`. Variants with DNA VAF `< vaf_clonal / 2` are subclonal. Help text of `--tumor-purity`: "Value between 0 and 1 indicating the fraction of tumor cells in the tumor sample. Information is used ... for a simple estimation of whether variants are subclonal or clonal based on VAF. If not provided, purity is estimated directly from the VAFs." Quirk found by running it: with purity given the method returns `None` and only sets `self.vaf_clonal`; the value is correct either way (oracle reads the attribute).
6. **Expression tiers** (`pvactools/lib/update_tiers.py`, `PvacseqUpdateTiers.get_tier`), expression part only:
   `allele_expr_pass = not (Allele Expr != NA and Allele Expr <= allele_expr_threshold)` (strict: equality FAILS);
   `vaf_clonal_pass = not (DNA VAF != NA and DNA VAF < vaf_clonal/2)` (equality passes);
   `lowexpr = RNA VAF, RNA Expr, RNA Depth and Allele Expr all != NA and (Allele Expr > 0 or (RNA Expr == 0 and RNA Depth > trna_cov and RNA VAF > trna_vaf))`;
   when every non-expression criterion passes the tier is, in this order: `Pass` (allele_expr_pass and vaf_clonal_pass); `Subclonal` (allele_expr_pass and not vaf_clonal_pass); `LowExpr` (lowexpr and vaf_clonal_pass); `NoExpr` (`RNA Expr == 0` or `RNA VAF == 0`, NA ignored, and not lowexpr); else `Poor`. (The other tiers PoorBinder, PoorImmunogenicity, PoorPresentation, RefMatch, PoorTranscript, Anchor, ProbPos belong to NEO-RANK-001 and other units.)
7. **Expression sort** (`pvactools/lib/sort.py`, `pvacseq_sort`, `file_type='aggregated'`): tier order `["Pass","PoorBinder","PoorImmunogenicity","PoorPresentation","RefMatch","PoorTranscript","LowExpr","Anchor","Subclonal","ProbPos","Poor","NoExpr"]`; `rank_expr = rank(Allele Expr, ascending=False, method='dense', na_option='bottom')` (largest expression = rank 1; all NA share the rank after the last value); for each `-m2` metric (default `ic50`, `combined_percentile`) `rank_metric = rank(column, ascending=True, method='dense', na_option='bottom')`; `rank = rank_expr + sum(rank_metric)`; rows sorted ascending by `[rank_tier, rank, rank_<first m2 metric>, Gene, AA Change]`. (For `file_type='full'` the expression column is `Gene Expression` and keys are `rank, rank_<m2[0]>, Gene Name, Mutation`.)
8. **Median / lowest scheme** (`run_argument_parser.py` `-m/--top-score-metric`, choices `lowest` / `median`, default `median`; `output_parser.py` line 816 `median([score['ic50'] for score in mt_values.values()])`; `aggregate_all_epitopes.py` lines 410-415: `median` -> columns "Median MT ...", `lowest` -> "Best MT ..."): the per-peptide binding score used for filtering and ranking is the median (Python `statistics.median`: mean of the two middle values for an even count) or the lowest (best) of the scores of all chosen prediction algorithms. Help: "lowest: Use the best MT Score ... (i.e. the lowest MT ic50 binding score ... of all chosen prediction methods). median: Use the median MT Score ...".
9. **Gene/transcript expression inputs** (`pvactools/lib/input_file_converter.py`): `Gene Expression` and `Transcript Expression` are read from the VCF genotype tags `GX` / `TX` (format `id|value`, added by VAtools from Kallisto/StringTie); the unit of the cutoff is whatever the quantifier reports (docs/paper: TPM or FPKM). pVACtools does not itself define TPM.
10. **Shipped test data with truth** (v7.1.1): `tests/test_data/coverage_filter/Test.combined.parsed.tsv` -> `Test.filtered.coverage.tsv` (reproduced byte-for-byte by the oracle script as a self-check); `tests/test_data/update_tiers/HCC1395.all_epitopes.aggregated.tsv` (316 real tumour candidates with RNA Expr, RNA VAF, Allele Expr, RNA Depth, DNA VAF, Tier).

### 2. pVACseq documentation (readthedocs)

**URL:** https://pvactools.readthedocs.io/en/latest/pvacseq/output_files.html ; https://pvactools.readthedocs.io/en/latest/pvacseq/filter_commands.html
**Retrieved by:** U1 subagent, WebFetch (page converted by a fast model: quotes below are the fetch tool's quotations, cross-checked against the source help texts of item 1; `running_pvacseq.html` and `pipeline.html` returned 404 and were not used).
**Accessed:** 2026-12-23
**Authority rank:** 2 (official documentation of the tool)

**Key Extracted Points:**

1. "Allele Expr: RNA Expr * RNA VAF"; "RNA VAF: Tumor RNA variant allele frequency (VAF) at this position."; "DNA VAF: Tumor DNA variant allele frequency (VAF) at this position."
2. Tiers: "NoExpr: Best Peptide is not expressed (RNA Expr == 0 or RNA VAF == 0)"; "Subclonal: Best Peptide fails the clonal criteria but passes the scores, reference match, expression, transcript, problematic position, and anchor criteria."; "LowExpr: Best Peptide meets the low expression criteria and passes the scores, reference match, transcript, clonal, problematic position, and anchor criteria."; "Poor: Best Peptide doesn't fit in any of the above tiers, usually if it fails two or more criteria."
3. Clonal criteria: "Best Peptide is likely in the founding clone of the tumor." Evaluation logic: "DNA VAF > tumor_purity / 4" (equivalent to the code's `DNA VAF >= (purity*0.5)/2`; equality differs - code decides).
4. Sorting: "Candidates are ranked separately on `Allele Expr` (highest = rank 1) and on each metric chosen with `--top-score-metric2` (lowest = rank 1). To produce a final Sort Order these ranks are summed, and candidates are sorted by that sum from lowest (best) to highest."; "First metric specified in the `--top-score-metric2` as a tie breaker for identical sum ranks"; final keys `Gene`, `AA Change`.
5. Coverage filter: "Filter variants processed by IEDB by coverage, vaf, and gene expression." "--expn-val Gene and Transcript Expression cutoff. Sites above this cutoff will be considered. (default: 1.0)"; "Entries with NA values are included in the output by default. The `--exclude-NAs` flag turns this off." (the `--exclude-NAs` option does not exist in the 7.1.1 `coverage_filter.py` argparse of item 1: the code is the reference; docs are for a newer or different command. The 7.1.1 behaviour "NA is kept" is verified by the oracle.)

### 3. Hundal et al. 2020, Cancer Immunol Res 8(3):409-420 (pVACtools)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC7056579 (doi 10.1158/2326-6066.CIR-19-0401)
**Retrieved by:** U1 subagent, WebFetch of the PMC page (text read in two passes of 100 000 characters; last 22 735 characters not read).
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper)

**Key Extracted Points:**

1. Coverage filter "accepts VAF and coverage information from the tumor DNA, tumor RNA, and normal DNA"; expression and coverage values "not native to somatic callers" are added with VAtools (RNA depth via bam-readcount; gene and transcript expression by StringTie and Kallisto).
2. TCGA analysis filters: DNA "variant allele fraction (VAF) cutoff of > 25% in tumors and < 2% in normal samples", RNA "tumor RNA VAF > 25% and tumor RNA coverage > 10X", "a gene expression filter (FPKM > 1)", stricter variant "FPKM > 1 for transcript level expression". Validation analysis: "(median binding predicted IC50 < 500 nM, > 5x DNA & RNA coverage, > 10% DNA & RNA VAF, > 1 TPM gene expression)".
3. Ranking of Neoantigens (Methods): "each of the following four criteria are assigned a rank-ordered value (where the best is assigned rank = 1): B = Rank of binding affinity; F = Rank of Fold Change between MT and WT alleles; M = Rank of mutant allele expression, calculated as (rank of Gene expression * rank of Mutant allele RNA Variant allele fraction); D = Rank of DNA Variant allele fraction"; "A final ranking is based on a score obtained from combining these values: B+F+(M*2)+(D/2)." The paper states neither the tie handling nor the direction of the final score (lower is better, as rank 1 is best, is the only consistent reading). This 2020 scheme is **not** what pVACtools 7.1.1 runs (item 7 above uses expression rank + binding ranks); both are recorded, the 7.1.1 code is the canonical oracle, the paper formula is a COULD (pure arithmetic on supplied ranks).
4. The paper does not mention tumour purity (so purity-based clonality comes from the tool's code and docs only).

### 4. Wells et al. 2020, Cell 183(3):818-834 (TESLA consortium)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC7652061 (doi 10.1016/j.cell.2020.09.015)
**Retrieved by:** U1 subagent, WebFetch (first 100 000 of 169 736 characters; the STAR Methods part was not visible).
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. Tumour abundance = "expression of the originating gene (\"tumor abundance\")"; "Predicted and recognized neoantigen abundance was taken as the sum of the normalized transcripts per million (TPM)".
2. Presentation-likelihood rule: "tumor abundance greater than 33 TPM, and binding stability greater than 1.4 h" (within a set with binding affinity < 34 nM); recommended: "submissions that prioritized strong binding affinity, high tumor abundance, and high binding stability"; remove "pMHC with binding affinity greater than 34 nM".
3. No RNA VAF threshold is stated in the part read; how abundance combines TPM with RNA allele fraction is not visible (STAR Methods not read) -> no formula is taken from this paper beyond the constant 33 TPM and the "sum of normalized TPM" statement.

### 5. Wagner, Kin & Lynch 2012, Theory Biosci 131(4):281-285 (TPM definition)

**URL:** https://link.springer.com/article/10.1007/s12064-012-0162-3 (doi 10.1007/s12064-012-0162-3)
**Retrieved by:** U1 subagent, WebSearch result summary only (the Springer page itself was not fetched).
**Accessed:** 2026-12-23
**Authority rank:** 1 (abstract-level only)

**Key Extracted Points:** RPKM is not an accurate measure of relative molar RNA concentration; the authors "propose a slight modification of RPKM, which they call TPM (transcripts per million)". The repo already implements the TPM formula `TPM_i = (X_i/l_i) / sum_j(X_j/l_j) x 10^6` in `TranscriptomeAnalyzer.CalculateTPM` (Annotation project) with its own Evidence; NEO-EXPR-001 reuses it and does not re-derive it. **Unreachable:** Li & Dewey 2011 RSEM (BMC Bioinformatics 12:323) - bmcbioinformatics.biomedcentral.com 301 -> link.springer.com -> 303 to an identity-provider redirect, not fetched; not cited as a source of any number.

---

## Documented Corner Cases and Failure Modes

### From pVACtools 7.1.1 source (verified by the oracle)

1. **NA never filters:** an `NA` cell in any of the 8 coverage columns does not remove the row (Filter.py); the real test file has `NA` in Normal Depth/VAF, Tumor RNA Depth/VAF (DNA-only run) so all of those candidates survive the RNA filters.
2. **Inclusive comparisons in the coverage filter, strict `<=` fail in the allele-expression test:** value == cutoff is kept by the coverage filter (docs say "above") but Allele Expr == threshold FAILS the tier criterion (`<=` fails); DNA VAF == vaf_clonal/2 passes.
3. **`inf`** is replaced by `sys.maxsize` (passes every lower bound, fails every upper bound such as Normal VAF `<=`).
4. **Zero expression:** gene expression 0 fails `>= 1.0`; `NoExpr` requires `RNA Expr == 0` or `RNA VAF == 0` and not `lowexpr`.
5. **LowExpr relaxation** ("include sites that have reasonable VAF but zero overall gene expression"): `RNA Expr == 0, RNA Depth > trna_cov (strict), RNA VAF > trna_vaf (strict)` (needs all four of RNA VAF, RNA Expr, RNA Depth, Allele Expr non-NA), or any `Allele Expr > 0` that failed the cutoff.
6. **NA expression in the tier:** all-NA expression -> `allele_expr_pass = True` (an unmeasured expression does not demote the candidate), `NoExpr` impossible.
7. **Clonal VAF without purity:** all unique DNA VAFs >= 0.6 -> 0.6 (not 0.5); largest VAF < 0.6 is capped at 0.5 (e.g. [0.59, 0.3] -> 0.5, [0.6, 0.5] -> 0.5); with purity p: 0.5 p. Purity outside [0,1] is rejected by `float_range(0.0, 1.0)` in the argument parser.
8. **Allele Expr rounding:** `round(x, 3)` of a float: exact decimal ties follow the binary value (`round(1.0005,3)=1.0`, `round(0.0005,3)=0.001`); a C# implementation must use the same decimal-expansion rule or tests must use a tolerance of 1e-3 on exact-tie inputs.
9. **Sort ties:** dense ranks (ties share a rank, no gaps), NA expression ranks after every number and all NA tie; the rank sum can tie, then the rank of the first `-m2` metric, then Gene and AA Change alphabetically (ordinal string sort of pandas).
10. **median of an even count** = mean of the two middle scores; of one score = that score.

### From Hundal 2020 / pVACseq docs

1. The paper's filters are FPKM (> 1) while the later tool and validation use TPM; the unit of `expn_val` is the unit the caller's quantifier writes. Expression filters are heuristics, not a model of presentation.
2. Gene expression is a gene-level proxy: it is not allele-specific; the allele-specific part is RNA VAF (Allele Expr = expression x VAF) - the product is only meaningful when RNA depth is adequate (hence `--trna-cov`).

---

## Test Datasets

### Dataset: pVACtools 7.1.1 oracle corpus (`neo_expr_pvactools_7_1_1.jsonl.gz`)

**Source:** produced by `tools/review/oracles/B31/neo_expr_oracle.py`, which runs pVACtools 7.1.1 functions (`coverage_filter.main`, `PvacseqAggregateAllEpitopes.calculate_allele_expr` / `calculate_clonal_vaf`, `PvacseqUpdateTiers.get_tier`, `pvacseq_sort`, `statistics.median`) on shipped real data and seeded synthetic inputs (`random.Random(31)`). Environment: python 3.13, pandas 2.2.3 (pvactools pins pandas < 2.1; the used calls `read_csv`, `rank(method='dense', na_option='bottom')`, `sort_values` are unchanged), numpy 1.26.4; heavy unrelated imports (tkinter, vaxrank, varcode, vcfpy, mhcflurry ...) replaced by mock modules.
**Licence:** pVACtools BSD-3-Clause-Clear (Washington University); the committed rows contain only numeric expression/VAF columns of the shipped test files (no sequences, no patient data; the HCC1395 rows are the project's public test cell-line data) and synthetic numbers.

| kind | rows | content |
|------|------|---------|
| meta | 1 | versions, parameter sets, sha256 of the three downloaded shipped files |
| coverage_real | 23 | all distinct 8-tuples of the shipped `Test.combined.parsed.tsv` (9 430 rows), keep flag for 4 parameter sets (default / strict / lenient / zero) |
| coverage | 349 | boundary (every value on the cutoff; each column NA / inf / 0 / 100000 / just below / just above) and 300 random rows, keep flag for 4 parameter sets |
| allele_expr | 68 | gene expression, RNA VAF (strings, incl. NA) -> Allele Expr |
| allele_expr_real | 316 | shipped HCC1395 aggregated rows: RNA Expr, RNA VAF, Allele Expr as written by pVACseq |
| clonal_vaf | 13 | purity -> vaf_clonal (5), DNA-VAF lists -> vaf_clonal (8) |
| tier | 1 339 | expression-field grid on a shipped all-criteria-pass row (`chr1-154590262-154590263-T-A`), 4 parameter sets (vaf_clonal, trna_vaf, trna_cov, expn_val), NA cases -> tier in {Pass, Subclonal, LowExpr, NoExpr, Poor} (counts 138 / 96 / 514 / 352 / 239) |
| sort | 12 | 4-9 candidates (Allele Expr incl. NA, ic50, percentile) and the order produced by `pvacseq_sort`, for 4 `-m2` settings |
| top_score | 25 | 1-6 per-algorithm scores -> median, lowest |

Independent re-derivation (done in U2, in a second Python snippet that does not call pVACtools): the rules of "Key Extracted Points" 1, 6, 7 reproduce 100 % of the coverage rows (all 4 parameter sets), 100 % of the 1 339 tier rows and 100 % of the 12 sort orders.

### Dataset: hand computations (written out; also used as MUST tests)

| # | Case | Result |
|---|------|--------|
| H1 | default allele cutoff: 0.25 x 1.0 x 10 | 2.5; Allele Expr 2.5 fails (`<=`), 2.501 passes |
| H2 | purity 0.8 -> vaf_clonal 0.4 -> subclonal below 0.2 (= purity/4) | DNA VAF 0.199 subclonal, 0.2 clonal |
| H3 | RNA Expr 10, RNA VAF 0.25 | Allele Expr 2.5 -> not > 2.5 -> not Pass; RNA Expr 10.004 x 0.25 = 2.501 -> Pass |
| H4 | median of [10, 20, 30, 400] / lowest | 25.0 / 10 |
| H5 | dense rank, descending, NA last, expression [5, 5, 3, NA, 1] (values 5,5 -> 1; 3 -> 2; 1 -> 3; NA -> 4) | [1, 1, 2, 4, 3]; confirmed by `pandas.Series.rank(ascending=False, method="dense", na_option="bottom")` run in U2 |
| H6 | Hundal 2020 score B+F+(M*2)+(D/2) with B=2, F=3, M=4, D=6 | 2 + 3 + 8 + 3 = 16 |

(H5 is a hand computation of the rule in source 1 item 7 and is also confirmed by an independent check in the oracle sort rows.)

---

## Assumptions

1. **ASSUMPTION: A1 Expression unit is caller-defined** - the cutoff (1.0) is applied to whatever column the caller passes; the unit (TPM vs FPKM) is the caller's. pVACtools 7.1.1 does the same (no unit check); Hundal 2020 used FPKM in TCGA, TPM in validation. The XML doc says "TPM recommended".
2. **ASSUMPTION: A2 Rounding of Allele Expr** - pVACtools uses Python `round(x, 3)`; C# `Math.Round(x, 3, MidpointRounding.ToEven)` can differ from Python at exact binary-representable ties only. Tests on inputs that are not ties use 1e-9; the two tie inputs of the corpus (`1.0005`, `0.0005`) use tolerance 1e-3 and are marked.
3. **ASSUMPTION: A3 Direction of the Hundal 2020 score** - lower is better (rank 1 = best); the paper does not state it. Used only by the COULD test.
4. **ASSUMPTION: A4 Variant-to-gene expression link** - the caller supplies, per candidate, the gene (or transcript) TPM; mapping a variant to its gene is not done here (pVACtools takes it from the VCF GX/TX tags). The path through MAP-QUANT-001 (B27) is a later input, not a dependency.
5. **ASSUMPTION: A5 ProjectReference** - reusing `TranscriptomeAnalyzer.CalculateTPM` from the Oncology project needs `Oncology -> Annotation` (no cycle exists: Annotation does not reference Oncology). If the lead does not want the reference, the counts-to-TPM bridge is left to the caller; the pure expression API does not depend on it.

(A1-A5 are design decisions, not claims about the sources; every numeric rule and default above is sourced.)

---

## Recommendations for Test Coverage

1. **MUST Test:** coverage filter keeps/drops exactly as pVACseq `coverage_filter` for the 4 parameter sets on all `coverage` and `coverage_real` oracle rows (including NA, inf, boundary-equal) - Evidence: source 1 items 1-2, oracle rows.
2. **MUST Test:** value exactly on every cutoff is kept (inclusive), just beyond is dropped, per column - Evidence: source 1 item 1 (code), oracle boundary rows.
3. **MUST Test:** NA in any column never filters; all-NA row kept - Evidence: source 1 item 2, source 2 item 5.
4. **MUST Test:** Allele Expr = round(expr x VAF, 3), NA if either NA, on `allele_expr` and 316 `allele_expr_real` rows - Evidence: source 1 item 3.
5. **MUST Test:** allele-expression cutoff = trna_vaf x expn_val x 10 (2.5 default); equality fails - Evidence: source 1 items 4, 6; H1, H3.
6. **MUST Test:** clonal VAF: purity x 0.5; without purity the largest DNA VAF below 0.6 capped at 0.5, 0.6 when none - Evidence: source 1 item 5; 13 oracle rows; H2.
7. **MUST Test:** expression tier equals pVACtools `get_tier` on all 1 339 oracle rows (Pass / Subclonal / LowExpr / NoExpr / Poor) incl. NA cases - Evidence: source 1 item 6.
8. **MUST Test:** dense descending expression rank with NA last and the rank-sum order (tie-break first metric, Gene, AA Change) equals `pvacseq_sort` on the 12 oracle sort cases - Evidence: source 1 item 7.
9. **MUST Test:** median / lowest of predictor scores equals the oracle (even count -> mean of middle two) - Evidence: source 1 item 8; H4.
10. **MUST Test:** argument validation: purity outside [0,1], VAF outside [0,1], negative depth, NaN expression, negative cutoffs -> ArgumentOutOfRangeException (pVACtools `float_range(0.0, 1.0)` for VAF/purity) - Evidence: source 1 item 5 (float_range), source 2.
11. **SHOULD Test:** FailedCriteria lists exactly the violated columns (diagnostics; derived from item 1 criteria) - Rationale: auditable filter.
12. **SHOULD Test:** TPM bridge: caller-supplied TPM table lookup (gene present / absent -> NA -> NA never filters) and counts -> TPM via `TranscriptomeAnalyzer.CalculateTPM` sums to 1e6 - Rationale: reuse path, TPM definition (Wagner 2012 + existing TPM Evidence).
13. **SHOULD Test:** zero-gene-expression low-expression relaxation edge cases (RNA depth == trna_cov fails, > passes) - Evidence: source 1 item 6, oracle rows.
14. **SHOULD Test:** Wells 2020 presentation rule helper (TPM > 33) strict inequality - Evidence: Wells source item 2.
15. **COULD Test:** Hundal 2020 rank score B+F+(M*2)+(D/2) = 16 for (2,3,4,6) - Evidence: Hundal item 3, H6 (A3).
16. **COULD Test:** property: rank-sum order is invariant under row permutation (deterministic keys) and the best row has the best expression rank among equal binding ranks - Rationale: metamorphic.

---

## Proposed LIMITATIONS.md text (declared reductions)

"NEO-EXPR-001 (research-grade, alpha, not for clinical or diagnostic use): the unit reproduces the expression, RNA-VAF, clonality and expression-ranking rules of pVACtools 7.1.1 on caller-supplied values. It does not quantify expression from reads (MAP-QUANT-001, B27, is a separate input path), does not map a variant to its gene or transcript, does not model the paper's learned presentation likelihood, and the cutoffs are heuristics (defaults 1.0 expression, 0.25 RNA VAF, 10 RNA reads) that the sources themselves call suggestions. The 2020 rank formula is implemented only as arithmetic on caller-supplied ranks."

## Sources not opened / unreachable

- Li & Dewey 2011 (RSEM) - redirect to an identity provider (see source 5).
- `pvactools.readthedocs.io/.../running_pvacseq.html`, `.../pipeline.html` - HTTP 404.
- Wells 2020 STAR Methods (how abundance combines TPM and RNA VAF) and the last 22 735 characters of Hundal 2020 - not read; nothing is taken from them.
- en.wikipedia.org, ncbi.nlm.nih.gov, europepmc, rosalind.info - blocked by the environment (not tried).

## References

1. Hundal J, Kiwala S, McMichael J, et al. (2020). pVACtools: a computational toolkit to identify and visualize cancer neoantigens. Cancer Immunol Res 8(3):409-420. https://doi.org/10.1158/2326-6066.CIR-19-0401 (https://pmc.ncbi.nlm.nih.gov/articles/PMC7056579)
2. Wells DK, van Buuren MM, Dang KK, et al. (2020). Key parameters of tumor epitope immunogenicity revealed through a consortium approach improve neoantigen prediction. Cell 183(3):818-834. https://doi.org/10.1016/j.cell.2020.09.015 (https://pmc.ncbi.nlm.nih.gov/articles/PMC7652061)
3. Wagner GP, Kin K, Lynch VJ (2012). Measurement of mRNA abundance using RNA-seq data: RPKM measure is inconsistent among samples. Theory Biosci 131(4):281-285. https://doi.org/10.1007/s12064-012-0162-3
4. pVACtools 7.1.1, PyPI https://pypi.org/project/pvactools/7.1.1/ ; source https://github.com/griffithlab/pVACtools/tree/v7.1.1 (BSD-3-Clause-Clear).
5. pVACseq documentation https://pvactools.readthedocs.io/en/latest/pvacseq/output_files.html and .../filter_commands.html
6. Repository: `TranscriptomeAnalyzer.CalculateTPM` (Annotation), `OncologyAnalyzer.ExpressionOutliers.cs` (ONCO-EXPR-001, cBioPortal cohort z-scores: a different question - standardising one gene over a cohort - not reused; NEO-EXPR-001 thresholds one candidate against absolute cutoffs).

---

## Change History

- **2026-12-23**: Initial documentation (U1/U2, batch B31).
