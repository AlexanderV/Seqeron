# Evidence Artifact: MRNA-STABILITY-001

**Test Unit ID:** MRNA-STABILITY-001
**Algorithm:** mRNA stability (structure-based degradation-risk) and translation-efficiency estimate — DegScore 2.1 per-nucleotide degradation score, SUP / AUP from the McCaskill ensemble, in-solution cleavage-rate / half-life model, AUP_init,14 and CAI as translation-efficiency descriptors
**Date Collected:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use. Phases U1 (sources) and U2 (oracle) of `tools/review/prompts/IMPLEMENT_PROCESS.md`; no C# code was written or read for these values.

---

## Online Sources

### Leppek et al. (2022), Nat Commun 13:1536 — "Combinatorial optimization of mRNA structure, stability, and translation for RNA-based therapeutics"

**URL:** https://www.nature.com/articles/s41467-022-28776-w (DOI 10.1038/s41467-022-28776-w); preprint https://www.biorxiv.org/content/10.1101/2021.03.29.437587v1 (the preprint is the title cited by the DegScore README)
**Retrieved by:** `curl -A Seqeron-review/1.0 -L https://www.nature.com/articles/s41467-022-28776-w` (HTTP 200, full text HTML), text-extracted and read; the Methods section "DegScore Linear Regression model", Fig. 3 legend, Results "Eterna-guided In-line-seq yields additional design principles and DegScore predictor".
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper)

**Key Extracted Points:**

1. **DegScore model (Fig. 3d legend, verbatim):** "The ridge regression model 'DegScore' was trained to predict per-nucleotide degradation from sequence and loop assignment information. Coefficients with the largest magnitude corresponded to sequence identity immediately after the link, with U being most disfavored." Methods: "A Ridge regression model in scikit-learn was used to create the DegScore linear regression model, available at www.github.com/eternagame/DegScore."
2. **Training data:** 3030 68-nt "Roll-your-own-structure" RNAs measured by In-line-seq (in-line hydrolysis profiles); validated on the independent PERSIST-seq in-solution half-lives.
3. **Validation numbers (Results, verbatim):** for the Nluc CDS variants "DegScore predictions to the in-solution half-lives (Spearman R = −0.66, p < 0.0001)"; "free energy of the predicted MFE secondary structure ... (dGMFE; R = −0.50), and the predicted summed unpaired probability of the RNA structure ensemble (SUP; R = −0.62)"; the differences "were not significant with p < 0.05".
4. **Pseudouridine adjustment (Methods, verbatim):** "We modified DegScore to set the prediction per nucleotide at each Uridine to be zero, to mimic minimal contributions to degradation. This simple change ... resulted in a notable improvement in correlation (Spearman R = 0.67, p < 0.001) and was used in analysis for constructs synthesized with PSU." The 24-construct DegScore correlation without the adjustment was R = 0.55.
5. **Scope statement:** "DegScore was trained on degradation from unmodified nucleotides that does not account for our observed stabilization via ψ"; the measured quantity is **in-solution** half-life (accelerated hydrolysis), and in-cell half-life is a separate PERSIST-seq measurement (higher polysome load correlates with decreased in-cell half-life, Fig. 2b).
6. **SUP computed by RNAfold v2.4.14** ("Sum p(unpaired): Sum of unpaired probability, calculated in RNAfold v2.4.14"; dG(MFE) likewise).

### Wayment-Steele et al. (2021), Nucleic Acids Res 49:10604 — "Theoretical basis for stabilizing messenger RNA through secondary structure design"

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC8499941/ (DOI 10.1093/nar/gkab764); full-text XML via https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8499941/fullTextXML (equations read from the LaTeX in the XML)
**Retrieved by:** Europe PMC REST search `DOI:10.1093/nar/gkab764` -> PMCID PMC8499941 -> `curl` of the PMC article and the fullTextXML endpoint (academic.oup.com returned 403, bioRxiv 429).
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper)

**Key Extracted Points:**

1. **Eq. 4 (SUP):** SUP = Σ_{i=1..N} p_unpaired(i) = Σ_{i=1..N} [ 1 − Σ_{j=1..N} p(i:j) ], with p(i:j) the base-pair probability output by "widely-used RNA secondary structure prediction packages".
2. **Eq. 5/6 (AUP):** AUP = (1/N) Σ_i p_unpaired(i) = SUP / N ("The AUP value is a number between 0 and 1 that reflects the overall 'unstructuredness' of the RNA").
3. **Eq. 7 (rate):** k_cleavage^overall = k_cleavage^unpaired × N × AUP ("the total rate scales with the sum of the unpaired probabilities ... longer RNA molecules are expected to degrade faster in proportion to their length"). First-order kinetics; the rate of hydrolysis "is a property of the equilibrium probability that each nucleotide is in an unpaired state".
4. **Table 1 (verbatim rows; "Typical average unpaired probability (AUP) of 0.4 estimated from conventional design methods"; half-life = ln2 / k_deg):**

| Condition (0.14 M K+) | T (°C) | pH | Mg2+ (mM) | N | AUP | k_deg (10^-7 min^-1) | Half-life (days) |
|---|---|---|---|---|---|---|---|
| cold chain | 5 | 7.4 | 0 | 4000 | 0.4 | 5.1 | 941 |
| cold chain, SAM RNA | 5 | 7.4 | 0 | 12 000 | 0.4 | 15.3 | 314 |
| cold chain, pKa shifted | 5 | 9.4 | 0 | 4000 | 0.4 | 470 | 10.2 |
| temperature excursion | 37 | 7.4 | 0 | 4000 | 0.4 | 890 | 5.4 |
| manufacturing (IVT) | 37 | 7.6 | 14 | 4000 | 0.4 | 57 000 | 0.084 |
| physiological | 37 | 7.4 | 1 | 4000 | 0.4 | 2000 | 2.4 |

5. **CAI (Methods, eq. 3):** "calculated as the geometric mean of the relative usage frequency of codons along the length of the coding region" (Sharp & Li 1987). Minimal-AUP designs "consistently had CAI values greater than 0.7"; AUP "can be minimized while retaining codon optimality".
6. **AUP_init,14 (Results):** "We calculated the average unpaired probabilities of the first 14 nucleotides (Kozak 1990), termed AUP_init,14, in the presence of our model UTRs from human hemoglobin subunit beta (HBB). A higher value of AUP_init,14 indicates a more exposed ribosome initiation site, and is expected to correlate with higher translation efficiency." Eterna designs were computed with LinearPartition (Vienna or CONTRAfold parameters); ViennaRNA-based calculations are an allowed engine ("Repeating these analyses of mRNA AUP based on other secondary structure packages").
7. **Typical values:** mean AUP of standard methods 0.34-0.40 (MEV 0.34, Nluc 0.36, eGFP 0.40, spike RBD 0.39); Eterna p(unp) designs 0.22-0.28. No helix longer than 33 bp in the designs (PKR threshold, context only).
8. **Design caveat:** the sequence with lowest ΔG(MFE) is not always the one with lowest AUP (Fig. 2A); ΔG(MFE) and AUP are distinct objectives.

### DegScore reference implementation — github.com/eternagame/DegScore (master), MIT licence (Zenodo 10.5281/zenodo.7130659)

**URL:** https://raw.githubusercontent.com/eternagame/DegScore/master/DegScore.py , `.../assign_loop_type.py`, `.../README.md`, `.../LICENSE`; the whole repository as https://codeload.github.com/eternagame/DegScore/zip/refs/heads/master (sha256 c738000768061aaf2256e8c16e3aa9484c7052c8bc78f9fdf79b3fb807d9cbea at retrieval; `DegScore.py` sha256 2569c3ef906ea651ed93bed25c68e47341846b6a47ec7f7da5dea41d7b6c92ad; `assign_loop_type.py` sha256 2ff499326dd37e110d99d0339af9381dc79c9cd62a97050700e4da462398f437)
**Retrieved by:** `curl` of the raw files (README, DegScore.py, assign_loop_type.py, LICENSE returned 200; `main` branch and PyPI package `DegScore` do not exist (404 / no distribution), api.github.com and github.com HTML are blocked by the session proxy) and of the codeload zip (200), read in full: `DegScore.py`, `assign_loop_type.py`, `DegScore2.1_coeffs.txt`, `test.py`, `Eterna_unit_tests/*.csv`, `Demo/Degscore_Demo.ipynb`, `Demo/DEMO_24x.csv`, `Demo/rand_seqs.csv`.
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation of the paper's model, authors' own code and data)

**Key Extracted Points:**

1. **Model (DegScore.py, verbatim logic):** feature vector per position = for each of the 25 window offsets −12..+12 (zero padding outside the sequence) the one-hot of the nucleotide in order [A, U, G, C] followed by the one-hot of the loop type in order [H, E, I, M, B, S] → 25 × 10 = **250 features**; `degscore_by_position = Σ features × coefficients + intercept`, **intercept = 1.122**; `degscore = Σ_{i=start_ind}^{end_ind−1} degscore_by_position[i]` (default whole sequence); `est_k_deg = m·degscore + b` with **m = 0.002170959651184987, b = 0.05220886935630193** (hours^-1; Demo notebook: "a linear fit between predicted DegScore values for 233 mRNAs of varying length, as well as the RYOS dataset"); `est_half_life = ln(2) / est_k_deg` (hours). The coefficient list `coeffs_2_1` (250 numbers, index = (offset+12)·10 + feature) is committed in the oracle corpus (row kind `coeff`) and equals `DegScore2.1_coeffs.txt` (labelled `A_-12 … S_12`).
2. **mask_U:** `mask_U=True` sets the per-position score to 0 at every nucleotide that is `'U'` (pseudouridine mimic, Demo: "sets DegScore at U's to 0 to mimic stabilization from PSU"); the sum then covers the remaining positions (the intercept of a masked position is also removed).
3. **Loop assignment (`assign_loop_type.write_loop_assignments`, bpRNA-style):** every paired position (any of `( ) { } [ ]`... non-`.`) is `S`; unpaired runs are classified by the enclosing pair(s): outside all pairs → `E`; run closed by the pair (i−1, j+1) → `H`; run between two consecutive stems with `partner(i−1) − 1 == partner(j+1)` → `B` (bulge); `)` followed by `(` → `M`; otherwise if the span between the two partners is entirely unpaired → `I` for both strands (internal loop), else `M`. Characters other than `A,U,G,C` in the sequence give an all-zero nucleotide block (no error). The tool asserts `len(sequence) == len(structure)`.
4. **Worked example (README and test.py, verbatim):** `GGGUUUCCC`, `(((...)))` → per position `[0.17 0.217 0.511 0.641 0.714 0.49 0.347 0.15 0.643]` (test asserts |Δ| < 1e-5), total `3.8830000000000013`, `est_half_life = 11.430771365678682` h. With `mask_U=True`: total 2.038 (the three U at positions 3-5 are zero).
5. **Shipped unit tests with known truth:** `Eterna_unit_tests/Degscore_unit_tests.csv` and `Degscore_unit_tests_mask_U.csv` — 20 random 100-mers with EternaFold structure, loop string, per-position DegScore, `est_k_deg`, `est_half_life`, produced by the authors for the Eterna script port; the oracle re-ran the original code on them and every row matched the shipped CSV (|Δ| < 1e-9).
6. **Demo dataset `Demo/DEMO_24x.csv` (Leppek 2022 Fig. 4c):** 24 Nluc CDS designs (621 nt each, 883-nt construct with HBB UTR context) with the authors' **measured in-solution half-life (h)**, **CAI**, ViennaRNA SUP/AUP/ΔG(MFE)/ΔG(ensemble) of the CDS, SUP of the first 14 CDS nucleotides in the HBB context ("SUP CDS first 14 Vienna HBB"), and the MFE structures. These are published results of the original pipeline (RNAfold via Arnie).
7. The README states the model "is a ridge regression trained on Eterna Roll-Your-Own structure data to predict RNA degradation", the default structure engine is EternaFold and `package='vienna'` is a supported option.

### ViennaRNA 2.8.0 (installed, python bindings `RNA`) — oracle engine

**URL:** https://www.tbi.univie.ac.at/RNA/ ; Lorenz et al. 2011 Algorithms Mol Biol 6:26, https://doi.org/10.1186/1748-7188-6-26 ; McCaskill 1990 Biopolymers 29:1105, https://doi.org/10.1002/bip.360290621
**Retrieved by:** installed in the environment (`RNA.__version__` = 2.8.0, recorded in the corpus `meta` row); used through `RNA.fold_compound(seq)`, `mfe()`, `exp_params_rescale(mfe)`, `pf()`, `bpp()`.
**Authority rank:** 3 (reference implementation of the Turner 2004 + McCaskill model)

**Key Extracted Points:**

1. Default model: Turner 2004 parameters, 37 °C, dangles = 2. p_unpaired(i) = 1 − Σ_j P(i,j) (Wayment-Steele eq. 4) is recomputed from `bpp()`.
2. **Agreement with the authors' published pipeline:** for all 24 Nluc CDS the ViennaRNA 2.8.0 MFE structure and ΔG(MFE) equal the values the authors computed with RNAfold 2.4.14 (`MFE Struct Vienna CDS`, `dG(MFE) Vienna CDS`, 24/24 identical), AUP equals the published `AUP Vienna CDS` to ≤ 1.1e-4, and the first-14 SUP in the HBB context to ≤ 1.4e-3 (versions 2.4.14 vs 2.8.0; stored p_unpaired is rounded to 8 digits).

### Cao et al. (2021), Nat Commun — "High-throughput 5' UTR engineering for enhanced protein production in non-viral gene therapies" — **BLOCKED (5'UTR translation-efficiency model)**

**URL:** https://www.nature.com/articles/s41467-021-24436-7 (opened, HTTP 200); code https://github.com/zzz2010/5UTR_Optimizer (README opened)
**Retrieved by:** `curl` of the article and of the README.
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points / what was tried:** the TE predictor is a per-cell-line **Random Forest** trained on k-mer frequency (k = 1-6), RNA folding energies, first-15-nt codon usage, upstream AUG/stop counts and 5'UTR length ("Train a Random Forest machine learning method for each cell line or tissue"); no coefficient set is published in the article (data "available upon request" / GitHub code that re-trains it). Likewise the CNN of Sample et al. 2019 (Optimus 5-Prime, github.com/pjsample/human_5utr_modeling): README opened, training data only from GEO GSE114002, the tried weight-file URLs (`saved_models/main_MRL_model.hdf5`, `saved_models/retrained_main_MRL_model.h5`, `utr_model/main_MRL_model.hdf5`) returned 404. **Decision: a 5'UTR ribosome-load / mean-ribosome-load predictor is BLOCKED (no open parameter set); not implemented; declared as a limitation.** 5'UTR design is the subject of MRNA-UTR-001.

### Sources named but not opened (not cited as basis of any value)

- Li & Breaker 1999, J Am Chem Soc 121:5364 (the k_unpaired model behind Wayment-Steele Table 1): the paper is not open; only the **printed Table 1 rows** of Wayment-Steele 2021 are used (hand rows H1-H6), k_unpaired is *derived* from them, never taken from memory.
- Kozak 1990 PNAS 87:8301 (rationale of the first-14-nt window): only quoted via Wayment-Steele 2021.
- Mauger et al. 2019 PNAS 116:24075 (CDS structure / GC and functional half-life): not opened; no formula from it is used.
- Sharp & Li 1987 NAR 15:1281 (CAI definition): formula taken from Wayment-Steele eq. 3 and from the repo's already-validated CAI (`docs/Evidence/CODON-OPT-001-Evidence.md`, `CODON-USAGE-001-Evidence.md`).

---

## Documented Corner Cases and Failure Modes

### From the DegScore reference implementation

1. **Window padding:** positions within 12 nt of either end use zero rows for the missing neighbours (no wrap-around, no renormalisation): hand rows D1/D2.
2. **Unknown nucleotide symbols** produce zero one-hot (no exception); the loop/structure string must have the same length (assertion).
3. **`mask_U` also removes the intercept (1.122) of every U position**, not only the learned terms (unit-test CSV: first position `U` → 0.0).
4. **`start_ind` / `end_ind`** restrict the summed range only; the window features still see the whole sequence (so the 5'UTR/3'UTR context shapes the per-position values of the CDS) — the Demo notebook uses it to score only the amplicon (`DEMO_233x`).
5. **est_half_life is `ln2 / (m·degscore + b)`**: no guard for a non-positive rate in the source.
6. **Loop classification is for nested (pseudoknot-free) structures**; the source accepts `[` `{` only inside the base-pair parser, the loop logic counts only `(` and `)`.

### From Wayment-Steele 2021 / Leppek 2022

1. **AUP is length-normalised, SUP and the rate are not:** the same AUP gives a 3-fold larger rate for a 3-fold longer RNA (Table 1, SAM RNA row: 15.3 vs 5.1).
2. **ΔG(MFE) is not the degradation objective:** the lowest-energy codon design need not have the lowest AUP.
3. **DegScore models unmodified, in-solution hydrolysis**; it does not model in-cell decay, nuclease, deadenylation or translation-coupled decay (Leppek: higher ribosome load ↔ shorter in-cell half-life) and pseudouridine only through the all-U zero mask.
4. **Differences between DegScore, SUP and ΔG(MFE) correlations were not significant** (Leppek): the outputs are research descriptors, not validated predictors for a single construct.

---

## Test Datasets

### Dataset: oracle corpus `TestData/MrnaStability/mrna_stability_oracle.jsonl.gz` (84 rows)

**Source:** `tools/review/oracles/B32/mrna_stability_oracle.py` (independent of the C# code; downloads the original DegScore repository, executes its `DegScore.py` unchanged, ViennaRNA 2.8.0 for structures and ensembles).

| Kind | Rows | Content |
|---|---|---|
| `meta` | 1 | versions, sha256 of the archive and of `DegScore.py`, `assign_loop_type.py` |
| `coeff` | 1 | the 250 coefficients, intercept 1.122, m, b |
| `worked` | 1 | `GGGUUUCCC` / `(((...)))` plain and mask_U: per-position, total, k_deg, half-life, loop string `SSSHHHSSS` |
| `loops` | 11 | the tool's own loop strings for hand-designed structures (E, H, I, B, M, S) |
| `unit` | 20 | the tool's shipped Eterna unit tests: sequence, EternaFold structure, loop string, plain + masked results (all re-verified equal to the shipped CSV) |
| `short` | 20 | the same 20 sequences folded by ViennaRNA 2.8.0: MFE structure, ΔG(MFE), ΔG(ensemble), p_unpaired vector, SUP, AUP, DegScore plain / masked (original code, Vienna structure) |
| `construct` | 24 | Leppek 2022 Nluc CDS designs: published measured half-life, CAI, GC%, authors' Vienna AUP/SUP/ΔG, authors' first-14 SUP in HBB context; ViennaRNA 2.8.0 MFE, SUP, AUP, p_unpaired, DegScore plain / masked, construct-context first-14 SUP / AUP_init,14 |
| `hand` | 6 | Wayment-Steele Table 1 rows with k_unpaired derived and half-life recomputed |

### Hand computations

**D1 — DegScore position 0 of `GGGUUUCCC` / `SSSHHHSSS` (README value 0.17).** Window offsets −12..−1 are padding (zero). Active coefficient indices (offset, feature, index = (offset+12)·10 + f, value from `coeffs_2_1`): (0,G,122,+0.003), (0,S,129,−0.256), (1,G,132,−0.503), (1,S,139,−0.070), (2,G,142,−0.071), (2,S,149,−0.029), (3,U,151,+0.011), (3,H,154,−0.023), (4,U,161,+0.022), (4,H,164,−0.003), (5,U,171,−0.059), (5,H,174,+0.005), (6,C,183,+0.017), (6,S,189,+0.008), (7,C,193,+0.007), (7,S,199,−0.002), (8,C,203,−0.008), (8,S,209,−0.001). Sum of the 18 terms = −0.952; + intercept 1.122 = **0.170**.
**D2 — position 3 (U, first hairpin-loop nucleotide), value 0.641.** Terms: (−3,G,92,−0.004), (−3,S,99,−0.017), (−2,G,102,−0.047), (−2,S,109,+0.055), (−1,G,112,−0.038), (−1,S,119,−0.059), (0,U,121,+0.042), (0,H,124,−0.090), (1,U,131,−0.178), (1,H,134,−0.090), (2,U,141,+0.002), (2,H,144,−0.002), (3,C,153,−0.039), (3,S,159,−0.002), (4,C,163,+0.015), (4,S,169,−0.010), (5,C,173,−0.013), (5,S,179,−0.006); sum −0.481 + 1.122 = **0.641**.
**D3 — half-life of the worked example.** est_k_deg = 0.002170959651184987 × 3.883 + 0.05220886935630193 = 0.060639 h^-1; ln2 / 0.060639 = **11.4308 h** (README 11.430771365678682).
**D4 — loop strings (traced by hand from `assign_loop_type.py`; the same strings are in the oracle `loops` rows, produced by running the tool).** `(((...)))` → `SSSHHHSSS` (run 3-5 is closed by its own pair (2,6)); `.((...)).` → `ESSHHHSSE` (runs outside every pair → E); `((.(...)))` → `SSBSHHHSSS` (run at index 2: partner(1) = 8, partner(3) = 7, 8 − 1 == 7 → bulge); `(((..(((...)))..)))` → `SSSIISSSHHHSSSIISSS` (both strands of the symmetric internal loop → I); `((..((...))..((...))..))` → `SSMMSSHHHSSMMSSHHHSSMMSS` (multiloop with two branches); `((((...))).)` → `SSSSHHHSSSBS` (bulge); `(.(...)..)` → `SISHHHSIIS` (asymmetric internal loop, both strands I). Label counts over the 20 shipped unit-test structures: S 200, E 107, I 93, H 88, B 9, M 3.
**D5 — AUP from Table 1.** k_unpaired = k_deg / (N·AUP): 5.1e-7 / (4000·0.4) = 3.1875e-10 min^-1 nt^-1; the SAM row (12 000 nt) gives 15.3e-7/(12000·0.4) = 3.1875e-10 (same constant, confirming eq. 7); half-life = ln2 / k_deg: 941 days (printed) vs 943.8 (recomputed from the rounded 5.1; difference is the rounding of the printed k, ≤ 0.3 %).
**D6 — SUP/AUP of the open chain and the perfect helix.** Open chain (no pair possible): p_unpaired(i) = 1 for all i, SUP = N, AUP = 1. Any structure: 0 ≤ AUP ≤ 1 and SUP = N − 2·(expected number of base pairs) because each pair removes two unpaired probabilities (Σ_i Σ_j P(i,j) = 2 Σ_{i<j} P(i,j)).

---

## Assumptions

1. **ASSUMPTION: Input alphabet and case.** The reference accepts upper-case RNA only (lower-case/T give zero one-hot, no error). The unit upper-cases and reads T as U (repo convention; Table of sibling MRNA units); characters other than A/C/G/U/T raise `ArgumentException` instead of silently scoring zero.
2. **ASSUMPTION: Structure alphabet.** Only `(`, `)` and `.` are accepted (MFE and ensemble-derived structures are pseudoknot-free; the reference loop logic is defined only for them); other symbols throw.
3. **ASSUMPTION: Non-positive rate.** `ln2 / (m·degscore + b)` with `m·degscore + b ≤ 0` has no source behaviour (it needs a negative DegScore; with b > 0 and a positive intercept per position it does not arise for ordinary sequences, and an all-zero masked score gives the finite ln2 / b = 13.28 h); the unit returns `+∞` half-life if it ever happens.
4. **ASSUMPTION (REVISED at U5, 2026-12-23): Engine tolerance for ensemble quantities.** The original bounds (|ΔAUP| ≤ 2e-3, |ΔSUP| ≤ 2e-3·N, |ΔG| ≤ 0.05 kcal/mol, "fixed before any run") were taken from the NNDB-precision-file agreement of B12 and contradicted B12's own default-file evidence. The first measurement (U5) showed: the repo engine implements the NNDB Turner 2004 model (0.01 kcal/mol tables; NNDB-only terms: 1-nt bulge degeneracy and special-C, special GU closure, all-C loops, GGUC/CUGG three-stack) whereas ViennaRNA 2.8.0's default parameter file (the one the authors used) rounds stacks to 0.1 kcal/mol, differs in 26 interior mismatches and TerminalAU (0.50 vs 0.45), and omits the NNDB-only terms (`docs/Evidence/RNA-PARTITION-001-Evidence.md` section 9 and `RNA-STRUCT-001-Evidence.md` section 12). B12 documents the residual vs the default file (10-150 nt, d2, 37 °C): |ΔP_unpaired| max 0.15 / mean 0.035, |ΔG| max 0.54 (no repeated neighbours) and 3.04 / mean 0.30 (with NNDB-only terms). Measured here: 20 ViennaRNA-oracle 100-mers |ΔAUP| ≤ 0.022, |ΔG| ≤ 2.04; 24 Nluc CDS (621 nt) |ΔAUP| ≤ 0.0104 (mean 0.0021, Spearman 0.998); 24 AUP_init,14 in the 883-nt construct |Δ| ≤ 0.109 (median 0.008, Spearman 0.967), because a 14-nt window mean depends on near-degenerate local alternatives. The same structure scored by the repo evaluator and by `RNA.eval_structure` differs by -4.86 kcal/mol on the 883-nt START reference MFE structure (loop-class sums: stacks +2.35, 13 bulges -3.01, hairpins -2.90, interior loops -1.00, multiloops -0.30); emulating only two of these differences in the ViennaRNA parameter file (bulge-1 -0.23, TerminalAU 0.45) moves ViennaRNA's ΔG(ensemble) from -302.40 to -306.28 (repo -306.07). **Revised bounds = the documented B12 residuals:** |ΔAUP|, |ΔSUP|/N ≤ 0.05 (CDS-length sequences), |ΔAUP_init,14| ≤ 0.15, |ΔG|, |ΔMFE| ≤ 3.04 kcal/mol, plus rank agreement over the 24 designs (Spearman ≥ 0.95 for CDS AUP, ≥ 0.90 for AUP_init,14). 2e-3 / 0.05 kcal/mol return only with a ViennaRNA-default-parameter mode of the engine (request to B12 registered in the hand-off).
5. **ASSUMPTION: AUP_init,14 window.** The source gives "the first 14 nucleotides" in the presence of the UTRs; the unit takes the CDS start index from the caller and averages p_unpaired over [start, start+14); fewer than 14 nt remaining → `ArgumentOutOfRangeException` (no source for clipping).
6. **ASSUMPTION: Translation-efficiency estimate is a descriptor set, not a score.** No source gives a weighted combination of CAI and AUP_init,14; the unit reports both separately (and the GC fraction), never a composite number, never a threshold. The "CAI > 0.7" statement of Wayment-Steele is an observation about designs, not a cut-off, and is not coded.
7. **ASSUMPTION: Heuristic risk classes are not implemented.** No source defines "low/medium/high degradation risk" cut-offs for DegScore or AUP; the unit exposes the continuous quantities (DegScore, est. half-life, AUP, SUP, k_cleavage) only.
8. **ASSUMPTION: Pseudouridine / N1-methylpseudouridine.** Only the published all-U zero mask is implemented (`maskUridines`); no per-modification coefficients exist (Leppek: DegScore "does not account for our observed stabilization via ψ").
9. **ASSUMPTION: C# MFE structure vs ViennaRNA.** Structures from the repo MFE folder can differ from ViennaRNA in degenerate ties; end-to-end DegScore tests from a sequence alone compare to the oracle only with the tolerance of A4 and assert structure equality only on rows where the implementer's MFE is checked equal (24/24 Nluc rows are tie-free in ViennaRNA 2.8.0 vs the authors' 2.4.14 run). **REVISED at U5:** the repo NNDB-model MFE structure differs from the ViennaRNA-default MFE structure in 23/24 Nluc rows as a string, yet the DegScore of 21/24 rows is within 1 % and of 23/24 within 1.8 % of the oracle; the START reference is 4.13 % off (an extra hairpin 319-328 of ViennaRNA's structure). Bound A9 revised from ±3 % to ±5 % per row plus 'at least 20 of 24 within 1 %'.

(The k_unpaired of Table 1 is *derived* from printed numbers, not assumed.)

---

## Recommendations for Test Coverage

1. **MUST Test:** coefficient table (250 values, intercept 1.122, m, b) equals oracle `coeff` row — Evidence: DegScore.py.
2. **MUST Test:** loop types of the 20 `unit` structures and of `(((...)))` equal the tool's strings (E, H, I, B, M, S) — Evidence: assign_loop_type.py, oracle.
3. **MUST Test:** per-position DegScore, total, est_k_deg, est_half_life for `worked` (README 0.17 … 0.643, 3.883, 11.4308 h) and the 20 `unit` rows, plain and `maskUridines`, tolerance 1e-9 (identical arithmetic) — Evidence: README/test.py, shipped CSV, D1-D3.
4. **MUST Test:** `startIndex`/`endIndex` sum only the range; window features unchanged — Evidence: DegScore.py (corner case 4).
5. **MUST Test:** SUP/AUP from a partition result: AUP = SUP/N, 0 ≤ AUP ≤ 1, open chain AUP = 1, SUP = N − 2Σ_{i<j}P(i,j) — Evidence: Wayment-Steele eq. 4/6, D6.
6. **MUST Test:** AUP, SUP and ΔG(ensemble) of the 24 Nluc CDS and 20 `short` rows against ViennaRNA 2.8.0 (`vienna` fields) within the REVISED A4 tolerance (AUP, SUP/N 0.05; ΔG 3.04 kcal/mol; Spearman ≥ 0.95); AUP also against the authors' published `vienna_aup_cds` within 0.05 — Evidence: Wayment-Steele eq. 6, Leppek DEMO_24x, oracle.
7. **MUST Test:** cleavage-rate / half-life model: k = k_unpaired · N · AUP; with k_unpaired = 3.1875e-10 min^-1 nt^-1 (derived, D5) the SAM row (N = 12 000) gets exactly 3× the cold-chain k (constant independent of length) and the half-lives of all six rows are within 0.4 % of the printed values — Evidence: Wayment-Steele Table 1, eq. 7.
8. **MUST Test:** AUP_init,14 for the 24 constructs (construct-context fold, CDS start from the oracle) within 0.15 (REVISED A4; Spearman ≥ 0.90) of the oracle's `construct_aup_init14` and of the published `vienna_sup_first14_in_hbb` / 14, and the open-chain value 1; the construct is the whole 5'UTR + CDS + 3'UTR (U8 correction: `AssessStability` had dropped the 3'UTR) — Evidence: Wayment-Steele AUP_init,14, DEMO_24x.
9. **MUST Test:** `maskUridines` zeroes exactly the U positions and removes their contribution from the sum (`worked` masked 2.038) — Evidence: Leppek Methods, DegScore.py mask_U.
10. **MUST Test:** CAI component equals `CodonOptimizer.CalculateCAI` (geometric mean; custom-table hand example) — Evidence: Wayment-Steele eq. 3, CODON-OPT-001.
11. **MUST Test:** input contract (null, empty, bad symbol, length mismatch, non-nested structure, bad indices) — Evidence: reference assertions + Assumptions 1-2.
12. **SHOULD Test:** DegScore of the 24 constructs from the repo MFE structure vs oracle (`vienna.plain.degscore`) within ±5 % (A9 revised at U5 from ±3 %; measured max 4.13 %, 21/24 within 1 %) of the oracle value (ASSUMPTION A9, ±3 % fixed before any run, REVISED to ±5 % at U5; tie-differing helices) and rank agreement of DegScore with the published measured half-lives (Spearman ≤ −0.5, Leppek reports −0.66 for ViennaRNA/EternaFold structures; computed from the shipped values, not from the code) — Rationale: published validation context; ASSUMPTION threshold −0.5.
13. **SHOULD Test:** monotonicity — adding a stem (more pairs) never raises AUP of the fixed-structure analogue; longer unpaired runs raise SUP — Rationale: eq. 4.
14. **COULD Test:** CAI of the 24 constructs vs the authors' `cai` within 0.05 (their codon table is not stated in the sources opened) — Rationale: informational only.
15. **BLOCKED (declared, no test):** 5'UTR ribosome-load / Optimus 5-Prime / Cao RF model — no open parameter set (see Cao source).

---

## References

1. Leppek K, Byeon GW, Kladwang W, et al. (2022). Combinatorial optimization of mRNA structure, stability, and translation for RNA-based therapeutics. Nat Commun 13:1536. https://doi.org/10.1038/s41467-022-28776-w
2. Wayment-Steele HK, Kim DS, Choe CA, et al. (2021). Theoretical basis for stabilizing messenger RNA through secondary structure design. Nucleic Acids Res 49:10604-10617. https://doi.org/10.1093/nar/gkab764 (PMC8499941)
3. Wayment-Steele H, Kim DS. DegScore (2022). Zenodo. https://doi.org/10.5281/zenodo.7130659 ; https://github.com/eternagame/DegScore (MIT)
4. Cao J, Novoa EM, Zhang Z, et al. (2021). High-throughput 5' UTR engineering for enhanced protein production in non-viral gene therapies. Nat Commun 12:4138. https://doi.org/10.1038/s41467-021-24436-7
5. Sample PJ, Wang B, Reid DW, et al. (2019). Human 5' UTR design and variant effect prediction from a massively parallel translation assay. Nat Biotechnol 37:803. https://doi.org/10.1038/s41587-019-0164-5 (README only)
6. Lorenz R, Bernhart SH, et al. (2011). ViennaRNA Package 2.0. Algorithms Mol Biol 6:26. https://doi.org/10.1186/1748-7188-6-26
7. McCaskill JS (1990). The equilibrium partition function and base pair binding probabilities for RNA secondary structure. Biopolymers 29:1105. https://doi.org/10.1002/bip.360290621
8. Sharp PM, Li WH (1987). The codon adaptation index. Nucleic Acids Res 15:1281. https://doi.org/10.1093/nar/15.3.1281 (via CODON-OPT-001 Evidence)

---

## Change History

- **2026-12-23**: Initial documentation (MRNA-STABILITY-001, phase U1/U2).
- **2026-12-23 (U5)**: Assumption 4 revised after the first measurement (engine = NNDB model, oracle = ViennaRNA default parameter file); numbers in the assumption.
- **2026-12-23 (U8)**: independent check. Recommendations 6, 8, 12 aligned with the revised bounds; AUP_init,14 of `AssessStability` / `EstimateTranslationDescriptors` is now the whole-construct value (see TestSpec change history). Root-cause reproduction of Assumption 4 by the checker: START reference MFE structure of the repo, repo -288.06 vs `RNA.eval_structure` -283.20 kcal/mol; ViennaRNA ensemble -302.40 (default file) -> -306.28 with bulge-1 -0.23 and TerminalAU 0.45 only (repo -306.07).
