# Evidence Artifact: ONCO-NEOFITNESS-001

**Test Unit ID:** ONCO-NEOFITNESS-001
**Algorithm:** Neoantigen fitness model of Luksza et al. (2017): recognition potential A x R, clone fitness F = -max(A x R) over the (inherited) neoantigens of a clone, relative effective population size n(tau) = sum X exp(F tau), the generalised neoantigen aggregation of eq. (6), the alternative aggregations (sum, load), the homogeneous and the average-fitness forms, predicted clone frequencies and the dominant clone after selection (gap-analysis items 50 and 53)
**Date Collected:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use. The model is a cohort-level hypothesis of immune selection under checkpoint blockade (Luksza 2017); it is not validated for the prediction of the response or of the fate of an individual patient's tumour.

Scope split with ONCO-IMMUNOGEN-001 (another subagent, same batch; `docs/Evidence/ONCO-IMMUNOGEN-001-Evidence.md` read on the branch): the **amplitude A** (`MhcAmplitude`, wild-type pseudocount 0.0003), the **TCR-recognition probability R** (`RecognitionProbability` / `Foreignness`, gapless BLOSUM62 alignment, a = 26, k = 4.86936), the anchor-position-2/9 exclusion (`IsAnchorExcluded`) and `BestUngappedAlignment` are defined and tested THERE. This unit does not redefine them: it consumes A, R and the exclusion flag (as numbers, or through its convenience overload that calls those members) and owns everything from the "recognition potential" upward: aggregation within a clone, inheritance along the clone tree, population dynamics, tumour-level scores. The two units were sourced independently; where they overlap (A, R, exclusion rule) this Evidence only re-confirms the formulas against the **authors' original 2017 code**, which ONCO-IMMUNOGEN-001 had not fetched (its Evidence lists "Luksza Supplementary Data 7 and SI (not fetched)").

---

## Online Sources

### S1. Luksza et al. (2017), Nature 551:517-520 - "A neoantigen fitness model predicts tumour response to checkpoint blockade immunotherapy" (author manuscript)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC6137806/ (DOI 10.1038/nature24473); full text XML https://pmc-oa-opendata.s3.amazonaws.com/PMC6137806.1/PMC6137806.1.xml
**Retrieved by:** `curl -A Seqeron-review/1.0` of the PMC HTML (200) and of the PMC open-data XML (200, 203 KB); the XML body was extracted to text with a python ElementTree script and read completely (main text, Methods sections 1-4, Model parameters, Model selection, Data / Code availability, Extended Data legends). nature.com itself answers 303 to an `idp.nature.com` login redirect (unreachable). The PMC licence statement: "This file is available for text mining. It may also be used consistent with the principles of fair use under the copyright law."
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary peer-reviewed paper)

**Key Extracted Points (verbatim; equation numbers as printed, note that the manuscript prints "(6)" twice: once for the general aggregation, once for A = Kd_WT / Kd_MT):**

1. **Population dynamics, main text eq. (1):** "n(tau) = sum_alpha X_alpha exp(F_alpha tau) where F_alpha is the fitness, X_alpha is the initial frequency of clone alpha and tau is a characteristic time scale when predictions are evaluated." and "We compute n(tau), the predicted future effective size of a cancer cell population in a tumor relative to its effective size at the start of therapy."
2. **Methods 1, eqs. (3)-(4):** "The fitness of a cancer cell in a genetic clone alpha is its expected replication rate, i.e. dN_alpha/dtau = F_alpha N_alpha ... the dynamics of its absolute size are therefore given by N(tau) = N_alpha(0) exp(F_alpha tau), and the total cancer cell population size is computed as a sum over its clones N(tau) = sum_alpha N_alpha(0) exp(F_alpha tau)." "we use the evolved relative effective population size n(tau) = N(tau)/N(0) ... We denote the initial frequency of clone alpha as X_alpha = N_alpha(0)/N(0) ... to compute n(tau) we only require estimates of the initial frequencies and fitness values for each clone". => n(tau) = N(tau)/N(0) (ratio form; equal to the printed sum when sum X = 1).
3. **Clone fitness, eq. (2):** "Here, we model the fitness of a given clone alpha by the recognition potential of its dominant neoantigen, F_alpha = -max_{i in Clone alpha}(A_i x R_i), where index i runs over all neoantigens in clone alpha." and Methods 2: "Therefore, the full form of the predicted relative cancer cell population size is given by (5) n(tau) = sum_alpha X_alpha exp[-max_{i in Clone alpha}(A_i x R_i) tau]."
4. **Inheritance:** "The ancestral dependencies between clones determine the mutations and neoantigens inherited by clones from their ancestors (Fig. 1a). Our fitness model assigns to subclones the same or lower fitness than their ancestral clones, depending on whether they acquired new dominant neoantigens."
5. **General aggregation, eq. (6) (first use):** "n(tau, beta) = sum_alpha X_alpha exp[ sum_{i in Clone alpha} (exp(-beta f_i) / Z(beta)) f_i tau ], where f_i = -A_i x R_i and Z(beta) = sum_{i in Clone alpha} exp(-beta f_i). In addition to equation (5), which corresponds to the limit beta -> infinity, we show the case where beta = 0 (uniform summation over all neoantigens, Extended Data Table 1)." "Taking the highest score within a clone as in equation (5) is consistent with notions of immunodominance - that a relatively small set of antigens drive the immune response." (Corner case C2: with beta = 0 the printed weights exp(-beta f)/Z are 1/m, i.e. the MEAN of the f_i, while the sentence says "uniform summation"; eq. (16) below is the SUM.)
6. **Recognition potential:** "Our model associates each neoantigen with a fitness cost, which we term the recognition potential of a neoantigen ... defined by two components. The first is the amplitude A ... The second is the probability R that a presented neoantigen will be recognized by the TCR repertoire. For a given neoantigen their product defines its recognition potential, A x R."
7. **Amplitude, eqs. (6)-(8):** "A = (P_U^WT / P_B^WT) x (P_B^MT / P_U^MT) ... Assuming similar concentrations for mutant and wildtype peptides, the amplitude is the ratio of wildtype to mutant dissociation constants, A = Kd_WT / Kd_MT." Pseudocount: "(P_u + eps)/(P_b + eps)"; "A ~ (Kd_WT / Kd_MT) x 1 / (1 + (eps/[L]) x Kd_WT)"; "eps/[L] is therefore chosen to be 0.0003 ~ 1/3687 across datasets." "all mutant peptide sequences considered as neoantigens meet a standard 500 nM cutoff for their affinities"; "As the affinity is always less than 500 nM for the mutant peptide this correction is only relevant for the wildtype peptides." (Defined and tested in ONCO-IMMUNOGEN-001.)
8. **TCR recognition, eqs. (9)-(10):** "R = Z(k)^-1 sum_{e in IEDB} exp[-k(a - |s,e|)] ... Z(k) = 1 + sum_{e in IEDB} exp[-k(a - |s,e|)] ... a gapless alignment between the two sequences with a BLOSUM62 amino-acid similarity matrix"; "The parameters which give consistently informative predictions across all three datasets are a = 26 and k = 4.87." Main text: "recognition probability dropping below 0.01 for score 25 and reaching above 0.99 at score 27". (Defined and tested in ONCO-IMMUNOGEN-001; the single-epitope values 0.0076198 / 0.5 / 0.9923802 for score 25 / 26 / 27 at k = 4.86936 are exactly the R values printed in Supplementary Data 4, see S4.)
9. **Time scale:** "The tau parameter is set to 0.09, meaning clones with amplitudes larger than 11.1 are, on average, suppressed at prediction time." (1 / 0.09 = 11.11: with R = 1 and A = 1/tau, F tau = -1.)
10. **Anchor exclusion:** "We observe computational predictions of MHC affinities for wildtype peptides with non-hydrophobic anchor residues led to non-informative amplitudes. Hence, neoantigens with mutations generated from non-hydrophobic wildtype residues at positions 2 and 9 are excluded." (Life Sciences Reporting Summary, S2: "We exclude neoantigens with mutations on position 2 and 9 and a non hydrophobic wildtype residue at this positions from contributing to the fitness model calculation.")
11. **Multiple trees:** "We compute the predicted relative size of a cancer population, n(tau), as an averaged prediction over the 5 trees with the highest likelihood score, weighting their contribution proportionally to their likelihood."
12. **Alternative models, Methods 4:** (12) F = -max A; (13) F = -max R; (14), (15) with Kd_WT / 1/Kd_MT alone; "(16) F_alpha = -sum_{i in Clone alpha} A_i x R_i" (total effect of all neoantigens, "the limit case of beta = 0"); "(17) F_alpha = -L_alpha, where L_alpha is the number of neoantigens in clone alpha, referred to as the neoantigen load of clone alpha"; "(18) n(tau) = exp[F tau], where F is the fitness of the homogenous tumor" (strictly clonal, all neoantigens in one clone at frequency 1); "(19) <F> = sum_alpha X_alpha F_alpha, as a predictive marker ... For the purpose of patient ranking, it is equivalent to n(tau) at infinitesimally small values of the time parameter tau."
13. **Parameter training (not implemented):** a, k, tau chosen by maximising log-rank scores; consistent set a = 26, k = 4.87, tau = 0.09; "Only the full neoantigen fitness model meets these criteria." Survival split by the median of n(tau) within a cohort.
14. **Data and code availability:** "Custom script examples for computation of neoantigen fitness cost are included as Supplementary Data 7. Additional custom code will be made available upon reasonable request." The sets of IEDB sequences are Supplementary Data 5 (positive T-cell assays, used; negative set tested and found worse).
15. **IEDB set:** "linear epitopes from human infectious diseases that are positively recognized by T-cells after class I MHC presentation"; "The set we used in our analysis contained 2552 unique epitopes (SI)"; subsampling the set lowers predictive power monotonically; the alternative negative-assay set (4657 sequences) did not give consistent predictions.

### S2. Supplementary Information and Life Sciences Reporting Summary of Luksza 2017

**URL:** https://static-content.springer.com/esm/art%3A10.1038%2Fnature24473/MediaObjects/41586_2017_BFnature24473_MOESM1_ESM.pdf (reporting summary, 87 KB, sha256 5f6aba30...) and `..._MOESM2_ESM.pdf` (Supplementary Information, 442 KB, sha256 d578f087...)
**Retrieved by:** `curl -A Seqeron-review/1.0` (200), `pdftotext -layout`, read completely.
**Accessed:** 2026-12-23
**Authority rank:** 1 (supplement of the primary paper)

**Key Extracted Points:**

1. **Software (reporting summary):** "Sequence alignments were performed with blastp and alignment scores were evaluated with Biopython Bio.paiwise2 package. Custom script examples for computation of neoantigen fitness cost are included as Supplementary Data 7."
2. **SI "Sequence alignments":** "We use BLAST and a blastp program with BLOSUM62 matrix and a strong gap penalty -11 to prevent gapped alignments. The gap extension cost is set to the default value -1. We do not impose any threshold on alignment E-values and consider all alignments. Alignment scores for these identified alignments are then computed with Biopython Bio.paiwise2 package." (BLAST is the candidate generator of the reference implementation; the paper's definition is the gapless alignment score, see C1.)
3. **Neoantigen definition (SI):** nonamers from NASeek / NetMHC 3.4 for the patient's HLA type; "All nonamers with inferred affinities below 500 nM are defined as neoantigens."
4. **Clonal trees (SI):** reconstructed with PhyloWGS from exome mutation reads and FACETS copy numbers; top 5 trees per tumour; clone frequencies X_alpha are inputs of this unit, not computed.
5. **Epitope set (SI):** "linear epitopes from human infectious diseases studies presented by class I MHC molecules for which there were positive T cell assays ... we included both lists as Supplementary Data."
6. **Human-proteome check (SI):** 92-93% of neoantigens map as expected (WT exact, MT one mismatch); "the remainder largely emanating from gene families with many paralogs" (relevant to NEO-SELF-001, not here).

### S3. Luksza 2017 Supplementary Data 7 - the AUTHORS' ORIGINAL CODE (reference implementation, oracle of this unit)

**URL:** https://static-content.springer.com/esm/art%3A10.1038%2Fnature24473/MediaObjects/41586_2017_BFnature24473_MOESM9_ESM.zip (12.3 MB; sha256 `49c7ec84354f5085f725aafda97b64820bc43f1f012ac18b5752ff7e582b5590`, md5 `a37842919ea4f6e0734de7c2f3ec9bea`) containing `SupplementaryDataFile7/{run.sh, src/main.py, src/Neoantigen.py, src/Aligner.py, InputData/iedb.fasta, InputData/neoantigens_{VanAllen,Snyder,Rizvi}.txt, InputData/neoantigen_alignments_*/ (precomputed blastp XML, BLASTP 2.2.30+), Output/neoantigen_fitness_*.txt (the authors' results)}`.
**Retrieved by:** `curl -A Seqeron-review/1.0` (200). The three source files (python 2) were read completely and **executed**: unchanged logic, 5 textual compatibility patches (python 2 -> 3, `Bio.SubsMat` replaced by a BLOSUM62 dict from Biopython 1.89) applied to a temporary copy; the full list is `PATCHES` in the oracle script. No licence file ships with the code; it is therefore NOT committed (only numeric outputs on synthetic input are).
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation by the model's authors; its output files are the published results)

**Key Extracted Points (verbatim facts of the code):**

1. `run.sh`: `a=26.` `k=4.86936`; per cohort `python src/main.py <neoantigens.txt> <alignment dir> $a $k <out>`; the blastp command printed in its comment: `blastp -query <...fasta> -db InputData/iedb.fasta -outfmt 5 -evalue 100000000 -gapopen 11 -gapextend 1 > <...xml>`.
2. `Neoantigen`: `WEPS=0.0003`, `L = M = W = 1.` (concentrations), `HYDROPHOBIC_RESIDUES="AILMFWYV"`, `WEIRD_RESIDUES="CGP"`. `correctWT()`: `prb = W/(W+kd); pru = kd/(W+kd); prb += eps; pru += eps; z = 1+2*eps; prb/=z; pru/=z; return pru/prb` (kd = wild-type Kd). `setA()`: `A = M / kD * correctWT()` with kD = mutant Kd (NO pseudocount on the mutant side). So A = (1/Kd_MT) x (Kd_WT/(1+Kd_WT) + 0.0003) / (1/(1+Kd_WT) + 0.0003) - the exact form of paper eq. (8), which is its approximation (relative difference <= 3e-4 for Kd_WT <= 5e4, ONCO-IMMUNOGEN-001 Evidence).
3. `getWeight()`: `w = 1; if self.residueChange[0] != "H" and (self.position == 2 or self.position == 9): w = 0`. `position` = 1-based index of the first mismatch between WT and mutant 9-mer. `main.py`: `fitnessCost = A*R*w`; the output column `Excluded` = `1-w`, `NeoantigenRecognitionPotential` = A x R x w. Neoantigen lines whose mutant score (column 8) is "NA" are skipped.
4. `Aligner.readAllBlastAlignments`: only query records whose id field 2 is `MUT`; for every BLAST hit and every HSP: `if not "-" in hsp.query and not "-" in hsp.sbjct:` (gapped HSPs are DISCARDED) `al = pairwise2.align.localds(hsp.query, hsp.sbjct, blosum62, -11, -1)`; `self.alignments[nid][species] = al[0]` with `species = " ".join(str(alignment).split()[1:-3])` (the hit title incl. epitope id: unique per epitope in this data; a later HSP of the same hit OVERWRITES an earlier one).
5. `Aligner.computeR(a=26, k=4.86936)`: `bindingEnergies = [-k*(a - score) for each aligned epitope]; lZ = logSum(bindingEnergies + [0]); lGb = logSum(bindingEnergies); R = exp(lGb - lZ)`; `getR(i)` returns 0. for a neoantigen without any recorded alignment; `logSum` is the max-shifted log-sum-exp.
6. `Neoantigen.residueChangeClass(res1, res2)`: the first branch tests `res2 in WEIRD_RESIDUES` instead of `res1` (a typo: the label's first letter is "W" when the mutant residue is C/G/P instead of when the wild-type residue is); it never changes the weight (only `residueChange[0] != "H"` is used) (C4).
7. The code contains **no clone-tree, no n(tau), no fitness-per-clone code**: those are the paper's equations (S1) and the published table S4.
8. **Reproduction of the published run:** the patched code run on three real patients (Pat02, Pat19, Pat62; 1870 neoantigens) with the shipped XML reproduces the shipped `Output/neoantigen_fitness_VanAllen.txt` columns A, R and NeoantigenRecognitionPotential with maximum relative difference **4.8e-12** (the files store 12 significant digits) and identical Excluded / position / peptides (oracle `--verify-published`; value stored in the corpus `meta` row).

### S4. Luksza 2017 Supplementary Data 4 - published per-neoantigen and per-clone results (truth set)

**URL:** https://static-content.springer.com/esm/art%3A10.1038%2Fnature24473/MediaObjects/41586_2017_BFnature24473_MOESM6_ESM.xlsx (24.4 MB, sha256 `b54263be91181b135425db75fdf4e9fe039f821767031d1eea4e9ca4bbf38a26`); inputs of the pipeline: `..._MOESM4_ESM.xlsx` (neoantigens, Kd), `..._MOESM5_ESM.xlsx` (survival)
**Retrieved by:** `curl` (200) + openpyxl read-only; column set: Sample, Clone, Neoantigen, NeoantigenID, Gene, peptides, Inclusive clone frequency, Exclusive clone frequency (Xa), position, residue change type, HLA, kDMT, kDWT, A, R, IEDB epitope fields, Maximum alignment score, aligned strings, **Recognition potential, Clone fitness**.
**Accessed:** 2026-12-23
**Authority rank:** 1 (published supplementary table of the primary paper)

**Key Extracted Points (checked by the oracle on EVERY row, nothing of it committed - patient-derived):**

1. **Clone fitness rule:** for all 428 + 208 + 138 = 774 clones of the three cohorts (80 625 + 56 966 + 8 812 neoantigen rows) the printed "Clone fitness" equals **-max(Recognition potential) over the rows of the clone with maximum absolute difference 0.0** (no tolerance needed).
2. **Recognition potential = A x R x w:** printed potential equals A x R to relative 1e-9 for all non-zero rows; zero where the anchor rule excludes the neoantigen (e.g. a position-9 S->F mutant with R = 0.99994, A = 34.2 has potential 0).
3. **Inheritance is visible in the table:** neoantigens of ancestors are listed again under their descendant clones (Van Allen cohort: 22 799 of 30 564 distinct neoantigen ids appear under more than one clone); for Pat19 the neoantigen set of clone 3 contains that of clone 2 which contains that of clone 1, while clone 4 contains clone 1 only. Exclusive frequencies: X(root) = inclusive(root) - sum inclusive(children), e.g. 1 - (0.5177 + 0.2451) = 0.2372 (tree 1 -> {2, 4}, 2 -> {3}).
4. **Frequencies of clones without neoantigens are absent:** the sum of the exclusive frequencies listed per tumour is below 1 for many tumours (Van Allen cohort: maximum deficit 0.78 over 103 tumours): the clones with no neoantigen (fitness 0, not listed) carry the rest. n(tau) therefore needs those clones with an empty neoantigen list (C5).
5. **Constants:** the printed R values 0.00761977109418, 0.5 and 0.992380228906 are the single-epitope values at alignment score 25, 26, 27 for a = 26, k = 4.86936 (k = 4.87 would give 0.9923850669 for score 27, i.e. the printed digits identify k = 4.86936); amplitude example: Kd_MT 79, Kd_WT 14277 -> A = 34.2157965023 = the exact pseudocount form of S3.2.

### S5. Luksza 2017 Supplementary Data 5 - IEDB epitope sets

**URL:** `..._MOESM7_ESM.zip` (106 KB; sha256 0b9e66e0...): `IEDB_positive_T-cell_assays.fasta` (2558 records), `IEDB_negative_T-cell_assays.fasta` (4137); and `iedb.fasta` of Supplementary Data 7 (2558 records, identical header format `>id|protein|accession|organism|taxid`, all 2558 headers, ids and sequences distinct, lengths 8-142, median 9).
**Accessed:** 2026-12-23. **Rank:** 1/3 (data of the paper). **Licence of the records:** IEDB data "within the public domain, free of all copyright restrictions ... This work is licensed under a Creative Commons Attribution 4.0 International License ... Users ... are simply asked to cite the IEDB" (IEDB CoreTrustSeal application, R2: https://discuss.iedb.org/t/iedb-coretrustseal-approved-application/205, opened via WebFetch 2026-12-23, rank 2). A seeded subset of 154 records (id + sequence) is committed with attribution; the full set is caller-supplied.

### S6. LukszaLab/NeoantigenEditing (Sethna, Luksza et al. 2022, Nature 606:389) - read, NOT used as parameter or oracle source

**URL:** https://github.com/LukszaLab/NeoantigenEditing (raw.githubusercontent.com `main`: README.md, ACRRI_TERMS_OF_USE, Dockerfile, EpitopeDistance.py, align_neoantigens_to_IEDB.py, compute_fitness.py, predictions_clones.py, predictions_aggregated_loglikelihood_scores.py, data/epitope_distance_model_parameters.json, data/fitness_weights.txt)
**Retrieved by:** `curl` of the raw files (200) and WebFetch of the repository page. **Rank:** 3.
**Why not used:** the repository's `ACRRI_TERMS_OF_USE` (8.4 KB, read completely) allow "personal for academic research and noncommercial purposes only", forbid use "towards the performance of a commercial service", "research use in a commercial setting", "use ... for patient care" and "generation of reports in a medical, laboratory, hospital or other patient care setting", and state "You may not otherwise redistribute or share the Content with any third party ... without the express written permission of MSK" and "You may not publish the Content in any capacity". That is incompatible with committing parameters, data or derived code in this library. Therefore: no code, no number (the 2022 constants a = 22.9, k = 1, w = 0.224, the cross-reactivity matrix `M_ab`, `d_i`, the per-tumour Sigma weights) of the 2022 model is used or recorded; the 2022 extension of the model (neoantigen quality Q = (w logC + (1-w) logA) R, driver-gene term, per-tumour fitted weights, epitope-distance cross-reactivity) is **not implemented** (LIMITATIONS proposal below). The 2022 paper itself (nature.com, 303 login redirect) was not opened. The arithmetic shared with 2017 (frequencies after selection x exp(F) / Z) follows from eqs. (3)-(4) of S1 and does not depend on it.

---

## Documented Corner Cases and Failure Modes

### From Luksza 2017 and its original code

1. **C1 - BLAST candidate generation vs the gapless definition.** The paper defines |s,e| as the gapless BLOSUM62 alignment score; the reference computes it through blastp (two-hit seeding, e-value 1e8) + local rescoring of the gap-free HSPs. A neoantigen / epitope pair whose seeds fail the two-hit rule is missed (R can be 0 where the exhaustive R is 1), a hit whose reported HSP is gapped is dropped, and for a hit with several HSPs the LAST (lowest-scoring) one is kept. Measured here (blastp 2.12.0+, 66 synthetic neoantigens x 154 epitopes): 47 of 66 neoantigens agree with the exhaustive gapless R to relative 1e-9, 19 diverge (maximum absolute difference 0.99999999999979: exhaustive 1.0 / original 0.0 for a mutant with best gapless score 32). The library implements the paper's exhaustive gapless definition (as ONCO-IMMUNOGEN-001); the oracle row stores both values and a flag `original_complete`.
2. **C2 - eq. (6) at beta = 0 is the mean, eq. (16) is the sum.** The printed weights exp(-beta f)/Z(beta) sum to 1, so beta = 0 gives the arithmetic mean of f_i while the text calls it "uniform summation" and eq. (16) is -sum A R. Both are implemented separately (`SoftWeighted` with beta, `SumRecognitionPotential`); the beta -> infinity limit equals the max model (eq. 2).
3. **C3 - clone without neoantigens.** The max over an empty set is undefined in eq. (2); S4.4 shows the published table omits those clones and their fitness is not printed. ASSUMPTION A1 (F = 0).
4. **C4 - residue class label typo** in `residueChangeClass` (S3.6): the exclusion rule is the documented one (wild-type residue not in AILMFWYV at position 2 or 9, classes N and W alike); the typo is not reproduced.
5. **C5 - frequencies need not sum to 1** in the published table (S4.4); n(tau) = N(tau)/N(0) is therefore computed in the ratio form (S1.2), which equals eq. (1) for sum X = 1.
6. **C6 - mutant Kd.** The code divides by the mutant Kd with no guard; Kd_MT <= 0 gives a division by zero or a negative amplitude. The paper's neoantigens have Kd_MT < 500 nM (S1.7); the library rejects non-positive Kd.
7. **C7 - overflow.** exp(F tau) with F = -1465 or amplitudes of 1e5 under tau = 0.09 underflows to 0 harmlessly; the softmax of eq. (6) needs a max-shifted exponent (oracle uses it; the authors' `logSum` does the same for R).
8. **C8 - non-nonamer neoantigens.** The authors' pipeline uses nonamers only (position rule `range(0, 9)`); the library takes the exclusion flag as input (computed by ONCO-IMMUNOGEN-001 for any length) and does not assume 9.
9. **C9 - model scope.** n(tau) ranks tumours in a cohort split at the median; thresholds in absolute terms are not published for individual patients; the analysis is a retrospective cohort association (log-rank), not a validated clinical predictor (S1.13).

---

## Test Datasets

### Dataset: `TestData/NeoantigenFitness/luksza2017_fitness_oracle.jsonl.gz` (12-14 KB; produced by `tools/review/oracles/B31/neo_fitness_oracle.py`)

**Source:** the authors' original code (S3) run unchanged (5 compatibility patches) on SYNTHETIC neoantigens (seeded `random.Random(31)`, nothing patient-derived) against `blastp` 2.12.0+ output (the command of the authors' `run.sh`) over a seeded 154-record subset of the authors' IEDB epitope list (IEDB records, CC BY 4.0); clone-level rows are the paper's equations (S1) evaluated in plain python, independent of the C# code.

| Row kind | Count | Fields |
|---|---|---|
| `meta` | 1 | tool versions, sha256 of the supplement, a = 26, k = 4.86936, tau = 0.09, eps = 0.0003, patch list, `shim_vs_shipped_output` (1870 real neoantigens, max rel diff 4.8e-12), `published_supp4_clone_fitness_rule` (774 clones, max abs diff 0.0), synthetic summary |
| `epitope` | 154 | IEDB id, sequence (lengths 8-142) |
| `neoantigen` | 66 | mutant / wild-type 9-mer, Kd_MT, Kd_WT (nM), 1-based position, `excluded`, `weight`, `A` (original code), `R_original` (original code, BLAST candidates), `R_gapless_exhaustive` (independent exhaustive gapless score + partition function), `potential` = A x R_exh x w, `potential_original`, `best_gapless_score`, `original_complete`, the original's (typo-affected) residue class label. Categories: 8 `exact` (epitope-identical 9-mer, R = 1), 12 `sub1`, 12 `sub2`, 12 `sub3` (substitutions of an epitope window), 10 `random`, 12 `designed` (one epitope-identical mutant, wild types chosen for every anchor-exclusion case: pos 2 wt A, I (kept), D, G, P, C (excluded); pos 9 wt L (kept), K, S (excluded); pos 5, 1, 8) |
| `tumor` | 10 | clone tree (id, parent, exclusive frequency X, own neoantigens as amplitude / R / excluded drawn from the oracle's own neoantigen rows), tau list, beta list, and per tau the expected result of models `max`, `sum`, `load`, `softmax_<beta>`: per-clone fitness F (with inheritance), n(tau), <F>, predicted clone frequencies, dominant clone |

Tumours: `homogeneous-1-over-tau`, `two-clones-hand`, `chain-inheritance`, `branching-with-neutral-branch` (a clone with no neoantigen, a sibling branch), `unnormalised-frequencies` (sum X = 0.5), `excluded-and-zero-R` (an anchor-excluded neoantigen with A = 50, an R = 0 neoantigen, a mixed clone), `random-tree-1..4` (3-8 clones, up to 3 neoantigens per clone, some clones empty).

**Validation of the oracle itself:** (a) A of every row recomputed independently in python from Kd and the pseudocount = original code value to 1e-9 relative (assertion in the script); (b) the exclusion weight recomputed independently = original `Excluded` (assertion); (c) shim fidelity on real data (S3.8); (d) clone-fitness rule on all 774 published clones (S4.1); (e) second run of the script reproduces every row byte-for-byte except `meta` when `--verify-published` is omitted.

### Hand-computed worked examples (written out; every one is also a corpus or unit-test row)

| # | Quantity | Computation | Value |
|---|---|---|---|
| H1 | R of one epitope at alignment score s | R = 1 / (1 + exp(-k(s - a))), k = 4.86936, a = 26 | s = 25: 0.0076197710941837; s = 26: 0.5; s = 27: 0.9923802289058163 (published R values, S4.5) |
| H2 | Two epitopes with score 26 | sum exp(0) = 2, R = 2 / 3 | 0.6666666666666666 |
| H3 | Amplitude, Kd_MT = 12, Kd_WT = 3000 | (1/12) x (3000/3001 + 0.0003) / (1/3001 + 0.0003) | 131.59765563332104 (corpus row 55; paper eq. (8) approximation 131.5789 differs by 1.4e-4 relative) |
| H4 | Homogeneous tumour, potential = 1/tau | F tau = -1, n = exp(-1) | 0.36787944117144233 ("amplitudes larger than 11.1 are suppressed", S1.9) |
| H5 | Two independent clones X = (0.6, 0.4), potentials (1/0.09, none), tau = 0.09 | n = 0.6 e^-1 + 0.4 | 0.6207276647028654; <F> = -6.666...; predicted frequencies 0.6 e^-1 / n = 0.3555950173551955 and 0.6444049826448045 (the dominant clone changes from clone 1 at tau = 0, X = 0.6, to clone 2) |
| H6 | Jensen bound | n(tau) >= exp(tau <F>) | 0.62073 >= exp(-0.6) = 0.54881 |
| H7 | Aggregations of potentials q = (1, 3) | max: -3; sum (16): -4; load (17): -2; eq. (6): beta = 0: -2 (mean), beta = 1: -(1 e^1 + 3 e^3)/(e^1 + e^3) = -2.7615941559557653, beta = 5: -2.999909204262595 -> -3 | as listed |
| H8 | Unnormalised X = (0.2, 0.3), F = (f1, f2) | n = (0.2 e^{f1 tau} + 0.3 e^{f2 tau}) / 0.5 | ratio form |

---

## Assumptions

1. **ASSUMPTION A1: empty neoantigen set -> F = 0.** Eq. (2) is undefined for a clone with no neoantigen in it or in its ancestors; no source states the value. F = 0 (no recognition cost, n contribution X) is the only value consistent with the model (the cost is the recognition potential, absent here) and with the published table, which omits those clones (S4.4). Risk: low; tested as a stated convention (S-test), not claimed as published.
2. **ASSUMPTION A2: a clone list may contain several roots (a forest), and ties for the dominant clone are broken by input order.** The paper's trees have one root (PhyloWGS) but no rule forbids more; no source defines the dominant-clone tie. Convention only; the unambiguous cases carry the MUST tests.
3. **ASSUMPTION A3: the "likelihood" weights of the five trees are the caller's non-negative numbers, normalised to sum 1** (S1.11 says "proportionally to their likelihood"; whether the paper's score is a likelihood or a log-likelihood is not stated in the text read). The library takes weights as given.
4. **ASSUMPTION A4: the dominant clone is the clone with the largest predicted frequency x_alpha(tau) = X_alpha exp(F_alpha tau) / sum**. This is a derivation from eqs. (3)-(4) (frequency of N_alpha(tau) in N(tau)), not a printed definition of "dominant clone" ("dominant neoantigen" is printed, S1.3; the 2017 paper has no predicted-frequency figure).

5. **ASSUMPTION A5: the load model (eq. 17) counts the clone's neoantigens that are not anchor-excluded.** S1.12 prints "number of neoantigens in clone alpha"; S1.10 removes excluded neoantigens from the model calculation; the combination is not printed. A neoantigen with R = 0 (no epitope alignment) still counts. Alternative models (12)-(17) were only comparators in the paper (S1.13), so the risk is low.

Zero further assumptions: every constant (a = 26, k = 4.86936 / 4.87, tau = 0.09, eps/[L] = 0.0003, 500 nM, AILMFWYV, positions 2 and 9) is from S1 / S3.

---

## Recommendations for Test Coverage

1. **MUST Test:** `ComputeCloneFitness` (max) = -max(A x R x w) and equals the oracle per-clone F on every `tumor` row (own + ancestors' neoantigens) - Evidence: S1.3-S1.4, S4.1 (774 published clones, difference 0.0).
2. **MUST Test:** `EvaluateTumor` n(tau) and <F> equal the oracle for models max / sum / load / softmax on all 10 tumours and every listed tau (tolerance 1e-12 relative: closed-form arithmetic) - Evidence: S1.1-S1.5, S1.12; H4-H8.
3. **MUST Test:** hand examples H4 (e^-1), H5 (0.6207276647, 0.3555950174), H6 (Jensen), H7 (aggregations) - Evidence: S1, written out above.
4. **MUST Test:** inheritance: child fitness <= parent fitness under the max model, and a neoantigen of a grandparent counts for the grandchild (chain tumour) - Evidence: S1.4, S4.3.
5. **MUST Test:** recognition potential of the 66 oracle neoantigens: `ComputeRecognitionPotential(A, R_exhaustive, excluded)` equals `potential` (A from the original code, R exhaustive, w); excluded rows give exactly 0 - Evidence: S1.6, S1.10, S3.2-S3.3, S4.2.
6. **MUST Test:** n(0) = 1 for any tree; n(tau) = 1 for all tau when every F = 0; for the homogeneous tumour n = exp(F tau) (eq. 18) - Evidence: S1.1, S1.12.
7. **MUST Test:** the soft-weighted aggregation tends to the max model for large beta (beta = 10 within 1e-6 of max on chain-inheritance, oracle row) and equals the plain mean at beta = 0 (H7); the sum model equals -sum (eq. 16) and the load model -count (eq. 17) - Evidence: S1.5, S1.12, C2.
8. **MUST Test:** predicted clone frequencies sum to 1, equal X at tau = 0, equal the oracle values; the dominant clone of `two-clones-hand` is clone 1 at tau = 0 and clone 2 at tau = 0.09 - Evidence: S1.2 (derived), H5, A4.
9. **MUST Test:** input contract: null lists, empty clone list, negative or non-finite frequency, sum X = 0, unknown parent id, duplicate clone id, cycle, tau < 0 or non-finite, beta < 0 or non-finite, amplitude < 0, R outside [0, 1], Kd <= 0 in the convenience overload -> exceptions (ArgumentException family) - Evidence: C6, definition domain of the equations.
10. **MUST Test:** published constants: `AlignmentMidpoint` 26, `AlignmentSteepness` 4.86936, `TimeScale` 0.09, `WildTypePseudocount` 0.0003, `MaxMutantKdNm` 500 - Evidence: S1.7-S1.9, S3.1-S3.2.
11. **SHOULD Test:** `AverageOverTrees` with weights (likelihood-proportional) equals the weighted mean; equal weights give the plain mean; zero total weight throws - Evidence: S1.11, A3.
12. **SHOULD Test:** unnormalised frequencies (sum X = 0.5) give the ratio form and are invariant under scaling all X by a constant - Evidence: S1.2, C5.
13. **SHOULD Test:** empty neoantigen list -> F = 0 and a neutral branch keeps n contribution X - Evidence: A1, C3 (stated convention).
14. **SHOULD Test:** monotonicity: adding a neoantigen to a clone never raises F (max, sum, load); raising tau lowers n for F <= 0; softmax F is non-increasing in beta between -mean and -max - Evidence: definitions of eqs. (2), (6), (16), (17).
15. **SHOULD Test:** inclusive frequency (own + all descendants) of the root equals sum X; of a leaf equals its X - Evidence: S4.3 (arithmetic).
16. **SHOULD Test:** potentials spanning 1e-15 .. 1e3 and F = -1465 do not produce NaN / overflow (exp underflows to 0; softmax shift) - Evidence: C7.
17. **COULD Test:** hand-off package (owner's machine): reproduce Supplementary Data 4 (the 774 clone fitness values from the A x R x w column; the n(tau = 0.09) per tumour from the frequency columns) with the xlsx supplied by path - Evidence: S4; data is patient-derived, not committed.
18. **COULD Test:** `ScoreNeoantigen` convenience overload end to end on the 47 `original_complete` neoantigens: A, R, w and potential equal the ORIGINAL code's values (relative 1e-9) for the 154 corpus epitopes - Evidence: S3.2-S3.5 (requires ONCO-IMMUNOGEN-001 types; WAITING ON that unit for implementation order).
19. **COULD Test:** divergence documentation test: for the 19 `original_complete == false` rows the exhaustive R is >= the original R (BLAST can only miss epitopes) - Evidence: C1 (property of the data).

---

## LIMITATIONS.md proposal (text for the lead; research-grade, alpha, not for clinical or diagnostic use)

> **ONCO-NEOFITNESS-001 - neoantigen fitness model (Luksza 2017).** (1) Implements the 2017 model only (recognition potential A x R, clone fitness -max, n(tau), alternatives of Methods eqs. 6, 16-19). The 2022 extension (neoantigen quality with the epitope cross-reactivity distance, driver-gene term, per-tumour fitted weights; Sethna, Luksza et al., Nature 606:389) is not implemented: its reference code and data are published under terms (MSK ACRRI Terms of Use) that restrict use to non-commercial academic research and forbid redistribution and clinical use. (2) The parameters a = 26, k = 4.86936 (paper text: 4.87) and tau = 0.09 were trained by the authors on three checkpoint-blockade cohorts (two melanoma anti-CTLA-4, one lung anti-PD-1) with NetMHC 3.4 affinities and a 2552-epitope IEDB set; they are not re-trained here and transfer to other predictors (MHCflurry), epitope sets and settings only approximately. (3) Clone frequencies and the clone tree (PhyloWGS / FACETS in the paper), Kd values and the IEDB epitope set are caller-supplied; none is bundled (a 154-record IEDB subset is used only in tests). (4) n(tau) ranks tumours inside a cohort; the paper gives no absolute decision threshold and the association with survival was shown retrospectively on 3 small cohorts: it is not a validated predictor for an individual patient. (5) R uses the exact gapless alignment (as the paper defines it), not BLAST's seeded heuristic of the authors' code: the values equal the reference where BLAST finds all relevant epitopes and are larger where BLAST misses a hit (measured: 19 of 66 synthetic neoantigens differ).

---

## References

1. Luksza M, Riaz N, Makarov V, Balachandran VP, Hellmann MD, Solovyov A, Rizvi NA, Merghoub T, Levine AJ, Chan TA, Wolchok JD, Greenbaum BD (2017). A neoantigen fitness model predicts tumour response to checkpoint blockade immunotherapy. Nature 551:517-520. https://doi.org/10.1038/nature24473 (author manuscript https://pmc.ncbi.nlm.nih.gov/articles/PMC6137806/)
2. Luksza et al. (2017) Supplementary Information and Life Sciences Reporting Summary. https://static-content.springer.com/esm/art%3A10.1038%2Fnature24473/MediaObjects/41586_2017_BFnature24473_MOESM2_ESM.pdf (and `_MOESM1_ESM.pdf`)
3. Luksza et al. (2017) Supplementary Data 7, original code and example data. https://static-content.springer.com/esm/art%3A10.1038%2Fnature24473/MediaObjects/41586_2017_BFnature24473_MOESM9_ESM.zip
4. Luksza et al. (2017) Supplementary Data 4 (A, R, recognition potential, clone fitness), `_MOESM6_ESM.xlsx`; Supplementary Data 5 (IEDB sets), `_MOESM7_ESM.zip`; Supplementary Data 2 (neoantigen inputs), `_MOESM4_ESM.xlsx` (same base URL).
5. Sethna Z, Luksza M, et al. (2022). Neoantigen quality predicts immunoediting in survivors of pancreatic cancer. Nature 606:389. https://doi.org/10.1038/s41586-022-04735-9 ; repository (read, terms of use prevent use) https://github.com/LukszaLab/NeoantigenEditing
6. IEDB (data licence statement). https://discuss.iedb.org/t/iedb-coretrustseal-approved-application/205 ; Vita R et al. (2019) The Immune Epitope Database (IEDB): 2018 update. Nucleic Acids Res 47:D339. https://doi.org/10.1093/nar/gky1006
7. Camacho C et al. (2009) BLAST+: architecture and applications. BMC Bioinformatics 10:421. https://doi.org/10.1186/1471-2105-10-421 (blastp 2.12.0+ from apt `ncbi-blast+` 2.12.0+ds-4build2); Cock PJA et al. (2009) Biopython. Bioinformatics 25:1422. https://doi.org/10.1093/bioinformatics/btp163 (version 1.89)
8. Henikoff S, Henikoff JG (1992) Amino acid substitution matrices from protein blocks (BLOSUM62). PNAS 89:10915. https://doi.org/10.1073/pnas.89.22.10915

---

## Change History

- **2026-12-23**: Initial documentation (ONCO-NEOFITNESS-001, batch B31, phases U1-U3). Sources opened: S1-S6 above. Not reachable: nature.com article pages (303 login redirect) for both Luksza papers; Sethna/Luksza 2022 full text (paywall, only the repository was read).
