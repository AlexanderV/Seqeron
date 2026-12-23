# Evidence Artifact: ONCO-IMMUNOGEN-001

**Test Unit ID:** ONCO-IMMUNOGEN-001
**Algorithm:** Neoepitope immunogenicity features: differential agretopicity (DAI / agretopicity / MHC amplitude), foreignness (TCR-recognition probability from alignment to known pathogen epitopes), dissimilarity to the self-proteome, kernel similarity to the wild-type peptide, anchor rule, and the published threshold combinations
**Date Collected:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use. This unit computes features only; the clone-fitness model of Luksza 2017/2022 belongs to ONCO-NEOFITNESS-001 (it reuses `RecognitionProbability` and `MhcAmplitude` of this unit). No neural network is shipped (ROADMAP: DeepImmuno / BigMHC are inspiration only).

Correction of the checklist row: the row cites "Richman 2019" for pathogen similarity. Richman et al. 2019 (Cell Syst 9:375) is **dissimilarity to the self-proteome**, plus an "IEDB score" that is Luksza's R. Pathogen similarity is Luksza 2017 (R), reused as "foreignness" by Wells 2020 (TESLA). "Bjerregaard 2017" is the kernel self-similarity of a neopeptide to its wild-type counterpart, not a proteome search.

---

## Online Sources (all opened in this session; the last column says what was actually read)

### S1. Duan et al. (2014), J Exp Med 211(11):2231 - differential agretopicity index (DAI)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC4203949 (DOI 10.1084/jem.20141308)
**Retrieved by:** WebSearch -> WebFetch of the PMC full text (first 100 000 of 127 774 characters read; Discussion, Results, Table 5).
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. **Definition:** the DAI is "the numerical difference between the NetMHC scores of the mutated epitope and its unmutated counterpart" (Discussion). It is a **difference of predictor scores**, mutant minus wild type; positive means the mutant is predicted to bind better ("subtracting them from the corresponding NetMHC scores of the mutated epitopes", Results).
2. **Score used:** NetMHC 3.0 PWM scores ("Profile Weight Matrix ... default detection thresholds"), not IC50 and not percentile rank; candidate filter was the PWM weak-binder thresholds 8.72 (Kd), 8.08 (Dd), 8.19 (Ld). The DAI itself has no cutoff: candidates are ranked by it.
3. **Table 5 worked rows (mutant score / wild-type score -> DAI):** Dhx8.1 9.3/-2.3 -> 11.6; Alkbh6.2 6.8/-4.7 -> 11.5; Tnpo3.1 8.2/-5.2 -> 13.4; Trim26.1 12.8/1.2 -> 11.6 (IC50 nM Mut/WT in the table: 2192/1653, -/51229, 82/146, 622/1.1).
4. **Anchor findings:** the immunogenic neoepitopes' mutations "involve aspartic acid to tyrosine at position 2 or proline/arginine to leucine at the C terminus"; none changed both anchors.

### S2. Luksza et al. (2017), Nature 551:517 - neoantigen quality A and R

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC6137806/ (author manuscript of DOI 10.1038/nature24473; nature.com itself answers 303 to an idp login redirect, unreachable)
**Retrieved by:** WebSearch -> WebFetch of the PMC full text, 100 000 + 7 386 characters, 3 targeted extractions.
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. **Amplitude A:** "the ratio of the relative probability that a neoantigen is bound on class I MHC times the relative probability ..." i.e. A = (P_U,WT / P_B,WT) x (P_B,MT / P_U,MT), P_U = 1 - P_B; "at similar mutant and wildtype concentrations, A = K_d^WT / K_d^MT".
2. **Pseudocount form:** A ~ (K_d^WT / K_d^MT) x 1 / (1 + (eps/[L]) x K_d^WT), "eps/[L] is therefore chosen to be 0.0003 ~ 1/3687 across datasets"; "this correction is only relevant for the wildtype peptides". Mutant peptides considered neoantigens meet "a standard 500 nM cutoff".
3. **Recognition probability R:** R = Z(k)^-1 sum_{e in IEDB} exp[-k(a - |s,e|)], Z(k) = 1 + sum_{e in IEDB} exp[-k(a - |s,e|)]; |s,e| is "a gapless alignment between the two sequences with a BLOSUM62 amino-acid similarity matrix"; **a = 26, k = 4.87**; the probability that a presented neoantigen is recognised by the TCR repertoire.
4. **IEDB set:** "linear epitopes from human infectious diseases that are positively recognized by T-cells", class I; "2552 unique epitopes (SI)"; a 4657-sequence set without positive validation was weaker.
5. **Anchor rule:** "Neoantigen anchor positions 2 and 9 ... are constrained by hydrophobic bias"; "neoantigens with mutations generated from non-hydrophobic wildtype residues at positions 2 and 9 are excluded".
6. **Fitness (not this unit):** F = -max_i(A_i R_i); n(tau) = sum X exp[-max(A R) tau], tau = 0.09. Affinity predictor NetMHC 3.4. Code "Supplementary Data 7" (not opened, only listed).

### S3. Richman, Vonderheide, Rech (2019), Cell Syst 9(4):375 - dissimilarity to the self-proteome, IEDB score, proteome-wide DAI

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC6813910 (DOI 10.1016/j.cels.2019.08.009)
**Retrieved by:** WebSearch -> two WebFetch extractions (STAR Methods, Results).
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. "We defined dissimilarity as low sequence alignment of a mutant peptide and its sub-peptides" to the non-mutated reference proteome; reference GRCh38 / GRCm38, Ensembl release 90.
2. Alignment "using methods identical to those for IEDB score"; BLAST, "Smith-Waterman alignments for each homologous sequence identified by BLAST were then passed to the partition function"; partition-function parameter **a = 32** (average alignment score over four datasets), k "kept the same as the value used by Luksza et al. (2017)" (k ~ 4.87, a = 26 for the IEDB score "as originally published").
3. Scale: "ranges from 0-1, with 1 indicating poor alignment to the non-mutated proteome"; cutoff "dissimilarity metric > 0.75" (natural break); IEDB cutoff "IEDB score > 0.9"; "Values range from 0-1, with 1 indicating greater homology to the IEDB database".
4. Alignment length: "Alignment lengths greater than or equal to 6 were found to be the shortest alignments that frequently met the BLAST algorithm (E)-value threshold, therefore a length of 6 was set as a minimum."
5. Neoantigen classes: CDN "MHC affinity less than 50nM"; ADN "DAI greater than 10"; IEDB high; high dissimilarity; "500nM for all neoantigens except CDNs".
6. Proteome-wide minimum DAI: "the closest ungapped alignment is retrieved using the Smith-Waterman algorithm with the BLOSUM62 substitution matrix"; "For every mutant peptide, the proteome-wide peptide with the highest alignment score is then passed" to the predictors; ties: "the match with strongest MHC binding affinity is used"; "ADNs were defined as MHC binders with a proteome-wide DAI > 10".

### S4. Wells et al. (2020), Cell 183:818 (TESLA) - agretopicity and foreignness

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC7652061 (DOI 10.1016/j.cell.2020.09.015)
**Retrieved by:** WebSearch -> 4 WebFetch extractions of different offsets (about 160 000 of 169 736 characters).
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. **Agretopicity:** "the ratio of mutant binding affinity to wild-type binding affinity" (mutant over wild type; low = mutant binds much better). Recognition filter "peptide agretopicity less than 0.1 or peptide foreignness greater than 10^-16". No units / predictor stated for the ratio.
2. **Foreignness:** "TCR recognition probability derived from homology to known pathogenic peptides in IEDB"; "calculated as described previously" (Luksza 2017), BLOSUM62 alignments "required to be gapless", **a = 26, k = 4.87**, "multistate thermodynamic model", computed with antigen.garnish.
3. Other TESLA features (not in this unit): binding affinity < 34 nM (NetMHCpan 4.0), stability > 1.4 h (NetMHCStabPan), tumour abundance > 33 TPM.
4. Code: "Code to recreate the scoring metrics used in this study is included as a supplemental file" (Cell supplement; **not opened**: not on PMC page, Synapse syn21048999 needs a login). The reference implementation of the scoring is therefore antigen.garnish (S6).

### S5. Bjerregaard et al. (2017), Front Immunol 8:1566 - similarity of a neopeptide to its normal counterpart

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC5694748 (DOI 10.3389/fimmu.2017.01566)
**Retrieved by:** WebSearch -> two WebFetch extractions.
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. "The similarity between pairs of neo- and normal peptides was calculated using the kernel similarity measure" of Shen et al.; "a value between 0 and 1 ... 1 indicates a perfect match"; "calculated from matching, at different length scales, all kmers ... using a Blosum similarity measure". beta, k range and BLOSUM version are **not reported** (also not in the figure legends). "Self" is "the normal counterpart peptide" (no proteome search; a peptidome of 8-11-mers from Ensembl 85 is used only to impute missing normal peptides).
2. Binding ratio: "ratio between the EL%Rank scores for the mutated and corresponding normal peptide (EL%Rank_n / EL%Rank_m)"; **IB (improved binding)** "at least a 20% improved binding (ratio >= 1.2)", CB "the remaining peptides (ratio < 1.2)". Strong / weak thresholds 0.5 / 2 EL%Rank (NetMHCpan 4.0). DAI is "the difference in binding strength between the mutated neopeptide and its unmutated normal peptide counterpart" (DAI AUC 0.57).
3. Finding: "neopeptide dissimilarity to self is a predictor of immunogenicity in situations where neo- and normal peptides share comparable predicted binding strength" (CB group: AUC 0.65, P = 0.025). Positional note: central residues weigh more than the termini (Figure S1).

### S6. Shen et al. (2012), arXiv:1205.6031 - the string kernel

**URL:** https://arxiv.org/pdf/1205.6031 (downloaded, `pdftotext`)
**Accessed:** 2026-12-23
**Authority rank:** 1 (preprint, primary definition of the kernel Bjerregaard cites; arXiv, not peer reviewed in this form)

**Key Extracted Points:**

1. BLOSUM62-2(x,y) = Q(x,y) / (p(x) p(y)), Q the BLOSUM62 joint probability, p its marginal; K1(x,y) = BLOSUM62-2(x,y)^beta (Hadamard power); K2_k(u,v) = prod_i K1(u_i, v_i) for k-mers; K3(f,g) = sum over **all k = 1,2,...** of the sum over every k-mer u of f and v of g "with multiplicity"; correlation normalisation K^(x,y) = K(x,y) / sqrt(K(x,x) K(y,y)) (so K^(x,x) = 1). "no gap penalty or even gaps, no logarithms, no alignments".
2. Table 8 (appendix) lists BLOSUM62-2 to 4 decimals (e.g. A-A 3.9029, W-W 38.1078). Verified in this review against Q/(p p) computed from the NCBI BLAST BLOSUM62 joint probabilities (the table stored in the repo, `Seqeron.Genomics.Alignment/BlastCompositionData.cs`): max abs difference 4.97e-5 (max rel 1.6e-4) = 4-decimal rounding.
3. Fitted values: beta_peptide = 0.11387 (equation 10, peptide-binding regression); beta_allele = 0.06; "usually chosen about 1/8 or 1/10" in the text.

### S7. Reference implementations (rank 3)

| Tool | URL (raw.githubusercontent.com) | Read | Licence |
|---|---|---|---|
| NeoPredPipe `NeoAlign.py`, `NeoClass.py`, `StandardPredsClass.py`, `NeoRecoPo.py`, `RecognitionPotential.md` (adapted from M. Luksza) | MathOnco/NeoPredPipe/master | whole files; **executed** unmodified in the cross-check | LGPL-3.0 |
| antigen.garnish 2.3.1 `R/antigen.garnish_predict.R` (`foreignness_score`, `dissimilarity_score`, DAI block), `R/antigen.garnish_run.R` (`make_sw_alignment`) | immune-health/antigen.garnish/master | read, **not executed** (R + BLAST + licence); nothing copied | "free for any purpose, but may not be incorporated into a commercial product and derivatives may not be distributed": no code, no data of it is embedded |
| LukszaLab/NeoantigenEditing (`compute_fitness.py` `compute_R`, `align_neoantigens_to_IEDB.py`, `data/iedb.fasta` 4103 epitopes, Jan 2022) | LukszaLab/NeoantigenEditing/main | read; the IEDB FASTA used only to look up 20 epitopes | repo states terms of use, no LICENSE file (404); the 20 sequences are IEDB records |
| pVACseq output-file documentation | pvactools.readthedocs.io/en/latest/pvacseq/output_files.html | read | - |

Verbatim facts taken from the code:

1. NeoPredPipe `Aligner.computeR(a=26, k=4.86936)`: energies `-k(a - score)` over every aligned epitope, `lZ = logsum(energies + [0])`, `R = exp(logsum(energies) - lZ)`; `getR` returns 0 when the peptide has no alignment. Alignment = BLAST HSP, **HSPs containing '-' are discarded** ("gapless"), rescored by `pairwise2.align.localds(blosum62, -11, -1)`; the species-keyed dictionary keeps one score per hit.
2. NeoPredPipe `Neoantigen`: `WEPS = 0.0003`; `correctWT()` with `W = 1`: `prb = W/(W+kd) + eps`, `pru = kd/(W+kd) + eps`, `z = 1 + 2 eps`, returns `(pru/z)/(prb/z)`; `A = M / kD * correctWT()` (M = 1); `getWeight()` returns 0 when `residueChange[0] != "H"` and position is 2 or 9; `HYDROPHOBIC_RESIDUES = "AILMFWYV"`; position = first mismatching index + 1 (indels: no rule). NeoRecoPo default `-a 26.0 -k 4.86936`. Note a bug in `residueChangeClass` (`elif res2 in WEIRD` for the first residue) that does not change the weight.
3. antigen.garnish: `foreignness_score`: `modeleR(als, a = 26, k = 4.86936)`, `sumexp = sum(exp(-k (a - als)))`, `R = sumexp / (1 + sumexp)`; `dissimilarity_score(v, db, kval = 4.86936, aval = 32)`: same expression then `R <- 1 - R`; BLAST `-evalue 100000000 -matrix BLOSUM62 -gapopen 11 -gapextend 1`, HSP rescored by `Biostrings::pairwiseAlignment(type = "local", gapOpening = -11, gapExtension = -1)`; only HSPs of canonical amino acids. DAI: `(Ensemble_score[WT] / Ensemble_score[MT]) * (1 / (1 + 0.0003 * Ensemble_score[WT]))` ("correct WT affinity per Luksza"), documented as "Differential agretopicity ... ratio of MHC binding affinity between mutant and corresponding normal peptide, higher values = greater relative binding of the mutant peptide". Defaults: foreignness / dissimilarity computed only for binders below `binding_cutoff = 500` nM; `NA` -> 0.
4. pVACseq: "Corresponding Fold Change" = "Corresponding WT IC50 Score / Best MT IC50 Score" and "Median Fold Change" = "Median WT IC50 Score / Median MT IC50 Score" (the uncorrected amplitude).

### Sources not opened (listed, not cited as evidence)

- nature.com/articles/nature24473 (login redirect; PMC6137806 used instead), Luksza Supplementary Data 7 and SI (not fetched).
- Wells 2020 supplemental scoring code (Cell supplement / Synapse syn21048999, login).
- Bjerregaard supplementary figures and the 2018 corrigendum text (Front Immunol 9:1007).
- IEDB terms page (iedb.org/terms_of_use.php returned 404): the licence statement below rests on a WebSearch summary of IEDB's citation page (CC BY 4.0) and of terms_of_use_v3 ("NIAID places no restrictions on the use or distribution of the data"); data.gov lists ODbL. Licence therefore **not confirmed from a primary page**; the committed subset is 20 sequences (facts) with IEDB epitope ids and is attributed to IEDB.
- Li 2021 DeepImmuno, Albert 2023 BigMHC, Ghorani 2018 (checklist row): neural-network / clinical papers, out of scope by ROADMAP ("inspiration only"), not opened.

---

## Documented Corner Cases and Failure Modes

### From Luksza 2017 / NeoPredPipe

1. **Non-hydrophobic WT residue at position 2 or 9:** amplitude uninformative, neoantigen excluded (weight 0). Indels / frameshifts have no position rule (NeoPredPipe `FS`).
2. **Very large WT Kd:** the amplitude diverges without the 0.0003 pseudocount (Kd_wt/Kd_mut up to 5e4 x); with it A saturates at about 1/0.0003 / Kd_mut (S2 point 2).
3. **No epitope aligned:** R = 0 (NeoPredPipe `getR`), foreignness 0.
4. **Gapless vs gapped:** the paper and Wells require gapless alignments; NeoPredPipe and antigen.garnish rescore BLAST HSPs with gapped SW (open 11, extend 1). Measured in this review (oracle, Biopython 1.89 `pairwise2`): on 260 fixture pairs and 3000 random 8-11-mer x epitope pairs the gapless and gapped scores are identical; on 3000 peptides made by inserting one residue into an epitope 1693 differ (QLAKRFMSRG vs QLAKRFSRG: gapless 29, gapped 33). The unit follows the paper (gapless); inserted-residue peptides therefore score lower than in a gapped re-alignment.

### From Richman 2019 / antigen.garnish

5. **Alignments shorter than 6:** dropped (S3.4).
6. **Empty alignment set:** formula gives R_self = 0, dissimilarity = 1 ("poor alignment"); antigen.garnish code sets NA / no-hit dissimilarity to 0, contradicting its own documentation and the paper scale (1 = poor alignment). The spec follows the paper and the formula.
7. **Species:** a = 32 was fitted for human; "may not be meaningful for murine alignment" (antigen.garnish help text).

### From Bjerregaard 2017 / Wells 2020

8. Dissimilarity-to-self is informative only when mutant and normal peptides bind comparably (CB, ratio < 1.2).
9. TESLA recognition = agretopicity < 0.1 **or** foreignness > 1e-16 (an inclusive "or"; thresholds strict).

---

## Test Datasets

### Dataset: immunogenicity_oracle.jsonl.gz (336 rows, 5.3 kB)

**Path:** `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Immunogenicity/immunogenicity_oracle.jsonl.gz`
**Produced by:** `tools/review/oracles/B31/immunogenicity_oracle.py` (Python 3.13, biopython 1.89, numpy 2.5; deterministic, md5 of the decompressed text 843d210c80d5ebb5620bb58a0ee129a1). **Independent of the C# code.**
**Cross-check with the real tool:** `tools/review/oracles/B31/immunogenicity_crosscheck_neopredpipe.py` runs NeoPredPipe `NeoAlign.Aligner.computeR`, `NeoClass.Neoantigen.getA` / `getWeight` (master of 2026-12-23, unmodified apart from stubbing the removed `Bio.SubsMat` import) on the oracle inputs: max relative difference 0 for R (23 peptides) and for A (7 Kd pairs, NeoPredPipe pseudocount form), identical anchor weights (6 of 6).
**Row kinds:** `blosum62` (20x20, Biopython `substitution_matrices.load("BLOSUM62")`), `align` (13 probes x 20 epitopes: gapless best-segment score and length, gapped SW), `align_pair` (insertion case, identical, no-positive, short), `foreignness` (23 peptides vs the 20 epitopes, R at k = 4.86936 and 4.87), `dissimilarity` (2 self sets x 7 peptides, a = 32, min length 6 and 0), `amplitude`, `dai_duan` (Duan Table 5), `bjerregaard_ratio`, `anchor`, `shen_kernel` (10 pairs, beta 0.11387) and `shen_kernel_beta` (beta 1).
**Licences / provenance:** 20 reference epitopes (IEDB epitope id + peptide, from the IEDB FASTA of LukszaLab/NeoantigenEditing, Jan 2022; presence asserted by `--iedb-fasta`): GILGFVFTL, GLCTLVAML, KLVALGINAV, NLVPMVATV, YLQPRTFLL plus 15 seeded random 8-11-mers (ids 3094, 185260, 29287, 1330485, 149115, 37140, 1313129, 14198, 37074, 492999, 64404, 1318163, 1327923, 37104, 37536). The self-proteome stand-in is **synthetic** (13 constructed sequences, built so that the best gapless scores are 30 / 32 / 35 for the probes); BLOSUM62-2 of Shen Table 8 is a published table. Nothing of antigen.garnish is embedded.
**Not committed:** the full IEDB set, any proteome (caller supplies them; DATA-RESOURCES-001).

### Hand computations (written out; each equals the oracle)

| Quantity | Hand computation | Value |
|---|---|---|
| Self-score GILGFVFTL | diagonal BLOSUM62: G6 + I4 + L4 + G6 + F6 + V4 + F6 + T5 + L4 | 45 |
| A, Kd_mut 50 nM, Kd_wt 5000 nM | (5000/50) x 1/(1 + 0.0003 x 5000) = 100 / 2.5 | 40 |
| A, 200 / 400 nM | 2 / (1 + 0.12) | 1.785714... |
| Agretopicity (Wells) 50 / 5000 | 50/5000 | 0.01 |
| Duan DAI | 9.3-(-2.3), 6.8-(-4.7), 8.2-(-5.2), 12.8-1.2 | 11.6, 11.5, 13.4, 11.6 (= Table 5) |
| R with one epitope at score = a | exp(0) / (1 + exp(0)) | 0.5 (YLQEITWLL, 26: 0.5 within 1e-20) |
| Dissimilarity, best score 32 and 30, a = 32 | 1 - (1 + e^(-9.74)) / (2 + e^(-9.74)) | 0.49998526 |
| Shen K3(AAAAA,AAAAA) | c = 3.9029^0.11387 = 1.16774; sum_{k=1..5} (6-k)^2 c^k = 29.19 + 21.82 + 14.33 + 7.44 + 2.17 | 74.95 (oracle 74.9499) |
| Shen K^3(f,f) | K^(x,x) = 1 | 1 |
| Shen K^ of 1-mers A, W at beta = 1 | 0.4165 / sqrt(3.9029 x 38.1078) (Table 8 entries) | 0.034150 |

---

## Assumptions

1. **ASSUMPTION: kernel beta default** - Bjerregaard 2017 does not report beta (nor the k range); the unit uses Shen's fitted beta_peptide = 0.11387 (S6.3) as the default and takes beta as a parameter; k runs over all 1..min(|f|,|g|) (Shen Step 3). Tests assert the Shen definition at an explicit beta, not Bjerregaard's numbers.
2. **ASSUMPTION: tie rule for the length of the best gapless segment** - among equal-score segments the longest is reported (only the minimum-length filter of dissimilarity depends on it; no source states a rule).
3. **ASSUMPTION: the 6-residue minimum applies to the best gapless alignment of the whole peptide against each self sequence** (Richman describes it for BLAST HSPs; one best HSP per subject is the paper's |s,e|).
4. **ASSUMPTION: the "DAI > 10" of Richman's ADN class uses the Luksza-corrected ratio** (antigen.garnish DAI), not Duan's difference; the paper text defines DAI generally as "the difference in MHC binding affinity" while the code multiplies WT/MT. Proteome-wide minimum DAI is not implemented (see LIMITATIONS proposal).
5. **ASSUMPTION: anchor rule on multiple substitutions** - the first mismatching position decides (NeoPredPipe); equal sequences or different lengths are rejected.
6. **ASSUMPTION: hydrophobic set "AILMFWYV"** is the NeoPredPipe constant (paper text says "hydrophobic bias" without listing residues in the part read).
7. **Choice, not assumption: k = 4.86936** (code default of three implementations) rather than the paper's rounded 4.87; the oracle also stores R at 4.87 (oracle rows: absolute difference of R <= 4.9e-6 on all 23 peptides, relative <= 1.1e-2 even for R = 1e-32; asserted as absolute 1e-5).

## LIMITATIONS proposal (text for `docs/Validation/LIMITATIONS.md`)

> **ONCO-IMMUNOGEN-001 (research-grade, alpha, not for clinical or diagnostic use).** Features only. (1) The pathogen-epitope set and the self-proteome are caller-supplied; none is bundled (IEDB / Ensembl terms, size). The scores are only as good as the supplied set; Luksza used 2552 positively validated class I infectious-disease epitopes, Richman used GRCh38 Ensembl 90 and a = 32 fitted on human data (not meaningful for other species). (2) Alignment is the paper's exact gapless best local alignment per subject, not BLAST's seeded heuristic (BLAST misses low-scoring HSPs that are irrelevant at a = 26 / 32; rescoring with gaps differs from the gapless score for insertion variants, measured 1693 / 3000). Runtime is O(|query| x |subject| x min length) per pair; a full proteome is expected to be pre-filtered by the caller or by the index of NEO-SELF-001. (3) Affinity / rank inputs are caller-supplied; the unit does not predict binding. Luksza used NetMHC 3.4, Duan NetMHC 3.0 PWM scores, Bjerregaard NetMHCpan 4.0 EL%Rank, Wells NetMHCpan 4.0: thresholds (500 nM, 50 nM, 0.1, 1.2) transfer only approximately to MHCflurry. (4) The proteome-wide minimum DAI of Richman 2019 (closest self peptide, ties by strongest binding) is not implemented: the extraction of the peptide to be predicted is not specified in the text read. (5) The kernel beta of Bjerregaard 2017 is unreported (Shen's fitted 0.11387 is the default). (6) No immunogenicity probability is produced: these are features, not a validated predictor.

---

## Recommendations for Test Coverage

1. **MUST:** `Blosum62Score` equals the Biopython BLOSUM62 for all 400 pairs (oracle row `blosum62`) - Evidence S2.3 (BLOSUM62), S7.
2. **MUST:** `BestUngappedAlignment` score and length on the 260 `align` rows, and on `align_pair` rows (identical 44/9, insertion case 29/6, no-positive 0/0, one-residue 9/1) - Evidence S2.3 (gapless), hand computation GILGFVFTL = 45.
3. **MUST:** `RecognitionProbability`: single score = a -> 0.5; no scores -> 0; 23 `foreignness` rows within relative 1e-12 (a = 26, k = 4.86936) - Evidence S2.3, S7.1, S7.3, oracle = NeoPredPipe code run.
4. **MUST:** `Foreignness` of an epitope itself (score 45 > a) = 1.0 within 1e-12; of poly-A = ~1.9e-32 - Evidence S2.3, S4.2.
5. **MUST:** `DissimilarityToSelf` = 1 - R_self with a = 32 on 14 `dissimilarity` rows, including minimum length 6 (AWWWWWAAA: 1.0 vs 0.0 without the filter) and empty alignments = 1 - Evidence S3.1-S3.4, S7.3.
6. **MUST:** `MhcAmplitude` on the 7 `amplitude` rows (40, 1.7857142857, ...) with pseudocount 0.0003; Kd <= 0 throws - Evidence S2.1-S2.2, S7.3.
7. **MUST:** `Agretopicity` = Kd_mut / Kd_wt (0.01 for 50 / 5000) - Evidence S4.1.
8. **MUST:** `DifferentialAgretopicityIndex` reproduces Duan Table 5 (11.6, 11.5, 13.4, 11.6) - Evidence S1.1, S1.3.
9. **MUST:** `IsAnchorExcluded` on the 8 `anchor` rows (non-hydrophobic WT at 2 or 9 excluded; hydrophobic WT or other positions kept) - Evidence S2.5, S7.2.
10. **MUST:** `KernelSimilarity` on the `shen_kernel` rows (identical = 1, GILGFVFTL vs GILGFVFTM = 0.99179662, beta = 1 row) within 1e-9, and the hand value K3(AAAAA, AAAAA) = 74.9499 - Evidence S6.1-S6.2 (matrix = Shen Table 8, hard-coded).
11. **MUST:** `IsImprovedBinding` / `BindingRankRatio`: ratio >= 1.2 is IB (1.2 true, 1.19 false) - Evidence S5.2.
12. **MUST:** threshold constants (0.9, 0.75, 0.1, 1e-16, 10, 50, 500, 1.2, a 26 / 32, k, 0.0003) - Evidence S2, S3, S4, S5.
13. **MUST:** combined scheme `Evaluate`: TESLA recognition = (agretopicity < 0.1) or (foreignness > 1e-16); Richman classes CDN / ADN / IEDB-high / high-dissimilarity - Evidence S3.3, S3.5, S4.1.
14. **SHOULD:** symmetry and bounds: gapless alignment symmetric in (query, subject); 0 <= R <= 1; foreignness monotone non-decreasing when an epitope is added; dissimilarity non-increasing when a self sequence is added - Rationale: the sums are of positive terms.
15. **SHOULD:** NeoPredPipe pseudocount-exact amplitude `MhcAmplitudePseudocountExact` agrees with the paper form within 1e-3 relative for Kd_wt <= 50 000 nM (rows `A_neopredpipe` vs `A_paper`: max relative 3.0e-4 = the pseudocount eps on the mutant side) - Evidence S7.2.
16. **SHOULD:** invalid input: null / empty peptide, non-amino-acid letters, lowercase accepted (upper-cased as in the references), k <= 0, NaN - input contract (ArgumentException family as the neighbours).
17. **SHOULD:** numerical stability: peptide with very high score (e.g. 120) and k = 4.87 does not overflow (R = 1) - Rationale: log-sum-exp in the references (`logSum`).
18. **SHOULD:** insertion variant scores 29 (gapless) not 33 (documented divergence from gapped reference) - Evidence corner case 4.
19. **COULD:** R at k = 4.87 and 4.86936 agree within 1e-5 absolute (oracle `R_k487`); the kernel is symmetric and K^(f,f) = 1.
20. **COULD:** property: foreignness of a peptide against {itself} is >= foreignness against {a mutated copy}.

---

## References

1. Duan F, Duitama J, Al Seesi S, et al. (2014). Genomic and bioinformatic profiling of mutational neoepitopes reveals new rules to predict anticancer immunogenicity. J Exp Med 211(11):2231-2248. https://doi.org/10.1084/jem.20141308 (https://pmc.ncbi.nlm.nih.gov/articles/PMC4203949)
2. Luksza M, Riaz N, Makarov V, et al. (2017). A neoantigen fitness model predicts tumour response to checkpoint blockade immunotherapy. Nature 551:517-520. https://doi.org/10.1038/nature24473 (https://pmc.ncbi.nlm.nih.gov/articles/PMC6137806/)
3. Richman LP, Vonderheide RH, Rech AJ (2019). Neoantigen dissimilarity to the self-proteome predicts immunogenicity and response to immune checkpoint blockade. Cell Syst 9(4):375-382. https://doi.org/10.1016/j.cels.2019.08.009 (https://pmc.ncbi.nlm.nih.gov/articles/PMC6813910)
4. Wells DK, van Buuren MM, Dang KK, et al. (2020). Key parameters of tumor epitope immunogenicity revealed through a consortium approach improve neoantigen prediction. Cell 183(3):818-834. https://doi.org/10.1016/j.cell.2020.09.015 (https://pmc.ncbi.nlm.nih.gov/articles/PMC7652061)
5. Bjerregaard AM, Nielsen M, Hadrup SR, Szallasi Z, Eklund AC (2017). An analysis of natural T cell responses to predicted tumor neoepitopes. Front Immunol 8:1566. https://doi.org/10.3389/fimmu.2017.01566 (https://pmc.ncbi.nlm.nih.gov/articles/PMC5694748)
6. Shen WJ, Wong HS, Xiao QW, Guo X, Smale S (2012). Towards a mathematical foundation of immunology and amino acid chains. arXiv:1205.6031. https://arxiv.org/abs/1205.6031
7. Schenck RO, Lakatos E, et al. NeoPredPipe (MathOnco). https://github.com/MathOnco/NeoPredPipe (NeoAlign.py, NeoClass.py, RecognitionPotential.md)
8. Richman LP, Rech AJ. antigen.garnish 2.3.1. https://github.com/immune-health/antigen.garnish (DOI 10.5281/zenodo.3358290)
9. Luksza M, Sethna ZM, et al. (2022). Neoantigen quality predicts immunoediting in survivors of pancreatic cancer. Nature 606:389. https://doi.org/10.1038/s41586-022-04735-9 ; code https://github.com/LukszaLab/NeoantigenEditing
10. pVACtools documentation, pVACseq output files. https://pvactools.readthedocs.io/en/latest/pvacseq/output_files.html
11. Vita R, et al. The Immune Epitope Database (IEDB). https://www.iedb.org (epitope ids of the 20-peptide subset)

---

## Change History

- **2026-12-23**: Initial documentation (U1/U2, batch B31).
