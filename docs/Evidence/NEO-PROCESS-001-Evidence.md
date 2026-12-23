# Evidence Artifact: NEO-PROCESS-001

**Test Unit ID:** NEO-PROCESS-001
**Algorithm:** Antigen processing for the class-I pathway: TAP transport efficiency (Peters 2003 matrix as used by NetCTL / NetCTLpan / IEDB), proteasomal cleavage (ProteaSMM constitutive / immuno matrices of the IEDB processing tool; per-residue NetChop scores supplied by the caller), the NetCTL / NetCTLpan weighted combined score, the IEDB processing / total score, and the MHCflurry 2.0 antigen-processing network (Conv1D, caller-supplied weights). Gap item 48 of `docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md`.
**Date Collected:** 2026-12-23
**Phase:** U1 (sources) and U2 (oracle data). No production code.

Research-grade, alpha, not for clinical or diagnostic use. Every statement below that is a number or a rule was taken from a source that was opened in this session (list in "Online Sources"; unreachable sources are in "Sources not reachable" and are not cited as evidence).

---

## Decision: what is implementable in full, and what needs a caller-supplied pack

| Component | Model | Parameters | Decision |
|---|---|---|---|
| TAP transport efficiency | Peters et al. 2003 position-specific matrix, 9 x 20, scored on the three N-terminal residues (weight alpha = 0.2) and the C-terminal residue; N-terminal precursor averaging (Larsen 2005, Stranzl 2010) | 180 numbers, identical in the NetCTL 1.1 file `tap.logodds.mat` and in epytope 4.0.1 `smmtap_9` (BSD-3-Clause); checked equal | **IMPLEMENT IN FULL**, matrix embedded with attribution |
| Proteasomal cleavage, matrix model | ProteaSMM constitutive and immuno (Tenzer et al. 2005; matrices as in the IEDB processing tool and epytope `proteasmm_c_10` / `proteasmm_i_10`, BSD-3-Clause), 10-residue window P6..P4' plus constant | 2 x (200 + 1) numbers | **IMPLEMENT IN FULL**, matrices embedded with attribution; checked against the IEDB service to 5.3e-5 |
| Combined score | NetCTL (Larsen 2005): weighted sum, weights 1 / 0.1 / 0.05; NetCTLpan (Stranzl 2010): 1 / 0.225 / 0.025; IEDB: processing = proteasome + TAP, total = processing + (-log10 IC50 nM) | formulas, 6 weights | **IMPLEMENT IN FULL** (pure arithmetic; each formula reproduced by the original tool outputs to the printed rounding) |
| NetChop C-term 3.0 / 20S 3.0 (Nielsen 2005; Kesmir 2002) | ensembles of feed-forward neural networks | network weights are part of the CBS/DTU academic-licence package (non-redistributable, "downloaded only by special agreement") | **NOT IMPLEMENTED; caller supplies the per-residue cleavage scores** (for example the NetChop output). The unit accepts them as input and validates them (finite, 0..1 for NetChop style scores is documented, not enforced). LIMITATIONS proposal below. |
| MHCflurry 2.0 antigen-processing predictor (O'Donnell 2020) | Conv1D network, 8-network ensemble (with flanks / without flanks) | released weights are Apache-2.0 but 135 MB (`models_class1_presentation.20200611`, sha256 6193efee...102e); a 707 MB standalone archive also exists | **Forward pass IMPLEMENT IN FULL (algorithm is open and verified against the original tool); weights are caller-supplied** (the unpacked model directory), nothing is committed except tiny synthetic networks and expected outputs |
| NetCTL's own epitope threshold, MHC binding ANN, ERAP, TAP species differences | n/a | n/a | out of scope (MHC binding is a separate unit; ERAP has no published matrix model) |

---

## Online Sources

Retrieved by: WebFetch / WebSearch / `curl -A Seqeron-review/1.0` / `pip download` (neutral client name; no owner data in any request). Access date for all: 2026-12-23.

### S1. Larsen et al. (2005), Eur J Immunol 35:2295-2303 - "An integrative approach to CTL epitope prediction: a combined algorithm integrating MHC class I binding, TAP transport efficiency, and proteasomal cleavage predictions"

**URL:** https://doi.org/10.1002/eji.200425811 (full text PDF opened from https://tools.iedb.org/static/pdf/larsen_2005_eji.pdf, 244.8 KB, text extracted with `pdftotext`)
**Authority rank:** 1
**Key Extracted Points (verbatim from the extracted text):**

1. "We defined a combined prediction score for MHC class I affinity, TAP transport efficiency, and C-terminal proteasomal cleavage as a weighted sum of the three individual prediction scores."
2. "The optimal combined method was found to have relative weights on TAP transport efficiency and C-terminal cleavage of 0.05 and 0.1, respectively. Note that these weights do not directly reflect the relative contribution of different prediction methods since the individual methods do not give comparable output values."
3. TAP: "The TAP transport efficiency prediction method is based on the matrix described in Peters et al. [16]. Predicted TAP transport efficiency of peptides with arbitrary length is calculated by scoring only the C terminus and the three N-terminal residues. The contribution of the N-terminal residues to the final score is down-weighted by a factor of 0.2 in comparison with the contribution of the C terminus. The TAP transport efficiency score for a given nonamer is given as the average of the values for the nonamer and its decameric precursor. ... a low predicted value corresponds to a low TAP transport efficiency, whereas a high predicted value corresponds to a high TAP transport efficiency. Notice that in the article by Peters et al. [16] the reverse situation applies, but we have multiplied all numbers in the matrix by a factor of -1."
4. Cleavage: "A low predicted cleavage value corresponds to a low probability of proteasomal cleavage, whereas a high value corresponds to a high probability of cleavage." The C-term 3.0 and 20S-3.0 networks of NetChop 3.0 are described as "trained on the same data as the NetChop C-term 2.0 and NetChop 20S networks, using an optimized training strategy and combinations of several ANNs each trained with different types of sequence encodings."
5. MHC affinity rescaling (NetCTL 1.x only): "the MHC class I affinities for 500 000 random peptides were predicted and the 1% fractals found. The rescaling is then performed by a simple division of predicted MHC class I affinity by the 1% fractal for the corresponding supertype."

### S2. Stranzl, Larsen, Lundegaard, Nielsen (2010), Immunogenetics 62:357-368 - "NetCTLpan: pan-specific MHC class I pathway epitope predictions"

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC2875469 (opened via WebFetch; the answer is the fetch tool's extraction of the open PMC full text, so wording below is as returned, not a byte-exact quote)
**Authority rank:** 1
**Key Extracted Points:**

1. Combined score: "defined as a weighted sum of the three individual prediction values"; weights "found to be 0.225 for cleavage and 0.025 for TAP" (selected using AUC0.1).
2. "does not use rescaling of predicted MHC class I affinities" (NetCTLpan uses the raw NetMHCpan output).
3. TAP: matrix of Peters 2003, only C-terminus and N-terminal residues; N-terminal contribution "down-weighted by a factor of 0.2 in comparison with the score of the C terminus"; extended "to 8-11-mers, using the average of the values for the original peptide and its precursor extended by one amino acid N-terminally"; "multiplied by a factor of -1" so high = efficient.
4. Cleavage: NetChop C-term 3.0; "only the C-terminal cleavage score of a peptide was included."
5. Rank score: percent rank of the NetCTLpan likelihood score against 200,000 random natural 9-mers (not implemented here: needs a random-peptide reference set; see COULD).
6. DTU server text (https://services.healthtech.dtu.dk/services/NetCTLpan-1.1/4-Abstract.php): "the NetCTLpan method is implemented with fixed weights for proteasomal cleavage and TAP transport for all MHC molecules."

### S3. NetCTL 1.2 service page (DTU)

**URL:** https://services.healthtech.dtu.dk/services/NetCTL-1.2/
**Authority rank:** 2 (official tool documentation)
**Key points:** "integrated as a weighted sum with a relative weight on peptide/MHC binding of 1"; default weight on C-terminal cleavage 0.1; default weight on TAP 0.05; default epitope threshold 0.75 ("sensitivity of 0.65 and a specificity 0.97").

### S4. IEDB_NetChop-3.0 package (NetCTL 1.1, NetCTLpan 1.1, NetChop 3.1 executables), the ORIGINAL TOOLS

**URL:** https://downloads.iedb.org/tools/netchop/3.0/IEDB_NetChop-3.0.tar.gz, md5 85df80264927121e3a1ea8c3acbc6f15 (matches the published `MD5SUM`); README, `predict.py`, `netctl_1_1_executable/` (32-bit static Linux binaries + `lib/data/tap.logodds.mat` + `test/test.fsa` + `test/test.out` + `netCTL-1.1.readme`), `netctlpan_1_1_executable/`, `netchop_3_1_executable/`.
**Retrieved by:** `curl -L -A Seqeron-review/1.0`; run on this machine (x86_64 kernel runs the 32-bit statics; `tcsh` and `mawk` installed; the original wrapper script needs an awk that tolerates a negative field index, so a one-line awk shim is put on PATH by the oracle script).
**Authority rank:** 3 (reference implementation, tool-generated truth)
**Key Extracted Points:**

1. README default weights: `-w TAP_WEIGHT  (default=0.050000/0.025)`, `-c CLEAVAGE_WEIGHT (default: netctl=0.100000, netctlpan=0.225)`; NetChop `-p PRED_METHOD (default=0)` with methods `'0'` = C term (3.0), `'1'`, `'20S'`.
2. `netctl_1_1_executable/test/test.out` (shipped example, supertype A1, weights `-wc 0.1 -wt 0.05 -we 1.0`, 123-residue protein AAQ10915) contains 115 rows `aff, aff_rescale, cle, tap, COMB`. Reconstruction `COMB = aff_rescale + 0.1*cle + 0.05*tap` agrees with every row to <= 9e-5 (rounding of the printed 4 decimals). Row 1 (peptide MAGRSGDND at the protein start): tap -1.881 equals the mean of the nonamer score (-2.044) and a precursor whose missing N-terminal residue contributes exactly 0 to matrix column 1 (solved: pad = 0.0).
3. `bin/tappred_mat -mat lib/data/tap.logodds.mat` on 9-mers: raw = `0.2*(m1[a1]+m2[a2]+m3[a3]) + m9[a9]` (NetCTL then prints the negative). SYFPEITHI -> -0.9760 (hand: 0.2*(-0.56-0.67-1.05) + (-0.52) = -0.976). 27 random 9-mers reproduced to 4.4e-16. (For 10/11-mers `tappred_mat` applies an internal multi-window rule that is not the NetCTLpan rule and is not used; 8-mers give no output.)
4. NetCTLpan 1.1 (`predict.py -m netctlpan -a HLA-A02:01 -l L`): columns `mhc_prediction, tap_prediction_score, cleavage_prediction_score, combined_prediction_score`; for 8-, 9-, 10- and 11-mers of the influenza M2 protein (469 rows incl. a 123-residue protein): `tap` = mean(peptide score, precursor score) with the peptide alone when no precursor exists (peptide at protein position 1) - reproduced to 4.4e-16 by the rule of S1/S2; `cleavage` = NetChop C-term 3.0 score of the peptide's C-terminal residue (reproduced to 5e-6, rounding); `combined = mhc + 0.225*cleavage + 0.025*tap` (reproduced to 6e-6, rounding).
5. NetChop 3.1 `-p 0` returns one score per residue (columns residue number, amino acid, score, sequence id).
6. **Licence:** `netCTL-1.1.readme`: "The NetCTL 1.1 package is a property of Center for Biological Sequence Analysis. It may be downloaded only by special agreement." The IEDB download page shows an "ACADEMIC SOFTWARE LICENSE AGREEMENT FOR END-USERS AT PUBLICLY FUNDED ... institutions" (CBS, NetMHC 3.0 text) and the Non-Profit OSL 3.0 for the IEDB wrapper. Therefore: binaries and network weights are used here only to produce outputs and are never committed; the committed corpus holds tool OUTPUTS for public protein sequences (facts) and the 9 x 20 matrix whose values are published and independently redistributed under BSD-3 (S6).

### S5. IEDB Analysis Resource, MHC-I processing prediction (Tenzer 2005 / Peters 2003 methods)

**URL:** https://tools.iedb.org/processing/help/ (documentation, opened); API https://tools-cluster-interface.iedb.org/tools_api/processing/ (run: `method=recommended`, `proteasome=immuno|constitutive`, alleles/length lists; documented at https://tools.iedb.org/main/tools-api/)
**Authority rank:** 2 (documentation), 3 (service output as reference implementation)
**Key Extracted Points:**

1. Documentation: proteasome scores are "logarithms of the total amount of cleavage site usage liberating the peptide C-terminus"; the TAP score "estimates an effective -log(IC50) for binding to TAP of a peptide or its N-terminal prolonged precursors"; MHC output "is -log(IC50)"; "Processing ... combines proteasome and TAP predictions ... predicts a quantity proportional to the amount of peptide present in the ER"; "Total ... combines proteasome, TAP, and MHC predictions". The page gives no formula.
2. API parameter documentation: `proteasome` allowed values `immuno, constitutive`, default `immuno`; lengths 8-14; `method=recommended` uses netmhcpan.
3. Service outputs for the 97-residue M2 protein (708 rows, 8..11-mers, both proteasome types), reverse-engineered and checked against the matrices:
   - `processing_score = proteasome_score + tap_score` and `total_score = processing_score + mhc_score` (to the printed 4 decimals), `mhc_score = -log10(ic50_score)` (LLTEVETPI: ic50 20.5 -> 1.3118).
   - `proteasome_score` = ProteaSMM score of the 10-residue window P6..P4' around the peptide's C-terminal residue: `con + sum_j M[j][residue]`, max deviation 5.0e-5 (immuno) and 5.2e-5 (constitutive) over all interior windows (rounding of the 4-decimal output).
   - `tap_score` = (mean of peptide score and N-extended precursor score, Larsen rule) / ln(10), max deviation 2.4e-3 over 668 interior peptides (the service uses unrounded matrix values; the 2-decimal matrix explains the residual), but at the protein N-terminus (4 peptides starting at residue 1) the service value differs from the peptide-only value by 0.034-0.037 (log10 units) and from the NetCTL pad-zero value; NetCTLpan (S4) uses the peptide alone. **Not followed**; recorded as deviation D1.
   - Within the last four residues of the protein the service pads the window differently from "missing residue contributes 0" (differences up to 0.18); recorded as deviation D2; the unit does not score windows that leave the protein.

### S6. epytope 4.0.1 (PyPI sdist; Schubert, Walzer, Brachvogel, Szolek, Mohr, Kohlbacher; BSD-3-Clause)

**URL:** https://pypi.org/project/epytope/4.0.1/ ; sdist sha256 recorded in the corpus `meta` row; files `epytope/Data/pssms/smmtap/mat/smmtap_9.py`, `proteasmm_i/mat/proteasmm_i_10.py`, `proteasmm_c/mat/proteasmm_c_10.py`, `epytope/CleavagePrediction/PSSM.py`, `epytope/TAPPrediction/PSSM.py`, `LICENSE.txt` (BSD 3-clause: redistribution allowed with the copyright notice and disclaimer).
**Authority rank:** 3 (open-source reference implementation / source of redistributable parameter values)
**Key Extracted Points:**

1. `smmtap_9[pos][aa]` (9 positions, 20 residues, 2 decimals) is value-identical to NetCTL's `tap.logodds.mat` (checked in the oracle: `tap_matrix_identity = true`). `SMMTAP.predict` documents Peters 2003 and uses, for peptides longer than 9: "first three residues + last residue" of the 9-mer matrix.
2. `ProteaSMMConsecutive` / `ProteaSMMImmuno`: length 10, cleavage position 6 (window P6..P4'), score = sum of position entries + `pssm[-1]['con']` (constant 1.03283 constitutive, 1.23437 immuno); docstring cites Tenzer 2005 and Calis 2014 ("The matrices are generated not using the preon-dataset...").
3. `PCM` (Doennes and Kohlbacher 2005; 6-residue window, cleavage after position 4) and `PSSMGinodi` (Ginodi 2008, 11-mers) matrices exist in the same package; no tool output exists here to validate them, so they are COULD only (see Recommendations).

### S7. Doennes and Kohlbacher (2005), Protein Sci 14:2132-2140 - "Integrated modeling of the major events in the MHC class I antigen processing pathway"

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC2279325 (open PMC full text, via WebFetch extraction)
**Authority rank:** 1
**Key points:** proteasomal cleavage matrices (PCM, position-specific scoring matrix, window of 4 N-terminal + 2 C-terminal residues, cleavage between positions 4 and 5), TAP matrix of Peters applied to longer peptides "by using the three N-terminal and C-terminal columns of its 9 x 20 matrix", SVMTAP (446 9-mers, correlation 0.82), the three steps used as filters, thresholds PCM -4.8 (HLA-A*0201) and -2.0, SVMTAP -27 / -35 (the text also gives -30; the page is internally inconsistent, so no threshold of this paper is adopted).

### S8. O'Donnell, Rubinsteyn, Laserson (2020), Cell Syst 11(1):42-48.e7 - MHCflurry 2.0 (bioRxiv v2 full text opened)

**URL:** https://www.biorxiv.org/content/10.1101/2020.03.28.013714v2.full.pdf (33 pages, `pdftotext`); https://doi.org/10.1016/j.cels.2020.06.010 (journal version, abstract only, via B29 Evidence)
**Authority rank:** 1 (preprint of the primary paper; the released code and weights are S9)
**Key Extracted Points (verbatim from the extracted text, Methods "Antigen processing"):**

1. "The input to each network consists of peptides and flanking sequences (if used) as they occur in the source protein (N-flank - peptide - C-flank), with each amino acid encoded as a 21-dimensional vector using the BLOSUM62 substitution matrix extended to include an X symbol ... The sequence is right-padded with X characters to generate fixed-length inputs ... The first layer is convolutional, with a kernel size of 11-17 and 256 or 512 filters, tanh or relu activation, and dropout."
2. "two parallel convolutional layers with a kernel size of 1 ... are applied to predict the favorability of an 'N-terminal cut' and a 'C-terminal cut' at each position ... implemented using two stacked convolutional layers with a kernel size of 1".
3. The final dense layer takes "(1) the N-terminal cut site prediction at the peptide N-terminus, (2) the max of the N-terminal cut site predictions across the rest of the peptide, (3) the C-terminal cut site prediction at the peptide C-terminus, and (4) the max of the C-terminal cut site predictions across the rest of the peptide" plus "(5) the result from a dense layer applied to the per-channel average of the initial convolutional layer across the N-flank, (6) a similar result for the C terminus".
4. "The final selected ensemble included 8 models." Training: "Hits of length 8-11 were matched 1:100 to decoys" from MS data; the preprint describes flanks of 15 residues (input length 45); **the released 2020 networks use 5-residue flanks (input length 25)**: the weights and code are authoritative (S9).
5. Presentation score: two-input logistic regression of the affinity prediction and the processing prediction (already covered by MHC-WEIGHTS-001, M24).

### S9. mhcflurry 2.5.45 (PyPI, Apache-2.0) and the released 2020 weights, the ORIGINAL TOOL

**URL:** https://pypi.org/project/mhcflurry/2.5.45/ (installed into a fresh venv with torch 2.16.0 CPU, numpy 2.5.5, Python 3.13); weights https://github.com/openvax/mhcflurry/releases/download/pre-2.0/models_class1_presentation.20200611.tar.bz2 (135,359,558 B, sha256 `6193efee43e768c605b1869b1a7da2b8b89a31140f49cf45449fae17b5b7102e`, matches B29's record). Source files read: `class1_processing_neural_network.py` (`Class1ProcessingModel.forward`, `_process_n_flank`, `_process_c_flank`, `_max_pool_over_peptide_n/_c`, `_extract_c_cleavage`, `_extract_n_flank_avg`, `_extract_c_flank_avg`, `set_weights_list`, `_reorder_keras_weights`), `flanking_encoding.py` (`_fixed_length_index_encoding`), `amino_acid.py` (BLOSUM62 + zero X), `class1_processing_predictor.py`.
**Authority rank:** 3 (reference implementation, tool-generated truth)
**Key Extracted Points (all re-verified numerically by the oracle, see Datasets):**

1. Layout: `row = N-flank right-aligned (left-padded with X to n_flank_length; only the LAST n_flank_length residues kept) + peptide + C-flank (only the FIRST c_flank_length residues kept) + X padding up to n_flank_length + peptide_max_length + c_flank_length` (25 for the released with-flank networks, 15 without). Unknown letters encode as X; lower case accepted. Peptide length must be 1..peptide_max_length (15) else `EncodingError` (empty and 16-mer rows recorded).
2. Forward pass (relu/tanh = `convolutional_activation` of THAT network; the released ensemble is heterogeneous: kernel 11/13/15/17, 256/512 filters, relu/tanh, dense 8/16): `conv = act(Conv1D(same, zero pad, odd kernel)(x))`; dropout is identity at inference; `n = tanh(Conv1D_k1(act(Conv1D_k1(conv))))` and `c` likewise (one scalar per position); with `nl = n_flank_length`, `L = len(peptide)`: features `[n[nl], -maxmask(n[nl+1 .. nl+L-1])]`, then (if `flanking_averages` and `nl > 0`) `tanh(dense(sum_{pos<nl}(conv+1)/seq_len - 1))`, then `[c[nl+L-1], -maxmask(c[nl .. nl+L-2])]`, then (if `flanking_averages` and `cl > 0`) the C analogue over positions `nl+L .. nl+L+cl-1`; `maxmask` of an empty range is -1 (so the flipped feature is +1); the "average" divides by the FULL sequence length (TF masking quirk: `mean((conv+1)*mask) - 1`); output `sigmoid(dense(features))`.
3. Weights are stored (npz `array_0..`) in Keras order: `conv1 (K,21,F), b; n_post_0 (1,F,d), b; c_post_0, b; n_post_1 (1,d,1), b; c_post_1, b; [n_avg (F,1), b; c_avg (F,1), b]; output (nfeat,1), b`; without-flank networks have no avg arrays and `nfeat = 4`.
4. Ensemble prediction = arithmetic mean of the network outputs (checked: |ensemble - mean(networks)| < 5e-7).
5. Even convolution kernels: PyTorch `padding='same'` and TensorFlow 'same' place the extra pad on different sides, and the numpy transcription (TF rule) disagrees with the 2.5.45 torch output by 0.2 for K=4. The released networks are all odd; even kernels are **not supported** (NotSupportedException).
6. Weight-ordering pitfall found while building the synthetic oracle: the tool's Keras-to-torch converter is ambiguous when kernel size equals the filter count (identical shapes); the synthetic networks avoid K == F.

---

## Sources not reachable (listed, NOT cited as evidence)

- Peters et al. (2003) J Immunol 171:1741-1749, full text: `journals.aai.org` and `academic.oup.com` return 403 or abstract only; PubMed shows a cookie wall. Only the abstract could be read (via the OUP landing page): TAP transport efficiency of peptides of arbitrary length is predictable; N-terminally prolonged precursors improve epitope discrimination; adding TAP to MHC binding improves epitope identification, adding proteasomal C-terminal cleavage did not. The matrix VALUES are therefore taken from S4/S6 (rank 3), not from the paper's table; the scoring rule is taken from S1/S2 (rank 1) and verified against S4.
- Nielsen et al. (2005) Immunogenetics 57:33-41 (NetChop 3.0) and Kesmir et al. (2002) Protein Eng 15:287-296 (NetChop 2.0): PubMed cookie wall, Springer/OUP paywall. Only the DTU service page (S3-like, https://services.healthtech.dtu.dk/services/NetChop-3.1/: "C-term 3.0 network is trained with a database consisting of 1260 publicly available MHC class I ligands", 20S trained on in-vitro digests) and the description in S1 were read. The NetChop network weights are licensed (see S4 point 6), so the model is not implemented regardless.
- Tenzer et al. (2005) Cell Mol Life Sci 62:1025-1037 (ProteaSMM / MHCPathway): publisher paywall; abstract via search only. The matrices come from S6 and are validated against the IEDB service (S5) that implements the same approach.
- Calis et al. (2014) Immunogenetics (retrained ProteaSMM matrices without the preon data set): cited only through the epytope docstring (S6), not opened.
- IEDB's own formula for processing/total score: the help page gives no formula; derived from service outputs (S5 point 3), which is itself the reference.

---

## Documented Corner Cases and Failure Modes

### From S1 / S2 / S4 (TAP, combined score)
1. **No precursor at the protein N-terminus.** NetCTLpan: the peptide alone (reproduced exactly, 469 rows). NetCTL 1.1: the missing residue contributes 0 to matrix column 1 (row 1 of the shipped example). IEDB service: a third behaviour (D1). The unit exposes the first two as an explicit policy.
2. **Sign convention.** Peters' matrix is in ln IC50 units (lower = better transport); NetCTL/NetCTLpan multiply by -1; the IEDB reports -log10 IC50 style values (divide by ln 10).
3. **8-mers** are supported by NetCTLpan (8-11) but give no output in the raw NetCTL matrix tool; the NetCTLpan rule (N-terminal 3 + C-terminal 1, which are disjoint for L >= 4) is used.
4. **Weights are not comparable across components** (S1 point 2): the two weight sets are only valid with the score definitions of the tool they come from (NetMHC rescaled affinity + NetChop 0..1 cleavage for NetCTL; NetMHCpan 0..1 + NetChop C-term 3.0 for NetCTLpan). The unit does not claim to combine ProteaSMM with those weights.
5. **Rounding.** Original tool outputs are printed to 3 (tap), 4 (aff, cle, COMB) or 5 (NetCTLpan cleavage/combined) decimals; tolerances below follow the printed precision.

### From S5 (IEDB proteasome)
6. The 10-residue window must lie inside the protein; near the C-terminus the service result is a different (undocumented) padding (D2). Short sequences (< 10 residues) have no complete window.
7. `proteasome` type default is `immuno` at the service; the unit has no default (caller chooses; documented).

### From S8 / S9 (MHCflurry processing)
8. Peptide length 0 or > 15 is an error; flanks may be empty or longer than the window (truncated) or shorter (X padded).
9. Interior-sequence quirk: the average features divide by the full sequence length including padding (tool behaviour reproduced; a "mean over the flank" implementation is WRONG).
10. Peptide of length 1: the interior max-pool ranges are empty, the feature is +1.0.
11. Heterogeneous ensemble: hyperparameters (activation, kernel, filters, dense size) differ per network and must be read from each network's manifest entry; assuming one shared configuration makes one of the eight networks wrong (observed: 0.19 error before the per-network fix).

---

## Test Datasets

All committed corpora are under `tests/Seqeron/Seqeron.Genomics.Tests/TestData/`, loaded through `Helpers/OracleData`, one `.jsonl.gz` each, far below 5 MB. `Seqeron.Genomics.Tests.csproj` needs `<EmbeddedResource Include="TestData\NetCtl\neo_process_oracle.jsonl.gz" />` and `<EmbeddedResource Include="TestData\Mhcflurry\neo_process_mhcflurry_oracle.jsonl.gz" />` (the csproj is not edited in phase U1-U3; the U4 implementer adds the two lines).

### Dataset D-TAP/COMB: `NetCtl/neo_process_oracle.jsonl.gz` (38 KB; 1,325 rows)

Generated by `tools/review/oracles/B31/neo_process_oracle.py` (python3 -I; needs network to downloads.iedb.org, pypi.org, tools-cluster-interface.iedb.org; tcsh; mawk or gawk).

| Row kind | Rows | Content | Source |
|---|---|---|---|
| `meta` | 1 | md5 of the IEDB package, epytope version and sdist sha256, sha256 of the 3 matrix files | S4, S6 |
| `matrices` | 1 | `smmtap_9`, `proteasmm_i_10`, `proteasmm_c_10` (position -> residue -> value; key -1 = constant `con`) | S6 (BSD-3) |
| `tap_matrix_identity` | 1 | `true`: smmtap_9 equals NetCTL `tap.logodds.mat` to 1e-9 | S4 + S6 |
| `proteins` | 1 | the 97-residue influenza M2 protein (UniProt Q1WPY8 sequence used by the IEDB example) and the 123-residue protein of the NetCTL shipped example | public sequences |
| `tappred` | 27 | raw score of the original `tappred_mat` for 2 + 25 9-mers (seed 31) | S4 |
| `netctlpan` | 469 | NetCTLpan 1.1 mhc/tap/cleavage/combined for M2 lengths 8, 9, 10, 11 (all windows) and the 123-residue protein length 9 | S4 |
| `netchop` | 2 | NetChop C-term 3.0 score per residue for both proteins | S4 |
| `netctl_test` | 115 | the shipped example output (aff, aff_rescale, cle, tap, COMB) | S4 (published worked example) |
| `iedb` | 708 | IEDB processing service rows (proteasome type, length, start/end, proteasome/tap/mhc/processing/total/ic50) | S5 |

Independent re-computation of every rule from the corpus (done in this session with a separate Python script; the checks the C# tests will repeat): TAP rule vs `netctlpan` 4.4e-16, vs `tappred` 4.4e-16, vs `netctl_test` 4.4e-16 (rows with a precursor); cleavage lookup 5.0e-6; combined 6.0e-6 (NetCTLpan) and 9.0e-5 (NetCTL example); ProteaSMM vs IEDB 5.0e-5 / 5.2e-5; TAP vs IEDB 2.4e-3 (log10 units).

### Dataset D-MHCF: `Mhcflurry/neo_process_mhcflurry_oracle.jsonl.gz` (29 KB; 24 rows)

Generated by `tools/review/oracles/B31/neo_process_mhcflurry_oracle.py` with mhcflurry 2.5.45, torch 2.16.0+cpu, numpy 2.5.5, Python 3.13.18; before writing, the script asserts that its NumPy transcription equals the tool within 1e-5 (observed: 1.9e-7 on the synthetic networks, 5.1e-7 on the real ones).

| Row kind | Rows | Content |
|---|---|---|
| `meta` | 1 | versions, archive URL and sha256, the two max deviations |
| `blosum` | 1 | the 21 x 21 integer matrix (order ACDEFGHIKLMNPQRSTVWYX; X row/column all 0) |
| `synthetic` | 5 | tiny random networks (flank lengths 5/5, 5/5 tanh, 0/0 no averages, 3/2, 5/0; filters 4-6, odd kernels 3/5, dense 2-4), weights in Keras order, 13 cases each (peptide lengths 1..15, empty/short/long flanks, lower case, X and unknown letters), expected `tool` and `numpy` values |
| `real` | 2 | per-network (8 each) and ensemble outputs of the real 2020 `with_flanks` and `without_flanks` ensembles for the same 13 cases; per-network hyperparameters. HAND-OFF test: needs the caller's unpacked archive |
| `encoding` | 13 | the 25-character input layout for each case |
| `error` | 2 | empty peptide and a 16-mer raise `EncodingError` in the tool |

Licences: mhcflurry code and weights Apache-2.0 (the weights are NOT committed); BLOSUM62 is the standard public matrix (Henikoff and Henikoff 1992) as shipped in mhcflurry; the synthetic networks are random numbers from `numpy.random.RandomState(11..15)`.

### Hand computations (written out; the TestSpec cites them)

- **H1 (TAP 9-mer, Peters rule).** SYFPEITHI: matrix entries pos1 S -0.56, pos2 Y -0.67, pos3 F -1.05, pos9 I -0.52; `0.2*(-0.56-0.67-1.05) + (-0.52) = -0.456 - 0.52 = -0.976` raw (original `tappred_mat`: -0.9760); NetCTL TAP value = +0.976.
- **H2 (TAP with precursor, NetCTLpan).** M2 `LLTEVETPI` at 3-11, preceded by `S`: nonamer: pos1 L -0.50, pos2 L +0.09, pos3 T +0.43, pos9 I -0.52 -> raw `0.2*0.02 - 0.52 = -0.516` -> +0.516; precursor `SLLTEVETPI`: S -0.56, L +0.09, L -0.11, last I -0.52 -> `0.2*(-0.58) - 0.52 = -0.636` -> +0.636; TAP = (0.516 + 0.636)/2 = 0.576 (NetCTLpan prints 0.576). log10 form: 0.576/ln 10 = 0.2501 (IEDB 0.2496; residual from the unrounded matrix).
- **H3 (protein N-terminus).** `MSLLTEVET` at 1-9: no precursor: `-(0.2*(-0.38-0.34-0.11) + 0.72) = -(-0.166 + 0.72) = -0.554` (NetCTLpan -0.554). NetCTL 1.1 (missing residue contributes 0 to matrix column 1): MAGRSGDND has nonamer value -2.044 (hand: `-(0.2*(m1[M]+m2[A]+m3[G]) + m9[D])` = `-(0.2*(-0.38-0.25+1.70) + 1.83)` = `-(0.214 + 1.83)`); its pad-0 precursor `?MAGRSGDND` scores `-(0.2*(0 + m2[M] + m3[A]) + 1.83)` = `-(0.2*(-0.46-0.10) + 1.83)` = -1.718; mean `(-2.044 + -1.718)/2 = -1.881` (shipped example -1.881).
- **H4 (combined).** NetCTLpan `LLTEVETPI`: `0.679 + 0.225*0.853657 + 0.025*0.576 = 0.679 + 0.19207 + 0.0144 = 0.88547` (printed 0.88547). NetCTL example row 55: `3.6156 + 0.1*0.9988 + 0.05*2.8980 = 3.6156 + 0.09988 + 0.1449 = 3.86038` (printed 3.8604).
- **H5 (ProteaSMM).** `LLTEVETPI` ends at residue 11; window residues 6..15 = `EVETPIRNEW`; immuno score = `1.23437 + sum_j M_i[j][window_j] = 0.82017208` (IEDB 0.8202); constitutive `1.03283 + sum_j M_c[j][window_j] = 0.81205` (IEDB 0.8120).
- **H6 (IEDB composition).** `LLTEVETPI` immuno: processing = 0.8202 + 0.2496 = 1.0698 (service 1.0697), total = 1.0697 + (-log10 20.5 = -1.3118) = -0.2421 (service -0.2420).

---

## Assumptions (register)

1. **ASSUMPTION: input alphabet of the matrix models.** TAP and ProteaSMM matrices have 20 residue columns; residues outside `ACDEFGHIKLMNPQRSTVWY` (X, B, Z, U, `*`, gaps) have no entry, and the original tools' behaviour on them was not probed. The unit throws `ArgumentException`; lower case is upper-cased (the MHCflurry tool upper-cases; the matrix tools were not probed).
2. **ASSUMPTION: TAP for lengths 12..14.** The rule (N-terminal 3 + C-terminal, precursor average) is the published "arbitrary length" rule (S1, S2: 8-11 verified by the tool), applied unchanged to 12-14 (the library's class-I length range, `MhcClassIMaxPeptideLength`); no tool output exists for 12-14 because NetCTLpan supports 8-11.
3. **ASSUMPTION: windows leaving the protein.** The ProteaSMM score is defined only for a full P6..P4' window (D2: the IEDB service pads differently and its padding rule is undocumented); the unit reports "not available" (`false` / `NaN`) instead of inventing a padding.
4. **ASSUMPTION: no default proteasome type and no default MHC term.** The unit requires the caller to choose constitutive or immuno, and to supply the MHC score of the combined score.
5. **ASSUMPTION: scale of the supplied cleavage scores.** NetCTL / NetCTLpan weights are valid for NetChop 0..1 scores; the unit documents this and does not enforce it (the arithmetic is defined for any finite values).
6. **ASSUMPTION: even convolution kernels unsupported** (S9 point 5); the released networks are odd.

Everything else in the unit is sourced. Count: 6 (all are input-contract or scope statements; none is a numeric parameter).

---

## Recommendations for Test Coverage

1. **MUST:** TAP matrix identity - the 180 embedded values equal the oracle `matrices.smmtap_9` (and, through `tap_matrix_identity`, the NetCTL file). Evidence: S4 pt 3, S6 pt 1.
2. **MUST:** TAP of a single 9-mer, hand cases H1 (SYFPEITHI 0.976 in NetCTL sign) and the 27 `tappred` rows, within 1e-9. Evidence: S1 pt 3, S4 pt 3.
3. **MUST:** TAP of 8-, 9-, 10-, 11-mers in protein context (precursor average; peptide alone at position 1) equals the 469 NetCTLpan rows within 5e-4 (3-decimal printing). Evidence: S1 pt 3, S2 pt 3, S4 pt 4, H2, H3.
4. **MUST:** NetCTL-1.1 pad-zero policy reproduces row 1 of the shipped example (-1.881) and the other 114 rows (tap) within 5e-4. Evidence: S4 pt 2.
5. **MUST:** combined score arithmetic: NetCTL weights vs the 115 shipped rows within 1.5e-4; NetCTLpan weights vs the 469 rows within 2e-5. Evidence: S1 pt 1-2, S2 pt 1, S3, S4 pt 1,2,4, H4.
6. **MUST:** ProteaSMM score (immuno and constitutive) of every interior window of M2 equals the IEDB service within 1e-4 (4-decimal output), including H5. Evidence: S5 pt 3, S6 pt 2.
7. **MUST:** IEDB composition `processing = proteasome + TAP(log10)` and `total = processing - log10(IC50)` within 1e-4 given the service's own components (arithmetic only). Evidence: S5 pt 3, H6.
8. **MUST:** MHCflurry processing forward pass reproduces the five synthetic networks x 13 cases within 1e-6 (tool value, float32 network vs double reference), including peptide length 1, flank truncation/padding, lower case, X, tanh activation, no-average and one-sided flanks. Evidence: S8 pt 1-3, S9 pt 1-3.
9. **MUST:** BLOSUM62+X encoding table equals the oracle `blosum` row; input layout equals the 13 `encoding` rows. Evidence: S9 pt 1.
10. **MUST:** invalid peptide length (0, 16) throws; ensemble prediction is the arithmetic mean of the network outputs. Evidence: S9 pt 1, 4 and the `error` rows.
11. **MUST (hand-off, real weights):** the real 2020 ensembles reproduce the `real` rows (per network within 2e-6, ensemble within 2e-6) when the caller supplies the unpacked archive; reported, not silently skipped. Evidence: S9 pt 1-4, dataset D-MHCF.
12. **SHOULD:** invalid input contracts (null, empty, unsupported residue, length < 8 or > 14 for TAP, window outside protein, non-finite scores, negative weights, odd/even kernel, inconsistent array shapes). Evidence: assumptions 1-3, 6.
13. **SHOULD:** TAP log10 form vs IEDB within 3e-3 for interior peptides (documented residual of the service's unrounded matrix; D1 for protein start is excluded). Evidence: S5 pt 3.
14. **SHOULD:** cleavage lookup: the per-residue score of the peptide's C-terminal residue; weights presets exposed as constants with the documented values. Evidence: S3, S4 pt 1, S2.
15. **COULD:** PCM (Doennes 2005) and Ginodi (2008) matrices as additional cleavage models (epytope is the only source; no oracle tool output) - a later unit if wanted.
16. **COULD:** NetCTLpan percent-rank vs 200,000 random 9-mers (needs a reference set).
17. **COULD:** monotonicity invariants (combined score increases with each component for positive weights; TAP unchanged by changes to residues 4..L-1).

---

## LIMITATIONS.md proposal (text, not applied)

> **NEO-PROCESS-001 - NetChop (C-term 3.0 / 20S 3.0).** The proteasomal-cleavage neural networks of NetChop (Kesmir 2002, Nielsen 2005) are not implemented: their weights are distributed by DTU/CBS under an academic licence that forbids redistribution ("downloaded only by special agreement"), and the papers do not tabulate them. The library computes the NetCTL / NetCTLpan combined score from a per-residue cleavage vector that the caller supplies (for example the output of a locally licensed NetChop), and provides the ProteaSMM constitutive / immuno matrix model (IEDB) as a built-in alternative that is NOT interchangeable with NetChop in the NetCTL weights. MHCflurry antigen-processing weights are not shipped (135 MB, Apache-2.0); the caller supplies the released model directory. Not for clinical or diagnostic use.

---

## References

1. Larsen MV, Lundegaard C, Lamberth K, Buus S, Brunak S, Lund O, Nielsen M (2005). An integrative approach to CTL epitope prediction: a combined algorithm integrating MHC class I binding, TAP transport efficiency, and proteasomal cleavage predictions. Eur J Immunol 35:2295-2303. https://doi.org/10.1002/eji.200425811
2. Stranzl T, Larsen MV, Lundegaard C, Nielsen M (2010). NetCTLpan: pan-specific MHC class I pathway epitope predictions. Immunogenetics 62:357-368. https://doi.org/10.1007/s00251-010-0441-4 (open text https://pmc.ncbi.nlm.nih.gov/articles/PMC2875469)
3. Peters B, Bulik S, Tampe R, Van Endert PM, Holzhutter HG (2003). Identifying MHC class I epitopes by predicting the TAP transport efficiency of epitope precursors. J Immunol 171:1741-1749. https://doi.org/10.4049/jimmunol.171.4.1741 (abstract only)
4. Nielsen M, Lundegaard C, Lund O, Kesmir C (2005). The role of the proteasome in generating cytotoxic T-cell epitopes: insights obtained from improved predictions of proteasomal cleavage. Immunogenetics 57:33-41. https://doi.org/10.1007/s00251-005-0781-7 (not opened)
5. Kesmir C, Nussbaum AK, Schild H, Detours V, Brunak S (2002). Prediction of proteasome cleavage motifs by neural networks. Protein Eng 15:287-296. https://doi.org/10.1093/protein/15.4.287 (not opened)
6. Tenzer S, Peters B, Bulik S, Schoor O, Lemmel C, Schatz MM, Kloetzel PM, Rammensee HG, Schild H, Holzhutter HG (2005). Modeling the MHC class I pathway by combining predictions of proteasomal cleavage, TAP transport and MHC class I binding. Cell Mol Life Sci 62:1025-1037. https://doi.org/10.1007/s00018-005-4528-2 (not opened)
7. Doennes P, Kohlbacher O (2005). Integrated modeling of the major events in the MHC class I antigen processing pathway. Protein Sci 14:2132-2140. https://doi.org/10.1110/ps.051352405 (https://pmc.ncbi.nlm.nih.gov/articles/PMC2279325)
8. O'Donnell TJ, Rubinsteyn A, Laserson U (2020). MHCflurry 2.0: improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing. Cell Syst 11:42-48.e7. https://doi.org/10.1016/j.cels.2020.06.010 ; preprint https://www.biorxiv.org/content/10.1101/2020.03.28.013714v2
9. IEDB Analysis Resource, MHC-I processing predictions: https://tools.iedb.org/processing/help/ ; API https://tools.iedb.org/main/tools-api/
10. IEDB_NetChop-3.0 distribution (NetCTL 1.1, NetCTLpan 1.1, NetChop 3.1): https://downloads.iedb.org/tools/netchop/3.0/
11. epytope 4.0.1 (BSD-3-Clause): https://pypi.org/project/epytope/4.0.1/ ; Schubert B et al. (2016) Genome Med 8:9 (EpiToolKit/epytope), https://doi.org/10.1186/s13073-016-0262-2 (cited via the package, not opened)
12. mhcflurry 2.5.45 (Apache-2.0): https://pypi.org/project/mhcflurry/2.5.45/ ; weights https://github.com/openvax/mhcflurry/releases/download/pre-2.0/models_class1_presentation.20200611.tar.bz2

---

## Change History

- **2026-12-23**: Initial Evidence (phase U1/U2, batch B31).
