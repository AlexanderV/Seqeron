# Evidence Artifact: DISORDER-PRED-001

**Test Unit ID:** DISORDER-PRED-001
**Algorithm:** Disorder Prediction (Intrinsically Disordered Protein Prediction)
**Date Collected:** 2026-02-10

---

## Online Sources

### Campen et al. (2008) — TOP-IDP Scale (Primary Source)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC2676888/
**Citation:** Campen A, Williams RM, Brown CJ, Meng J, Uversky VN, Dunker AK (2008). "TOP-IDP-Scale: A New Amino Acid Scale Measuring Propensity for Intrinsic Disorder." Protein Pept Lett. 15(9):956-963. PMC2676888, PMID 18991772.
**Accessed:** 2026-02-11
**Authority rank:** 1 (Peer-reviewed, primary research, Table 2 provides exact numerical values)

**Key Extracted Points:**

1. **TOP-IDP scale:** An optimized amino acid scale for discriminating between order and disorder. Developed by surveying 517 amino acid scales and applying simulated annealing to maximize discrimination (ARV = 0.761, 11% improvement over the best existing scale).
2. **Table 2 values:** The 20 amino acid scale values from order-promoting to disorder-promoting: W(-0.884), F(-0.697), Y(-0.510), I(-0.486), M(-0.397), L(-0.326), V(-0.121), N(0.007), C(0.020), T(0.059), A(0.060), G(0.166), R(0.180), D(0.192), H(0.303), Q(0.318), K(0.586), S(0.341), E(0.736), P(0.987).
3. **Prediction cutoff:** 0.542 based on maximum-likelihood methods.
4. **Window size:** 21 residues used for evaluation.
5. **Confirms Dunker (2001) classification:** Order-promoting = {W, C, F, I, Y, V, L, N}; Disorder-promoting = {A, R, G, Q, S, P, E, K}.

### Wikipedia — Intrinsically Disordered Proteins

**URL:** https://en.wikipedia.org/wiki/Intrinsically_disordered_proteins
**Accessed:** 2026-02-10 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 3

**Key Extracted Points:**

1. **Definition:** Intrinsically disordered proteins (IDPs) are proteins that lack fixed or ordered 3D structure under physiological conditions. They exist as dynamic ensembles of interconverting structures.
2. **Disorder-promoting amino acids:** IDPs are characterized by high proportion of polar and charged amino acids (Gln, Ser, Pro, Glu, Lys, and on occasion Arg and Gly), and of Ala — these are disorder-promoting.
3. **Order-promoting amino acids:** IDPs have low content of bulky hydrophobic amino acids (Val, Leu, Ile, Met, Phe, Trp, Tyr) and of Cys as well as Asn.
4. **TOP-IDP scale:** Campen et al. (2008) derived the TOP-IDP scale ranking amino acids from most disorder-promoting to most order-promoting based on fractional difference between disordered and ordered proteins.
5. **Charge-hydropathy model:** Uversky et al. (2000) showed IDPs can be distinguished from structured proteins by a combination of low mean hydropathy and high mean net charge — the charge-hydropathy (CH) plot.
6. **MoRFs:** Molecular Recognition Features (MoRFs) are short segments within disordered regions that undergo disorder-to-order transition upon binding to a specific partner (Mohan et al. 2006).
7. **Prevalence:** ~33% of eukaryotic proteins contain long (>30 residues) disordered regions.

### Wikipedia — Hydrophilicity Plot (Kyte-Doolittle Scale)

**URL:** https://en.wikipedia.org/wiki/Hydrophilicity_plot
**Accessed:** 2026-02-10 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 3

**Key Extracted Points:**

1. **Source:** Kyte & Doolittle (1982). "A simple method for displaying the hydropathic character of a protein." J Mol Biol. 157(1):105-132.
2. **Scale values (all 20 standard amino acids):**

| Amino Acid | Code | Hydropathy |
|------------|------|------------|
| Isoleucine | I | 4.5 |
| Valine | V | 4.2 |
| Leucine | L | 3.8 |
| Phenylalanine | F | 2.8 |
| Cysteine | C | 2.5 |
| Methionine | M | 1.9 |
| Alanine | A | 1.8 |
| Glycine | G | -0.4 |
| Threonine | T | -0.7 |
| Serine | S | -0.8 |
| Tryptophan | W | -0.9 |
| Tyrosine | Y | -1.3 |
| Proline | P | -1.6 |
| Histidine | H | -3.2 |
| Glutamic acid | E | -3.5 |
| Glutamine | Q | -3.5 |
| Aspartic acid | D | -3.5 |
| Asparagine | N | -3.5 |
| Lysine | K | -3.9 |
| Arginine | R | -4.5 |

3. **Range:** Values span from -4.5 (most hydrophilic, Arg) to 4.5 (most hydrophobic, Ile).
4. **Window method:** Sliding window approach averages hydropathy over a window of consecutive residues.

### Wikipedia — Amino Acid (Properties Table)

**URL:** https://en.wikipedia.org/wiki/Amino_acid
**Accessed:** 2026-02-10 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 3

**Key Extracted Points:**

1. **Confirming Kyte-Doolittle values:** The amino acid properties table (ref 66 = Kyte & Doolittle 1982) lists the same hydropathy scores as the Hydrophilicity plot article, cross-validating all 20 values.
2. **Charge at pH 7:** Three amino acids with side chains that are cations at neutral pH: Arginine (R, +1), Lysine (K, +1), and Histidine (H, pKa=6.0, ~10% protonated). Two amino acids are anions: Aspartate (D, -1), Glutamate (E, -1).
3. **Proline flexibility:** Proline's cyclic side chain makes it particularly inflexible when incorporated into proteins, disrupting alpha-helices — this is why it promotes disorder.
4. **Glycine flexibility:** Glycine's lack of side chain provides unique flexibility among amino acids — it provides conformational flexibility that favors disorder.

---

## Documented Corner Cases and Failure Modes

### From Wikipedia (IDP article)

1. **Short sequences below window size:** When the input protein is shorter than the sliding window, boundary effects dominate and predictions are less reliable.
2. **Flanking ordered regions:** Disorder scores at the boundaries of ordered/disordered transitions may be unreliable due to window averaging effects.
3. **Unknown amino acids:** Non-standard amino acid codes (X, B, Z, etc.) are not part of the Kyte-Doolittle or disorder propensity scales.

### From Implementation Analysis

1. **Single-residue input:** Window of size 1 has no averaging context; score is based solely on that residue's properties.
2. **Homopolymeric sequences:** All-same-residue proteins (e.g., poly-P, poly-I) produce uniform per-residue TOP-IDP scores with no window-averaging benefit.

---

## Test Datasets

### Dataset: Kyte-Doolittle Hydropathy Scale

**Source:** Kyte & Doolittle (1982), confirmed by Wikipedia "Hydrophilicity plot" and "Amino acid" articles

| Amino Acid | Code | Hydropathy Value |
|------------|------|-----------------|
| A | A | 1.8 |
| R | R | -4.5 |
| N | N | -3.5 |
| D | D | -3.5 |
| C | C | 2.5 |
| Q | Q | -3.5 |
| E | E | -3.5 |
| G | G | -0.4 |
| H | H | -3.2 |
| I | I | 4.5 |
| L | L | 3.8 |
| K | K | -3.9 |
| M | M | 1.9 |
| F | F | 2.8 |
| P | P | -1.6 |
| S | S | -0.8 |
| T | T | -0.7 |
| W | W | -0.9 |
| Y | Y | -1.3 |
| V | V | 4.2 |

### Dataset: Charge at pH 7

**Source:** Wikipedia "Amino acid" article (side chain ionization properties)

| Amino Acid | Code | Charge |
|------------|------|--------|
| R | R | +1.0 |
| K | K | +1.0 |
| H | H | +0.1 (pKa 6.0, ~10% protonated) |
| D | D | -1.0 |
| E | E | -1.0 |
| All others | - | 0.0 |

### Dataset: Disorder-Promoting Classification

**Source:** Wikipedia IDP article, Dunker et al. (2001)

| Classification | Amino Acids |
|---------------|-------------|
| Disorder-promoting | A, R, G, Q, S, P, E, K |
| Order-promoting | W, C, F, I, Y, V, L, N |
| Neutral/borderline | D, T, H, M |

### Dataset: TOP-IDP Disorder Propensity Scale

**Source:** Campen et al. (2008) "TOP-IDP-Scale: A New Amino Acid Scale Measuring Propensity for Intrinsic Disorder." Protein Pept Lett 15(9):956-963. PMC2676888, PMID 18991772. Table 2.

| Amino Acid | Code | TOP-IDP Value | Classification |
|------------|------|--------------|----------------|
| W | W | -0.884 | Order-promoting |
| F | F | -0.697 | Order-promoting |
| Y | Y | -0.510 | Order-promoting |
| I | I | -0.486 | Order-promoting |
| M | M | -0.397 | Ambiguous |
| L | L | -0.326 | Order-promoting |
| V | V | -0.121 | Order-promoting |
| N | N | 0.007 | Order-promoting |
| C | C | 0.020 | Order-promoting |
| T | T | 0.059 | Ambiguous |
| A | A | 0.060 | Disorder-promoting |
| G | G | 0.166 | Disorder-promoting |
| R | R | 0.180 | Disorder-promoting |
| D | D | 0.192 | Ambiguous |
| H | H | 0.303 | Ambiguous |
| Q | Q | 0.318 | Disorder-promoting |
| S | S | 0.341 | Disorder-promoting |
| K | K | 0.586 | Disorder-promoting |
| E | E | 0.736 | Disorder-promoting |
| P | P | 0.987 | Disorder-promoting |

**Ranking (order→disorder):** W, F, Y, I, M, L, V, N, C, T, A, G, R, D, H, Q, S, K, E, P

---

## Assumptions

None. All parameters traceable to published peer-reviewed sources:
- Disorder propensity: TOP-IDP scale — Campen et al. (2008) Table 2.
- Prediction cutoff (0.542): Campen et al. (2008) maximum-likelihood.
- Classification: Dunker et al. (2001) disorder/order/ambiguous sets.
- Hydropathy: Kyte & Doolittle (1982).

---

## Recommendations for Test Coverage

1. **MUST Test:** TOP-IDP propensity values for all 20 amino acids match Campen et al. (2008) Table 2 — M8
2. **MUST Test:** Disorder-promoting classification matches Dunker et al. (2001): {A, R, G, Q, S, P, E, K} — M9
3. **MUST Test:** Order-promoting classification matches Dunker et al. (2001): {W, C, F, I, Y, V, L, N} — M10
4. **MUST Test:** Ambiguous amino acids {D, H, M, T} are NOT disorder-promoting — M10b
5. **MUST Test:** Hydrophobic sequences (poly-I) produce low disorder scores — Uversky et al. (2000) — M4
6. **MUST Test:** Charged/polar sequences (poly-E, poly-P) produce high disorder scores — Uversky et al. (2000) — M5, M6
7. **MUST Test:** Empty sequence returns zero-initialized result — M1
8. **MUST Test:** Residue predictions count equals sequence length — M2
9. **MUST Test:** All disorder scores are in [0, 1] range — M3
10. **MUST Test:** Case insensitivity — M7
11. **MUST Test:** Residue predictions have correct positions — M13
12. **SHOULD Test:** DisorderPromotingAminoAcids property contains all 8 Dunker disorder-promoting AA — M11
13. **SHOULD Test:** OrderPromotingAminoAcids property contains all 8 Dunker order-promoting AA — M12
14. **SHOULD Test:** CalculateHydropathy returns mean Kyte-Doolittle value — C4
15. **SHOULD Test:** AmbiguousAminoAcids property contains {D, H, M, T} — C3
16. **SHOULD Test:** Three classification sets are disjoint and cover all 20 AA — C5
17. **COULD Test:** Performance on long sequences — O(n) complexity claim

---

## References

1. Kyte J, Doolittle RF (1982). "A simple method for displaying the hydropathic character of a protein." J Mol Biol. 157(1):105-132. PMID 7108955.
2. Dunker AK, et al. (2001). "Intrinsically disordered protein." J Mol Graph Model. 19(1):26-59.
3. Uversky VN, Gillespie JR, Fink AL (2000). "Why are "natively unfolded" proteins unstructured under physiologic conditions?" Proteins. 41(3):415-427.
4. Campen A, et al. (2008). "TOP-IDP-Scale: A New Amino Acid Scale Measuring Propensity for Intrinsic Disorder." Protein Pept Lett. 15(9):956-963.
5. Mohan A, et al. (2006). "Analysis of molecular recognition features (MoRFs)." J Mol Biol. 362(5):1043-1059.
6. Shannon CE (1948). "A Mathematical Theory of Communication." Bell System Technical Journal. 27(3):379-423.
7. Wikipedia. "Intrinsically disordered proteins." https://en.wikipedia.org/wiki/Intrinsically_disordered_proteins
8. Wikipedia. "Hydrophilicity plot." https://en.wikipedia.org/wiki/Hydrophilicity_plot
9. Wikipedia. "Amino acid." https://en.wikipedia.org/wiki/Amino_acid

---

## Change History

- **2026-09-28** (review-2026-09 B15): Re-confirmed via WebSearch snippets of PMC2676888 that ⟨TOP-IDP⟩ (global and window-by-window) is computed on the scale normalized to min 0 / max 1 and compared with the ML cutoff 0.542 (I = −(⟨TOP-IDP⟩ − 0.542)); localCIDER 0.1.21 (`backend/sequence.py: fraction_disorder_promoting`) independently reproduces the TOP-IDP ranking split (order: W,F,Y,I,M,L,V,N,C). Independent Python recomputation on α-synuclein (P37840): content 102/140, mean 0.5766836603, regions [10–43],[47–66],[94–139]. Hydropathy cross-checked vs Biopython 1.88 `ProtParamData.kd` / `gravy()` (α-syn −0.402857). `CalculateHydropathy` now delegates to `SequenceStatistics.CalculateHydrophobicity`; `windowSize < 1` rejected.
- **2026-02-12**: Current state: pure TOP-IDP averaging with published cutoff 0.542. All parameters from Campen et al. (2008), Dunker et al. (2001), Kyte & Doolittle (1982).

---

## metapredict BiLSTM disorder predictor (audit R3-A10, B15, 2026-12-26)

**Sources opened:** PyPI sdist `metapredict-3.1.1.tar.gz` (github.com/idptools/metapredict): `LICENSE` (MIT, (c) 2020 Ryan Emenecker, Holehouse Lab), `pyproject.toml` (`license = "MIT"`), `metapredict/backend/encode_sequence.py` (one-hot, column order `ACDEFGHIKLMNPQRSTVWY`, uppercase, invalid residue -> `ValueError`), `backend/architectures.py` (`BRNN_MtM`: `nn.LSTM(20, hidden, layers, batch_first, bidirectional)` -> `Linear(2*hidden, 1)`; `BRNN_MtM_lightning`: LSTM -> `LayerNorm(2*hidden)` -> `Linear`), `backend/network_parameters.py` (V1 `meta_predict_disorder_100e_v1.pt` hidden 5 x 1 layer; V2 `metameta_2_7_22_nl2_hs20_b32_V3.pt` hidden 10 x 2; V3 `epoch099_val_loss1107.08.ckpt` hidden 52 x 2, 1 linear layer), `backend/predictor.py` (output has no sigmoid; `np.clip(outputs, 0, 1)` then rounding to 4 decimals), `parameters.py` (thresholds 0.42 V1, 0.5 V2/V3). Papers: Emenecker, Griffith & Holehouse 2021 Biophys J 120:4312-4319 (V1), the 2022 bioRxiv update (V2), V3 (2024; real AlphaFold pLDDT labels smoothed over 25 residues, per `network_parameters.py` 'info').

**Weights and licence decision:** the package, including `networks/*.pt|ckpt`, is MIT-licensed. The networks were trained to reproduce a consensus of third-party disorder predictors (V1/V2) and AlphaFold pLDDT (V3); the MIT notice does not address the terms of those training labels, so redistribution rights are not unambiguous. Decision: **weights are not bundled**; the caller supplies the files from their `metapredict` installation (`MetapredictNetwork.LoadFromPath`, MCP `networkPath` / `SEQERON_METAPREDICT_DATA`), the same pattern as MoRFchibi. The loader reads the original files directly (zip and legacy torch containers, pytorch-lightning checkpoints; `TorchCheckpoint` extended with float/long/append opcodes, nested `state_dict`, legacy storage layout), so no conversion step is needed. Tests use synthetic seeded networks of the real architectures (own values, no third-party weights).

**Oracle:** unmodified `architectures.py` + `encode_sequence.py` of the sdist, torch 2.16.0 CPU; `tools/review/oracles/B15/metapredict/gen_oracle.py` (synthetic mode writes the committed test networks and `metapredict_synth_oracle.tsv`; `real` mode runs the real files). Real files, six sequences (p53 TAD, alpha-synuclein, ubiquitin, poly-E, `GSAK`, mixed case) x V1/V2/V3: max |C# - torch| = 2.5e-7 (V1 2.5e-7, V2 1.1e-7, V3 2.1e-7). The C# forward pass uses double arithmetic on the float32 weights; the float32 torch reference itself deviates from float64 by up to ~1e-6 on ill-conditioned (LayerNorm) networks, so a float32 C# port could not be held to 1e-6 (observed 1.7e-6 against torch on a synthetic V3 network).

**Domain decomposition and pLDDT (audit R4-A7, B15, 2026-12-30).** The R3 statement "not ported / separate methods" is withdrawn: both are in the same MIT sdist and are implemented.

**Sources opened (R4-A7):** PyPI sdist `metapredict-3.1.1.tar.gz`: `metapredict/backend/domain_definition.py` (`get_domains`: Savitzky-Golay `polynomial_order = 3`, `window_size = 2*minimum_IDR_size` (min 5; shrunk to the sequence length; made odd; `polynomial_order < window`), `scipy.signal.savgol_filter` default `mode='interp'`, `np.clip(0, 1)`, then `__build_domains_from_values`: binarise `> threshold`; short-input rule `len < minimum_IDR_size or len < 3*gap_closure+1` -> one IDR iff `mean(B) >= threshold`; gap closing `g = 1..gap_closure` with the p1..p4 sliding window; IDR removal by `str.replace` on `'-' + bits + '-'` for run lengths `1..minimum_IDR_size`; extraction of stretches and gaps; relaxed re-evaluation of gaps `< minimum_folded_domain` (mean `> 0.75 thr`), `< 35` (`0.35 thr`), `< 20` (`0.25 thr`), or `minimum_folded_domain` for all three with `override_folded_domain_minsize`; merge of adjacent domains), `backend/cython/domain_definition.pyx` (the default implementation: the same algorithm with typed loops; compiled here from the sdist source with Cython 3.3.2 and asserted identical to the pure-Python one on every oracle case), `meta.py` (`predict_disorder_domains`, `predict_disorder_domains_from_external_scores`: `valid_range(threshold, 0, 1)`, defaults 12 / 50 / 10), `backend/predictor.py` (`predict(return_domains=True)` runs `get_domains` on the default-rounded (4 decimals, float32) scores; `predict_pLDDT`: multiplier V1 1 / V2 100 (decimals: 0.01 / 1), clip `[0, 100]` or `[0, 1]`, `return_as_disorder_score` forces decimals and maps `1 - (x - base) / (top - base)` with 0.35 / 0.95), `backend/network_parameters.py` (`pplddt_networks`: V1 `alpha_fold_networkV7_hs100_nL2_200e_all_prot.pt` = `BRNN_MtM` 100 x 2, V2 `epoch019_val_loss1477.45.ckpt` = `BRNN_MtM_lightning` hidden 29, 1 layer, 1 linear layer), `backend/ppLDDT/networks/` (the two files exist in the sdist: the pLDDT networks are shipped, not a separate download), `parameters.py` (`DEFAULT_NETWORK_PLDDT = 'V2'`), `data/test_data.fasta` (five UniProt records: Q8N6T3, O43150, Q94JM3, Q64364, P40946).

**Decisions.** (1) The domain algorithm is pure arithmetic on a score vector, so it is a public method on scores (`PredictDisorderDomains`, any predictor) plus the network composition (`PredictMetapredictDomains`). The smoothing is the canonical `StatisticsHelper.SavitzkyGolayFilter(..., Interp)` (no second filter). (2) The reference's IDR-removal quirk is kept: one non-overlapping `replace` pass per run length, so e.g. `01010` keeps its middle 1 (the oracle was produced by the unmodified code). (3) pLDDT networks use the same loader, `MetapredictNetwork.LoadFromPath(path, PlddtVersion)` (directory search also under `metapredict/backend/ppLDDT/networks`), so no second reader; weights are caller-supplied under the same licence decision as the disorder networks (trained on AlphaFold2 pLDDT).

**Oracle (domains).** `tools/review/oracles/B15/metapredict/gen_domains_oracle.py`: (a) 160 score-profile cases (20 profiles incl. n = 1, 2, 3, 11, 24, 25, 30, 31, constant 0 / 1 / 0.4199999 / 0.4200001 / 0.5, noisy block profiles up to 700 residues; 8 parameter sets incl. threshold 0.3 / 0.42 / 0.65, minimum IDR size 0 / 1 / 5 / 20 / 40, gap closure 0 / 1 / 4, folded domain 1 / 30 / 80 with override) through the unmodified `get_domains`, pure Python and Cython (identical on all 160); (b) the three synthetic networks x the five FASTA records x two thresholds through the unmodified `predict()` flow (float32 forward, clip, `np.round(., 4)`) + `get_domains`. C# equals on all boundaries; smoothed score within 1e-12. **Real networks (V1, V2, V3 x the five records; run locally, not committed):** `PredictMetapredictDomains` gives identical IDR / folded boundaries to `predict_disorder_domains` in **15 / 15** cases (e.g. Q94JM3 V1: IDR 0-50, 352-539, 663-738, 819-859; O43150 V3: IDR 0-14, 282-318, 696-946).

**Oracle (pLDDT).** `gen_plddt_oracle.py` runs the unmodified `predict_pLDDT` end to end on SYNTHETIC seeded networks of the two real architectures (V1 `BRNN_MtM` 6 x 2 state dict, V2 lightning checkpoint 9 x 1 + LayerNorm; 7 output modes: default, decimals, disorder score default / custom base+top, unnormalized, unrounded, unnormalized unrounded; 5 sequences). Real V1/V2 files, 5 sequences x 7 modes x 2 networks (4270 values, run locally): unrounded modes max |C# - torch| = 1.9e-5 (values up to 600 on the 0-100 scale, float32 reference), rounded modes: 4223 values equal to <= 5e-8 and 47 (1.1%) one 4-decimal step apart (a float32 value within its own error of a rounding tie; the C# value is computed in double from float32 weights).

**Known float limit (not a simplification).** A smoothed value within about 1e-15 of the threshold (e.g. a constant profile exactly at the threshold) is classified by the sign of an ulp, which scipy's least-squares coefficients and `SolveLinearSystem` weights can decide differently; the oracle avoids exact ties (`0.4199999`, `0.4200001`) and the XML doc of `PredictDisorderDomains` states it.

**Not covered (state after R5-A10):** graphics (`graph_disorder`, `graph_pLDDT`) are matplotlib figures without a numerical result. `predict_all`, `percent_disorder`, `predict_disorder_fasta` and `predict_pLDDT_fasta` are implemented (F179-F180).

## FoldIndex / Uversky charge-hydropathy (audit R5-A6.1, F179)

Sources opened: `raw.githubusercontent.com/mtthchrtr/sherlocc/master/sherlocc.pl` (1223 lines; `%hydro`, `%charge` l. 3-5, window placement l. 551-556, FoldIndex block l. 687-744); Uversky, Gillespie & Fink 2000 Proteins 41:415 and Prilusky et al. 2005 Bioinformatics 21:3435 (formula and window 51 as quoted in the Sherlocc README / the task; the papers' pages were not opened). **Oracle:** the unmodified FoldIndex block run with perl 5.38 on gap-free rows (`tools/review/oracles/B15/foldindex/gen_foldindex_oracle.py`, `foldindex_sherlocc_oracle.tsv`): 9 sequences x windows 51 / 21 / 20 / 5 / 1. `PredictFoldIndex(sequence, window, sherloccRounding: true)` equals it to 1e-12 on all 45 rows (3-decimal hydropathy table = `round((KD + 4.5) / 9, 3)` of `ProteinPhysicochemistry.KyteDoolittle`, means and value as `%.3f`); the default unrounded formula stays within 0.0035. Even windows: `right = (w - 1) / 2` rounded down, `left = w - 1 - right`. Unfolded = value < 0 (the paper rule); Sherlocc's "conservative" intervals (> 25 columns) = `minimumUnfoldedLength: 26`. Sherlocc's treatment of a value of exactly 0 inside a run (neither < 0 nor > 0, run continues) is a quirk of its column loop and is not copied.

## IsUnstruct 2.02 (audit R5-A6.3, F180)

Sources opened: `http://bioinfo.protres.ru/IsUnstruct/` (HTTP 200, web server page, download link) and `IsUnstruct_2.02.tar.gz` (22 kB: `is_unstruct.cpp`, `pred_del.cpp`, `pred_del.hpp`, `makefile`, plus the shipped binary which was neither run nor inspected). The whole method is in `pred_del.cpp`: 21 residue energies, `a_init`, `fs_n`, `fs_c` per pattern option (`SetPoten`, default `opt_type = 1`), 171 tag patterns, forward / backward log-space recursions (`PredictNC`, `PredictCN`, `E_Add`), `plp = exp(-elp + e3d) / (1 + ...)`. **Oracle:** `pred_del.cpp` compiled from source with g++ plus a 10-line driver printing `plp` with `%.17g` (`tools/review/oracles/B15/isunstruct/gen_isunstruct.py`, `isunstruct_oracle.tsv`: 11 sequences x 3 pattern options, 33 rows incl. tag, TEV-site and GFP-C-terminal His-tag cases). `PredictIsUnstruct` equals it to 1e-12 (pattern flags exact). The program's own long output (3 decimals) agrees. The archive states no licence; the numbers are the method's published parameters and are used with attribution. The four other `opt_type` rows are marked "for authors only" by the program and are not exposed.

## metapredict predict_all / percent_disorder / FASTA batch (audit R5-A10, F181)

Sources: metapredict 3.1.1 sdist `meta.py` (`predict_all` l. 628, `percent_disorder` l. 1501, `predict_disorder_fasta` l. 1610, `predict_pLDDT_fasta` l. 1730), protfasta 0.1.28 (`io.py read_fasta`, `_configs.py STANDARD_CONVERSION`). **Oracle:** `gen_all_oracle.py` imports the unmodified `metapredict.meta` and replaces only `predictor.get_model` by the five synthetic seeded networks: `metapredict_synth_all_oracle.tsv` (8 sequences), `metapredict_synth_percent_oracle.tsv` (108 cases, both modes), `metapredict_synth_fasta.fasta` + `_oracle.tsv` (4 messy records x V1-V3 disorder, V1-V2 pLDDT). The C# calls are the existing per-sequence functions with the reference defaults (4-decimal float32 rounding; tolerance 1.1e-4 = one rounding step); percentages equal to 1e-9 (Python `round(., 3)` = exact-decimal printf rounding). FASTA records are prepared by protfasta's rules (`convert`: B->N U->C X->G Z->Q, delete `*`, `-`, blank; duplicate header, empty record, residue still invalid -> error; the six `invalid_sequence_action` values verified against protfasta on a three-record file).

## Source check of the other open sequence-only predictors (audit R5-A6.3)

| Predictor | Opened | Status |
|---|---|---|
| IsUnstruct | above | implemented |
| RONN (Yang 2005) | `www.strubi.ox.ac.uk/RONN` HTTP 403 (proxy), SourceForge 404; BioJava `biojava-protein-disorder` on raw.githubusercontent.com: `ORonn.java`, `ORonnModel.java`, `ModelLoader.java`, `RonnConstraint.java`, `Jronn.java` and `src/main/resources/org/biojava/nbio/ronn/model0..9.rec` (HTTP 200, plain text) | implemented (F196, below) |
| DynaMine (Cilia 2014) | `dynamine.ibsquare.be` unreachable; PyPI `b2bTools` 3.0.9 wheel (GPLv3): `singleSeq/DynaMine/Predictor.py` and `models/<type>/read<W>.model[_new].pkl.bz2` (plain pickled dictionaries, read with the wheel's own loader; no compiled binary involved) | implemented (F197, below) |
| fLPS (Harrison 2017) | `github.com/pmharrison/flps` HTTP 403; raw README (66 bytes) and LICENSE (1541 bytes) reachable, no source file name found (Makefile / flps.c / fLPS.c / src/ 404) | not obtainable from the reachable hosts: BLOCKED (not a disorder predictor; compositional bias, binomial statistics) |

## RONN (audit R5-A6b, F196)

Sources opened: BioJava `biojava-protein-disorder` (raw.githubusercontent.com, master): `ORonnModel.java` (the algorithm: for every 19-residue window and every prototype the maximum BLOSUM-table alignment score `rho1` over the prototype's 19-mers, the prototype's self-score `rho0` of that 19-mer, `est += W * exp((rho1 - rho0) / rho0)`; two Gaussians with the model's `mu0/mu1/sigma0/sigma1` give `pDisor = w fDisor / ((1 - w) fOrder + w fDisor)`; per-residue mean over the covering windows), `ORonn.java` (`call()`: ten models summed in float, divided by 10), `ModelLoader.java` (`modelN.rec` format: count, window 19, then sequence / weight lines), `RonnConstraint.java` (INDEX, the substitution table, the ten thresholds, `DEFAULT_DISORDER = 0.53f`, minimum length), `Jronn.java` (`scoresToRanges`: score rounded to two decimals, `> 0.5`) and the ten `modelN.rec` files (649 to 674 prototypes each, plain text, copied unchanged to `Resources/Ronn/`). The module POM states LGPL v2.1, the JRONN help text Apache 2.0; the original RONN data licence is not stated (owner decision, B15 "Open owner decisions").

**Oracle:** `tools/review/oracles/B15/ronn/gen_ronn.py` downloads those sources, compiles `ModelLoader`, `ORonnModel` and `RonnConstraint` unmodified with `javac` (tiny slf4j stubs) and runs a driver that does exactly `ORonn.call()`; `ronn_oracle.tsv` holds the Java floats for 10 sequences (20-110 residues, ordered, disordered, `X/B/J/O/U`) x 3 disorder priors (0.53, 0.5, 0.7) plus a dump of the thresholds, the substitution table and INDEX. The C# port reproduces the single-precision arithmetic (float sums, `(float)(est + W * exp(..))`); 2e-6 is the Java float resolution; the table, INDEX and thresholds are compared cell by cell.

Findings of the cross-check: (1) the table of `RonnConstraint.Blosum62` is **not** BLOSUM62: 38 of the 400 cells differ (the T row / column and the V column among them, e.g. A-T -1 instead of 0, T-T 4 instead of 5, V-M -2 instead of 1) and it is asymmetric in 26 cells; the first C# draft used the canonical `ProteinAligner.Score` and failed the oracle at 0.04 per residue, so the table is reproduced as RONN's own data (`RonnBlosum`, rows = query, columns = prototype) and locked by a test. (2) The reference accepts the letters A-Y through INDEX (B, J, O, U, X read as alanine) and fails (index out of range) on Z; the port rejects Z and non-letters. (3) JRONN rejects sequences of 19 or fewer residues (`isValidSequence`: length > 19); the model itself scores 19. (4) JRONN's `scoresToRanges` ignores a trailing one-residue run and labels runs with an off-by-one end; the port reports maximal runs of the same rounded-score call instead (a decision, tested against the per-residue calls).

## DynaMine (audit R5-A6b, F197)

Sources opened: PyPI `b2bTools` 3.0.9 (wheel, GPL-3; `singleSeq/DynaMine/Predictor.py`, `models/{backbone,sidechain,ppII,coil,sheet,helix}/read<W>.model[_new].pkl.bz2`, `models/backbone/README.txt`; the wheel's `general/Io.py` upper-cases every input sequence). Method: Cilia et al. 2013 Nat Commun 4:2741 and 2014 NAR 42:W264 (not opened; the algorithm is read from the reference code): value(residue) = bias + sum over the window offsets of correction[offset][amino acid at that position]; the pickles hold, per window size, `bias` and per position a list of (correction, residue set) which `loadModels` sums per amino acid; `adjustModels` sets the padding column '-' to the median of the outlier-filtered column (Tukey fences on the 22 values); padding is '-' outside the sequence; unknown characters are X; the window is selected by length (> 51: 51; 25-51: 25; 19-24: 19; 5-18: the largest odd size up to the length; < 5: no prediction).

**Oracle:** `tools/review/oracles/B15/dynamine/gen_dynamine.py` installs nothing into the repository: it imports the unmodified wheel (`pip install b2btools==3.0.9`), writes the model table from the object's own `modelDict` / `modelBias` after `adjustModels` (`dynamine_models.txt`, 495,787 bytes: 6 types x 12-13 windows, Python `repr` doubles, nothing copied by hand) and the predictions of `DynaMine.predictSeqs` for 16 sequences (4 to 300 residues, lower case, B/Z/U/O/J/`*`/`-`, every automatic window 5, 7, 11, 17, 19, 25, 51 and the 4-residue no-prediction case) x six types = 96 tracks (`dynamine_oracle.tsv`). The C# port keeps the loop order of `computePredictions`, so the sums agree to 1e-12 (observed bit-equal). The six outputs: backbone and side-chain S2 (RCI-S2 trained, backbone > 0.8 rigid, < 0.69 flexible), PPII, coil, sheet and helix propensities; values are not clipped (as the wheel's Predictor). The wheel's other tools (EFoldMine, Agmata, DisoMine, PSPer) are separate predictors and are not part of this method.

## PSIPRED 4.1 single sequence, EFoldMine, DisoMine (audit R6-A7, A7.2, F240-F243)

Sources opened: PyPI `b2bTools` 3.0.9 wheel (GPL-3): `singleSeq/EFoldMine/Predictor.py` and `models/efoldmine_converted.cPickle` (scikit-learn 1.0.2 `SVC`, RBF, gamma 0.04, 2186 support vectors of 25 features, intercept -6.218, probA -1.00384, probB -1.79802, classes 0 / 1), `singleSeq/DisoMine/Predictor.py` and `disomine_converted.mtorch` (torch pickle of `gru1`: bidirectional GRU 54 -> 30 with stored initial states, `MaxPool1d(2)` over the 60 outputs, Linear 30-ReLU-30-ReLU-1-Sigmoid; the old `gru80_final.mtorch` is an unused non-archive file), `runpsipred_single.py`; github.com/psipred/psipred master (4.1, GPL-3): `src/seq2mtx.c`, `sspred_avpred.c`, `sspred_hmulti.c` and `data/weights.dat`, `.dat2`, `.dat3`, `weights_p2.dat` (plain text; byte-identical to the weights in the wheel).

**Methods.** DisoMine: per residue 54 values = the offsets -4..4 (zero padded) of DynaMine backbone (9), PSIPRED C / H / E (27), EFoldMine (9), DynaMine side chain (9); the GRU runs over the whole sequence; at least 20 letters. EFoldMine: DynaMine backbone (shifted so its maximum is 1), helix, sheet, coil, side chain, window +-2, padding -1, values rounded to three decimals, SVC probability, threshold 0.169, at least 7 residues. PSIPRED: `seq2mtx` (BLOSUM62 x 100, 14 header lines), `psipred` with the three weight files (three locally connected / hidden / output networks of 1435 inputs, outputs averaged with the confidence `2.0 * max + min - sum`, printed `%6.3f`), `psipass2` (64 inputs, 25 hidden, 3 outputs, the singleton filters), all single precision with `expf`.

**Oracle.** `tools/review/oracles/B15/disomine/` (`build_psipred.sh`, `synth.py`, `gen_psipred_oracle.py`, `gen_disomine.py`): the PSIPRED programs are **built from the public source** with gcc and run on random weights of the real topology (splitmix64, +-0.4; the first draft with +-0.1 gave outputs within 0.03 of 0.5 and could not lock anything) and on the trained weights; `psipred_oracle.tsv` (20 rows: 8 sequences of 5-250 residues incl. B / Z / U / J letters, three `psipass2` parameter sets). `disomine_oracle.tsv`: the **unmodified wheel Python** (DynaMine, EFoldMine, DisoMine) with the attributes of `runpsipred_single` (`SEQ2MTX`, `PSIPRED`, `PSIPASS2`, the weight paths) re-pointed at those programs, so no compiled binary of the wheel is executed or inspected (the binaries inside the wheel are not run; whether they equal the 4.1 source is therefore not tested here). Six EFoldMine sequences (7-300 residues) and five DisoMine sequences (20-250 residues) x synthetic / real PSIPRED weights.

**Cross-check numbers.** PSIPRED: states and all pass-1 / pass-2 three-decimal probabilities equal on 12 synthetic and 8 real rows (exact, text values). EFoldMine: max |diff| 1e-12 on all six sequences (test tolerance 1e-9). DisoMine: max |diff| 5.2e-7 (reference is float32 PyTorch, port is double; test tolerance 5e-6). Findings of the cross-check: (1) the plain Platt sigmoid of the SVC decision value differs from the sklearn `predict_proba` by about 2e-4: `predict_proba` is class index 1 of LIBSVM `multiclass_probability` (the iterative coupling, `eps = 0.005 / k`) after `sigmoid_predict` with the 1e-7 clamps; ported exactly in `LibSvmClassifier`. (2) After that the 120-residue EFoldMine sequence still differed by 9.1e-5: four of its 665 window values have a fourth decimal of exactly 5 (0.8995, 0.7935, 0.6475, 0.5315), and the wheel rounds a Python float with `round` (exact binary value: 0.899) but a numpy float64 with `rint(x * 1000) / 1000` (0.9). Which type each value has is decided by DynaMine's code (the helix / sheet / coil tracks and the first and last `(window - 1) / 2` backbone / side-chain positions are numpy values, the interior backbone / side-chain values are Python floats, the shifted backbone follows the type of its maximum): rule ported (`PythonRound3` with `BigInteger` exact rounding, `NumpyRound3`), checked on 33,840 values of 150 random sequences, then 1e-12. (3) `seq2mtx.c` carries its own BLOSUM62 copy that equals the canonical `ProteinAligner` matrix except two cells of 529: C-C is 10 (canonical 9) and X-X is 4 (canonical -1); the port uses the canonical matrix with those two overrides.

**Bundled data and licences.** `Resources/DisoMine/efoldmine_svc.txt` (366 KB) and `disomine_gru.txt` (247 KB) are bundled with a GPL-3 notice and the same open owner decision as the DynaMine tables (`THIRD_PARTY_DATA.md` section 14a); the PSIPRED weights (18 MB, GPL-3) are not bundled (caller-supplied `PsipredNetworks.LoadFromDirectory`, `SEQERON_PSIPRED_DATA`). Tests that need the real weights follow the ESpritz precedent (runtime `Assert.Ignore` when the variable is not set; they were run with it set).

## DISOPRED 3.1 (audit R6-A7, A7.2, F244-F246)

Sources opened (raw.githubusercontent.com / codeload.github.com, 2026-12-30): github.com/psipred/disopred master (v3.1): `LICENSE` ("confidential", academic own-research use only, no redistribution, commercial use through the UCL licensing office), `run_disopred.pl`, `src/pred_dis.cpp`, `weights.cpp` / `weights.h` (DISOPRED2 N / M / C linear classifiers, `A = -2.01`, `B = 1.63`, 15-wide filter, thresholds per false-positive rate in `linScale.dat`), `disord_pred.c` + `disord_net.h` (window network 15 x 21 + 22 inputs, 55 hidden, 2 outputs), `diso_neighb.c` (nearest neighbour, 7-residue windows over `dso_lib/*.dso` listed in `dso.lst`), `disordcomb_pred.c` + `disordcomb_net.h` (combination network 60 inputs, 15 hidden, 2 outputs), `svm.cpp` / `svm-predict.c` (LIBSVM 3.17, `-b 1`), `data/*` (plain-text weights, `ProtBind_IDR_Model.dat` with 5284 support vectors, gamma 0.0625).

**Oracle.** `tools/review/oracles/B15/disopred3/` (`build_disopred.sh`, `gen_disopred3_oracle.py`): the five programs are built from the source; the oracle runs **the unmodified `run_disopred.pl`** with its PSI-BLAST / `makemat` part replaced by a given profile (seq2mtx single-sequence profiles and noisy variants), against **synthetic data** of the real formats written by the generator (seeded; the real files are licence-restricted) and against the **real trained data directory** (`oracle_real`, the same programs with a synthetic `dso.lst` / library). Output files compared stage by stage because every program reads the rounded text of the previous one: `.diso2` (3 decimals), `.nndiso` (2 decimals), `.dnb` (integers), `.diso`, `.pbdat`, and the DISOPRED2 label at false-positive rates 1 / 10.

**Cross-check numbers.** Synthetic data: five profiles (14, 30, 133, 30 noisy, 250 noisy residues) equal in every column of all five files (disordered calls, protein-binding calls and scores included); real trained weights: three profiles (30, 133 noisy, 250 noisy) equal in every column. Reference quirks found by the cross-check and **kept** (the published weights were trained with them; each is in the remarks of `PredictDisopred3`): (1) `pred_dis.cpp` skips twelve lines after the sequence while the header has thirteen: the first residue is scored on the last header line and residue `i` on profile row `i - 1`, the last row is never read (confirmed by a debug build of `pred_dis.cpp` printing the scaled rows and by the exact equality of all outputs, which a reader without the shift does not give); (2) `seq[winpos] < 20` in `disord_pred.c` compares ASCII letters with 20, so the 20 composition inputs of the network are always 0; (3) `combine` reads the fourth column of `.diso2` (the unsmoothed score) and the nearest-neighbour score times 0.001, both signed by their call; (4) `run_disopred.pl` reads profile columns `1, 3-19, 21, 22` (column 21 instead of the tryptophan column 20) and orders the composition `A C D E F G H K I L ...` (K before I); (5) the protein-binding region test uses the printed two-decimal score (>= 0.5), the combined label uses the float (`prec < 0.5` is ordered), which differ for scores in [0.495, 0.5). `long double` of the DISOPRED2 step is emulated with `double`; the printed values equal on all rows.

**BLOCKED with proof (F246): the real nearest-neighbour library `dso_lib`.** The repository does not contain it (the `README` and `run_disopred.pl` expect `dso_lib/` beside `data/`; `data/dso.lst` names the entries). Download tried on 2026-12-30 with a neutral User-Agent: `http://bioinfadmin.cs.ucl.ac.uk/downloads/DISOPRED/` and `https://bioinfadmin.cs.ucl.ac.uk/downloads/DISOPRED/` HTTP 503 (tried again later the same day: 503), the `bioinf.cs.ucl.ac.uk` variants 503 / 000 (no connection). The kNN step is implemented and verified against the authors' `diso_neighb` on a synthetic library of the real `.dso` format; the real library is caller-supplied (`Disopred3Data.Load(dataDirectory, libraryDirectory)`), so the predictor is complete but no real-library numbers can be locked. Repository weights and library are licence-restricted (no redistribution), so nothing of them is bundled.

