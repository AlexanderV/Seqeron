# Evidence Artifact: ONCO-MHCII-001

**Test Unit ID:** ONCO-MHCII-001
**Algorithm:** MHC class II peptide binding: 9-mer binding-core registration inside 13-25-mer peptides with the open, redistributable-in-code PSSM predictors of the IEDB class II tool (Combinatorial-library "comblib" and Sturniolo/TEPITOPE virtual matrices), percentile-rank normalisation, %Rank classification
**Date Collected:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use. Phase U1-U3 (sources, oracle, spec); no production code exists yet.

---

## Decision summary (read first)

| Candidate | Algorithm obtainable? | Parameters redistributable in this MIT repository? | Verdict |
|---|---|---|---|
| NetMHCIIpan 4.x (Reynisson 2020) | binary only | NO: DTU academic licence (`netMHCIIpan-4.1_license.txt`, inside the IEDB package, opened) | only through NEO-EXTERNAL-001 (external executable), not implemented here |
| MixMHC2pred 2.0 (Racle 2019; Tadros 2023) | source + PWMs on GitHub | NO: "ACADEMIC NON-COMMERCIAL RESEARCH PURPOSES ONLY", "shall not be copied or otherwise adapted" (LICENSE and README opened) | not used |
| MHCnuggets 2.4.1 class II (Shao 2020) | LSTM `.h5` weights in the PyPI wheel (37 MB `saves/production`) | NO: the brief says "MIT"; the actual `LICENSE` in the wheel and on GitHub master is the **JHU Academic Software License** (non-commercial, redistribution only if third parties adhere to the same terms) | not used; no weights committed (could be a future caller-supplied pack, needs an LSTM runtime, out of scope) |
| MHCflurry class II | none | n/a (MHC-WEIGHTS-001 Evidence item 14: "MHCflurry provides no class II predictor"; its TestSpec states "Class II is BLOCKED") | the "class II pack of B29" the TestSpec was waiting for **does not exist and will not exist in B29**; this unit defines its own small pack (below) |
| NN-align 2.3 / SMM-align 1.1 (Nielsen 2007, 2009; Jensen 2018) | algorithm published; trained matrices/networks only inside the Copenhagen executables | NO: DTU/CBS academic licence (`Copenhagen_license.txt`, opened) | not used |
| **IEDB comblib 1.0** (Wang 2010, BMC Bioinformatics 11:568) | YES: complete Python reference code + 17 allele matrices + percentile tables (IEDB_MHC_II-3.1.12, opened and run) | **Code YES** (algorithm is a few lines; written independently in C#). **Data: not cleanly** - package licence file is Non-Profit OSL 3.0 (copyleft, `LIAI_license.txt`) and no per-file notice was found by grep. | **chosen**; real matrices are a caller-supplied pack, never committed |
| **IEDB Sturniolo 1.0 / TEPITOPE** (Sturniolo 1999 Nat Biotechnol 17:555) | YES: same package, 51 DRB allele matrices + percentile tables | same as comblib | **chosen** |

Consequences, all declared as limitations (proposal text at the end of this file):
1. The unit implements the **real, published PSSM class II algorithms with the original IEDB scoring, core search and percentile rules**, not NetMHCIIpan-level accuracy. The published comparison (S2, Table 4) puts comblib at AUC 0.751 average "comparable to that of PROPRED, and in general inferior to the machine learning approaches".
2. **No real class II matrix is committed.** The committed corpora are (a) synthetic seeded matrices pushed through the unmodified IEDB functions and (b) the tool's OUTPUT rows (core / score / percentile; no matrix-derived register scores) for six real alleles. Tests on real alleles are `[Category("RequiresExternalData")]` and read a pack the caller builds from his own IEDB download with `onco_mhcii_oracle.py pack` (environment variable `SEQERON_IEDB_MHCII_PACK`).
3. The pack format is this unit's own (`SEQERON-MHCII-PSSM` v1, JSON lines). It is deliberately NOT the `MHCF` v1 layout of MHC-WEIGHTS-001 (that layout is a class I feed-forward network).

---

## Online Sources

### S1. IEDB "MHC class II peptide binding prediction tools" 3.1.12 - reference implementation (SOURCE CODE and data)

**URL:** https://downloads.iedb.org/tools/mhcii/3.1.12/IEDB_MHC_II-3.1.12.tar.gz (MD5SUM beside it: `3ec61f665c63d4d297586357c186e1de`, verified after download; 1,663,192,925 bytes)
**Retrieved by:** `curl` with User-Agent `Seqeron-review/1.0`, unpacked into a private scratch directory, run with Python 3.13.18
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation); the numbers it prints are the oracle (see Test Datasets)

**Key Extracted Points (read from the files, then confirmed by running them):**

1. **Methods in the package:** `README` "Available Methods": consensus3 2.22, NetMHCIIpan EL/BA 4.1/4.2/4.3, nn_align (netmhcii) 2.3, smm_align (netmhcii) 1.1, `sturniolo 1.0`, `comblib 1.0`. Peptide length option: "input length should be between 11 to 30"; `mhc_II_binding.py` default length 15; a protein shorter than 11 residues or shorter than the requested length is rejected (`form_valid`: "The length of the input protein sequence must be at least 11").
2. **Sliding window:** `single_prediction_*` slides a window of `binding_length` residues over the sequence (`for nterm in range(len(sequence) - binding_length + 1)`); inside a window it tests every 9-mer register `i in range(binding_length - 9 + 1)`; "if the sequence length less than the binding_length, ignore it" (tepitope; comblib simply produces zero windows). CLI columns: `allele seq_num start end length core_peptide peptide score|ic50 percentile_rank adjusted_rank` (start/end 1-based).
3. **Sturniolo (`mhcii_tepitope_predictor.single_prediction_tepitope`):** matrix `M[aa][p]`, p = 0..8 (width must equal `coreseq_len` = 9). Per register: `temp_score = sum_p M[seq[nterm+i+p]][p]` accumulated left to right from integer 0; `if temp_score < -12.5: temp_score = -12.5`; best-so-far starts at **-13** and is replaced only when `score < temp_score` -> the **highest** score wins and the **first** register wins a tie. Residues outside the 20 letters raise (`KeyError` is caught, then the handler uses an undefined name `logger`, so the observed exception is `NameError`; recorded by the oracle, a defect of the tool, not copied). Matrices contain `-999.0` cells (forbidden residue at P1 for e.g. A, C in DRB1*01:01).
4. **Comblib (`mhcii_comblib_predictor.single_prediction_comblib`):** model per allele = `matrix` (20 x 9), `geomean` (string), `intercept`, `slope`. Per register: `s = sum_p M[aa][p]`; `EIC50 = 10**(-s) * geomean`; `logPIC = (log10(EIC50) - intercept) / slope`; `PIC = 10**logPIC`; `if PIC >= 1000000: PIC = 1000000` (int); `if PIC <= 0.01: PIC = 0.01`; best-so-far starts at 1e8 and is replaced when `PIC <= score` -> the **lowest** predicted IC50 (nM) wins and the **last** register wins a tie (opposite tie rule to Sturniolo). Invalid residue -> `Exception("Invalid character ...")`. 17 alleles: DRB1*01:01, 07:01, 09:01, DRB3*01:01, DRB4*01:01, 7 DQ heterodimers (e.g. `DQA1*05:01-DQB1*02:01`) and 5 DP heterodimers (e.g. `DPA1*01:03-DPB1*02:01`).
5. **Sturniolo alleles:** 51 DRB (DRB1 x 46, DRB5*01:01, 01:05; names such as `DRB1*03:01`, `DRB1*15:01`).
6. **Percentile tables (`mhcii_predictor.get_percentiles_for_scores`):** per (method, allele, length 11..30) a **280-point** sample of 10,000 random-peptide scores (`create_percentile_data_file_pickle.py`: every one of the first 100 sorted scores, every tenth up to 1000, every hundredth after). Rank rule for comblib: `index = bisect_left(sorted(dist), score)`; `index < 1 -> 0.01`; `< 100 -> index*0.01`; `< 190 -> 1.0 + (index-100)*0.1`; `<= 280 -> 10 + (index-190)`; result rounded `float('%.2f')`. For Sturniolo (higher score better) `index = 280 - bisect_left(sorted(dist), score)` with the same mapping. Lower percentile = better binder ("A small numbered percentile rank indicates high affinity", S3). Maximum 100.
7. **Adjusted rank (`length_rescaling.py`):** `adjusted = '%.2f' % (rank / epitope_length_frequency_dict[str(length)])` ("rescaled based on epitope length count frequency over frequency of 15mers"), table lengths 3..46 (13 -> 0.6412887, 14 -> 0.9286745, 15 -> 1.0, 16 -> 0.8663247, 17 -> 0.5871133, ... 25 -> 0.014746); a length absent from the table returns the rank unchanged; CLI prints the value for every non-netmhciipan method. The frequency table's own provenance is not documented in the package (ASSUMPTION A3).
8. **Shipped test vectors** (`configure.py`, `Test_test`): `comblib HLA-DRB1*01:01 test.fasta` and `sturniolo HLA-DRB1*03:01 test.fasta` with exact expected output text (8 rows each; protein `MSNRDFLEGVSGATWVDLVLEG`). Doctest in `mhcii_predictor.py`: `comblib DRB1*01:01` on `FNCLGMSNRDFLEGVSG` -> `('FNCLGMSNR', 1806.3413388580746, 64.0)`, `('NRDFLEGVS', 1000000, 92.0)`, `('RDFLEGVSG', 1000000, 92.0)`; `tepitope DRB1*01:02` -> `('FNCLGMSNR', -1.2999999999999998, 57.0)`, `('LGMSNRDFL', -2.1, 70.0)`, `('LGMSNRDFL', -2.1, 70.0)`. Both were reproduced live by the oracle.
9. **Licences found in the package:** `LIAI_license.txt` = Non-Profit Open Software License 3.0 (copyleft: distributed copies "shall be licensed under this Non-Profit OSL"); `Copenhagen_license.txt` = NetMHC 3.0 academic licence; `netMHCIIpan-4.1_license.txt` = DTU academic licence. No source file carries a per-file licence notice (grep of `*.py *.rst *.md *.txt`). The predictor data pickles (`*_predictor_data_*.p`) have no separate licence statement.

### S2. Wang P, Sidney J, Kim Y, Sette A, Lund O, Nielsen M, Peters B (2010) "Peptide binding predictions for HLA DR, DP and DQ molecules". BMC Bioinformatics 11:568 (the IEDB citation of "Combinatorial library", S3)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC2998531 (opened through WebFetch; text summarised by the fetch model, quotes below are as returned)
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. "Peptides in each library are 13-mers with Alanine residues in positions 1, 2, 12 and 13." "The central 9 residues in the peptides are equal mixtures of all 20 naturally occurring residues"; "A total of 180 libraries were used to cover all possible fixed residues at all positions in the 9-mer core." -> 9-mer core model.
2. "IC50 values for each mixture were standardized as a ratio to the geometric mean IC50 value of the entire set of 180 mixtures"; "normalized at each position so that the value associated with the optimal value at each position corresponds to 1"; "The final results are a set of 9 x 20 scoring matrices"; prediction by "multiplying the matrix values corresponding to the sequence of 9-mer cores in the peptide of interest" -> the IEDB code stores log10 values and SUMS them (S1 pt 4); both are the same model.
3. "the combinatorial library performed with AUC similar or better than the PROPRED method"; "comparable to that of PROPRED, and in general inferior to the machine learning approaches"; Table 4 average comblib 0.751 (all peptides) / 0.691 (similarity-reduced). Binder definition "experimental IC50 < 1000 nM". 26 allelic variants in the study, "including all HLA-DP and HLA-DQ allelic variants"; "researchers typically utilize 15-mer peptides overlapping by 10 residues".
4. NOT in the page (so not cited): the slope / intercept / geomean calibration to IC50, the choice of the best core in a longer peptide, percentile ranks. Those come only from the reference code (S1) -> ASSUMPTION A1.

### S3. IEDB Analysis Resource "MHC-II binding predictions" help and reference pages

**URL:** https://tools.iedb.org/mhcii/help/ and https://tools.iedb.org/mhcii/reference (opened through WebFetch)
**Accessed:** 2026-12-23
**Authority rank:** 2

**Key Extracted Points:**

1. "The predicted output is given in units of IC50nM for combinatorial library and SMM_align." "The prediction result for Sturniolo is given as raw score. Higher score indicates higher affinity."
2. "A small numbered percentile rank indicates high affinity." IC50 bands: "<50 nM are considered high affinity, <500 nM intermediate affinity and <5000 nM low affinity". "Available length options is from 10 to 30, and the default value is 15." The help text does not define the core-finding rule and gives no percentile cut-off.
3. References: Combinatorial library = Wang 2010 (PMID 21092157); Sturniolo = Sturniolo 1999 Nat Biotechnol 17(6):555-561 (PMID 10385319); SMM-align = Nielsen, Lundegaard, Lund 2007 BMC Bioinformatics 8:238; NN-align = Nielsen & Lund 2009 BMC Bioinformatics 10:296 and Jensen 2018 Immunology 154:394; consensus = Wang 2008 PLoS Comput Biol 4:e1000048. (Only the citation labels were verified here; the Nielsen and Jensen papers were not opened.)
4. Current IEDB recommendation: "NetMHCIIpan 4.1 EL is used across all alleles" (so the unit's PSSM methods are not the IEDB-recommended predictors; limitation L1).

### S4. Wang P, Sidney J, Dow C, Mothe B, Sette A, Peters B (2008) "A systematic assessment of MHC class II peptide binding predictions and evaluation of a consensus approach". PLoS Comput Biol 4(4):e1000048

**URL:** https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1000048 and https://pmc.ncbi.nlm.nih.gov/articles/PMC2267221/ (opened through WebFetch)
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. "we took the highest affinity prediction of all possible 9-mers within the longer peptide as the prediction result" (core-in-longer-peptide rule for 9-mer-core methods).
2. Random guessing of a 15-mer's core "would succeed about 1 in 7 times (0.143)" -> baseline for any core-accuracy statement (7 registers in a 15-mer = L-8).
3. Binders "(IC50<1000 nM)"; "the 1000 nM value is still somewhat arbitrary" (cut-offs 50-5000 nM tested). For T-cell data "we classify the top 10% highest scoring peptides as binders." -> supports the weak-binder %Rank 10 cut-off as a rank rule for T-cell material (assumption A2 for strong < 2%).
4. TEPITOPE "combining the similarities of key residues forming the pockets of the binding groove" with "quantitative matrices derived from experiments"; no scoring formula is given (the formula is S1 pt 3). Consensus = median rank of the top three methods (not implemented here).

### S5. Reynisson B, Alvarez B, Paul S, Peters B, Nielsen M (2020) "NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data". Nucleic Acids Res 48(W1):W449-W454

**URL:** https://doi.org/10.1093/nar/gkaa379 ; opened through the PMC mirror https://pmc.ncbi.nlm.nih.gov/articles/PMC7319546 (the publisher URL returned 403)
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. Default cut-offs: "%Rank < 2% and %Rank < 10%, for SBs and WBs for class II" (already used by `OncologyAnalyzer.ClassIIStrongBinderRankPercent` / `ClassIIWeakBinderRankPercent`, B26).
2. NetMHCIIpan output has a "Core" column (identified binding core); "for class II only one length is admitted with 15 being the default value".
3. The article does not describe a 9-mer core; the 9-mer core is taken from S1/S4. The %Rank of NetMHCIIpan is defined against its own random-peptide distribution; applying 2 % / 10 % to the percentile of a PSSM predictor is ASSUMPTION A2.

### S6. Licences of the alternatives (decision evidence)

1. **MixMHC2pred** (https://raw.githubusercontent.com/GfellerLab/MixMHC2pred/master/LICENSE and README.md, opened): "SOFTWARE LICENSE AGREEMENT FOR ACADEMIC NON-COMMERCIAL RESEARCH PURPOSES ONLY"; "shall not be used for any commercial purpose, including ... as the basis of a commercial software or hardware product or to provide services"; "shall not be copied or otherwise adapted in order to circumvent the need for obtaining a license". README: peptides "shorter than 9 amino acids, longer than 25 amino acids or containing non-standard amino acids are kept but with a score of NA" (a documented length range that agrees with the 13-25 repository constant at the upper end); `CoreP1` = 1-based start of the 9-aa core; %Rank "among random peptides". Papers (Racle 2019 Nat Biotechnol; Tadros 2023) NOT opened -> not cited for any number.
2. **MHCnuggets** 2.4.1 (PyPI wheel, 108.8 MB, opened; https://raw.githubusercontent.com/KarchinLab/mhcnuggets/master/LICENSE): `LICENSE` = "JHU Academic Software License Agreement": "Use ... is restricted to non-commercial purposes", "shall not distribute or transfer the Software or Improvements to any person or third parties without requiring that such third parties adhere to the terms of this License". `METADATA` says `License: Apache License` (inconsistent with the file; the file text governs). The paper (Shao 2020) was not opened.
3. **NetMHCIIpan / NN-align / SMM-align executables:** DTU academic licence texts inside S1 (opened).

---

## Documented Corner Cases and Failure Modes

### From S1 (reference code, each reproduced by running it)

1. **Tie rule differs per method:** Sturniolo takes the FIRST best register, comblib the LAST (`<=`). With an all-zero matrix a 13-mer gives core start 0 (Sturniolo) but 4 (comblib); a 15-mer gives 0 versus 6 (oracle rows set `tie`).
2. **Sturniolo clamp:** every register below -12.5 is raised to -12.5 BEFORE comparison, so an all-forbidden peptide (`AAAAAAAAAAAAA` with a P1-forbidden matrix) scores -12.5, core = first register, percentile 100.0 (oracle set `clamp`).
3. **Comblib clamp:** PIC outside [0.01, 1e6] nM is clamped (observed in 24 of the 135 synthetic prediction rows: `LLLLLLLLLLLLL` -> 1000000, another 13-mer -> 0.01); the percentile of a clamped value follows the sampled distribution (which itself contains 0.01 and 1e6 values).
4. **Percentile saturation:** index 0 and 1 both give 0.01; the maximum is 100.0; rank is quantised to 0.01/0.1/1.0 steps by region.
5. **Invalid residues** (`X`, `B`, lowercase): the tool raises (`NameError` for Sturniolo through a bug, `Exception` for comblib). Lowercase is NOT normalised by the tool.
6. **Peptide shorter than the window** yields no windows (silently ignored); the CLI rejects inputs < 11 residues.
7. **Ranks above 100:** adjusted rank = rank / length frequency can exceed 100 (e.g. 100.0 / 0.6412887 = 155.94 for a 13-mer, oracle set `clamp`) because lengths other than 15 are rescaled upward.
8. **Percentile rows exist per exact length 11..30**; a model without a table for the requested length cannot be ranked.

### From S4

9. A 15-mer has 7 registers; chance core identification is 1/7 = 0.143 (a sanity bound for any core-accuracy claim, not a test of exact cores).

---

## Test Datasets

### Dataset: `iedb_mhcii_synthetic.jsonl.gz` (committed, 50,320 B)

**Source:** produced by `tools/review/oracles/B31/onco_mhcii_oracle.py corpus` running the UNMODIFIED `mhcii_predictor.MhciiPredictor` / `single_prediction_tepitope` / `single_prediction_comblib` of S1 on matrices and percentile tables that the script generates itself (seeded `random.Random(31)`, injected into the tool's own data managers). A second, independent transcription of the algorithms inside the script is asserted equal to the tool on every row (core, score to 1e-9 relative, percentile exactly, adjusted rank exactly) or the script aborts. **Licence: none needed (synthetic, generated here).** sha256 of the uncompressed file `e8dd73be6b00bbbd5f50afd94f1164284624b05a9d1ec1aaf2b2c98a2bc94563`.

| Row kind | Count | Content |
|---|---|---|
| `meta` | 1 | tool version, MD5, data file names, licence note |
| `model` | 7 | synthetic Sturniolo matrices `SYN*01:01`, `TIE*01`, `HT1*01`, `CL1*01`; synthetic comblib `SYN*02:02`, `TIE*02`, `HC1*01` (matrix, geomean, intercept, slope) |
| `percentiles` | 36 | 280-point distributions per (method, allele, length), lengths 13..25 for SYN, 13 and 15 for the others |
| `prediction` | 135 | peptide, length, core, coreStart (0-based), raw score, tool percentile, adjusted rank, per-register raw scores; sets `synthetic` (122 = 2 methods x 61 peptides: 13 lengths x 4 random + 9 corner peptides), `tie` 4, `hand` 6, `clamp` 3, `tie`, `hand`, `clamp` |
| `error` | 6 | tool behaviour for `X`, `B`, lowercase |

### Dataset: `iedb_mhcii_real_outputs.jsonl.gz` (committed, 9,656 B)

**Source:** the same script on the REAL IEDB data (S1): six models (comblib DRB1*01:01, DRB1*07:01, DPA1*01:03-DPB1*02:01; Sturniolo DRB1*01:01, DRB1*03:01, DRB1*15:01), 61 peptides each (13 lengths x 4 random + 9 corner, seed 3101; 366 prediction rows), plus the tool's doctest and the CLI output of the shipped test vector (16 rows). Rows hold ONLY tool outputs (core, score, percentile, adjusted rank), no matrix or register scores. **Licence:** these are computation outputs on synthetic peptides; they carry no matrix. If the owner decides that even this is unwanted, the file can be dropped and tests M20-M22 stay external. sha256 `c2ea8ed69a531f31270dfd0aeda0c1089f026134b08a5ed3ee0dc3a92301251b`.

### Dataset: real-allele pack (NOT committed)

`python3 onco_mhcii_oracle.py pack OUT.jsonl [--alleles ...]` writes a `SEQERON-MHCII-PSSM` v1 pack (Sturniolo 51 alleles, comblib 17, lengths 11..30; ~13 MB plain) from the caller's own IEDB download (1.66 GB). Licence of the content: Non-Profit OSL 3.0 package; the caller is responsible.

### Hand computations (written out; every number is also an oracle row of set `hand`)

Model HT1 (Sturniolo): all cells 0 except `M[F][P1] = 1.5`, `M[L][P4] = 1.0`, `M[A][P9] = 0.5`. Peptide `GGFGGLGGGGAGG` (13-mer, 5 registers). Register 2 (core `FGGLGGGGA`): F at P1 (1.5) + L at P4 (1.0; peptide index 5 = start 2 + 3) + A at P9 (0.5; index 10 = start 2 + 8) = **3.0**; all other registers 0.0. Percentile table `(i-140)/20, i = 1..280` (ascending -6.95 ... 7.0): `bisect_left(3.0)` = 199 (the 200th value is exactly 3.0), index `280-199 = 81` -> `81 * 0.01` = **0.81**; adjusted (13-mer) `0.81 / 0.6412887` = **1.26**. For the 15-mer `GGFGGLGGGGAGGGG` the same core, 3.0, 0.81, adjusted 0.81 (frequency 1.0). `GGGGGGGGGGGGG`: all registers 0.0, first wins (core `GGGGGGGGG`, start 0); `bisect_left(0.0)` = 139, index `280-139 = 141` -> `1.0 + (141-100)*0.1` = **5.1**.

Model HC1 (comblib): all cells 0 except `M[F][P1] = 0.5`, `M[L][P4] = 0.25`, `M[A][P9] = 0.25`, `geomean = 100`, `intercept = 0`, `slope = 1`. Register 2: `s = 1.0`, `EIC50 = 10**-1 * 100 = 10`, `logPIC = (log10(10) - 0)/1 = 1`, `PIC = 10` nM; the other registers `s = 0` -> `PIC = 100`. Percentile table `1.0 ... 280.0`: `bisect_left(10.0) = 9` -> `9 * 0.01` = **0.09**; 13-mer adjusted `0.09 / 0.6412887` = **0.14**. `GGGGGGGGGGGGG`: PIC 100 everywhere, **last** register wins in the tool: core start 4 (`GGGGGGGGG`), `bisect_left(100.0) = 99` -> 0.99, adjusted 1.54.

Model CL1 (Sturniolo clamp): `M[aa][P1] = -999` for all aa except `F` (0); all other cells 0. `AAAAAAAAAAAAA`: every register = -999 -> clamped **-12.5**, first register wins, `bisect_left(-12.5) = 0` -> index 280 -> percentile **100.0**; adjusted `100/0.6412887 = 155.94`. `AAAFAAAAAAAAA`: register 3 has F at P1 -> 0.0 wins (core `FAAAAAAAA`, start 3), percentile 5.1.

Percentile transform table (comblib direction; synthetic distribution 1..280, query `k + 0.5` so `bisect_left = k`): k = 0 -> 0.01; 1 -> 0.01; 2 -> 0.02; 99 -> 0.99; 100 -> 1.0; 101 -> 1.1; 189 -> 9.9; 190 -> 10.0; 191 -> 11.0; 280 -> 100.0 (from S1 pt 6 by direct evaluation of the stated rule; also asserted against the tool by the oracle through the synthetic and hand rows).

Adjusted-rank values: `'%.2f' % (rank / f(L))`: (13, 20.0) -> 31.19; (17, 87.0) -> 148.18; (25, 1.0) -> 67.82; (14, 3.3) -> 3.55; (15, r) -> r.

---

## Assumptions

1. **ASSUMPTION A1: calibration and core rule of comblib.** The paper (S2) gives matrices from combinatorial libraries but not the slope / intercept / geomean calibration or the best-register rule; they are taken from the IEDB reference code (S1, rank 3) only. Mitigation: oracle = that code, run unmodified.
2. **ASSUMPTION A2: %Rank cut-offs for PSSM percentiles.** `ClassifyBindingRank(rank, MhcClass.ClassII)` uses 2 % / 10 % (Reynisson 2020, defined for NetMHCIIpan %Rank). IEDB's PSSM percentile is relative to 10,000 random peptides (S1 pt 6); the 10 % weak cut-off has independent support for T-cell data (S4: "top 10%") but the 2 % strong cut-off is not documented for PSSM methods. The result record also carries the raw rank so callers can apply their own thresholds.
3. **ASSUMPTION A3: length rescaling table.** `epitope_length_frequency_dict` is used exactly as in the IEDB code; its derivation is not documented in the package or in S2-S4. It is exposed as a separate value (`AdjustedRank`), never used for classification.
4. **ASSUMPTION A4: upper-case only.** The reference tool rejects lowercase and non-standard residues; the C# API rejects them too (ArgumentException) instead of normalising, to stay identical to the reference. The behaviour on invalid input is otherwise a repository convention (the reference raises).
5. **ASSUMPTION A5: peptide length range 13-25** is the repository constant (`MhcClassIIMinPeptideLength` / `Max`, IEDB "typically range between 13 and 25"); the IEDB tables exist for 11..30 and the MixMHC2pred README quotes 25 as upper limit. Lengths 11-12 and 26-30 are rejected by the unit although the tool would answer (documented narrowing).
6. **ASSUMPTION A6: pack format.** `SEQERON-MHCII-PSSM` v1 (JSON lines + SHA-256 footer) is this unit's own design (no reference tool has such a pack); the footer checksum rule mirrors the MHC-WEIGHTS-001 ASM-1 idea (SHA-256 of the body).
7. **ASSUMPTION A7 (owner decision D1): real matrices are not committed** because the only licence file of the package is the copyleft Non-Profit OSL 3.0 without per-file notices; committing a small excerpt under that licence into an MIT repository is a legal call for the owner.

---

## Recommendations for Test Coverage

1. **MUST** hand-computed Sturniolo core search (HT1): core `FGGLGGGGA`, start 2, score 3.0, percentile 0.81, adjusted 1.26; 15-mer variant - Evidence: hand computation + S1 pt 3, 6, 7 (oracle set `hand`).
2. **MUST** hand-computed comblib (HC1): PIC 10 nM, core start 2, percentile 0.09 - Evidence: hand computation + S1 pt 4, 6.
3. **MUST** tie rules (first for Sturniolo, last for comblib) - Evidence: S1 pt 3, 4 (oracle set `tie`).
4. **MUST** Sturniolo clamp at -12.5 and comblib clamps at 0.01 / 1e6 - Evidence: S1 pt 3, 4 (sets `clamp`, `synthetic`).
5. **MUST** the full synthetic corpus (135 prediction rows) equals the tool: core, start, score (1e-12 relative), percentile and adjusted rank exact - Evidence: oracle S1.
6. **MUST** percentile piecewise transform table both directions - Evidence: S1 pt 6.
7. **MUST** adjusted-rank rescaling and the "length missing -> unchanged" rule - Evidence: S1 pt 7.
8. **MUST** input contract: length outside 13-25, residues outside the 20 letters, lowercase, null/empty, unknown allele, missing percentile length - Evidence: S1 pt 3, 4 (reference raises), A4, A5.
9. **MUST** %Rank classification through `ClassifyBindingRank(..., ClassII)` incl. boundary rank 2.0 and 10.0 (strict inequalities) - Evidence: S5 pt 1, existing B26 constants.
10. **MUST** sliding-window scan equals per-window `PredictMhcIIBinding`; window start/end 1-based like the CLI; protein shorter than the window gives an empty list - Evidence: S1 pt 2.
11. **MUST** pack reader: header, models, percentile rows, SHA-256 footer verification, malformed pack -> InvalidDataException - Evidence: A6 (own format; round trip of the committed synthetic rows).
12. **MUST [External]** real-allele agreement with the committed tool outputs (6 models x 61 peptides), the tool's doctest and the shipped test vector (16 CLI rows) - Evidence: S1 pt 8; skipped as Inconclusive without `SEQERON_IEDB_MHCII_PACK`.
13. **SHOULD** invariants: core is a substring at `CoreStart`, length 9, `RegisterScores.Count == L - 8`, best-score equals the extreme of the registers; reversal-free determinism; same result for repeated calls.
14. **SHOULD** random-guess baseline sanity: on synthetic data the exact-core rate of a model on peptides built around a planted core exceeds 1/7 (S4 pt 2) - a statistical plausibility test with a fixed seed.
15. **COULD** thread-safety of a shared pack (read-only), performance bound (1,000 peptides < 1 s).
16. **COULD** `Ic50Nm` is non-null for comblib only (IEDB help: comblib is IC50, Sturniolo raw score).

---

## Limitations proposal for `docs/Validation/LIMITATIONS.md` (the lead merges)

> **ONCO-MHCII-001 - MHC class II binding (PSSM class).** The unit implements the IEDB Combinatorial-library (Wang 2010) and Sturniolo/TEPITOPE (1999) 9-mer-core PSSM predictors with the IEDB percentile rules. These are older, lower-accuracy predictors (published average AUC of comblib 0.751, "inferior to the machine learning approaches"); NetMHCIIpan, NN-align, MixMHC2pred and MHCnuggets are not implemented because their models/weights are under academic non-commercial or proprietary licences and cannot be redistributed in this repository (NetMHCIIpan only through NEO-EXTERNAL-001). The matrices and percentile tables (IEDB_MHC_II 3.1.12, Non-Profit OSL 3.0) are inputs the caller supplies as a `SEQERON-MHCII-PSSM` pack; no real class II matrix is shipped, so without a pack every call fails with a structured error. The %Rank strong/weak cut-offs 2 % / 10 % are those of NetMHCIIpan applied to a PSSM percentile (assumption). Peptide lengths 13-25 only. Research-grade, alpha, not for clinical or diagnostic use.

## Unreachable or unopened sources

| Source | Tried | Status |
|---|---|---|
| Sturniolo 1999 Nat Biotechnol abstract / full text | pubmed.ncbi.nlm.nih.gov (cookie wall), nature.com (redirect to idp), IEDB references | **unreachable**; cited only as the IEDB method label, no number taken from it |
| Reynisson 2020 on academic.oup.com | WebFetch | 403; PMC mirror opened instead (S5) |
| help.iedb.org article "MHC Class II Binding Prediction Tools Description" | WebFetch | 503; the tools.iedb.org help/reference pages were opened instead (S3) |
| Nielsen 2007 (SMM-align), Nielsen & Lund 2009 (NN-align), Jensen 2018, Racle 2019, Tadros 2023, Shao 2020 papers | not opened | not cited for any value |
| Sidney 2008 "comblib" paper named in the brief | IEDB reference page says the class II comblib citation is Wang 2010; the 2008 Immunome Res paper is the class I library | not used |

## References

1. IEDB MHC class II tools 3.1.12 (reference code and data, LIAI). https://downloads.iedb.org/tools/mhcii/3.1.12/IEDB_MHC_II-3.1.12.tar.gz
2. Wang P, Sidney J, Kim Y, et al. (2010) Peptide binding predictions for HLA DR, DP and DQ molecules. BMC Bioinformatics 11:568. https://doi.org/10.1186/1471-2105-11-568
3. Wang P, Sidney J, Dow C, et al. (2008) A systematic assessment of MHC class II peptide binding predictions and evaluation of a consensus approach. PLoS Comput Biol 4:e1000048. https://doi.org/10.1371/journal.pcbi.1000048
4. Sturniolo T, Bono E, Ding J, et al. (1999) Generation of tissue-specific and promiscuous HLA ligand databases using DNA microarrays and virtual HLA class II matrices. Nat Biotechnol 17:555-561. https://doi.org/10.1038/9858 (not opened)
5. Reynisson B, Alvarez B, Paul S, Peters B, Nielsen M (2020) NetMHCpan-4.1 and NetMHCIIpan-4.0. Nucleic Acids Res 48:W449-W454. https://doi.org/10.1093/nar/gkaa379
6. IEDB MHC-II tool help and reference. https://tools.iedb.org/mhcii/help/ , https://tools.iedb.org/mhcii/reference
7. MixMHC2pred 2.0 licence and README. https://github.com/GfellerLab/MixMHC2pred
8. MHCnuggets 2.4.1. https://pypi.org/project/mhcnuggets/ , https://github.com/KarchinLab/mhcnuggets

---

## Change History

- **2026-12-23**: Initial documentation (U1-U3, B31).
