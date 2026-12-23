# Evidence Artifact: MIRNA-CLASSIFY-001 (MiPred, WP-R2-1)

**Test Unit ID:** MIRNA-CLASSIFY-001
**Algorithm:** Pre-miRNA classification — published MiPred random forest (opt-in `ClassifyPreMiRnaMiPred`)
**Date Collected:** 2026-11-25

---

## Primary sources opened

### MiPred package (original model and feature script)

**URLs (public mirror of the web-server package):**
`https://raw.githubusercontent.com/PeterScott/mirna-prediction-nodejs/master/progs/MiPred/model.RData` (3,043,828 bytes, SHA-256 `51dda943d61599de19663eafc063c3ebe07f6c3e039c9cca9638d5485d53e350`),
`.../microRNAcheck_parallel.pl` (17,996 bytes, SHA-256 `5b8fd4af9cfc6ee334479607a414cde01d637e12a3cf361a161c8532d1c0bb75`),
`.../Note.txt` ("assumes the RandomForest (R package) and RNAFold (ViennaRNA package) are installed").
**Accessed:** 2026-11-25 (neutral User-Agent; the GitHub API directory listing was refused by the environment, file names as supplied).
**Handling:** untrusted download in its own directory; the Perl was read as text only and never executed; `model.RData` was never loaded by R, it was parsed by a pure-Python R-serialization reader.

**Key extracted points (script):**

1. Clean-up: characters other than `atcgATCGUu` removed, upper case, T→U.
2. Fold with RNAfold; MFE read from the printed value.
3. Hairpin pre-judgement: `MFE <= -15 && pairs >= 18 && no multiloop && 51 <= length <= 137`; pairs = number of `(` unless the structure matches `\(\.+\)[\.,\(,\)]*\(\.+\)`; multiloop = a `(` after the first `)`.
4. Features (34): for positions 2..n-1 the centre nucleotide (A,U,G,C) × local structure (`(((`,`((.`,`(.(`,`(..`,`.((`,`.(.`,`..(`,`...`) counted, divided by the sequence length (closing brackets never counted; the `tr/)/(/` line is commented out); then MFE; then the p-value.
5. p-value: 999 randfold dinucleotide shuffles (triplet-swap, `rand`), folded with RNAfold; `(cpt_ega + cpt_inf)/(N + 1)` with `cpt_ega` starting at 1.
6. Prediction: `randomForest` `predict(model, test, type = "prob")[, 2] > 0.5` ⇒ real; confidence = 100·p (real) or 100 − 100·p.

**Key extracted points (model.RData):** randomForest classification forest, 1000 trees, mtry 3, classes N (168 pseudo) / P (163 human pre-miRNAs), 34 numeric variables V1..V34, nrnodes 103, 56,324 nodes (28,662 terminal), OOB error 0.0332 (N 0.0238, P 0.0429), formula `V35 ~ V1 + … + V34`, stored `train_data` (331 × 35).

### Jiang P, Wu H, Wang W, Ma W, Sun X, Lu Z. 2007. MiPred: classification of real and pseudo microRNA precursors using random forest prediction model with combined features. Nucleic Acids Res 35(Web Server issue):W339–W344

**URL:** doi:10.1093/nar/gkm368 (web search snippets only; full text not fetched)
Confirms: random forest on combined features (local contiguous structure-sequence composition, MFE, randomization-test p-value from 1000 dinucleotide shuffles), trained on the Triplet-SVM data set; MFE and p-value the most important features (consistent with the stored `importance`: V34 40.8, V33 23.1, V9 10.7, V32 10.4).
Note: Ng & Mishra 2007 (Bioinformatics 23:1321) is a different tool (miR-abela); the task text attributing MiPred to it is a mis-attribution.

### R randomForest 4.7-1.1 (local, trusted oracle)

`predict(rf, newdata, type = "vote", norm.votes = FALSE)` on forests trained locally (set.seed(20261125), ntree 60) — descent rule left iff `x[var] <= split point`; `getTree(rf, k, labelVar = FALSE)` export.

### ViennaRNA 2.8 (Python `RNA.fold`), numpy

Structures/MFE of the oracle hairpins and the independent re-derivation of the features/p-value (port of the Perl, numpy RNG).

## Additional sources (B13 review F23, F24, F26, F42, F48, F49)

Details, numbers and test names: `docs/Validation/review-2026-09/B13.md` (F23-F26, F42, F48, F49) and `docs/Validation/review-2026-09/B13-source-search/micropred.md`.

### Dinucleotide shuffle (F23): squid 1.9g `shuffle.c` `StrDPShuffle`, uShuffle 1.1.2 `ushuffle.c` `shuffle2`
- squid `StrDPShuffle` (randfold's shuffle; github.com/eb00/randfold `src/squid-1.9g`, Altschul-Erickson with unbounded last-edge rejection loop) and uShuffle (Jiang M, Anderson J, Gillespie J, Mayne M. 2008. BMC Bioinformatics 9:192; PyPI sdist, Wilson random arborescence) sample the same uniform distribution over sequences with the input's dinucleotide counts.
- `DinucleotideShuffle` = uShuffle `shuffle2`. Oracle: `ushuffle.c` compiled with a replaying `randfunc`, 2000/2000 identical strings (8 inputs x 250 seeds); uniformity chi-square 596.5 (p 0.66) over the 612 valid sequences of ACGUGUCAGGAUCC, 540 of AAUAAGAUAGUCA (p 0.62). Tests CL17-CL19.

### Logistic ridge training (F24): Hastie, Tibshirani, Friedman, Elements of Statistical Learning section 4.4.1; scikit-learn 1.9.1
- ESL section 4.4.1: logistic regression fitted by Newton-Raphson / IRLS; the penalised objective is max (1/n) loglik - (lambda/2)||b||^2 with the intercept unpenalised (`FitRidgeLogisticRegression`).
- Oracle: scikit-learn 1.9.1 `LogisticRegression(C=1/(1e-3*45), newton-cg, tol 1e-14)` on the same rows: bias -4.278229873240855 vs C# -4.278229873244336, weights equal to < 4e-12; held-out (last 20) accuracy 0.90, AUC 0.984375 (`roc_auc_score`). Tests CL15, CL16, CL9.

### Randfold test (F26): Bonnet E, Wuyts J, Rouze P, Van de Peer Y. 2004. Bioinformatics 20:2911
- `randfold.c` (eb00/randfold): proba = (ct_eq + ct_less)/(rand_num + 1), equality with |delta| <= 1e-7. `CalculateRandfoldPValue` reproduces it; Python transcription of randfold.c on the same shuffles: 20 of 199 => 0.105 (ViennaRNA 2.8 folds of the same shuffles 22 => 0.115); hsa-mir-21 / hsa-let-7a-1 N 99 => 0.01 (Vienna 0.01). Tests CL20.

### Zhang BH, Pan XP, Cox SB, Cobb GP, Anderson TA. 2006. Cell Mol Life Sci 63:246-254 (MFEI)
- MFEI = (MFE/length x 100)/GC%, undefined for length 0 or GC% 0; real pre-miRNAs MFEI >= 0.85 (criterion in `AssessHairpinByMfe`). F48: `CalculateMfeIndex` now validates length > 0, GC% in (0,100], finite free energy.

### Triplet-SVM (F42): Xue C, Li F, He T, Liu GP, Li Y, Zhang X. 2005. BMC Bioinformatics 6:310
- Package `triplet-svm-classifier060304` (readme 2006-03-04) bundled in `PeterScott/mirna-prediction-nodejs` (raw.githubusercontent.com): model `models/trainset_hsa163_cds168_unite.txt.model` (libsvm C-SVC RBF, gamma 16, rho 2.74269, 141 SV, SHA-256 c4f2825c...07f7), Perl scripts 1-4, 40 shipped examples.
- Oracle: libsvm 3.36 reproduces shipped `predict_result.txt` 40/40; 300 random ViennaRNA 2.8 folds x min arm 22/12/6 = 981 coded candidates, 0 differences against the C# port (decision value < 1e-6); the 40 shipped examples: 37 positive / 3 negative. Tests TS1-TS6 (`MiRnaAnalyzer_TripletSvm_Tests`). Licence not stated by package/mirror; only numeric parameters bundled (owner may veto).

### microPred (F49 retrieval, F58 port of the structure features dF / dS / dS/L; Batuwita & Palade 2009, Bioinformatics 25:989)
- Retrieved from jrgreen7/SMIRP (text only, nothing executed): README, `progs/microPred.pl`, `progs/melt.pl`, `SVM/best-smote.model` (libsvm RBF, 908 SV, 21 features), `SVM/range`, `progs/miPred/RNAspectral.exe` (closed binary, `strings` only). F49 (round 3): no source for dF ("SecEigen", second Laplacian eigenvalue of the tree graph), dS needs UNAfold Turner 1999 enthalpies (library has free-energy tables only), the other features were trained on ViennaRNA 1.6.4 / Turner 1999, and the shipped pipeline drops feature 21.
- Deep search 2026-12-21 (`docs/Validation/review-2026-09/B13-source-search/micropred.md`) changed the status to partly obtainable: SMIRP `progs/HuntMi/{data,results}` ships oracle feature tables for 1973 hairpins (RNAfold 1.x structure + package dF / dS / dS/L; read as text, nothing executed).
- F58 (2026-12-23, owner approved, clean-room, MIT): dF = second Laplacian eigenvalue of the RNA tree graph (rule fitted to the 1973 shipped values, all reproduced; no source of `RNAspectral` seen, the binary was neither executed nor disassembled; concept: Fiedler 1973, Gan/Pasquali/Schlick 2003 not opened). dS = `melt.pl` 1000 (dH - dG)/310.15 with the library's Turner 2004 model; enthalpies = NNDB Turner 2004 / Lu, Turner, Mathews 2006 (NAR 34:4912), already rescaled inside `TurnerModel`; the NNDB Turner 1999 pages (rna_1999_*.html, opened 2026-12-23) list free energies only (no enthalpy tables), so Turner 1999 enthalpies are not obtainable from a primary open source. UNAfold 3.x (RPI academic licence) sources and `*.DH` tables, and mirrors (mfold, LinearFold, RNAiFold, eFISHent, UBD), were not opened or used. NNDB 2004 hairpin worked examples (section 5.3, five sequences) reproduce dG to 0.006 and dH to 0.08 kcal/mol.
- F59 (2026-12-23, owner decision: bundle like Triplet-SVM / MiPred): the **authors' own model** is bundled as numbers — `SVM/best-smote.model` (SHA-256 711f3045954ba1f955d51d7a39a246659389f3e105a35c22e98516a431361e86) and `SVM/range` (SHA-256 f7b5c398d936acfc71cf0a609a4c63ad7cb2ef550037c213926abf6359f659f7) of the package of Rukshan Batuwita and Vasile Palade (University of Oxford, Bioinformatics 25:989-995, 2009), taken from the public SMIRP copy and from the authors' page (http://www.cs.ox.ac.uk/people/manohara.rukshan.batuwita/microPred.htm; supplementary data of the same page: `691-pre-miRNAs.fasta`, `8494-pseudo-hairpins.fasta`, `754-other-ncRNAs.fasta` and the `*-21-features.xls` / `*-48-features.xls` tables, parsed with xlrd as data only). Seqeron claims no authorship of the model; provenance, licence status (none stated) and removal path: `docs/THIRD_PARTY_DATA.md`. The package scripts read as text (nothing executed): `filter_all.java`, `mfe14/mfe23.java`, `bpcount1/2.java`, `RNAfoldfilter.java`, `Mfoldfilter.java`, `melt.pl`, `format1.java`, `miPred/genRNAStats.pl`, `genRandomRNA.pl`, `genRNARandomStats.pl` — they define the 21 features (formulas and printed precisions in `Pre_miRNA_Detection.md`). Oracles: (1) authors' training table through the model (numpy) Se 93.2 % / Sp 97.7 % — confirms model, range file and the feature order; shipped `seq.fasta.scale` rows reproduce the scaling to 2.7e-5 (six printed digits); (2) SMIRP/HuntMi per-hairpin tables: structure-only features exact; (3) ViennaRNA 2.8 with `params_load_RNA_Turner1999()` reproduces dQ, Diversity and NEFE of the HuntMi tables to 0.1-0.2 % (150 hairpins), with default Turner 2004 only to 20-26 %, so the feature definitions are right and the remaining gap is the energy model (request 3c). Not ported: package code (Perl, Java, `RNAspectral.exe`).

## Test datasets

1. Oracle forest: 60 trees, 560 rows, 4 exact 30:30 ties, 160 rows with features equal to split points (MiPredOracleData.cs).
2. Reference hairpins: hsa-mir-21 (MI0000077), hsa-let-7a-1 (MI0000060), hsa-mir-16-1 (MI0000070), hsa-mir-155 (MI0000681), hsa-mir-30a (MI0000088) precursors; three shuffles of let-7a-1; three pri-miRNAs with flanks; 60 stored training rows (MiPredReferenceData.cs).

## Assumptions and documented differences

- Fold: canonical Turner-2004 MFE engine instead of RNAfold 1.x (Turner 1999); p-value feature uses `DinucleotideShuffle` (uShuffle-exact) with a fixed seed instead of randfold's triplet-swap shuffle with `rand` — statistical equivalence tested, draws not reproducible.
- Licence: neither the package nor the mirror states one; only numeric model parameters (split variables/points/classes) are bundled; flagged for the owner.
