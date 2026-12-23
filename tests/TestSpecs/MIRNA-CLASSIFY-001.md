# Test Specification: MIRNA-CLASSIFY-001

**Test Unit ID:** MIRNA-CLASSIFY-001
**Area:** MiRNA
**Algorithm:** Pre-miRNA Structure-Feature Classifier
**Status:** ☑ Complete — B13 re-review (2026-11-25 – 2026-12-22): Stage A PASS-WITH-NOTES / Stage B FAIL→FIXED (F23–F26, F42, F44, F47–F49). 2026-06-25 verdict (Stage A ✅ / Stage B ✅ / CLEAN) SUPERSEDED, history
**Last Updated:** 2026-11-25 (B13 review: F23–F26)

> **Validated.** Independently re-validated under the two-stage protocol; see
> `docs/Validation/reports/MIRNA-CLASSIFY-001.md`. miRBase positives verified against the live database, the
> AMFE/MFEI/GC/%paired features and the logistic score reproduced by hand to full double precision, di-shuffle
> negatives (two independent seeds) score below threshold, and the held-out AUC = 1.0 (**SUPERSEDED 2026-12-22, B13 F24: held-out accuracy 0.90 / AUC 0.984375 after the sourced trainer, the B12 folder and the uShuffle-exact shuffle**). Hardening tests CL13/CL14
> added.

---

## 1. Evidence Summary

| # | Source |
|---|--------|
| 1 | Bonnet et al. (2004), miRBase (public domain), Zhang (2006) MFEI |

## 2. Canonical Method(s)

`ClassifyPreMiRna` (logistic over MFE/AMFE/MFEI/GC/%paired) — an **in-repo model, not a published classifier** (13 positives, 52 shuffles, 5 features)

`ClassifyPreMiRnaTripletSvm` (published Triplet-SVM, Xue et al. 2005, authors' libsvm model; `MiRnaAnalyzer.TripletSvm.cs`, model data `MiRnaAnalyzer.TripletSvmModel.cs`)

`ClassifyPreMiRnaMiPred` (published MiPred, Jiang et al. 2007, NAR 35:W339, authors' 1000-tree randomForest model; `MiRnaAnalyzer.MiPred.cs`, model data `MiRnaAnalyzer.MiPredModel.cs`; opt-in, additive)

- **Source file:** `MiRnaAnalyzer.cs`
- **Test fixture:** `tests/Seqeron/Seqeron.Genomics.Tests/MiRnaAnalyzer_PreMiRna_Tests.cs`

## 3. Contract / Invariants

R: probability ∈ [0,1]; D: deterministic; threshold split positive/negative

## 4. Cross-check / Differential Oracle

- **Reference:** held-out miRBase vs shuffled (AUC)
- **Comparison (B13 2026-11-25):** held-out accuracy 0.90, AUC 0.984375 (scikit-learn on the same rows) — CL9.

## 4a. B13 additions (2026-11-25)

| ID | Test | Oracle |
|----|------|--------|
| CL1+ | `BasePairingPropensity` = 32/72 for hsa-mir-21 | dP = \|bp\|/L (Schultes 1999; Ng & Mishra 2007) |
| CL15 | `TrainPreMiRnaClassifier` reproduces the bundled constants (1e-12) and scikit-learn (1e-8) | sklearn 1.9.1 LogisticRegression(C = 1/(1e-3·45)) |
| CL16 | shared ridge fitter (`StatisticsHelper.FitLogisticRegressionIrls`, ridge overload) saturated case: b0 = 0, b = ln 2; ridge score equation | hand derivation |
| CL17 | `DinucleotideShuffle` scripted draws = uShuffle 1.1.2 output (3 cases) | `ushuffle.c` + replay randfunc |
| CL18 | low-acceptance graph `A500 G A500 C` not returned unshuffled | uniform: P(input) = 1/999 |
| CL19 | uniform over the 612 valid sequences of `ACGUGUCAGGAUCC` (χ² < 724.75) | Python Eulerian enumeration + scipy χ² |
| CL20 | `CalculateRandfoldPValue` = 21/200 (20 of 199), hsa-mir-21 1/100; guards | randfold.c counting rule (Python), ViennaRNA 2.8 |

## 4b. WP-9 / A12 — published classifier (Triplet-SVM, 2026-11-25)

| ID | Test | Oracle |
|----|------|--------|
| TS1 | 40 package examples: stem-loop span, 32 features (1e-12), decision value (1e-9), label; 37 positive / 3 negative | package `examples/` (1.txt → predict_format.txt → predict_result.txt) + libsvm 3.36 `svm_predict_values` |
| TS2 | Seqeron MFE folds of 5 pri-miRNAs + 5 shuffles (Random(2024)), min arm 22 and 12 (multi-candidate case) | package Perl scripts 2/3/4 + libsvm on the same structures |
| TS3 | default folder = `CalculateMfeStructure`; all 5 miRBase precursors called real | internal consistency |
| TS4 | `TripletSvmDecisionValue` at 3 vectors outside the training data (1e-12) | libsvm `svm_predict_values` |
| TS5 | DNA/lower case normalised; non-ACGU dropped; < min arm pairs empty; guards | package step 1/2 semantics |
| TS6b | `ComputeTripletFeatures` (named row; same test as TS6 plus the two-arm-pair `null` case) | definition in `3_step_triplet_coding_for_queries.pl`; a structure with two arm pairs returns null (package skips) |
| TS6 | hand-computed triplet coding of `GGGGAAAACCCC`/`((((....))))` | definition in `3_step_triplet_coding_for_queries.pl` |

Not committed: 300 random ViennaRNA 2.8 folds × min arm 22/12/6 (981 coded candidates) compared with the Perl scripts + libsvm: 0 differences (decision values < 1e-6, spans, sequences, structures, labels).

Test class: `MiRnaAnalyzer_TripletSvm_Tests.cs` (+ data `MiRnaTripletSvmReferenceData.cs`) holds TS1-TS6 above.

## 4c. WP-R2-1 — published classifier (MiPred, 2026-11-25)

Tests: `MiRnaAnalyzer_MiPred_Tests.cs` (data: `MiPredReferenceData.cs`, `MiPredOracleData.cs`).

| ID | Test | Oracle |
|----|------|--------|
| MP1/MP1b | hand-computed 32 triplet frequencies (`GAUCC`/`((.((`: V2, V11, V29 = 0.2); closing-bracket triplets not counted; DNA = RNA | `microRNAcheck_parallel.pl` counting loop (k = 1..n-2, divisor = LENGTH) |
| MP1c | `ComputeMiPredTripletFrequencies(sequence, dotBracket)` (public; the V1..V32 block of `ComputeMiPredFeatures`): covered by the MP1/MP1b hand-computed vectors and the MP2 12-sequence oracle (integer counts / LENGTH) | `microRNAcheck_parallel.pl` counting loop |
| MP2 | 32 frequencies of 12 sequences (5 precursors, 4 shuffles, 3 pri-miRNAs) = integer counts / length | independent Python port of the Perl, ViennaRNA 2.8 structures |
| MP3/MP3b | pre-judgement (MFE <= -15, >= 18 pairs, no multiloop, 51..137 nt, second-hairpin regex) on 12 structures + every boundary | Perl port; package regex |
| MP4 | forest votes on the 10 Python-derived 34-vectors (exact) | independent numpy traversal of the forest arrays parsed from `model.RData` |
| MP5 | 60 stored training rows of `model.RData`: votes (exact), in-sample class | numpy traversal; stored labels |
| MP6/MP6b | bundled forest: ntree 1000, 56,324 nodes (28,662 terminal), every tree a consistent full binary tree (9..103 nodes); corrupt tables rejected | parse of `model.RData` (ndbigtree, nrnodes 103) |
| MP7 | 60-tree forest trained locally with R `randomForest`, exported with `getTree`, 560 rows (300 fresh, 100 training, 160 built from split points of the forest, 131 of which land exactly on a split point of a tree path; 4 exact 30:30 ties): votes = `predict(type = "vote", norm.votes = FALSE)`; `<=` rule exercised | R 4.x randomForest 4.7-1.1 |
| MP8 | end-to-end (canonical fold, 999 seeded shuffles): 5 miRBase precursors hairpin-like, p <= 0.01, voted real (781/823/836/802/784 of 1000; Python 780/823/836/801/784) | Python port + numpy shuffles + ViennaRNA |
| MP9 | 2 shuffled let-7a-1 hairpins (s7, s9; s3 excluded: canonical engine scores a 1-nt bulge 1.26 kcal/mol below ViennaRNA) passing the pre-judgement: voted pseudo; p-value agrees with the numpy randfold-shuffle p within 4 sigma | Python port |
| MP10/MP11 | pri-miRNAs: hsa-mir-21 (multiloop), hsa-let-7a-1 (140 nt) not hairpin-like -> not classified; hsa-mir-155 (125 nt) passes and votes real | package pre-judgement |
| MP12-MP14 | determinism / default seed / clean-up (`tr`) / argument contract | package semantics |
| MP15 | other classifiers unchanged | existing values |

MCP exposure (WP-R3-2, `Seqeron.Mcp.Annotation.Tests`): `compute_triplet_features` (`ComputeTripletFeatures`, TS6/TS6b values), `triplet_svm_decision_value` (`TripletSvmDecisionValue`, TS4 libsvm values at 1e-12), `score_pre_mirna_features` (`ScorePreMiRnaFeatures`; equals `classify_pre_mirna` probability for hsa-mir-21, CL1 features -35.13 / 48.7917 / 1.0037142857142858), `dinucleotide_shuffle` (`DinucleotideShuffle`; first/last nucleotide, length and doublet counts preserved over 50 seeds, seeded determinism, CL6). Each wrapper only delegates and validates arguments. Not exposed as tools (internal/derived): `MiPredVotes` (forest-vote internals of `classify_pre_mirna_mipred`), `AssessMiPredHairpin` (its pre-judgement, reported as `isHairpinLike`), `GetTargetScanBinTreeNewick`/`GetTargetScanGenericTree` (static data accessors).

Differences from the package (documented, not simplifications): MFE/structure from the canonical Turner-2004 engine (package: RNAfold 1.x); shuffles with `DinucleotideShuffle` (package: randfold's triplet-swap shuffle with Perl `rand`), so the p-value feature is statistical (fixed default seed 1); model licence not stated (numeric parameters only) — owner decision.

## 4d. F58 — microPred structure features dF, dS, dS/L (2026-12-23)

Tests: `MiRnaAnalyzer_MicroPred_Tests.cs` (data: `MiRnaMicroPredReferenceData.cs`, 37 dF rows + 24 dS rows, facts from the package output shipped with SMIRP/HuntMi), `StatisticsHelper_SymmetricEigenvalues_Tests.cs` (numpy `eigvalsh`), heavy tier `B13HeavyMicroPred.cs` (7 properties/metamorphic).

| ID | Test | Oracle |
|----|------|--------|
| MPD1-MPD3 | single helix + hairpin = 2; chain of k 2-nt bulges = path graph P(k+2): 2 - 2cos(pi/(k+2)); multiloop with two hairpins = star K(1,3): 1 | Laplacian spectrum of path / star graphs (Fiedler 1973) |
| MPD4-MPD7 | 1x1 mismatch and 1-nt bulge absorbed, 1x2 loop / 2-nt bulge counted; no helix = 0 (Fiedler convention); outer lone pair at position 0 kept; bracket families; crossing / unbalanced rejected | package behaviour (reverse-engineered rule) and definition |
| MPD8 | 37 shipped hairpins covering every lone-pair class (|dF - package| < 1e-5; all 1973 shipped values reproduced, max 5e-7) | `results/<set>/<set>.fasta.all_features` col 6 of SMIRP/HuntMi |
| MPE1 | five NNDB hairpin examples (6-nt loop, GG first mismatch, special tetraloop CcgagG, all-C loop, special GU closure): dG within 0.006, dH within 0.08 of the NNDB sums | NNDB Turner 2004 section 5.3 worked examples (rounding of the enthalpy tables to 0.1) |
| MPE2 | dS = 1000 (dH - dG)/310.15; dG(T) linear in T through (dH, dS) | `melt.pl` formula; RESCALE_dG model |
| MPE3 | 24 shipped hairpins: Pearson > 0.5, median relative difference < 20 %, dS < 0 (full-set values: 0.929 / 10 % / mean +10 cal/(mol K)) | package dS (UNAfold 3.6, Turner 1999): statistical only |
| MPS1 | `ComputeMicroPredStructureFeatures`: default structure = `CalculateMfeStructure`, consistent fields, T = U, case | internal consistency |
| eigen | 8 numpy matrices (random, K5, P7, badly scaled), path-Laplacian closed form, 2x2 closed form, guards | numpy 2.5.3 `numpy.linalg.eigvalsh` |

Independent cross-check (not committed): ViennaRNA 2.8 default (Turner 2004) `eval_structure` at 27/47 C on the 1973 shipped structures vs `CalculateMicroPredEntropy`: Pearson 0.9998, median |difference| 2.1 cal/(mol K) (ViennaRNA's dcal rounding), 1939/1973 within 10; max 64 where the NNDB-only terms ViennaRNA lacks apply. Same ViennaRNA with `params_load_RNA_Turner1999()` slope: Pearson 0.985 with the package dS but a -121 cal/(mol K) bias.

## 4e. F59 — microPred classifier (Batuwita & Palade 2009; authors' model, 2026-12-23)

The model (`best-smote.model`) and range file are the numbers of the authors' package (Rukshan Batuwita, Vasile Palade, University of Oxford), reproduced unchanged; Seqeron claims no authorship of them. Origin, checksums, licence status and removal path: `docs/THIRD_PARTY_DATA.md`.

Tests: `MiRnaAnalyzer_MicroPredClassifier_Tests.cs` (data: `MiRnaMicroPredClassifierReferenceData.cs`: facts only), heavy tier `B13HeavyMicroPredClassifier.cs` (5 properties / fuzz).

| ID | Test | Oracle |
|----|------|--------|
| MC1 | 21 feature names in the SVM order | package README |
| MC2, MC2b | `ScaleMicroPredFeatures` reproduces the 5 shipped `seq.fasta.formatted` -> `seq.fasta.scale` rows (six significant digits as printed by svm-scale); range ends map to -1 / +1, midpoint to 0 | package example files; `svm-scale` definition |
| MC3, MC3b | `MicroPredDecisionValue` of 13 rows of the authors' training table = the model file evaluated independently in numpy (1e-2 absolute on values of order 1e3, the sum cancels 1e8 terms); >= 11 / 13 called pre-miRNA; the zero-Diversity variant | numpy RBF on the text-parsed model; authors' supplementary table |
| MC4 | Structure-only features (%GC, dF, Avg_BP_Stems, (A-U)/L, (G-C)/L, (G-U)/L, %X/stems) and loops/stems of 16 SMIRP/HuntMi hairpins on the package's RNAfold structure equal the package values (1e-9) | SMIRP/HuntMi `results/dme_500` tables |
| MC5 | NEFE, dQ, Diversity, Diff follow ViennaRNA 2.8 (Turner 2004) definitions on 5 hairpins: EFE within 0.5 % + 0.1 kcal/mol, Q and D within 10 % (NNDB energies vs ViennaRNA parameter file) | ViennaRNA 2.8 `bpp()` |
| MC6 | closed-form hairpin GGGGAAAACCCC: every feature by hand (66.67, dF = 2, 4 pairs / 1 stem, 100 %GC/stems, MFEI2-4 from E) | definitions of the package scripts |
| MC7, MC7b, MC7c | `ClassifyPreMiRnaMicroPred` fields consistent (scaled = scale(features), decision = model(features), label = decision > 0); same seed = same result; another seed changes only zD; given structure / DNA input; `zeroDiversityLikePackage` changes the decision only | internal consistency |
| MC8, MC8b | zD against 24 shuffles drawn by `DinucleotideShuffle(Random(7))` equals ViennaRNA 2.8 z of the same shuffles (0.05); parallel folding is order independent; homopolymer gives 0 | ViennaRNA 2.8 |
| MC9 | printed precision of the package text files (2/4/6/1 decimals) | `filter_all.java`, `genRNAStats.pl` printf formats |
| MC10-MC10c | undefined features (no base pair, no G/C) -> null, empty after clean-up -> null | package divisions by zero |
| MC11 | argument contract (null, shuffleCount < 2, minLoopSize < 0, structure length / alphabet / brackets) | sibling classifiers |
| heavy | pair-count identities of the 21 features for random hairpins (finite, AU+GC+GU = pairs, sum of %X/stems x stems = 100, ranges); DNA / case invariance; svm-scale increasing and per-feature; decision value continuity; fuzz of arbitrary text | feature definitions |

Independent measurements (not committed, reported in B13.md F59): per-feature agreement of the library with the authors' supplementary training table (9939 sequences), decision values and Se / Sp on the authors' training sets, zD against the authors' zD (20 pre-miRNAs x 1000 shuffles x 2 seeds), ViennaRNA 2.8 with `params_load_RNA_Turner1999` reproducing dQ / Diversity / NEFE to 0.1-0.2 %.

## 5. Validation Checklist (to restore ☑)

- [x] Stage A: retrieved Bonnet 2004 (di-shuffle null model), Zhang 2006 (AMFE/MFEI), miRBase (sequences verified live); formulas confirmed.
- [x] Stage B: implementation matches the source; features and logistic score reproduced by hand to full precision; held-out AUC = 1.0 at 2026-06-25 (0.984375 since B13 F24).
- [x] Full unfiltered `dotnet test Seqeron.sln` — Failed: 0 (Genomics 18771 passed, 0 warnings).
- [x] Flipped `☐ → ☑` in ROOT `ALGORITHMS_CHECKLIST_V2.md` (registry + catalog + Quick-Reference). (docs/checklists/* intentionally untouched.)
