---
type: concept
title: "Pre-miRNA classifiers (ridge-logistic, Triplet-SVM, MiPred, microPred, randfold)"
tags: [mirna, algorithm]
mcp_tools:
  - classify_pre_mirna
  - classify_pre_mirna_triplet_svm
  - classify_pre_mirna_mipred
  - classify_pre_mirna_micropred
  - calculate_randfold_pvalue
  - score_pre_mirna_features
  - compute_triplet_features
  - compute_mipred_features
  - calculate_mfe_index
sources:
  - docs/algorithms/MiRNA/Pre_miRNA_Detection.md
  - docs/Evidence/MIRNA-PRECURSOR-001-Evidence.md
  - docs/Evidence/MIRNA-CLASSIFY-001-Evidence.md
  - tests/TestSpecs/MIRNA-CLASSIFY-001.md
  - docs/THIRD_PARTY_DATA.md
source_commit: bc5583fdb6503df9e4d7cdadff3f2304dcc13cbb
created: 2026-12-21
updated: 2026-12-23
graph:
  relationships:
    - predicate: relates_to
      object: concept:pre-mirna-hairpin-detection
      source: pre-mirna-classifiers
      evidence: "B13 F23-F26, F42, F47-F49, F53: classifier layer on top of the MFE hairpin scan"
      confidence: high
      status: current
    - predicate: depends_on
      object: concept:rna-minimum-free-energy-folding
      source: pre-mirna-classifiers
      evidence: "all classifiers fold with RnaSecondaryStructure.CalculateMfeStructure (Turner 2004)"
      confidence: high
      status: current
---

# Pre-miRNA classifiers (ridge-logistic, Triplet-SVM, MiPred, randfold)

Four opt-in ways to decide "is this hairpin a real pre-miRNA?", all downstream of the hairpin scan in
[[pre-mirna-hairpin-detection]] and all folding with the canonical Turner-2004 engine
([[rna-minimum-free-energy-folding]]). Record of the review: `docs/Validation/review-2026-09/B13.md`
(F23-F26, F42, F44, F47-F49, F53), spec `tests/TestSpecs/MIRNA-CLASSIFY-001.md`.

| Classifier | Method (source) | Verification |
|-----------|-----------------|--------------|
| `ClassifyPreMiRna` | in-repo ridge-logistic over `[FreeEnergy, AMFE, MFEI, GC, PairedFraction]`; 13 miRBase positives, 4 shuffles each | coefficients = scikit-learn `LogisticRegression` to 4e-12; held-out accuracy 0.90, AUC 0.984375 |
| `ClassifyPreMiRnaTripletSvm` | Xue 2005 Triplet-SVM: 32 triplet features, shipped package model | libsvm 3.36 reproduces the package 40/40; 981 coded candidates, 0 differences vs the perl + libsvm pipeline |
| `ClassifyPreMiRnaMiPred` | Jiang 2007 MiPred random forest (1000 trees, 34 features, pre-judgement MFE <= -15) | forest votes equal R `randomForest` on 560/560 rows |
| `CalculateRandfoldPValue` | Bonnet 2004 randfold: MFE rank among N dinucleotide shuffles, P = (1 + equal + less)/(N+1) | transcription of `randfold.c`; hsa-mir-21 and let-7a-1 P = 0.01 |

**Details worth knowing.**
- The ridge fit (F53; scikit-learn newton-cg oracle, 24 cases) is the shared `StatisticsHelper.FitLogisticRegressionIrls` with a ridge option (F53; the
  private fitter was deleted). Training constants are regenerated after B12 changed the MFEs (F24).
- `DinucleotideShuffle` is the exact uShuffle algorithm (Wilson arborescence, no capped retry; 2000/2000
  identical vs `ushuffle.c`, F23), the background of every shuffle-based test.
- Feature definitions: `BasePairingPropensity` dP = |bp|/L; `PairedFraction` = 2 dP (F25).
  `CalculateMfeIndex` validates its arguments (F48).
- Triplet-SVM and MiPred use the canonical fold (RNAfold 1.x in the originals) and an uShuffle-seeded
  shuffle, documented as differences, not simplifications.

**MiPred evidence** (`docs/Evidence/MIRNA-CLASSIFY-001-Evidence.md`, WP-R2-1). The original package (`model.RData`, `microRNAcheck_parallel.pl`
from a public mirror; script read only, model parsed without executing R) is a randomForest of 1000 trees, mtry 3, classes N (168 pseudo) /
P (163 human pre-miRNAs), 34 variables (32 centre-nucleotide x 3-position local-structure counts / length, MFE, randfold p-value), OOB error
0.0332. Pre-judgement `MFE <= -15 && pairs >= 18 && no multiloop && 51 <= length <= 137`; real iff P(real) > 0.5. Oracle: local R
randomForest 4.7-1.1 votes on 560 rows (4 exact ties, 160 rows on split points) and ViennaRNA 2.8 for the reference hairpins. Documented
differences: canonical Turner-2004 fold instead of RNAfold 1.x, uShuffle-exact shuffle with fixed seed instead of randfold's triplet swap;
no licence stated by the package (numeric parameters only are bundled, flagged to the owner).

**microPred (Batuwita & Palade 2009; F58 structure features, F59 classifier).** The model is the **authors' own** (Rukshan Batuwita and
Vasile Palade, University of Oxford, Bioinformatics 25:989-995): libsvm RBF SVM (908 support vectors) and `svm-scale` range file,
reproduced unchanged as numbers; Seqeron claims no authorship of them (provenance, checksums, licence status "none stated", removal path in
`docs/THIRD_PARTY_DATA.md`). `ClassifyPreMiRnaMicroPred` computes the 21 SVM features from the definitions of the authors' package scripts on
library helpers: `CalculateMicroPredFiedlerValue` = dF, the second Laplacian eigenvalue (`StatisticsHelper.SymmetricEigenvalues`) of the RNA
tree graph (loops = vertices, helices = edges; 1-nt bulges / 1x1 mismatches absorbed, lone pairs removed), a rule fitted to the 1973 per-hairpin
outputs shipped with SMIRP/HuntMi (**1973/1973**; the closed `RNAspectral.exe` was never run); dS, dS/L with `melt.pl`'s 1000 (dH - dG)/310.15 and
the library's Turner-2004 enthalpies; dQ, NEFE, Diff, Diversity from the partition function; zD = z-score of sum p(1-p) against 1000
dinucleotide shuffles (seeded, parallel); %GC, MFEI1-4, pair-type fractions. Each value is rounded where the package prints it. **Measured
(F59):** the authors' own training feature table through the bundled model gives Se 93.2 % / Sp 97.7 % (691 pre-miRNAs vs 8494 pseudo hairpins +
754 ncRNAs); this library's features Se 82 % / Sp 80 %, because the package used RNAfold 1.6.4 / UNAfold (Turner 1999) and the library Turner
2004 (replacing only dQ, NEFE, Diff, Diversity by the authors' values: 89.6 % / 97.1 %; ViennaRNA 2.8 with Turner 1999 reproduces them to 0.1-0.2 %,
so the definitions are right and a Turner-1999 mode, request 3c, is the way to close the gap). Package defects: `format1.java` drops feature 21
(shipped predictions use Diversity = 0; option `zeroDiversityLikePackage`), the SMIRP/HuntMi copies emit a degenerate zD. Other classifier-model data licence: the
Triplet-SVM package and MiPred state none; owner chose to keep the numeric parameters bundled with source
URL and SHA-256 in the generated headers. The miRDeep2 read-stacking signal stays out of scope (needs reads).
