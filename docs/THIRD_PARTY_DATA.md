# Third-party model and parameter data bundled in Seqeron

This file is the single provenance record for numeric model or parameter data that Seqeron reproduces from the work of
others. For every item it states what the data is, where it came from (exact URL, retrieval date, upstream file name,
checksum of the file as obtained), who the real authors are, what Seqeron added, the upstream licence status as found, and how
the item is removed on request. The code files that hold the data carry a header that points here.

**General statement.** Seqeron claims no authorship of any model, parameter table or training result listed below. The
numbers are reproduced unchanged (decimal text parsed to double, or for TargetScan the exact decimal text of the file). The
authorship and the copyright of the original models, data and papers remain with the authors named per item. Seqeron's own
contribution is limited to the code that reads and evaluates the numbers (feature extraction, wrappers, public API, MCP
tools), its validation against the authors' own examples and against independent reference implementations, and the
documentation. Only numbers are bundled; no program code of the packages (Perl, Java, binaries) is copied. Please cite the
original papers when you use the corresponding functions.

**Removal path (all items).** On a request of a rights holder, or on a decision of the repository owner, the item is removed
by deleting the named data file(s), the public API and MCP tool(s) that use it and their tests, and by regenerating the tool
catalogs; nothing else depends on the data. Rights holders can reach the maintainers by opening an issue in this repository.

Other bundled data of the repository (resources of the Annotation, Epigenetics, Metagenomics and Oncology libraries) have
their own provenance and licence notes next to the data (`src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/Data/*.LICENSE.md`,
`src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/Resources/*.md`, `src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/*.LICENSE.md`,
`src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/Resources/*_NOTICE.txt`).

## RNA secondary structure (`RnaSecondaryStructure`)

### 0. ViennaRNA Turner 1999 parameter file — `Resources/ViennaRNA/rna_turner1999.par`

| | |
|---|---|
| What | The whole parameter file `rna_turner1999.par` of the ViennaRNA Package, unchanged, embedded in `Seqeron.Genomics.Analysis` and loaded by `RnaEnergyParameters.Turner1999` (MCP `model` = `turner1999`). |
| Authors, citation | ViennaRNA Package authors (Ivo Hofacker, Peter Stadler, Ronny Lorenz and co-authors), University of Vienna; Lorenz et al. (2011) Algorithms Mol Biol 6:26; parameters of Mathews, Sabina, Zuker, Turner (1999) J Mol Biol 288:911. |
| Origin | https://github.com/ViennaRNA/ViennaRNA, tag v2.7.0, `misc/rna_turner1999.par`; SHA-256 `c01de01f5eed471cadbbf615183b8ffb71dcaa85bae69e87fa3549febd267033`. Retrieved 2026-12-23, re-checked against the tag 2026-12-25. |
| Licence status as found | ViennaRNA licence (`COPYING`): **not MIT, not OSI-approved**. Use and modification permitted (research, educational, commercial); no redistribution of the package or derived works for any fee other than media costs; credit required; contact the authors for commercial products. Bundled on the repository owner's decision of 2026-12-25. Full notice: `src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/Resources/ViennaRNA/NOTICE.md`. |
| What Seqeron added | The file reader and the evaluator (`RnaEnergyParameters.cs`, `TurnerModel.cs`). The test data `turner1999_synthetic.par.gz` is a perturbed derivative of this file (same licence). |

Unlike the items below, this item is a copied file of a package with its own licence, not only numbers.

## miRNA module (`MiRnaAnalyzer`)

### 1. microPred model and scaling range — `MiRnaAnalyzer.MicroPredModel.cs`

| | |
|---|---|
| What | The trained libsvm C-SVC RBF model (`best-smote.model`: gamma 0.0019531, 908 support vectors, rho −4796.812363697747, 21 features) and the `svm-scale -r` range file (`range`: 21 features mapped to [−1, 1]) of the microPred classifier, as numbers in a generated C# file (`docs/Validation/review-2026-09/B13-source-search/gen_micropred_model.py` regenerates it). Used by `MiRnaAnalyzer.ClassifyPreMiRnaMicroPred`, `MicroPredDecisionValue`, `ScaleMicroPredFeatures`. |
| Authors, citation | Rukshan Batuwita and Vasile Palade (Computing Laboratory, University of Oxford): "microPred: effective classification of pre-miRNAs for human miRNA gene prediction", Bioinformatics 25(8):989-995, 2009, doi:10.1093/bioinformatics/btp107. |
| Origin | Authors' page http://www.cs.ox.ac.uk/people/manohara.rukshan.batuwita/microPred.htm (package `microPred.gz`, "microPred standalone version", the archive itself was not retrievable from the review host). Files taken from the public copy of the package in the SMIRP repository: `https://raw.githubusercontent.com/jrgreen7/SMIRP/master/progs/microPred/SVM/best-smote.model` and `.../SVM/range`. Retrieved 2026-12-23. |
| Checksums (files as obtained) | `best-smote.model`: SHA-256 `711f3045954ba1f955d51d7a39a246659389f3e105a35c22e98516a431361e86` (299505 bytes); `range`: SHA-256 `f7b5c398d936acfc71cf0a609a4c63ad7cb2ef550037c213926abf6359f659f7` (435 bytes). |
| Licence status as found | None stated (the package README and the authors' page contain no licence text; the authors' page offers the package for download). Described by the repository owner as freely available. Only numeric parameters are bundled. |
| What Seqeron added | Feature extraction on the library's canonical helpers (`MiRnaAnalyzer.MicroPredClassifier.cs`, `MiRnaAnalyzer.MicroPred.cs`: dF as a rule fitted to the package's own output tables (the closed `RNAspectral.exe` was never run or read), dS from the library's Turner 2004 enthalpies, ensemble features from the library's partition function, zD from dinucleotide shuffles), scaling and RBF evaluation, API, validation against the authors' own supplementary feature tables (unit report F59 in `docs/Validation/review-2026-09/B13.md`). |
| Test excerpts | `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/MiRnaMicroPredClassifierReferenceData.cs` and `MiRnaMicroPredReferenceData.cs` contain a few dozen rows (facts only) of the package's own example output (`SVM/seq.fasta.formatted`, `seq.fasta.scale`), of the authors' supplementary training table (`pre-miRNAs-21-features.xls`, `691-pre-miRNAs.fasta` on the authors' page above, retrieved 2026-12-23) and of the SMIRP/HuntMi per-hairpin tables (`progs/HuntMi/results/...`, Gudys A, Szczesniak MW, Sikora M, Makalowska I. 2013, HuntMi, BMC Bioinformatics 14:83). The full tables are not bundled. |

### 2. Triplet-SVM model — `MiRnaAnalyzer.TripletSvmModel.cs`

| | |
|---|---|
| What | The trained libsvm C-SVC RBF model `trainset_hsa163_cds168_unite.txt.model` (gamma 16, rho 2.74269, 141 support vectors, 32 features; 163 human pre-miRNAs vs 168 pseudo hairpins) as numbers. Used by `ClassifyPreMiRnaTripletSvm`, `TripletSvmDecisionValue`. |
| Authors, citation | Chenghai Xue, Fei Li, Tao He, Guo-Ping Liu, Yanda Li, Xuegong Zhang (Institute of Automation, Chinese Academy of Sciences; Tsinghua University): "Classification of real and pseudo microRNA precursors using local structure-sequence features and support vector machine", BMC Bioinformatics 6:310, 2005, doi:10.1186/1471-2105-6-310. |
| Origin | Package "triplet-svm-classifier060304" (readme dated 2006-03-04), home page http://bioinfo.au.tsinghua.edu.cn/mirnasvm/ (not reachable from the review host). Public mirror `https://raw.githubusercontent.com/PeterScott/mirna-prediction-nodejs/master/progs/triplet-svm-classifier060304/models/trainset_hsa163_cds168_unite.txt.model`, retrieved 2026-11-25. |
| Checksum | SHA-256 `c4f2825cafcfefb162a3077cebb91b2b5ce2d653b90e8adb383868fe90e307f7` (46011 bytes). |
| Licence status as found | None stated in the readme or on the mirror; the package is distributed by its authors for download and use. Only numeric parameters are bundled. |
| What Seqeron added | Line-by-line ports of the package's three feature scripts, folder substitution, API, MCP tools, cross-checks against the package examples and libsvm (`MiRnaAnalyzer.TripletSvm.cs`; unit report F42). |
| Test excerpts | The 40 query examples and results of the package (`examples/`, facts only) in `MiRnaTripletSvmReferenceData.cs`. |

### 3. MiPred random forest — `MiRnaAnalyzer.MiPredModel.cs`

| | |
|---|---|
| What | The trained random forest (1000 trees, 34 features; R `randomForest` model file `model.RData`), encoded as node tables (split variables, split points, node classes). Used by `ClassifyPreMiRnaMiPred`, `MiPredVotes`. |
| Authors, citation | Peng Jiang, Haonan Wu, Wenkai Wang, Wei Ma, Xiao Sun, Zuhong Lu: "MiPred: classification of real and pseudo microRNA precursors using random forest prediction model with combined features", Nucleic Acids Research 35(Web Server issue):W339-W344, 2007, doi:10.1093/nar/gkm368. |
| Origin | Distributed web-server package "MiPred" and its script `microRNAcheck_parallel.pl`; public mirror `https://raw.githubusercontent.com/PeterScott/mirna-prediction-nodejs/master/progs/MiPred/model.RData`, retrieved 2026-11-25. Read with a pure-Python R-serialization parser (nothing executed). |
| Checksums | `model.RData`: SHA-256 `51dda943d61599de19663eafc063c3ebe07f6c3e039c9cca9638d5485d53e350` (3043828 bytes); `microRNAcheck_parallel.pl`: SHA-256 `5b8fd4af9cfc6ee334479607a414cde01d637e12a3cf361a161c8532d1c0bb75`. |
| Licence status as found | None stated; the package is distributed by its authors for download and use. Only numeric parameters are bundled. |
| What Seqeron added | Port of the feature definitions of `microRNAcheck_parallel.pl`, the forest evaluator (checked 560/560 against R), API, MCP tools (`MiRnaAnalyzer.MiPred.cs`; unit report F47). |
| Test excerpts | Oracle votes of the forest on test hairpins (`MiPredOracleData.cs`, `MiPredReferenceData.cs`; facts only). |

### 4. TargetScan 7.0 tables and parameters — `MiRnaAnalyzer.TargetScanPctParameters.cs`, `...TargetScanTaSps.cs`, `...TargetScanTrees.cs`, `...TargetScanConservation.cs`

| | |
|---|---|
| What | PCT parameters (`PCT_parameters/{8mer,7mer_m8,7mer_1a}_PCT_parameters.txt`), the TA / SPS table (`TA_SPS_by_seed_region.txt`), the 84-species Newick trees (`Tree.bin_01..10.txt`, `Tree.generic.txt`) and the branch-length bin thresholds of `targetscan_70_BL_bins.pl`, each as the exact decimal text of the file. Used by `FindTargetScanSiteGroups`, `AssignTargetScanUtrBin`, `GetTargetScanBinTree`, `ScoreTargetScanConservation` and the context++ scoring. |
| Authors, citation | Friedman RC, Farh KK, Burge CB, Bartel DP (2009) Genome Res 19:92-105, doi:10.1101/gr.082701.108 (branch length, PCT; the PCT parameter files were generated by Vikram Agarwal, README_BL_PCT_70.txt); Garcia DM, Baek D, Shin C, Bell GW, Grimson A, Bartel DP (2011) Nat Struct Mol Biol 18:1139-1146, doi:10.1038/nsmb.2115 (TA, SPS); Agarwal V, Bell GW, Nam JW, Bartel DP (2015) eLife 4:e05005, doi:10.7554/eLife.05005 (TargetScan 7 / context++). |
| Origin | TargetScan Release 7.0 downloads: `https://www.targetscan.org/vert_70/vert_70_data_download/targetscan_70_BL_PCT.zip` (archive dated 2015-09-03) and the context-score kit file `TA_SPS_by_seed_region.txt` (mirror `https://raw.githubusercontent.com/nsoranzo/targetscan/main/TA_SPS_by_seed_region.txt`); retrieved 2026-11-25. |
| Checksums | `targetscan_70_BL_PCT.zip` `5ecd0e90c69b42c53d8820ec6cd1d8b8b32f85608fe03c30d567a99669be5885`; `8mer_PCT_parameters.txt` `0c0d021c7ba07754bb12fb4894ba627ab2be5c22a32edcc2370ba12bb6297fbf`; `7mer_m8_PCT_parameters.txt` `073842c7f8a8dcde31cd8872c37619aae59cc89d5ea398dbf4400044a8131bb3`; `7mer_1a_PCT_parameters.txt` `6c5da46704228e9cd0a43e2092df7d454b7c756b5623ad55e5ad05ea00bb62b2`; `TA_SPS_by_seed_region.txt` `d39a045c15e3a0de83afc0b1b029342b5a897f6a2e6224cf7e8c950f2ca58620`; `targetscan_70.zip` `6e23c72a…d749`; tree files and `targetscan_70_BL_bins.pl` with full checksums in the headers of `MiRnaAnalyzer.TargetScanTrees.cs`. |
| Licence status as found | TargetScan FAQ (www.targetscan.org/faqs.Release_7.html, opened 2026-11-25): "You're free to use TargetScan data or code for your research ... as long as you cite at least one TargetScan reference." |
| What Seqeron added | Re-implementation of the Perl pipelines (site finding, bins, branch length, PCT, context++ scores) and their validation against the TargetScan 7.0 outputs (unit reports of MIRNA-TARGET-001 and MIRNA-PCT-001). |

### 5. Not third-party: the in-repo ridge classifier (`ClassifyPreMiRna`)

The constants `PreMiRnaLogReg*` of `MiRnaAnalyzer.cs` are trained in this repository by `TrainPreMiRnaClassifier` on 13 human
pre-miRNA hairpins of miRBase (public domain dedication, https://mirbase.org) against their dinucleotide shuffles (method after
Altschul & Erickson 1985 and uShuffle, Jiang et al. 2008); the training is reproduced by a unit test. No third-party model data.
