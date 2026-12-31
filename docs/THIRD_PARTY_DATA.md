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

Licence notices for program code that was ported to C# are in `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/Resources/PORTS_NOTICE.txt`
(BSD and MIT sources: Arriba, STAR-Fusion, SigProfiler, SciPy and others), `LIBSVM_NOTICE.txt` in the same directory and
`src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/*.LICENSE.md` (NumPy among them).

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

### 6. HairpIndex (Roden et al. 2017) and the Auyeung et al. 2013 apical UGU/GUG window — `MiRnaAnalyzer.HairpIndex.cs`

| | |
|---|---|
| What | (a) `AnalyzeHairpIndex`: a literal C# port of the MATLAB pipeline printed in the Supplemental Material of Roden et al. (Parts 2 and 3: `Hairpindex_miRNA_analyzer_v_1_1`, `Hairpindex_sequence_characteristics_v_1_1`; hairpin / stem-base detection, apical UGUG/UGU, basal UG, CNNC) with its seven tuning constants (`lrg_bub=5, cmbnd_bub=5, dtt=30, minLength=15, super_bub=12, close_dist=6, cactus_break=2`). (b) `FindApicalUguGugMotifs`: the positional window P22-P24 read from Supplemental Figure S7F of Auyeung et al. (the figure is not copied; only the three window positions). (c) Test excerpts: 30 rows (identifier, genomic sequence, ViennaRNA structure) with the per-hairpin annotation printed in Roden Supplemental Table S1 (`MiRnaHairpIndexReferenceData.cs`) and 11 rows of Auyeung Supplemental Table S2 (name, pre-miRNA, positions of UGU/GUG at P22-P24; in `MiRnaAnalyzer_HairpIndex_Tests.cs`), facts only. |
| Authors, citation | Roden C, Gaillard J, Kanoria S, Rennie W, Barish S, Cheng J, Pan W, Liu J, Cotsapas C, Ding Y, Lu J (2017) "Novel determinants of mammalian primary microRNA processing revealed by systematic evaluation of hairpin-containing transcripts and human genetic variation", Genome Research 27:374-384, doi:10.1101/gr.208900.116, PMC5340965 (the MATLAB code is credited in the file to Jonathan Gaillard). Auyeung VC, Ulitsky I, McGeary SE, Bartel DP (2013) "Beyond secondary structure: primary-sequence determinants license pri-miRNA hairpins for processing", Cell 152:844-858, doi:10.1016/j.cell.2013.01.031, PMC3707628. Fang W, Bartel DP (2015) "The menu of features that defines primary microRNAs and enables de novo design of microRNA genes", Molecular Cell 60:131-145, PMC4613790 (read for the 35-bp-stem numbering and the Table S3 / S4 definitions only; nothing from it is bundled). Seqeron claims no authorship of any of these algorithms or tables. |
| Origin | Files supplied by the repository owner on 2026-12-25 (publisher supplementary downloads, not reachable from the review host): Roden `Supplemental_Material.pdf` (65 pages, SHA-256 `0c7005a88aef8dac17c10d675a395572aaf0e4c1f066e38ce418a95b584fd062`) and `Supplemental_Table_S1.xls` (SHA-256 `64e5febd472735f1537e5a74d097a0f6426fb5d6fb3bfd137121ac96ec985dee`); Auyeung `NIHMS459086-supplement-02.xlsx` = Table S2 (SHA-256 `b6f84c74fab33a60187fd7932612113c36fb03b39025365c0d3840741500aeb0`) and `NIHMS459086-supplement-03.pdf` = supplemental figures and legends (SHA-256 `a0abe73262afe94e62d9f1241d123a2d21638e75291d0221064db8d68da6c8d2`); Fang & Bartel `NIHMS718904-supplement-4.xlsx` = Table S3 (SHA-256 `e5bad8050cd6ef1ba507912b32e6ab66f805c1ebe9fcf109b6be93b3c3ba6bb6`) and `NIHMS718904-supplement-5.xlsx` = Table S4 (SHA-256 `4338935f4f1f6a0b4ba73f662385a60528a183e683f2d362bd0284c543173202`), read only. Sequences in the test rows: miRBase 23.1 hairpin coordinates (public domain) + UCSC hg38 (freely available for any use; https://api.genome.ucsc.edu/getData/sequence, retrieved 2026-12-25, minus strand reverse-complemented); structures: ViennaRNA 2.8 `RNA.fold_compound(seq).mfe()` run for this test. |
| Licence status as found | Unknown: the supplements are journal supplementary files (Genome Research / Cell, copyright the publishers or authors; no licence statement in the files). The code is re-implemented, not copied (C# translation of the stated algorithm; comments cite the MATLAB variable names). Only facts are bundled (indices, lengths, motif flags, 11 pre-miRNA sequences that are miRBase hairpin subsequences); the files themselves, the tables and the figures are not in the repository. |
| What Seqeron added | The C# port, API, input validation, XML documentation, the measured agreement with Table S1 (docs/Evidence/MIRNA-CLEAVAGE-001-Evidence.md; unit report F62), the reconciliation of the three coordinate systems, tests. |
| Removal path | Delete `MiRnaAnalyzer.HairpIndex.cs`, `MiRnaHairpIndexReferenceData.cs`, `MiRnaAnalyzer_HairpIndex_Tests.cs`, `B13HeavyHairpIndex.cs` and the `ApicalUguGug*` members of `DroshaDicerCleavage` (+ MCP DTO fields); the rest of the miRNA module does not depend on them. |

## Epigenetics, chromatin and disorder modules (B15; added by audit item R6-A12, 2026-12-30)

Items 7-15 record the third-party data embedded by the B15 modules (`EpigeneticsAnalyzer*`, `DisorderPredictor*`). The per-file notes
`src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/Data/*.LICENSE.md` and `.../Seqeron.Genomics.Analysis/Resources/{DynaMine,Ronn}/NOTICE.md`
carry the full text; the Annotation notes are packed into the NuGet package under `third-party/` (R6-A12.3). Nothing here was deleted or
decided: the licence questions are listed as open under "Open owner decisions" in `docs/Validation/review-2026-09/B15.md`. Retrieval dates
below are those recorded in the per-file notes; checksums are of the files as embedded.

### 7. Roadmap Epigenomics ChromHMM models — `Data/roadmap_chromhmm_15_coreMarks_model.txt`, `Data/roadmap_chromhmm_18_core_K27ac_model.txt`

| | |
|---|---|
| What | Two verbatim ChromHMM `LearnModel` files (15-state coreMarks, 18-state core_K27ac) read by `EpigeneticsAnalyzer.ChromHmm`. |
| Authors, citation | Roadmap Epigenomics Consortium (2015) Nature 518:317-330; Ernst J, Kellis M (2012) Nat Methods 9:215-216. |
| Origin | `https://egg2.wustl.edu/roadmap/data/byFileType/chromhmmSegmentations/ChmmModels/{coreMarks,core_K27ac}/jointModel/final/model_{15_coreMarks,18_core_K27ac}.txt`; SHA-256 `bd6c09bd314e36e63a137695a62aefd5859fae72cbb1baf39b66f4e255ff7b58` / `36c47a46e256af8e3e8af3fcd9f4e413dddc4e60c07c4aabb8e561e18e35cf43`. |
| Licence status as found | Public NIH Roadmap Epigenomics research data, no use restriction other than citation (no licence text in the files). |
| What Seqeron added | Reader, forward-backward / Viterbi evaluator validated against `ChromHMM.jar` v1.28 (F26-F28). |
| Removal path | Delete the two files and the `ChromHmm` model loader members, their tests and MCP tools. |

### 8. Horvath BMIQ gold standard — `Data/horvath_bmiq_goldstandard.csv.gz`

| | |
|---|---|
| What | Column `goldstandard2` of `probeAnnotation21kdatMethUsed.csv` (21,368 probes), the calibration vector of Horvath's calculator, used by `EpigeneticsAnalyzer.Bmiq`. |
| Authors, citation | Horvath S (2013) Genome Biol 14:R115, doi:10.1186/gb-2013-14-10-r115. |
| Origin | `github.com/aldringsvitenskap/epigeneticclock` (raw.githubusercontent.com, master), retrieved 2026-12-23; source file SHA-256 `03801fda343c7904df6f720368e054471dc6fd13c504b08e8267ac6b4806cb8b`; embedded file SHA-256 `0756e776ad2e410620a4a0d3f6031e3540a95bec84cda57af258ca520c7643f0`. |
| Licence status as found | Paper and supplements CC BY 2.0; the repository is Apache-2.0 and states the original software is CC BY 2.0. Attribution required; changes (column subset, gzip) stated. |
| What Seqeron added | The BMIQ C# port (the R/RPMM/`optim` sources are not copied). |
| Removal path | Delete the file and `HorvathBmiqGoldStandard` / `HorvathBmiqProbes`; `BmiqCalibrate` already takes a caller-supplied gold standard. |

### 9. Sesame blood medians — `Data/sesame_450k_clock_medians.csv`, `Data/sesame_epic_clock_medians.csv`, `Data/published_clock_450k_medians.csv`, `Data/published_clock_epic_medians.csv`

| | |
|---|---|
| What | Per-probe blood beta-value medians (3 decimals) used to impute missing clock CpGs: 1,119 clock CpGs (450K, EPIC 1,100) and the 1,400 CpGs of the published clocks (item 10). |
| Authors, citation | sesameData / SeSAMe, Zhou Lab: Zhou W, Triche TJ, Laird PW, Shen H (2018) Nucleic Acids Res 46(20):e123. biolearn developers (the 450K copy). |
| Origin | sesameData v1.17.1 ExperimentHub `HM450.imputationDefault` / `EPIC.imputationDefault`, `Blood$median` (`https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/sesameData/v1.17.1/`), equal to biolearn 0.9.1 `biolearn/data/sesame_450k_median.csv` (486,425 of 486,425 rows). Retrieved 2026-12-23 (450K) and 2026-12-30 (EPIC; resource SHA-256 `2013fa19203ef2a5f85c5b5648563a6b88df4fc1c8617d173510494be7a851d4`). Embedded SHA-256: `c8bba031166313b669cb9c49f764e7d85cbb6052539df438f51364a75535296a` (450K), `5e3a98a4c7bfeb6eafbcda367020a7dff18c92c11fdb3d589129660c2aba171c` (EPIC), `d072e9c1d4ad4cd7d3aec6eeb0085bc2e7c9651c3ee609a288f03e6a96bb39a0`, `abac5479f38bff455e61c1d1855802b5a9dab7f83bb646947528ded674b6765e`. |
| Licence status as found | sesameData: Artistic-2.0 (modified, reduced copy, modification stated in the notes); biolearn: BSD-3-clause, Copyright (c) 2023 The biolearn developers (the notice is reproduced in `sesame_450k_clock_medians.LICENSE.md` and packed with the library). |
| What Seqeron added | Probe subsetting and rounding, `GetClockReferenceMedians`. |
| Removal path | Delete the four files; imputation then needs caller-supplied `referenceMeans` (available). |

### 10. Published epigenetic-clock tables — `Data/published_clock_coefficients.csv`, `Data/grimage_coefficients.csv`

| | |
|---|---|
| What | Coefficients of Hannum, Weidner, Vidal-Bralo, Lin, PedBE, DNAmTL, Zhang elastic net; GrimAge V1 / V2 surrogate models and Cox weights (`EpigeneticsAnalyzer.PublishedClocks.cs`). |
| Authors, citation | Hannum et al. 2013 Mol Cell 49:359; Weidner et al. 2014 Genome Biol 15:R24; Vidal-Bralo et al. 2016 Front Genet 7:126; Lin et al. 2016 Aging 8:394; McEwen et al. 2019 PNAS (PedBE); Lu et al. 2019 Aging 11:5895 (DNAmTL), 2019 Aging 11:303 and 2022 Aging 14:9484 (GrimAge); Zhang et al. 2019 Genome Med 11:54. PhenoAge and Horvath coefficients: Levine et al. 2018 Aging 10:573, Horvath 2013 / 2018. |
| Origin | Papers' supplements or the authors' repositories where opened; Lin, DNAmTL and GrimAge from the BSD-3 `biolearn` copies cross-checked against `pyaging` (supplements behind bot checks). Retrieved 2026-12-30. SHA-256 `ae1d66e748e3e8041293864f05cd6d2611965ef399abeb8c801bb300930c2481` (coefficients), `38747d7dc1652f4175a5ad9cf853a5247ad42f30af3f28ca6b9c5cf9d69eaf50` (GrimAge). |
| Licence status as found | Published results of the cited papers (attributed); Weidner CC BY 2.0, Vidal-Bralo CC BY 4.0, Zhang repository CC BY 4.0; biolearn BSD-3-clause. biolearn records for **PhenoAge, DNAmTL, GrimAge V1/V2**: "For cosmetics or life insurance applications, contact UCLA TDG regarding licensing status. For all other commercial usage contact the Clock Foundation." That restriction applies to the embedded GrimAge and DNAmTL (and PhenoAge) tables. |
| What Seqeron added | Loaders, evaluators, validation against biolearn / pyaging (F182-F184). |
| Removal path | Delete the files and the clocks that use them (`EpigeneticsAnalyzer.PublishedClocks.cs`, the PhenoAge table); the other clocks are independent. |

### 10b. Further published clock tables (R6-A5) - `Data/published_clock_coefficients_r6.csv`, `published_clock_reference_means_r6.csv`, `published_mitotic_clock_parameters.csv`, `zhang_blup_coefficients.csv.gz`, `published_clock_r6_450k_medians.csv`, `published_clock_r6_epic_medians.csv`, `published_clock_r6b_450k_medians.csv`, `published_clock_r6b_epic_medians.csv`, `altumage_model.pt`, `altumage_scaling.csv`, `gpage_model_{10,30,71,a,b,c}.json.gz`, `gpage_sites.csv`, `gpage_alpha.csv.gz`

| | |
|---|---|
| What | Coefficients of Bohlin, Knight, Lee (3), Mayne, Zhang 2017 mortality score, DunedinPoAm38, HRSInCHPhenoAge, Ying (3), EpiTOC1, StocH/P/Z, DNAmClockCortical; EpiTOC2 and MiAge parameters; Zhang 2019 BLUP (319,607 CpGs); AltumAge network (20,318 CpGs; PyTorch state dict and centre / scale); GP-age (six trained Gaussian-process models of 8,085-8,337 profiles, precomputed alpha); Sesame blood medians of their CpGs. |
| Authors, citation | See `Data/published_clock_coefficients_r6.LICENSE.md` (per-table source, sha256, cross-check). |
| Origin | Authors' repositories / supplements where opened (Zhang 2017, Knight, PoAm38, cortical, EpiMitClocks, meffonym, qzhang314); otherwise biolearn 0.10.1 (BSD-3) cross-checked with pyaging 0.6.6 (MIT). |
| Licence status as found | Published results of the cited papers; CC BY 4.0 (qzhang314); GPL-2 research-use-only notice (DunedinPoAm38, data only); BSD-3 / MIT for the re-implementation tables; Artistic-2.0 (sesameData); MIT (AltumAge repository); BSD-3 (biolearn redistribution of the AltumAge and GP-age files, GPy formulas). OrganAge not embedded (BLOCKED: plasma-protein input, preprint licence not verifiable). |
| What Seqeron added | Loaders, evaluators, MiAge optimiser, cohort-level PoAm38 / BLUP, AltumAge forward pass, GP-age posterior mean, validation against biolearn, pyaging and the authors' R code (F233-F237; GP-age / AltumAge: F236-F237). |
| Removal path | Delete the files and `EpigeneticsAnalyzer.PublishedClocksR6.cs` / `EpigeneticsAnalyzer.AltumAgeGpAge.cs`. |

### 11. DunedinPACE tables — `Data/dunedinpace_model.csv`, `Data/dunedinpace_gold_standard_means.csv.gz`

| | |
|---|---|
| What | 173 model weights, intercept, model means and 20,000 gold-standard probe means. |
| Authors, citation | Belsky DW, Caspi A, Corcoran DL, et al. (2022) eLife 11:e73420. |
| Origin | R package `danbelsky/DunedinPACE`, `R/sysdata.rda` object `mPACE_Models` (SHA-256 `356f3c31...`), exported with `tools/review/oracles/B15/otherclocks/export_dunedinpace.R`; cross-checked against biolearn. Retrieved 2026-12-30. SHA-256 `d354eedd68b803ce77d30b4c00d59ba72800887f08837acf744d35bb38a4693d` / `47663e68073b527a2ec56206851424758ad2ab10aa8c386b69a5a29dced2ba9f`. |
| Licence status as found | The package is GPL-3 (`License: GPL-3 + file LICENSE`). Whether a GPL-3 data table may be bundled in this MIT repository is an open owner decision. |
| What Seqeron added | Reader and evaluator (F182-F184). |
| Removal path | Delete both files and `DunedinPaceCoefficients` / `DunedinPaceGoldStandardMeans` / `CalculateDunedinPace`. |

### 12. DynaMine models — `Resources/DynaMine/dynamine_models.txt`

| | |
|---|---|
| What | The per-position corrections of the trained DynaMine models (all types and window sizes) summed per amino acid, as `repr` doubles. |
| Authors, citation | Cilia E, Pancsa R, Tompa P, Lenaerts T, Vranken WF (2013) Nat Commun 4:2741; (2014) Nucleic Acids Res 42:W264. Bio2Byte / Vrije Universiteit Brussel. |
| Origin | `b2bTools` 3.0.9 wheel (PyPI), `singleSeq/DynaMine/models/<type>/read<W>.model[_new].pkl.bz2`, via `tools/review/oracles/B15/dynamine/gen_dynamine.py codegen`. SHA-256 `e65116ade78d1c3ba18fb208f806cd73216abceda624636af231bc97d9a5c924`. |
| Licence status as found | GNU GPL v3 (b2bTools). Open owner decision (F197). |
| What Seqeron added | Loader and predictor (`DisorderPredictor.DynaMine.cs`). |
| Removal path | Delete the file; the loader is its only consumer and the caller can supply it. |

### 13. RONN prototype databases — `Resources/Ronn/model0.rec` ... `model9.rec`

| | |
|---|---|
| What | Byte-identical copies of the BioJava `biojava-protein-disorder` resources (model data of RONN). Concatenated SHA-256 `4e981e405dc93bd1f7b1f006c3a764424f1f963ff17e3a4cd4142aca58494fc1`; per-file hashes via `sha256sum`. |
| Authors, citation | Yang ZR, Thomson R, McNeil P, Esnouf RM (2005) Bioinformatics 21:3369-3376 (Oxford); JRONN 3.1 by Peter Troshin (BioJava). |
| Origin | `github.com/biojava/biojava`, `biojava-protein-disorder/src/main/resources/org/biojava/nbio/ronn/model{0..9}.rec`; see `Resources/Ronn/NOTICE.md`. |
| Licence status as found | BioJava module POM: LGPL v2.1; JRONN help text: Apache 2.0; the licence of the original RONN data is not stated. Open owner decision (F196). |
| What Seqeron added | Reader and predictor (`DisorderPredictor.Ronn.cs`). |
| Removal path | Delete the ten files; the caller can supply them. |

### 14. IsUnstruct constants — `DisorderPredictor.IsUnstruct.cs`

| | |
|---|---|
| What | The 21 energies, the coupling and boundary terms and the 171 tag patterns of `pred_del.cpp`, as C# constants. |
| Authors, citation | Lobanov MY, Galzitskaya OV (2011) "The Ising model for prediction of disordered residues from protein sequence alone", Phys Biol 8:035004. |
| Origin | `http://bioinfo.protres.ru/IsUnstruct/IsUnstruct_2.02.tar.gz` (v2.02), retrieved during F180. |
| Licence status as found | None stated in the archive. Open owner decision (F180); numbers are the method's published parameters, no program code is copied. |
| What Seqeron added | The C# evaluator and validation against the program's own outputs. |
| Removal path | Delete `DisorderPredictor.IsUnstruct.cs` and its tests / MCP tool, or make the constants caller-supplied. |

### 16. fLPS tables — `Resources/Flps/tables.h`

| | |
|---|---|
| What | Byte-identical copy of `src/tables.h` of the fLPS package: `logfactorial[0..20000]` (log10 n!, six digits) and the minimum-count tables for the domains and the equal background. |
| Authors, citation | Paul Martin Harrison; Harrison PM (2017) BMC Bioinformatics 18:476. |
| Origin | `codeload.github.com/pmharrison/flps/tar.gz/refs/heads/master`, `fLPS.tar.gz`; SHA-256 `24c60acdaea0c635fa9d3b84e5a80ad5e12710fdee99d7fd88b79693757ae040`. Retrieved 2026-12-30. |
| Licence status as found | 3-clause BSD, Copyright 2017 Paul Martin Harrison (`Resources/Flps/LICENSE.txt`, packed under `third-party/Flps/`); compatible with the MIT repository, notice retained. |
| What Seqeron added | Parser and the C# port of `fLPS.c` (`DisorderPredictor.Fps*.cs`). |
| Removal path | Delete the folder and the port; the tables are not reproducible from a composition. |

### 14a. EFoldMine and DisoMine model tables - `Resources/DisoMine/efoldmine_svc.txt`, `disomine_gru.txt`

| | |
|---|---|
| What | `efoldmine_svc.txt`: the scikit-learn 1.0.2 RBF `SVC` of EFoldMine (gamma, intercept, Platt A / B, 2186 support vectors with dual coefficients, `repr` doubles). `disomine_gru.txt`: the `gru1` network of DisoMine (bidirectional GRU 54 -> 30, 30-30-1 head, stored initial state; float32 text). |
| Authors, citation | Raimondi D, Orlando G, Vranken WF, Moreau Y (2017) Sci Rep 7:8940 (EFoldMine); Orlando G, Raimondi D, Codice F, Tabaro F, Vranken W (2022) J Mol Biol 434:167579 (DisoMine). Bio2Byte / Vrije Universiteit Brussel. |
| Origin | `b2bTools` 3.0.9 wheel (PyPI), `singleSeq/EFoldMine/models/efoldmine_converted.cPickle` and `singleSeq/DisoMine/disomine_converted.mtorch`, via `tools/review/oracles/B15/disomine/gen_disomine.py codegen`. SHA-256 `cf3900fa135ae003357a04b0c7ee9ed7e7c3fbe141e6422d7457ac65a48c4695` (efoldmine_svc.txt), `d3468d7e2cdaea7ea5f01477a8c1ae2ba1a1c2cb375bbb92fc48dd7c5a88d9bc` (disomine_gru.txt). |
| Licence status as found | GNU GPL v3 (b2bTools). Open owner decision (F241, F242); see `Resources/DisoMine/NOTICE.md`. |
| What Seqeron added | The loaders and the pipeline (`DisorderPredictor.DisoMine.cs`, `LibSvmClassifier.cs`). |
| Removal path | Delete the two files; `LoadEFoldMineModel` / `LoadDisoMineNetwork` are their only consumers and the caller can supply them. |

**Not bundled, caller-supplied:** the PSIPRED 4.1 weight files (GPL-3, 18 MB; github.com/psipred/psipred `data/`; `SEQERON_PSIPRED_DATA`) and the DISOPRED 3.1 distribution data (`data/` directory, the `dso_lib` nearest-neighbour library, `SEQERON_DISOPRED_DATA` / `SEQERON_DISOPRED_LIB`). The DISOPRED licence (github.com/psipred/disopred `LICENSE`) is "confidential, academic own-research use only, no redistribution", so neither the trained data nor outputs derived from the real library are stored in the repository; the committed DISOPRED test data are synthetic files of the real formats generated by `tools/review/oracles/B15/disopred3/gen_disopred3_oracle.py`, and only a few output lines of the programs run with the real weights on synthetic input are kept (`TestData/Disorder/Disopred3/oracle_real`, checked only when `SEQERON_DISOPRED_DATA` is set).

### 15. Ported algorithms with no bundled data

`FindCpGIslandsEmboss` follows EMBOSS `newcpgreport` / `cpgplot` (GPL, read in F89) and the Gardiner-Garden / Frommer and Takai-Jones
criteria; only the algorithm is re-implemented in C#, no EMBOSS code or data is copied. The metapredict network weights (R3-B4d) are
not bundled: the loader reads caller-supplied `.pt` / `.ckpt` files (the upstream licence of the trained weights is listed under open owner decisions).
