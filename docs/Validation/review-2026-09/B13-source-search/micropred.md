# RES microPred (B13 F49) - report
Verdict: PARTLY OBTAINABLE (dF + oracle found, dS/Turner99 doable with new code; strict equality not reached yet)
Work dirs: research_micropred/ (downloads, text only, nothing executed), mp_work/ (my python: tg.py,t12.py,t16-19.py)

## New finding that changes F49
SMIRP/progs/HuntMi/{data,results}/ ships per-hairpin ORACLE tables produced by the microPred feature pipeline:
data/{691_xtrclust,dme_500,anolis_positive,anolis_negative_pred,positive,negative}.fasta + results/<n>/<n>.fasta.fold (RNAfold structure+MFE)
+ <n>.fasta.all_features (col6 = dF, col10 = dS, col11 = dS/L, col8 NEFE, col9 Diff, col21 Diversity ...) + selected_21_micropred_features.
691+500+282+500 = 1973 hairpins with sequence, structure and shipped dF/dS values. (raw.githubusercontent.com/jrgreen7/SMIRP/master/progs/HuntMi/...)

## (a) dF
- Observed dF values are exactly Fiedler values of PATH graphs P2..P9 (2.0, 1.0, 0.5858, 0.382, 0.2679...) plus small trees.
- Reverse-engineered tree graph (no source, published Gan 2003 text NOT opened/used): vertices = exterior root, hairpin loops,
  multiloops, internal/bulge loops with max(l,r)>=2 ((1,1) mismatch and 1-nt bulge are absorbed into the stem); stems = helices incl. absorbed
  tiny loops; helices of <2 bp ("lone pairs", incl. those bridged by 1x1 loops) are deleted and the neighbouring loops merged; edges = stems;
  dF = 2nd smallest eigenvalue of L = D - A.
- Result against shipped dF: 1934 / 1973 exact (98.0%) with this rule-set (672/691, 489/500, 271/282, 492/500).
- Residual 2%: lone pair flanked by 1-nt bulges: (1,0)+lone+(1,0), (0,1)+(0,1), (1,0)+(1,1) -> extra vertex; (0,1)+(1,1), (1,1)+(0,1|1,0|1,1),
  (0,1)+(1,0) -> no vertex (direction-dependent quirk of closed RNAspectral.c); plus outermost lone pair next to exterior counted as stem.
  Table is systematic (counts 2-51 per class, zero contradictions) -> finishing to 100% is feasible, est. 0.5-1 day.
## (b) dS, dS/L
- melt.pl: dS = 1000*(dH - dG)/310.15, dG = hybrid-ss-min MFE (UNAfold 3.6, 37C), dH = `ct-energy -s DH` of that structure.
- ViennaRNA 2.8 Turner1999 slope test (dS = -dG/dT from eval at 27/47C on RNAfold structure): corr 0.985 with shipped dS but biased
  (mean diff -121 cal/mol/K, 3/691 within 1 unit) -> ViennaRNA's DH tables are NOT UNAfold's. Not equivalent, no shortcut.
- Way out: UNAfold source + DH tables are on GitHub (rcallahan/UNAFold src/energy.c, ct-energy.c; pelinakan/UBD unafold/*.DH; also
  LinearFold/RNAiFold/eFISHent data_tables/*.dh, mfold-3.1.2 dat/*.dh). A DH-table evaluator + UNAfold-style MFE would reproduce dS; the 1973 shipped dS values are the oracle.
  Not tested here (est. 2-3 days; UNAfold 3.x is under the RPI academic non-commercial licence, NOT GPL: its code and *.DH tables must not be copied; clean-room from published Turner enthalpies only). Note dS depends on UNAfold's own MFE structure, not RNAfold's.
## (c) Turner 1999
- ViennaRNA 2.8 + RNA.params_load_RNA_Turner1999(), default dangles: RNAfold MFE structure identical for 636/691 (92%); energy of the shipped
  structure equal for 653/691 (94.5%; rest differ by 0.1-1.3 kcal: 1.6.4/1.8.5 vs 2.8 parameter-file differences).
  NEFE (ensemble FE/L): 200/200 within 1e-3; Diff 188/200; dG 188/200 (ties). Turner 2004 default: only 33/691 energies equal (so 2004 cannot reproduce).
  Diversity(shipped) = 0.5 * mean_bp_distance (ratio 0.5002+-0.001); dQ definition not matched (my Shannon-entropy/L ratio 0.43+-0.07, unresolved).
  zD/zG/zQ/zP/zF = 1000 dinucleotide shuffles -> stochastic; only distribution-level check possible (uShuffle exists, F23).
- Library: NO Turner-1999 mode (grep: only comments in MiRnaAnalyzer.MiPred.cs:79, RnaSecondaryStructure.Pseudoknot.cs:59; TurnerModel.cs/Turner2004Parameters only).
  A T1999 fold mode = new parameter set + loop-energy variants (special hairpins, dangles d2, mismatches) in B12-owned code: est. 3-5 days
  and would still be ~94% rather than 100% vs the 1.x oracle. Alternative: compute 1999 features offline with ViennaRNA 2.8 and bundle them? No - features must be computed for arbitrary input.
- Package quirk stays: format1.java writes only 20 of 21 features (Diversity=0 in shipped predictions).
## Decision matrix
OBTAINABLE only as a multi-day, cross-batch (B12 folding engine) project: dF (0.5-1 d, oracle ok) + dS (2-3 d, new DH evaluator) + Turner-99 fold mode (3-5 d, B12)
+ z-features stochastic. Result would be statistically close, not bit-exact (92-95% structure/energy equality) -> acceptance test = agreement on
shipped 21-feature vectors within tolerance + same SVM labels on the 6 shipped *.predictions/.scale sets (SVM/seq.fasta.scale, *.predictions in HuntMi/results).
## Alternatives
1. HeteroMirPred (asangphukieo/HeteroMirPred on GitHub; same microPred feature family, own model) - same blockers, no gain.
2. miRNAss (Stegmayer; CRAN, GPL-3, archived 2026-07-15, tarballs miRNAss_1.0..1.5 in CRAN Archive; semi-supervised, trains per run, features
   computed with RNAfold) - no frozen model; oracle = R run only. Weak candidate.
3. Triplet-SVM (F42) and MiPred (F47) are already done; HuntMi/miRBoost/MiRPara/DeepMir: no retrievable model found (not re-tried beyond F42/F49 list).
Sources opened: SMIRP README, microPred.pl, melt.pl, format1.java, HuntMi micropred_features.py + results/data files above, GitHub code-search listings,
CRAN miRNAss page/archive listing. Not opened: Gan/Pasquali/Schlick 2003, Fera 2004, RAG papers (not fetched), UNAfold *.DH contents, Bioconductor.

## Outcome (2026-12-23, F58)
Owner approved the port (separate assembly/licence is the owner's decision; the code is MIT clean-room). dF: the three residual classes of the table above were resolved (lone pair between (0,1)+(0,1) / (1,0)+(1,0) / (1,0)+(1,1) removed; outermost lone pair at position 0 kept; merged stems made only of lone pairs removed) -> 1973/1973 exact in C# (`MiRnaAnalyzer.CalculateMicroPredFiedlerValue`). dS / dS/L: NNDB Turner 1999 pages list ΔG only, so the library's Turner 2004 enthalpies (NNDB / Lu 2006, already in `TurnerModel`) were used, ΔH = temperature derivative of the rescaled energy; agreement with the shipped dS Pearson 0.929 (median relative 10 %), dS/L Pearson 0.39. No UNAfold material used. Details: B13.md F58.

## Update 2026-12-23 (F59, owner decision: bundle the authors' model)
The authors' page http://www.cs.ox.ac.uk/people/manohara.rukshan.batuwita/microPred.htm (200) offers `microPred.gz` (the link redirects to an HTML page from the review host, not retrievable) and the supplementary data: `691-pre-miRNAs.fasta`, `8494-pseudo-hairpins.fasta`, `754-other-ncRNAs.fasta`, `*-48-features.xls`, `*-21-features.xls` (all downloaded, xls parsed as data with xlrd). Model and range file taken from the SMIRP copy (`SVM/best-smote.model` 711f3045..., `SVM/range` f7b5c398...). The authors' supplementary training table is the decisive oracle: through the bundled model Se 93.2 % / Sp 97.7 %; it also shows that the HuntMi / SMIRP pipeline output has a degenerate zD and that `format1.java` drops feature 21. Results and numbers: B13.md F59; provenance: `docs/THIRD_PARTY_DATA.md`.

