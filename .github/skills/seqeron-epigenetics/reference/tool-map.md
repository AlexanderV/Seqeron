# seqeron-epigenetics — tool map (all 13)

Server: **annotation**. One backing class: `EpigeneticsAnalyzer.*`.
This skill is **not** in `domain-map.json`, so it has **no** generated `_generated/tools.md` —
**this curated map is the index.** Verify schemas in `docs/mcp/tools/annotation/<tool>.md`.

> Coordinates are **0-based**; CpG-island `end` is **exclusive**. Methylation levels & β-values are
> fractions **0..1**; histone-mark & accessibility signals are **0..1** (`predict_chromatin_state`
> throws on out-of-range). Always confirm exact I/O in the tool doc.

## CpG detection / composition

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_cpg_sites` | `EpigeneticsAnalyzer.FindCpGSites` | 0-based start index of every `CG` dinucleotide (case-insensitive). | `find_cpg_sites.md` |
| `cpg_observed_expected` | `EpigeneticsAnalyzer.CalculateCpGObservedExpected` | CpG O/E = observed / ((C·G)/len); `0` when len<2 or no C/G. | `cpg_observed_expected.md` |
| `find_cpg_islands` | `EpigeneticsAnalyzer.FindCpGIslands` | Gardiner-Garden & Frommer (1987): sliding `minLength` windows with GC ≥ `minGc` **and** O/E ≥ `minCpGRatio`, merged; merged run must still meet both. Defaults 200 / 0.5 / 0.6. | `find_cpg_islands.md` |

## Methylation contexts & calling

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_methylation_sites` | `EpigeneticsAnalyzer.FindMethylationSites` | Classify each C into CpG / CHG / CHH (H=A/C/T) with up-to-3-base context. Sequence-only → `methylationLevel`/`coverage` = 0. | `find_methylation_sites.md` |
| `simulate_bisulfite_conversion` | `EpigeneticsAnalyzer.SimulateBisulfiteConversion` | Frommer 1992: unprotected C→T (case preserved); cytosines in `methylatedPositions` (0-based) survive; other bases unchanged; strand-specific; same length out. Optional `reverseStrand` (bottom strand, forward G→A) and seeded incomplete conversion (`nonConversionRate`, `seed`: one `Random(seed)` draw per unprotected cytosine) and over-conversion of 5mC (`methylatedConversionRate`). | `simulate_bisulfite_conversion.md` |
| `methylation_from_bisulfite` | `EpigeneticsAnalyzer.CalculateMethylationFromBisulfite` | Bismark (Krueger & Andrews 2011): at each reference CpG, read `C`=methylated, `T`=unmethylated, else ignored; `level`=meC/(meC+unmeC), `coverage`=valid C/T calls; zero-coverage CpGs omitted. Optional `reverseStrand` reads (G=meth, A=unmeth), `contexts` (CpG/CHG/CHH), `mergeStrands` (Bismark `--merge_CpG`); `readPairs` (overlap counted once), `ignore*` end trimming, `minBaseQuality`. | `methylation_from_bisulfite.md` |
| `methylation_profile` | `EpigeneticsAnalyzer.GenerateMethylationProfile` | Schultz 2012 weighted level `Σ(level·cov)/Σcov` per context (global/CpG/CHG/CHH); `totalCpGSites`, `methylatedCpGSites` (level ≥ required `levelCutoff` when no rate is given), `methylationByPosition` sorted. Optional `nonConversionRate`/`controlSites` (Schultz Box 1 binomial gate; rate = Σmeth/Σcov of an unmethylated control, methylpy). | `methylation_profile.md` |

## Differential / comparative methylation

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_dmrs` | `EpigeneticsAnalyzer.FindDMRs` | methylKit tiling (Akalin 2012): fixed `windowSize` windows with ≥ `minCpGCount` CpGs and `|mean(s2−s1)| > minDifference` (strict); two-sided Fisher p on pooled counts; `Hypermethylated` (s2>s1) / `Hypomethylated`. Defaults 1000 / 0.25 / 3. **`sample1`=control, `sample2`=treatment.** | `find_dmrs.md` |
| `filter_methylation_by_coverage` | `EpigeneticsAnalyzer.FilterByCoverage` | methylKit filterByCoverage for one sample: keep sites with coverage >= `loCount` and < `hiCount`; `loPerc` / `hiPerc` (R quantile type 7) override the counts. | `filter_methylation_by_coverage.md` |
| `normalize_methylation_coverage` | `EpigeneticsAnalyzer.NormalizeCoverage` | methylKit normalizeCoverage: scale each sample's coverage by max(median or mean)/own (R round-half-to-even on methylated and unmethylated counts separately). | `normalize_methylation_coverage.md` |
| `predict_imprinted_genes` | `EpigeneticsAnalyzer.PredictImprintedGenes` | Report a gene when `|maternal−paternal| ≥ minDifference` (default 0.4); `parentalOrigin` Maternal/Paternal, `imprintingScore` = `|diff|/(mat+pat+0.01)` capped 1, `hasDMR` when `|diff|>0.5`. | `predict_imprinted_genes.md` |

## Epigenetic age

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `epigenetic_age` | `EpigeneticsAnalyzer.CalculateEpigeneticAge` | Horvath 2013 clock: linear predictor `intercept + Σ coef·β` over shared CpGs → years via inverse calibration (adult.age=20; exp branch for x<0, linear for x≥0). Default model: caller coefficient table; `model` = horvath2013 / skin_blood / phenoage selects an embedded clock with imputation, `custom_linear` omits the transform. | `epigenetic_age.md` |
| `phenotypic_age` | `EpigeneticsAnalyzer.CalculatePhenotypicAge` | Clinical (blood-chemistry) Phenotypic Age of Levine et al. | `phenotypic_age.md` |
| `horvath_anti_transform` | `EpigeneticsAnalyzer.HorvathAntiTransform` | Horvath 2013 inverse calibration anti.trafo (adult.age = 20): maps a clock's linear predictor to years, (1+20)·exp(x) − 1 for x < 0, else (1+20)·x + 20. | `horvath_anti_transform.md` |
| `hybrid_impute_clock_matrix` | `EpigeneticsAnalyzer.HybridImputeClockMatrix` | Cohort imputation of clock CpGs as biolearn's hybrid_impute: a CpG measured (present, not NaN) in at least threshold of the samples takes the cohort mean where missing; every other clock CpG takes the reference mean in all samples (default: Sesame 450K medians). | `hybrid_impute_clock_matrix.md` |
| `bmiq_calibrate` | `EpigeneticsAnalyzer.BmiqCalibrate` | Beta-mixture quantile calibration of one methylation profile to a gold-standard profile of the same probes (Horvath's BMIQcalibration, NORMALIZATION.R, default arguments). | `bmiq_calibrate.md` |
| `impute_knn` | `EpigeneticsAnalyzer.ImputeKnn` | Bioconductor `impute.knn` (k-nearest-neighbour imputation of a CpG × sample matrix; Troyanskaya 2001). | `impute_knn.md` |
| `epigenetic_age_cohort` | `EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort` | Horvath 2013 DNAm age of a cohort as `StepwiseAnalysis.R`: cohort `impute.knn`, optional BMIQ, 353-CpG clock. | `epigenetic_age_cohort.md` |
| `dnam_telomere_length` | `EpigeneticsAnalyzer.CalculateDnamTelomereLength` | DNAmTL (Lu 2019), 140 CpGs, kilobases; missing CpGs imputed with Sesame medians. |
| `grimage` | `EpigeneticsAnalyzer.CalculateGrimAge` | DNAmGrimAge (v1) / GrimAge2 (v2) of one sample from CpGs, age and sex; surrogates and Cox score returned. |
| `grimage_acceleration` | `EpigeneticsAnalyzer.CalculateGrimAgeAcceleration` | AgeAccelGrim: OLS residual of DNAmGrimAge on age over a cohort. |
| `dunedin_pace` | `EpigeneticsAnalyzer.CalculateDunedinPace` | DunedinPACE pace of aging for a cohort (official PACEProjector procedure incl. quantile normalisation). |
| `zhang_epigenetic_age` | `EpigeneticsAnalyzer.CalculateZhangElasticNetAges` | Zhang 2019 elastic-net age (authors' pred.R: whole-array standardisation); pass whole arrays. |
| `predict_roadmap_chromatin_state` | `EpigeneticsAnalyzer.ChromHmmModel.DecodeLocus` | Decode one locus without genomic context with a ChromHMM model: P(state \| marks) ∝ prior · Π P(mark \| state). | `predict_roadmap_chromatin_state.md` |
| `segment_chromatin_states` | `EpigeneticsAnalyzer.SegmentChromatinStates` | Segment one chromosome into chromatin states as ChromHMM MakeSegmentation: forward-backward over the binarized bins, each bin takes its maximum-posterior state, equal neighbours are merged. | `segment_chromatin_states.md` |
| `binarize_read_counts` | `EpigeneticsAnalyzer.BinarizeReadCounts` | Binarize per-bin read counts of one mark with ChromHMM's Poisson background (BinarizeSignal/BinarizeBed): present when the count reaches the largest t with P(X >= t) >= poissonThreshold, X ~ Poisson(mean count, or the control-scaled mean). | `binarize_read_counts.md` |
| `predict_imprinted_genes_from_allele_counts` | `EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts` | Test allele-specific methylation from read counts: two-sided Fisher exact test per gene, Benjamini-Hochberg over all genes; report genes with q < maxQValue and \|maternal - paternal fraction\| > minDifference (defaults 0.001 and 0.20, Akbari et al. | `predict_imprinted_genes_from_allele_counts.md` |
| `annotate_dmrs` | `EpigeneticsAnalyzer.AnnotateDMRs` | Replace the annotation of every DMR (e.g. | `annotate_dmrs.md` |
| `fisher_exact_test` | `EpigeneticsAnalyzer.FisherExactProbability` | Fisher's exact test of a 2x2 count table [[a, b], [c, d]] (e.g. | `fisher_exact_test.md` |
| `get_methylation_context` | `EpigeneticsAnalyzer.GetMethylationContext` | Methylation context (CpG, CHG or CHH; Bismark rules) of the cytosine at a 0-based position, on the supplied strand or (reverseStrand) on the opposite strand, where index is the position of the G. | `get_methylation_context.md` |
| `merge_methylation_strands` | `EpigeneticsAnalyzer.MergeStrands` | Pool the read counts of the two strands of every CpG (optionally CHG) site into one unit at the top-strand C (Schultz 2012; Bismark coverage2cytosine --merge_CpG; methylKit destrand). | `merge_methylation_strands.md` |
| `bisulfite_mbias` | `EpigeneticsAnalyzer.ComputeMBias` | Bismark methylation-extractor M-bias table (read number x context x 1-based read position) from single-end `bisulfiteReads` or `readPairs`; choose `ignore*` trimming for `methylation_from_bisulfite`. | `bisulfite_mbias.md` |
| `align_bisulfite_reads` | `EpigeneticsAnalyzer.AlignBisulfiteReads` | Bismark v0.24.2 style single-end alignment: C->T / G->A converted reads and reference, Bowtie 2 end-to-end on OT/OB (+CTOT/CTOB for `NonDirectional`, `Pbat`), unique-best-hit rule, status/chromosome/position/strand/CIGAR/AS/XS/MAPQ per read and mapping-report counts. | `align_bisulfite_reads.md` |
| `methylation_from_bisulfite_reads` | `EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteReads` | Alignment + methylation call per chromosome (Bismark + methylation extractor); `contexts`, `ignore*` trimming, `minBaseQuality`; `local`, `phred64`, -L -N -D -R, gap penalties. | `methylation_from_bisulfite_reads.md` |
| `align_bisulfite_read_pairs` | `EpigeneticsAnalyzer.AlignBisulfiteReadPairs` | Bismark -1/-2 paired alignment (four instances, pair MAPQ, --non_bs_mm, --ambig_bam, --un/--ambiguous routing); equal to Bismark v0.24.2 on 359 pairs x 3 libraries. | `align_bisulfite_read_pairs.md` |
| `methylation_from_bisulfite_read_pairs` | `EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteReadPairs` | Paired alignment + methylation extractor -p (overlap once, `includeOverlap`, per-mate trimming, gapped mates); 0 differences from the real extractor. | `methylation_from_bisulfite_read_pairs.md` |
| `aimer_get_bin` | `EpigeneticsAnalyzer.CallAimerBin` | AIMER get_bin for one bin (Luo 2024): two-group Bernoulli-mixture EM over per-read CpG counts (m1, m2, a1, group read counts, diff). Window sliding / read-to-bin assignment are the caller's. | `aimer_get_bin.md` |
| `aimer_bin_extension` | `EpigeneticsAnalyzer.ExtendAimerBins` | AIMER bin_extension: valid bins (|diff| > 0.85, minor fraction > 0.3) chained at gap <= 700, region filters 0.9 / 10 / 0.4, longest per chromosome. | `aimer_bin_extension.md` |
| `aimer_get_amr` | `EpigeneticsAnalyzer.ScoreAimerRegions` | AIMER get_amr: logistic imprinting-like probability (coefficients caller-supplied, unpublished), TSS/known-DMR/tissue annotation and exclusion. | `aimer_get_amr.md` |
| `call_peaks` | `EpigeneticsAnalyzer.CallPeaks` | MACS3 3.1.0 `callpeak` from read/fragment intervals (model or `noModel`, control, local lambda, p/q scores; `--call-summits`, `--broad` (broadPeak/gappedPeak), `--cutoff-analysis`, `--down-sample --seed`); no `--ratio`/`--SPMR`/BAM. | `call_peaks.md` |
| `parse_alignment_reads` | `EpigeneticsAnalyzer.ParseBedReads` / `ParseBedpeFragments` / `ParseSamReads` / `ParseElandReads` / `ParseElandMultiReads` / `ParseElandExportReads` / `ParseBowtieReads` / `ParseSamFragments` | MACS3 `-f` BED / BEDPE / SAM / ELAND / ELANDMULTI / ELANDEXPORT / BOWTIE text parsers and the BAMPE rule on SAM text -> `call_peaks` intervals + tag size. | `parse_alignment_reads.md` |
| `compare_bedgraphs` | `EpigeneticsAnalyzer.CompareBedGraphs` | MACS3 `bdgcmp`: ppois, qpois, subtract, logFE, FE, logLR, slogLR, max of two bedGraphs. | `compare_bedgraphs.md` |
| `refine_peak_summits` | `EpigeneticsAnalyzer.RefinePeakSummits` | MACS3 `refinepeak`: strand-balance summit refinement (`_R` / `_F`). | `refine_peak_summits.md` |
| `filter_duplicate_reads` | `EpigeneticsAnalyzer.FilterDuplicateReads` | MACS3 `filterdup`: keep N / auto / all duplicates per strand and 5' position (fragments for paired-end); BED text. | `filter_duplicate_reads.md` |
| `random_sample_reads` | `EpigeneticsAnalyzer.RandomSampleReads` | MACS3 `randsample`: seeded random subset by percentage or number (numpy RandomState parity). | `random_sample_reads.md` |
| `predict_fragment_size` | `EpigeneticsAnalyzer.PredictFragmentSize` | MACS3 `predictd`: fragment size d from the paired-peak cross-correlation model (mean fragment length for paired-end). | `predict_fragment_size.md` |
| `pileup_reads` | `EpigeneticsAnalyzer.PileupReads` | MACS3 `pileup`: extended-read (or fragment) coverage as bedGraph rows. | `pileup_reads.md` |
| `bedgraph_operate` | `EpigeneticsAnalyzer.OperateBedGraph` | MACS3 `bdgopt`: multiply, add, max, min, p2q (BH q-values) of a bedGraph. | `bedgraph_operate.md` |
| `combine_bedgraph_replicates` | `EpigeneticsAnalyzer.CombineBedGraphReplicates` | MACS3 `cmbreps`: Fisher / max / mean of replicate bedGraphs. | `combine_bedgraph_replicates.md` |
| `differential_peaks` | `EpigeneticsAnalyzer.CallDifferentialPeaks` | MACS3 `bdgdiff`: condition-1 / condition-2 / common regions from two conditions' pileup and lambda bedGraphs. | `differential_peaks.md` |
| `deduplicate_bisulfite_alignments` | `EpigeneticsAnalyzer.DeduplicateBismark` | Bismark `deduplicate_bismark -s/-p [--barcode]`: strand + start/end key, first alignment kept; counts and report. | `deduplicate_bisulfite_alignments.md` |
| `filter_non_converted_reads` | `EpigeneticsAnalyzer.FilterNonConversion` | Bismark `filter_non_conversion` (threshold, `--consecutive`, `--percentage_cutoff` / `--minimum_count`) on XM:Z strings, single- or paired-end. | `filter_non_converted_reads.md` |
| `bismark_bedgraph` | `EpigeneticsAnalyzer.ConvertBismarkToBedGraph` | Bismark `bismark2bedGraph` (`--cutoff`, `--CX`, zero-based coverage) from methylation-extractor context files. | `bismark_bedgraph.md` |
| `bismark_cytosine_report` | `EpigeneticsAnalyzer.GenerateCytosineReport` | Bismark `coverage2cytosine` (`--CX`, `--zero_based`, `--ff`, `--nome-seq`, `--gc`, `--merge_CpG`, `--discordance`, `--drach`, context summary). | `bismark_cytosine_report.md` |
| `bismark_methylation_calls` | `EpigeneticsAnalyzer.BismarkMethylationCalls` | Bismark `methylation_call`: the `XM:Z` string (Z/z, X/x, H/h, `.`) of unaligned reads / pairs (aligned like the Bismark aligner) or of already placed reads; feeds `filter_non_converted_reads`. | `bismark_methylation_calls.md` |
| `bismark_methylation_extractor_files` | `EpigeneticsAnalyzer.ToBismarkCallFiles` | Bismark methylation extractor context files (CpG / CHG / CHH, aggregated per-cytosine calls) from methylation sites; `callFiles` input of `bismark_bedgraph`. | `bismark_methylation_extractor_files.md` |
| `format_bismark_sam` | `EpigeneticsAnalyzer.FormatBismarkSam` | Bismark SAM output of aligned reads / pairs: FLAG, NM, MD, XM, XR, XG, XA/XB, RG, YS tags and the header (bismark --bowtie2 --sam). | `format_bismark_sam.md` |
| `bismark_alignment_report` | `EpigeneticsAnalyzer.FormatBismarkAlignmentReport` | Bismark alignment report text (_SE_report.txt / _PE_report.txt): counts, mapping efficiency, per-strand counts, cytosine methylation report. | `bismark_alignment_report.md` |
| `bismark_nucleotide_coverage` | `EpigeneticsAnalyzer.NucleotideCoverage` | Bismark bam2nuc: mono- and di-nucleotide coverage of the aligned reads against the genome, nucleotide_stats.txt and genomic_nucleotide_frequencies.txt. | `bismark_nucleotide_coverage.md` |
| `convert_bismark_genome` | `EpigeneticsAnalyzer.ConvertGenomeFiles` | Bismark bismark_genome_preparation step II: the C->T and G->A converted genome FASTA files (multi-FASTA or --single_fasta, --slam). | `convert_bismark_genome.md` |
| `bismark_summary_report` | `EpigeneticsAnalyzer.FormatBismarkSummaryReport` | Bismark bismark2summary: the tab-delimited summary table of the alignment, deduplication and splitting reports of several samples. | `bismark_summary_report.md` |
| `add_md_tags` | `EpigeneticsAnalyzer.AddMdTags` | `samtools calmd`: MD:Z tag of every mapped SAM record from the reference. | `add_md_tags.md` |
| `call_variants_in_peaks` | `EpigeneticsAnalyzer.CallVariantsInPeaks` | MACS3 `callvar --fermi auto|on|off`: SNVs and small indels inside peaks from treatment / control SAM (MD tags or references), VCF text. | `call_variants_in_peaks.md` |
| `call_hmmratac` | `EpigeneticsAnalyzer.CallHmmRatac` | MACS3 `hmmratac` (HMMRATAC): fragment-length EM, 3-state Gaussian/Poisson HMM (hmmlearn parity), accessible regions + narrowPeak, model JSON, cutoff analysis; BEDPE and FRAG input. | `call_hmmratac.md` |
| `binarize_chromatin_reads` | `EpigeneticsAnalyzer.BinarizeReads` | ChromHMM BinarizeBed / BinarizeBam on inline BED / SAM text. Byte-equal to ChromHMM.jar v1.28. | `binarize_chromatin_reads.md` |
| `merge_chromatin_binary` | `EpigeneticsAnalyzer.MergeBinary` | ChromHMM MergeBinary. Byte-equal to ChromHMM.jar v1.28. | `merge_chromatin_binary.md` |
| `convert_gene_table` | `EpigeneticsAnalyzer.ConvertGeneTable` | ChromHMM ConvertGeneTable. Byte-equal to ChromHMM.jar v1.28. | `convert_gene_table.md` |
| `prune_chromatin_states` | `EpigeneticsAnalyzer.StatePruning` | ChromHMM StatePruning. Byte-equal to ChromHMM.jar v1.28. | `prune_chromatin_states.md` |
| `eval_chromatin_subset` | `EpigeneticsAnalyzer.EvalSubset` | ChromHMM EvalSubset. Byte-equal to ChromHMM.jar v1.28. | `eval_chromatin_subset.md` |

## Chromatin state / accessibility

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `predict_chromatin_state` | `EpigeneticsAnalyzer.PredictChromatinState` | ChromHMM-style (Ernst & Kellis 2012) over six marks binarised at 0.5, priority: BivalentPromoter → BivalentEnhancer → ActivePromoter → Active/WeakEnhancer → Transcribed → Repressed → Heterochromatin → LowSignal. Signals **0..1** or throws. | `predict_chromatin_state.md` |
| `learn_chromatin_model` | `EpigeneticsAnalyzer.LearnChromHmmModel` | ChromHMM LearnModel (Baum-Welch) on binarized mark matrices; jar defaults. | `learn_chromatin_model.md` |
| `load_chromatin_binary_files` | `EpigeneticsAnalyzer.LoadChromHmmBinaryData` | Directory-walk of ChromHMM LearnModel input (`_binary` files, hidden skipped, `.gz` aware); gives the sequences for `learn_chromatin_model`. | `load_chromatin_binary_files.md` |
| `reorder_chromatin_model` | `EpigeneticsAnalyzer.ChromHmmModel.ReorderStates` | ChromHMM Reorder. | `reorder_chromatin_model.md` |
| `compare_chromatin_models` | `EpigeneticsAnalyzer.CompareModels` | ChromHMM CompareModels (best emission correlation per state). | `compare_chromatin_models.md` |
| `chromatin_overlap_enrichment` | `EpigeneticsAnalyzer.OverlapEnrichment` | ChromHMM OverlapEnrichment of a segmentation for annotations. | `chromatin_overlap_enrichment.md` |
| `chromatin_neighborhood_enrichment` | `EpigeneticsAnalyzer.NeighborhoodEnrichment` | ChromHMM NeighborhoodEnrichment around anchors. | `chromatin_neighborhood_enrichment.md` |
| `chromatin_browser_bed` | `EpigeneticsAnalyzer.ToBrowserDenseBed` | ChromHMM MakeBrowserFiles dense/expanded BED; Roadmap palettes. | `chromatin_browser_bed.md` |
| `annotate_histone_modifications` | `EpigeneticsAnalyzer.AnnotateHistoneModifications` | Per-interval `{start,end,mark,signal}` → canonical Roadmap state for one mark (H3K4me3→ActivePromoter, H3K4me1→WeakEnhancer, H3K27ac→ActiveEnhancer, H3K36me3→Transcribed, H3K27me3→Repressed, H3K9me3→Heterochromatin, H3K9ac→ActivePromoter); below 0.5 → LowSignal. | `annotate_histone_modifications.md` |
| `find_accessible_regions` | `EpigeneticsAnalyzer.FindAccessibleRegions` | Merge position-sorted signal ≥ `threshold`, split at gaps > `maxGap`, keep spans ≥ `minWidth`; `accessibilityScore`=max signal, `peakType` Strong(>0.8)/Moderate(>0.5)/Weak; `nearbyGenes` empty here. Defaults 0.5 / 100 / 50. | `find_accessible_regions.md` |

## Envelope

- **No guarded unit.** No `EpigeneticsAnalyzer.*` entry in
  [`docs/Validation/LIMITATIONS.md`](../../../../docs/Validation/LIMITATIONS.md) (verified 2026-07) —
  nothing throws a `MinimumMode` guard, so there is no STOP rule. Results are model/heuristic output
  under the stated thresholds; keep the alpha / not-for-clinical caveat (see [`../SKILL.md`](../SKILL.md)).

## Not a tool here (route elsewhere)

- **Chromosome-scale heterochromatin blocks / G-bands** → `find_heterochromatin_regions` (chromosome
  server) via [`bio-chromosome`](../../bio-chromosome/SKILL.md).
- **Nucleosome positioning / standalone enhancer caller:** **no tool** — enhancer *states* come out of
  `predict_chromatin_state`; do not fabricate one.
- **ORFs/genes/promoters, variants, motifs, repeats, k-mers, splicing, miRNA, RNA-seq** →
  [`bio-annotation`](../../bio-annotation/SKILL.md).
