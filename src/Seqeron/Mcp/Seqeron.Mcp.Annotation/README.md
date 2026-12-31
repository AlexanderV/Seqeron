# Seqeron.Mcp.Annotation

MCP server — **Gene/ORF/promoter annotation, variant calling & effect, epigenetics, miRNA, splicing, SVs, transcriptomics.**

Exposes **231 tools** — the same validated `Seqeron.Genomics` algorithms as the C# API, callable over
MCP. Every tool carries an explicit JSON input/output schema and a Schema+Binding test, with a
per-tool doc under [`docs/mcp/tools/annotation/`](../../../../docs/mcp/tools/annotation). Rollout status:
[`docs/mcp/MCP_STATUS.md`](../../../../docs/mcp/MCP_STATUS.md).

## Run

```bash
dotnet run --project Seqeron.Mcp.Annotation
```

Register it in any MCP client as a stdio server (`command: dotnet`, `args: ["run","--project","Seqeron.Mcp.Annotation"]`). New to MCP? The [hub guide](../../../../docs/mcp/README.md) lists all 11 servers and how to wire them up.

## Tools (216)

| Tool | Description |
|------|-------------|
| `add_md_tags` | samtools calmd: MD:Z tags computed from the reference for every mapped SAM record (mismatches, deletions, N, replaces an existing tag). |
| `aimer_bin_extension` | AIMER bin_extension (Luo et al. 2024, Methods 2.4): valid bins (\|m1-m2\| > validDiffScore, minor fraction > validMinorFraction) are chained while the distance to the previous valid bin is <= maxGap; |
| `aimer_get_amr` | AIMER get_amr: logistic probability that an extended region is an imprinting-like AMR from its diff score, length, largest CpG count and minor fraction, with optional gene (TSS +/- tssWindow), known imprinted DMR and tissue-specific gene an |
| `aimer_get_bin` | AIMER get_bin for one genomic bin (Luo et al. 2024): split the reads of the bin into a hyper- and a hypo-methylated group with the paper's EM on the per-read CpG methylation counts (E-step Q = a_j p(x\|j)/p(x), M-step m_j = sum Q M / sum Q l, a1 = mean Q; |
| `align_bisulfite_read_pairs` | Bismark-style paired-end alignment of bisulfite read pairs. |
| `align_bisulfite_reads` | Bismark-style alignment of single-end bisulfite reads. |
| `align_mirna_to_target` | Align a miRNA against a target sequence and compute duplex statistics (matches, mismatches, G-U wobbles, gaps, free energy). |
| `analyze_hairpindex` | HairpIndex hairpin annotation (Roden et al. 2017; literal port of the authors' MATLAB code): apical pair, stem arms, stem base (basal junction), apical UGUG/UGU, basal UG and CNNC of every hairpin of a folded RNA (supplied dotBracket or canonical MFE fold). |
| `analyze_target_context` | Compute AU content and positional context score around a miRNA target site within an mRNA. |
| `annotate_dmrs` | Replace the annotation of every DMR (e.g. from find_dmrs) that overlaps a feature with the id of the first overlapping feature; features are half-open [start, end), DMRs inclusive [start, end]. Other regions are returned unchanged. |
| `annotate_histone_modifications` | Annotate intervals with predicted chromatin state from a histone mark and signal level. |
| `annotate_regulatory_elements` | Find regulatory regions overlapping a variant. |
| `annotate_repeats_with_library` | Annotate interspersed repeats against a user-supplied Dfam / RepeatMasker consensus library file (both strands, Smith-Waterman-Gotoh). |
| `annotate_svs` | Annotate structural variants with overlapping genes and exons, Ensembl VEP consequence terms and IMPACT (HIGH / MODIFIER); pathogenicity is not assessed. |
| `annotate_variant_on_transcripts` | VEP-like annotation: predict consequence terms, impact and codon/AA change for one variant against transcripts (SIFT/PolyPhen are not computed). |
| `annotate_variants` | Call and annotate all variants between reference and query (effect + Ti/Tv classification). |
| `assemble_breakpoint_sequence` | Assemble the junction sequence from split-read clipped sequences (overlap-layout-consensus; null without sequences). |
| `assess_hairpin_by_mfe` | Assess one candidate as a pre-miRNA hairpin from its real MFE fold: single hairpin, >= 16 bp, 3-25 nt loop, MFEI >= 0.85. |
| `assign_targetscan_utr_bin` | TargetScan 7.0 3'UTR conservation bin 1-10 from a multi-species alignment (targetscan_70_BL_bins.pl). |
| `bedgraph_operate` | macs3 bdgopt: modify the score column of a bedGraph track with multiply, add, max (larger of value and parameter), min, or p2q (-log10 p-values to -log10 Benjamini-Hochberg q-values over the length-weighted scores; |
| `binarize_chromatin_reads` | ChromHMM BinarizeBed / BinarizeBam (v1.28): bins aligned reads (BED, or SAM text with format "sam") and calls a mark present when the bin read count reaches the Poisson threshold (lambda = mean count, or the control-scaled local mean), byte |
| `binarize_read_counts` | Binarize per-bin read counts of one mark with ChromHMM's Poisson background (BinarizeSignal/BinarizeBed): present when the count reaches the largest t with P(X >= t) >= poissonThreshold, X ~ Poisson(mean count, or the control-scaled mean). Output 0/1, 2 for missing bins (count -1). |
| `bismark_alignment_report` | Bismark alignment report text (_SE_report.txt / _PE_report.txt): counts, mapping efficiency, per-strand counts, cytosine methylation report. |
| `bismark_bedgraph` | Bismark bismark2bedGraph: methylation-extractor context files to bedGraph and coverage (cutoff, --CX, the script's chromosome order). |
| `bismark_cytosine_report` | Bismark coverage2cytosine: genome-wide cytosine report with --CX, --zero_based, --ff, --nome-seq, --gc, --merge_CpG / --discordance, --drach and the context summary. |
| `bismark_methylation_calls` | Bismark XM:Z methylation call strings (Z/z, X/x, H/h) of unaligned reads / pairs (aligned like the Bismark aligner) or of already placed reads. |
| `bismark_methylation_extractor_files` | Bismark methylation extractor context files: aggregated per-cytosine calls from methylation sites (input of bismark_bedgraph) or, with perRead, the script's raw per-read files (strand-specific, --comprehensive, --merge_non_CpG, --gzip), splitting report and M-bias table. |
| `bismark_nucleotide_coverage` | Bismark bam2nuc: mono- and di-nucleotide coverage of the aligned reads against the genome, nucleotide_stats.txt and genomic_nucleotide_frequencies.txt. |
| `bismark_summary_report` | Bismark bismark2summary: the tab-delimited summary table of the alignment, deduplication and splitting reports of several samples. |
| `bisulfite_mbias` | M-bias table of aligned bisulfite reads (Bismark methylation extractor M-bias.txt; |
| `bmiq_calibrate` | Beta-mixture quantile calibration of one methylation profile to a gold-standard profile of the same probes (Horvath's BMIQcalibration, NORMALIZATION.R, default arguments). Returns the calibrated β-values and the two fitted three-state beta mixtures. For Horvath's 21368-probe gold standard use epigenetic_age with normalizeBmiq. |
| `build_coexpression_network` | Build a gene co-expression network by emitting all gene pairs whose Pearson correlation magnitude meets or exceeds the threshold. |
| `calculate_conservation` | Compute phyloP, phastCons and GERP scores from aligned multi-species columns under an HKY85 neutral model (`neutralTree` required). |
| `calculate_event_psi` | PSI and expression of splicing events in every sample. |
| `calculate_mfe_index` | Minimal folding free energy index of Zhang et al. (2006): MFEI = AMFE/(G+C)%, AMFE = 100*\|MFE\|/length. |
| `calculate_randfold_pvalue` | randfold randomisation test (Bonnet, Wuyts, Rouze & Van de Peer 2004, Bioinformatics 20:2911; dinucleotide mode randfold -d): the input is MFE-folded (canonical Turner 2004 engine), `iterations` Altschul-Erickson dinucleotide shuffles are folded, and P = (1 + #{shuffle dG <= input dG}) / (iterations + 1) (\|diff\| <= 1e-7 counts |
| `calculate_size_factors` | Size factor of every sample: median of ratios, or `poscounts` for sparse data. |
| `calculate_tmm_factors` | TMM normalisation factor of every sample. |
| `calculate_tpm` | Compute Transcripts-Per-Million (TPM) and FPKM expression values from per-gene raw counts and gene lengths. |
| `call_hmmratac` | ATAC-seq accessible regions with HMMRATAC (MACS3 hmmratac). |
| `call_peaks` | Call ATAC-/ChIP-seq narrow peaks from aligned reads (MACS3 callpeak). |
| `call_structural_variants` | Germline SV calls of one sample with genotypes (DELLY short reads). |
| `call_variants` | Detect SNPs and indels between two DNA sequences using global alignment. |
| `call_variants_from_alignment` | Detect variants from already-aligned reference and query strings (gaps as '-'). |
| `call_variants_in_peaks` | MACS3 callvar (--fermi auto|on|off): SNVs and small indels inside peak regions from treatment / control SAM alignments (MD tags or reference sequences), with the VCF text macs3 writes. |
| `can_pair` | Test whether two RNA bases can pair (Watson-Crick A-U, G-C, or G-U wobble). |
| `chromatin_browser_bed` | UCSC browser BED from a segmentation (ChromHMM `MakeBrowserFiles`). |
| `chromatin_neighborhood_enrichment` | Fold enrichment of chromatin states around anchor positions (ChromHMM `NeighborhoodEnrichment`). |
| `chromatin_overlap_enrichment` | Fold enrichment of chromatin states for external annotations (ChromHMM `OverlapEnrichment`). |
| `classify_mutation` | Classify a SNP as transition, transversion, or other. |
| `classify_pre_mirna` | Classify a candidate hairpin as natural pre-miRNA vs dinucleotide-shuffled background with the bundled IN-REPO ridge-logistic model over MFE / AMFE / MFEI / GC / paired-fraction features (Bonnet 2004 shuffle convention, Zhang 2006 MFEI). |
| `classify_pre_mirna_micropred` | Published microPred SVM pre-miRNA classifier (Batuwita & Palade 2009, Bioinformatics 25:989-995; authors' trained libsvm RBF model and range file, reproduced unchanged, see docs/THIRD_PARTY_DATA.md) over 21 features (MFE indices, dQ, tree-graph dF, dS, ensemble and shuffle z-features, pair-type fractions); canonical MFE fold (Turner 2004) or supplied structure; decision value > 0 = pre-miRNA candidate. Statistical zD (seed), <= 250 nt. |
| `classify_pre_mirna_mipred` | Published MiPred random-forest pre-miRNA classifier (Jiang et al. |
| `classify_pre_mirna_triplet_svm` | Published Triplet-SVM pre-miRNA classifier (Xue, Li, He, Liu, Li & Zhang 2005, BMC Bioinformatics 6:310) with the authors' own trained libsvm RBF model: retrieves the stem-loops with >= minBasePairs paired bases per arm (2_get_stemloop.pl), codes each single stem-loop as 32 triplet-element frequencies and returns the libsvm deci |
| `classify_repeat` | Classify a repeat against a repeat-element library on both strands (RepeatMasker convention): exact containment (longest element) or, with `minScore` + match/mismatch/gapOpen/gapExtend, Smith-Waterman-Gotoh local-alignment score; fallback `Simple_repeat` / `Unknown`. |
| `classify_variant` | Classify a (ref, alt) allele pair as SNV / Insertion / Deletion / MNV / Indel / Complex. |
| `cluster_discordant_pairs` | Cluster discordant read pairs into structural-variant (SV) candidates. |
| `cluster_genes_by_expression` | Cluster genes by similarity of their expression profiles using a k-means-like procedure on Pearson correlation. |
| `cluster_split_reads` | Cluster split reads into breakpoint candidates. |
| `coding_potential` | Score the coding potential of a DNA sequence using the CPAT hexamer log-likelihood (Wang et al. 2013); -1 when no hexamer is scorable. |
| `codon_usage` | Count in-frame codons of a coding DNA or RNA sequence (U read as T; triplets with other symbols skipped without shifting the frame). |
| `combine_bedgraph_replicates` | Combine replicate bedGraph tracks (MACS3 cmbreps). |
| `compare_bedgraphs` | Compare two bedGraph tracks (MACS3 bdgcmp). |
| `compare_chromatin_models` | Best emission correlation between the states of models (ChromHMM `CompareModels`). |
| `compare_seed_regions` | Compare seed regions of two miRNAs and report Hamming-style match counts and seed-family identity. |
| `compute_branch_length_score` | Friedman 2009 branch-length score (Bls) of a site on a Newick or bundled TargetScan bin tree. |
| `compute_mipred_features` | The 34 MiPred features V1..V34 from a sequence, its dot-bracket structure, the MFE and a p-value. |
| `compute_ta_3utr` | TargetScan context++ feature TA_3UTR (Garcia et al. 2011; Agarwal et al. 2015): TA = log10(N), N = total number of non-overlapping canonical 8mer + 7mer-m8 + 7mer-A1 sites of the miRNA seed (nt 2-8) across the supplied 3'UTRs (bare 6mers and offset 6mers are not counted; scan is left-to-right greedy). |
| `compute_triplet_features` | The 32 Triplet-SVM triplet-element features of a single stem-loop (Xue et al. |
| `convert_bismark_genome` | Bismark bismark_genome_preparation step II: the C->T and G->A converted genome FASTA files (multi-FASTA or --single_fasta, --slam). |
| `convert_gene_table` | ChromHMM ConvertGeneTable (v1.28): converts a UCSC RefSeq-style gene table (or bigGenePred) to TSS, TES, Gene, Exon and promoter-window BED files and TSS/TES anchor files, under the names ChromHMM uses (prefix + TSS/TES/Gene/Exon/TSS<w>kb + . |
| `count_model_likelihood_ratio_test` | Likelihood-ratio test of a count model against a reduced design. |
| `count_model_shrink_fold_changes` | Shrink the log2 fold changes of a count model for ranking and plots. |
| `count_model_wald_test` | Differential expression from raw counts with any design (Wald test). |
| `count_targetscan_orf_8mer_sites` | ORF8m: 8mer sites of a seed region in an ORF as counted by targetscan_count_8mers.pl. |
| `cpat_coding_probability` | CPAT (Wang et al. 2013): ORF candidates scored by transcript length, ORF length, Fickett TESTCODE and hexamer score; logistic coding probability. |
| `cpat_train` | Train a CPAT model (Wang et al. 2013) from supplied sequences: hexamer tables (make_hexamer_tab text), logistic coefficients (R glm binomial IRLS), TG-ROC cutoff, deviance, sensitivity / specificity. |
| `cpg_observed_expected` | Compute CpG observed/expected ratio CpG·N/(C·G) (Gardiner-Garden & Frommer; N = full length incl. N/gaps). Not the dinucleotide ρ_CG. |
| `create_mirna` | Build a MiRna record (T→U normalized) with seed metadata. |
| `deduplicate_bisulfite_alignments` | Bismark deduplicate_bismark: remove duplicate single- or paired-end bisulfite alignments (strand + start / end key, optional --barcode). |
| `detect_alternative_splicing` | Detect candidate alternative splicing events (SUPPA/rMATS: SE, A5SS, A3SS, MXE) relative to the predicted gene structure. |
| `detect_differential_splicing` | Select splicing events whose PSI differs between two conditions by at least the delta-PSI threshold (no significance test). |
| `detect_isoform_switching` | Detect genes whose isoform usage fractions shift between two conditions (one isoform rises, another falls). |
| `detect_svs` | Call structural variants from all read pairs of one or several libraries (BreakDancerMax; per-library copy number, allele frequency). |
| `differential_expression` | Run a simple two-group differential-expression analysis using log2 fold change, Welch-style t-test p-values, and Benjamini–Hochberg FDR c… |
| `differential_peaks` | macs3 bdgdiff: differential regions between two conditions from the treatment pileup and control lambda bedGraphs of callpeak -B (not --SPMR). |
| `dinucleotide_shuffle` | Seeded dinucleotide-preserving shuffles (Altschul-Erickson 1985; |
| `dnam_telomere_length` | DNA-methylation estimator of leukocyte telomere length, DNAmTL (Lu et al. 2019, Aging 11:5895): 7.924780053 + sum coef * beta over 140 CpGs, in kilobases (no transform). Missing (absent or NaN) CpGs are imputed by default with the Sesame blood medians as biolearn (referenceSet 'sesame_epic' for EPIC-array data, or referenceMeans). |
| `dunedin_pace` | DunedinPACE pace of aging (Belsky et al. 2022) of a cohort as the official PACEProjector: requires the proportion of the 173 model and 20,000 gold-standard probes, adds absent gold-standard probes with their gold mean, removes samples with too many missing probes, imputes probes missing in a few samples with the cohort mean and in many with the Dunedin model mean, quantile-normalises every sample to the gold-standard means and returns -1.9498585554021499 + sum weight * beta. EPICv2 replicate suffixes (TC / BC) are averaged and the proportion lowered to 0.7. The score depends on the cohort: pass whole cohorts. Null = NA. |
| `enrichment_score` | Compute a GSEA-like running-sum enrichment score for a gene set against a ranked gene list. |
| `epigenetic_age` | Estimate DNA-methylation age from β-values at clock CpGs. model 'custom' (default): caller table, anti.trafo(intercept + Σ coef·β) (Horvath inverse calibration), missing CpGs skipped; 'custom_linear': the same without the transform (PhenoAge style). Embedded published clocks: 'horvath2013' (353 CpG multi-tissue), 'skin_blood' (Horvath 2018, 391 CpG), 'phenoage' (Levine 2018 DNAm PhenoAge, 513 CpG); for them missing (absent or NaN) CpGs are imputed by default (Horvath 2013: its gold standard; the other two: Sesame 450K medians as in biolearn). |
| `epigenetic_age_cohort` | Horvath (2013) DNAm age of several samples as the multi-sample path of StepwiseAnalysis.R: cohort impute.knn, optional BMIQ calibration, 353-CpG clock. |
| `eval_chromatin_subset` | ChromHMM EvalSubset (v1.28). |
| `fickett_scan` | Sliding-window Fickett (1982) TESTCODE with coding calls, as EMBOSS tcode. |
| `fickett_score` | Fickett (1982) TESTCODE coding statistic of a whole DNA sequence (published or CPAT table set). |
| `filter_duplicate_reads` | Remove duplicate reads (MACS3 filterdup). |
| `filter_methylation_by_coverage` | methylKit filterByCoverage for one sample: keep sites with coverage >= loCount and < hiCount; loPerc / hiPerc (R quantile type 7) override the counts. |
| `filter_non_converted_reads` | Bismark filter_non_conversion: flag incompletely converted reads from XM:Z strings (threshold, --consecutive, --percentage_cutoff). |
| `filter_svs` | Filter structural variants by quality, supporting-read count, and length bounds. |
| `find_acceptor_branch_point` | Find the best branch point (human yUnAy, Gao et al. 2008; 18-40 nt window) upstream of a given acceptor AG, with the polypyrimidine-tract pyrimidine fraction. |
| `find_acceptor_sites` | Find 3' (acceptor) splice sites: Shapiro & Senapathy 1987 score (default) or MaxEntScan score3; optional U12 acceptors (UUCCUUAAC branch site). |
| `find_accessible_regions` | Identify accessible chromatin regions (ATAC-seq-like peaks) from per-position accessibility signal. |
| `find_alternative_splicing_events` | Find local alternative-splicing events of annotated isoforms. |
| `find_branch_points` | Find branch-point candidates: human yUnAy (Gao et al. 2008) or yeast UACUAAC. |
| `find_centered_sites` | Find centered miRNA target sites (Shin et al. 2010, Mol Cell 38:789): sites without perfect seed pairing (miRNA nt 2-7 not all Watson-Crick) that pair the miRNA centre with >= 11 contiguous Watson-Crick pairs (nt 4-14, 5-15 or 4-15; G:U wobble does not count). |
| `find_conserved_elements` | Identify conserved genomic elements from per-position conservation scores (runs above threshold). |
| `find_cpg_islands` | Identify CpG islands with the Takai & Jones (2002) search algorithm and Gardiner-Garden & Frommer criteria (length, GC content, CpG O/E); strict preset: minLength 500, minGc 0.55, minCpGRatio 0.65. |
| `find_cpg_sites` | Return all CpG dinucleotide start positions in a sequence. |
| `find_deletions` | Detect only deletions between two DNA sequences. |
| `find_discordant_pairs` | Identify discordant read pairs (interchromosomal, abnormal insert size, or abnormal orientation). |
| `find_dmrs` | Identify differentially methylated regions (DMRs) between two single-sample methylation profiles with the methylKit pipeline: non-overlapping tiling windows, pooled-count methylation difference, two-sided Fisher's exact test and q-values (SLIM or BH), then q-value and difference cutoffs. |
| `find_dominant_isoforms` | For each gene, identify the most-expressed transcript isoform and report its share of the total per-gene expression. |
| `find_donor_sites` | Find 5' (donor) splice sites: Shapiro & Senapathy 1987 score (default) or MaxEntScan score5; optional GC and U12 /RTATCCTY donors. |
| `find_indels` | Detect insertions and deletions (indels) between two DNA sequences. |
| `find_insertions` | Detect only insertions between two DNA sequences. |
| `find_methylation_sites` | Find candidate cytosine methylation sites and classify context (CpG/CHG/CHH). |
| `find_microhomology` | Find the longest shared microhomology between the 3' end of a left flank and the 5' end of a right flank (up to maxLength nt). |
| `find_mirna_target_sites` | Find miRNA target sites in an mRNA (8mer / 7mer-m8 / 7mer-A1 / 6mer / offset-6mer per Bartel 2009 and TargetScan). |
| `find_orfs` | Find all open reading frames (ORFs) in a DNA sequence across forward and reverse strands (delegates to `Translator`; stop-to-stop or start-to-stop; optional `translationTable` / `startCodons`). |
| `find_pre_mirna_hairpins` | Identify pre-miRNA hairpin candidates with stem/loop layout and Turner 2004 nearest-neighbor free energy. |
| `find_pre_mirna_hairpins_by_mfe` | Window scan that returns the accepted pre-miRNA hairpins together with their MFE-derived features (dot-bracket, bp, loop, dG, AMFE, MFEI). |
| `find_promoter_motifs` | Find paired σ70 -35 (TTGACA) / -10 (TATAAT) boxes, <= 2 mismatches each, 15-21 bp spacer (Harley & Reynolds 1987); score = 1 - mismatches/6. |
| `find_repetitive_elements` | Find exact tandem repeats (maximal runs, primitive ACGT unit 1-60 bp) and maximal exact inverted repeats (EMBOSS palindrome model, arm >= 1) via RepeatFinder. |
| `find_retained_intron_candidates` | Predicted introns that keep the reading frame open (length multiple of 3, no in-frame stop; Jacob & Smith 2017); optional Braunschweig 2014 filters. |
| `find_ribosome_binding_sites` | Locate Shine–Dalgarno (ribosome binding site) motifs upstream of ORFs; score = motif length / 6 (default) or Prodigal log-odds trained on the input genome (`scoreMode`); `strand=both` also scans reverse-strand genes and reports each hit's strand. |
| `find_similar_mirnas` | Find miRNAs in a database whose seed region is within `maxMismatches` Hamming distance of a query miRNA. |
| `find_skipped_exon_events` | Compute Percent Spliced In (PSI) of skipped-exon events from read counts, optionally length-normalized (rMATS). |
| `find_snps` | Detect only SNPs between two DNA sequences using global alignment. |
| `find_snps_direct` | Detect SNPs by direct positional comparison without alignment. |
| `find_split_read_breakpoints` | Two-sided SV breakpoints from split alignments (DELLY split-read method; consensus assembly with reference sequences). |
| `find_split_reads` | Find split reads from soft-clipped CIGAR alignments. |
| `find_targetscan_site_groups` | Port of targetscan_70.pl: finds 8mer / 7mer-m8 / 7mer-A1 / 6mer seed-match sites of a miRNA family in every species of a multi-species 3'UTR alignment (alignedUtrs: species identifier → aligned UTR with '-' gaps; lower-case letters flag ORF overlap; the first 14 nt of each UTR are masked as TargetScan does) and groups sites that |
| `find_three_prime_compensatory_sites` | Find 3'-compensatory miRNA target sites (Friedman et al. 2009 Table 1): a 7mer/8mer with exactly one G:U wobble or mismatch opposite miRNA nt 2-7 and 3'-pairing score >= 6.0 / 7.0; optional conservation filter (branch length >= minBranchLength, default 1.0 = Friedman's tree, other trees differ in scale) from alignedUtrs + newick / targetScanBin. |
| `fisher_exact_test` | Fisher's exact test of a 2x2 count table [[a, b], [c, d]] (e.g. methylated/unmethylated reads of two samples): the hypergeometric probability of the observed table and the two-sided p-value (as R fisher.test). |
| `fold_mirna_duplex` | Minimum-free-energy miRNA·target duplex (RNAduplex / duplexfold model): one contiguous duplex with internal loops and bulges up to maxLoopSize per side, scored with Turner 2004 nearest-neighbor parameters (kcal/mol, 37 °C). |
| `format_bismark_sam` | Bismark SAM output of aligned reads / pairs: FLAG, NM, MD, XM, XR, XG, XA/XB, RG, YS tags and the header (bismark --bowtie2 --sam). |
| `format_vcf_info` | Format a variant annotation as a VCF INFO field string (GENE/TRANSCRIPT/CONSEQUENCE/IMPACT/HGVSp/HGVSc/SIFT/POLYPHEN). |
| `gene_set_enrichment_analysis` | Pre-ranked gene set enrichment analysis (GSEA) of many gene sets. |
| `generate_seed_variants` | Enumerate single-nucleotide variants of a seed sequence (the original plus all single-position substitutions over A/C/G/U). |
| `genotype_sv` | Genotype a structural variant (0/0, 0/1, 1/1, ./.) from reference and alternate supporting-read counts. |
| `get_methylation_context` | Methylation context (CpG, CHG or CHH; Bismark rules) of the cytosine at a 0-based position, on the supplied strand or (reverseStrand) on the opposite strand, where index is the position of the G. null when it is not a cytosine or the context is incomplete or contains non-ACGT letters. |
| `get_targetscan_parameters` | Bundled TargetScan 7.0 PCT family / PCT sigmoid row / TA / SPS lookup keyed by 7-nt seed region. |
| `grimage` | DNAmGrimAge (Lu 2019, version 'v1') or GrimAge2 (Lu 2022, 'v2', default) of one sample: DNAm surrogates of plasma proteins and pack-years (+ log CRP and log HbA1c in v2) from the CpG beta-values and the chronological age, then the Cox score COX = sum weight * (surrogates, age, female) calibrated to years, (COX - m_cox) / sd_cox * sd_age + m_age. Missing CpGs are imputed by default with the Sesame blood medians as biolearn. Clock Foundation / UCLA licence terms apply to commercial use. |
| `grimage_acceleration` | AgeAccelGrim of a cohort: the residuals of DNAmGrimAge regressed on chronological age (ordinary least squares with intercept, as biolearn's GrimageModel). |
| `group_by_seed_family` | Group miRNAs by identical seed sequence (seed family). |
| `horvath_anti_transform` | Horvath 2013 inverse calibration anti.trafo (adult.age = 20): maps a clock's linear predictor to years, (1+20)·exp(x) − 1 for x < 0, else (1+20)·x + 20. |
| `hybrid_impute_clock_matrix` | Cohort imputation of clock CpGs as biolearn's hybrid_impute: a CpG measured (present, not NaN) in at least threshold of the samples takes the cohort mean where missing; every other clock CpG takes the reference mean in all samples (default: Sesame 450K medians). Returns one complete map per sample over the clock's CpGs; feed it to epigenetic_age. |
| `identify_cnvs` | Convert non-baseline copy-number segments into deletion / duplication structural variants; optional ploidy / sample sex baseline. |
| `impact_level` | Map a ConsequenceType to an ImpactLevel (High/Moderate/Low/Modifier). |
| `impute_knn` | k-nearest-neighbour imputation of a rows × columns matrix as Bioconductor impute::impute.knn (impute 1.76.0; Troyanskaya 2001). In Horvath's pipeline rows are CpGs and columns samples. Missing = null. |
| `is_conserved_by_branch_length` | TargetScan 'Conserved' call: Bls ≥ the site-type threshold (human or mouse tree). |
| `is_within_coding_region` | Whether a position lies in an open reading frame opened by an upstream AUG with no in-frame stop before it. |
| `is_wobble_pair` | Test whether two bases form a G-U wobble pair. |
| `learn_chromatin_model` | Learn a ChromHMM chromatin-state model from binarized marks (ChromHMM v1.28 `LearnModel`, Ernst & Kellis 2012). |
| `load_chromatin_binary_files` | Load the binarized files of a ChromHMM LearnModel input directory (ChromHMM v1.28 file selection and checks, gzip aware); returns the sequences for `learn_chromatin_model`. |
| `log2_transform` | Apply log2(x + pseudocount) to each value (used to stabilize variance of count-like expression data). |
| `longest_orfs_per_frame` | Return the longest ORF in each of the (up to) six reading frames (optional `translationTable` / `startCodons`). |
| `maxent_score` | MaxEntScan (Yeo & Burge 2004) splice-site score in bits: Donor = score5 on the 9-nt window, Acceptor = score3 on the 23-nt window. |
| `merge_chromatin_binary` | ChromHMM MergeBinary (v1.28): column-wise merge of binarized (or signal) files of different mark subsets held in several sub-directories; |
| `merge_methylation_strands` | Pool the read counts of the two strands of every CpG (optionally CHG) site into one unit at the top-strand C (Schultz 2012; Bismark coverage2cytosine --merge_CpG; methylKit destrand). With maxStrandDiscordance, discordant pairs are not merged but returned separately. |
| `merge_overlapping_svs` | Merge structural variants of the same type whose reciprocal overlap fraction exceeds a threshold. |
| `methylation_from_bisulfite` | Compute per-cytosine methylation levels from bisulfite sequencing reads aligned to a reference (Bismark methylation_call): top-strand read C = methylated / T = unmethylated, bottom-strand read (reverseStrand) G = methylated / A = unmethylated. Contexts default to CpG; CHG/CHH optional. Optionally merge the two strands of each symmetric CpG (Bismark coverage2cytosine --merge_CpG). |
| `methylation_from_bisulfite_read_pairs` | The Bismark chain for paired-end reads: align_bisulfite_read_pairs, then the methylation extractor in paired mode on the uniquely aligned pairs (per-cytosine calls per chromosome; |
| `methylation_from_bisulfite_reads` | The Bismark chain for single-end reads: align_bisulfite_reads, then methylation_call + methylation extractor on the uniquely aligned reads (per-cytosine methylated / unmethylated calls on both strands, per chromosome, with optional M-bias e |
| `methylation_profile` | Aggregate methylation sites into a global/CpG/CHG/CHH profile of weighted methylation levels (Schultz 2012: Σ methylated reads / Σ reads) with per-position methylation. With nonConversionRate (given, or estimated from unmethylated controlSites as Σ methylated / Σ coverage — methylpy), only sites passing a per-context binomial test (Benjamini-Hochberg FDR) contribute methylated reads (Schultz 2012 Box 1; Lister 2009). subtractNonConversionRate additionally subtracts the rate from every level (Schultz 2012). |
| `mirna_seed_sequence` | Extract the canonical seed region (positions 2-8) from a miRNA sequence. |
| `normalize_methylation_coverage` | methylKit normalizeCoverage: scale every sample's coverage to the sample with the largest median (or mean) coverage, R round-half-to-even. |
| `normalize_variant` | Normalize a variant: trim shared suffix/prefix and, when `referenceSequence` is given, left-align indels (Tan et al. 2015, as `bcftools norm`). |
| `over_representation_analysis` | Pathway / gene-set over-representation analysis (ORA) using a hypergeometric / Fisher's exact-test approximation. |
| `parse_alignment_reads` | Parse alignment text the way macs3 callpeak -f reads it: BED (+/- strand, 5' end), BEDPE (fragments, first three columns), SAM text (flag filter, CIGAR-aware reverse 5' end, reference-name .fa suffix cut), ELAND (unique U0/U1/U2 lines), ELA |
| `parse_gff3` | Parse a GFF3 (SO v1.26) document: percent-decoded fields, multi-valued attributes, stops at `##FASTA`; spec-invalid feature lines are skipped. |
| `parse_vcf_variant` | Build a Variant record from VCF fields and classify its type. |
| `pct_from_branch_length` | Probability of conserved targeting (PCT) from a branch-length score: explicit sigmoid row or bundled TargetScan seed row. |
| `pearson_correlation` | Compute the Pearson product-moment correlation coefficient between two expression vectors of equal length. |
| `perform_pca` | Project samples onto the first two principal components computed from the most variable genes (approximate PCA). |
| `phenotypic_age` | Clinical (blood-chemistry) Phenotypic Age of Levine et al. 2018 and its 10-year all-cause mortality score (Gompertz model) from nine biomarkers and chronological age. This is the target of the DNAm PhenoAge methylation clock, not the clock itself. |
| `pileup_reads` | Pile up reads into a bedGraph track (MACS3 pileup). |
| `pooled_rscu` | RSCU pooled over several in-frame coding sequences for an NCBI genetic code (CodonW `-totals`; stop codons excluded; unobserved family = 0). |
| `predict_chromatin_state` | Predict chromatin state from H3K4me3 / H3K4me1 / H3K27ac / H3K36me3 / H3K27me3 / H3K9me3 signal levels (0..1). |
| `predict_drosha_dicer_cleavage` | Predict Drosha (basal) and Dicer (apical) cleavage sites of a pri-miRNA hairpin by the published measuring rules applied to its stem (base pairs counted up the unbranched stem from basalJunction; coordinates 0-based, spans inclusive; 2-nt 3' overhang). |
| `predict_fragment_size` | Predict the fragment size of a library (MACS3 predictd). |
| `predict_gene_structure` | Predict exon/intron structure: greedy intron selection (default, not coding-aware) or `model=splice_dp`, the exact MaxEntScan splice + open-reading-frame DP (`startPosition`, `maxIntronLength`, `minDonorScore`, `minAcceptorScore`, `intronPenalty`; `allowUtrIntrons` also selects 5'/3' UTR introns). |
| `predict_genes` | Predict genes from ORFs; `startSelection` LongestOrf (default), ProdigalScore or ProdigalDynamicProgramming (Prodigal V2.6.3 model trained on the input genome, >= 20000 nt); `translationTable` (Prodigal `-g`, default 11); `additionalRecords` for multi-record input (returns `recordIndices`). |
| `predict_imprinted_genes` | Predict imprinted genes from allele-specific (maternal vs paternal) methylation differences. |
| `predict_imprinted_genes_from_allele_counts` | Test allele-specific methylation from read counts: two-sided Fisher exact test per gene, Benjamini-Hochberg over all genes; report genes with q < maxQValue and \|maternal - paternal fraction\| > minDifference (defaults 0.001 and 0.20, Akbari et al. 2022). imprintingScore is \|Δ\|; parentalOrigin the more methylated allele. |
| `predict_introns` | Predict introns by pairing donors and acceptors (U2 GT-AG/GC-AG; U12 needs donor + UUCCUUAAC branch site) and locating yUnAy branch points. |
| `predict_pathogenicity` | ACMG/AMP 2015 classification with the Tavtigian 2020 point system from annotation, frequency, GERP++ conservation, a typed functional-study result (PS3/BS3); PVS1 strength by the ClinGen SVI tree from `transcript` + `referenceSequence`; ClinVar PP5/BP6 only on request. |
| `predict_roadmap_chromatin_state` | Decode one locus without genomic context with a ChromHMM model: P(state \| marks) ∝ prior · Π P(mark \| state). Models: the embedded Roadmap 'Roadmap18' (default; mark order H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3) or 'Roadmap15' (H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3), or any ChromHMM model file text. Returns the maximum-posterior state (1-based), its Roadmap mnemonic, posterior, the nine-class summary (Roadmap models only) and all posteriors. |
| `predict_sift` | SIFT / SIFT 4G scores of substitutions (K2S) from a caller-supplied alignment of homologs (position-based weights, Dirichlet-mixture pseudocounts, deleterious below 0.05); no homolog search. |
| `predict_tf_binding_change` | Predict transcription-factor binding score changes induced by a SNV against position weight matrices (log-odds bits, both strands). |
| `predict_variant_effect` | Predict the protein-level effect of a variant in a coding sequence (Synonymous/Missense/Nonsense/StopLoss/StartLost/Frameshift/InframeInsertion/InframeDeletion/Unknown). |
| `prune_chromatin_states` | ChromHMM StatePruning (v1.28): greedily prunes states of the highest-likelihood model, removing at each step the state that keeps the largest total agreement (minus Euclidean distance, or correlation) of all other models' states with their  |
| `quantile_normalize` | Quantile-normalize multiple expression vectors of equal length so that each sample shares the same value distribution. |
| `random_sample_reads` | macs3 randsample: keep a random subset of the reads, percentage percent of them or number of them (converted to a percentage of the total). |
| `refine_peak_summits` | Move each peak summit to the position that maximises the SPP-style strand-balance score 2*sqrt(Wleft*Cright) - Wright - Cleft over the 5' ends of + and - reads within windowSize bp, scanning the peak extended by windowSize on both sides (macs3 refinepeak). |
| `reorder_chromatin_model` | Reorder the states of a ChromHMM model (ChromHMM `Reorder`). |
| `rna_reverse_complement` | Reverse-complement of an RNA sequence (A↔U, G↔C, unknown bases → N). |
| `rnaseq_quality_metrics` | Compute basic RNA-seq QC metrics: mapping rate, exonic rate, rRNA rate, and number of detected genes. |
| `score_pre_mirna_features` | Evaluate the in-repo pre-miRNA logistic model on supplied features (freeEnergy, amfe, mfei, gcContent, pairedFraction). |
| `score_target_site_context_plus_plus` | TargetScan 7 context++ score (Agarwal et al. 2015, eLife 4:e05005; port of targetscan_70_context_scores.pl) of an 8mer, 7mer-m8, 7mer-A1 or 6mer site in a 3'UTR (siteStart/siteEnd 0-based inclusive; lengths 8/7/7/6). |
| `score_target_site_grimson` | TargetScan 5.0 / Grimson et al. (2007, Mol Cell 27:91) context score of an 8mer, 7mer-m8 or 7mer-A1 site in a 3'UTR (index 0 = first nt after the stop codon): site type + 3' pairing + local AU + position contributions in log2 fold-change units (negative = repressed). |
| `score_targetscan_conservation` | End-to-end TargetScan 7.0 conservation of a miRNA family's sites in a multi-species 3'UTR alignment: site groups (targetscan_70.pl) → UTR bin 1-10 from the median per-position branch length (targetscan_70_BL_bins.pl) → per-site branch length on the bin tree, PCT with the bundled TargetScan 7.0 sigmoid rows and the 'Conserved' ca |
| `segment_chromatin_states` | Segment one chromosome into chromatin states as ChromHMM MakeSegmentation: forward-backward over the binarized bins, each bin takes its maximum-posterior state, equal neighbours are merged. Models: embedded 'Roadmap18' (default; mark order H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3) / 'Roadmap15' (the same without H3K27ac) or ChromHMM model file text. Segments use 1-based state numbers and can be fed to the chromatin_* tools. |
| `segment_copy_number` | Segment copy-number probe data with circular binary segmentation (DNAcopy `segment()`); copy number as CNVkit `call` with ploidy, purity, sample sex. |
| `simulate_bisulfite_conversion` | Simulate bisulfite conversion (Frommer 1992): unmethylated C → T, protected (methylated) C stays C. Optionally convert the bottom strand (forward G → A) and model incomplete conversion: each unprotected cytosine escapes with probability nonConversionRate, drawn from a seeded stream (one draw per unprotected cytosine in index order; same seed = same result). |
| `site_accessibility` | miRNA target site accessibility: probability the whole site is unpaired by RNAplfold -W 80 -L 40 -u semantics (windowed Turner-2004 McCaskill). |
| `test_differential_splicing` | Empirical test of differential splicing between two conditions with replicates. |
| `test_differential_splicing_by_likelihood_ratio` | Test of differential splicing from junction read counts. |
| `test_differential_splicing_by_rank` | Rank test of differential splicing between two conditions. |
| `test_isoform_switching` | Find isoform switches between two conditions with replicates and test them. |
| `titv_ratio` | Compute transition/transversion (Ti/Tv) ratio from a list of variants. |
| `to_gff3` | Serialize gene annotations to spec-valid GFF3 (header, CDS phase per gene, percent-encoding); rejects invalid strands and empty/inverted intervals. |
| `triplet_svm_decision_value` | libsvm decision value of the authors' Triplet-SVM model (Xue et al. |
| `variant_statistics` | Compute summary variant statistics between reference and query (totals, Ti/Tv, density). |
| `variants_to_vcf` | Format variants as VCF v4.2 lines (header + records). |
| `zhang_epigenetic_age` | DNAm age of a cohort by the Zhang et al. (2019, Genome Med 11:54) elastic-net predictor, exactly the authors' pred.R: a missing beta takes the mean of that CpG over the samples that have it (a CpG missing everywhere is dropped), every sample is standardised over ALL its CpGs (z-score), then 65.79295 + sum coef * z over the 514 clock CpGs found in the data (a missing clock CpG is skipped, as the script, unless missingCpGHandling is 'Throw'). Pass the whole array of every sample, not only the clock CpGs. Null = undefined (zero standard deviation). |
