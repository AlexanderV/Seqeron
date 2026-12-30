namespace Seqeron.Mcp.Annotation.Tools;

// ================================
// Shared DTOs
// ================================

/// <summary>Open reading frame record.</summary>
public record OrfDto(
    int Start,
    int End,
    int Frame,
    bool IsReverseComplement,
    string Sequence,
    string ProteinSequence);

/// <summary>Longest ORF per reading frame entry.</summary>
public record LongestOrfFrame(int Frame, OrfDto? Orf);

/// <summary>Predicted gene annotation (0-based half-open Start/End).</summary>
/// <param name="Source">GFF3 column 2; null or empty → ".".</param>
/// <param name="Score">GFF3 column 6; null → ".".</param>
/// <param name="AttributeValues">Multi-valued GFF3 attributes (e.g. Parent → [m1, m2]), written comma-separated.</param>
public record GeneAnnotationDto(
    string GeneId,
    int Start,
    int End,
    char Strand,
    string Type,
    string Product,
    Dictionary<string, string> Attributes,
    string? Source = null,
    double? Score = null,
    Dictionary<string, List<string>>? AttributeValues = null);

/// <summary>Generic GFF3 genomic feature (1-based inclusive Start/End).</summary>
/// <param name="Seqid">GFF3 column 1, percent-decoded.</param>
/// <param name="Source">GFF3 column 2, percent-decoded.</param>
/// <param name="AttributeValues">Column 9 as tag → value list (split on the unescaped ',', each value decoded).</param>
public record GenomicFeatureDto(
    string FeatureId,
    string Type,
    int Start,
    int End,
    char Strand,
    double? Score,
    int? Phase,
    Dictionary<string, string> Attributes,
    string? Seqid = null,
    string? Source = null,
    Dictionary<string, List<string>>? AttributeValues = null);

/// <summary>Ribosome binding site (Shine–Dalgarno) hit.</summary>
public record RibosomeBindingSite(int Position, string Sequence, double Score,
    [property: System.Text.Json.Serialization.JsonIgnore(Condition = System.Text.Json.Serialization.JsonIgnoreCondition.WhenWritingNull)] string? Strand = null);

/// <summary>Promoter motif hit (-10/-35 box).</summary>
public record PromoterMotif(int Position, string Type, string Sequence, double Score);

/// <summary>Repetitive element (tandem or inverted repeat).</summary>
public record RepetitiveElement(int Start, int End, string Type, string Sequence);

// ================================
// Tool result wrappers
// ================================

/// <summary>Result of find_orfs.</summary>
public record FindOrfsResult(IReadOnlyList<OrfDto> Orfs);

/// <summary>Result of longest_orfs_per_frame.</summary>
public record LongestOrfsPerFrameResult(IReadOnlyList<LongestOrfFrame> Frames);

/// <summary>Result of find_ribosome_binding_sites.</summary>
public record FindRibosomeBindingSitesResult(IReadOnlyList<RibosomeBindingSite> Sites);

/// <summary>Result of predict_genes. <paramref name="RecordIndices"/> (multi-record input only): record index of each gene, parallel to <paramref name="Genes"/>; coordinates are record-local.</summary>
public record PredictGenesResult(IReadOnlyList<GeneAnnotationDto> Genes, IReadOnlyList<int>? RecordIndices = null);

/// <summary>Result of parse_gff3.</summary>
public record ParseGff3Result(IReadOnlyList<GenomicFeatureDto> Features);

/// <summary>Result of to_gff3.</summary>
public record ToGff3Result(IReadOnlyList<string> Lines);

/// <summary>Result of find_promoter_motifs.</summary>
public record FindPromoterMotifsResult(IReadOnlyList<PromoterMotif> Motifs);

/// <summary>Result of coding_potential.</summary>
public record CodingPotentialResult(double Score);

/// <summary>Result of fickett_score.</summary>
public record FickettScoreResult(double Score, string Call);

/// <summary>One fickett_scan window (0-based half-open).</summary>
public record FickettWindowDto(int Start, int End, double Score, string Call);

/// <summary>Result of fickett_scan.</summary>
public record FickettScanResult(IReadOnlyList<FickettWindowDto> Windows);

/// <summary>One scored CPAT ORF candidate (CPAT 1-based coordinates; '-' ORFs have Start &gt; End).</summary>
public record CpatOrfDto(string Strand, int Frame, int Start, int End, int OrfLength, string OrfSequence,
    int MrnaLength, double FickettScore, double HexamerScore, double CodingProbability, bool IsCoding);

/// <summary>Result of cpat_coding_probability: candidates in CPAT order and the index of the best one (-1 if none).</summary>
public record CpatCodingProbabilityResult(IReadOnlyList<CpatOrfDto> Candidates, int BestIndex);

/// <summary>Result of find_repetitive_elements.</summary>
public record FindRepetitiveElementsResult(IReadOnlyList<RepetitiveElement> Repeats);

/// <summary>One repeat-library element for classify_repeat.</summary>
public record RepeatLibraryEntry(string Sequence, string RepeatClass);

/// <summary>Result of classify_repeat.</summary>
public record ClassifyRepeatResult(string RepeatClass);

/// <summary>Result of cpat_train: hexamer table text lines, logistic coefficients, TG-ROC cutoff and fit diagnostics.</summary>
public record CpatTrainResult(IReadOnlyList<string> HexamerTable, double Intercept, double MrnaLengthCoefficient,
    double OrfLengthCoefficient, double FickettCoefficient, double HexamerCoefficient, double CodingProbabilityCutoff,
    double Deviance, int Iterations, bool Converged, double Sensitivity, double Specificity,
    int CodingSamples, int NoncodingSamples);

/// <summary>Result of codon_usage.</summary>
public record CodonUsageResult(Dictionary<string, int> Usage);

/// <summary>Result of pooled_rscu: sense codon (upper-case DNA) to RSCU.</summary>
public record PooledRscuResult(Dictionary<string, double> Rscu);

// ================================
// VariantCaller — shared DTOs
// ================================

/// <summary>A detected genetic variant.</summary>
public record VariantDto(
    int Position,
    string ReferenceAllele,
    string AlternateAllele,
    string Type,
    int QueryPosition);

/// <summary>A variant with functional annotation.</summary>
public record AnnotatedVariantDto(
    VariantDto Variant,
    string Effect,
    string MutationType);

/// <summary>Summary variant statistics between two sequences.</summary>
public record VariantStatisticsDto(
    int TotalVariants,
    int Snps,
    int Insertions,
    int Deletions,
    double TiTvRatio,
    double VariantDensity,
    int ReferenceLength,
    int QueryLength);

// ================================
// VariantCaller — tool result wrappers
// ================================

/// <summary>Result of call_variants / call_variants_from_alignment / find_* / find_indels.</summary>
public record CallVariantsResult(IReadOnlyList<VariantDto> Variants);

/// <summary>Result of classify_mutation.</summary>
public record ClassifyMutationResult(string MutationType);

/// <summary>Result of titv_ratio.</summary>
public record TiTvRatioResult(double Ratio);

/// <summary>Result of predict_variant_effect.</summary>
public record PredictVariantEffectResult(string Effect);

/// <summary>Result of annotate_variants.</summary>
public record AnnotateVariantsResult(IReadOnlyList<AnnotatedVariantDto> Annotated);

/// <summary>Result of variants_to_vcf.</summary>
public record VariantsToVcfResult(IReadOnlyList<string> Lines);

// ================================
// VariantAnnotator — shared DTOs
// ================================

/// <summary>A genetic variant in genomic coordinates (annotator flavour).</summary>
public record AnnotatorVariantDto(
    string Chromosome,
    int Position,
    string Reference,
    string Alternate,
    string Type,
    double? Quality,
    string? Id);

/// <summary>Half-open genomic interval (inclusive Start/End in source).</summary>
public record GenomicIntervalDto(int Start, int End);

/// <summary>Protein interval (1-based, closed) used by the PVS1 decision tree.</summary>
public record ProteinRegionDto(int Start, int End);

/// <summary>Transcript model used for variant consequence prediction.</summary>
public record TranscriptDto(
    string TranscriptId,
    string GeneId,
    string GeneName,
    string Chromosome,
    int Start,
    int End,
    char Strand,
    IReadOnlyList<GenomicIntervalDto> Exons,
    IReadOnlyList<GenomicIntervalDto> CodingExons,
    int? CdsStart,
    int? CdsEnd,
    int CdsPhase = 0,
    bool CdsStartNotFound = false,
    bool CdsEndNotFound = false,
    string? Biotype = null,
    IReadOnlyList<GenomicIntervalDto>? MatureMirnaRegions = null);

/// <summary>VEP-like variant annotation against a single transcript.</summary>
public record VariantAnnotationDto(
    AnnotatorVariantDto Variant,
    string TranscriptId,
    string GeneId,
    string GeneName,
    string Consequence,
    string Impact,
    string? CodonChange,
    string? AminoAcidChange,
    int? ProteinPosition,
    int? CdsPosition,
    double? SiftScore,
    double? PolyphenScore,
    double? CaddScore,
    string? ExistingVariation,
    Dictionary<string, double>? PopulationFrequencies);

/// <summary>ACMG-like pathogenicity prediction.</summary>
public record PathogenicityPredictionDto(
    string Classification,
    double ConfidenceScore,
    IReadOnlyList<string> EvidenceCriteria,
    double? ClinicalSignificance,
    bool IsActionable);

/// <summary>Per-position multi-species conservation score input.</summary>
public record ConservationPositionInputDto(
    string Chromosome,
    int Position,
    string SpeciesAlleles);

/// <summary>Per-position conservation scores (PhyloP, PhastCons, GERP).</summary>
public record ConservationScoreDto(
    string Chromosome,
    int Position,
    double PhyloP,
    double PhastCons,
    double Gerp,
    int ConservedSpeciesCount);

/// <summary>A conserved genomic element (run of high-scoring positions).</summary>
public record ConservedElementDto(
    string Chromosome,
    int Start,
    int End,
    double Score);

/// <summary>Regulatory region input for overlap annotation.</summary>
public record RegulatoryRegionInputDto(
    string Chromosome,
    int Start,
    int End,
    string Type,
    string? CellType,
    double? Score,
    IReadOnlyList<string> TranscriptionFactors);

/// <summary>Regulatory region annotated as overlapping a variant.</summary>
public record RegulatoryAnnotationDto(
    string Chromosome,
    int Start,
    int End,
    string FeatureType,
    string? CellType,
    double? Score,
    IReadOnlyList<string> TranscriptionFactors,
    IReadOnlyList<string>? Consequences = null);

/// <summary>
/// Transcription-factor motif: aligned binding sites or a 4 x L count matrix (rows A, C, G, T), and the minimum
/// log-odds score (bits) of a site.
/// </summary>
public record TfMotifInputDto(
    string TfName,
    double Threshold,
    IReadOnlyList<string>? Sites = null,
    IReadOnlyList<IReadOnlyList<double>>? Counts = null);

/// <summary>Transcription-factor binding score change induced by a SNV.</summary>
public record TfBindingChangeDto(
    string TfName,
    double RefScore,
    double AltScore,
    double ScoreDifference);

// ================================
// VariantAnnotator — tool result wrappers
// ================================

/// <summary>Result of classify_variant.</summary>
public record ClassifyVariantResult(string VariantType);

/// <summary>Result of normalize_variant / parse_vcf_variant.</summary>
public record AnnotatorVariantResult(AnnotatorVariantDto Variant);

/// <summary>Result of annotate_variant_on_transcripts.</summary>
public record AnnotateVariantOnTranscriptsResult(IReadOnlyList<VariantAnnotationDto> Annotations);

/// <summary>Result of impact_level.</summary>
public record ImpactLevelResult(string Impact);

/// <summary>Result of predict_pathogenicity.</summary>
public record PredictPathogenicityResult(PathogenicityPredictionDto Prediction);

/// <summary>Result of calculate_conservation.</summary>
public record CalculateConservationResult(IReadOnlyList<ConservationScoreDto> Scores);

/// <summary>Result of find_conserved_elements.</summary>
public record FindConservedElementsResult(IReadOnlyList<ConservedElementDto> Elements);

/// <summary>Result of annotate_regulatory_elements.</summary>
public record AnnotateRegulatoryElementsResult(IReadOnlyList<RegulatoryAnnotationDto> Annotations);

/// <summary>Result of predict_tf_binding_change.</summary>
public record PredictTfBindingChangeResult(IReadOnlyList<TfBindingChangeDto> Changes);

/// <summary>Result of format_vcf_info.</summary>
public record FormatVcfInfoResult(string Info);

// ================================
// EpigeneticsAnalyzer — shared DTOs
// ================================

/// <summary>Methylation site (used for both input and output).</summary>
public record MethylationSiteDto(
    int Position,
    string Type,
    string Context,
    double MethylationLevel,
    int Coverage,
    bool ReverseStrand = false);

/// <summary>Position-level methylation entry within a profile.</summary>
public record MethylationByPositionDto(int Position, double Level);

/// <summary>Aggregated methylation profile.</summary>
public record MethylationProfileDto(
    double GlobalMethylation,
    double CpGMethylation,
    double CHGMethylation,
    double CHHMethylation,
    int TotalCpGSites,
    int MethylatedCpGSites,
    IReadOnlyList<MethylationByPositionDto> MethylationByPosition);

/// <summary>CpG island record.</summary>
public record CpGIslandDto(int Start, int End, double GcContent, double CpGRatio);

/// <summary>
/// Bisulfite read input (<c>ReverseStrand</c> = read of the original bottom strand, G→A in forward orientation;
/// <c>ComplementaryStrand</c> = CTOT/CTOB read; <c>Qualities</c> = Phred+33 in the orientation of <c>ReadSequence</c>;
/// <c>Cigar</c> = SAM CIGAR (M, I, D, S) of a gapped single-end alignment, null = base-for-base).
/// </summary>
public record BisulfiteReadDto(
    string ReadSequence, int StartPosition, bool ReverseStrand = false, bool ComplementaryStrand = false, string? Qualities = null, string? Cigar = null);

/// <summary>A bisulfite read pair (mates 1 and 2 of one fragment).</summary>
public record BisulfiteReadPairDto(BisulfiteReadDto Read1, BisulfiteReadDto Read2);

/// <summary>One M-bias table row (position is 1-based in the trimmed read, in sequencing orientation).</summary>
public record MBiasPositionDto(
    int ReadNumber, string Context, int Position, int Methylated, int Unmethylated, double? MethylationLevel);

/// <summary>Result of bisulfite_mbias.</summary>
public record BisulfiteMBiasResult(IReadOnlyList<MBiasPositionDto> Positions);

/// <summary>A named chromosome of the reference for align_bisulfite_reads.</summary>
public record BisulfiteChromosomeDto(string Name, string Sequence);

/// <summary>A single-end read to align (Phred+33 qualities optional).</summary>
public record BisulfiteReadInputDto(string Name, string Sequence, string? Qualities = null);

/// <summary>
/// Alignment of one read (Bismark decision). <c>Status</c> = Unique, Unaligned, Ambiguous or ContextUnavailable; the other fields are null unless the read has a unique alignment
/// (or ContextUnavailable). <c>Position</c> / <c>ReferenceEnd</c> are 0-based on the forward strand, end exclusive.
/// </summary>
public record BisulfiteAlignmentDto(
    string ReadName, string Status, string? Chromosome, int? Position, int? ReferenceEnd, string? Strand, string? Cigar,
    int? Score, int? SecondBestScore, int? Mapq, int? NonBisulfiteMismatches = null, BisulfiteAmbiguousRecordDto? AmbiguousRecord = null);

/// <summary>A Bowtie 2 record of the --ambig_bam file: flag, 0-based position, Bowtie 2 MAPQ, CIGAR, TLEN, converted sequence, Phred+33 qualities, AS and XS.</summary>
public record BisulfiteBowtieRecordDto(
    int Flag, int Position, int Mapq, string Cigar, int TemplateLength, string Sequence, string Qualities, int Score, int? SecondBestScore);

/// <summary>The --ambig_bam entry of an ambiguous read (Mate2 only for a pair).</summary>
public record BisulfiteAmbiguousRecordDto(string Chromosome, BisulfiteBowtieRecordDto Mate1, BisulfiteBowtieRecordDto? Mate2 = null);

/// <summary>Reads or pairs Bismark would write to its --un / --ambiguous files (names, in input order).</summary>
public record BisulfiteRoutingDto(IReadOnlyList<string> Unmapped, IReadOnlyList<string> Ambiguous);

/// <summary>A read pair to align (mates 1 and 2 in sequencing orientation, Phred qualities optional).</summary>
public record BisulfitePairInputDto(string Name, string Sequence1, string Sequence2, string? Qualities1 = null, string? Qualities2 = null);

/// <summary>
/// Alignment of one read pair (Bismark paired-end decision). <c>Status</c> = Unique, Unaligned, Ambiguous or ContextUnavailable; the other fields are null unless the pair has a unique
/// alignment (or ContextUnavailable). Positions are 0-based on the forward strand; <c>Score</c> is the sum of both mates' scores, <c>SecondBestScore</c> the sum of the second best.
/// </summary>
public record BisulfitePairAlignmentDto(
    string PairName, string Status, string? Chromosome, int? Position1, int? Position2, int? ReferenceEnd1, int? ReferenceEnd2, string? Strand,
    string? Cigar1, string? Cigar2, int? Score1, int? Score2, int? Score, int? SecondBestScore, int? Mapq,
    int? NonBisulfiteMismatches1 = null, int? NonBisulfiteMismatches2 = null, BisulfiteAmbiguousRecordDto? AmbiguousRecord = null);

/// <summary>Result of align_bisulfite_read_pairs.</summary>
public record AlignBisulfiteReadPairsResult(
    IReadOnlyList<BisulfitePairAlignmentDto> Alignments, BisulfiteAlignmentReportDto Report, BisulfiteRoutingDto? Routing = null);

/// <summary>Bismark mapping-report counts of align_bisulfite_reads.</summary>
public record BisulfiteAlignmentReportDto(
    int Sequences, int UniqueBest, int Unaligned, int Ambiguous, int ContextUnavailable, int OriginalTop, int OriginalBottom,
    int ComplementaryToOriginalTop, int ComplementaryToOriginalBottom);

/// <summary>Result of align_bisulfite_reads.</summary>
public record AlignBisulfiteReadsResult(IReadOnlyList<BisulfiteAlignmentDto> Alignments, BisulfiteAlignmentReportDto Report, BisulfiteRoutingDto? Routing = null);

/// <summary>Methylation sites of one chromosome.</summary>
public record ChromosomeMethylationSitesDto(string Chromosome, IReadOnlyList<MethylationSiteDto> Sites);

/// <summary>Result of methylation_from_bisulfite_reads.</summary>
public record MethylationFromBisulfiteReadsResult(
    IReadOnlyList<ChromosomeMethylationSitesDto> Chromosomes, BisulfiteAlignmentReportDto Report);

/// <summary>Aligned sequencing read or fragment (0-based, half-open) for call_peaks.</summary>
public record ReadIntervalDto(string Chromosome, int Start, int End, bool ReverseStrand = false);

/// <summary>A peak of call_peaks (MACS3 narrowPeak; summit is an absolute position). PeakId is the narrowPeak name suffix ("4", or "4a", "4b" with callSummits).</summary>
public record CalledPeakDto(
    string Chromosome, int Start, int End, int Summit, double Pileup, double FoldEnrichment, double PValueScore, double QValueScore,
    string? PeakId = null);

/// <summary>A broad region of call_peaks with broad = true (MACS3 broadPeak / gappedPeak).</summary>
public record BroadPeakDto(
    string Chromosome, int Start, int End, int PeakNumber, double Pileup, double FoldEnrichment, double PValueScore, double QValueScore,
    int Score, int ThickStart, int ThickEnd, IReadOnlyList<int> BlockSizes, IReadOnlyList<int> BlockStarts);

/// <summary>A row of the call_peaks cutoff analysis table (MACS3 --cutoff-analysis).</summary>
public record CutoffAnalysisRowDto(double PValueScore, double QValueScore, long PeakCount, long TotalLength, double AverageLength);

/// <summary>A segment of the call_peaks score tracks.</summary>
public record PeakTrackSegmentDto(
    string Chromosome, int Start, int End, double Treatment, double Lambda, double PValueScore, double QValueScore);

/// <summary>Result of call_peaks. BroadPeaks / CutoffAnalysis are null unless requested; UsedTreatmentTotal / UsedControlTotal are the tag counts after any down-sampling; Files (file name -> text of the macs3 callpeak output files) is null unless outputFiles is set.</summary>
public record CallPeaksResult(
    IReadOnlyList<CalledPeakDto> Peaks, double FragmentSize, int TagSize, long TreatmentTotal, long ControlTotal,
    IReadOnlyList<int> AlternativeFragmentSizes, IReadOnlyList<PeakTrackSegmentDto>? Track,
    IReadOnlyList<BroadPeakDto>? BroadPeaks = null, IReadOnlyList<CutoffAnalysisRowDto>? CutoffAnalysis = null,
    long UsedTreatmentTotal = 0, long UsedControlTotal = 0, IReadOnlyDictionary<string, string>? Files = null);

/// <summary>Result of parse_alignment_reads: the intervals ready for call_peaks, plus the tag size MACS3 derives from the file.</summary>
public record ParsedAlignmentReadsResult(IReadOnlyList<ReadIntervalDto> Reads, int TagSize, bool PairedEnd, int Count);

/// <summary>A bedGraph row of compare_bedgraphs.</summary>
public record BedGraphRecordDto(string Chromosome, int Start, int End, double Value);

/// <summary>Result of filter_duplicate_reads: the kept reads (single-end: 5' ends extended to the tag size), the counts, the duplicate limit applied (null = all kept) and the BED text macs3 filterdup writes.</summary>
public record FilterDuplicateReadsResult(
    IReadOnlyList<ReadIntervalDto> Reads, long TotalBefore, long TotalAfter, long? MaxDuplicates, int TagSize, bool PairedEnd, string Bed);

/// <summary>Result of predict_fragment_size (macs3 predictd): the fragment size d, the other candidate maxima of the cross-correlation, the tag size, the tags read and the paired peaks the model used.</summary>
public record PredictedFragmentSizeResult(int FragmentSize, IReadOnlyList<int> AlternativeFragmentSizes, int TagSize, long TotalTags, long PairedPeaks);

/// <summary>A region of differential_peaks: 0-based half-open, with the mean log10 likelihood ratio (float32).</summary>
public record DifferentialPeakDto(string Chromosome, int Start, int End, double Score);

/// <summary>Result of differential_peaks (macs3 bdgdiff): the three region sets and the BED-like text MACS3 writes for each (names prefix_cond1_N, prefix_cond2_N, prefix_common_N).</summary>
public record DifferentialPeaksResult(
    IReadOnlyList<DifferentialPeakDto> Condition1, IReadOnlyList<DifferentialPeakDto> Condition2, IReadOnlyList<DifferentialPeakDto> Common,
    string Condition1Text, string Condition2Text, string CommonText);

/// <summary>A reference sequence (name as in the SAM @SQ / RNAME, sequence of the whole reference) for call_variants_in_peaks.</summary>
public record ReferenceSequenceDto(string Name, string Sequence);

/// <summary>A variant of call_variants_in_peaks (macs3 callvar): 0-based Position, VCF-style alleles, quality and the allele evidence; BIC / ratio values are single precision as in MACS3.</summary>
public record PeakVariantDto(
    string Chromosome, int Position, string ReferenceAllele, string AlternateAllele, int Quality, string Filter, string Model, string MutationType, string Genotype, int Depth,
    int DepthTreatment, int DepthControl, string Top1Allele, string Top2Allele, int Top1Treatment, int Top2Treatment, int Top1Control, int Top2Control,
    int Top1PlusStrand, int Top2PlusStrand, int Top1MinusStrand, int Top2MinusStrand, double DeltaBic, double BicHomoMajor, double BicHomoMinor,
    double BicHeterNoAs, double BicHeterAs, double AlleleRatio, int PhredLikelihood00, int PhredLikelihood01, int PhredLikelihood11);

/// <summary>Result of call_variants_in_peaks: the variants in VCF order and the VCF text macs3 callvar writes.</summary>
public record CallVariantsInPeaksResult(IReadOnlyList<PeakVariantDto> Variants, string Vcf);

/// <summary>A refined summit of refine_peak_summits (0-based; the summit interval is [Position, Position + 1)).</summary>
public record RefinedSummitDto(string Chromosome, int Position, string Name, double Score);

/// <summary>A run of bins of one state in call_hmmratac (0-based, half-open).</summary>
public record HmmRatacStateDto(string Chromosome, int Start, int End, string State);

/// <summary>An accessible region of call_hmmratac: the refined nucleosome-open-nucleosome open run, with the fold-change score at its summit (MACS3 narrowPeak).</summary>
public record HmmRatacAccessibleRegionDto(string Chromosome, int Start, int End, int Summit, double Score);

/// <summary>Posterior probabilities of the three states over the decoded bins as bedGraph rows (call_hmmratac, includeLikelihoods).</summary>
public record HmmRatacLikelihoodsDto(
    IReadOnlyList<BedGraphRecordDto> Open, IReadOnlyList<BedGraphRecordDto> Nucleosomal, IReadOnlyList<BedGraphRecordDto> Background);

/// <summary>Result of call_hmmratac. Everything but CutoffAnalysis is null when cutoffAnalysisOnly is set; Training* are null/empty when a model was given.</summary>
public record CallHmmRatacResult(
    string CutoffAnalysis, IReadOnlyList<double>? FragmentMeans, IReadOnlyList<double>? FragmentStandardDeviations,
    long FragmentCount, string? ModelJson, bool? ModelConverged, IReadOnlyList<HmmRatacStateDto>? States,
    IReadOnlyList<HmmRatacAccessibleRegionDto>? AccessibleRegions, string? NarrowPeak,
    IReadOnlyList<HmmRatacStateDto>? TrainingRegions, HmmRatacLikelihoodsDto? Likelihoods);

/// <summary>Differentially methylated region.</summary>
public record DmrDto(
    int Start,
    int End,
    double MeanDifference,
    double PValue,
    int CpGCount,
    string Annotation,
    double QValue);

/// <summary>Histone modification interval (input to annotation).</summary>
public record HistoneModificationInputDto(int Start, int End, string Mark, double Signal);

/// <summary>Histone modification with predicted chromatin state.</summary>
public record HistoneModificationAnnotationDto(
    int Start,
    int End,
    string Mark,
    double Signal,
    string PredictedState);

/// <summary>Per-position chromatin accessibility signal (input).</summary>
public record AccessibilitySignalDto(int Position, double Signal);

/// <summary>Accessible chromatin region (output).</summary>
public record AccessibilityRegionDto(
    int Start,
    int End,
    double AccessibilityScore,
    string PeakType,
    IReadOnlyList<string> NearbyGenes,
    int SummitPosition = 0);

/// <summary>Allele-specific methylation gene input for imprinting prediction.
/// <c>ProbeCount</c> (informative probes in the region) is required only by the Court2014 criterion.</summary>
public record ImprintedGeneInputDto(
    string GeneId,
    int Start,
    int End,
    double MaternalMethylation,
    double PaternalMethylation,
    int? ProbeCount = null,
    double? NormalMethylation = null);

/// <summary>Genomic interval (gene/feature id, 0-based half-open [Start, End)) used to populate nearbyGenes of accessible regions.</summary>
public record GeneIntervalInputDto(string Id, int Start, int End);

/// <summary>Predicted imprinted gene output.</summary>
public record ImprintedGeneDto(
    string GeneId,
    int Start,
    int End,
    double ImprintingScore,
    string ParentalOrigin,
    bool HasDMR);

// ================================
// EpigeneticsAnalyzer — tool result wrappers
// ================================

/// <summary>Result of find_cpg_sites.</summary>
public record FindCpGSitesResult(IReadOnlyList<int> Positions);

/// <summary>Result of find_methylation_sites / methylation_from_bisulfite.</summary>
public record FindMethylationSitesResult(IReadOnlyList<MethylationSiteDto> Sites);

/// <summary>Result of cpg_observed_expected.</summary>
public record CpGObservedExpectedResult(double Ratio);

/// <summary>Result of find_cpg_islands.</summary>
public record FindCpGIslandsResult(IReadOnlyList<CpGIslandDto> Islands);

/// <summary>Result of simulate_bisulfite_conversion.</summary>
public record SimulateBisulfiteConversionResult(string Converted);

/// <summary>Result of find_dmrs.</summary>
public record FindDmrsResult(IReadOnlyList<DmrDto> Regions);

/// <summary>Result of predict_chromatin_state.</summary>
public record PredictChromatinStateResult(string State);

/// <summary>Result of annotate_histone_modifications.</summary>
public record AnnotateHistoneModificationsResult(IReadOnlyList<HistoneModificationAnnotationDto> Annotations);

/// <summary>Result of find_accessible_regions.</summary>
public record FindAccessibleRegionsResult(IReadOnlyList<AccessibilityRegionDto> Regions);

/// <summary>Result of predict_imprinted_genes.</summary>
public record PredictImprintedGenesResult(IReadOnlyList<ImprintedGeneDto> Imprinted);

/// <summary>Result of epigenetic_age.</summary>
public record EpigeneticAgeResult(double Age);

/// <summary>Result of impute_knn.</summary>
public record ImputeKnnResult(double?[][] Data);

/// <summary>Result of epigenetic_age_cohort.</summary>
public record EpigeneticAgeCohortToolResult(
    IReadOnlyList<double?> Ages, IReadOnlyList<int> MissingPerSample, bool KnnImputed, bool Normalized);

// ================================
// MiRnaAnalyzer — shared DTOs
// ================================

/// <summary>microRNA record (T→U normalized) with seed metadata.</summary>
public record MiRnaDto(
    string Name,
    string Sequence,
    string SeedSequence,
    int SeedStart,
    int SeedEnd);

/// <summary>Predicted miRNA target site.</summary>
public record TargetSiteDto(
    int Start,
    int End,
    string TargetSequence,
    string MiRnaName,
    string Type,
    int SeedMatchLength,
    double Score,
    double FreeEnergy,
    string Alignment);

/// <summary>Pre-miRNA hairpin candidate.</summary>
public record PreMiRnaHairpinDto(
    int Start,
    int End,
    string Sequence,
    string MatureSequence,
    string StarSequence,
    string Structure,
    double FreeEnergy);

/// <summary>Group of miRNAs sharing an identical seed sequence.</summary>
public record SeedFamilyDto(string SeedFamily, IReadOnlyList<MiRnaDto> Members);

// ================================
// MiRnaAnalyzer — tool result wrappers
// ================================

/// <summary>Result of mirna_seed_sequence.</summary>
public record MiRnaSeedResult(string Seed);

/// <summary>Result of create_mirna.</summary>
public record CreateMiRnaResult(MiRnaDto MiRna);

/// <summary>Result of compare_seed_regions.</summary>
public record CompareSeedRegionsResult(int Matches, int Mismatches, bool IsSameFamily);

/// <summary>Result of find_mirna_target_sites.</summary>
public record FindMiRnaTargetSitesResult(IReadOnlyList<TargetSiteDto> Sites);

/// <summary>Result of rna_reverse_complement.</summary>
public record RnaReverseComplementResult(string ReverseComplement);

/// <summary>Result of can_pair.</summary>
public record CanPairResult(bool CanPair);

/// <summary>Result of is_wobble_pair.</summary>
public record IsWobblePairResult(bool IsWobble);

/// <summary>Result of align_mirna_to_target.</summary>
public record AlignMiRnaToTargetResult(
    string MiRnaSequence,
    string TargetSequence,
    string AlignmentString,
    int Matches,
    int Mismatches,
    int GuWobbles,
    int Gaps,
    double FreeEnergy);

/// <summary>Result of find_pre_mirna_hairpins.</summary>
public record FindPreMiRnaHairpinsResult(IReadOnlyList<PreMiRnaHairpinDto> Hairpins);

/// <summary>Result of calculate_randfold_pvalue. <c>Found</c> is false (P = 1) for an empty sequence.</summary>
public record CalculateRandfoldPValueResult(bool Found, double FreeEnergy, double PValue, int Iterations, int LowerOrEqualCount, int Seed);

/// <summary>Features fed to the in-repo pre-miRNA logistic model.</summary>
public record PreMiRnaFeaturesDto(
    double FreeEnergy, double Amfe, double Mfei, double GcContent, double PairedFraction,
    int StemBasePairs, int LoopSize, int Length, double BasePairingPropensity);

/// <summary>Result of classify_pre_mirna. <c>Found</c> is false (<c>Features</c> null) for an empty sequence.</summary>
public record ClassifyPreMiRnaResult(bool Found, PreMiRnaFeaturesDto? Features, double NaturalProbability, bool IsNatural);

/// <summary>One stem-loop scored by the Triplet-SVM model (1-based start/end in the query).</summary>
public record TripletSvmCandidateDto(
    int Start, int End, string Sequence, string DotBracket, IReadOnlyList<double> Features, double DecisionValue, bool IsPreMiRna);

/// <summary>Result of classify_pre_mirna_triplet_svm. <c>Found</c> is false when no stem-loop was retrieved.</summary>
public record ClassifyPreMiRnaTripletSvmResult(bool Found, IReadOnlyList<TripletSvmCandidateDto> Candidates);

/// <summary>
/// Result of classify_pre_mirna_mipred. <c>Found</c> is false when nothing remains of the sequence. When the package
/// pre-judgement fails (<c>IsHairpinLike</c> false) <c>PValue</c>, <c>Features</c> and <c>RealProbability</c> are null.
/// </summary>
public record ClassifyPreMiRnaMiPredResult(
    bool Found, string Sequence, string DotBracket, double FreeEnergy,
    bool IsHairpinLike, int BasePairs, bool HasMultiloop, int Length,
    double? PValue, IReadOnlyList<double>? Features, int RealVotes, int TreeCount,
    double? RealProbability, bool IsPreMiRna, int Seed, int ShuffleCount);

/// <summary>
/// Result of classify_pre_mirna_micropred. <c>Found</c> is false when nothing remains of the sequence or a feature is
/// undefined (then <c>Features</c> and <c>ScaledFeatures</c> are null). <c>Features</c> are the 21 raw features in the SVM order
/// (%(C+G), MFEI1, MFEI2, dG, dQ, dF, zD, NEFE, Diff, dS, dS/L, Avg_BP_Stems, (A-U)/L, (G-C)/L, (G-U)/L, %(A-U)/stems,
/// %(G-C)/stems, %(G-U)/stems, MFEI3, MFEI4, Diversity).
/// </summary>
public record ClassifyPreMiRnaMicroPredResult(
    bool Found, string Sequence, string DotBracket, double FreeEnergy,
    IReadOnlyList<double>? Features, IReadOnlyList<double>? ScaledFeatures, double DecisionValue,
    bool IsPreMiRna, int Seed, int ShuffleCount);

/// <summary>Result of compute_mipred_features: the 34 features V1..V34.</summary>
public record ComputeMiPredFeaturesResult(IReadOnlyList<double> Features);

/// <summary>Hairpin assessed from its real MFE structure (Ambros 2003 / Bartel 2004 / Zhang 2006); 0-based inclusive span in the scanned sequence.</summary>
public record PreMiRnaMfeDto(
    int Start, int End, string Sequence, string DotBracket, int StemBasePairs,
    int TerminalLoopStart, int TerminalLoopSize, double FreeEnergy, double Amfe, double Mfei);

/// <summary>Result of assess_hairpin_by_mfe. <c>Found</c> is false (<c>Hairpin</c> null) when the candidate is rejected.</summary>
public record AssessHairpinByMfeResult(bool Found, PreMiRnaMfeDto? Hairpin);

/// <summary>Result of find_pre_mirna_hairpins_by_mfe.</summary>
public record FindPreMiRnaHairpinsByMfeResult(IReadOnlyList<PreMiRnaMfeDto> Hairpins);

/// <summary>Result of calculate_mfe_index.</summary>
public record CalculateMfeIndexResult(double Mfei);

/// <summary>Result of dinucleotide_shuffle: <c>Count</c> shuffles drawn in order from one System.Random(<c>Seed</c>).</summary>
public record DinucleotideShuffleResult(IReadOnlyList<string> Shuffles, int Seed, int Count);

/// <summary>Result of score_pre_mirna_features.</summary>
public record ScorePreMiRnaFeaturesResult(double NaturalProbability);

/// <summary>Result of compute_triplet_features. <c>Found</c> is false (<c>Features</c> null) when the structure is not a single arm pair or the sequence has non-ACGU characters.</summary>
public record ComputeTripletFeaturesResult(bool Found, IReadOnlyList<double>? Features);

/// <summary>Result of triplet_svm_decision_value.</summary>
public record TripletSvmDecisionValueResult(double DecisionValue, bool IsPreMiRna);

/// <summary>Base pair of a miRNA·target duplex (0-based indices, miRNA 5'→3' and target 5'→3').</summary>
public record DuplexBasePairDto(int MiRnaIndex, int TargetIndex);

/// <summary>Result of fold_mirna_duplex. <c>Found</c> is false (and <c>Duplex</c> null) when no base pair is possible.</summary>
public record FoldMiRnaDuplexResult(bool Found, MiRnaDuplexStructureDto? Duplex);

/// <summary>Minimum-free-energy miRNA·target duplex (RNAduplex model, Turner 2004).</summary>
public record MiRnaDuplexStructureDto(
    string MiRnaSequence,
    string TargetSequence,
    int MiRnaStart,
    int MiRnaEnd,
    int TargetStart,
    int TargetEnd,
    string Structure,
    IReadOnlyList<DuplexBasePairDto> BasePairs,
    double FreeEnergy);

/// <summary>Result of predict_drosha_dicer_cleavage. <c>Predicted</c> is false (and <c>Cleavage</c> null) when the stem or junction does not allow a prediction.</summary>
public record PredictDroshaDicerCleavageResult(bool Predicted, DroshaDicerCleavageDto? Cleavage);

/// <summary>Predicted Drosha/Dicer cut coordinates (0-based, inclusive spans) and 5p/3p products.</summary>
public record DroshaDicerCleavageDto(
    int BasalJunction,
    int ApicalJunction,
    int DroshaCut5Prime,
    int DroshaCut3Prime,
    int MatureStart,
    int MatureEnd,
    int StarStart,
    int StarEnd,
    string MatureSequence,
    string StarSequence,
    string Sequence,
    string Structure,
    int ThreePrimeOverhang,
    bool HasCnncMotif,
    bool HasBasalUgMotif,
    string DicerRule,
    string DroshaRule,
    bool HasApicalUguGugMotif,
    IReadOnlyList<int> ApicalUguGugStarts);

/// <summary>Result of find_centered_sites.</summary>
public record FindCenteredSitesResult(IReadOnlyList<TargetSiteDto> Sites);

/// <summary>Result of find_three_prime_compensatory_sites. <c>BranchLengthScores</c> (parallel to <c>Sites</c>) is null when no conservation filter was requested.</summary>
public record FindThreePrimeCompensatorySitesResult(IReadOnlyList<TargetSiteDto> Sites, IReadOnlyList<double>? BranchLengthScores);

/// <summary>One HairpIndex hairpin (0-based indices into the analysed sequence).</summary>
public record HairpIndexHairpinDto(
    int ApicalLoopStart,
    int ApicalLoopEnd,
    int LoopSize,
    int Stem5Length,
    int Stem3Length,
    int StemLength,
    int BasalJunction5,
    int BasalJunction3,
    bool HasApicalUgug,
    bool HasApicalUgu,
    int BasalUgStart,
    bool HasBasalUg,
    IReadOnlyList<int> CnncDistances);

/// <summary>Result of analyze_hairpindex.</summary>
public record AnalyzeHairpIndexResult(int HairpinCount, IReadOnlyList<HairpIndexHairpinDto> Hairpins);

/// <summary>TargetScan 5.0 / Grimson 2007 context score with its contributions (log2 units).</summary>
public record GrimsonContextScoreDto(
    string Type,
    double SiteTypeContribution,
    double ThreePrimePairingContribution,
    double LocalAuContribution,
    double PositionContribution,
    double ThreePrimePairingScore,
    double LocalAuFraction,
    double? ContextScore);

/// <summary>Result of score_target_site_grimson. <c>Scored</c> is false (and <c>Score</c> null) for site types TargetScan 5.0 has no coefficients for.</summary>
public record ScoreTargetSiteGrimsonResult(bool Scored, GrimsonContextScoreDto? Score);

/// <summary>Optional multi-species conservation input of score_target_site_context_plus_plus (tree + species with the site; PCT sigmoid row optional).</summary>
public record ContextConservationInputDto(
    string? Newick,
    int? TargetScanBin,
    IReadOnlyList<string> SpeciesWithSite,
    PctSigmoidParametersDto? SigmoidParameters);

/// <summary>PCT sigmoid parameters PCT(Bls) = b0 + b1 / (1 + exp(-b2*Bls + b3)).</summary>
public record PctSigmoidParametersDto(double B0, double B1, double B2, double B3);

/// <summary>TargetScan 7 context++ (Agarwal 2015) per-feature contributions of one site.</summary>
public record ContextPlusPlusScoreDto(
    string SiteType,
    double Intercept,
    double LocalAuContribution,
    double SRna1Contribution,
    double SRna8Contribution,
    double Site8Contribution,
    double SaContribution,
    double ThreePrimePairingContribution,
    double MinDistContribution,
    double Len3UtrContribution,
    double Off6mContribution,
    double SpsContribution,
    double TaContribution,
    double LenOrfContribution,
    double Orf8mContribution,
    double PctContribution,
    double BranchLengthScore,
    double Pct,
    bool PctIsNa,
    double ContextScorePartial,
    double? ContextScore,
    IReadOnlyList<string> OmittedFeatures);

/// <summary>Result of score_target_site_context_plus_plus.</summary>
public record ScoreTargetSiteContextPlusPlusResult(ContextPlusPlusScoreDto Score);

/// <summary>Result of compute_ta_3utr: the site count N and TA_3UTR = log10(N) (0 when N = 0).</summary>
public record ComputeTa3UtrResult(long SiteCount, double Ta, int UtrCount);

/// <summary>One seed-match site of a TargetScan 3'UTR alignment (1-based coordinates, as targetscan_70.pl).</summary>
public record TargetScanAlignedSiteDto(
    string Species,
    int MsaStart,
    int MsaEnd,
    int UtrStart,
    int UtrEnd,
    string SiteType,
    bool OrfOverlap);

/// <summary>Species of a site group that have a given site type (or a type containing it).</summary>
public record TargetScanSiteTypeSpeciesDto(string SiteType, IReadOnlyList<string> Species);

/// <summary>A TargetScan site group: overlapping seed-match sites across species.</summary>
public record TargetScanSiteGroupDto(
    int GroupNumber,
    string GroupType,
    IReadOnlyList<string> SiteTypes,
    IReadOnlyList<string> Species,
    IReadOnlyList<TargetScanAlignedSiteDto> Sites,
    IReadOnlyList<TargetScanSiteTypeSpeciesDto> SpeciesBySiteType);

/// <summary>Result of find_targetscan_site_groups.</summary>
public record FindTargetScanSiteGroupsResult(IReadOnlyList<TargetScanSiteGroupDto> Groups);

/// <summary>One site with TargetScan branch length, PCT (null = NA) and conservation call.</summary>
public record TargetScanSiteConservationDto(
    TargetScanAlignedSiteDto Site,
    int GroupNumber,
    IReadOnlyList<string> SpeciesWithSite,
    double BranchLength,
    double? Pct,
    bool Conserved);

/// <summary>Result of score_targetscan_conservation. <c>MedianBranchLength</c> is null when the bin was supplied by the caller.</summary>
public record ScoreTargetScanConservationResult(
    int UtrBin,
    double? MedianBranchLength,
    IReadOnlyList<TargetScanSiteGroupDto> Groups,
    IReadOnlyList<TargetScanSiteConservationDto> Sites);

/// <summary>Result of analyze_target_context.</summary>
public record AnalyzeTargetContextResult(
    double AuContent,
    bool NearStart,
    bool NearEnd,
    double ContextScore);

/// <summary>Result of site_accessibility.</summary>
public record SiteAccessibilityResult(double Accessibility);

/// <summary>Result of group_by_seed_family.</summary>
public record GroupBySeedFamilyResult(IReadOnlyList<SeedFamilyDto> Families);

/// <summary>Result of find_similar_mirnas.</summary>
public record FindSimilarMiRnasResult(IReadOnlyList<MiRnaDto> Matches);

/// <summary>Result of generate_seed_variants.</summary>
public record GenerateSeedVariantsResult(IReadOnlyList<string> Variants);

// ================================
// SpliceSitePredictor — shared DTOs
// ================================

/// <summary>Predicted splice site (donor, acceptor, branch point, or U12 variant).</summary>
public record SpliceSiteDto(
    int Position,
    string Type,
    string Motif,
    double Score,
    double Confidence);

/// <summary>Predicted intron with its flanking splice sites and optional branch point.</summary>
public record IntronDto(
    int Start,
    int End,
    int Length,
    SpliceSiteDto DonorSite,
    SpliceSiteDto AcceptorSite,
    SpliceSiteDto? BranchPoint,
    string Sequence,
    string Type,
    double Score);

/// <summary>Predicted exon segment.</summary>
public record ExonDto(
    int Start,
    int End,
    int Length,
    string Type,
    int? Phase,
    string Sequence);

/// <summary>Candidate alternative-splicing event.</summary>
public record AlternativeSplicingEventDto(
    string Type,
    int Position,
    string Description);

// ================================
// SpliceSitePredictor — tool result wrappers
// ================================

/// <summary>Result of find_donor_sites.</summary>
public record FindDonorSitesResult(IReadOnlyList<SpliceSiteDto> Sites);

/// <summary>Result of find_acceptor_sites.</summary>
public record FindAcceptorSitesResult(IReadOnlyList<SpliceSiteDto> Sites);

/// <summary>Result of find_branch_points.</summary>
public record FindBranchPointsResult(IReadOnlyList<SpliceSiteDto> Sites);

/// <summary>Result of find_acceptor_branch_point.</summary>
public record FindAcceptorBranchPointResult(
    bool Found,
    int BranchPointPosition,
    int DistanceFromAg,
    string Motif,
    double Score,
    double PolypyrimidineTractFraction);

/// <summary>Result of predict_introns.</summary>
public record PredictIntronsResult(IReadOnlyList<IntronDto> Introns);

/// <summary>Result of predict_gene_structure.</summary>
public record PredictGeneStructureResult(
    IReadOnlyList<ExonDto> Exons,
    IReadOnlyList<IntronDto> Introns,
    string SplicedSequence,
    double OverallScore,
    int? CdsStart = null,
    string? CodingSequence = null,
    double? IntronScore = null);

/// <summary>Result of detect_alternative_splicing.</summary>
public record DetectAlternativeSplicingResult(IReadOnlyList<AlternativeSplicingEventDto> Events);

/// <summary>Result of find_retained_intron_candidates.</summary>
public record FindRetainedIntronCandidatesResult(IReadOnlyList<IntronDto> Introns);

/// <summary>Result of maxent_score.</summary>
public record MaxEntScoreResult(double Score);

/// <summary>Result of is_within_coding_region.</summary>
public record IsWithinCodingRegionResult(bool IsCoding);

// ================================
// StructuralVariantAnalyzer — shared DTOs
// ================================

/// <summary>A structural variant call.</summary>
public record StructuralVariantDto(
    string Id,
    string Chromosome,
    int Start,
    int End,
    string Type,
    int Length,
    double Quality,
    int SupportingReads,
    string? InsertedSequence)
{
    /// <summary>Chromosome of the second breakend of an interchromosomal event; null otherwise.</summary>
    public string? Chromosome2 { get; init; }

    /// <summary>BreakDancer size estimate (mean |insert| minus library mean) of a paired-end call.</summary>
    public int? SizeEstimate { get; init; }
}

/// <summary>Support and copy number of one library (or BAM file) in a paired-end call.</summary>
public record LibrarySupportDto(string Library, int SupportingPairs, double? CopyNumber);

/// <summary>A detect_svs call: the structural variant with BreakDancer's library, copy-number and AF columns.</summary>
public record DetectedSvDto(
    string Id,
    string Chromosome,
    int Start,
    int End,
    string Type,
    int Length,
    double Quality,
    int SupportingReads,
    string? InsertedSequence)
    : StructuralVariantDto(Id, Chromosome, Start, End, Type, Length, Quality, SupportingReads, InsertedSequence)
{
    /// <summary>Supporting pairs and copy number per library (or BAM file), ordered by name.</summary>
    public IReadOnlyList<LibrarySupportDto> Libraries { get; init; } = Array.Empty<LibrarySupportDto>();

    /// <summary>BreakDancer allele frequency (-h); null when undefined.</summary>
    public double? AlleleFrequency { get; init; }
}

/// <summary>A mapped read pair with optional per-mate mapping qualities (detect_svs input).</summary>
public record PairedEndReadPairDto(
    string ReadId,
    string Chr1,
    int Pos1,
    char Strand1,
    string Chr2,
    int Pos2,
    char Strand2,
    int InsertSize,
    int? Mapq1 = null,
    int? Mapq2 = null);

/// <summary>One paired-end library (detect_svs input).</summary>
public record PairedEndLibraryDto(
    IReadOnlyList<PairedEndReadPairDto> ReadPairs,
    int MeanInsertSize = 400,
    int InsertSizeStdDev = 50,
    bool MatePair = false,
    string? Name = null,
    string? BamFile = null,
    int? MinMappingQuality = null);

/// <summary>A breakpoint joining two genomic loci.</summary>
public record BreakpointDto(
    string Chromosome1,
    int Position1,
    char Strand1,
    string Chromosome2,
    int Position2,
    char Strand2,
    int SupportingReads,
    double Quality)
{
    /// <summary>SV type implied by the breakend orientations; null for a one-sided junction.</summary>
    public string? Type { get; init; }

    /// <summary>Mean inserted length of a split-read insertion call, otherwise null.</summary>
    public int? InsertionLength { get; init; }
}

/// <summary>A copy-number segment.</summary>
public record CopyNumberSegmentDto(
    string Chromosome,
    int Start,
    int End,
    double LogRatio,
    int CopyNumber,
    double BAlleleFrequency,
    int ProbeCount)
{
    /// <summary>segments.p() estimate of the change point after this segment (segment_copy_number with segmentPValues).</summary>
    public SegmentChangePointDto? ChangePoint { get; init; }
}

/// <summary>Change point after a segment (DNAcopy segments.p); statistic / p-value are null when undefined.</summary>
public record SegmentChangePointDto(double? Statistic, double? PValue, int LowerPosition, int UpperPosition);

/// <summary>A read-pair signature (potentially discordant).</summary>
public record ReadPairSignatureDto(
    string ReadId,
    string Chromosome1,
    int Position1,
    char Strand1,
    string Chromosome2,
    int Position2,
    char Strand2,
    int InsertSize,
    bool IsDiscordant);

/// <summary>A split-read alignment record.</summary>
public record SplitReadDto(
    string ReadId,
    string Chromosome,
    int PrimaryPosition,
    int SupplementaryPosition,
    int ClipLength,
    string ClippedSequence)
{
    /// <summary>Clipped end of the alignment: "Left", "Right" or "Unknown" (default).</summary>
    public string ClipSide { get; init; } = "Unknown";
}

/// <summary>SAM fields of one alignment record (primary, supplementary or secondary).</summary>
public record SamAlignmentInputDto(
    string ReadName,
    int Flag,
    string Chromosome,
    int Position,
    int MappingQuality,
    string Cigar,
    string? Sequence = null);

/// <summary>A SAM alignment record of a read pair, with its mate fields.</summary>
public record PairedSamAlignmentInputDto(
    string ReadName,
    int Flag,
    string Chromosome,
    int Position,
    int MappingQuality,
    string Cigar,
    string Sequence,
    string MateChromosome = "*",
    int MatePosition = 0,
    int TemplateLength = 0);

/// <summary>Insert-size statistics of a paired-end library (DELLY).</summary>
public record SvLibraryInputDto(int ReadLength, int MedianInsertSize, int InsertSizeMad);

/// <summary>One record of DELLY's short-read calling and genotyping of a sample.</summary>
public record CalledSvDto(
    BreakpointDto Breakpoint,
    bool Precise,
    int End,
    string Filter,
    int PairedEndSupport,
    int PairedEndMapQuality,
    int SplitReadSupport,
    int SplitReadMapQuality,
    int CiPosLow,
    int CiPosHigh,
    int CiEndLow,
    int CiEndHigh,
    int InsertionLength,
    int HomologyLength,
    double AlignmentQuality,
    string? Consensus,
    int ConsensusBreakpoint,
    string ReferenceAllele,
    string AlternateAllele,
    string Genotype,
    IReadOnlyList<int>? PhredLikelihoods,
    int GenotypeQuality,
    string GenotypeFilter,
    int ReferencePairs,
    int VariantPairs,
    int ReferenceJunctionReads,
    int VariantJunctionReads,
    int LeftReadCount,
    int ReadCount,
    int RightReadCount,
    int CopyNumber);

/// <summary>Result of <c>call_structural_variants</c>.</summary>
public record CallStructuralVariantsResult(IReadOnlyList<CalledSvDto> Calls);

/// <summary>Consensus-assembly details of one split-read breakpoint (DELLY).</summary>
public record SplitReadAssemblyDto(
    int HomologyLength,
    int InsertionLength,
    int ConfidenceInterval,
    double AlignmentQuality,
    string Consensus,
    int ConsensusBreakpoint,
    string? ReferenceAllele,
    string? AlternateAllele);

/// <summary>SV annotation against gene/exon models.</summary>
public record SvAnnotationDto(
    string SvId,
    IReadOnlyList<string> AffectedGenes,
    IReadOnlyList<string> AffectedExons,
    string FunctionalImpact,
    double PopulationFrequency,
    bool IsPathogenic)
{
    /// <summary>VEP (Sequence Ontology) consequence terms, most severe first.</summary>
    public IReadOnlyList<string> Consequences { get; init; } = Array.Empty<string>();
}

// ================================
// StructuralVariantAnalyzer — input DTOs
// ================================

/// <summary>A read-pair input for discordant-pair detection.</summary>
public record ReadPairInputDto(
    string ReadId,
    string Chr1,
    int Pos1,
    char Strand1,
    string Chr2,
    int Pos2,
    char Strand2,
    int InsertSize);

/// <summary>An alignment record (CIGAR + sequence) for split-read detection.</summary>
public record AlignmentInputDto(
    string ReadId,
    string Chromosome,
    int Position,
    string Cigar,
    string Sequence);

/// <summary>A copy-number probe observation.</summary>
public record CopyNumberProbeDto(
    string Chromosome,
    int Position,
    double LogRatio,
    double Baf);

/// <summary>An exon interval (used by SV gene-overlap input).</summary>
public record SvExonIntervalDto(int Start, int End);

/// <summary>
/// A gene model (one transcript) used for SV functional annotation. Without <c>CdsStart</c> / <c>CdsEnd</c> it is
/// treated as non-coding; <c>Strand</c> defaults to '+'.
/// </summary>
public record SvGeneInputDto(
    string GeneId,
    string Chromosome,
    int Start,
    int End,
    IReadOnlyList<SvExonIntervalDto> Exons,
    char Strand = '+',
    int? CdsStart = null,
    int? CdsEnd = null,
    int CdsPhase = 0,
    bool CdsStartNotFound = false,
    bool CdsEndNotFound = false,
    string? Biotype = null,
    IReadOnlyList<SvExonIntervalDto>? MatureMirnaRegions = null);

// ================================
// StructuralVariantAnalyzer — tool result wrappers
// ================================

/// <summary>Result of find_discordant_pairs.</summary>
public record FindDiscordantPairsResult(IReadOnlyList<ReadPairSignatureDto> Pairs);

/// <summary>Result of cluster_discordant_pairs.</summary>
public record ClusterDiscordantPairsResult(IReadOnlyList<StructuralVariantDto> Variants);

/// <summary>Result of detect_svs.</summary>
public record DetectSvsResult(IReadOnlyList<DetectedSvDto> Variants);

/// <summary>One scored substitution of predict_sift.</summary>
public record SiftPredictionDto(
    string Substitution,
    int Position,
    double Score,
    string Prediction,
    double MedianSequenceInformation,
    int SequencesAtPosition,
    int TotalSequences,
    bool ReferenceResidueWarning);

/// <summary>Result of predict_sift.</summary>
public record PredictSiftResult(int TotalSequences, IReadOnlyList<SiftPredictionDto> Predictions);

/// <summary>Result of find_split_reads.</summary>
public record FindSplitReadsResult(IReadOnlyList<SplitReadDto> Reads);

/// <summary>Result of cluster_split_reads.</summary>
public record ClusterSplitReadsResult(IReadOnlyList<BreakpointDto> Breakpoints);

/// <summary>Result of find_split_read_breakpoints.</summary>
public record FindSplitReadBreakpointsResult(IReadOnlyList<BreakpointDto> Breakpoints)
{
    /// <summary>Assembly details, one per breakpoint in the same order; null without reference sequences.</summary>
    public IReadOnlyList<SplitReadAssemblyDto>? Assemblies { get; init; }
}

/// <summary>Result of segment_copy_number.</summary>
public record SegmentCopyNumberResult(IReadOnlyList<CopyNumberSegmentDto> Segments);

/// <summary>Result of identify_cnvs.</summary>
public record IdentifyCnvsResult(IReadOnlyList<StructuralVariantDto> Variants);

/// <summary>Result of merge_overlapping_svs.</summary>
public record MergeOverlappingSvsResult(IReadOnlyList<StructuralVariantDto> Merged);

/// <summary>Result of filter_svs.</summary>
public record FilterSvsResult(IReadOnlyList<StructuralVariantDto> Variants);

/// <summary>Result of annotate_svs.</summary>
public record AnnotateSvsResult(IReadOnlyList<SvAnnotationDto> Annotations);

/// <summary>Result of genotype_sv.</summary>
public record GenotypeSvResult(string Genotype, double Quality);

/// <summary>Result of assemble_breakpoint_sequence.</summary>
public record AssembleBreakpointSequenceResult(string? Sequence);

/// <summary>Result of find_microhomology.</summary>
public record FindMicrohomologyResult(int MicrohomologyLength, string Sequence);

// ================================
// TranscriptomeAnalyzer — shared / input DTOs
// ================================

/// <summary>Raw count input for TPM/FPKM quantification; <c>EffectiveLength</c> replaces <c>Length</c> in the formulas when given.</summary>
public record GeneCountInputDto(string GeneId, double RawCount, int Length, double? EffectiveLength = null);

/// <summary>Per-gene expression record (TPM, FPKM, raw count, length).</summary>
public record GeneExpressionDto(
    string GeneId,
    double RawCount,
    double Tpm,
    double Fpkm,
    int Length);

/// <summary>One row of a differential-expression input matrix.</summary>
public record DiffExprInputDto(
    string GeneId,
    IReadOnlyList<double> Group1,
    IReadOnlyList<double> Group2);

/// <summary>Differential-expression result for a single gene.</summary>
public record DifferentialExpressionDto(
    string GeneId,
    [property: System.Text.Json.Serialization.JsonNumberHandling(System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals)] double Log2FoldChange,
    [property: System.Text.Json.Serialization.JsonNumberHandling(System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals)] double PValue,
    [property: System.Text.Json.Serialization.JsonNumberHandling(System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals)] double AdjustedPValue,
    bool IsSignificant,
    string Regulation);

/// <summary>Pathway / gene-set definition for ORA.</summary>
public record PathwayInputDto(
    string PathwayId,
    string PathwayName,
    IReadOnlyList<string> Genes);

/// <summary>Gene-set / pathway enrichment result.</summary>
public record EnrichmentResultDto(
    string PathwayId,
    string PathwayName,
    int GenesInPathway,
    int OverlappingGenes,
    double EnrichmentScore,
    double PValue,
    IReadOnlyList<string> Genes,
    double AdjustedPValue);

/// <summary>Inclusion/skipping read counts for a candidate skipped exon.</summary>
public record SkippedExonInputDto(
    string GeneId,
    int ExonStart,
    int ExonEnd,
    double InclusionReads,
    double SkippingReads,
    double InclusionEffectiveLength = 0,
    double SkippingEffectiveLength = 0);

/// <summary>Two-condition PSI input for differential splicing.</summary>
public record SplicingComparisonInputDto(
    string GeneId,
    int Start,
    int End,
    double PsiCondition1,
    double PsiCondition2);

/// <summary>Splicing event with PSI / delta-PSI.</summary>
public record SplicingEventDto(
    string GeneId,
    string EventType,
    int Start,
    int End,
    double InclusionLevel,
    double DeltaPsi);

/// <summary>Exon coordinate range used by transcript isoforms.</summary>
public record ExonRangeDto(int Start, int End);

/// <summary>Transcript isoform descriptor.</summary>
public record TranscriptIsoformDto(
    string TranscriptId,
    string GeneId,
    int Length,
    int ExonCount,
    double Expression,
    bool IsProteinCoding,
    IReadOnlyList<ExonRangeDto> Exons);

/// <summary>Dominant isoform per gene with its dominance ratio.</summary>
public record DominantIsoformDto(
    string GeneId,
    TranscriptIsoformDto DominantIsoform,
    double DominanceRatio);

/// <summary>Per-isoform expression in two conditions for switching analysis.</summary>
public record IsoformExpressionInputDto(
    TranscriptIsoformDto Isoform,
    double Expression1,
    double Expression2);

/// <summary>Detected isoform-usage switch between two conditions.</summary>
public record IsoformSwitchDto(
    string GeneId,
    string TranscriptId1,
    string TranscriptId2,
    double SwitchScore);

/// <summary>Gene expression profile across samples / conditions.</summary>
public record GeneProfileInputDto(
    string GeneId,
    IReadOnlyList<double> Expression);

/// <summary>Edge of a co-expression network.</summary>
public record CoExpressionEdgeDto(string Gene1, string Gene2, double Correlation);

/// <summary>Co-expression cluster of genes.</summary>
public record CoExpressionClusterDto(
    int ClusterId,
    IReadOnlyList<string> Genes,
    double MeanCorrelation,
    string RepresentativeGene,
    IReadOnlyList<string> EnrichedFunctions);

/// <summary>Per-sample expression vector for PCA.</summary>
public record SampleExpressionInputDto(
    string SampleId,
    IReadOnlyList<double> Expression);

/// <summary>Sample projection on the first two principal components.</summary>
public record PcaPointDto(string SampleId, double Pc1, double Pc2);

// ================================
// TranscriptomeAnalyzer — tool result wrappers
// ================================

/// <summary>Result of calculate_tpm.</summary>
public record CalculateTpmResult(IReadOnlyList<GeneExpressionDto> Expressions);

/// <summary>Result of quantile_normalize.</summary>
public record QuantileNormalizeResult(IReadOnlyList<IReadOnlyList<double>> Normalized);

/// <summary>Result of log2_transform.</summary>
public record Log2TransformResult(
    [property: System.Text.Json.Serialization.JsonNumberHandling(System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals)] IReadOnlyList<double> Transformed);

/// <summary>Result of differential_expression.</summary>
public record DifferentialExpressionResult(IReadOnlyList<DifferentialExpressionDto> Results);

/// <summary>Result of over_representation_analysis.</summary>
public record OverRepresentationAnalysisResult(IReadOnlyList<EnrichmentResultDto> Results);

/// <summary>Result of enrichment_score; the optional values are null without permutations.</summary>
public record EnrichmentScoreResult(
    double Score,
    [property: System.Text.Json.Serialization.JsonNumberHandling(System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals)] double? NormalizedScore = null,
    double? PValue = null,
    IReadOnlyList<string>? LeadingEdge = null);

/// <summary>Result of find_skipped_exon_events.</summary>
public record FindSkippedExonEventsResult(IReadOnlyList<SplicingEventDto> Events);

/// <summary>Result of detect_differential_splicing.</summary>
public record DetectDifferentialSplicingResult(IReadOnlyList<SplicingEventDto> Events);

/// <summary>Result of find_dominant_isoforms.</summary>
public record FindDominantIsoformsResult(IReadOnlyList<DominantIsoformDto> Dominants);

/// <summary>Result of detect_isoform_switching.</summary>
public record DetectIsoformSwitchingResult(IReadOnlyList<IsoformSwitchDto> Switches);

/// <summary>Result of pearson_correlation.</summary>
public record PearsonCorrelationResult(double Correlation);

/// <summary>Result of build_coexpression_network.</summary>
public record BuildCoexpressionNetworkResult(IReadOnlyList<CoExpressionEdgeDto> Edges);

/// <summary>Result of cluster_genes_by_expression.</summary>
public record ClusterGenesByExpressionResult(IReadOnlyList<CoExpressionClusterDto> Clusters);

/// <summary>Result of rnaseq_quality_metrics.</summary>
public record RnaseqQualityMetricsResult(
    double MappingRate,
    double ExonicRate,
    double RRnaRate,
    int DetectedGenes);

/// <summary>Result of perform_pca.</summary>
public record PerformPcaResult(IReadOnlyList<PcaPointDto> Points, IReadOnlyList<double> ExplainedVarianceRatio);

/// <summary>Result of assign_targetscan_utr_bin: bin 1-10, the median per-position branch length (null when the reference row has no nucleotide) and the 10 bin lower bounds (bundled generic tree).</summary>
public record AssignTargetScanUtrBinResult(int Bin, double? MedianBranchLength, IReadOnlyList<double> BinThresholds);

/// <summary>Result of compute_branch_length_score: Friedman 2009 branch-length score (4 decimals) and the tree source used.</summary>
public record ComputeBranchLengthScoreResult(double BranchLengthScore, string TreeSource);

/// <summary>Result of pct_from_branch_length. <c>Pct</c> is null (TargetScan "NA") when the seed has no bundled PCT family row; <c>Parameters</c> are the sigmoid row used (null when none).</summary>
public record PctFromBranchLengthResult(double? Pct, bool IsNa, PctSigmoidParametersDto? Parameters);

/// <summary>Result of is_conserved_by_branch_length: TargetScan "Conserved" call and the threshold applied (null for site types that are never conserved).</summary>
public record IsConservedByBranchLengthResult(bool Conserved, double? Threshold);

/// <summary>Result of get_targetscan_parameters: PCT family membership, PCT sigmoid row for the site type, and the bundled TA / SPS row.</summary>
public record GetTargetScanParametersResult(
    string SeedRegion,
    bool IsPctSeedFamily,
    PctSigmoidParametersDto? PctParameters,
    bool HasTaSps,
    double? Ta,
    double? Sps);

/// <summary>Result of count_targetscan_orf_8mer_sites: ORF8m of targetscan_count_8mers.pl.</summary>
public record CountTargetScanOrf8merSitesResult(int Count);
