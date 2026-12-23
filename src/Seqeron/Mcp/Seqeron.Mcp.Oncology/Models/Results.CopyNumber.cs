namespace Seqeron.Mcp.Oncology.Tools;

// ================================
// Copy-number calls (ONCO-CNA-001)
// ================================

/// <summary>Result of log2_ratio_to_copy_number. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="AbsoluteCopyNumber">Absolute copy number on a continuous scale.</param>
public record Log2RatioToCopyNumberResult(double AbsoluteCopyNumber);

/// <summary>Result of call_copy_number. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IntegerCopyNumber">Integer copy number of the segment.</param>
public record CallCopyNumberResult(int IntegerCopyNumber);

/// <summary>One classified copy-number observation. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Log2Ratio">The log2 ratio that was classified.</param>
/// <param name="AbsoluteCopyNumber">Absolute copy number on a continuous scale.</param>
/// <param name="IntegerCopyNumber">Integer copy number of the segment.</param>
/// <param name="State">Copy-number state name: DeepDeletion, Loss, Neutral, Gain or Amplification.</param>
public record CopyNumberCallItem(
    double Log2Ratio,
    double AbsoluteCopyNumber,
    int IntegerCopyNumber,
    string State);

/// <summary>Result of classify_copy_numbers. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Calls">One call per input log2 ratio, in input order.</param>
public record ClassifyCopyNumbersResult(IReadOnlyList<CopyNumberCallItem> Calls);

// ================================
// Focal amplification and deletion (ONCO-CNA-001, ONCO-CNA-002)
// ================================

/// <summary>
/// A copy-number segment positioned on a chromosome arm. Mirrors
/// <c>OncologyAnalyzer.CopyNumberArmSegment</c> (Mermel et al. 2011, Genome Biology 12(4):R41, GISTIC2).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Arm">Chromosome arm the segment falls on, e.g. 17q.</param>
/// <param name="Start">Start coordinate of the segment.</param>
/// <param name="End">End coordinate of the segment (&gt; Start).</param>
/// <param name="ArmLength">Length of the arm the segment falls on (&gt; 0).</param>
/// <param name="Log2Ratio">Mean log2 copy-ratio of the segment (finite).</param>
/// <param name="MarkerCount">Markers inside the segment, or null when unknown.</param>
/// <param name="ArmMarkerCount">Markers on the whole arm (&gt; 0), or null when unknown.</param>
public record CopyNumberArmSegmentItem(
    string Arm,
    long Start,
    long End,
    long ArmLength,
    double Log2Ratio,
    int? MarkerCount = null,
    int? ArmMarkerCount = null);

/// <summary>Result of is_focal_amplification. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IsFocalAmplification">Whether the segment is a focal amplification under GISTIC2.</param>
public record IsFocalAmplificationResult(bool IsFocalAmplification);

/// <summary>
/// Result of the tools that return a subset of their input segments
/// (<c>detect_focal_amplifications</c>, <c>detect_homozygous_deletions</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Segments">The retained segments, in input order.</param>
public record CopyNumberArmSegmentsResult(IReadOnlyList<CopyNumberArmSegmentItem> Segments);

/// <summary>Result of is_homozygous_deletion. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="IsHomozygousDeletion">Whether the segment is a homozygous (deep) deletion.</param>
public record IsHomozygousDeletionResult(bool IsHomozygousDeletion);

/// <summary>
/// A genomic region of a copy-number event. Mirrors <c>OncologyAnalyzer.CopyNumberRegion</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome the region falls on, e.g. 17 (no arm letter).</param>
/// <param name="Start">Start coordinate of the region.</param>
/// <param name="End">End coordinate of the region (&gt; Start).</param>
public record CopyNumberRegionItem(string Chromosome, long Start, long End);

/// <summary>
/// One gene of a coordinate panel. Mirrors <c>OncologyAnalyzer.GeneLocus</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Symbol">HGNC gene symbol.</param>
/// <param name="Chromosome">Chromosome the gene falls on.</param>
/// <param name="Start">Start coordinate of the gene.</param>
/// <param name="End">End coordinate of the gene (&gt; Start).</param>
public record GeneLocusItem(string Symbol, string Chromosome, long Start, long End);

/// <summary>
/// Result of the four tools that report the genes a copy-number event covers
/// (<c>identify_amplified_oncogenes_by_arm</c>, <c>identify_amplified_oncogenes_by_region</c>,
/// <c>identify_deleted_tumor_suppressors_by_arm</c>, <c>identify_deleted_tumor_suppressors_by_region</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Genes">The gene symbols, de-duplicated and ordered as the library reports them.</param>
public record GeneSymbolsResult(IReadOnlyList<string> Genes);

// ================================
// Ziggurat deconstruction (ONCO-CNA-002)
// ================================

/// <summary>
/// The marker layout of one chromosome. Mirrors <c>OncologyAnalyzer.ZigguratChromosome</c>
/// (Mermel et al. 2011, GISTIC2 <c>deconstruct_sample.m</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome identifier.</param>
/// <param name="PArmMarkerCount">Markers on the p arm (&gt;= 0).</param>
/// <param name="QArmMarkerCount">Markers on the q arm (&gt;= 0).</param>
public record ZigguratChromosomeItem(string Chromosome, int PArmMarkerCount, int QArmMarkerCount);

/// <summary>
/// One marker-indexed copy-number segment of a sample. Mirrors
/// <c>OncologyAnalyzer.ZigguratSegment</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome the segment falls on.</param>
/// <param name="StartMarker">1-based index of the first marker of the segment.</param>
/// <param name="EndMarker">1-based index of the last marker (&gt;= StartMarker).</param>
/// <param name="Value">Segment value: a log2 ratio, or a copy-number level when inputIsLog2 is false.</param>
public record ZigguratSegmentItem(string Chromosome, int StartMarker, int EndMarker, double Value);

/// <summary>
/// One ziggurat event. Mirrors <c>OncologyAnalyzer.ZigguratEvent</c>
/// (GISTIC2 <c>ziggurat_deconstruction</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Type">Event type name: Amplification, Deletion, AmplificationOverDeletion or DeletionOverAmplification.</param>
/// <param name="Sample">0-based index of the sample the event belongs to.</param>
/// <param name="Chromosome">Chromosome the event falls on.</param>
/// <param name="StartMarker">1-based index of the first marker of the event.</param>
/// <param name="EndMarker">1-based index of the last marker of the event.</param>
/// <param name="Amplitude">Signed step height of the event.</param>
/// <param name="StartLevel">Copy-number level the step starts from.</param>
/// <param name="EndLevel">Copy-number level the step reaches.</param>
/// <param name="ArmFraction">Share of the arm's markers the event covers, in [0, 1].</param>
/// <param name="Score">GISTIC2 event score.</param>
/// <param name="ArmLevel">Broad arm level assigned to the event, or 0 when none is.</param>
public record ZigguratEventItem(
    string Type,
    int Sample,
    string Chromosome,
    int StartMarker,
    int EndMarker,
    double Amplitude,
    double StartLevel,
    double EndLevel,
    double ArmFraction,
    double Score,
    double ArmLevel);

/// <summary>
/// A ziggurat deconstruction of a cohort: result of deconstruct_ziggurat and input of
/// detect_focal_amplification_events (Evidence rule 6: JSON in, JSON out).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Events">Every event of every sample, in the library's order.</param>
/// <param name="SegmentCounts">Segments retained per sample, in sample order.</param>
public record ZigguratDeconstructionItem(
    IReadOnlyList<ZigguratEventItem> Events,
    IReadOnlyList<int> SegmentCounts)
{
    /// <summary>0-based indices of the samples dropped for exceeding the segment ceiling.</summary>
    public IReadOnlyList<int> RemovedSamples { get; init; } = [];
}

/// <summary>Result of detect_focal_amplification_events. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Events">The focal amplification events, in the library's order.</param>
public record ZigguratEventsResult(IReadOnlyList<ZigguratEventItem> Events);

// ================================
// Reference-genome tables (ONCO-CNA-001)
// ================================

/// <summary>Result of autosome_lengths. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Lengths">Length of chromosomes 1 to 22, in chromosome order.</param>
public record AutosomeLengthsResult(IReadOnlyList<long> Lengths);

/// <summary>Result of autosomal_genome_length. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Length">Summed length of chromosomes 1 to 22.</param>
public record AutosomalGenomeLengthResult(long Length);

/// <summary>
/// The arm lengths of one chromosome. Mirrors <c>OncologyAnalyzer.ChromosomeArms</c>, with its two computed
/// properties made explicit.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Chromosome identifier.</param>
/// <param name="CentromereStart">Start of the centromere (the end of the p-arm sequence).</param>
/// <param name="PArmEnd">Centromere midpoint, which is where the p arm is taken to end.</param>
/// <param name="CentromereEnd">End of the centromere (the start of the q-arm sequence).</param>
/// <param name="Length">Length of the whole chromosome.</param>
/// <param name="PArmLength">Length of the p arm, i.e. PArmEnd.</param>
/// <param name="QArmLength">Length of the q arm, i.e. Length - PArmEnd.</param>
public record ChromosomeArmsItem(
    string Chromosome,
    long CentromereStart,
    long PArmEnd,
    long CentromereEnd,
    long Length,
    long PArmLength,
    long QArmLength);

/// <summary>Result of chromosome_arm_lengths. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="Arms">One entry per autosome plus X and Y, in chromosome order.</param>
public record ChromosomeArmLengthsResult(IReadOnlyList<ChromosomeArmsItem> Arms);
