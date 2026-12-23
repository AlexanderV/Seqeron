using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Copy-number calls, focal amplifications, homozygous deletions and the reference-genome length tables.
/// Bindings over <c>OncologyAnalyzer.CopyNumberPloidy.cs</c> (units ONCO-CNA-001 and ONCO-CNA-002).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region Copy-number calls (ONCO-CNA-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.Log2RatioToCopyNumber(double, double)</c> and its purity overload
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CopyNumberPloidy.cs</c>):
    /// CN = ploidy * 2^log2, and with purity CN = (ploidy * 2^log2 - 2 * (1 - purity)) / purity
    /// (Van Loo et al. 2010, PNAS 107(39):16910-16915, ASCAT; CNVkit <c>_log2_ratio_to_absolute</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="log2Ratio">Mean log2 copy-ratio of the segment.</param>
    /// <param name="ploidy">Reference ploidy of the sample.</param>
    /// <param name="purity">Optional tumour purity, which corrects for normal-cell contamination.</param>
    /// <returns>The absolute copy number.</returns>
    [McpServerTool(Name = "log2_ratio_to_copy_number", Title = "Oncology — Log2 Ratio to Copy Number", ReadOnly = true, OpenWorld = false)]
    [Description("Convert a segment's mean log2 copy-ratio to an absolute copy number: ploidy x 2^log2, and with a tumour purity the normal-cell-corrected (ploidy x 2^log2 - 2 x (1 - purity)) / purity (Van Loo et al. 2010, PNAS 107(39):16910-16915; CNVkit)." + ResearchGrade)]
    public static Log2RatioToCopyNumberResult Log2RatioToCopyNumber(
        [Description("Mean log2 copy-ratio of the segment (finite).")] double log2Ratio,
        [Description("Reference ploidy of the sample (> 0); library default 2.0.")] double ploidy = OncologyAnalyzer.DiploidReferencePloidy,
        [Description("Optional tumour purity in (0, 1]; omit for the uncorrected conversion.")] double? purity = null)
        => new(purity is double tumorPurity
            ? OncologyAnalyzer.Log2RatioToCopyNumber(log2Ratio, ploidy, tumorPurity)
            : OncologyAnalyzer.Log2RatioToCopyNumber(log2Ratio, ploidy));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CallCopyNumber(double, IReadOnlyList&lt;double&gt;?, double)</c> and its purity
    /// overload: the integer copy-number call of a log2 ratio against the CNVkit threshold ladder
    /// (Talevich et al. 2016, PLOS Computational Biology 12(4):e1004873).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="log2Ratio">Mean log2 copy-ratio of the segment.</param>
    /// <param name="thresholds">Ascending log2 thresholds, or null for the CNVkit ladder.</param>
    /// <param name="ploidy">Reference ploidy of the sample.</param>
    /// <param name="purity">Optional tumour purity.</param>
    /// <returns>The integer copy number.</returns>
    [McpServerTool(Name = "call_copy_number", Title = "Oncology — Call Copy Number", ReadOnly = true, OpenWorld = false)]
    [Description("Integer copy-number call of a segment's log2 ratio against an ascending threshold ladder (CNVkit default -1.1, -0.25, 0.2, 0.7 for copy numbers 0, 1, 2, 3, 4+) (Talevich et al. 2016, PLOS Computational Biology 12(4):e1004873)." + ResearchGrade)]
    public static CallCopyNumberResult CallCopyNumber(
        [Description("Mean log2 copy-ratio of the segment (finite).")] double log2Ratio,
        [Description("Ascending log2 thresholds; omit for the CNVkit ladder -1.1, -0.25, 0.2, 0.7.")] double[]? thresholds = null,
        [Description("Reference ploidy of the sample (> 0); library default 2.0.")] double ploidy = OncologyAnalyzer.DiploidReferencePloidy,
        [Description("Optional tumour purity in (0, 1]; omit for the uncorrected call.")] double? purity = null)
    {
        double[]? ladder = thresholds is null ? null : RequireFiniteValues(thresholds, nameof(thresholds));

        return new CallCopyNumberResult(purity is double tumorPurity
            ? OncologyAnalyzer.CallCopyNumber(log2Ratio, ladder, ploidy, tumorPurity)
            : OncologyAnalyzer.CallCopyNumber(log2Ratio, ladder, ploidy));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.ClassifyCopyNumbers(IEnumerable&lt;double&gt;, IReadOnlyList&lt;double&gt;?, double)</c>
    /// and its purity overload: the integer call and the discrete state of every segment
    /// (Talevich et al. 2016, CNVkit).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="log2Ratios">Mean log2 copy-ratios of the segments.</param>
    /// <param name="thresholds">Ascending log2 thresholds, or null for the CNVkit ladder.</param>
    /// <param name="ploidy">Reference ploidy of the sample.</param>
    /// <param name="purity">Optional tumour purity.</param>
    /// <returns>One call per log2 ratio, in input order.</returns>
    [McpServerTool(Name = "classify_copy_numbers", Title = "Oncology — Classify Copy Numbers", ReadOnly = true, OpenWorld = false)]
    [Description("Classify a list of segment log2 ratios: the absolute copy number, the integer call against the threshold ladder and the discrete state (DeepDeletion, Loss, Neutral, Gain, Amplification) of each (Talevich et al. 2016, PLOS Computational Biology 12(4):e1004873)." + ResearchGrade)]
    public static ClassifyCopyNumbersResult ClassifyCopyNumbers(
        [Description("Mean log2 copy-ratios of the segments; every value must be a finite measurement.")] double[] log2Ratios,
        [Description("Ascending log2 thresholds; omit for the CNVkit ladder -1.1, -0.25, 0.2, 0.7.")] double[]? thresholds = null,
        [Description("Reference ploidy of the sample (> 0); library default 2.0.")] double ploidy = OncologyAnalyzer.DiploidReferencePloidy,
        [Description("Optional tumour purity in (0, 1]; omit for the uncorrected calls.")] double? purity = null)
    {
        RequireFiniteValues(log2Ratios, nameof(log2Ratios));
        double[]? ladder = thresholds is null ? null : RequireFiniteValues(thresholds, nameof(thresholds));

        var calls = purity is double tumorPurity
            ? OncologyAnalyzer.ClassifyCopyNumbers(log2Ratios, ladder, ploidy, tumorPurity)
            : OncologyAnalyzer.ClassifyCopyNumbers(log2Ratios, ladder, ploidy);

        var items = new CopyNumberCallItem[calls.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var call = calls[i];
            items[i] = new CopyNumberCallItem(
                call.Log2Ratio, call.AbsoluteCopyNumber, call.IntegerCopyNumber, call.State.ToString());
        }

        return new ClassifyCopyNumbersResult(items);
    }

    #endregion

    #region Focal amplification (ONCO-CNA-001, ONCO-CNA-002)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IsFocalAmplification(in CopyNumberArmSegment, FocalAmplificationThresholds)</c>: a
    /// segment is a focal amplification when its log2 ratio is strictly above the amplification threshold and
    /// it covers strictly less than the broad-length cut-off of its arm
    /// (Mermel et al. 2011, Genome Biology 12(4):R41, GISTIC2 <c>broad_len_cutoff</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segment">The segment to test.</param>
    /// <param name="minLog2Ratio">GISTIC2 amplification threshold t_amp.</param>
    /// <param name="broadLengthCutoff">GISTIC2 broad-length cut-off, as a fraction of the arm.</param>
    /// <returns>Whether the segment is a focal amplification.</returns>
    [McpServerTool(Name = "is_focal_amplification", Title = "Oncology — Is Focal Amplification", ReadOnly = true, OpenWorld = false)]
    [Description("Decide whether one copy-number segment is a FOCAL amplification: its log2 ratio must be strictly above the amplification threshold (GISTIC2 t_amp, default 0.1) and it must cover strictly less than the broad-length cut-off of its chromosome arm (GISTIC2 broad_len_cutoff, default 0.98) (Mermel et al. 2011, Genome Biology 12(4):R41)." + ResearchGrade)]
    public static IsFocalAmplificationResult IsFocalAmplification(
        [Description("The segment with its arm, coordinates, arm length and mean log2 ratio.")] CopyNumberArmSegmentItem segment,
        [Description("GISTIC2 amplification threshold t_amp (finite); library default 0.1.")] double minLog2Ratio = OncologyAnalyzer.DefaultAmplificationLog2Threshold,
        [Description("GISTIC2 broad-length cut-off as a fraction of the arm, in (0, 1]; library default 0.98.")] double broadLengthCutoff = OncologyAnalyzer.DefaultBroadLengthCutoff)
        => new(OncologyAnalyzer.IsFocalAmplification(
            ToCopyNumberArmSegment(segment, nameof(segment)),
            ToFocalAmplificationThresholds(minLog2Ratio, broadLengthCutoff)));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.DetectFocalAmplifications(IEnumerable&lt;CopyNumberArmSegment&gt;, FocalAmplificationThresholds?)</c>:
    /// the focal amplifications of a segmentation (Mermel et al. 2011, GISTIC2).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The segments to screen.</param>
    /// <param name="minLog2Ratio">GISTIC2 amplification threshold t_amp.</param>
    /// <param name="broadLengthCutoff">GISTIC2 broad-length cut-off, as a fraction of the arm.</param>
    /// <returns>The focal amplifications, in input order.</returns>
    [McpServerTool(Name = "detect_focal_amplifications", Title = "Oncology — Detect Focal Amplifications", ReadOnly = true, OpenWorld = false)]
    [Description("Keep the FOCAL amplifications of a copy-number segmentation: the segments whose log2 ratio is strictly above the amplification threshold and that cover strictly less than the broad-length cut-off of their arm, so arm-level gains are excluded (Mermel et al. 2011, Genome Biology 12(4):R41, GISTIC2)." + ResearchGrade)]
    public static CopyNumberArmSegmentsResult DetectFocalAmplifications(
        [Description("The copy-number segments to screen, each with its arm, coordinates, arm length and mean log2 ratio.")] CopyNumberArmSegmentItem[] segments,
        [Description("GISTIC2 amplification threshold t_amp (finite); library default 0.1.")] double minLog2Ratio = OncologyAnalyzer.DefaultAmplificationLog2Threshold,
        [Description("GISTIC2 broad-length cut-off as a fraction of the arm, in (0, 1]; library default 0.98.")] double broadLengthCutoff = OncologyAnalyzer.DefaultBroadLengthCutoff)
        => ToCopyNumberArmSegmentsResult(OncologyAnalyzer.DetectFocalAmplifications(
            ToCopyNumberArmSegments(segments, nameof(segments)),
            ToFocalAmplificationThresholds(minLog2Ratio, broadLengthCutoff)));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IdentifyAmplifiedOncogenes(IEnumerable&lt;CopyNumberArmSegment&gt;)</c>: the
    /// recurrently amplified oncogenes of the arms the segments fall on
    /// (Beroukhim et al. 2010, Nature 463(7283):899-905; Zack et al. 2013, Nature Genetics 45(10):1134-1140).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="amplifications">The amplified segments, positioned by chromosome arm.</param>
    /// <returns>The oncogene symbols of those arms.</returns>
    [McpServerTool(Name = "identify_amplified_oncogenes_by_arm", Title = "Oncology — Identify Amplified Oncogenes by Arm", ReadOnly = true, OpenWorld = false)]
    [Description("Oncogenes of the chromosome arms a set of amplified segments falls on, from the bundled arm-to-oncogene table of the recurrent amplification peaks (Beroukhim et al. 2010, Nature 463(7283):899-905; Zack et al. 2013, Nature Genetics 45(10):1134-1140). This is an arm-level lookup, not a coordinate overlap." + ResearchGrade)]
    public static GeneSymbolsResult IdentifyAmplifiedOncogenesByArm(
        [Description("The amplified segments, each naming the chromosome arm it falls on, e.g. 17q.")] CopyNumberArmSegmentItem[] amplifications)
        => new(OncologyAnalyzer.IdentifyAmplifiedOncogenes(
            ToCopyNumberArmSegments(amplifications, nameof(amplifications))));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IdentifyAmplifiedOncogenes(IEnumerable&lt;CopyNumberRegion&gt;, IReadOnlyList&lt;GeneLocus&gt;?)</c>:
    /// the oncogenes whose coordinates the amplified regions overlap
    /// (gene coordinates from NCBI Gene; Beroukhim et al. 2010; Zack et al. 2013).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="amplifiedRegions">The amplified regions, in reference coordinates.</param>
    /// <param name="genePanel">Optional gene panel replacing the bundled one.</param>
    /// <returns>The oncogene symbols the regions overlap.</returns>
    [McpServerTool(Name = "identify_amplified_oncogenes_by_region", Title = "Oncology — Identify Amplified Oncogenes by Region", ReadOnly = true, OpenWorld = false)]
    [Description("Oncogenes whose reference coordinates the amplified regions OVERLAP, from the bundled oncogene coordinate panel (NCBI Gene coordinates for the recurrent amplification peaks of Beroukhim et al. 2010, Nature 463(7283):899-905 and Zack et al. 2013, Nature Genetics 45(10):1134-1140)." + ResearchGrade)]
    public static GeneSymbolsResult IdentifyAmplifiedOncogenesByRegion(
        [Description("The amplified regions, each with chromosome, start and end in reference coordinates.")] CopyNumberRegionItem[] amplifiedRegions,
        [Description("Optional gene panel that REPLACES the bundled one; omit for the bundled oncogene panel. An empty panel is rejected.")] GeneLocusItem[]? genePanel = null)
        => new(OncologyAnalyzer.IdentifyAmplifiedOncogenes(
            ToCopyNumberRegions(amplifiedRegions, nameof(amplifiedRegions)),
            ToGenePanel(genePanel, nameof(genePanel))));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.DeconstructZiggurat(IReadOnlyList&lt;ZigguratChromosome&gt;, IReadOnlyList&lt;IReadOnlyList&lt;ZigguratSegment&gt;&gt;, ZigguratOptions?)</c>:
    /// the GISTIC2 ziggurat deconstruction, which breaks every sample's segmented profile into nested
    /// amplification and deletion events (Mermel et al. 2011, Genome Biology 12(4):R41,
    /// <c>ziggurat_deconstruction</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="chromosomes">The marker layout of each chromosome.</param>
    /// <param name="samples">One marker-indexed segmentation per sample.</param>
    /// <param name="inputIsLog2">Whether the segment values are log2 ratios.</param>
    /// <param name="cap">Absolute level cap applied before the deconstruction, or null for none.</param>
    /// <param name="iterations">GISTIC2 <c>niters</c>, the number of deconstruction passes.</param>
    /// <param name="maxSegmentsPerSample">Segment ceiling above which a sample is dropped, or null for none.</param>
    /// <returns>The events of every sample, the retained segment counts and the dropped samples.</returns>
    [McpServerTool(Name = "deconstruct_ziggurat", Title = "Oncology — Deconstruct Ziggurat", ReadOnly = true, OpenWorld = false)]
    [Description("GISTIC2 ziggurat deconstruction of a cohort: breaks each sample's marker-indexed copy-number profile into the nested set of amplification and deletion events that build it, each with its amplitude, arm fraction and score (Mermel et al. 2011, Genome Biology 12(4):R41, ziggurat_deconstruction)." + ResearchGrade)]
    public static ZigguratDeconstructionItem DeconstructZiggurat(
        [Description("The marker layout: one entry per chromosome with its p-arm and q-arm marker counts.")] ZigguratChromosomeItem[] chromosomes,
        [Description("One marker-indexed segmentation per sample; the cohort must hold at least one sample.")] ZigguratSegmentItem[][] samples,
        [Description("true reads the segment values as log2 ratios, false as copy-number levels; library default true.")] bool inputIsLog2 = true,
        [Description("Absolute level cap applied before the deconstruction (> 0); library default 1.5. Raise it to cap higher levels; a cap of 0 would flatten every profile and is rejected.")] double? cap = 1.5,
        [Description("GISTIC2 niters, the number of deconstruction passes (>= 1); library default 1.")] int iterations = 1,
        [Description("Segment ceiling above which a sample is dropped (> 0); library default 2500.")] int? maxSegmentsPerSample = OncologyAnalyzer.DefaultMaxSegmentsPerSample)
    {
        ArgumentNullException.ThrowIfNull(chromosomes);
        ArgumentNullException.ThrowIfNull(samples);

        if (samples.Length == 0)
        {
            throw new ArgumentException("The cohort must hold at least one sample.", nameof(samples));
        }

        if (cap is double capValue && !(double.IsFinite(capValue) && capValue > 0.0))
        {
            throw new ArgumentException(
                $"The level cap must be a finite positive value (got {capValue}).", nameof(cap));
        }

        if (iterations < 1)
        {
            throw new ArgumentException(
                $"At least one deconstruction pass is required (got {iterations}).", nameof(iterations));
        }

        if (maxSegmentsPerSample is int ceiling && ceiling < 1)
        {
            throw new ArgumentException(
                $"The segment ceiling must be positive (got {ceiling}).", nameof(maxSegmentsPerSample));
        }

        var layout = new OncologyAnalyzer.ZigguratChromosome[chromosomes.Length];
        for (int i = 0; i < layout.Length; i++)
        {
            ZigguratChromosomeItem chromosome = chromosomes[i];
            RequireNotNull(chromosome, nameof(chromosomes));
            RequireNonNegative(chromosome.PArmMarkerCount, nameof(chromosomes));
            RequireNonNegative(chromosome.QArmMarkerCount, nameof(chromosomes));
            layout[i] = new OncologyAnalyzer.ZigguratChromosome(
                chromosome.Chromosome, chromosome.PArmMarkerCount, chromosome.QArmMarkerCount);
        }

        var cohort = new OncologyAnalyzer.ZigguratSegment[samples.Length][];
        for (int s = 0; s < cohort.Length; s++)
        {
            ZigguratSegmentItem[] sample = samples[s];
            RequireNotNull(sample, nameof(samples));

            var segments = new OncologyAnalyzer.ZigguratSegment[sample.Length];
            for (int i = 0; i < segments.Length; i++)
            {
                ZigguratSegmentItem segment = sample[i];
                RequireNotNull(segment, nameof(samples));
                RequireFinite(segment.Value, nameof(samples));
                segments[i] = new OncologyAnalyzer.ZigguratSegment(
                    segment.Chromosome, segment.StartMarker, segment.EndMarker, segment.Value);
            }

            cohort[s] = segments;
        }

        var deconstruction = OncologyAnalyzer.DeconstructZiggurat(
            layout,
            cohort,
            new OncologyAnalyzer.ZigguratOptions
            {
                InputIsLog2 = inputIsLog2,
                Cap = cap,
                Iterations = iterations,
                MaxSegmentsPerSample = maxSegmentsPerSample,
            });

        return new ZigguratDeconstructionItem(
            ToZigguratEventItems(deconstruction.Events),
            deconstruction.SegmentCounts)
        {
            RemovedSamples = deconstruction.RemovedSamples,
        };
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.DetectFocalAmplificationEvents(ZigguratDeconstruction, FocalAmplificationThresholds?)</c>:
    /// the GISTIC2 event filter, which keeps the amplification events at or above the amplitude threshold
    /// that cover strictly less than the broad-length cut-off of their arm
    /// (Mermel et al. 2011, GISTIC2 <c>reconstruct_genomes.m</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="deconstruction">The ziggurat deconstruction to filter.</param>
    /// <param name="minLog2Ratio">GISTIC2 amplitude threshold t_amp.</param>
    /// <param name="broadLengthCutoff">GISTIC2 broad-length cut-off, as a fraction of the arm.</param>
    /// <returns>The focal amplification events.</returns>
    [McpServerTool(Name = "detect_focal_amplification_events", Title = "Oncology — Detect Focal Amplification Events", ReadOnly = true, OpenWorld = false)]
    [Description("Keep the FOCAL amplification events of a ziggurat deconstruction: an event whose amplitude reaches the threshold (inclusive, GISTIC2 t_amp) and whose arm fraction is strictly below the broad-length cut-off (Mermel et al. 2011, Genome Biology 12(4):R41, reconstruct_genomes.m)." + ResearchGrade)]
    public static ZigguratEventsResult DetectFocalAmplificationEvents(
        [Description("A ziggurat deconstruction, e.g. the result of deconstruct_ziggurat.")] ZigguratDeconstructionItem deconstruction,
        [Description("GISTIC2 amplitude threshold t_amp (finite); library default 0.1.")] double minLog2Ratio = OncologyAnalyzer.DefaultAmplificationLog2Threshold,
        [Description("GISTIC2 broad-length cut-off as a fraction of the arm, in (0, 1]; library default 0.98.")] double broadLengthCutoff = OncologyAnalyzer.DefaultBroadLengthCutoff)
    {
        RequireNotNull(deconstruction, nameof(deconstruction));
        RequireNotNull(deconstruction.Events, nameof(deconstruction));
        RequireNotNull(deconstruction.SegmentCounts, nameof(deconstruction));

        var events = new OncologyAnalyzer.ZigguratEvent[deconstruction.Events.Count];
        for (int i = 0; i < events.Length; i++)
        {
            ZigguratEventItem item = deconstruction.Events[i];
            RequireNotNull(item, nameof(deconstruction));
            events[i] = new OncologyAnalyzer.ZigguratEvent(
                ParseEnum<OncologyAnalyzer.ZigguratEventType>(item.Type, nameof(deconstruction)),
                item.Sample,
                item.Chromosome,
                item.StartMarker,
                item.EndMarker,
                item.Amplitude,
                item.StartLevel,
                item.EndLevel,
                item.ArmFraction,
                item.Score,
                item.ArmLevel);
        }

        var filtered = OncologyAnalyzer.DetectFocalAmplificationEvents(
            new OncologyAnalyzer.ZigguratDeconstruction(events)
            {
                SegmentCounts = deconstruction.SegmentCounts,
                RemovedSamples = deconstruction.RemovedSamples ?? [],
            },
            ToFocalAmplificationThresholds(minLog2Ratio, broadLengthCutoff));

        return new ZigguratEventsResult(ToZigguratEventItems(filtered));
    }

    #endregion

    #region Homozygous deletion (ONCO-CNA-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IsHomozygousDeletion(in CopyNumberArmSegment, IReadOnlyList&lt;double&gt;?, double)</c>
    /// and its purity overload: a segment is a homozygous deletion when its integer copy-number call is 0
    /// (Talevich et al. 2016, CNVkit; Beroukhim et al. 2010, Nature 463(7283):899-905).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segment">The segment to test.</param>
    /// <param name="thresholds">Ascending log2 thresholds, or null for the CNVkit ladder.</param>
    /// <param name="ploidy">Reference ploidy of the sample.</param>
    /// <param name="purity">Optional tumour purity.</param>
    /// <returns>Whether the segment is a homozygous deletion.</returns>
    [McpServerTool(Name = "is_homozygous_deletion", Title = "Oncology — Is Homozygous Deletion", ReadOnly = true, OpenWorld = false)]
    [Description("Decide whether one copy-number segment is a HOMOZYGOUS (deep) deletion: its integer copy-number call against the threshold ladder must be 0, i.e. its log2 ratio is at or below the deep-deletion threshold (CNVkit default -1.1) (Talevich et al. 2016; Beroukhim et al. 2010, Nature 463(7283):899-905)." + ResearchGrade)]
    public static IsHomozygousDeletionResult IsHomozygousDeletion(
        [Description("The segment with its arm, coordinates, arm length and mean log2 ratio.")] CopyNumberArmSegmentItem segment,
        [Description("Ascending log2 thresholds; omit for the CNVkit ladder -1.1, -0.25, 0.2, 0.7.")] double[]? thresholds = null,
        [Description("Reference ploidy of the sample (> 0); library default 2.0.")] double ploidy = OncologyAnalyzer.DiploidReferencePloidy,
        [Description("Optional tumour purity in (0, 1]; omit for the uncorrected call.")] double? purity = null)
    {
        var library = ToCopyNumberArmSegment(segment, nameof(segment));
        double[]? ladder = thresholds is null ? null : RequireFiniteValues(thresholds, nameof(thresholds));

        return new IsHomozygousDeletionResult(purity is double tumorPurity
            ? OncologyAnalyzer.IsHomozygousDeletion(library, ladder, ploidy, tumorPurity)
            : OncologyAnalyzer.IsHomozygousDeletion(library, ladder, ploidy));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.DetectHomozygousDeletions(IEnumerable&lt;CopyNumberArmSegment&gt;, IReadOnlyList&lt;double&gt;?, double)</c>
    /// and its purity overload: the homozygously deleted segments of a segmentation
    /// (Talevich et al. 2016, CNVkit; Beroukhim et al. 2010).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">The segments to screen.</param>
    /// <param name="thresholds">Ascending log2 thresholds, or null for the CNVkit ladder.</param>
    /// <param name="ploidy">Reference ploidy of the sample.</param>
    /// <param name="purity">Optional tumour purity.</param>
    /// <returns>The homozygous deletions, in input order.</returns>
    [McpServerTool(Name = "detect_homozygous_deletions", Title = "Oncology — Detect Homozygous Deletions", ReadOnly = true, OpenWorld = false)]
    [Description("Keep the HOMOZYGOUS (deep) deletions of a copy-number segmentation: the segments whose integer copy-number call against the threshold ladder is 0 (Talevich et al. 2016, PLOS Computational Biology 12(4):e1004873; Beroukhim et al. 2010, Nature 463(7283):899-905)." + ResearchGrade)]
    public static CopyNumberArmSegmentsResult DetectHomozygousDeletions(
        [Description("The copy-number segments to screen, each with its arm, coordinates, arm length and mean log2 ratio.")] CopyNumberArmSegmentItem[] segments,
        [Description("Ascending log2 thresholds; omit for the CNVkit ladder -1.1, -0.25, 0.2, 0.7.")] double[]? thresholds = null,
        [Description("Reference ploidy of the sample (> 0); library default 2.0.")] double ploidy = OncologyAnalyzer.DiploidReferencePloidy,
        [Description("Optional tumour purity in (0, 1]; omit for the uncorrected calls.")] double? purity = null)
    {
        var library = ToCopyNumberArmSegments(segments, nameof(segments));
        double[]? ladder = thresholds is null ? null : RequireFiniteValues(thresholds, nameof(thresholds));

        return ToCopyNumberArmSegmentsResult(purity is double tumorPurity
            ? OncologyAnalyzer.DetectHomozygousDeletions(library, ladder, ploidy, tumorPurity)
            : OncologyAnalyzer.DetectHomozygousDeletions(library, ladder, ploidy));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IdentifyDeletedTumorSuppressors(IEnumerable&lt;CopyNumberArmSegment&gt;)</c>: the
    /// recurrently deleted tumour suppressors of the arms the segments fall on
    /// (Beroukhim et al. 2010, Nature 463(7283):899-905; Zack et al. 2013, Nature Genetics 45(10):1134-1140).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="deletions">The deleted segments, positioned by chromosome arm.</param>
    /// <returns>The tumour-suppressor symbols of those arms.</returns>
    [McpServerTool(Name = "identify_deleted_tumor_suppressors_by_arm", Title = "Oncology — Identify Deleted Tumour Suppressors by Arm", ReadOnly = true, OpenWorld = false)]
    [Description("Tumour-suppressor genes of the chromosome arms a set of deleted segments falls on, from the bundled arm-to-gene table of the recurrent deletion peaks (Beroukhim et al. 2010, Nature 463(7283):899-905; Zack et al. 2013, Nature Genetics 45(10):1134-1140). This is an arm-level lookup, not a coordinate overlap." + ResearchGrade)]
    public static GeneSymbolsResult IdentifyDeletedTumorSuppressorsByArm(
        [Description("The deleted segments, each naming the chromosome arm it falls on, e.g. 17p.")] CopyNumberArmSegmentItem[] deletions)
        => new(OncologyAnalyzer.IdentifyDeletedTumorSuppressors(
            ToCopyNumberArmSegments(deletions, nameof(deletions))));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IdentifyDeletedTumorSuppressors(IEnumerable&lt;CopyNumberRegion&gt;, IReadOnlyList&lt;GeneLocus&gt;?)</c>:
    /// the tumour suppressors whose coordinates the deleted regions overlap
    /// (gene coordinates from NCBI Gene; Beroukhim et al. 2010; Zack et al. 2013).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="deletedRegions">The deleted regions, in reference coordinates.</param>
    /// <param name="genePanel">Optional gene panel replacing the bundled one.</param>
    /// <returns>The tumour-suppressor symbols the regions overlap.</returns>
    [McpServerTool(Name = "identify_deleted_tumor_suppressors_by_region", Title = "Oncology — Identify Deleted Tumour Suppressors by Region", ReadOnly = true, OpenWorld = false)]
    [Description("Tumour-suppressor genes whose reference coordinates the deleted regions OVERLAP, from the bundled tumour-suppressor coordinate panel (NCBI Gene coordinates for the recurrent deletion peaks of Beroukhim et al. 2010, Nature 463(7283):899-905 and Zack et al. 2013, Nature Genetics 45(10):1134-1140)." + ResearchGrade)]
    public static GeneSymbolsResult IdentifyDeletedTumorSuppressorsByRegion(
        [Description("The deleted regions, each with chromosome, start and end in reference coordinates.")] CopyNumberRegionItem[] deletedRegions,
        [Description("Optional gene panel that REPLACES the bundled one; omit for the bundled tumour-suppressor panel. An empty panel is rejected.")] GeneLocusItem[]? genePanel = null)
        => new(OncologyAnalyzer.IdentifyDeletedTumorSuppressors(
            ToCopyNumberRegions(deletedRegions, nameof(deletedRegions)),
            ToGenePanel(genePanel, nameof(genePanel))));

    #endregion

    #region Reference-genome tables (ONCO-CNA-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.GetAutosomeLengths(ReferenceGenome)</c>: the lengths of
    /// chromosomes 1 to 22 of a reference assembly (GRCh38.p14 / GRCh37.p13 sequence reports, NCBI Assembly).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="genome">Reference-assembly name.</param>
    /// <returns>The 22 autosome lengths, in chromosome order.</returns>
    [McpServerTool(Name = "autosome_lengths", Title = "Oncology — Autosome Lengths", ReadOnly = true, OpenWorld = false)]
    [Description("Lengths of chromosomes 1 to 22 of a reference assembly, in chromosome order, from the NCBI Assembly sequence reports of GRCh38.p14 and GRCh37.p13." + ResearchGrade)]
    public static AutosomeLengthsResult AutosomeLengths(
        [Description("Reference assembly, case-insensitive: GRCh38 or GRCh37.")] string genome)
        => new(OncologyAnalyzer.GetAutosomeLengths(
            ParseEnum<OncologyAnalyzer.ReferenceGenome>(genome, nameof(genome))));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.GetAutosomalGenomeLength(ReferenceGenome)</c>: the summed length of
    /// chromosomes 1 to 22 (GRCh38.p14 / GRCh37.p13 sequence reports, NCBI Assembly).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="genome">Reference-assembly name.</param>
    /// <returns>The autosomal genome length in base pairs.</returns>
    [McpServerTool(Name = "autosomal_genome_length", Title = "Oncology — Autosomal Genome Length", ReadOnly = true, OpenWorld = false)]
    [Description("Summed length of chromosomes 1 to 22 of a reference assembly in base pairs, the denominator of genome-wide copy-number burden measures, from the NCBI Assembly sequence reports of GRCh38.p14 and GRCh37.p13." + ResearchGrade)]
    public static AutosomalGenomeLengthResult AutosomalGenomeLength(
        [Description("Reference assembly, case-insensitive: GRCh38 or GRCh37.")] string genome)
        => new(OncologyAnalyzer.GetAutosomalGenomeLength(
            ParseEnum<OncologyAnalyzer.ReferenceGenome>(genome, nameof(genome))));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.GetChromosomeArmLengths(ReferenceGenome)</c>: the centromere
    /// boundaries and arm lengths of every chromosome (UCSC <c>cytoBand</c> acen rows of hg38 / hg19;
    /// NCBI Assembly sequence reports for the chromosome lengths).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="genome">Reference-assembly name.</param>
    /// <returns>One entry per chromosome with its centromere boundaries and arm lengths.</returns>
    [McpServerTool(Name = "chromosome_arm_lengths", Title = "Oncology — Chromosome Arm Lengths", ReadOnly = true, OpenWorld = false)]
    [Description("Centromere boundaries and p-/q-arm lengths of every chromosome of a reference assembly, the denominators of the GISTIC2 arm-fraction test, from the UCSC cytoBand acen rows of hg38 / hg19 with the NCBI Assembly chromosome lengths." + ResearchGrade)]
    public static ChromosomeArmLengthsResult ChromosomeArmLengths(
        [Description("Reference assembly, case-insensitive: GRCh38 or GRCh37.")] string genome)
    {
        RequireNotNull(genome, nameof(genome));

        var arms = OncologyAnalyzer.GetChromosomeArmLengths(
            ParseEnum<OncologyAnalyzer.ReferenceGenome>(genome, nameof(genome)));

        var items = new ChromosomeArmsItem[arms.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var arm = arms[i];
            items[i] = new ChromosomeArmsItem(
                arm.Chromosome,
                arm.CentromereStart,
                arm.PArmEnd,
                arm.CentromereEnd,
                arm.Length,
                arm.PArmLength,
                arm.QArmLength);
        }

        return new ChromosomeArmLengthsResult(items);
    }

    #endregion

    // Argument shaping shared by the copy-number tools.

    private static OncologyAnalyzer.FocalAmplificationThresholds ToFocalAmplificationThresholds(
        double minLog2Ratio, double broadLengthCutoff)
    {
        RequireFinite(minLog2Ratio, nameof(minLog2Ratio));

        // GISTIC2's broad_len_cutoff is a FRACTION of the arm, so only (0, 1] is a cut-off at all; the
        // library's own range is wider because it also accepts a two-arm fraction.
        if (!(double.IsFinite(broadLengthCutoff) && broadLengthCutoff > 0.0 && broadLengthCutoff <= 1.0))
        {
            throw new ArgumentException(
                $"The broad-length cut-off is a fraction of the arm and must lie in (0, 1] (got {broadLengthCutoff}).",
                nameof(broadLengthCutoff));
        }

        return new OncologyAnalyzer.FocalAmplificationThresholds(minLog2Ratio, broadLengthCutoff);
    }

    private static OncologyAnalyzer.CopyNumberArmSegment ToCopyNumberArmSegment(
        CopyNumberArmSegmentItem segment, string parameterName)
    {
        RequireNotNull(segment, parameterName);
        RequireFinite(segment.Log2Ratio, parameterName);

        if (segment.End <= segment.Start)
        {
            throw new ArgumentException(
                $"A segment must end after it starts (got {segment.Start}-{segment.End}).", parameterName);
        }

        if (segment.ArmLength <= 0)
        {
            throw new ArgumentException(
                $"The arm length must be positive (got {segment.ArmLength}).", parameterName);
        }

        if (segment.MarkerCount is int markers && markers < 0)
        {
            throw new ArgumentException(
                $"A marker count cannot be negative (got {markers}).", parameterName);
        }

        if (segment.ArmMarkerCount is int armMarkers && armMarkers <= 0)
        {
            throw new ArgumentException(
                $"The arm marker count must be positive (got {armMarkers}).", parameterName);
        }

        return new OncologyAnalyzer.CopyNumberArmSegment(
            segment.Arm, segment.Start, segment.End, segment.ArmLength, segment.Log2Ratio)
        {
            MarkerCount = segment.MarkerCount,
            ArmMarkerCount = segment.ArmMarkerCount,
        };
    }

    private static OncologyAnalyzer.CopyNumberArmSegment[] ToCopyNumberArmSegments(
        CopyNumberArmSegmentItem[] segments, string parameterName)
    {
        RequireNotNull(segments, parameterName);

        var library = new OncologyAnalyzer.CopyNumberArmSegment[segments.Length];
        for (int i = 0; i < library.Length; i++)
        {
            library[i] = ToCopyNumberArmSegment(segments[i], parameterName);
        }

        return library;
    }

    private static CopyNumberArmSegmentsResult ToCopyNumberArmSegmentsResult(
        IReadOnlyList<OncologyAnalyzer.CopyNumberArmSegment> segments)
    {
        var items = new CopyNumberArmSegmentItem[segments.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var segment = segments[i];
            items[i] = new CopyNumberArmSegmentItem(
                segment.Arm,
                segment.Start,
                segment.End,
                segment.ArmLength,
                segment.Log2Ratio,
                segment.MarkerCount,
                segment.ArmMarkerCount);
        }

        return new CopyNumberArmSegmentsResult(items);
    }

    private static OncologyAnalyzer.CopyNumberRegion[] ToCopyNumberRegions(
        CopyNumberRegionItem[] regions, string parameterName)
    {
        RequireNotNull(regions, parameterName);

        var library = new OncologyAnalyzer.CopyNumberRegion[regions.Length];
        for (int i = 0; i < library.Length; i++)
        {
            CopyNumberRegionItem region = regions[i];
            RequireNotNull(region, parameterName);

            // A region of one base (start == end) is a legitimate query - the GISTIC2 peak tables carry
            // single-base boundaries - so only an inverted interval is rejected.
            if (region.End < region.Start)
            {
                throw new ArgumentException(
                    $"A region cannot end before it starts (got {region.Start}-{region.End}).", parameterName);
            }

            library[i] = new OncologyAnalyzer.CopyNumberRegion(region.Chromosome, region.Start, region.End);
        }

        return library;
    }

    private static OncologyAnalyzer.GeneLocus[]? ToGenePanel(GeneLocusItem[]? genePanel, string parameterName)
    {
        if (genePanel is null)
        {
            return null;
        }

        if (genePanel.Length == 0)
        {
            throw new ArgumentException(
                "A replacement gene panel must name at least one gene; omit it for the bundled panel.",
                parameterName);
        }

        var library = new OncologyAnalyzer.GeneLocus[genePanel.Length];
        for (int i = 0; i < library.Length; i++)
        {
            GeneLocusItem gene = genePanel[i];
            RequireNotNull(gene, parameterName);
            RequireSymbol(gene.Symbol, parameterName);

            if (gene.End < gene.Start)
            {
                throw new ArgumentException(
                    $"A gene cannot end before it starts (got {gene.Symbol} {gene.Start}-{gene.End}).",
                    parameterName);
            }

            library[i] = new OncologyAnalyzer.GeneLocus(
                gene.Symbol, gene.Chromosome, gene.Start, gene.End);
        }

        return library;
    }

    private static ZigguratEventItem[] ToZigguratEventItems(
        IReadOnlyList<OncologyAnalyzer.ZigguratEvent> events)
    {
        var items = new ZigguratEventItem[events.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var zigguratEvent = events[i];
            items[i] = new ZigguratEventItem(
                zigguratEvent.Type.ToString(),
                zigguratEvent.Sample,
                zigguratEvent.Chromosome,
                zigguratEvent.StartMarker,
                zigguratEvent.EndMarker,
                zigguratEvent.Amplitude,
                zigguratEvent.StartLevel,
                zigguratEvent.EndLevel,
                zigguratEvent.ArmFraction,
                zigguratEvent.Score,
                zigguratEvent.ArmLevel);
        }

        return items;
    }
}
