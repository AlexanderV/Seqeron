using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Homologous-recombination deficiency and loss of heterozygosity. Bindings over
/// <c>OncologyAnalyzer.HrdLoh.cs</c> (units ONCO-HRD-001 and ONCO-LOH-001).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region HRD (ONCO-HRD-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateHRDScore(int, int, int)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.HrdLoh.cs</c>): the HRD score is
    /// the unweighted sum of the three scar counts
    /// (Telli et al. 2016, Clinical Cancer Research 22(15):3764-3773).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="loh">HRD-LOH count.</param>
    /// <param name="tai">Telomeric allelic-imbalance count.</param>
    /// <param name="lst">Large-scale state-transition count.</param>
    /// <returns>The combined HRD score.</returns>
    [McpServerTool(Name = "hrd_score", Title = "Oncology — HRD Score", ReadOnly = true, OpenWorld = false)]
    [Description("Combined homologous-recombination-deficiency score: the unweighted sum of the HRD-LOH, telomeric-allelic-imbalance and large-scale-state-transition counts (Telli et al. 2016, Clinical Cancer Research 22(15):3764-3773)." + ResearchGrade)]
    public static HrdScoreResult HrdScore(
        [Description("HRD-LOH count (>= 0), Abkevich et al. 2012.")] int loh,
        [Description("Telomeric allelic-imbalance count (>= 0), Birkbak et al. 2012.")] int tai,
        [Description("Large-scale state-transition count (>= 0), Popova et al. 2012.")] int lst)
        => new(OncologyAnalyzer.CalculateHRDScore(loh, tai, lst));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyHRDStatus(int)</c>: the myChoice / Telli 2016 cut-off of 42.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="score">Combined HRD score.</param>
    /// <returns>The HRD status name.</returns>
    [McpServerTool(Name = "classify_hrd_status", Title = "Oncology — Classify HRD Status", ReadOnly = true, OpenWorld = false)]
    [Description("Classify a combined HRD score against the myChoice / Telli 2016 cut-off of 42: HrdHigh at or above it, otherwise HrdNegative (Telli et al. 2016, Clinical Cancer Research 22(15):3764-3773)." + ResearchGrade)]
    public static ClassifyHrdStatusResult ClassifyHrdStatus(
        [Description("Combined HRD score (>= 0).")] int score)
        => new(OncologyAnalyzer.ClassifyHRDStatus(score).ToString());

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.DetectHRD(IEnumerable&lt;AlleleSpecificSegment&gt;, int, int)</c>:
    /// derives the HRD-LOH count from the segments (scarHRD <c>calc.hrd</c>) and sums it with the supplied
    /// TAI and LST counts (Telli et al. 2016; Abkevich et al. 2012).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">Allele-specific copy-number segments; the LOH count is derived from them.</param>
    /// <param name="tai">Telomeric allelic-imbalance count from the caller's pipeline.</param>
    /// <param name="lst">Large-scale state-transition count from the caller's pipeline.</param>
    /// <returns>The components, the combined score and the status.</returns>
    [McpServerTool(Name = "detect_hrd", Title = "Oncology — Detect HRD", ReadOnly = true, OpenWorld = false)]
    [Description("End-to-end HRD determination: derives the HRD-LOH count from allele-specific copy-number segments (scarHRD calc.hrd: LOH regions longer than 15 Mb that do not span a whole chromosome), adds the supplied TAI and LST counts and classifies the sum against the Telli 2016 cut-off of 42." + ResearchGrade)]
    public static DetectHrdResult DetectHrd(
        [Description("Allele-specific copy-number segments; segments of a chromosome must not overlap, start < end and copy numbers >= 0.")] AlleleSpecificSegmentItem[] segments,
        [Description("Telomeric allelic-imbalance count (>= 0) computed elsewhere, e.g. by hrd_tai_score.")] int tai,
        [Description("Large-scale state-transition count (>= 0) computed elsewhere, e.g. by hrd_lst_score.")] int lst)
        => ToDetectHrdResult(OncologyAnalyzer.DetectHRD(ToSegments(segments), tai, lst));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.DetectHRD(HrdComponents)</c>: sums three already-computed scar counts
    /// and classifies the sum (Telli et al. 2016).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="components">The three scar counts.</param>
    /// <returns>The components, the combined score and the status.</returns>
    [McpServerTool(Name = "detect_hrd_from_components", Title = "Oncology — Detect HRD from Components", ReadOnly = true, OpenWorld = false)]
    [Description("HRD determination from three already-computed scar counts: sums LOH, TAI and LST and classifies the sum against the Telli 2016 cut-off of 42 (Telli et al. 2016, Clinical Cancer Research 22(15):3764-3773)." + ResearchGrade)]
    public static DetectHrdResult DetectHrdFromComponents(
        [Description("The HRD-LOH, telomeric-allelic-imbalance and large-scale-state-transition counts, each >= 0.")] HrdComponentsItem components)
    {
        ArgumentNullException.ThrowIfNull(components);
        return ToDetectHrdResult(OncologyAnalyzer.DetectHRD(
            new OncologyAnalyzer.HrdComponents(components.Loh, components.Tai, components.Lst)));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CalculateHrdTaiScore(IEnumerable&lt;AlleleSpecificSegment&gt;, ReferenceGenome)</c>:
    /// counts allelic-imbalance regions that extend to a telomere and do not cross the centromere
    /// (Birkbak et al. 2012, Cancer Discovery 2(4):366-375; scarHRD <c>calc.ai</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">Allele-specific copy-number segments.</param>
    /// <param name="genome">Reference assembly supplying the centromere table.</param>
    /// <returns>The HRD-TAI count.</returns>
    [McpServerTool(Name = "hrd_tai_score", Title = "Oncology — HRD-TAI Score", ReadOnly = true, OpenWorld = false)]
    [Description("Telomeric-allelic-imbalance (NtAI) count: allelic-imbalance regions that reach a telomere and do not cross the centromere (Birkbak et al. 2012, Cancer Discovery 2(4):366-375; scarHRD calc.ai)." + ResearchGrade)]
    public static HrdTaiScoreResult HrdTaiScore(
        [Description("Allele-specific copy-number segments; segments of a chromosome must not overlap, start < end and copy numbers >= 0.")] AlleleSpecificSegmentItem[] segments,
        [Description("Reference assembly of the centromere table, case-insensitive: GRCh38 (default) or GRCh37.")] string? genome = null)
        => new(OncologyAnalyzer.CalculateHrdTaiScore(
            ToSegments(segments),
            ParseEnum(genome, nameof(genome), OncologyAnalyzer.ReferenceGenome.GRCh38)));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CalculateHrdLstScore(IEnumerable&lt;AlleleSpecificSegment&gt;, ReferenceGenome)</c>:
    /// counts breakpoints between adjacent segments of at least 10 Mb that are less than 3 Mb apart
    /// (Popova et al. 2012, Cancer Research 72(21):5454-5462; scarHRD <c>calc.lst</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">Allele-specific copy-number segments.</param>
    /// <param name="genome">Reference assembly supplying the centromere table.</param>
    /// <returns>The HRD-LST count.</returns>
    [McpServerTool(Name = "hrd_lst_score", Title = "Oncology — HRD-LST Score", ReadOnly = true, OpenWorld = false)]
    [Description("Large-scale-state-transition count: breakpoints between adjacent chromosome-arm segments of at least 10 Mb that lie less than 3 Mb apart (Popova et al. 2012, Cancer Research 72(21):5454-5462; scarHRD calc.lst)." + ResearchGrade)]
    public static HrdLstScoreResult HrdLstScore(
        [Description("Allele-specific copy-number segments; segments of a chromosome must not overlap, start < end and copy numbers >= 0.")] AlleleSpecificSegmentItem[] segments,
        [Description("Reference assembly of the centromere table, case-insensitive: GRCh38 (default) or GRCh37.")] string? genome = null)
        => new(OncologyAnalyzer.CalculateHrdLstScore(
            ToSegments(segments),
            ParseEnum(genome, nameof(genome), OncologyAnalyzer.ReferenceGenome.GRCh38)));

    #endregion

    #region LOH (ONCO-LOH-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.DetectLOH(IEnumerable&lt;AlleleSpecificSegment&gt;)</c>: returns the
    /// LOH regions that the HRD-LOH rule counts, with their number
    /// (Abkevich et al. 2012, British Journal of Cancer 107(10):1776-1782; scarHRD <c>calc.hrd</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">Allele-specific copy-number segments.</param>
    /// <returns>The counted regions and the HRD-LOH score.</returns>
    [McpServerTool(Name = "detect_loh", Title = "Oncology — Detect LOH Regions", ReadOnly = true, OpenWorld = false)]
    [Description("Loss-of-heterozygosity regions that the HRD-LOH rule counts: minor copy number 0, major copy number not 0, length strictly over 15 Mb and not spanning the whole chromosome (Abkevich et al. 2012, British Journal of Cancer 107(10):1776-1782; scarHRD calc.hrd)." + ResearchGrade)]
    public static DetectLohResult DetectLoh(
        [Description("Allele-specific copy-number segments; segments of a chromosome must not overlap, start < end and copy numbers >= 0.")] AlleleSpecificSegmentItem[] segments)
    {
        var result = OncologyAnalyzer.DetectLOH(ToSegments(segments));

        var regions = new LohRegionItem[result.Regions.Count];
        for (int i = 0; i < regions.Length; i++)
        {
            var region = result.Regions[i];
            regions[i] = new LohRegionItem(region.Chromosome, region.Start, region.End, region.Length);
        }

        return new DetectLohResult(regions, result.Score);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateHrdLohScore(IEnumerable&lt;AlleleSpecificSegment&gt;)</c>:
    /// the number of counted LOH regions, without the regions themselves
    /// (Abkevich et al. 2012; scarHRD <c>calc.hrd</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">Allele-specific copy-number segments.</param>
    /// <returns>The HRD-LOH score.</returns>
    [McpServerTool(Name = "hrd_loh_score", Title = "Oncology — HRD-LOH Score", ReadOnly = true, OpenWorld = false)]
    [Description("HRD-LOH score: the number of loss-of-heterozygosity regions longer than 15 Mb that do not span a whole chromosome (Abkevich et al. 2012, British Journal of Cancer 107(10):1776-1782; scarHRD calc.hrd)." + ResearchGrade)]
    public static HrdLohScoreResult HrdLohScore(
        [Description("Allele-specific copy-number segments; segments of a chromosome must not overlap, start < end and copy numbers >= 0.")] AlleleSpecificSegmentItem[] segments)
        => new(OncologyAnalyzer.CalculateHrdLohScore(ToSegments(segments)));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CalculateLOHFraction(IEnumerable&lt;AlleleSpecificSegment&gt;, string, bool)</c>:
    /// the length-weighted share of one chromosome's covered length that is under LOH (ASCAT /
    /// facets-suite; scarHRD).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segments">Allele-specific copy-number segments.</param>
    /// <param name="chromosome">Chromosome to score (ordinal match).</param>
    /// <param name="includeHomozygousDeletions">Whether homozygous deletions count as LOH.</param>
    /// <returns>The LOH fraction of the chromosome.</returns>
    [McpServerTool(Name = "loh_fraction", Title = "Oncology — LOH Fraction", ReadOnly = true, OpenWorld = false)]
    [Description("Length-weighted fraction of one chromosome's covered length that is under loss of heterozygosity; a chromosome absent from the segments has no covered length and fraction 0 (ASCAT / facets-suite; scarHRD)." + ResearchGrade)]
    public static LohFractionResult LohFraction(
        [Description("Allele-specific copy-number segments; segments of a chromosome must not overlap, start < end and copy numbers >= 0.")] AlleleSpecificSegmentItem[] segments,
        [Description("Chromosome identifier to score, matched exactly (ordinal), e.g. chr1.")] string chromosome,
        [Description("true (default, ASCAT / facets-suite): a homozygous deletion counts as LOH; false (scarHRD segment criterion): LOH requires a non-zero major copy number. Homozygous deletions stay in the denominator either way.")] bool includeHomozygousDeletions = true)
    {
        RequireSymbol(chromosome, nameof(chromosome));
        return new LohFractionResult(OncologyAnalyzer.CalculateLOHFraction(
            ToSegments(segments), chromosome, includeHomozygousDeletions));
    }

    #endregion

    // Argument shaping shared by the HRD and LOH tools.
    private static OncologyAnalyzer.AlleleSpecificSegment[] ToSegments(AlleleSpecificSegmentItem[] segments)
    {
        ArgumentNullException.ThrowIfNull(segments);

        var library = new OncologyAnalyzer.AlleleSpecificSegment[segments.Length];
        for (int i = 0; i < segments.Length; i++)
        {
            AlleleSpecificSegmentItem segment = segments[i];
            RequireNotNull(segment, nameof(segments));
            library[i] = new OncologyAnalyzer.AlleleSpecificSegment(
                segment.Chromosome, segment.Start, segment.End,
                segment.MajorCopyNumber, segment.MinorCopyNumber);
        }

        return library;
    }

    private static DetectHrdResult ToDetectHrdResult(OncologyAnalyzer.HrdResult result)
        => new(
            new HrdComponentsItem(result.Components.Loh, result.Components.Tai, result.Components.Lst),
            result.Score,
            result.Status.ToString());
}
