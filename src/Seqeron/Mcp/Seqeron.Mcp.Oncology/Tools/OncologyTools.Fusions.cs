using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Gene fusions. Bindings over <c>OncologyAnalyzer.Fusions.cs</c> (units ONCO-FUSION-001 to
/// ONCO-FUSION-003).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region Fusion detection (ONCO-FUSION-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ComputeTotalSupport(FusionCandidate)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs</c>): the sum of the
    /// three Arriba support columns (Uhrig et al. 2021, Genome Research 31(3):448-460).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="candidate">The fusion candidate.</param>
    /// <returns>The total supporting-read count.</returns>
    [McpServerTool(Name = "fusion_total_support", Title = "Oncology — Fusion Total Support", ReadOnly = true, OpenWorld = false)]
    [Description("Total read support of a fusion candidate: split_reads1 + split_reads2 + discordant_mates, the three support columns of the Arriba output file (Uhrig et al. 2021, Genome Research 31(3):448-460)." + ResearchGrade)]
    public static FusionTotalSupportResult FusionTotalSupport(
        [Description("The fusion candidate with its two partner genes and three supporting-read counts.")] FusionCandidateItem candidate)
        => new(OncologyAnalyzer.ComputeTotalSupport(ToFusionCandidate(candidate, nameof(candidate))));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.IsInFrame(int, int)</c>: the AGFusion frame rule, that the 5' coding
    /// length minus the 3' coding-start phase is a whole number of codons
    /// (Murphy and Elemento 2016, AGFusion <c>model.py</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="fivePrimeCodingBases">Coding bases the 5' partner contributes.</param>
    /// <param name="threePrimeStartPhase">Coding-start phase of the 3' partner.</param>
    /// <returns>Whether the junction preserves the reading frame.</returns>
    [McpServerTool(Name = "fusion_is_in_frame", Title = "Oncology — Fusion Is In Frame", ReadOnly = true, OpenWorld = false)]
    [Description("Whether a fusion junction preserves the reading frame: the 5' coding length minus the 3' coding-start phase must be a whole number of codons (AGFusion model.py; Murphy and Elemento 2016)." + ResearchGrade)]
    public static FusionIsInFrameResult FusionIsInFrame(
        [Description("Coding bases the 5' partner contributes upstream of the breakpoint (>= 0).")] int fivePrimeCodingBases,
        [Description("Coding-start phase of the 3' partner: 0, 1 or 2.")] int threePrimeStartPhase)
        => new(OncologyAnalyzer.IsInFrame(fivePrimeCodingBases, threePrimeStartPhase));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.DetectFusions(IEnumerable&lt;FusionCandidate&gt;, FusionDetectionThresholds)</c>: the
    /// STAR-Fusion support thresholds (Haas et al. 2019, Genome Biology 20:213).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="candidates">The fusion candidates.</param>
    /// <param name="minJunctionReads">Junction reads a call needs.</param>
    /// <param name="minSumFrags">Total supporting fragments a call needs.</param>
    /// <param name="minSpanningFragsOnly">Spanning fragments a call with no junction read needs.</param>
    /// <returns>The candidates that pass.</returns>
    [McpServerTool(Name = "detect_fusions", Title = "Oncology — Detect Fusions", ReadOnly = true, OpenWorld = false)]
    [Description("Select the fusion candidates that pass the STAR-Fusion support thresholds: enough junction reads and total fragments, and, when there is no junction read at all, enough spanning fragments on their own (Haas et al. 2019, Genome Biology 20:213)." + ResearchGrade)]
    public static DetectFusionsResult DetectFusions(
        [Description("The fusion candidates with their partner genes and supporting-read counts.")] FusionCandidateItem[] candidates,
        [Description("Junction (split) reads a call needs (>= 0); library default 1 (STAR-Fusion MIN_JUNCTION_READS).")] int minJunctionReads = OncologyAnalyzer.DefaultMinJunctionReads,
        [Description("Total supporting fragments a call needs (>= 0); library default 2 (STAR-Fusion MIN_SUM_FRAGS).")] int minSumFrags = OncologyAnalyzer.DefaultMinSumFrags,
        [Description("Spanning fragments a call with no junction read needs (>= 0); library default 5 (STAR-Fusion MIN_SPANNING_FRAGS_ONLY).")] int minSpanningFragsOnly = OncologyAnalyzer.DefaultMinSpanningFragsOnly)
    {
        ArgumentNullException.ThrowIfNull(candidates);
        RequireNonNegative(minJunctionReads, nameof(minJunctionReads));
        RequireNonNegative(minSumFrags, nameof(minSumFrags));
        RequireNonNegative(minSpanningFragsOnly, nameof(minSpanningFragsOnly));

        var library = new OncologyAnalyzer.FusionCandidate[candidates.Length];
        for (int i = 0; i < library.Length; i++)
        {
            library[i] = ToFusionCandidate(candidates[i], nameof(candidates));
        }

        var calls = OncologyAnalyzer.DetectFusions(
            library,
            new OncologyAnalyzer.FusionDetectionThresholds(minJunctionReads, minSumFrags, minSpanningFragsOnly));

        var items = new FusionCallItem[calls.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var call = calls[i];
            items[i] = new FusionCallItem(
                call.Gene5Prime,
                call.Gene3Prime,
                call.JunctionReads,
                call.DiscordantMates,
                call.TotalSupport,
                call.ReadingFrame.ToString(),
                call.IsReadThrough);
        }

        return new DetectFusionsResult(items);
    }

    #endregion

    #region Fusion nomenclature (ONCO-FUSION-002)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.GetFusionAnnotation(string, string, bool)</c>: the HGNC designation,
    /// which is ordered 5' partner first (Bruford et al. 2021, Leukemia 35(11):3040-3043).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="gene5Prime">5' partner gene symbol.</param>
    /// <param name="gene3Prime">3' partner gene symbol.</param>
    /// <param name="isReadThrough">Whether the transcript is a read-through.</param>
    /// <returns>The designation.</returns>
    [McpServerTool(Name = "fusion_annotation", Title = "Oncology — Fusion Annotation", ReadOnly = true, OpenWorld = false)]
    [Description("HGNC designation of a gene fusion, e.g. BCR::ABL1: the 5' partner comes first and the order is part of the identity, while a read-through transcript keeps the hyphen form (Bruford et al. 2021, Leukemia 35(11):3040-3043)." + ResearchGrade)]
    public static FusionAnnotationResult FusionAnnotation(
        [Description("5' (upstream) partner gene symbol; non-empty.")] string gene5Prime,
        [Description("3' (downstream) partner gene symbol; non-empty.")] string gene3Prime,
        [Description("true: the transcript is a read-through, so the hyphen designation is used (INS-IGF2); false (default): a fusion gene, designated with a double colon.")] bool isReadThrough = false)
    {
        RequireSymbol(gene5Prime, nameof(gene5Prime));
        RequireSymbol(gene3Prime, nameof(gene3Prime));
        return new FusionAnnotationResult(
            OncologyAnalyzer.GetFusionAnnotation(gene5Prime, gene3Prime, isReadThrough));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.MatchKnownFusions(FusionCall, IReadOnlyDictionary&lt;string, string&gt;, bool)</c>:
    /// a lookup of the caller's catalogue by HGNC designation (Bruford et al. 2021).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="fusion">The called fusion.</param>
    /// <param name="knownFusions">The caller's catalogue, keyed by designation.</param>
    /// <param name="orientationAmbiguous">Whether the reciprocal designation may also match.</param>
    /// <returns>The designation with the catalogue's verdict.</returns>
    [McpServerTool(Name = "match_known_fusions", Title = "Oncology — Match Known Fusions", ReadOnly = true, OpenWorld = false)]
    [Description("Look a called fusion up in a caller-supplied catalogue of known fusions by its HGNC designation; the reciprocal designation is a different fusion and does not match unless the orientation is declared ambiguous (Bruford et al. 2021, Leukemia 35(11):3040-3043)." + ResearchGrade)]
    public static MatchKnownFusionsResult MatchKnownFusions(
        [Description("The called fusion; its partner genes, order and read-through flag determine the designation.")] FusionCallItem fusion,
        [Description("The caller's catalogue: each key an HGNC designation such as \"EML4::ALK\", each value its annotation.")] Dictionary<string, string> knownFusions,
        [Description("true: the sequencing could not resolve which partner is 5', so the reciprocal designation is tried as well and a match there is reported as reciprocal. false (default): the orientation is trusted.")] bool orientationAmbiguous = false)
    {
        ArgumentNullException.ThrowIfNull(knownFusions);

        var match = OncologyAnalyzer.MatchKnownFusions(
            ToFusionCall(fusion, nameof(fusion)), knownFusions, orientationAmbiguous);

        return new MatchKnownFusionsResult(
            match.Designation, match.IsKnown, match.Annotation, match.IsReciprocalMatch);
    }

    #endregion

    #region Breakpoints and chimeric protein (ONCO-FUSION-003)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.AnalyzeBreakpoint(FusionBreakpoint)</c>: whether both breakpoints are
    /// in coding sequence and what the junction does to the reading frame
    /// (Murphy and Elemento 2016, AGFusion; Uhrig et al. 2021, Arriba breakpoint sites).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="fusion">The fusion junction.</param>
    /// <returns>The breakpoint analysis.</returns>
    [McpServerTool(Name = "analyze_fusion_breakpoint", Title = "Oncology — Analyze Fusion Breakpoint", ReadOnly = true, OpenWorld = false)]
    [Description("Analyse a fusion junction: whether both breakpoints fall in coding sequence and whether the junction is InFrame, OutOfFrame, StopCodon or NotPredicted (AGFusion model.py; Arriba breakpoint-site vocabulary)." + ResearchGrade)]
    public static AnalyzeFusionBreakpointResult AnalyzeFusionBreakpoint(
        [Description("The fusion junction with its partner genes, breakpoint sites and coding-frame inputs.")] FusionBreakpointItem fusion)
    {
        var analysis = OncologyAnalyzer.AnalyzeBreakpoint(ToFusionBreakpoint(fusion, nameof(fusion)));
        return new AnalyzeFusionBreakpointResult(
            analysis.Gene5Prime,
            analysis.Gene3Prime,
            analysis.Site5Prime.ToString(),
            analysis.Site3Prime.ToString(),
            analysis.BreakpointInCoding,
            analysis.FrameStatus.ToString());
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.PredictFusionProtein(FusionBreakpoint, (string, string))</c>: joins the 5' prefix to
    /// the 3' suffix and translates the chimeric coding sequence
    /// (Murphy and Elemento 2016, AGFusion <c>model.py</c>; NCBI translation table 1).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="fusion">The fusion junction.</param>
    /// <param name="fivePrimeCds">Coding sequence of the 5' partner.</param>
    /// <param name="threePrimeCds">Coding sequence of the 3' partner.</param>
    /// <returns>The chimeric coding sequence with its peptide and frame effect.</returns>
    [McpServerTool(Name = "predict_fusion_protein", Title = "Oncology — Predict Fusion Protein", ReadOnly = true, OpenWorld = false)]
    [Description("Predict the chimeric protein of a fusion: the 5' coding prefix is joined to the 3' coding suffix and translated with NCBI table 1, reporting the peptide, the frame effect and whether a premature stop codon appears (AGFusion model.py; Murphy and Elemento 2016)." + ResearchGrade)]
    public static PredictFusionProteinResult PredictFusionProtein(
        [Description("The fusion junction; its 5' coding-base count is the prefix length and its 3' start phase the suffix start.")] FusionBreakpointItem fusion,
        [Description("Coding sequence of the 5' partner: A, C, G and T only.")] string fivePrimeCds,
        [Description("Coding sequence of the 3' partner: A, C, G and T only.")] string threePrimeCds)
    {
        RequireDnaSequence(fivePrimeCds, nameof(fivePrimeCds));
        RequireDnaSequence(threePrimeCds, nameof(threePrimeCds));

        var prediction = OncologyAnalyzer.PredictFusionProtein(
            ToFusionBreakpoint(fusion, nameof(fusion)), (fivePrimeCds, threePrimeCds));

        return new PredictFusionProteinResult(
            prediction.ChimericCds,
            prediction.Peptide,
            prediction.Effect.ToString(),
            prediction.HasPrematureStop,
            prediction.InFrameWithMutation);
    }

    #endregion

    #region Argument shaping

    private static OncologyAnalyzer.FusionCandidate ToFusionCandidate(
        FusionCandidateItem candidate, string parameterName)
    {
        RequireNotNull(candidate, parameterName);
        RequireSymbol(candidate.Gene5Prime, parameterName);
        RequireSymbol(candidate.Gene3Prime, parameterName);
        RequireNonNegative(candidate.SplitReads5Prime, parameterName);
        RequireNonNegative(candidate.SplitReads3Prime, parameterName);
        RequireNonNegative(candidate.DiscordantMates, parameterName);

        return new OncologyAnalyzer.FusionCandidate(
            candidate.Gene5Prime,
            candidate.Gene3Prime,
            candidate.SplitReads5Prime,
            candidate.SplitReads3Prime,
            candidate.DiscordantMates);
    }

    private static OncologyAnalyzer.FusionCall ToFusionCall(FusionCallItem fusion, string parameterName)
    {
        RequireNotNull(fusion, parameterName);
        RequireSymbol(fusion.Gene5Prime, parameterName);
        RequireSymbol(fusion.Gene3Prime, parameterName);
        RequireNonNegative(fusion.JunctionReads, parameterName);
        RequireNonNegative(fusion.DiscordantMates, parameterName);
        RequireNonNegative(fusion.TotalSupport, parameterName);

        return new OncologyAnalyzer.FusionCall(
            fusion.Gene5Prime,
            fusion.Gene3Prime,
            fusion.JunctionReads,
            fusion.DiscordantMates,
            fusion.TotalSupport,
            ParseEnum<OncologyAnalyzer.FusionReadingFrame>(fusion.ReadingFrame, parameterName),
            IsReadThrough: fusion.IsReadThrough);
    }

    private static OncologyAnalyzer.FusionBreakpoint ToFusionBreakpoint(
        FusionBreakpointItem fusion, string parameterName)
    {
        RequireNotNull(fusion, parameterName);
        RequireSymbol(fusion.Gene5Prime, parameterName);
        RequireSymbol(fusion.Gene3Prime, parameterName);
        RequireNonNegative(fusion.FivePrimeCodingBases, parameterName);

        // AGFusion reads the 3' partner from a codon offset, so the phase is one of 0, 1 or 2.
        if (fusion.ThreePrimeStartPhase is < 0 or > 2)
        {
            throw new ArgumentException(
                $"A coding-start phase is a codon offset of 0, 1 or 2 (got {fusion.ThreePrimeStartPhase}).",
                parameterName);
        }

        return new OncologyAnalyzer.FusionBreakpoint(
            fusion.Gene5Prime,
            fusion.Gene3Prime,
            ParseEnum<OncologyAnalyzer.BreakpointSite>(fusion.Site5Prime, parameterName),
            ParseEnum<OncologyAnalyzer.BreakpointSite>(fusion.Site3Prime, parameterName),
            fusion.FivePrimeCodingBases,
            fusion.ThreePrimeStartPhase,
            fusion.FivePrimeStopCodonRetained,
            fusion.ThreePrimeCodingBases);
    }

    #endregion
}
