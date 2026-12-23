using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Tumour mutational burden and microsatellite instability. Bindings over
/// <c>OncologyAnalyzer.TmbMsi.cs</c> (units ONCO-TMB-001 and ONCO-MSI-001).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region TMB (ONCO-TMB-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateTMB(int, double)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs</c>): TMB is the
    /// mutation count divided by the sequenced coding region in megabases
    /// (Chalmers et al. 2017, Genome Medicine 9:34).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="mutationCount">Counted somatic mutations.</param>
    /// <param name="targetRegionMb">Sequenced coding region in megabases.</param>
    /// <returns>The TMB in mutations per megabase.</returns>
    [McpServerTool(Name = "calculate_tmb", Title = "Oncology — Tumour Mutational Burden", ReadOnly = true, OpenWorld = false)]
    [Description("Tumour mutational burden in mutations per megabase: the counted somatic mutations divided by the sequenced coding region in megabases (Chalmers et al. 2017, Genome Medicine 9:34)." + ResearchGrade)]
    public static TmbResult CalculateTmb(
        [Description("Number of counted somatic mutations (>= 0).")] int mutationCount,
        [Description("Size of the sequenced coding region in megabases (finite, > 0); TMB is undefined at 0 Mb.")] double targetRegionMb)
        => new(OncologyAnalyzer.CalculateTMB(mutationCount, targetRegionMb));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateTMB(IEnumerable&lt;SomaticCall&gt;, double)</c>: counts the
    /// calls whose status is <c>Somatic</c> and divides by the region size
    /// (Chalmers et al. 2017, Genome Medicine 9:34).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="calls">Somatic calls, e.g. the result of call_somatic_mutations.</param>
    /// <param name="targetRegionMb">Sequenced coding region in megabases.</param>
    /// <returns>The TMB in mutations per megabase.</returns>
    [McpServerTool(Name = "calculate_tmb_from_somatic_calls", Title = "Oncology — TMB from Somatic Calls", ReadOnly = true, OpenWorld = false)]
    [Description("Tumour mutational burden from classified somatic calls: only calls with status Somatic are counted, then divided by the sequenced coding region in megabases (Chalmers et al. 2017, Genome Medicine 9:34)." + ResearchGrade)]
    public static TmbResult CalculateTmbFromSomaticCalls(
        [Description("Classified calls; germline and not-detected calls are excluded from the numerator.")] SomaticCallItem[] calls,
        [Description("Size of the sequenced coding region in megabases (finite, > 0).")] double targetRegionMb)
    {
        ArgumentNullException.ThrowIfNull(calls);

        var library = new OncologyAnalyzer.SomaticCall[calls.Length];
        for (int i = 0; i < calls.Length; i++)
        {
            library[i] = ToSomaticCall(calls[i], nameof(calls));
        }

        return new TmbResult(OncologyAnalyzer.CalculateTMB(library, targetRegionMb));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CalculateTMB(IEnumerable&lt;TmbVariant&gt;, double, TmbCountingRules)</c>: applies
    /// the named assay counting rules (germline and non-coding variants are always removed) and divides the
    /// surviving count by the region size (Chalmers et al. 2017, Genome Medicine 9:34; FDA SSED
    /// P170019/S016; Marcus et al. 2021).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">Annotated tumour variants, one entry per variant.</param>
    /// <param name="targetRegionMb">Sequenced coding region in megabases.</param>
    /// <param name="countingRules">Name of the bundled counting-rule preset.</param>
    /// <returns>The TMB in mutations per megabase.</returns>
    [McpServerTool(Name = "calculate_tmb_from_variants", Title = "Oncology — TMB from Annotated Variants", ReadOnly = true, OpenWorld = false)]
    [Description("Tumour mutational burden from annotated variants under a named assay counting rule (foundation_one_cdx, chalmers_2017 or non_synonymous_exome); germline and non-coding variants are always excluded (Chalmers et al. 2017, Genome Medicine 9:34; FDA SSED P170019/S016; Marcus et al. 2021)." + ResearchGrade)]
    public static TmbResult CalculateTmbFromVariants(
        [Description("Annotated tumour variants with effect, tumour VAF, germline flag and driver flag.")] TmbVariantItem[] variants,
        [Description("Size of the sequenced coding region in megabases (finite, > 0).")] double targetRegionMb,
        [Description("Counting-rule preset, case-insensitive: foundation_one_cdx (VAF >= 0.05, synonymous counted, drivers removed), chalmers_2017 (no VAF floor, synonymous counted, drivers removed) or non_synonymous_exome (non-synonymous only, drivers kept).")] string countingRules)
    {
        ArgumentNullException.ThrowIfNull(variants);
        OncologyAnalyzer.TmbCountingRules rules = ParseTmbCountingRules(countingRules);

        var library = new OncologyAnalyzer.TmbVariant[variants.Length];
        for (int i = 0; i < variants.Length; i++)
        {
            TmbVariantItem variant = variants[i];
            RequireNotNull(variant, nameof(variants));
            library[i] = new OncologyAnalyzer.TmbVariant(
                ParseEnum<OncologyAnalyzer.TmbVariantEffect>(variant.Effect, nameof(variants)),
                variant.TumorVaf,
                variant.IsGermline,
                variant.IsKnownOrLikelyDriver);
        }

        return new TmbResult(OncologyAnalyzer.CalculateTMB(library, targetRegionMb, rules));
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyTMB(double)</c>: TMB-high is defined inclusively at
    /// 10 mutations per megabase (FDA approval of pembrolizumab for TMB-H solid tumours;
    /// Marcus et al. 2021).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="tmb">Tumour mutational burden in mutations per megabase.</param>
    /// <returns>The TMB status name.</returns>
    [McpServerTool(Name = "classify_tmb", Title = "Oncology — Classify TMB", ReadOnly = true, OpenWorld = false)]
    [Description("Classify a tumour mutational burden as Low or High against the FDA TMB-H definition of at least 10 mutations per megabase (inclusive; Marcus et al. 2021)." + ResearchGrade)]
    public static ClassifyTmbResult ClassifyTmb(
        [Description("Tumour mutational burden in mutations per megabase (finite, >= 0).")] double tmb)
        => new(OncologyAnalyzer.ClassifyTMB(tmb).ToString());

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyTmbTier(double)</c>: the three-band FoundationOne tier
    /// (low below 6, intermediate 6 to 20, high from 20 mutations per megabase).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="tmb">Tumour mutational burden in mutations per megabase.</param>
    /// <returns>The TMB tier name.</returns>
    [McpServerTool(Name = "classify_tmb_tier", Title = "Oncology — Classify TMB Tier", ReadOnly = true, OpenWorld = false)]
    [Description("Classify a tumour mutational burden into the three FoundationOne bands: Low below 6, Intermediate from 6, High from 20 mutations per megabase." + ResearchGrade)]
    public static ClassifyTmbTierResult ClassifyTmbTier(
        [Description("Tumour mutational burden in mutations per megabase (finite, >= 0).")] double tmb)
        => new(OncologyAnalyzer.ClassifyTmbTier(tmb).ToString());

    // The three bundled TmbCountingRules presets are selected by name (Evidence D-3): the preset itself is
    // library data, not a tool.
    private static OncologyAnalyzer.TmbCountingRules ParseTmbCountingRules(string? name)
    {
        if (string.IsNullOrWhiteSpace(name))
        {
            throw new ArgumentException(
                "A counting-rule preset is required; allowed names: foundation_one_cdx, chalmers_2017, non_synonymous_exome.",
                nameof(name));
        }

        return name.Trim().ToLowerInvariant() switch
        {
            "foundation_one_cdx" => OncologyAnalyzer.TmbCountingRules.FoundationOneCdx,
            "chalmers_2017" => OncologyAnalyzer.TmbCountingRules.Chalmers2017,
            "non_synonymous_exome" => OncologyAnalyzer.TmbCountingRules.NonSynonymousExome,
            _ => throw new ArgumentException(
                $"Unknown counting-rule preset '{name}'; allowed names: foundation_one_cdx, chalmers_2017, non_synonymous_exome.",
                nameof(name)),
        };
    }

    #endregion

    #region MSI (ONCO-MSI-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateMSIScore(int, int)</c>: the MSI score is the number of
    /// unstable microsatellite sites over all valid sites (MSIsensor2; Niu et al. 2014).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="unstableLoci">Unstable microsatellite loci.</param>
    /// <param name="totalLoci">Valid (evaluable) microsatellite loci.</param>
    /// <returns>The MSI score.</returns>
    [McpServerTool(Name = "msi_score", Title = "Oncology — MSI Score", ReadOnly = true, OpenWorld = false)]
    [Description("Microsatellite-instability score: unstable microsatellite sites divided by all valid sites (MSIsensor2 README; Niu et al. 2014)." + ResearchGrade)]
    public static MsiScoreResult MsiScore(
        [Description("Number of unstable loci (0 <= unstableLoci <= totalLoci).")] int unstableLoci,
        [Description("Number of valid, evaluable loci (> 0); the score is undefined without one.")] int totalLoci)
        => new(OncologyAnalyzer.CalculateMSIScore(unstableLoci, totalLoci));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyMSIStatus(double)</c>: the MSIsensor2 cut-off is inclusive
    /// at a score of 0.20.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="score">MSI score in [0, 1].</param>
    /// <returns>The MSI status name.</returns>
    [McpServerTool(Name = "classify_msi_status", Title = "Oncology — Classify MSI Status", ReadOnly = true, OpenWorld = false)]
    [Description("Classify an MSI score against the MSIsensor2 cut-off: a score of at least 20 % is MSI_High, otherwise MSS (MSIsensor2 README)." + ResearchGrade)]
    public static ClassifyMsiStatusResult ClassifyMsiStatus(
        [Description("MSI score in [0, 1] (finite).")] double score)
        => new(OncologyAnalyzer.ClassifyMSIStatus(score).ToString());

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifyBethesdaPanel(int, int, double)</c>: on the five-marker
    /// Bethesda reference panel two or more unstable markers are MSI-High and one is MSI-Low
    /// (Boland et al. 1998, Cancer Research 58:5248-5257); a larger panel uses the fraction cut-off.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="unstableMarkers">Unstable markers.</param>
    /// <param name="totalMarkers">Markers in the panel.</param>
    /// <param name="largePanelMsiHighFraction">MSI-High fraction for panels larger than five markers.</param>
    /// <returns>The MSI status name.</returns>
    [McpServerTool(Name = "classify_bethesda_panel", Title = "Oncology — Classify Bethesda Panel", ReadOnly = true, OpenWorld = false)]
    [Description("Classify a Bethesda marker panel: on the five-marker reference panel two or more unstable markers are MSI_High and one is MSI_Low; a larger panel uses the MSI-High fraction (default 0.30) (Boland et al. 1998, Cancer Research 58:5248-5257)." + ResearchGrade)]
    public static ClassifyBethesdaPanelResult ClassifyBethesdaPanel(
        [Description("Number of unstable markers (0 <= unstableMarkers <= totalMarkers).")] int unstableMarkers,
        [Description("Number of markers in the panel (> 0).")] int totalMarkers,
        [Description("MSI-High fraction applied to panels larger than five markers, in (0, 1]; library default 0.30.")] double largePanelMsiHighFraction = OncologyAnalyzer.BethesdaLargePanelMsiHighFraction)
        => new(OncologyAnalyzer
            .ClassifyBethesdaPanel(unstableMarkers, totalMarkers, largePanelMsiHighFraction)
            .ToString());

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.DetectMSI(IEnumerable&lt;bool&gt;)</c>: counts the unstable loci of
    /// the flag vector, scores them and classifies the score (MSIsensor2; Niu et al. 2014).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="locusUnstableFlags">One flag per evaluated locus; true = unstable.</param>
    /// <returns>Counts, score and status of the sample.</returns>
    [McpServerTool(Name = "detect_msi", Title = "Oncology — Detect MSI", ReadOnly = true, OpenWorld = false)]
    [Description("Detect microsatellite instability from per-locus instability flags: counts the unstable loci, divides by the evaluated loci and classifies the score against the MSIsensor2 cut-off (MSIsensor2 README; Niu et al. 2014)." + ResearchGrade)]
    public static DetectMsiResult DetectMsi(
        [Description("One flag per evaluated microsatellite locus; true = unstable. At least one locus is required.")] bool[] locusUnstableFlags)
    {
        ArgumentNullException.ThrowIfNull(locusUnstableFlags);
        var result = OncologyAnalyzer.DetectMSI(locusUnstableFlags);
        return new DetectMsiResult(result.UnstableLoci, result.TotalLoci, result.Score, result.Status.ToString());
    }

    #endregion
}
