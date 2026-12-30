using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Mcp.Annotation.Tools;

/// <summary>Result of published_clock / epitoc2 / miage: one clock value.</summary>
public record PublishedClockValueResult(string Clock, double Value, int ClockCpGs);

/// <summary>Result of zhang_blup_age / dunedin_poam38: one value per sample (null = NA).</summary>
public record CohortClockResult(IReadOnlyList<double?> Values);

/// <summary>MCP tools of the further published clocks (audit R6-A5); every tool delegates to <see cref="EpigeneticsAnalyzer"/>.</summary>
public partial class AnnotationTools
{
    private static readonly (string Name, EpigeneticsAnalyzer.FurtherPublishedClock Clock)[] FurtherClockNames =
    [
        ("bohlin", EpigeneticsAnalyzer.FurtherPublishedClock.Bohlin), ("knight", EpigeneticsAnalyzer.FurtherPublishedClock.Knight),
        ("lee_control", EpigeneticsAnalyzer.FurtherPublishedClock.LeeControl), ("lee_robust", EpigeneticsAnalyzer.FurtherPublishedClock.LeeRobust),
        ("lee_refined_robust", EpigeneticsAnalyzer.FurtherPublishedClock.LeeRefinedRobust), ("mayne", EpigeneticsAnalyzer.FurtherPublishedClock.Mayne),
        ("zhang_mortality", EpigeneticsAnalyzer.FurtherPublishedClock.ZhangMortality), ("dunedinpoam38", EpigeneticsAnalyzer.FurtherPublishedClock.DunedinPoAm38),
        ("hrsinch_phenoage", EpigeneticsAnalyzer.FurtherPublishedClock.HrsInChPhenoAge), ("ying_adaptage", EpigeneticsAnalyzer.FurtherPublishedClock.YingAdaptAge),
        ("ying_causage", EpigeneticsAnalyzer.FurtherPublishedClock.YingCausAge), ("ying_damage", EpigeneticsAnalyzer.FurtherPublishedClock.YingDamAge),
        ("epitoc1", EpigeneticsAnalyzer.FurtherPublishedClock.EpiToc1), ("stoch", EpigeneticsAnalyzer.FurtherPublishedClock.StocH),
        ("stocp", EpigeneticsAnalyzer.FurtherPublishedClock.StocP), ("stocz", EpigeneticsAnalyzer.FurtherPublishedClock.StocZ),
        ("dnamclockcortical", EpigeneticsAnalyzer.FurtherPublishedClock.DnamClockCortical),
    ];

    private static void RequireMethylationMap(Dictionary<string, double>? map)
    {
        if (map is null || map.Count == 0)
            throw new ArgumentException("Methylation map cannot be null or empty", nameof(map));
    }

    /// <summary>One of the published linear clocks of the biolearn / pyaging catalogues.</summary>
    [McpServerTool(Name = "published_clock", Title = "Epigenetics — Further Published Clocks (Bohlin, Knight, Lee, Mayne, Zhang 2017, PoAm38, HRSInCH, Ying, EpiTOC1, Stoc*, Cortical)", ReadOnly = true)]
    [Description("Value of one published DNA-methylation clock: bohlin (cord-blood gestational age, days), knight (weeks), lee_control / lee_robust / lee_refined_robust and mayne (placental gestational age, weeks), zhang_mortality (Zhang 2017 10-CpG mortality score), dunedinpoam38 (pace of ageing), hrsinch_phenoage, ying_adaptage / ying_causage / ying_damage, epitoc1 (mean β of 385 CpGs), stoch / stocp / stocz (stochastic clocks), dnamclockcortical (Shireby 2020, brain). Σ coef · β + intercept with the clock's transform. Missing (absent or NaN) CpGs are imputed by default with the Sesame blood medians as biolearn (DunedinPoAm38 and the cortical clock default to the authors' reference means); referenceSet 'sesame_epic' for EPIC data, or referenceMeans.")]
    public static PublishedClockValueResult PublishedClock(
        [Description("Clock name: bohlin, knight, lee_control, lee_robust, lee_refined_robust, mayne, zhang_mortality, dunedinpoam38, hrsinch_phenoage, ying_adaptage, ying_causage, ying_damage, epitoc1, stoch, stocp, stocz, dnamclockcortical")] string clock,
        [Description("Methylation values at the clock CpGs (CpG ID → β 0..1)")] Dictionary<string, double> methylationAtClockCpGs,
        [Description("Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip' (EpiTOC1: mean of the present CpGs; others: β 0, not a published procedure)")] string? missingCpGHandling = null,
        [Description("Reference mean β per CpG for imputation (overrides referenceSet)")] Dictionary<string, double>? referenceMeans = null,
        [Description("Built-in imputation reference: 'sesame450k' (default) or 'sesame_epic'")] string referenceSet = "sesame450k")
    {
        RequireMethylationMap(methylationAtClockCpGs);
        var choice = ParseDmrChoice(clock, nameof(clock), FurtherClockNames);
        var reference = ParseClockReference(referenceSet, referenceMeans, out var platform);
        double value = EpigeneticsAnalyzer.CalculateFurtherClock(choice, methylationAtClockCpGs, ParseMissingHandling(missingCpGHandling), reference, platform);
        return new PublishedClockValueResult(clock.Trim().ToLowerInvariant(), value, EpigeneticsAnalyzer.GetFurtherClockCoefficients(choice).Count);
    }

    /// <summary>EpiTOC2.</summary>
    [McpServerTool(Name = "epitoc2", Title = "Epigenetics — EpiTOC2 Mitotic Clock", ReadOnly = true)]
    [Description("EpiTOC2 total number of stem-cell divisions per stem cell (Teschendorff 2020, Genome Med 12:56) over 163 CpGs: 2 · mean((β − β0) / (δ · (1 − β0))). Missing CpGs are imputed with the Sesame blood medians as biolearn; 'Skip' averages the present CpGs (na.rm).")]
    public static PublishedClockValueResult Epitoc2(
        [Description("Methylation values (CpG ID → β 0..1)")] Dictionary<string, double> methylationAtClockCpGs,
        [Description("Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip'")] string? missingCpGHandling = null,
        [Description("Reference mean β per CpG for imputation (overrides referenceSet)")] Dictionary<string, double>? referenceMeans = null,
        [Description("Built-in imputation reference: 'sesame450k' (default) or 'sesame_epic'")] string referenceSet = "sesame450k")
    {
        RequireMethylationMap(methylationAtClockCpGs);
        var reference = ParseClockReference(referenceSet, referenceMeans, out var platform);
        return new PublishedClockValueResult("epitoc2", EpigeneticsAnalyzer.CalculateEpiToc2(methylationAtClockCpGs, ParseMissingHandling(missingCpGHandling), reference, platform),
            EpigeneticsAnalyzer.EpiToc2Parameters.Count);
    }

    /// <summary>MiAge.</summary>
    [McpServerTool(Name = "miage", Title = "Epigenetics — MiAge Mitotic Age", ReadOnly = true)]
    [Description("MiAge epigenetic mitotic age (Youn & Wang 2018, Oncotarget 9:3) over 268 CpGs: the age n in [10, 10000] minimising Σ (c + bⁿ⁻¹ · d − β)² (bounded scalar minimisation as biolearn). Missing CpGs are imputed with the Sesame blood medians as biolearn; 'Skip' leaves them out of the objective (the authors' meffonym code).")]
    public static PublishedClockValueResult MiAge(
        [Description("Methylation values (CpG ID → β 0..1)")] Dictionary<string, double> methylationAtClockCpGs,
        [Description("Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip'")] string? missingCpGHandling = null,
        [Description("Reference mean β per CpG for imputation (overrides referenceSet)")] Dictionary<string, double>? referenceMeans = null,
        [Description("Built-in imputation reference: 'sesame450k' (default) or 'sesame_epic'")] string referenceSet = "sesame450k")
    {
        RequireMethylationMap(methylationAtClockCpGs);
        var reference = ParseClockReference(referenceSet, referenceMeans, out var platform);
        return new PublishedClockValueResult("miage", EpigeneticsAnalyzer.CalculateMiAge(methylationAtClockCpGs, ParseMissingHandling(missingCpGHandling), reference, platform),
            EpigeneticsAnalyzer.MiAgeParameters.Count);
    }

    /// <summary>Zhang 2019 BLUP.</summary>
    [McpServerTool(Name = "zhang_blup_age", Title = "Epigenetics — Zhang 2019 BLUP Age", ReadOnly = true)]
    [Description("DNAm age of a cohort by the Zhang et al. (2019, Genome Med 11:54) BLUP predictor (319,607 CpGs), exactly the authors' pred.R: a missing β takes the CpG's mean over the samples that have it, every sample is standardised over ALL its CpGs, then 91.15396 + Σ coef · z over the predictor CpGs found in the data. Pass whole arrays of every sample. Null = undefined (zero standard deviation).")]
    public static CohortClockResult ZhangBlupAge(
        [Description("One CpG ID → β map per sample, each over the whole array")] IReadOnlyList<Dictionary<string, double>> samples,
        [Description("Missing predictor CpGs: 'Skip' (default, the authors' script) or 'Throw'")] string missingCpGHandling = "Skip")
    {
        var cohort = RequireCohort(samples);
        var handling = ParseDmrChoice(missingCpGHandling, nameof(missingCpGHandling),
            ("Skip", EpigeneticsAnalyzer.ClockMissingCpGHandling.Skip), ("Throw", EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw));
        return new CohortClockResult(EpigeneticsAnalyzer.CalculateZhangBlupAges(cohort, handling).Select(v => double.IsNaN(v) ? (double?)null : v).ToList());
    }

    /// <summary>DunedinPoAm38.</summary>
    [McpServerTool(Name = "dunedin_poam38", Title = "Epigenetics — DunedinPoAm38", ReadOnly = true)]
    [Description("DunedinPoAm38 pace of ageing of a cohort as the authors' PoAmProjector (Belsky 2020, eLife 9:e54870; 46 probes): fewer than the required proportion of probes gives NA for all samples; a sample with too many missing probes gives NA; a probe missing in a few samples takes the cohort mean, in many the Dunedin model mean; −0.0692980470852994 + Σ weight · β. No quantile normalisation. The score depends on the cohort. Null = NA. Research use only (authors' licence).")]
    public static CohortClockResult DunedinPoAm38(
        [Description("One probe ID → β map per sample")] IReadOnlyList<Dictionary<string, double>> samples,
        [Description("Minimum proportion of probes required (package default 0.8)")] double proportionOfProbesRequired = 0.8)
    {
        var cohort = RequireCohort(samples);
        return new CohortClockResult(EpigeneticsAnalyzer.CalculateDunedinPoAm38(cohort, proportionOfProbesRequired).Select(v => double.IsNaN(v) ? (double?)null : v).ToList());
    }

    /// <summary>AltumAge.</summary>
    [McpServerTool(Name = "altumage", Title = "Epigenetics — AltumAge (neural-network multi-tissue age)", ReadOnly = true)]
    [Description("AltumAge epigenetic age in years (de Lima Camillo et al. 2022, npj Aging 8:1): β at 20,318 CpGs standardised with the training centre / scale, then a six-block batch-normalised SELU network (20318 → 32 → 32 → 32 → 32 → 32 → 1) computed in single precision like biolearn's AltumAgeModel. Missing CpGs are imputed by default with the Sesame blood medians as biolearn; 'Skip' sets them to β = 0 (biolearn 'none'); referenceMeans may carry the training centres (biolearn 'altumage_center').")]
    public static PublishedClockValueResult AltumAge(
        [Description("Methylation values (CpG ID → β 0..1)")] Dictionary<string, double> methylationAtClockCpGs,
        [Description("Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip' (= β 0, biolearn 'none')")] string? missingCpGHandling = null,
        [Description("Reference mean β per CpG for imputation (overrides referenceSet)")] Dictionary<string, double>? referenceMeans = null,
        [Description("Built-in imputation reference: 'sesame450k' (default) or 'sesame_epic'")] string referenceSet = "sesame450k")
    {
        RequireMethylationMap(methylationAtClockCpGs);
        var reference = ParseClockReference(referenceSet, referenceMeans, out var platform);
        return new PublishedClockValueResult("altumage", EpigeneticsAnalyzer.CalculateAltumAge(methylationAtClockCpGs, ParseMissingHandling(missingCpGHandling), reference, platform),
            EpigeneticsAnalyzer.AltumAgeCpGs.Count);
    }

    /// <summary>GP-age.</summary>
    [McpServerTool(Name = "gp_age", Title = "Epigenetics — GP-age (Gaussian-process age from a few CpGs)", ReadOnly = true)]
    [Description("GP-age blood epigenetic age in years (Varshavsky et al. 2023, Cell Rep Methods 3:100638): the posterior mean of the published Gaussian-process regression (RBF kernel over 8,085-8,337 training profiles) of 10, 30, 71 CpGs or the variants a, b, c (18, 32, 21 CpGs). Missing CpGs are imputed by default with the Sesame blood medians as biolearn; 'Skip' uses the training mean of the CpG.")]
    public static PublishedClockValueResult GpAge(
        [Description("Model: '10', '30', '71', 'a', 'b' or 'c'")] string model,
        [Description("Methylation values (CpG ID → β 0..1)")] Dictionary<string, double> methylationAtClockCpGs,
        [Description("Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip' (= training mean)")] string? missingCpGHandling = null,
        [Description("Reference mean β per CpG for imputation (overrides referenceSet)")] Dictionary<string, double>? referenceMeans = null,
        [Description("Built-in imputation reference: 'sesame450k' (default) or 'sesame_epic'")] string referenceSet = "sesame450k")
    {
        RequireMethylationMap(methylationAtClockCpGs);
        var choice = ParseDmrChoice(model, nameof(model), ("10", EpigeneticsAnalyzer.GpAgeModel.Cpgs10), ("30", EpigeneticsAnalyzer.GpAgeModel.Cpgs30),
            ("71", EpigeneticsAnalyzer.GpAgeModel.Cpgs71), ("a", EpigeneticsAnalyzer.GpAgeModel.ModelA), ("b", EpigeneticsAnalyzer.GpAgeModel.ModelB), ("c", EpigeneticsAnalyzer.GpAgeModel.ModelC));
        var reference = ParseClockReference(referenceSet, referenceMeans, out var platform);
        return new PublishedClockValueResult("gpage_" + model.Trim().ToLowerInvariant(),
            EpigeneticsAnalyzer.CalculateGpAge(choice, methylationAtClockCpGs, ParseMissingHandling(missingCpGHandling), reference, platform),
            EpigeneticsAnalyzer.GetGpAgeCpGs(choice).Count);
    }

    private static List<IReadOnlyDictionary<string, double>> RequireCohort(IReadOnlyList<Dictionary<string, double>> samples)
    {
        ArgumentNullException.ThrowIfNull(samples);
        if (samples.Count == 0 || samples.Any(s => s is null))
            throw new ArgumentException("samples must hold at least one non-null sample.", nameof(samples));
        return samples.Select(s => (IReadOnlyDictionary<string, double>)s).ToList();
    }
}
