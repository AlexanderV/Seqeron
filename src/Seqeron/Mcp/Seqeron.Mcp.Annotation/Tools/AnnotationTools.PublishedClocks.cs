using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Mcp.Annotation.Tools;

/// <summary>Result of dnam_telomere_length.</summary>
public record DnamTelomereLengthResult(double TelomereLengthKb);

/// <summary>Result of grimage: DNAmGrimAge, the Cox linear predictor and the DNAm surrogates.</summary>
public record GrimAgeToolResult(double GrimAge, double CoxScore, IReadOnlyDictionary<string, double> Surrogates);

/// <summary>Result of grimage_acceleration: AgeAccelGrim of every sample.</summary>
public record GrimAgeAccelerationResult(IReadOnlyList<double> AgeAcceleration);

/// <summary>Result of dunedin_pace: one pace of aging per sample (null where the package returns NA).</summary>
public record DunedinPaceToolResult(IReadOnlyList<double?> Pace);

/// <summary>Result of zhang_epigenetic_age: one age per sample (null where undefined).</summary>
public record ZhangEpigeneticAgeResult(IReadOnlyList<double?> Ages);

/// <summary>MCP tools of the further published epigenetic clocks (audit R5-A7); every tool delegates to <see cref="EpigeneticsAnalyzer"/>.</summary>
public partial class AnnotationTools
{
    private static IReadOnlyDictionary<string, double>? ParseClockReference(string referenceSet, Dictionary<string, double>? referenceMeans, out EpigeneticsAnalyzer.ClockReferencePlatform platform)
    {
        platform = ParseDmrChoice(referenceSet, nameof(referenceSet),
            ("sesame450k", EpigeneticsAnalyzer.ClockReferencePlatform.Hm450), ("sesame_epic", EpigeneticsAnalyzer.ClockReferencePlatform.Epic));
        return referenceMeans;
    }

    private static EpigeneticsAnalyzer.ClockMissingCpGHandling ParseMissingHandling(string? name) =>
        name is null
            ? EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans
            : ParseDmrChoice(name, nameof(name),
                ("ImputeReferenceMeans", EpigeneticsAnalyzer.ClockMissingCpGHandling.ImputeReferenceMeans),
                ("Throw", EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw),
                ("Skip", EpigeneticsAnalyzer.ClockMissingCpGHandling.Skip));

    /// <summary>DNAm telomere length (Lu 2019).</summary>
    [McpServerTool(Name = "dnam_telomere_length", Title = "Epigenetics — DNAm Telomere Length (DNAmTL)", ReadOnly = true)]
    [Description("DNA-methylation estimator of leukocyte telomere length, DNAmTL (Lu et al. 2019, Aging 11:5895): 7.924780053 + Σ coef · β over 140 CpGs, in kilobases (no transform). Missing (absent or NaN) CpGs are imputed by default with the Sesame blood medians as biolearn (referenceSet 'sesame_epic' for EPIC-array data, or referenceMeans).")]
    public static DnamTelomereLengthResult DnamTelomereLength(
        [Description("Methylation values at the clock CpGs (CpG ID → β 0..1)")] Dictionary<string, double> methylationAtClockCpGs,
        [Description("Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip' (= β 0, not a published procedure)")] string? missingCpGHandling = null,
        [Description("Reference mean β per CpG for imputation (overrides referenceSet)")] Dictionary<string, double>? referenceMeans = null,
        [Description("Built-in imputation reference: 'sesame450k' (default, as biolearn) or 'sesame_epic'")] string referenceSet = "sesame450k")
    {
        if (methylationAtClockCpGs is null || methylationAtClockCpGs.Count == 0)
            throw new ArgumentException("Methylation map cannot be null or empty", nameof(methylationAtClockCpGs));
        var reference = ParseClockReference(referenceSet, referenceMeans, out var platform);
        return new DnamTelomereLengthResult(EpigeneticsAnalyzer.CalculateDnamTelomereLength(
            methylationAtClockCpGs, ParseMissingHandling(missingCpGHandling), reference, platform));
    }

    /// <summary>GrimAge / GrimAge2.</summary>
    [McpServerTool(Name = "grimage", Title = "Epigenetics — GrimAge / GrimAge2", ReadOnly = true)]
    [Description("DNAmGrimAge (Lu 2019, version 'v1') or GrimAge2 (Lu 2022, 'v2', default) of one sample: DNAm surrogates of plasma proteins and pack-years (+ log CRP and log HbA1c in v2) from the CpG β-values and the chronological age, then the Cox score COX = Σ weight · (surrogates, age, female) calibrated to years, (COX − m_cox) / sd_cox · sd_age + m_age. Missing CpGs are imputed by default with the Sesame blood medians as biolearn. Clock Foundation / UCLA licence terms apply to commercial use.")]
    public static GrimAgeToolResult GrimAge(
        [Description("Methylation values (CpG ID → β 0..1)")] Dictionary<string, double> methylationAtClockCpGs,
        [Description("Chronological age in years")] double chronologicalAge,
        [Description("True for a female sample")] bool isFemale,
        [Description("'v2' (GrimAge2, default) or 'v1' (GrimAge)")] string version = "v2",
        [Description("Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip' (= β 0, not a published procedure)")] string? missingCpGHandling = null,
        [Description("Reference mean β per CpG for imputation (overrides referenceSet)")] Dictionary<string, double>? referenceMeans = null,
        [Description("Built-in imputation reference: 'sesame450k' (default, as biolearn) or 'sesame_epic'")] string referenceSet = "sesame450k")
    {
        if (methylationAtClockCpGs is null || methylationAtClockCpGs.Count == 0)
            throw new ArgumentException("Methylation map cannot be null or empty", nameof(methylationAtClockCpGs));
        var grimVersion = ParseDmrChoice(version, nameof(version),
            ("v1", EpigeneticsAnalyzer.GrimAgeVersion.V1), ("v2", EpigeneticsAnalyzer.GrimAgeVersion.V2));
        var reference = ParseClockReference(referenceSet, referenceMeans, out var platform);
        var result = EpigeneticsAnalyzer.CalculateGrimAge(
            methylationAtClockCpGs, chronologicalAge, isFemale, grimVersion, ParseMissingHandling(missingCpGHandling), reference, platform);
        return new GrimAgeToolResult(result.DnamGrimAge, result.CoxScore, result.Surrogates);
    }

    /// <summary>AgeAccelGrim.</summary>
    [McpServerTool(Name = "grimage_acceleration", Title = "Epigenetics — GrimAge Age Acceleration", ReadOnly = true)]
    [Description("AgeAccelGrim of a cohort: the residuals of DNAmGrimAge regressed on chronological age (ordinary least squares with intercept, as biolearn's GrimageModel).")]
    public static GrimAgeAccelerationResult GrimAgeAcceleration(
        [Description("Chronological ages of the samples")] double[] chronologicalAges,
        [Description("DNAmGrimAge of the samples, same order (from grimage)")] double[] grimAges)
    {
        ArgumentNullException.ThrowIfNull(chronologicalAges);
        ArgumentNullException.ThrowIfNull(grimAges);
        return new GrimAgeAccelerationResult(EpigeneticsAnalyzer.CalculateGrimAgeAcceleration(chronologicalAges, grimAges));
    }

    /// <summary>DunedinPACE.</summary>
    [McpServerTool(Name = "dunedin_pace", Title = "Epigenetics — DunedinPACE", ReadOnly = true)]
    [Description("DunedinPACE pace of aging (Belsky et al. 2022) of a cohort as the official PACEProjector: requires the proportion of the 173 model and 20,000 gold-standard probes, adds absent gold-standard probes with their gold mean, removes samples with too many missing probes, imputes probes missing in a few samples with the cohort mean and in many with the Dunedin model mean, quantile-normalises every sample to the gold-standard means and returns -1.9498585554021499 + Σ weight · β. EPICv2 replicate suffixes (TC / BC) are averaged and the proportion lowered to 0.7. The score depends on the cohort: pass whole cohorts. Null = NA.")]
    public static DunedinPaceToolResult DunedinPace(
        [Description("One probe ID → β map per sample (whole array; NaN or absent = missing)")] IReadOnlyList<Dictionary<string, double>> samples,
        [Description("Minimum proportion of probes required (package default 0.8)")] double proportionOfProbesRequired = 0.8)
    {
        ArgumentNullException.ThrowIfNull(samples);
        if (samples.Count == 0 || samples.Any(s => s is null))
            throw new ArgumentException("samples must hold at least one non-null sample.", nameof(samples));
        var scores = EpigeneticsAnalyzer.CalculateDunedinPace(
            samples.Select(s => (IReadOnlyDictionary<string, double>)s).ToList(), proportionOfProbesRequired);
        return new DunedinPaceToolResult(scores.Select(v => double.IsNaN(v) ? (double?)null : v).ToList());
    }

    /// <summary>Zhang 2019 elastic net.</summary>
    [McpServerTool(Name = "zhang_epigenetic_age", Title = "Epigenetics — Zhang 2019 Elastic-Net Age", ReadOnly = true)]
    [Description("DNAm age of a cohort by the Zhang et al. (2019, Genome Med 11:54) elastic-net predictor, exactly the authors' pred.R: a missing β takes the mean of that CpG over the samples that have it (a CpG missing everywhere is dropped), every sample is standardised over ALL its CpGs (z-score), then 65.79295 + Σ coef · z over the 514 clock CpGs found in the data (a missing clock CpG is skipped, as the script, unless missingCpGHandling is 'Throw'). Pass the whole array of every sample, not only the clock CpGs. Null = undefined (zero standard deviation).")]
    public static ZhangEpigeneticAgeResult ZhangEpigeneticAge(
        [Description("One CpG ID → β map per sample, each over the whole array")] IReadOnlyList<Dictionary<string, double>> samples,
        [Description("Missing clock CpGs: 'Skip' (default, the authors' script) or 'Throw'")] string missingCpGHandling = "Skip")
    {
        ArgumentNullException.ThrowIfNull(samples);
        if (samples.Count == 0 || samples.Any(s => s is null))
            throw new ArgumentException("samples must hold at least one non-null sample.", nameof(samples));
        var handling = ParseDmrChoice(missingCpGHandling, nameof(missingCpGHandling),
            ("Skip", EpigeneticsAnalyzer.ClockMissingCpGHandling.Skip), ("Throw", EpigeneticsAnalyzer.ClockMissingCpGHandling.Throw));
        var ages = EpigeneticsAnalyzer.CalculateZhangElasticNetAges(
            samples.Select(s => (IReadOnlyDictionary<string, double>)s).ToList(), handling);
        return new ZhangEpigeneticAgeResult(ages.Select(v => double.IsNaN(v) ? (double?)null : v).ToList());
    }
}
