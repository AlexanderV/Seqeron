using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Somatic calling and variant allele fraction. Bindings over
/// <c>OncologyAnalyzer.SomaticCalling.cs</c> (units ONCO-SOMATIC-001 and ONCO-VAF-001).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region Somatic calling (ONCO-SOMATIC-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CallSomaticMutations(IEnumerable&lt;VariantObservation&gt;, double, double)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs</c>): the
    /// tumour / matched-normal allele-fraction rule of Strelka
    /// (Saunders et al. 2012, Bioinformatics 28(14):1811-1817).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">Variants with tumour and matched-normal read counts.</param>
    /// <param name="tumorVafThreshold">Minimum tumour VAF for a variant to be detected.</param>
    /// <param name="normalVafThreshold">Maximum normal VAF for a detected variant to stay somatic.</param>
    /// <returns>One call per input variant.</returns>
    [McpServerTool(Name = "call_somatic_mutations", Title = "Oncology — Call Somatic Mutations", ReadOnly = true, OpenWorld = false)]
    [Description("Classify tumour / matched-normal variants as Somatic, Germline or NotDetected from their allele fractions, with a somatic confidence per call (Saunders et al. 2012, Bioinformatics 28(14):1811-1817)." + ResearchGrade)]
    public static CallSomaticMutationsResult CallSomaticMutations(
        [Description("Variants with tumour and matched-normal alt and total read counts.")] VariantObservationItem[] variants,
        [Description("Minimum tumour VAF for detection, in [0, 1]; library default 0.05.")] double tumorVafThreshold = OncologyAnalyzer.DefaultTumorVafThreshold,
        [Description("Maximum matched-normal VAF a somatic call may show, in [0, 1]; library default 0.01.")] double normalVafThreshold = OncologyAnalyzer.DefaultNormalVafThreshold)
        => new(ToSomaticCallItems(OncologyAnalyzer.CallSomaticMutations(
            ToVariantObservations(variants), tumorVafThreshold, normalVafThreshold)));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.FilterGermlineVariants(IEnumerable&lt;VariantObservation&gt;, double, double)</c>:
    /// the same classification, keeping only the somatic calls
    /// (Saunders et al. 2012, Bioinformatics 28(14):1811-1817).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">Variants with tumour and matched-normal read counts.</param>
    /// <param name="tumorVafThreshold">Minimum tumour VAF for a variant to be detected.</param>
    /// <param name="normalVafThreshold">Maximum normal VAF for a detected variant to stay somatic.</param>
    /// <returns>Only the calls whose status is Somatic.</returns>
    [McpServerTool(Name = "filter_germline_variants", Title = "Oncology — Filter Germline Variants", ReadOnly = true, OpenWorld = false)]
    [Description("Keep only the somatic calls of a tumour / matched-normal variant set: germline and not-detected variants are removed (Saunders et al. 2012, Bioinformatics 28(14):1811-1817)." + ResearchGrade)]
    public static CallSomaticMutationsResult FilterGermlineVariants(
        [Description("Variants with tumour and matched-normal alt and total read counts.")] VariantObservationItem[] variants,
        [Description("Minimum tumour VAF for detection, in [0, 1]; library default 0.05.")] double tumorVafThreshold = OncologyAnalyzer.DefaultTumorVafThreshold,
        [Description("Maximum matched-normal VAF a somatic call may show, in [0, 1]; library default 0.01.")] double normalVafThreshold = OncologyAnalyzer.DefaultNormalVafThreshold)
        => new(ToSomaticCallItems(OncologyAnalyzer.FilterGermlineVariants(
            ToVariantObservations(variants), tumorVafThreshold, normalVafThreshold)));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateSomaticScore(VariantObservation)</c>: the tumour-minus-normal
    /// allele-fraction evidence, clamped to [0, 1]
    /// (Saunders et al. 2012, Bioinformatics 28(14):1811-1817).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variant">The variant with tumour and matched-normal read counts.</param>
    /// <returns>The somatic confidence.</returns>
    [McpServerTool(Name = "somatic_score", Title = "Oncology — Somatic Score", ReadOnly = true, OpenWorld = false)]
    [Description("Somatic confidence of one variant in [0, 1]: the tumour allele fraction minus the matched-normal allele fraction (Saunders et al. 2012, Bioinformatics 28(14):1811-1817)." + ResearchGrade)]
    public static SomaticScoreResult SomaticScore(
        [Description("The variant with its tumour and matched-normal alt and total read counts.")] VariantObservationItem variant)
        => new(OncologyAnalyzer.CalculateSomaticScore(ToVariantObservation(variant, nameof(variant))));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CallSomaticMutationsMutect2(IEnumerable&lt;VariantObservation&gt;, int, bool, double, double)</c>:
    /// the GATK Mutect2 somatic-likelihood model, classifying on the tumour (TLOD) and normal (NLOD) log10
    /// odds (Benjamin et al. 2019, bioRxiv 861054; GATK <c>Mutect2</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">Variants with tumour and matched-normal read counts.</param>
    /// <param name="baseQuality">Phred base quality assumed for every read.</param>
    /// <param name="hasMatchedNormal">Whether a matched normal was sequenced.</param>
    /// <param name="tumorLog10OddsThreshold">TLOD a variant must exceed to be detected.</param>
    /// <param name="normalLog10OddsThreshold">NLOD a variant must exceed to be called somatic.</param>
    /// <returns>One Mutect2 call per input variant.</returns>
    [McpServerTool(Name = "call_somatic_mutations_mutect2", Title = "Oncology — Call Somatic Mutations (Mutect2)", ReadOnly = true, OpenWorld = false)]
    [Description("Classify tumour / matched-normal variants with the GATK Mutect2 somatic-likelihood model: a variant is Somatic when its tumour log10 odds (TLOD) and normal log10 odds (NLOD) both clear their thresholds (Benjamin et al. 2019, bioRxiv 861054)." + ResearchGrade)]
    public static CallSomaticMutationsMutect2Result CallSomaticMutationsMutect2(
        [Description("Variants with tumour and matched-normal alt and total read counts.")] VariantObservationItem[] variants,
        [Description("Phred base quality assumed for every read (> 0), e.g. 30.")] int baseQuality,
        [Description("true (default): a matched normal was sequenced, so NLOD is evaluated. false: tumour-only mode, in which the normal likelihood is 1 and NLOD is undefined.")] bool hasMatchedNormal = true,
        [Description("TLOD a variant must exceed to be detected (finite); library default 3.0 (GATK Mutect2 --tumor-lod-to-emit).")] double tumorLog10OddsThreshold = OncologyAnalyzer.DefaultMutect2TumorLog10OddsThreshold,
        [Description("NLOD a variant must exceed to be called somatic (finite); library default 2.2 (GATK Mutect2 --normal-lod).")] double normalLog10OddsThreshold = OncologyAnalyzer.DefaultMutect2NormalLog10OddsThreshold)
    {
        var calls = OncologyAnalyzer.CallSomaticMutationsMutect2(
            ToVariantObservations(variants),
            baseQuality,
            hasMatchedNormal,
            tumorLog10OddsThreshold,
            normalLog10OddsThreshold);

        var items = new Mutect2SomaticCallItem[calls.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var call = calls[i];
            items[i] = new Mutect2SomaticCallItem(
                ToVariantObservationItem(call.Variant),
                call.TumorVaf,
                call.NormalVaf,
                NullIfNotFinite(call.TumorLog10Odds),
                NullIfNotFinite(call.NormalLog10Odds),
                call.Status.ToString());
        }

        return new CallSomaticMutationsMutect2Result(items);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateMutect2TumorLog10Odds(int, int, int)</c>: the log10 odds that
    /// the site carries the alternate allele rather than reference only
    /// (Benjamin et al. 2019; GATK <c>SomaticLikelihoodsEngine</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="refReads">Reference-supporting reads.</param>
    /// <param name="altReads">Alternate-supporting reads.</param>
    /// <param name="baseQuality">Phred base quality assumed for every read.</param>
    /// <returns>The TLOD.</returns>
    [McpServerTool(Name = "mutect2_tumor_log10_odds", Title = "Oncology — Mutect2 Tumour Log10 Odds", ReadOnly = true, OpenWorld = false)]
    [Description("GATK Mutect2 tumour log10 odds (TLOD): the log10 evidence ratio between the two-allele and the reference-only allele set at a site; 0 with no covering read (Benjamin et al. 2019, bioRxiv 861054)." + ResearchGrade)]
    public static Mutect2Log10OddsResult Mutect2TumorLog10Odds(
        [Description("Reference-supporting reads (>= 0).")] int refReads,
        [Description("Alternate-supporting reads (>= 0).")] int altReads,
        [Description("Phred base quality assumed for every read (> 0), e.g. 30.")] int baseQuality)
        => new(NullIfNotFinite(
            OncologyAnalyzer.CalculateMutect2TumorLog10Odds(refReads, altReads, baseQuality)));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateMutect2NormalLog10Odds(int, int, int)</c>: the log10 odds
    /// that the matched normal is homozygous reference rather than heterozygous
    /// (Benjamin et al. 2019; GATK <c>Mutect2</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="refReads">Reference-supporting reads in the normal.</param>
    /// <param name="altReads">Alternate-supporting reads in the normal.</param>
    /// <param name="baseQuality">Phred base quality assumed for every read.</param>
    /// <returns>The NLOD.</returns>
    [McpServerTool(Name = "mutect2_normal_log10_odds", Title = "Oncology — Mutect2 Normal Log10 Odds", ReadOnly = true, OpenWorld = false)]
    [Description("GATK Mutect2 normal log10 odds (NLOD): the log10 odds that the matched normal is homozygous reference rather than heterozygous; 0 with no covering read, which does not clear the somatic threshold (Benjamin et al. 2019, bioRxiv 861054)." + ResearchGrade)]
    public static Mutect2Log10OddsResult Mutect2NormalLog10Odds(
        [Description("Reference-supporting reads in the matched normal (>= 0).")] int refReads,
        [Description("Alternate-supporting reads in the matched normal (>= 0).")] int altReads,
        [Description("Phred base quality assumed for every read (> 0), e.g. 30.")] int baseQuality)
        => new(NullIfNotFinite(
            OncologyAnalyzer.CalculateMutect2NormalLog10Odds(refReads, altReads, baseQuality)));

    #endregion

    #region VAF (ONCO-VAF-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateVAF(int, int)</c>: the allele fraction alt / total. With no
    /// covering read the library reports 0 (ONCO-VAF-001: "totalReads = 0 implies VAF undefined (0/0);
    /// treated as 0 (no coverage)").
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="altReads">Alternate-supporting reads.</param>
    /// <param name="totalReads">Total covering reads.</param>
    /// <returns>The variant allele fraction.</returns>
    [McpServerTool(Name = "variant_allele_fraction", Title = "Oncology — Variant Allele Fraction", ReadOnly = true, OpenWorld = false)]
    [Description("Variant allele fraction: alternate-supporting reads divided by the covering reads. With no covering read the fraction is reported as 0 (no coverage), not as an error (GATK VariantAnnotator AF)." + ResearchGrade)]
    public static VariantAlleleFractionResult VariantAlleleFraction(
        [Description("Alternate-supporting reads (0 <= altReads <= totalReads).")] int altReads,
        [Description("Total covering reads at the site (>= 0).")] int totalReads)
        => new(NullIfNotFinite(OncologyAnalyzer.CalculateVAF(altReads, totalReads)));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateVAFConfidenceInterval(int, int, double)</c>: the Wilson score
    /// interval of the allele fraction (Wilson 1927, JASA 22(158):209-212).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="altReads">Alternate-supporting reads.</param>
    /// <param name="totalReads">Total covering reads.</param>
    /// <param name="confidence">Two-sided confidence level.</param>
    /// <returns>The point estimate with its interval.</returns>
    [McpServerTool(Name = "vaf_confidence_interval", Title = "Oncology — VAF Confidence Interval", ReadOnly = true, OpenWorld = false)]
    [Description("Wilson score confidence interval of a variant allele fraction; the interval is undefined without coverage (Wilson 1927, Journal of the American Statistical Association 22(158):209-212)." + ResearchGrade)]
    public static VafConfidenceIntervalResult VafConfidenceInterval(
        [Description("Alternate-supporting reads (0 <= altReads <= totalReads).")] int altReads,
        [Description("Total covering reads at the site (> 0); the interval is undefined at zero coverage.")] int totalReads,
        [Description("Two-sided confidence level in (0, 1), exclusive; library default 0.95.")] double confidence = OncologyAnalyzer.DefaultVafConfidence)
    {
        var interval = OncologyAnalyzer.CalculateVAFConfidenceInterval(altReads, totalReads, confidence);
        return new VafConfidenceIntervalResult(
            interval.Vaf, interval.Lower, interval.Upper, interval.Confidence);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.AdjustVAFForPurity(double, double, double[, double])</c>: solves the
    /// observed allele fraction for the mutant copy number, correcting for tumour purity and local copy
    /// number (Carter et al. 2012, Nature Biotechnology 30(5):413-421, ABSOLUTE).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="vaf">Observed variant allele fraction.</param>
    /// <param name="purity">Tumour purity.</param>
    /// <param name="ploidy">Total tumour copy number at the locus.</param>
    /// <param name="normalCopyNumber">Copy number of the locus in normal cells; null = the diploid default.</param>
    /// <returns>The purity-corrected mutant copy number.</returns>
    [McpServerTool(Name = "adjust_vaf_for_purity", Title = "Oncology — Adjust VAF for Purity", ReadOnly = true, OpenWorld = false)]
    [Description("Purity- and copy-number-corrected variant allele fraction: solves the observed allele fraction for the mutant copy number (multiplicity times cancer-cell fraction) given tumour purity and the local copy number (Carter et al. 2012, Nature Biotechnology 30(5):413-421)." + ResearchGrade)]
    public static AdjustVafForPurityResult AdjustVafForPurity(
        [Description("Observed variant allele fraction in [0, 1].")] double vaf,
        [Description("Tumour purity in (0, 1]; the correction divides by it.")] double purity,
        [Description("Total tumour copy number at the locus (finite, > 0), e.g. 2 for a diploid locus.")] double ploidy,
        [Description("Copy number of the locus in normal cells (finite, > 0); omit for the diploid default of 2, e.g. 1 for a hemizygous locus such as chromosome X in a male sample.")] double? normalCopyNumber = null)
        => new(normalCopyNumber is { } normal
            ? OncologyAnalyzer.AdjustVAFForPurity(vaf, purity, ploidy, normal)
            : OncologyAnalyzer.AdjustVAFForPurity(vaf, purity, ploidy));

    #endregion

    // Argument shaping shared by the somatic-calling and TMB tools.
    private static OncologyAnalyzer.VariantObservation[] ToVariantObservations(VariantObservationItem[] variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        var library = new OncologyAnalyzer.VariantObservation[variants.Length];
        for (int i = 0; i < library.Length; i++)
        {
            library[i] = ToVariantObservation(variants[i], nameof(variants));
        }

        return library;
    }

    private static OncologyAnalyzer.VariantObservation ToVariantObservation(
        VariantObservationItem variant, string parameterName)
    {
        RequireNotNull(variant, parameterName);
        return new OncologyAnalyzer.VariantObservation(
            variant.Chromosome,
            variant.Position,
            variant.ReferenceAllele,
            variant.AlternateAllele,
            variant.TumorAltReads,
            variant.TumorTotalReads,
            variant.NormalAltReads,
            variant.NormalTotalReads);
    }

    private static VariantObservationItem ToVariantObservationItem(OncologyAnalyzer.VariantObservation variant)
        => new(
            variant.Chromosome,
            variant.Position,
            variant.ReferenceAllele,
            variant.AlternateAllele,
            variant.TumorAltReads,
            variant.TumorTotalReads,
            variant.NormalAltReads,
            variant.NormalTotalReads);

    private static OncologyAnalyzer.SomaticCall ToSomaticCall(SomaticCallItem call, string parameterName)
    {
        RequireNotNull(call, parameterName);
        return new OncologyAnalyzer.SomaticCall(
            ToVariantObservation(call.Variant, parameterName),
            call.TumorVaf,
            call.NormalVaf,
            ParseEnum<OncologyAnalyzer.SomaticStatus>(call.Status, parameterName),
            call.SomaticScore);
    }

    private static SomaticCallItem[] ToSomaticCallItems(IReadOnlyList<OncologyAnalyzer.SomaticCall> calls)
    {
        var items = new SomaticCallItem[calls.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var call = calls[i];
            items[i] = new SomaticCallItem(
                ToVariantObservationItem(call.Variant),
                call.TumorVaf,
                call.NormalVaf,
                call.Status.ToString(),
                call.SomaticScore);
        }

        return items;
    }
}
