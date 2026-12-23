using System.Text.Json.Serialization;

namespace Seqeron.Mcp.Oncology.Tools;

// ================================
// Somatic calling, VAF (ONCO-SOMATIC-001, ONCO-VAF-001)
// ================================

/// <summary>
/// One observed variant with the read evidence a tumour / matched-normal classification needs. Mirrors
/// <c>OncologyAnalyzer.VariantObservation</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Chromosome">Contig / chromosome identifier.</param>
/// <param name="Position">1-based reference position of the variant.</param>
/// <param name="ReferenceAllele">Reference allele.</param>
/// <param name="AlternateAllele">Alternate (observed) allele.</param>
/// <param name="TumorAltReads">Reads supporting the alternate allele in the tumour.</param>
/// <param name="TumorTotalReads">Total covering reads at the site in the tumour.</param>
/// <param name="NormalAltReads">Reads supporting the alternate allele in the matched normal.</param>
/// <param name="NormalTotalReads">Total covering reads at the site in the matched normal.</param>
public record VariantObservationItem(
    string Chromosome,
    int Position,
    string ReferenceAllele,
    string AlternateAllele,
    int TumorAltReads,
    int TumorTotalReads,
    int NormalAltReads,
    int NormalTotalReads);

/// <summary>
/// Classification outcome for one variant. Mirrors <c>OncologyAnalyzer.SomaticCall</c>
/// (Saunders et al. 2012, Bioinformatics 28(14):1811-1817).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Variant">The variant that was classified.</param>
/// <param name="TumorVaf">Tumour allele frequency.</param>
/// <param name="NormalVaf">Matched-normal allele frequency.</param>
/// <param name="Status">Somatic status name: Somatic, Germline or NotDetected.</param>
/// <param name="SomaticScore">Confidence in [0, 1] that the variant is somatic.</param>
public record SomaticCallItem(
    VariantObservationItem Variant,
    double TumorVaf,
    double NormalVaf,
    string Status,
    double SomaticScore);

/// <summary>
/// Result of call_somatic_mutations and of filter_germline_variants (the latter keeps only the somatic
/// calls). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Calls">One call per reported variant, in input order.</param>
public record CallSomaticMutationsResult(IReadOnlyList<SomaticCallItem> Calls);

/// <summary>Result of somatic_score. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="SomaticScore">Somatic confidence in [0, 1].</param>
public record SomaticScoreResult(double SomaticScore);

/// <summary>
/// One GATK Mutect2 call. Mirrors <c>OncologyAnalyzer.Mutect2SomaticCall</c> (Benjamin et al. 2019).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Variant">The variant that was classified.</param>
/// <param name="TumorVaf">Tumour allele frequency.</param>
/// <param name="NormalVaf">Matched-normal allele frequency.</param>
/// <param name="TumorLog10Odds">Mutect2 TLOD, or null when undefined.</param>
/// <param name="NormalLog10Odds">Mutect2 NLOD, or null in tumour-only mode (no matched normal).</param>
/// <param name="Status">Somatic status name: Somatic, Germline or NotDetected.</param>
public record Mutect2SomaticCallItem(
    VariantObservationItem Variant,
    double TumorVaf,
    double NormalVaf,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? TumorLog10Odds,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? NormalLog10Odds,
    string Status);

/// <summary>
/// Result of call_somatic_mutations_mutect2.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Calls">One call per input variant, in input order.</param>
public record CallSomaticMutationsMutect2Result(IReadOnlyList<Mutect2SomaticCallItem> Calls);

/// <summary>
/// Result of mutect2_tumor_log10_odds and mutect2_normal_log10_odds.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Log10Odds">The log10 odds, or null when the value is not finite.</param>
public record Mutect2Log10OddsResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Log10Odds);

/// <summary>Result of variant_allele_fraction. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="VariantAlleleFraction">
/// Allele fraction alt / total; null when the value is not finite. With no covering read the library
/// reports 0 (ONCO-VAF-001: "totalReads = 0 implies VAF undefined (0/0); treated as 0 (no coverage)").
/// </param>
public record VariantAlleleFractionResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? VariantAlleleFraction);

/// <summary>
/// Result of vaf_confidence_interval: a VAF point estimate with its Wilson score interval. Mirrors
/// <c>OncologyAnalyzer.VafConfidenceInterval</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Vaf">Point estimate alt / total.</param>
/// <param name="Lower">Lower bound of the Wilson score interval.</param>
/// <param name="Upper">Upper bound of the Wilson score interval.</param>
/// <param name="Confidence">Two-sided confidence level the interval was computed at.</param>
public record VafConfidenceIntervalResult(double Vaf, double Lower, double Upper, double Confidence);

/// <summary>Result of adjust_vaf_for_purity. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="AdjustedVaf">The purity / copy-number-corrected mutant copy number (multiplicity x CCF).</param>
public record AdjustVafForPurityResult(double AdjustedVaf);
