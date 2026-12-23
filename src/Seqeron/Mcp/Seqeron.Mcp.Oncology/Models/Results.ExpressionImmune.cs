using System.Text.Json.Serialization;

namespace Seqeron.Mcp.Oncology.Tools;

// ================================
// Expression outliers (ONCO-EXPR-001)
// ================================

/// <summary>Result of expression_z_score. Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="ZScore">
/// (value - cohort mean) / cohort sample standard deviation; null when the cohort has no variance.
/// </param>
public record ExpressionZScoreResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? ZScore);

/// <summary>
/// One over- or under-expressed gene. Mirrors <c>OncologyAnalyzer.ExpressionOutlier</c>
/// (cBioPortal z-score specification).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Gene">Gene symbol.</param>
/// <param name="ZScore">The gene's z-score against its reference cohort; null when not finite.</param>
/// <param name="Direction">Expression direction name: Over or Under.</param>
public record ExpressionOutlierItem(
    string Gene,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? ZScore,
    string Direction);

/// <summary>
/// Result of identify_expression_outliers.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Outliers">The genes whose absolute z-score exceeds the threshold.</param>
public record IdentifyExpressionOutliersResult(IReadOnlyList<ExpressionOutlierItem> Outliers);

/// <summary>
/// Result of expression_signature_score.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Score">
/// The combined z-score (sum of member z-scores divided by the square root of their count); null when not
/// finite.
/// </param>
public record ExpressionSignatureScoreResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Score);

// ================================
// Immune infiltration and deconvolution (ONCO-IMMUNE-001)
// ================================

/// <summary>
/// Result of estimate_immune_infiltration. Mirrors <c>ImmuneAnalyzer.InfiltrationResult</c>
/// (Yoshihara et al. 2013, Nature Communications 4:2612).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="ImmuneScore">ssGSEA score of the immune signature; null when not finite.</param>
/// <param name="StromalScore">ssGSEA score of the stromal signature; null when not finite.</param>
/// <param name="EstimateScore">Sum of the immune and stromal scores; null when not finite.</param>
/// <param name="TumorPurity">
/// The ESTIMATE cosine transform of the score; null when out of the calibrated domain. The transform
/// carries the ONCO-IMMUNE-001 caveat (Affymetrix / ABSOLUTE calibration).
/// </param>
/// <param name="OverlappingImmuneGenes">Immune-signature genes present in the profile.</param>
/// <param name="OverlappingStromalGenes">Stromal-signature genes present in the profile.</param>
public record EstimateImmuneInfiltrationResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? ImmuneScore,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? StromalScore,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? EstimateScore,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? TumorPurity,
    int OverlappingImmuneGenes,
    int OverlappingStromalGenes);

/// <summary>
/// Result of estimate_tumor_purity_from_estimate_score.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Purity">
/// Absolute tumour purity cos(0.6049872018 + 0.0001467884 * score); null when the cosine is negative,
/// which the reference implementation reports as NA.
/// </param>
public record EstimateTumorPurityFromEstimateScoreResult(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Purity);

/// <summary>
/// Result of deconvolute_immune_cells. Mirrors <c>ImmuneAnalyzer.DeconvolutionResult</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="CellFractions">Fraction of every cell type, normalised to sum to 1.</param>
/// <param name="Correlation">Pearson correlation of the reconstructed mixture; null when not finite.</param>
/// <param name="Rmse">Root-mean-square error of the reconstruction; null when not finite.</param>
/// <param name="OverlappingGenes">Signature genes present in the expression profile.</param>
public record DeconvoluteImmuneCellsResult(
    IReadOnlyDictionary<string, double> CellFractions,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Correlation,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Rmse,
    int OverlappingGenes);

/// <summary>
/// Result of deconvolute_immune_cells_nusvr. Mirrors <c>ImmuneAnalyzer.NuSvrDeconvolutionResult</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="CellFractions">Fraction of every cell type, normalised to sum to 1.</param>
/// <param name="BestNu">The nu with the lowest RMSE; null when not finite.</param>
/// <param name="Correlation">Pearson correlation of the reconstructed mixture; null when not finite.</param>
/// <param name="Rmse">Root-mean-square error of the reconstruction; null when not finite.</param>
/// <param name="OverlappingGenes">Signature genes present in the expression profile.</param>
public record DeconvoluteImmuneCellsNuSvrResult(
    IReadOnlyDictionary<string, double> CellFractions,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? BestNu,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Correlation,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.Never)] double? Rmse,
    int OverlappingGenes);

/// <summary>
/// Result of bundled_abis_signature_matrix.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Matrix">The bundled ABIS-Seq signature matrix, cell type to gene to expression.</param>
public record BundledAbisSignatureMatrixResult(
    IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>> Matrix);
