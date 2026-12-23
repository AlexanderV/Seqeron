using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Expression outliers and immune infiltration. Bindings over the expression region of
/// <c>OncologyAnalyzer.Signatures.cs</c> (ONCO-EXPR-001) and over <c>ImmuneAnalyzer.cs</c>
/// (ONCO-IMMUNE-001).
/// <para>
/// Three of the immune tools stand on a guarded branch of ONCO-IMMUNE-001: the ESTIMATE purity transform is
/// calibrated on Affymetrix arrays, and the deconvolution is not CIBERSORT-LM22-identical. Under the
/// server's Strict limitation policy such a call returns the structured limitation error of
/// <see cref="ToolErrorMessages"/> instead of a number.
/// </para>
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region Expression outliers (ONCO-EXPR-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CalculateExpressionZScore(double, IReadOnlyList&lt;double&gt;)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs</c>): the
    /// cBioPortal z-score against a reference cohort (cBioPortal z-score specification).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="value">The sample's expression value.</param>
    /// <param name="referenceCohort">The reference cohort's values.</param>
    /// <returns>The z-score.</returns>
    [McpServerTool(Name = "expression_z_score", Title = "Oncology — Expression Z-Score", ReadOnly = true, OpenWorld = false)]
    [Description("Expression z-score of one gene against a reference cohort: the value minus the cohort mean over the cohort's sample standard deviation; a cohort without variance has no scale, so the z-score is undefined (cBioPortal z-score specification)." + ResearchGrade)]
    public static ExpressionZScoreResult ExpressionZScore(
        [Description("The sample's expression value for the gene (finite).")] double value,
        [Description("The reference cohort's expression values for the same gene; at least two, since a sample standard deviation needs two observations.")] double[] referenceCohort)
        => new(NullIfNotFinite(OncologyAnalyzer.CalculateExpressionZScore(value, referenceCohort)));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.IdentifyOutlierGenes(IReadOnlyDictionary&lt;string, double&gt;, IReadOnlyDictionary&lt;string, IReadOnlyList&lt;double&gt;&gt;, double)</c>:
    /// the genes whose absolute z-score exceeds the threshold (cBioPortal; default 2.0).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="sampleExpression">The sample's expression per gene.</param>
    /// <param name="referenceCohorts">The reference cohort per gene.</param>
    /// <param name="threshold">Absolute z-score a gene must exceed.</param>
    /// <returns>The outlier genes with their z-scores and direction.</returns>
    [McpServerTool(Name = "identify_expression_outliers", Title = "Oncology — Identify Expression Outliers", ReadOnly = true, OpenWorld = false)]
    [Description("Find the over- and under-expressed genes of a sample: each gene is z-scored against its own reference cohort and reported when the absolute z-score exceeds the threshold, with the direction of the deviation (cBioPortal z-score specification, default threshold 2)." + ResearchGrade)]
    public static IdentifyExpressionOutliersResult IdentifyExpressionOutliers(
        [Description("The sample's expression value per gene, keyed by gene symbol.")] Dictionary<string, double> sampleExpression,
        [Description("The reference cohort per gene, keyed by the same gene symbols; a gene without a cohort is skipped.")] Dictionary<string, double[]> referenceCohorts,
        [Description("Absolute z-score a gene must exceed to be an outlier (finite, > 0); library default 2.0 (cBioPortal).")] double threshold = OncologyAnalyzer.DefaultExpressionOutlierThreshold)
    {
        RequireGeneKeys(sampleExpression, nameof(sampleExpression));
        ArgumentNullException.ThrowIfNull(referenceCohorts);

        var cohorts = new Dictionary<string, IReadOnlyList<double>>(referenceCohorts.Count, StringComparer.Ordinal);
        foreach ((string gene, double[] cohort) in referenceCohorts)
        {
            RequireSymbol(gene, nameof(referenceCohorts));
            RequireNotNull(cohort, nameof(referenceCohorts));
            cohorts[gene] = cohort;
        }

        var outliers = OncologyAnalyzer.IdentifyOutlierGenes(sampleExpression, cohorts, threshold);

        var items = new ExpressionOutlierItem[outliers.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var outlier = outliers[i];
            items[i] = new ExpressionOutlierItem(
                outlier.Gene, NullIfNotFinite(outlier.ZScore), outlier.Direction.ToString());
        }

        return new IdentifyExpressionOutliersResult(items);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CalculateSignatureScore(IReadOnlyList&lt;double&gt;)</c>: the combined
    /// z-score of a gene set (Lee et al. 2008, Genome Research 18(7):1183-1189; cBioPortal gene-set score).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="memberZScores">Z-scores of the signature's member genes.</param>
    /// <returns>The combined score.</returns>
    [McpServerTool(Name = "expression_signature_score", Title = "Oncology — Expression Signature Score", ReadOnly = true, OpenWorld = false)]
    [Description("Combined z-score of an expression signature: the sum of its member genes' z-scores divided by the square root of their number, so the score of a coherent signature grows with its size (Lee et al. 2008, Genome Research 18(7):1183-1189; cBioPortal gene-set score)." + ResearchGrade)]
    public static ExpressionSignatureScoreResult ExpressionSignatureScore(
        [Description("Z-scores of the signature's member genes; at least one, each finite.")] double[] memberZScores)
    {
        ArgumentNullException.ThrowIfNull(memberZScores);

        foreach (double zScore in memberZScores)
        {
            RequireFinite(zScore, nameof(memberZScores));
        }

        return new ExpressionSignatureScoreResult(
            NullIfNotFinite(OncologyAnalyzer.CalculateSignatureScore(memberZScores)));
    }

    #endregion

    #region Immune infiltration (ONCO-IMMUNE-001)

    /// <summary>
    /// Delegates to
    /// <c>ImmuneAnalyzer.EstimateInfiltration(IReadOnlyDictionary&lt;string, double&gt;, IReadOnlyList&lt;string&gt;, IReadOnlyList&lt;string&gt;)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/ImmuneAnalyzer.cs</c>): the ESTIMATE
    /// single-sample GSEA scores of the immune and stromal signatures
    /// (Yoshihara et al. 2013, Nature Communications 4:2612).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="expressionProfile">The sample's expression per gene.</param>
    /// <param name="immuneGenes">Optional replacement immune signature.</param>
    /// <param name="stromalGenes">Optional replacement stromal signature.</param>
    /// <returns>The two scores, their sum and the ESTIMATE purity transform.</returns>
    [McpServerTool(Name = "estimate_immune_infiltration", Title = "Oncology — Estimate Immune Infiltration", ReadOnly = true, OpenWorld = false)]
    [Description("ESTIMATE immune and stromal infiltration of a tumour expression profile: single-sample GSEA enrichment of the immune and the stromal signature, their sum as the ESTIMATE score, and the cosine transform of that score as tumour purity, which is calibrated on Affymetrix arrays and is not transferable to other platforms (Yoshihara et al. 2013, Nature Communications 4:2612)." + ResearchGrade)]
    public static EstimateImmuneInfiltrationResult EstimateImmuneInfiltration(
        [Description("The sample's expression value per gene, keyed by gene symbol; an empty profile overlaps no signature and scores 0.")] Dictionary<string, double> expressionProfile,
        [Description("Optional replacement immune signature: the gene symbols to score. Omit for the bundled 141-gene ESTIMATE immune signature.")] string[]? immuneGenes = null,
        [Description("Optional replacement stromal signature: the gene symbols to score. Omit for the bundled ESTIMATE stromal signature.")] string[]? stromalGenes = null)
    {
        RequireGeneKeys(expressionProfile, nameof(expressionProfile));
        RequireGeneSymbols(immuneGenes, nameof(immuneGenes));
        RequireGeneSymbols(stromalGenes, nameof(stromalGenes));

        var result = ImmuneAnalyzer.EstimateInfiltration(expressionProfile, immuneGenes, stromalGenes);

        return new EstimateImmuneInfiltrationResult(
            NullIfNotFinite(result.ImmuneScore),
            NullIfNotFinite(result.StromalScore),
            NullIfNotFinite(result.EstimateScore),
            NullIfNotFinite(result.TumorPurity),
            result.OverlappingImmuneGenes,
            result.OverlappingStromalGenes);
    }

    /// <summary>
    /// Delegates to <c>ImmuneAnalyzer.EstimateTumorPurity(double)</c>: the ESTIMATE-to-ABSOLUTE cosine
    /// transform (Yoshihara et al. 2013, Nature Communications 4:2612). The transform is a guarded branch of
    /// ONCO-IMMUNE-001, so under the server's Strict policy the call returns the structured limitation error.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="estimateScore">The ESTIMATE score.</param>
    /// <returns>The absolute tumour purity.</returns>
    [McpServerTool(Name = "estimate_tumor_purity_from_estimate_score", Title = "Oncology — Tumour Purity from ESTIMATE Score", ReadOnly = true, OpenWorld = false)]
    [Description("Absolute tumour purity from an ESTIMATE score by the published cosine transform; the calibration comes from Affymetrix arrays matched to ABSOLUTE calls, so it is platform-contingent, and a score outside the calibrated domain has no purity (Yoshihara et al. 2013, Nature Communications 4:2612)." + ResearchGrade)]
    public static EstimateTumorPurityFromEstimateScoreResult EstimateTumorPurityFromEstimateScore(
        [Description("The ESTIMATE score, i.e. the sum of the immune and stromal enrichment scores (finite).")] double estimateScore)
    {
        RequireFinite(estimateScore, nameof(estimateScore));
        return new EstimateTumorPurityFromEstimateScoreResult(
            NullIfNotFinite(ImmuneAnalyzer.EstimateTumorPurity(estimateScore)));
    }

    /// <summary>
    /// Delegates to
    /// <c>ImmuneAnalyzer.DeconvoluteImmuneCells(IReadOnlyDictionary&lt;string, double&gt;, IReadOnlyDictionary&lt;string, IReadOnlyDictionary&lt;string, double&gt;&gt;, int)</c>:
    /// support-vector deconvolution against the bundled ABIS-Seq matrix or the caller's
    /// (Monaco et al. 2019, Cell Reports 26(6):1627-1640). A guarded branch of ONCO-IMMUNE-001.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="expressionProfile">The mixture's expression per gene.</param>
    /// <param name="signatureMatrix">Optional replacement signature matrix.</param>
    /// <param name="maxIterations">Maximum solver iterations.</param>
    /// <returns>The cell fractions with the fit diagnostics.</returns>
    [McpServerTool(Name = "deconvolute_immune_cells", Title = "Oncology — Deconvolute Immune Cells", ReadOnly = true, OpenWorld = false)]
    [Description("Estimate the immune-cell composition of a bulk expression profile against the bundled ABIS-Seq signature matrix or a caller-supplied one, reporting the cell fractions and the fit diagnostics; this is not CIBERSORT's LM22 reference and the fractions are not interchangeable with it (Monaco et al. 2019, Cell Reports 26(6):1627-1640)." + ResearchGrade)]
    public static DeconvoluteImmuneCellsResult DeconvoluteImmuneCells(
        [Description("The bulk mixture's expression value per gene, keyed by gene symbol; values must be finite.")] Dictionary<string, double> expressionProfile,
        [Description("Optional replacement signature matrix: cell type to gene to expression. Omit for the bundled ABIS-Seq matrix.")] Dictionary<string, Dictionary<string, double>>? signatureMatrix = null,
        [Description("Maximum solver iterations (>= 1); library default 1000.")] int maxIterations = 1000)
    {
        RequireGeneKeys(expressionProfile, nameof(expressionProfile));

        var result = ImmuneAnalyzer.DeconvoluteImmuneCells(
            expressionProfile, ToSignatureMatrix(signatureMatrix, nameof(signatureMatrix)), maxIterations);

        return new DeconvoluteImmuneCellsResult(
            result.CellFractions,
            NullIfNotFinite(result.Correlation),
            NullIfNotFinite(result.Rmse),
            result.OverlappingGenes);
    }

    /// <summary>
    /// Delegates to
    /// <c>ImmuneAnalyzer.DeconvoluteImmuneCellsNuSvr(IReadOnlyDictionary&lt;string, double&gt;, IReadOnlyDictionary&lt;string, IReadOnlyDictionary&lt;string, double&gt;&gt;, IReadOnlyList&lt;double&gt;)</c>:
    /// the same deconvolution over several nu values, keeping the best fit
    /// (Newman et al. 2015, Nature Methods 12(5):453-457, nu-SVR; Monaco et al. 2019). A guarded branch of
    /// ONCO-IMMUNE-001.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="expressionProfile">The mixture's expression per gene.</param>
    /// <param name="signatureMatrix">Optional replacement signature matrix.</param>
    /// <param name="nuValues">Optional replacement nu grid.</param>
    /// <returns>The cell fractions of the best nu with the fit diagnostics.</returns>
    [McpServerTool(Name = "deconvolute_immune_cells_nusvr", Title = "Oncology — Deconvolute Immune Cells (nu-SVR)", ReadOnly = true, OpenWorld = false)]
    [Description("Estimate the immune-cell composition of a bulk expression profile by nu-support-vector regression over a grid of nu values, keeping the fit with the lowest error and reporting which nu won; the reference is the bundled ABIS-Seq matrix or a caller-supplied one, not CIBERSORT's LM22 (Newman et al. 2015, Nature Methods 12(5):453-457; Monaco et al. 2019, Cell Reports 26(6):1627-1640)." + ResearchGrade)]
    public static DeconvoluteImmuneCellsNuSvrResult DeconvoluteImmuneCellsNuSvr(
        [Description("The bulk mixture's expression value per gene, keyed by gene symbol; values must be finite.")] Dictionary<string, double> expressionProfile,
        [Description("Optional replacement signature matrix: cell type to gene to expression. Omit for the bundled ABIS-Seq matrix.")] Dictionary<string, Dictionary<string, double>>? signatureMatrix = null,
        [Description("Optional replacement nu grid, each value in (0, 1]. Omit for the library grid 0.25, 0.5, 0.75 (CIBERSORT).")] double[]? nuValues = null)
    {
        RequireGeneKeys(expressionProfile, nameof(expressionProfile));

        var result = ImmuneAnalyzer.DeconvoluteImmuneCellsNuSvr(
            expressionProfile, ToSignatureMatrix(signatureMatrix, nameof(signatureMatrix)), nuValues);

        return new DeconvoluteImmuneCellsNuSvrResult(
            result.CellFractions,
            NullIfNotFinite(result.BestNu),
            NullIfNotFinite(result.Correlation),
            NullIfNotFinite(result.Rmse),
            result.OverlappingGenes);
    }

    /// <summary>
    /// Delegates to <c>ImmuneAnalyzer.LoadBundledAbisSignatureMatrix()</c>: the ABIS-Seq signature matrix
    /// bundled with the library (Monaco et al. 2019, Cell Reports 26(6):1627-1640, Table S5).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <returns>The bundled matrix.</returns>
    [McpServerTool(Name = "bundled_abis_signature_matrix", Title = "Oncology — Bundled ABIS Signature Matrix", ReadOnly = true, OpenWorld = false)]
    [Description("The ABIS-Seq immune signature matrix bundled with the library: 17 immune cell types over 1296 signature genes, as published in Monaco et al. 2019, Cell Reports 26(6):1627-1640, Table S5. This is the ABIS reference, not CIBERSORT's LM22." + ResearchGrade)]
    public static BundledAbisSignatureMatrixResult BundledAbisSignatureMatrix()
        => new(ImmuneAnalyzer.LoadBundledAbisSignatureMatrix());

    #endregion

    #region Argument shaping

    private static void RequireGeneKeys(Dictionary<string, double> profile, string parameterName)
    {
        RequireNotNull(profile, parameterName);

        foreach (string gene in profile.Keys)
        {
            RequireSymbol(gene, parameterName);
        }
    }

    private static void RequireGeneSymbols(string[]? genes, string parameterName)
    {
        if (genes is null)
        {
            return;
        }

        foreach (string gene in genes)
        {
            RequireSymbol(gene, parameterName);
        }
    }

    private static IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>>? ToSignatureMatrix(
        Dictionary<string, Dictionary<string, double>>? signatureMatrix, string parameterName)
    {
        if (signatureMatrix is null)
        {
            return null;
        }

        var matrix = new Dictionary<string, IReadOnlyDictionary<string, double>>(
            signatureMatrix.Count, StringComparer.Ordinal);

        foreach ((string cellType, Dictionary<string, double> profile) in signatureMatrix)
        {
            RequireSymbol(cellType, parameterName);
            RequireNotNull(profile, parameterName);
            matrix[cellType] = profile;
        }

        return matrix;
    }

    #endregion
}
