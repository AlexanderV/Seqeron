using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Provides immune infiltration estimation algorithms for tumor samples.
/// <list type="bullet">
/// <item><description>
/// <b>EstimateInfiltration</b>: the ESTIMATE immune/stromal ssGSEA scores of Yoshihara et al. (2013) (ssGSEA: Barbie et al., 2009);
/// <b>EstimateTumorPurity</b>: its Affymetrix purity transform.
/// </description></item>
/// <item><description>
/// <b>DeconvoluteImmuneCells</b>: NNLS-based immune cell type deconvolution per
/// Lawson &amp; Hanson (1995) and Abbas et al. (2009, PLoS One 4:e6098).
/// </description></item>
/// <item><description>
/// <b>DeconvoluteImmuneCellsNuSvr</b> / <b>RunCibersort</b>: CIBERSORT (Newman et al., 2015) — linear ν-SVR solved as LIBSVM/e1071 solves it,
/// with the quantile normalisation, permutation P-value and absolute mode of the CIBERSORT script.
/// </description></item>
/// </list>
/// The methods accept configurable gene sets and signature matrices.
/// </summary>
public static class ImmuneAnalyzer
{
    #region Constants

    /// <summary>
    /// ssGSEA weighting exponent τ for hit accumulation in the enrichment score walk.
    /// Source: Barbie et al. (2009), Nature 462:108–112; GSVA default (Hänzelmann et al., 2013, BMC Bioinformatics 14:7).
    /// </summary>
    public const double SsGseaTau = 0.25;

    /// <summary>
    /// Coefficient for ESTIMATE tumor purity formula: cos(a + b × ESTIMATE_score).
    /// Source: Yoshihara et al. (2013), Nature Communications 4:2612.
    /// </summary>
    public const double EstimatePurityCoefficientA = 0.6049872018;

    /// <summary>
    /// Coefficient for ESTIMATE tumor purity formula: cos(a + b × ESTIMATE_score).
    /// Source: Yoshihara et al. (2013), Nature Communications 4:2612.
    /// </summary>
    public const double EstimatePurityCoefficientB = 0.0001467884;

    /// <summary>
    /// The set of ν (nu) values CIBERSORT sweeps for ν-support-vector-regression deconvolution.
    /// For each ν the linear-kernel ν-SVR is solved; the ν giving the lowest RMSE between the
    /// observed mixture <c>m</c> and the reconstruction <c>B·f</c> is selected.
    /// Source: Newman et al. (2015), Nature Methods 12(5):453-457; CIBERSORT protocol
    /// (Chen et al., 2018, Methods Mol Biol 1711:243-259) — "CIBERSORT uses a set of ν values
    /// (0.25, 0.5, 0.75) and chooses the value producing the best [lowest-RMSE] result."
    /// </summary>
    public static readonly IReadOnlyList<double> CibersortNuValues = new[] { 0.25, 0.5, 0.75 };

    /// <summary>
    /// Regularization constant C of the ν-SVR primal/dual (box bound on the dual variables,
    /// α_i, α_i* ∈ [0, C]). CIBERSORT/libsvm use the default C = 1. Source: Schölkopf et al. (2000),
    /// "New Support Vector Algorithms", Neural Computation 12(5):1207-1245 (ν-SVR formulation);
    /// libsvm default cost = 1 (Chang &amp; Lin, 2011).
    /// </summary>
    public const double NuSvrCost = 1.0;

    /// <summary>
    /// Number of immune cell types in the bundled ABIS-Seq signature matrix (Monaco et al., 2019).
    /// Source: Monaco G et al. (2019), Cell Reports 26(6):1627-1640.e7, Table S5 (ABIS-Seq sheet).
    /// </summary>
    public const int AbisSignatureCellTypeCount = 17;

    /// <summary>
    /// Number of genes (rows) in the bundled ABIS-Seq signature matrix (Monaco et al., 2019).
    /// Source: Monaco G et al. (2019), Cell Reports 26(6):1627-1640.e7, Table S5 (ABIS-Seq sheet).
    /// </summary>
    public const int AbisSignatureGeneCount = 1296;

    /// <summary>
    /// Embedded-resource name of the bundled ABIS-Seq signature matrix TSV.
    /// </summary>
    private const string AbisResourceName = "Seqeron.Genomics.Oncology.Resources.ABIS_sigmatrixRNAseq.tsv";

    /// <summary>
    /// Default immune signature genes: the complete 141-gene ESTIMATE immune signature.
    /// Source: Yoshihara et al. (2013), Nature Communications 4:2612, Supplementary Data 1.
    /// Extracted from: ESTIMATE R package v1.0.11, inst/extdata/SI_geneset.gmt (ImmuneSignature).
    /// Custom gene sets can be supplied via the <c>immuneGenes</c> parameter of <see cref="EstimateInfiltration"/>.
    /// </summary>
    public static readonly IReadOnlyList<string> DefaultImmuneSignatureGenes = new[]
    {
        "LCP2", "LSP1", "FYB", "PLEK", "HCK", "IL10RA", "LILRB1", "NCKAP1L",
        "LAIR1", "NCF2", "CYBB", "PTPRC", "IL7R", "LAPTM5", "CD53", "EVI2B",
        "SLA", "ITGB2", "GIMAP4", "MYO1F", "HCLS1", "MNDA", "IL2RG", "CD48",
        "AOAH", "CCL5", "LTB", "GMFG", "GIMAP6", "GZMK", "LST1", "GPR65",
        "LILRB2", "WIPF1", "CD37", "BIN2", "FCER1G", "IKZF1", "TYROBP", "FGL2",
        "FLI1", "IRF8", "ARHGAP15", "SH2B3", "TNFRSF1B", "DOCK2", "CD2", "ARHGEF6",
        "CORO1A", "LY96", "LYZ", "ITGAL", "TNFAIP3", "RNASE6", "TGFB1", "PSTPIP1",
        "CST7", "RGS1", "FGR", "SELL", "MICAL1", "TRAF3IP3", "ITGA4", "MAFB",
        "ARHGDIB", "IL4R", "RHOH", "HLA-DPA1", "NKG7", "NCF4", "LPXN", "ITK",
        "SELPLG", "HLA-DPB1", "CD3D", "CD300A", "IL2RB", "ADCY7", "PTGER4", "SRGN",
        "CD247", "CCR7", "MSN", "ALOX5AP", "PTGER2", "RAC2", "GBP2", "VAV1",
        "CLEC2B", "P2RY14", "NFKBIA", "S100A9", "IFI30", "MFSD1", "RASSF2", "TPP1",
        "RHOG", "CLEC4A", "GZMB", "PVRIG", "S100A8", "CASP1", "BCL2A1", "HLA-E",
        "KLRB1", "GNLY", "RAB27A", "IL18RAP", "TPST2", "EMP3", "GMIP", "LCK",
        "IL32", "PTPRCAP", "LGALS9", "CCDC69", "SAMHD1", "TAP1", "GBP1", "CTSS",
        "GZMH", "ADAM8", "GLRX", "PRF1", "CD69", "HLA-B", "HLA-DMA", "CD74",
        "KLRK1", "PTPRE", "HLA-DRA", "VNN2", "TCIRG1", "RABGAP1L", "CSTA", "ZAP70",
        "HLA-F", "HLA-G", "CD52", "CD302", "CD27"
    };

    /// <summary>
    /// Default stromal signature genes: the complete 141-gene ESTIMATE stromal signature.
    /// Source: Yoshihara et al. (2013), Nature Communications 4:2612, Supplementary Data 1.
    /// Extracted from: ESTIMATE R package v1.0.11, inst/extdata/SI_geneset.gmt (StromalSignature).
    /// Custom gene sets can be supplied via the <c>stromalGenes</c> parameter of <see cref="EstimateInfiltration"/>.
    /// </summary>
    public static readonly IReadOnlyList<string> DefaultStromalSignatureGenes = new[]
    {
        "DCN", "PAPPA", "SFRP4", "THBS2", "LY86", "CXCL14", "FOXF1", "COL10A1",
        "ACTG2", "APBB1IP", "SH2D1A", "SULF1", "MSR1", "C3AR1", "FAP", "PTGIS",
        "ITGBL1", "BGN", "CXCL12", "ECM2", "FCGR2A", "MS4A4A", "WISP1", "COL1A2",
        "MS4A6A", "EDNRA", "VCAM1", "GPR124", "SCUBE2", "AIF1", "HEPH", "LUM",
        "PTGER3", "RUNX1T1", "CDH5", "PIK3R5", "RAMP3", "LDB2", "COX7A1", "EDIL3",
        "DDR2", "FCGR2B", "LPPR4", "COL15A1", "AOC3", "ITIH3", "FMO1", "PRKG1",
        "PLXDC1", "VSIG4", "COL6A3", "SGCD", "COL3A1", "F13A1", "OLFML1", "IGSF6",
        "COMP", "HGF", "GIMAP5", "ABCA6", "ITGAM", "MAF", "ITM2A", "CLEC7A",
        "ASPN", "LRRC15", "ERG", "CD86", "TRAT1", "COL8A2", "TCF21", "CD93",
        "CD163", "GREM1", "LMOD1", "TLR2", "ZEB2", "C1QB", "KCNJ8", "KDR",
        "CD33", "RASGRP3", "TNFSF4", "CCR1", "CSF1R", "BTK", "MFAP5", "MXRA5",
        "ISLR", "ARHGAP28", "ZFPM2", "TLR7", "ADAM12", "OLFML2B", "ENPP2", "CILP",
        "SIGLEC1", "SPON2", "PLXNC1", "ADAMTS5", "SAMSN1", "CH25H", "COL14A1", "EMCN",
        "RGS4", "PCDH12", "RARRES2", "CD248", "PDGFRB", "C1QA", "COL5A3", "IGF1",
        "SP140", "TFEC", "TNN", "ATP8B4", "ZNF423", "FRZB", "SERPING1", "ENPEP",
        "CD14", "DIO2", "FPR1", "IL18R1", "HDC", "TXNDC3", "PDE2A", "RSAD2",
        "ITIH5", "FASLG", "MMP3", "NOX4", "WNT2", "LRRC32", "CXCL9", "ODZ4",
        "FBLN2", "EGFL6", "IL1B", "SPON1", "CD200"
    };

    /// <summary>
    /// A small <b>illustrative</b> signature matrix: 22 cell-type names borrowed from LM22 (Newman et al., 2015) with five hand-assigned
    /// marker genes each. The weights are invented round numbers chosen to separate the cell types in demonstrations and tests; they are
    /// <b>not</b> LM22 (547 genes, derived from microarray data), not derived from any expression dataset, and fractions deconvoluted
    /// against it are not biologically meaningful. For real data supply a derived matrix — the bundled ABIS-Seq matrix
    /// (<see cref="LoadBundledAbisSignatureMatrix"/>), or LM22 under your own licence (<see cref="LoadSignatureMatrix"/>) — through the
    /// <c>signatureMatrix</c> parameter of <see cref="DeconvoluteImmuneCells"/>, <see cref="DeconvoluteImmuneCellsNuSvr"/> or
    /// <see cref="RunCibersort"/>.
    /// </summary>
    public static readonly IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>> DefaultSignatureMatrix =
        new Dictionary<string, IReadOnlyDictionary<string, double>>
        {
            ["B_cells_naive"] = new Dictionary<string, double>
            {
                ["CD19"] = 8.5,
                ["MS4A1"] = 9.2,
                ["CD79A"] = 8.8,
                ["PAX5"] = 7.1,
                ["BANK1"] = 6.5
            },
            ["B_cells_memory"] = new Dictionary<string, double>
            {
                ["CD27"] = 7.4,
                ["CD38"] = 5.2,
                ["MS4A1"] = 8.1,
                ["AIM2"] = 5.8,
                ["CD19"] = 7.9
            },
            ["Plasma_cells"] = new Dictionary<string, double>
            {
                ["CD38"] = 10.2,
                ["SDC1"] = 9.1,
                ["XBP1"] = 8.7,
                ["MZB1"] = 9.5,
                ["IGKC"] = 11.0
            },
            ["T_cells_CD8"] = new Dictionary<string, double>
            {
                ["CD8A"] = 9.5,
                ["CD8B"] = 9.0,
                ["CD3D"] = 7.2,
                ["GZMB"] = 7.8,
                ["PRF1"] = 6.5
            },
            ["T_cells_CD4_naive"] = new Dictionary<string, double>
            {
                ["CD4"] = 7.1,
                ["CCR7"] = 8.2,
                ["SELL"] = 7.5,
                ["LEF1"] = 8.0,
                ["TCF7"] = 7.8
            },
            ["T_cells_CD4_memory_resting"] = new Dictionary<string, double>
            {
                ["CD4"] = 7.0,
                ["IL7R"] = 7.5,
                ["CD27"] = 6.0,
                ["LDHB"] = 6.5,
                ["CD3D"] = 7.0
            },
            ["T_cells_CD4_memory_activated"] = new Dictionary<string, double>
            {
                ["CD4"] = 7.3,
                ["NKG7"] = 6.0,
                ["GZMA"] = 5.5,
                ["CCL5"] = 7.2,
                ["CD3D"] = 7.1
            },
            ["T_cells_follicular_helper"] = new Dictionary<string, double>
            {
                ["CXCR5"] = 8.5,
                ["ICOS"] = 7.0,
                ["BCL6"] = 6.5,
                ["SH2D1A"] = 7.2,
                ["CD200"] = 6.0
            },
            ["T_cells_regulatory"] = new Dictionary<string, double>
            {
                ["FOXP3"] = 9.0,
                ["IL2RA"] = 8.5,
                ["CTLA4"] = 7.8,
                ["TNFRSF18"] = 7.0,
                ["IKZF2"] = 6.5
            },
            ["T_cells_gamma_delta"] = new Dictionary<string, double>
            {
                ["TRDC"] = 9.5,
                ["TRGC1"] = 9.0,
                ["TRGC2"] = 8.5,
                ["NKG7"] = 6.5,
                ["GZMB"] = 6.0
            },
            ["NK_cells_resting"] = new Dictionary<string, double>
            {
                ["NCAM1"] = 8.0,
                ["KLRD1"] = 7.5,
                ["KLRF1"] = 7.0,
                ["KIR2DL3"] = 6.0,
                ["KIR3DL1"] = 5.5
            },
            ["NK_cells_activated"] = new Dictionary<string, double>
            {
                ["NCAM1"] = 8.5,
                ["GZMB"] = 9.0,
                ["PRF1"] = 8.5,
                ["KLRD1"] = 7.5,
                ["IFNG"] = 7.0
            },
            ["Monocytes"] = new Dictionary<string, double>
            {
                ["CD14"] = 9.5,
                ["CSF1R"] = 8.0,
                ["FCN1"] = 8.5,
                ["S100A8"] = 9.0,
                ["VCAN"] = 7.0
            },
            ["Macrophages_M0"] = new Dictionary<string, double>
            {
                ["CD68"] = 8.5,
                ["CD163"] = 5.0,
                ["MSR1"] = 6.5,
                ["CSF1R"] = 7.0,
                ["MARCO"] = 5.5
            },
            ["Macrophages_M1"] = new Dictionary<string, double>
            {
                ["CD68"] = 8.0,
                ["NOS2"] = 7.5,
                ["IL1B"] = 8.0,
                ["TNF"] = 7.0,
                ["CXCL9"] = 7.5
            },
            ["Macrophages_M2"] = new Dictionary<string, double>
            {
                ["CD68"] = 8.0,
                ["CD163"] = 9.0,
                ["MRC1"] = 8.5,
                ["MSR1"] = 7.5,
                ["IL10"] = 7.0
            },
            ["Dendritic_cells_resting"] = new Dictionary<string, double>
            {
                ["ITGAX"] = 7.5,
                ["HLA-DRA"] = 8.0,
                ["CD1C"] = 7.0,
                ["FCER1A"] = 6.5,
                ["CLEC10A"] = 7.0
            },
            ["Dendritic_cells_activated"] = new Dictionary<string, double>
            {
                ["ITGAX"] = 8.0,
                ["HLA-DRA"] = 9.5,
                ["CD83"] = 8.0,
                ["CCR7"] = 7.5,
                ["LAMP3"] = 8.5
            },
            ["Mast_cells_resting"] = new Dictionary<string, double>
            {
                ["KIT"] = 8.5,
                ["CPA3"] = 9.0,
                ["MS4A2"] = 8.0,
                ["TPSAB1"] = 7.5,
                ["HDC"] = 7.0
            },
            ["Mast_cells_activated"] = new Dictionary<string, double>
            {
                ["KIT"] = 8.0,
                ["CPA3"] = 8.5,
                ["TPSAB1"] = 9.0,
                ["IL4"] = 6.5,
                ["IL13"] = 6.0
            },
            ["Eosinophils"] = new Dictionary<string, double>
            {
                ["SIGLEC8"] = 9.0,
                ["CCR3"] = 8.5,
                ["IL5RA"] = 7.5,
                ["PRG2"] = 8.0,
                ["EPX"] = 7.0
            },
            ["Neutrophils"] = new Dictionary<string, double>
            {
                ["CSF3R"] = 9.0,
                ["FCGR3B"] = 8.5,
                ["CEACAM8"] = 8.0,
                ["S100A12"] = 7.5,
                ["CXCR2"] = 7.0
            }
        };


    /// <summary>
    /// Signature genes whose HGNC symbol changed after the ESTIMATE gene lists were published: original symbol → current symbol.
    /// The default lists keep the original symbols of ESTIMATE's <c>SI_geneset.gmt</c>; a gene is matched under either symbol
    /// (<see cref="EstimateInfiltration(IReadOnlyDictionary{string, double}, IReadOnlyList{string}?, IReadOnlyList{string}?)"/>).
    /// Source: the HGNC-updated lists of <c>tidyestimate::gene_sets</c> (CRAN, KaiAragaki/tidyestimate) differ from the original lists in exactly these
    /// six positions; each original symbol is a listed synonym of the new one in tidyestimate's <c>common_genes</c> table.
    /// </summary>
    public static readonly IReadOnlyDictionary<string, string> SignatureGeneSymbolAliases = new Dictionary<string, string>(StringComparer.Ordinal)
    {
        ["FYB"] = "FYB1",
        ["WISP1"] = "CCN4",
        ["GPR124"] = "ADGRA2",
        ["LPPR4"] = "PLPPR4",
        ["TXNDC3"] = "NME8",
        ["ODZ4"] = "TENM4",
    };

    #endregion

    #region Records

    /// <summary>
    /// Result of ESTIMATE-style immune infiltration estimation.
    /// Source: Yoshihara et al. (2013), Nature Communications 4:2612.
    /// </summary>
    /// <param name="ImmuneScore">Enrichment score for immune signature genes. Higher values indicate greater immune infiltration.</param>
    /// <param name="StromalScore">Enrichment score for stromal signature genes. Higher values indicate greater stromal content.</param>
    /// <param name="EstimateScore">Combined score: ImmuneScore + StromalScore.</param>
    /// <param name="TumorPurity">Estimated tumor purity in [0, 1]. Computed as cos(a + b × EstimateScore).</param>
    /// <param name="OverlappingImmuneGenes">Number of immune signature genes found in the expression profile.</param>
    /// <param name="OverlappingStromalGenes">Number of stromal signature genes found in the expression profile.</param>
    public readonly record struct InfiltrationResult(
        double ImmuneScore,
        double StromalScore,
        double EstimateScore,
        double TumorPurity,
        int OverlappingImmuneGenes,
        int OverlappingStromalGenes);

    /// <summary>
    /// Result of NNLS-based immune cell type deconvolution.
    /// NNLS: Lawson &amp; Hanson (1995). Cell type framework: Newman et al. (2015).
    /// </summary>
    /// <param name="CellFractions">Dictionary mapping cell type names to their estimated fractions in [0, 1].</param>
    /// <param name="Correlation">Pearson correlation between observed and reconstructed expression profiles.</param>
    /// <param name="Rmse">Root mean square error of the deconvolution fit.</param>
    /// <param name="OverlappingGenes">Number of signature genes found in the expression profile.</param>
    public readonly record struct DeconvolutionResult(
        IReadOnlyDictionary<string, double> CellFractions,
        double Correlation,
        double Rmse,
        int OverlappingGenes);

    /// <summary>
    /// Result of CIBERSORT-style ν-support-vector-regression (ν-SVR) immune cell deconvolution.
    /// Source: Newman et al. (2015), Nature Methods 12(5):453-457 (CIBERSORT);
    /// Schölkopf et al. (2000), Neural Computation 12(5):1207-1245 (ν-SVR).
    /// </summary>
    /// <param name="CellFractions">Cell-type name → estimated fraction in [0, 1], summing to 1 (after zero-clip and renormalisation).</param>
    /// <param name="BestNu">The ν value (from <see cref="CibersortNuValues"/>) selected as giving the lowest RMSE.</param>
    /// <param name="Correlation">Pearson correlation cor(X·w, y) between the standardised mixture and its reconstruction at the selected ν (CIBERSORT "Correlation").</param>
    /// <param name="Rmse">Root mean square error sqrt(mean((X·w − y)²)) on the standardised scale at the selected ν (CIBERSORT "RMSE").</param>
    /// <param name="OverlappingGenes">Number of signature genes found in the expression profile.</param>
    public readonly record struct NuSvrDeconvolutionResult(
        IReadOnlyDictionary<string, double> CellFractions,
        double BestNu,
        double Correlation,
        double Rmse,
        int OverlappingGenes);

    /// <summary>
    /// Absolute mode of the CIBERSORT R script (<c>absolute = TRUE</c>, <c>abs_method</c>).
    /// </summary>
    public enum CibersortAbsoluteMode
    {
        /// <summary>Relative mode (default): the cell-type fractions sum to 1.</summary>
        None = 0,

        /// <summary><c>abs_method = "sig.score"</c>: the fractions are scaled by <c>median(sample) / max(median(all normalised mixture values), 1)</c>.</summary>
        SigScore = 1,

        /// <summary><c>abs_method = "no.sumto1"</c>: the clipped regression weights are reported without the sum-to-one constraint.</summary>
        NoSumToOne = 2,
    }

    /// <summary>
    /// Result of <see cref="RunCibersort"/> for one mixture sample — the columns of the CIBERSORT output
    /// (cell-type columns, <c>P-value</c>, <c>Correlation</c>, <c>RMSE</c>, <c>Absolute score</c>) plus the selected ν.
    /// </summary>
    /// <param name="Sample">Sample name (the mixture key).</param>
    /// <param name="CellFractions">Cell-type name → fraction (sum 1), or → absolute value in an absolute mode.</param>
    /// <param name="PValue">Permutation P-value; <see cref="double.NaN"/> without permutations (the R script prints 9999).</param>
    /// <param name="Correlation">cor(X·w, y) on the standardised data at the selected ν (CIBERSORT "Correlation"; 0 when undefined).</param>
    /// <param name="Rmse">sqrt(mean((X·w − y)²)) on the standardised data at the selected ν (CIBERSORT "RMSE").</param>
    /// <param name="BestNu">The ν of <c>{0.25, 0.5, 0.75}</c> with the lowest RMSE.</param>
    /// <param name="AbsoluteScore">Sum of the reported values in an absolute mode (CIBERSORT "Absolute score"); NaN in relative mode.</param>
    /// <param name="OverlappingGenes">Number of genes shared by the signature matrix and the mixtures.</param>
    public readonly record struct CibersortSampleResult(
        string Sample,
        IReadOnlyDictionary<string, double> CellFractions,
        double PValue,
        double Correlation,
        double Rmse,
        double BestNu,
        double AbsoluteScore,
        int OverlappingGenes);

    #endregion

    #region Immune Infiltration Estimation (ESTIMATE)

    /// <summary>
    /// Estimates immune and stromal infiltration from a gene expression profile with the single-sample enrichment scores of
    /// the <b>ESTIMATE</b> algorithm (Yoshihara et al., 2013): ssGSEA of Barbie et al. (2009) over the 141-gene stromal and the
    /// 141-gene immune signature.
    /// <para>
    /// Algorithm (as <c>estimateScore()</c> of the ESTIMATE R package, GPL-2, and <c>tidyestimate::estimate_score()</c>;
    /// verified against an independent base-R re-expression, see <c>tools/review/oracles/B26/estimate_oracle.R</c>):
    /// </para>
    /// <list type="number">
    /// <item><description>Rank the genes of the profile by expression; equal values get the <b>average rank</b> (R <c>rank(ties.method = "average")</c>)
    /// and are ordered by gene symbol (ordinal) so the score does not depend on the enumeration order of the dictionary.</description></item>
    /// <item><description>Walk down the ranking from the highest expression: a signature gene adds <c>rank^τ / Σ rank^τ</c> (τ = <see cref="SsGseaTau"/> = 0.25,
    /// the sum over the signature genes present), any other gene subtracts <c>1/(N − N_hit)</c>.</description></item>
    /// <item><description>The enrichment score is the <b>sum of the running sum over all N positions</b> (ssGSEA integral, not the maximum deviation of classic GSEA).
    /// <see cref="InfiltrationResult.EstimateScore"/> = immune + stromal score.</description></item>
    /// </list>
    /// <para>
    /// <b>Scale and platform.</b> The score is a sum over N positions and therefore grows with the number N of ranked genes. The ESTIMATE package
    /// ranks the 10,412 "common genes" shared by the Affymetrix, Agilent and RNA-seq platforms (<c>filterCommonGenes</c>); pass that set through
    /// the <see cref="EstimateInfiltration(IReadOnlyDictionary{string, double}, IReadOnlyList{string}?, IReadOnlyList{string}?, IReadOnlyCollection{string}?)"/> overload to reproduce
    /// the package. Without it the genes of the profile define N and the score is a relative, profile-specific quantity.
    /// <see cref="InfiltrationResult.TumorPurity"/> applies the Affymetrix-calibrated cosine of <see cref="EstimateTumorPurity"/> to that score, clamped to [0, 1]
    /// (the package reports NA below 0); use <see cref="EstimateTumorPurity"/> for the unclamped transform.
    /// </para>
    /// <para>
    /// A signature gene whose current HGNC symbol differs from the one of the original list (<see cref="SignatureGeneSymbolAliases"/>) is matched under either symbol.
    /// An empty profile, or a gene set without gene in the profile, scores 0 (the R package reports NA). A gene whose expression is NaN is
    /// treated as not measured: it is not ranked and does not count towards N (±Infinity is an ordinary, extreme value).
    /// </para>
    /// <para>
    /// Source: Yoshihara et al. (2013), Nature Communications 4:2612; Barbie et al. (2009), Nature 462:108-112 (ssGSEA);
    /// Hänzelmann et al. (2013), BMC Bioinformatics 14:7 (GSVA).
    /// </para>
    /// </summary>
    /// <param name="expressionProfile">Dictionary mapping gene names to expression values (e.g., log2 TPM).</param>
    /// <param name="immuneGenes">Custom immune signature gene set. If null, uses <see cref="DefaultImmuneSignatureGenes"/>.</param>
    /// <param name="stromalGenes">Custom stromal signature gene set. If null, uses <see cref="DefaultStromalSignatureGenes"/>.</param>
    /// <returns>An <see cref="InfiltrationResult"/> with immune score, stromal score, ESTIMATE score, and tumor purity.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="expressionProfile"/> is null.</exception>
    public static InfiltrationResult EstimateInfiltration(
        IReadOnlyDictionary<string, double> expressionProfile,
        IReadOnlyList<string>? immuneGenes = null,
        IReadOnlyList<string>? stromalGenes = null)
        => EstimateInfiltration(expressionProfile, immuneGenes, stromalGenes, commonGenes: null);

    /// <summary>
    /// <see cref="EstimateInfiltration(IReadOnlyDictionary{string, double}, IReadOnlyList{string}?, IReadOnlyList{string}?)"/> restricted to a set of genes:
    /// only the genes of <paramref name="commonGenes"/> are ranked (ESTIMATE's <c>filterCommonGenes</c> step; with the 10,412 common genes of the ESTIMATE
    /// package this reproduces its scores). Genes of the profile outside the set are ignored, as are signature genes outside it.
    /// </summary>
    /// <param name="expressionProfile">Dictionary mapping gene names to expression values.</param>
    /// <param name="immuneGenes">Custom immune signature gene set, or null for the default.</param>
    /// <param name="stromalGenes">Custom stromal signature gene set, or null for the default.</param>
    /// <param name="commonGenes">The genes to rank (ordinal symbol match), or null to rank every gene of the profile.</param>
    /// <exception cref="ArgumentNullException"><paramref name="expressionProfile"/> is null.</exception>
    public static InfiltrationResult EstimateInfiltration(
        IReadOnlyDictionary<string, double> expressionProfile,
        IReadOnlyList<string>? immuneGenes,
        IReadOnlyList<string>? stromalGenes,
        IReadOnlyCollection<string>? commonGenes)
    {
        ArgumentNullException.ThrowIfNull(expressionProfile);

        immuneGenes ??= DefaultImmuneSignatureGenes;
        stromalGenes ??= DefaultStromalSignatureGenes;

        var ranking = RankProfile(expressionProfile, commonGenes);
        if (ranking.Genes.Length == 0)
        {
            return new InfiltrationResult(0.0, 0.0, 0.0, ComputeTumorPurity(0.0), 0, 0);
        }

        var immuneOverlap = ResolveSignatureGenes(immuneGenes, ranking.Index);
        var stromalOverlap = ResolveSignatureGenes(stromalGenes, ranking.Index);

        double immuneScore = ComputeSsGseaScore(ranking, immuneOverlap);
        double stromalScore = ComputeSsGseaScore(ranking, stromalOverlap);
        double estimateScore = immuneScore + stromalScore;
        double tumorPurity = ComputeTumorPurity(estimateScore);

        return new InfiltrationResult(
            immuneScore,
            stromalScore,
            estimateScore,
            tumorPurity,
            immuneOverlap.Count,
            stromalOverlap.Count);
    }

    /// <summary>
    /// Converts a cohort-scaled ESTIMATE score into an <b>absolute</b> tumour-purity estimate
    /// using the closed-form transform published in the ESTIMATE paper.
    /// <para>
    /// <c>purity = cos(0.6049872018 + 0.0001467884 × ESTIMATEScore)</c>
    /// </para>
    /// <para>
    /// This is an <b>opt-in</b> alternative to the relative <see cref="InfiltrationResult.TumorPurity"/>
    /// returned by <see cref="EstimateInfiltration"/>: that field applies the same cosine to the
    /// library's <i>single-sample, un-normalised</i> ssGSEA integral and is therefore a relative
    /// value, whereas this method applies the transform to a caller-supplied ESTIMATE score that is
    /// on the original ESTIMATE numeric scale (the sum of the cohort-/rank-normalised immune and
    /// stromal ssGSEA scores produced by the ESTIMATE R package).
    /// </para>
    /// <para>
    /// <b>Domain.</b> The regression curve was fit by nonlinear least squares against ABSOLUTE
    /// purity on TCGA <b>Affymetrix</b> data; it is calibrated for, and should only be applied to,
    /// Affymetrix-derived ESTIMATE scores (it is not valid for RNA-seq-derived scores). Following the
    /// reference implementation, when the cosine evaluates to a <b>negative</b> value the purity is
    /// undefined and this method returns <see cref="double.NaN"/> (the R <c>estimate</c>/
    /// <c>tidyestimate</c> packages set such values to <c>NA</c>); otherwise the returned purity lies
    /// in (0, 1].
    /// </para>
    /// <para>
    /// Source: Yoshihara et al. (2013), Nature Communications 4:2612, doi:10.1038/ncomms3612
    /// ("Tumor purity was estimated …  Tumor_purity = cos(0.6049872018 + 0.0001467884 × ESTIMATEScore)";
    /// "regression curve … based on ABSOLUTE … by applying the nonlinear least squares method").
    /// Reference implementation: ESTIMATE R package; tidyestimate <c>estimate_score()</c>
    /// (<c>purity = cos(0.6049872018 + 0.0001467884 * estimate); purity = ifelse(purity &lt; 0, NA, purity)</c>).
    /// </para>
    /// </summary>
    /// <param name="estimateScore">
    /// The ESTIMATE score (immune + stromal enrichment) on the original ESTIMATE numeric scale,
    /// derived from Affymetrix expression data.
    /// </param>
    /// <returns>
    /// The absolute tumour purity in (0, 1], or <see cref="double.NaN"/> when the score lies outside
    /// the domain where the cosine model yields a non-negative purity.
    /// </returns>
    public static double EstimateTumorPurity(double estimateScore)
    {
        // ESTIMATE->ABSOLUTE transform calibrated on Affymetrix data (Yoshihara 2013) — platform-contingent
        // off-array. Strict mode throws; Moderate/Permissive allow it with that caveat.
        Seqeron.Genomics.Core.LimitationPolicy.Enforce("ONCO-IMMUNE-001");

        double purity = Math.Cos(EstimatePurityCoefficientA + EstimatePurityCoefficientB * estimateScore);

        // Reference implementation (ESTIMATE / tidyestimate): negative cosine values are out of the
        // calibrated domain and are reported as NA. We mirror that as NaN rather than clamping,
        // because a clamped 0 would falsely imply a valid (fully non-tumour) estimate.
        return purity < 0.0 ? double.NaN : purity;
    }

    #endregion

    #region Immune Cell Deconvolution (NNLS)

    /// <summary>
    /// Deconvolutes immune cell type proportions from a bulk expression profile
    /// using Non-Negative Least Squares (NNLS) regression.
    /// <para>
    /// Algorithm: Solves the linear system m = S × f where:
    /// - m is the mixture expression vector (observed gene expression),
    /// - S is the signature matrix (reference expression of each cell type),
    /// - f is the fraction vector (unknown cell type proportions).
    /// The NNLS algorithm finds f that minimizes ||m - S·f||² subject to f ≥ 0,
    /// then normalizes f so that sum(f) = 1.
    /// </para>
    /// <para>
    /// This is the NNLS/LLSR deconvolution approach as used by Abbas et al. (2009,
    /// PLoS One 4:e6098) — distinct from CIBERSORT which uses ν-SVR (Newman et al., 2015).
    /// NNLS: Lawson &amp; Hanson (1995), Solving Least Squares Problems, SIAM, Chapter 23.
    /// Cell type framework: Newman et al. (2015), Nature Methods 12(5):453-457.
    /// </para>
    /// <para>
    /// The solver is the Lawson–Hanson active-set algorithm (a candidate whose coefficient in the passive-set fit is not positive
    /// is rejected, step 6, as in SciPy); the least squares on the passive set is solved through the normal equations followed by
    /// guarded iterative refinement on the residual of the original system. It reproduces <c>scipy.optimize.nnls</c> (residual
    /// within 4e-15 and the solution within 1.1e-14 on 280 random systems, within 6e-14 on the 1296 × 17 ABIS matrix; see the
    /// Evidence file). On a signature matrix with nearly collinear columns (columns agreeing to ~1e-7, condition number above
    /// ~1e7) the normal equations cannot resolve the difference, a column that SciPy's QR still accepts is rejected as dependent,
    /// and the residual can exceed SciPy's by up to ~8e-8 (relative 1.6e-5, 6 of 60 harsh test systems).
    /// <see cref="DeconvolutionResult.Correlation"/> is scale-free; <see cref="DeconvolutionResult.Rmse"/> compares the mixture with
    /// the reconstruction <c>S·f</c> from the <b>normalised</b> fractions (sum 1), so it also contains the scale ratio between
    /// mixture and signature and is meaningful when both are on the same scale. If <paramref name="signatureMatrix"/> is null the
    /// illustrative <see cref="DefaultSignatureMatrix"/> is used (not LM22).
    /// </para>
    /// </summary>
    /// <param name="expressionProfile">Dictionary mapping gene names to expression values.</param>
    /// <param name="signatureMatrix">
    /// Signature matrix: outer key = cell type name, inner dictionary = gene name → reference expression.
    /// If null, uses <see cref="DefaultSignatureMatrix"/>.
    /// </param>
    /// <param name="maxIterations">Maximum number of NNLS iterations (default: 1000).</param>
    /// <returns>A <see cref="DeconvolutionResult"/> with cell type fractions, correlation, RMSE, and overlap count.</returns>
    public static DeconvolutionResult DeconvoluteImmuneCells(
        IReadOnlyDictionary<string, double> expressionProfile,
        IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>>? signatureMatrix = null,
        int maxIterations = 1000)
    {
        ArgumentNullException.ThrowIfNull(expressionProfile);

        // Deconvolution against the bundled ABIS (or caller) matrix — NOT CIBERSORT-LM22-identical.
        // Strict mode throws; Moderate/Permissive allow it.
        Seqeron.Genomics.Core.LimitationPolicy.Enforce("ONCO-IMMUNE-001");

        signatureMatrix ??= DefaultSignatureMatrix;

        // Collect all genes present in both signature and expression profile.
        var allSignatureGenes = signatureMatrix.Values
            .SelectMany(cellGenes => cellGenes.Keys)
            .Distinct()
            .ToList();

        var overlappingGenes = allSignatureGenes
            .Where(g => expressionProfile.ContainsKey(g))
            .ToList();

        var cellTypes = signatureMatrix.Keys.ToList();

        if (overlappingGenes.Count == 0 || cellTypes.Count == 0)
        {
            var emptyFractions = cellTypes.ToDictionary(ct => ct, _ => 0.0);
            return new DeconvolutionResult(
                emptyFractions,
                Correlation: 0.0,
                Rmse: 0.0,
                OverlappingGenes: 0);
        }

        // Build the mixture vector m and signature matrix S.
        int nGenes = overlappingGenes.Count;
        int nCellTypes = cellTypes.Count;

        double[] m = new double[nGenes];
        double[,] s = new double[nGenes, nCellTypes];

        for (int i = 0; i < nGenes; i++)
        {
            m[i] = expressionProfile[overlappingGenes[i]];
            for (int j = 0; j < nCellTypes; j++)
            {
                if (signatureMatrix[cellTypes[j]].TryGetValue(overlappingGenes[i], out double val))
                {
                    s[i, j] = val;
                }
            }
        }

        // Solve using NNLS (Lawson-Hanson algorithm).
        double[] fractions = SolveNnls(s, m, nGenes, nCellTypes, maxIterations);

        // Normalize fractions to sum to 1.
        double sum = fractions.Sum();
        if (sum > 0)
        {
            for (int j = 0; j < nCellTypes; j++)
            {
                fractions[j] /= sum;
            }
        }

        // Compute reconstructed expression and quality metrics.
        double[] reconstructed = new double[nGenes];
        for (int i = 0; i < nGenes; i++)
        {
            for (int j = 0; j < nCellTypes; j++)
            {
                reconstructed[i] += s[i, j] * fractions[j];
            }
        }

        double correlation = ComputePearsonCorrelation(m, reconstructed);
        double rmse = ComputeRmse(m, reconstructed);

        var cellFractions = new Dictionary<string, double>();
        for (int j = 0; j < nCellTypes; j++)
        {
            cellFractions[cellTypes[j]] = fractions[j];
        }

        return new DeconvolutionResult(
            cellFractions,
            correlation,
            rmse,
            overlappingGenes.Count);
    }

    #endregion

    #region Immune Cell Deconvolution (CIBERSORT ν-SVR)

    /// <summary>
    /// Deconvolutes immune cell-type proportions of ONE bulk expression profile with the <b>CIBERSORT core algorithm</b>
    /// (<c>CoreAlg</c> of the CIBERSORT script; Newman et al., 2015): linear-kernel <b>ν-support-vector regression</b>
    /// solved by LIBSVM (Chang &amp; Lin, 2011), exactly as R <c>e1071::svm(type = "nu-regression", kernel = "linear",
    /// nu = ν, scale = FALSE)</c> does.
    /// <para>
    /// Algorithm (identical step for step to CIBERSORT, see <c>docs/Evidence/IMMUNE-NUSVR-001-Evidence.md</c>):
    /// </para>
    /// <list type="number">
    /// <item><description>Genes = intersection of the signature matrix and the profile, sorted by name (ordinal), as the script
    /// sorts both inputs by row name.</description></item>
    /// <item><description>The signature matrix is z-scored with <b>one</b> mean and <b>one</b> sample standard deviation
    /// (n − 1) for the whole matrix: <c>X ← (X − mean(X)) / sd(X)</c>; the mixture vector is z-scored with its own mean and
    /// sample sd: <c>y ← (y − mean(y)) / sd(y)</c>.</description></item>
    /// <item><description>For each ν of <see cref="CibersortNuValues"/> (0.25, 0.5, 0.75; cost C = <see cref="NuSvrCost"/> = 1,
    /// tolerance 0.001, shrinking) the ν-SVR of y on the columns of X is solved; the weights are
    /// <c>w = coefs · SV</c> (= Σᵢ (αᵢ − αᵢ*)·xᵢ), negative weights are set to 0 and the rest is divided by its sum.</description></item>
    /// <item><description>The ν with the lowest <c>RMSE = sqrt(mean((X·w − y)²))</c> of these normalised weights is kept
    /// (<c>which.min</c>: the first one on a tie); <see cref="NuSvrDeconvolutionResult.Correlation"/> is
    /// <c>cor(X·w, y)</c> at that ν. Both are reported on CIBERSORT's standardised scale (CIBERSORT's "Correlation" and
    /// "RMSE" output columns).</description></item>
    /// </list>
    /// <para>
    /// The CIBERSORT pipeline around this core — quantile normalisation of the mixtures, the permutation P-value, absolute
    /// mode — is <see cref="RunCibersort"/>. The two coincide for a single sample with QN, P-value and absolute mode off.
    /// </para>
    /// <para>
    /// <b>Signature matrices.</b> CIBERSORT is normally run with LM22 (547 genes × 22 cell types), distributed by Stanford under
    /// a non-commercial licence that forbids redistribution; it is <b>not</b> bundled — obtain <c>LM22.txt</c> from
    /// https://cibersort.stanford.edu under your own licence and pass it through <see cref="LoadSignatureMatrix"/>. The
    /// redistributable (CC BY 4.0) ABIS-Seq matrix of Monaco et al. (2019) is bundled
    /// (<see cref="LoadBundledAbisSignatureMatrix"/>). If <paramref name="signatureMatrix"/> is null the small illustrative
    /// <see cref="DefaultSignatureMatrix"/> is used — hand-assigned marker weights, <b>not</b> LM22 and not derived from any
    /// dataset; use it for demonstrations only.
    /// </para>
    /// <para>
    /// A degenerate input — a constant mixture, or a signature matrix without variance — has no regression problem: the
    /// fractions are all 0, <see cref="NuSvrDeconvolutionResult.BestNu"/> is the first ν and correlation/RMSE are 0 (the
    /// R script would stop with an error).
    /// </para>
    /// <para>
    /// Source: Newman et al. (2015), Nature Methods 12(5):453-457, doi:10.1038/nmeth.3337 (Methods); the CIBERSORT R script
    /// v1.04 (<c>CoreAlg</c>, <c>CIBERSORT</c>); Schölkopf et al. (2000), Neural Computation 12(5):1207-1245; Chang &amp; Lin
    /// (2011), ACM TIST 2(3):27 (LIBSVM, <see cref="LibSvmNuSvr"/>).
    /// </para>
    /// </summary>
    /// <param name="expressionProfile">Dictionary mapping gene names to expression values (mixture vector m); finite values only.</param>
    /// <param name="signatureMatrix">
    /// Signature matrix B: outer key = cell type, inner dictionary = gene → reference expression (a gene missing from a cell
    /// type's dictionary counts as 0). If null, uses <see cref="DefaultSignatureMatrix"/> (NOT LM22 — see remarks).
    /// </param>
    /// <param name="nuValues">ν values to sweep, each in (0, 1]. If null, uses <see cref="CibersortNuValues"/> (0.25, 0.5, 0.75).</param>
    /// <returns>A <see cref="NuSvrDeconvolutionResult"/> with cell-type fractions, the selected ν, correlation, RMSE, and overlap count.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="expressionProfile"/> is null.</exception>
    /// <exception cref="ArgumentException">A non-finite expression value, or an empty <paramref name="nuValues"/>.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A ν outside (0, 1].</exception>
    public static NuSvrDeconvolutionResult DeconvoluteImmuneCellsNuSvr(
        IReadOnlyDictionary<string, double> expressionProfile,
        IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>>? signatureMatrix = null,
        IReadOnlyList<double>? nuValues = null)
    {
        ArgumentNullException.ThrowIfNull(expressionProfile);

        // A non-finite (NaN / ±Infinity) expression value would propagate through z-score standardisation, the solver
        // and the fit diagnostics, leaking a NaN/Infinity into the contracted-finite output fields. The linear-mixture
        // model is defined only for finite expression, so reject non-finite input up front.
        foreach (var value in expressionProfile.Values)
        {
            if (!double.IsFinite(value))
                throw new ArgumentException(
                    "Expression profile contains a non-finite value (NaN or Infinity); ν-SVR deconvolution requires finite expression.",
                    nameof(expressionProfile));
        }

        // Deconvolution against the bundled ABIS (or caller) matrix — NOT CIBERSORT-LM22-identical.
        // Strict mode throws; Moderate/Permissive allow it.
        Seqeron.Genomics.Core.LimitationPolicy.Enforce("ONCO-IMMUNE-001");

        signatureMatrix ??= DefaultSignatureMatrix;
        IReadOnlyList<double> nus = ValidateNuValues(nuValues ?? CibersortNuValues);

        var cellTypes = signatureMatrix.Keys.ToList();
        List<string> genes = SortedSignatureGenes(signatureMatrix, expressionProfile.ContainsKey);

        if (genes.Count == 0 || cellTypes.Count == 0)
        {
            var emptyFractions = cellTypes.ToDictionary(ct => ct, _ => 0.0);
            return new NuSvrDeconvolutionResult(emptyFractions, BestNu: 0.0, Correlation: 0.0, Rmse: 0.0, OverlappingGenes: 0);
        }

        double[,] b = BuildSignatureMatrix(signatureMatrix, cellTypes, genes);
        double[] m = new double[genes.Count];
        for (int i = 0; i < m.Length; i++)
            m[i] = expressionProfile[genes[i]];

        CoreAlgResult core = CibersortCore(b, m, nus);
        double[] fractions = NormalizeToSumOne(core.Weights);

        var cellFractions = new Dictionary<string, double>();
        for (int j = 0; j < cellTypes.Count; j++)
            cellFractions[cellTypes[j]] = fractions[j];

        return new NuSvrDeconvolutionResult(cellFractions, core.BestNu, core.Correlation, core.Rmse, genes.Count);
    }

    /// <summary>
    /// The complete <b>CIBERSORT</b> pipeline (<c>CIBERSORT()</c> of the CIBERSORT R script v1.04; Newman et al., 2015) for a
    /// matrix of mixture samples: log detection, quantile normalisation, gene intersection, ν-SVR core algorithm per sample,
    /// permutation P-value and absolute mode. With the defaults it reproduces <c>CIBERSORT(sig, mix, perm, QN = TRUE,
    /// absolute = FALSE)</c> of R (e1071 / LIBSVM; preprocessCore) to the solver tolerance — verified against the real R
    /// packages (see the Evidence file).
    /// <list type="number">
    /// <item><description><b>Log detection.</b> If the largest value of the mixture matrix is below 50, the matrix is taken to be
    /// in log2 space and replaced by 2^Y (<paramref name="autoAntiLog"/>).</description></item>
    /// <item><description><b>Quantile normalisation</b> (<paramref name="quantileNormalize"/>, default on): every sample gets the
    /// mean of the sorted samples as its distribution — <c>preprocessCore::normalize.quantiles</c>, including its rule for ties
    /// (the average rank; a half-integer rank takes the mean of the two neighbouring target values). A single sample is unchanged.</description></item>
    /// <item><description>Genes = intersection of the signature matrix and the mixtures, sorted by name (ordinal).</description></item>
    /// <item><description>Core algorithm per sample as in <see cref="DeconvoluteImmuneCellsNuSvr"/>.</description></item>
    /// <item><description><b>P-value</b> (<paramref name="permutations"/> &gt; 0; CIBERSORT recommends ≥ 100): the null distribution
    /// is the correlation of <paramref name="permutations"/> random mixtures (as many values as there are genes, drawn without
    /// replacement from all values of the normalised mixture matrix, then standardised); the sorted null distribution gives
    /// <c>p = 1 − which.min(|null − r|) / length(null)</c> for each sample's correlation r. The random draws are those of R
    /// <c>set.seed(<paramref name="seed"/>); sample(n, k)</c> (Mersenne-Twister, rejection sampling), so the P-values
    /// equal those of the R script run after the same <c>set.seed</c>. Without permutations the P-value is NaN (the script prints 9999).</description></item>
    /// <item><description><b>Absolute mode</b> (<paramref name="absoluteMode"/>): <see cref="CibersortAbsoluteMode.SigScore"/>
    /// multiplies the fractions of a sample by <c>median(sample) / max(median(all normalised values), 1)</c>;
    /// <see cref="CibersortAbsoluteMode.NoSumToOne"/> keeps the clipped weights without the sum-to-one constraint. The
    /// absolute score is the sum of the reported values.</description></item>
    /// </list>
    /// <para>
    /// Samples must share one gene set (the mixture is a matrix); gene names are matched exactly (case-sensitive), as in the
    /// script. See <see cref="DeconvoluteImmuneCellsNuSvr"/> for the signature matrices and for degenerate inputs.
    /// </para>
    /// <para>
    /// Source: the CIBERSORT R script v1.04 (<c>CIBERSORT</c>, <c>CoreAlg</c>, <c>doPerm</c>); Newman et al. (2015) Nature Methods
    /// 12:453; Bolstad et al. (2003), Bioinformatics 19:185 (quantile normalisation; preprocessCore <c>qnorm.c</c>); R
    /// <c>src/main/RNG.c</c>, <c>random.c</c> for the random stream.
    /// </para>
    /// </summary>
    /// <param name="mixtures">Sample name → (gene → expression); every sample must have the same genes, all values finite.</param>
    /// <param name="signatureMatrix">Cell type → (gene → reference expression); null = <see cref="DefaultSignatureMatrix"/> (illustrative, not LM22).</param>
    /// <param name="permutations">Number of permutations for the P-value; 0 = none.</param>
    /// <param name="quantileNormalize">Quantile-normalise the mixture samples (CIBERSORT default: yes).</param>
    /// <param name="absoluteMode">Absolute mode of CIBERSORT (default: off).</param>
    /// <param name="seed">Seed of the permutation stream (R <c>set.seed</c>).</param>
    /// <param name="autoAntiLog">Apply the "max &lt; 50 ⇒ 2^Y" log detection of the script (default: yes).</param>
    /// <param name="nuValues">ν values to sweep; null = 0.25, 0.5, 0.75.</param>
    /// <returns>One <see cref="CibersortSampleResult"/> per sample, in the order of <paramref name="mixtures"/>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="mixtures"/> is null.</exception>
    /// <exception cref="ArgumentException">No sample, samples with different genes, a non-finite value, or an empty <paramref name="nuValues"/>.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Negative <paramref name="permutations"/>, or a ν outside (0, 1].</exception>
    public static IReadOnlyList<CibersortSampleResult> RunCibersort(
        IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>> mixtures,
        IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>>? signatureMatrix = null,
        int permutations = 0,
        bool quantileNormalize = true,
        CibersortAbsoluteMode absoluteMode = CibersortAbsoluteMode.None,
        int seed = 1,
        bool autoAntiLog = true,
        IReadOnlyList<double>? nuValues = null)
    {
        ArgumentNullException.ThrowIfNull(mixtures);
        if (mixtures.Count == 0)
            throw new ArgumentException("At least one mixture sample is required.", nameof(mixtures));
        ArgumentOutOfRangeException.ThrowIfNegative(permutations);
        if (!Enum.IsDefined(absoluteMode))
            throw new ArgumentOutOfRangeException(nameof(absoluteMode), absoluteMode, "Unknown absolute mode.");

        var sampleNames = mixtures.Keys.ToList();
        int nSamples = sampleNames.Count;
        List<string> mixGenes = SortedMixtureGenes(mixtures);

        Seqeron.Genomics.Core.LimitationPolicy.Enforce("ONCO-IMMUNE-001");

        signatureMatrix ??= DefaultSignatureMatrix;
        IReadOnlyList<double> nus = ValidateNuValues(nuValues ?? CibersortNuValues);
        var cellTypes = signatureMatrix.Keys.ToList();

        // Mixture matrix Y (genes sorted by name × samples).
        double[,] y = new double[mixGenes.Count, nSamples];
        for (int s = 0; s < nSamples; s++)
        {
            var sample = mixtures[sampleNames[s]];
            for (int g = 0; g < mixGenes.Count; g++)
                y[g, s] = sample[mixGenes[g]];
        }

        // Anti-log if max < 50 (CIBERSORT.R: the mixture is assumed to be log2 expression).
        if (autoAntiLog && mixGenes.Count > 0)
        {
            double max = double.NegativeInfinity;
            foreach (double v in y)
                max = Math.Max(max, v);
            if (max < 50)
            {
                for (int g = 0; g < mixGenes.Count; g++)
                    for (int s = 0; s < nSamples; s++)
                        y[g, s] = Math.Pow(2, y[g, s]);
            }
        }

        if (quantileNormalize && mixGenes.Count > 0)
            y = QuantileNormalize(y);

        double yMedian = 1.0;
        if (mixGenes.Count > 0)
        {
            var all = new List<double>(y.Length);
            foreach (double v in y)
                all.Add(v);
            yMedian = Math.Max(StatisticsHelper.Median(all), 1.0);
        }

        // Intersect genes (both sorted by name, so the order is preserved).
        var mixIndex = new Dictionary<string, int>(mixGenes.Count, StringComparer.Ordinal);
        for (int g = 0; g < mixGenes.Count; g++)
            mixIndex[mixGenes[g]] = g;
        List<string> genes = SortedSignatureGenes(signatureMatrix, mixIndex.ContainsKey);
        int nGenes = genes.Count;

        var results = new CibersortSampleResult[nSamples];
        if (nGenes == 0 || cellTypes.Count == 0)
        {
            for (int s = 0; s < nSamples; s++)
                results[s] = new CibersortSampleResult(
                    sampleNames[s], cellTypes.ToDictionary(ct => ct, _ => 0.0),
                    PValue: double.NaN, Correlation: 0.0, Rmse: 0.0, BestNu: 0.0,
                    AbsoluteScore: absoluteMode == CibersortAbsoluteMode.None ? double.NaN : 0.0, OverlappingGenes: 0);
            return results;
        }

        double[,] xz = StandardizeMatrix(BuildSignatureMatrix(signatureMatrix, cellTypes, genes));
        var yz = new double[nGenes, nSamples];
        for (int g = 0; g < nGenes; g++)
            for (int s = 0; s < nSamples; s++)
                yz[g, s] = y[mixIndex[genes[g]], s];

        // Empirical null distribution of correlation coefficients (doPerm).
        double[]? nullDistribution = permutations > 0 ? CibersortNullDistribution(xz, yz, permutations, seed, nus) : null;

        for (int s = 0; s < nSamples; s++)
        {
            var raw = new double[nGenes];
            for (int g = 0; g < nGenes; g++)
                raw[g] = yz[g, s];

            CoreAlgResult core = CoreAlgOnStandardized(xz, Standardize(raw), nus);

            double[] w = absoluteMode == CibersortAbsoluteMode.NoSumToOne ? core.Weights : NormalizeToSumOne(core.Weights);
            if (absoluteMode == CibersortAbsoluteMode.SigScore)
            {
                double scale = StatisticsHelper.Median(raw) / yMedian;
                for (int j = 0; j < w.Length; j++)
                    w[j] *= scale;
            }

            double pValue = nullDistribution is null ? double.NaN : PermutationPValue(nullDistribution, core.Correlation);
            double absoluteScore = absoluteMode == CibersortAbsoluteMode.None ? double.NaN : w.Sum();

            var fractions = new Dictionary<string, double>();
            for (int j = 0; j < cellTypes.Count; j++)
                fractions[cellTypes[j]] = w[j];

            results[s] = new CibersortSampleResult(
                sampleNames[s], fractions, pValue, core.Correlation, core.Rmse, core.BestNu, absoluteScore, nGenes);
        }

        return results;
    }

    /// <summary>
    /// Parses a CIBERSORT LM22-format signature matrix from tab-separated text into the
    /// <c>cellType → (gene → value)</c> shape consumed by <see cref="DeconvoluteImmuneCellsNuSvr"/>,
    /// <see cref="RunCibersort"/> and <see cref="DeconvoluteImmuneCells"/>.
    /// <para>
    /// Format (per the LM22 distribution, read by R <c>read.table(sep = "\t", header = TRUE, row.names = 1)</c> in the CIBERSORT
    /// script): a tab-separated table whose first row is a header — the first column label (e.g. "Gene symbol") followed by the
    /// cell-type column names — and whose subsequent rows each give a gene symbol followed by one numeric value per cell type.
    /// Surrounding double quotes of a field are removed (as R does). Blank lines are skipped. The full LM22 is 547 genes × 22
    /// cell types. Gene symbols are kept exactly as written (matching against a mixture is case-sensitive, as in CIBERSORT).
    /// </para>
    /// <para>
    /// As in CIBERSORT ("no missing values") every value must be a finite number; duplicated gene symbols and duplicated
    /// cell-type names are rejected (R: "duplicate 'row.names' are not allowed").
    /// </para>
    /// <para>
    /// <b>Licence.</b> The LM22 matrix itself is NOT bundled: Stanford distributes it under a
    /// non-commercial licence forbidding redistribution. Obtain <c>LM22.txt</c> from
    /// https://cibersort.stanford.edu under your own licence and pass its contents here.
    /// Source (format): Newman et al. (2015), Nature Methods 12(5):453-457, Supplementary Table; CIBERSORT R script v1.04.
    /// </para>
    /// </summary>
    /// <param name="tsvLines">The lines of an LM22-format TSV (first line = header).</param>
    /// <returns>A signature matrix: cell-type name → (gene symbol → reference expression value).</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="tsvLines"/> is null.</exception>
    /// <exception cref="FormatException">If the header or any data row is malformed (no columns, ragged rows, non-numeric or non-finite value, empty or duplicated gene symbol, empty or duplicated cell-type name).</exception>
    public static IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>> LoadSignatureMatrix(
        IEnumerable<string> tsvLines)
    {
        ArgumentNullException.ThrowIfNull(tsvLines);

        using var e = tsvLines.GetEnumerator();

        // Skip leading blank lines, then read the header.
        string? header = null;
        while (e.MoveNext())
        {
            if (!string.IsNullOrWhiteSpace(e.Current))
            {
                header = e.Current;
                break;
            }
        }

        if (header is null)
            throw new FormatException("Signature matrix is empty: no header row found.");

        string[] headerCols = header.Split('\t');
        if (headerCols.Length < 2)
            throw new FormatException("Signature matrix header must have a gene-symbol column followed by at least one cell-type column.");

        int nCellTypes = headerCols.Length - 1;
        var cellTypeNames = new string[nCellTypes];
        var matrix = new Dictionary<string, Dictionary<string, double>>(nCellTypes, StringComparer.Ordinal);
        for (int j = 0; j < nCellTypes; j++)
        {
            string name = Unquote(headerCols[j + 1]);
            if (name.Length == 0)
                throw new FormatException($"Signature matrix header column {j + 2} has an empty cell-type name.");
            if (matrix.ContainsKey(name))
                throw new FormatException($"Duplicate cell-type name '{name}' in the signature-matrix header.");
            cellTypeNames[j] = name;
            matrix[name] = new Dictionary<string, double>(StringComparer.Ordinal);
        }

        var seenGenes = new HashSet<string>(StringComparer.Ordinal);
        while (e.MoveNext())
        {
            string line = e.Current;
            if (string.IsNullOrWhiteSpace(line))
                continue;

            string[] cols = line.Split('\t');
            if (cols.Length != headerCols.Length)
                throw new FormatException(
                    $"Ragged signature-matrix row: expected {headerCols.Length} columns, got {cols.Length}.");

            string gene = Unquote(cols[0]);
            if (gene.Length == 0)
                throw new FormatException("Signature matrix row with an empty gene symbol.");
            if (!seenGenes.Add(gene))
                throw new FormatException($"Duplicate gene symbol '{gene}' in the signature matrix.");

            for (int j = 0; j < nCellTypes; j++)
            {
                string cell = Unquote(cols[j + 1]);
                if (!double.TryParse(cell, NumberStyles.Float, CultureInfo.InvariantCulture, out double val))
                    throw new FormatException($"Non-numeric signature value '{cols[j + 1]}' for gene '{gene}', cell type '{cellTypeNames[j]}'.");
                if (!double.IsFinite(val))
                    throw new FormatException($"Non-finite signature value '{cols[j + 1]}' for gene '{gene}', cell type '{cellTypeNames[j]}' (CIBERSORT requires no missing values).");
                matrix[cellTypeNames[j]][gene] = val;
            }
        }

        return matrix.ToDictionary(
            kvp => kvp.Key,
            kvp => (IReadOnlyDictionary<string, double>)kvp.Value);
    }

    /// <summary>
    /// Loads the <b>bundled ABIS-Seq immune-cell signature matrix</b> (Monaco et al., 2019) so that
    /// <see cref="DeconvoluteImmuneCellsNuSvr"/> / <see cref="RunCibersort"/> work out-of-the-box without a caller-supplied matrix.
    /// <para>
    /// The matrix is the RNA-seq (ABIS-Seq) "well-conditioned signature matrix" of Monaco et al. (2019):
    /// <see cref="AbisSignatureGeneCount"/> genes × <see cref="AbisSignatureCellTypeCount"/> immune cell
    /// types (Monocytes C, NK, T CD8 Memory, T CD4 Naive, T CD8 Naive, B Naive, T CD4 Memory, MAIT,
    /// T gd Vd2, Neutrophils LD, T gd non-Vd2, Basophils LD, Monocytes NC+I, B Memory, mDCs, pDCs,
    /// Plasmablasts). Values are mRNA-abundance-normalised TPM on the original ABIS scale.
    /// Pass the result as the <c>signatureMatrix</c> argument of <see cref="DeconvoluteImmuneCellsNuSvr"/>,
    /// <see cref="RunCibersort"/> or <see cref="DeconvoluteImmuneCells"/>.
    /// </para>
    /// <para>
    /// <b>Provenance and licence.</b> The matrix is Table S5 (sheet "ABIS-Seq") of the open-access paper,
    /// retrieved from PMC6367568 supplementary file <c>mmc6.xlsx</c>. The article is published under the
    /// Creative Commons Attribution 4.0 (CC BY 4.0) licence ("© 2019 The Authors. This is an open access
    /// article under the CC BY license"), which permits redistribution with attribution; the bundled
    /// resource carries this provenance/licence in its header. Unlike CIBERSORT LM22 (Stanford,
    /// no-redistribution — caller-supplied via <see cref="LoadSignatureMatrix"/>), ABIS may be bundled.
    /// Two gene symbols that Excel had converted to date serials in the supplementary file (<c>43161</c>, <c>43162</c>) are
    /// restored to <c>MARC2</c> and <c>MARCH3</c> as in the authors' own matrix (github.com/giannimonaco/ABIS); the values
    /// agree with that file in all 1296 × 17 cells (largest absolute difference 5.6e-17, i.e. text-conversion noise).
    /// Source: Monaco G, Lee B, Xu W, et al. "RNA-Seq Signatures Normalized by mRNA Abundance Allow
    /// Absolute Deconvolution of Human Immune Cell Types." Cell Reports 26(6):1627-1640.e7, 2019,
    /// doi:10.1016/j.celrep.2019.01.041; PMID:30726743.
    /// </para>
    /// </summary>
    /// <returns>The bundled ABIS-Seq signature matrix: cell-type name → (gene symbol → reference expression value).</returns>
    public static IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>> LoadBundledAbisSignatureMatrix()
    {
        var asm = typeof(ImmuneAnalyzer).Assembly;
        using Stream stream = asm.GetManifestResourceStream(AbisResourceName)
            ?? throw new InvalidOperationException($"Bundled ABIS signature matrix resource '{AbisResourceName}' was not found.");
        using var reader = new StreamReader(stream);

        // The bundled TSV carries a provenance/licence header in '#'-prefixed comment lines; strip
        // them so LoadSignatureMatrix sees the gene/cell-type header as the first non-blank line.
        return LoadSignatureMatrix(ReadNonCommentLines(reader));

        static IEnumerable<string> ReadNonCommentLines(StreamReader r)
        {
            string? line;
            while ((line = r.ReadLine()) is not null)
            {
                if (line.StartsWith('#'))
                    continue;
                yield return line;
            }
        }
    }

    #endregion

    #region CIBERSORT helpers

    /// <summary>Result of CIBERSORT's <c>CoreAlg</c> for one standardised mixture vector.</summary>
    /// <param name="Weights">The clipped (≥ 0), not yet normalised weights q of the selected ν.</param>
    /// <param name="BestNu">Selected ν.</param>
    /// <param name="Correlation">cor(X·w, y) at the selected ν (0 when undefined).</param>
    /// <param name="Rmse">sqrt(mean((X·w − y)²)) at the selected ν.</param>
    private readonly record struct CoreAlgResult(double[] Weights, double BestNu, double Correlation, double Rmse);

    private static IReadOnlyList<double> ValidateNuValues(IReadOnlyList<double> nuValues)
    {
        ArgumentNullException.ThrowIfNull(nuValues);
        if (nuValues.Count == 0)
            throw new ArgumentException("At least one ν value is required.", nameof(nuValues));
        foreach (double nu in nuValues)
        {
            if (!(nu > 0.0 && nu <= 1.0))
                throw new ArgumentOutOfRangeException(nameof(nuValues), nu, "Every ν must lie in (0, 1].");
        }

        return nuValues;
    }

    /// <summary>Genes of the signature matrix accepted by <paramref name="keep"/>, sorted ordinally (R <c>order()</c> in the C locale).</summary>
    private static List<string> SortedSignatureGenes(
        IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>> signatureMatrix, Func<string, bool> keep)
    {
        var genes = new HashSet<string>(StringComparer.Ordinal);
        foreach (var cellGenes in signatureMatrix.Values)
        {
            foreach (string gene in cellGenes.Keys)
            {
                if (keep(gene))
                    genes.Add(gene);
            }
        }

        var sorted = genes.ToList();
        sorted.Sort(StringComparer.Ordinal);
        return sorted;
    }

    /// <summary>The common gene set of all mixture samples, sorted ordinally; throws if the samples differ or hold non-finite values.</summary>
    private static List<string> SortedMixtureGenes(IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>> mixtures)
    {
        List<string>? genes = null;
        foreach (var (name, sample) in mixtures)
        {
            if (sample is null)
                throw new ArgumentException($"Mixture sample '{name}' is null.", nameof(mixtures));
            foreach (double value in sample.Values)
            {
                if (!double.IsFinite(value))
                    throw new ArgumentException(
                        $"Mixture sample '{name}' contains a non-finite value (NaN or Infinity).", nameof(mixtures));
            }

            if (genes is null)
            {
                genes = sample.Keys.ToList();
                genes.Sort(StringComparer.Ordinal);
            }
            else if (sample.Count != genes.Count || genes.Any(g => !sample.ContainsKey(g)))
            {
                throw new ArgumentException(
                    $"Mixture sample '{name}' does not have the same genes as the first sample; CIBERSORT mixtures form one matrix.",
                    nameof(mixtures));
            }
        }

        return genes ?? new List<string>();
    }

    /// <summary>Signature matrix B (genes × cell types); a gene absent from a cell type's dictionary counts as 0.</summary>
    private static double[,] BuildSignatureMatrix(
        IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>> signatureMatrix,
        IReadOnlyList<string> cellTypes, IReadOnlyList<string> genes)
    {
        var b = new double[genes.Count, cellTypes.Count];
        for (int j = 0; j < cellTypes.Count; j++)
        {
            var cellGenes = signatureMatrix[cellTypes[j]];
            for (int i = 0; i < genes.Count; i++)
            {
                if (cellGenes.TryGetValue(genes[i], out double value))
                    b[i, j] = value;
            }
        }

        return b;
    }

    /// <summary>CIBERSORT's <c>X &lt;- (X - mean(X)) / sd(as.vector(X))</c> and <c>y &lt;- (y - mean(y)) / sd(y)</c> + <c>CoreAlg</c> for one raw mixture vector.</summary>
    private static CoreAlgResult CibersortCore(double[,] b, double[] m, IReadOnlyList<double> nuValues)
        => CoreAlgOnStandardized(StandardizeMatrix(b), Standardize(m), nuValues);

    /// <summary>
    /// CIBERSORT <c>CoreAlg(X, y)</c> for a standardised signature matrix and mixture vector: a linear ν-SVR per ν
    /// (<see cref="LibSvmNuSvr"/>), weights <c>q = coefs · SV</c> clipped at 0, <c>w = q / sum(q)</c>, the ν with the lowest
    /// RMSE of <c>X·w</c> against y (first one on a tie, R <c>which.min</c>).
    /// </summary>
    private static CoreAlgResult CoreAlgOnStandardized(double[,] x, double[] y, IReadOnlyList<double> nuValues)
    {
        int nGenes = x.GetLength(0);
        int nCols = x.GetLength(1);

        CoreAlgResult? best = null;
        bool bestDegenerate = true;
        foreach (double nu in nuValues)
        {
            double[] coefs = LibSvmNuSvr.Fit(x, y, nu, NuSvrCost).Coefficients;

            var q = new double[nCols];
            for (int i = 0; i < nGenes; i++)
            {
                double c = coefs[i];
                if (c == 0.0)
                    continue;
                for (int j = 0; j < nCols; j++)
                    q[j] += c * x[i, j];
            }

            for (int j = 0; j < nCols; j++)
            {
                if (q[j] < 0.0)
                    q[j] = 0.0;
            }

            double[] w = NormalizeToSumOne(q);
            var k = new double[nGenes];
            for (int i = 0; i < nGenes; i++)
            {
                double acc = 0.0;
                for (int j = 0; j < nCols; j++)
                    acc += x[i, j] * w[j];
                k[i] = acc;
            }

            // A ν whose weights are all ≤ 0 has no fractions (R: 0/0 = NaN RMSE, which which.min() skips): it can only be
            // selected when every ν is like that (the R script then stops with an error; the fractions here are 0).
            bool degenerate = !(q.Sum() > 0.0);
            double rmse = ComputeRmse(k, y);
            bool replace = best is null
                || (bestDegenerate && !degenerate)
                || (bestDegenerate == degenerate && !degenerate && rmse < best.Value.Rmse);
            if (replace)
            {
                best = new CoreAlgResult(q, nu, ComputePearsonCorrelation(k, y), rmse);
                bestDegenerate = degenerate;
            }
        }

        return best!.Value;
    }

    /// <summary>
    /// CIBERSORT's <c>doPerm</c>: the sorted correlations of <paramref name="permutations"/> random mixtures, each made of
    /// <c>nrow(X)</c> values drawn without replacement (R <c>sample</c>, stream of <c>set.seed(seed)</c>) from all values of the
    /// normalised, gene-intersected mixture matrix (column-major), standardised and run through <c>CoreAlg</c>.
    /// </summary>
    internal static double[] CibersortNullDistribution(
        double[,] standardizedSignature, double[,] mixtureValues, int permutations, int seed, IReadOnlyList<double> nuValues)
    {
        int nGenes = standardizedSignature.GetLength(0);
        int nSamples = mixtureValues.GetLength(1);
        var pool = new double[mixtureValues.Length];
        int k = 0;
        for (int s = 0; s < nSamples; s++)           // R: as.list(data.matrix(Y)) — column-major
            for (int g = 0; g < mixtureValues.GetLength(0); g++)
                pool[k++] = mixtureValues[g, s];

        var rng = new RDefaultRandom(seed);
        var distribution = new double[permutations];
        for (int p = 0; p < permutations; p++)
        {
            int[] pick = rng.SampleWithoutReplacement(pool.Length, nGenes);
            var yr = new double[nGenes];
            for (int g = 0; g < nGenes; g++)
                yr[g] = pool[pick[g]];
            distribution[p] = CoreAlgOnStandardized(standardizedSignature, Standardize(yr), nuValues).Correlation;
        }

        Array.Sort(distribution);
        return distribution;
    }

    /// <summary><c>q / sum(q)</c>; an all-zero q (R: 0/0 = NaN) yields all-zero fractions.</summary>
    private static double[] NormalizeToSumOne(double[] q)
    {
        double sum = 0.0;
        foreach (double v in q)
            sum += v;

        var w = new double[q.Length];
        if (sum > 0.0)
        {
            for (int j = 0; j < q.Length; j++)
                w[j] = q[j] / sum;
        }

        return w;
    }

    /// <summary>
    /// CIBERSORT's p-value: <c>1 - which.min(abs(nulldist - r)) / length(nulldist)</c> for a sorted null distribution
    /// (<c>which.min</c> = first minimum).
    /// </summary>
    private static double PermutationPValue(double[] sortedNull, double correlation)
    {
        int best = 0;
        double bestDistance = Math.Abs(sortedNull[0] - correlation);
        for (int i = 1; i < sortedNull.Length; i++)
        {
            double distance = Math.Abs(sortedNull[i] - correlation);
            if (distance < bestDistance)
            {
                bestDistance = distance;
                best = i;
            }
        }

        return 1.0 - (best + 1.0) / sortedNull.Length;
    }

    /// <summary>
    /// Quantile normalisation of the columns (samples) of a genes × samples matrix, exactly as
    /// <c>preprocessCore::normalize.quantiles</c> (qnorm.c): the target distribution is the mean of the sorted columns
    /// (long-double sum of each order statistic, divided by the number of columns); a value of average rank r takes <c>target[⌊r⌋−1]</c>, or
    /// <c>(target[⌊r⌋−1] + target[⌊r⌋]) / 2</c> when <c>r − ⌊r⌋ &gt; 0.4</c> (ties).
    /// Source: Bolstad et al. (2003), Bioinformatics 19:185-193; preprocessCore 1.67 <c>src/qnorm.c</c>.
    /// </summary>
    internal static double[,] QuantileNormalize(double[,] matrix)
    {
        int rows = matrix.GetLength(0);
        int cols = matrix.GetLength(1);
        var result = new double[rows, cols];
        if (rows == 0 || cols == 0)
            return result;

        // Target distribution: the mean of the sorted columns. preprocessCore (threaded build, the Linux default) sums each
        // order statistic over the columns in an 80-bit long double, rounds to double and divides by the number of columns.
        var sortedColumns = new double[cols][];
        var column = new double[rows];
        for (int j = 0; j < cols; j++)
        {
            for (int i = 0; i < rows; i++)
                column[i] = matrix[i, j];
            Array.Sort(column);
            sortedColumns[j] = (double[])column.Clone();
        }

        var target = new double[rows];
        var orderStatistic = new double[cols];
        for (int i = 0; i < rows; i++)
        {
            for (int j = 0; j < cols; j++)
                orderStatistic[j] = sortedColumns[j][i];
            target[i] = StatisticsHelper.ExtendedPrecisionSum(orderStatistic) / cols;
        }

        for (int j = 0; j < cols; j++)
        {
            for (int i = 0; i < rows; i++)
                column[i] = matrix[i, j];
            double[] ranks = StatisticsHelper.AverageRanks(column);
            for (int i = 0; i < rows; i++)
            {
                double rank = ranks[i];
                double floor = Math.Floor(rank);
                int lower = (int)floor - 1;
                result[i, j] = rank - floor > 0.4 ? 0.5 * (target[lower] + target[lower + 1]) : target[lower];
            }
        }

        return result;
    }

    /// <summary>
    /// Standardises a vector as R <c>(v - mean(v)) / sd(v)</c>: zero mean, unit <b>sample</b> standard deviation (n − 1;
    /// R <c>sd</c>). A vector without spread (constant, or fewer than two values) has no z-score (R: NaN); all zeros are returned.
    /// Source: CIBERSORT R script v1.04 (<c>y &lt;- (y - mean(y)) / sd(y)</c>).
    /// </summary>
    internal static double[] Standardize(double[] v)
    {
        int n = v.Length;
        var result = new double[n];
        if (n < 2 || AllEqual(v))
            return result;

        // R's mean() and sd() accumulate in 80-bit long double; the emulation makes z-scores — and with them the
        // solution path of the tolerance-limited SMO solver — bit-identical to R.
        double mean = StatisticsHelper.ExtendedPrecisionMean(v);
        double sd = Math.Sqrt(StatisticsHelper.ExtendedPrecisionVariance(v));
        if (!(sd > 0.0) || !double.IsFinite(sd))
            return result;

        for (int i = 0; i < n; i++)
            result[i] = (v[i] - mean) / sd;

        return result;
    }

    /// <summary>
    /// Standardises a whole matrix with ONE mean and ONE sample standard deviation, as the CIBERSORT script does for the
    /// signature matrix: <c>X &lt;- (X - mean(X)) / sd(as.vector(X))</c> (not per column). A matrix without spread yields zeros.
    /// </summary>
    internal static double[,] StandardizeMatrix(double[,] matrix)
    {
        int rows = matrix.GetLength(0);
        int cols = matrix.GetLength(1);
        var result = new double[rows, cols];
        var flat = new double[rows * cols];       // column-major, as R's as.vector
        int k = 0;
        for (int j = 0; j < cols; j++)
            for (int i = 0; i < rows; i++)
                flat[k++] = matrix[i, j];

        if (flat.Length < 2 || AllEqual(flat))
            return result;

        double mean = StatisticsHelper.ExtendedPrecisionMean(flat);
        double sd = Math.Sqrt(StatisticsHelper.ExtendedPrecisionVariance(flat));
        if (!(sd > 0.0) || !double.IsFinite(sd))
            return result;

        for (int i = 0; i < rows; i++)
            for (int j = 0; j < cols; j++)
                result[i, j] = (matrix[i, j] - mean) / sd;

        return result;
    }

    private static bool AllEqual(double[] v)
    {
        for (int i = 1; i < v.Length; i++)
        {
            if (v[i] != v[0])
                return false;
        }

        return true;
    }

    /// <summary>Removes the surrounding blanks and a pair of double quotes of a table field (R <c>read.table</c> with <c>quote = "\""</c>).</summary>
    private static string Unquote(string field)
    {
        string s = field.Trim();
        return s.Length >= 2 && s[0] == '"' && s[^1] == '"' ? s[1..^1].Trim() : s;
    }

    #endregion

    #region Private Helpers

    /// <summary>The genes of a profile in descending expression order with their (average) ranks.</summary>
    /// <param name="Genes">Gene symbols, highest expression first; ties by symbol (ordinal).</param>
    /// <param name="Weights">Per position: (average ascending rank)^τ — the ssGSEA hit weight before normalisation.</param>
    /// <param name="Index">Gene symbol → position in <paramref name="Genes"/>.</param>
    private readonly record struct ProfileRanking(string[] Genes, double[] Weights, Dictionary<string, int> Index);

    /// <summary>
    /// Ranks the (optionally restricted) genes of a profile as ESTIMATE does: average ranks for ties
    /// (<c>rank(ties.method = "average")</c>), descending order, ties in gene-symbol order. The factor 10000/N of
    /// ESTIMATE's <c>10000·rank/N</c> cancels in the normalised hit weights and is omitted. A NaN value is "not measured": the gene is not ranked.
    /// </summary>
    private static ProfileRanking RankProfile(IReadOnlyDictionary<string, double> profile, IReadOnlyCollection<string>? commonGenes)
    {
        HashSet<string>? allowed = commonGenes is null ? null : new HashSet<string>(commonGenes, StringComparer.Ordinal);
        var genes = new List<string>(profile.Count);
        var values = new List<double>(profile.Count);
        foreach (var (gene, value) in profile)
        {
            if (double.IsNaN(value))
                continue;       // not measured: a gene without a value takes no rank (ESTIMATE ranks the measured genes)
            if (allowed is not null && !allowed.Contains(gene))
                continue;
            genes.Add(gene);
            values.Add(value);
        }

        double[] ascendingRanks = StatisticsHelper.AverageRanks(values);
        string[] geneArray = genes.ToArray();
        double[] valueArray = values.ToArray();
        int[] order = Enumerable.Range(0, geneArray.Length).ToArray();
        Array.Sort(order, (a, b) =>
        {
            int byValue = valueArray[b].CompareTo(valueArray[a]); // descending
            return byValue != 0 ? byValue : string.CompareOrdinal(geneArray[a], geneArray[b]);
        });

        var sortedGenes = new string[order.Length];
        var weights = new double[order.Length];
        var index = new Dictionary<string, int>(order.Length, StringComparer.Ordinal);
        for (int pos = 0; pos < order.Length; pos++)
        {
            sortedGenes[pos] = geneArray[order[pos]];
            weights[pos] = Math.Pow(ascendingRanks[order[pos]], SsGseaTau);
            index[sortedGenes[pos]] = pos;
        }

        return new ProfileRanking(sortedGenes, weights, index);
    }

    /// <summary>
    /// The positions (in the ranking) of the signature genes present in the profile; a gene absent under its listed symbol is looked up
    /// under its current HGNC symbol (<see cref="SignatureGeneSymbolAliases"/>). Duplicates collapse (R <c>intersect</c>).
    /// </summary>
    private static HashSet<int> ResolveSignatureGenes(IReadOnlyList<string> signature, Dictionary<string, int> index)
    {
        var positions = new HashSet<int>();
        foreach (string gene in signature)
        {
            if (index.TryGetValue(gene, out int pos)
                || (SignatureGeneSymbolAliases.TryGetValue(gene, out string? current) && index.TryGetValue(current, out pos)))
            {
                positions.Add(pos);
            }
        }

        return positions;
    }

    /// <summary>
    /// ssGSEA enrichment score of a gene set (given as ranking positions): the sum over all positions of the running sum of
    /// hit weights (rank^τ normalised over the hits) minus miss penalties (1 / number of misses).
    /// <para>
    /// Source: Barbie et al. (2009), Nature 462:108-112; Hänzelmann et al. (2013), BMC Bioinformatics 14:7;
    /// Yoshihara et al. (2013) / ESTIMATE <c>estimateScore()</c> (ES = sum(RES)).
    /// </para>
    /// </summary>
    private static double ComputeSsGseaScore(ProfileRanking ranking, HashSet<int> hitPositions)
    {
        int n = ranking.Genes.Length;
        int nHits = hitPositions.Count;
        int nMiss = n - nHits;
        if (nHits == 0 || nMiss == 0)
            return 0.0;

        double totalHitWeight = 0.0;
        foreach (int pos in hitPositions)
            totalHitWeight += ranking.Weights[pos];
        if (!(totalHitWeight > 0.0))
            return 0.0;

        double runningSum = 0.0;
        double integral = 0.0;
        double missStep = 1.0 / nMiss;
        for (int pos = 0; pos < n; pos++)
        {
            runningSum += hitPositions.Contains(pos) ? ranking.Weights[pos] / totalHitWeight : -missStep;
            integral += runningSum;
        }

        return integral;
    }

    /// <summary>
    /// Computes tumor purity using the ESTIMATE formula.
    /// Source: Yoshihara et al. (2013), purity = cos(a + b × estimateScore), clamped to [0, 1].
    /// </summary>
    private static double ComputeTumorPurity(double estimateScore)
    {
        double purity = Math.Cos(EstimatePurityCoefficientA + EstimatePurityCoefficientB * estimateScore);
        return Math.Clamp(purity, 0.0, 1.0);
    }

    /// <summary>
    /// Non-negative least squares (NNLS) solver using the Lawson-Hanson active set method.
    /// Finds x that minimizes ||Ax - b||² subject to x ≥ 0.
    /// The entering variable is the one with the largest positive dual w = A^T(b - Ax); if the passive-set fit gives it a
    /// non-positive coefficient (it is numerically dependent on the passive columns) it is rejected (w = 0) and the next
    /// candidate is tried (Lawson &amp; Hanson step 6; scipy/optimize/src/nnls.c does the same).
    /// Source: Lawson &amp; Hanson (1995), Solving Least Squares Problems, SIAM, Chapter 23.
    /// </summary>
    internal static double[] SolveNnls(double[,] a, double[] b, int nRows, int nCols, int maxIterations)
    {
        double[] x = new double[nCols];
        double[] w = new double[nCols]; // gradient
        bool[] passiveSet = new bool[nCols]; // true = variable is in the passive (free) set

        // Compute initial gradient: w = A^T * (b - A*x)
        ComputeGradient(a, b, x, w, nRows, nCols);

        int iteration = 0;
        while (iteration < maxIterations)
        {
            // Find the maximum gradient among variables in the active (zero) set.
            int maxIdx = -1;
            double maxW = 0.0;
            for (int j = 0; j < nCols; j++)
            {
                if (!passiveSet[j] && w[j] > maxW)
                {
                    maxW = w[j];
                    maxIdx = j;
                }
            }

            // If no positive gradient in active set, solution is optimal.
            if (maxIdx == -1 || maxW <= 1e-15)
                break;

            // Move variable to passive set.
            passiveSet[maxIdx] = true;

            // Lawson & Hanson (1995) step 6 (also scipy/optimize/src/nnls.c): if the least-squares fit on the enlarged passive
            // set does not give the entering variable a positive coefficient (it is numerically dependent on the passive
            // columns), reject it — set w_q = 0 and choose the next candidate. Without this the same candidate is selected
            // again and again until the iteration limit and blocks every candidate with a smaller dual.
            double[]? z = SolvePassiveSetLeastSquares(a, b, passiveSet, nRows, nCols);
            if (z[maxIdx] <= 0.0)
            {
                passiveSet[maxIdx] = false;
                w[maxIdx] = 0.0;
                continue;
            }

            // Inner loop: solve least squares on passive set, fix infeasible variables.
            bool feasible = false;
            while (!feasible)
            {
                // Solve least squares for passive variables only (the first pass reuses the fit made above).
                z ??= SolvePassiveSetLeastSquares(a, b, passiveSet, nRows, nCols);

                // Check feasibility.
                feasible = true;
                for (int j = 0; j < nCols; j++)
                {
                    if (passiveSet[j] && z[j] <= 0)
                    {
                        feasible = false;
                        break;
                    }
                }

                if (feasible)
                {
                    Array.Copy(z, x, nCols);
                }
                else
                {
                    // Find alpha to stay feasible.
                    double alpha = double.MaxValue;
                    for (int j = 0; j < nCols; j++)
                    {
                        if (passiveSet[j] && z[j] <= 0)
                        {
                            double ratio = x[j] / (x[j] - z[j]);
                            if (ratio < alpha)
                                alpha = ratio;
                        }
                    }

                    // Update x.
                    for (int j = 0; j < nCols; j++)
                    {
                        x[j] += alpha * (z[j] - x[j]);
                        if (passiveSet[j] && Math.Abs(x[j]) < 1e-15)
                        {
                            x[j] = 0.0;
                            passiveSet[j] = false;
                        }
                    }
                }

                z = null;
                iteration++;
                if (iteration >= maxIterations)
                    break;
            }

            ComputeGradient(a, b, x, w, nRows, nCols);
        }

        // Ensure all values are non-negative (numerical cleanup).
        for (int j = 0; j < nCols; j++)
        {
            if (x[j] < 0)
                x[j] = 0.0;
        }

        return x;
    }

    /// <summary>
    /// Computes gradient w = A^T * (b - A*x).
    /// </summary>
    private static void ComputeGradient(double[,] a, double[] b, double[] x, double[] w, int nRows, int nCols)
    {
        // residual = b - A*x
        double[] residual = new double[nRows];
        for (int i = 0; i < nRows; i++)
        {
            residual[i] = b[i];
            for (int j = 0; j < nCols; j++)
            {
                residual[i] -= a[i, j] * x[j];
            }
        }

        // w = A^T * residual
        for (int j = 0; j < nCols; j++)
        {
            w[j] = 0.0;
            for (int i = 0; i < nRows; i++)
            {
                w[j] += a[i, j] * residual[i];
            }
        }
    }

    /// <summary>
    /// Solves least squares for variables in the passive set only.
    /// Uses normal equations (A_p^T * A_p) * z_p = A_p^T * b followed by guarded iterative refinement on the residual of the original system.
    /// </summary>
    private static double[] SolvePassiveSetLeastSquares(double[,] a, double[] b, bool[] passiveSet, int nRows, int nCols)
    {
        double[] z = new double[nCols];
        var passiveIndices = new List<int>();
        for (int j = 0; j < nCols; j++)
        {
            if (passiveSet[j])
                passiveIndices.Add(j);
        }

        int nPassive = passiveIndices.Count;
        if (nPassive == 0)
            return z;

        // Build A_p^T * A_p and A_p^T * b
        double[,] ata = new double[nPassive, nPassive];
        double[] atb = new double[nPassive];

        for (int pi = 0; pi < nPassive; pi++)
        {
            int ji = passiveIndices[pi];
            for (int pk = 0; pk < nPassive; pk++)
            {
                int jk = passiveIndices[pk];
                double val = 0;
                for (int i = 0; i < nRows; i++)
                    val += a[i, ji] * a[i, jk];
                ata[pi, pk] = val;
            }

            double bval = 0;
            for (int i = 0; i < nRows; i++)
                bval += a[i, ji] * b[i];
            atb[pi] = bval;
        }

        // Solve via Gaussian elimination with partial pivoting.
        double[] solution = SolveLinearSystem(ata, atb, nPassive);

        // The normal equations square the condition number of A_p, so for nearly collinear columns the solution carries an
        // error of the order cond(A_p)^2 · eps. Refine it with the residual of the ORIGINAL system, z += (A_p^T A_p)^-1 A_p^T (b - A_p z),
        // which converges while cond(A_p)^2 · eps < 1; a step is kept only if it lowers the residual norm, so refinement can
        // never make the fit worse (and a rank-deficient or non-finite system stays as solved above).
        double bestNorm = PassiveResidualNorm(a, b, passiveIndices, solution, nRows);
        for (int step = 0; step < PassiveSetRefinementSteps && bestNorm > 0.0; step++)
        {
            // A_p^T (b - A_p z) from the original data (not from the squared system).
            var correction = new double[nPassive];
            for (int i = 0; i < nRows; i++)
            {
                double ri = b[i];
                for (int pk = 0; pk < nPassive; pk++)
                    ri -= a[i, passiveIndices[pk]] * solution[pk];
                for (int pi = 0; pi < nPassive; pi++)
                    correction[pi] += a[i, passiveIndices[pi]] * ri;
            }

            double[] delta = SolveLinearSystem(ata, correction, nPassive);
            var refined = new double[nPassive];
            for (int pi = 0; pi < nPassive; pi++)
                refined[pi] = solution[pi] + delta[pi];

            double refinedNorm = PassiveResidualNorm(a, b, passiveIndices, refined, nRows);
            if (!(refinedNorm < bestNorm))
                break;

            solution = refined;
            bestNorm = refinedNorm;
        }

        for (int pi = 0; pi < nPassive; pi++)
        {
            z[passiveIndices[pi]] = solution[pi];
        }

        return z;
    }

    /// <summary>Maximum number of iterative-refinement steps of the passive-set least-squares solve.</summary>
    private const int PassiveSetRefinementSteps = 3;

    /// <summary>Euclidean norm of b − A_p·z_p over the passive columns.</summary>
    private static double PassiveResidualNorm(double[,] a, double[] b, List<int> passiveIndices, double[] z, int nRows)
    {
        double ss = 0.0;
        for (int i = 0; i < nRows; i++)
        {
            double ri = b[i];
            for (int pk = 0; pk < passiveIndices.Count; pk++)
                ri -= a[i, passiveIndices[pk]] * z[pk];
            ss += ri * ri;
        }

        return Math.Sqrt(ss);
    }

    /// <summary>
    /// Solves a linear system Ax = b using Gaussian elimination with partial pivoting.
    /// </summary>
    internal static double[] SolveLinearSystem(double[,] a, double[] b, int n)
    {
        // Create augmented matrix.
        double[,] aug = new double[n, n + 1];
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
                aug[i, j] = a[i, j];
            aug[i, n] = b[i];
        }

        // Forward elimination with partial pivoting.
        for (int k = 0; k < n; k++)
        {
            // Find pivot.
            int maxRow = k;
            double maxVal = Math.Abs(aug[k, k]);
            for (int i = k + 1; i < n; i++)
            {
                if (Math.Abs(aug[i, k]) > maxVal)
                {
                    maxVal = Math.Abs(aug[i, k]);
                    maxRow = i;
                }
            }

            // Swap rows.
            if (maxRow != k)
            {
                for (int j = k; j <= n; j++)
                {
                    (aug[k, j], aug[maxRow, j]) = (aug[maxRow, j], aug[k, j]);
                }
            }

            double pivot = aug[k, k];
            if (Math.Abs(pivot) < 1e-15)
                continue; // Singular or near-singular — skip.

            // Eliminate below.
            for (int i = k + 1; i < n; i++)
            {
                double factor = aug[i, k] / pivot;
                for (int j = k; j <= n; j++)
                {
                    aug[i, j] -= factor * aug[k, j];
                }
            }
        }

        // Back substitution.
        double[] x = new double[n];
        for (int i = n - 1; i >= 0; i--)
        {
            if (Math.Abs(aug[i, i]) < 1e-15)
            {
                x[i] = 0;
                continue;
            }
            double sum = aug[i, n];
            for (int j = i + 1; j < n; j++)
            {
                sum -= aug[i, j] * x[j];
            }
            x[i] = sum / aug[i, i];
        }

        return x;
    }

    /// <summary>
    /// Pearson correlation coefficient of two vectors — the canonical <see cref="StatisticsHelper.PearsonCorrelation"/>
    /// (two-pass, clamped to [−1, 1], as R <c>cor</c>), with the undefined cases (fewer than two values, or a vector without
    /// spread, for which R returns <c>NA</c>) mapped to 0 so that the contracted-finite result fields stay finite.
    /// </summary>
    internal static double ComputePearsonCorrelation(double[] x, double[] y)
    {
        double r = StatisticsHelper.PearsonCorrelation(x, y);
        return double.IsNaN(r) ? 0.0 : r;
    }

    /// <summary>
    /// Computes root mean square error between two vectors.
    /// </summary>
    internal static double ComputeRmse(double[] observed, double[] predicted)
    {
        int n = observed.Length;
        if (n == 0)
            return 0.0;

        double sumSqErr = 0;
        for (int i = 0; i < n; i++)
        {
            double diff = observed[i] - predicted[i];
            sumSqErr += diff * diff;
        }

        return Math.Sqrt(sumSqErr / n);
    }

    #endregion
}
