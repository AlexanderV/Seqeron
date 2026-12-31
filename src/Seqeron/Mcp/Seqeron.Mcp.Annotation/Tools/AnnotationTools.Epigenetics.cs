using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Mcp.Annotation.Tools;

/// <summary>Result of phenotypic_age.</summary>
public record PhenotypicAgeResult(double PhenotypicAge, double MortalityScore);

/// <summary>Result of horvath_anti_transform.</summary>
public record HorvathAntiTransformResult(double Age);

/// <summary>Result of hybrid_impute_clock_matrix: one complete CpG → β map per sample, in input order.</summary>
public record HybridImputeClockMatrixResult(IReadOnlyList<IReadOnlyDictionary<string, double>> Samples);

/// <summary>A fitted three-state beta mixture.</summary>
public record BetaMixtureDto(IReadOnlyList<double> A, IReadOnlyList<double> B, IReadOnlyList<double> Weights);

/// <summary>Result of bmiq_calibrate.</summary>
public record BmiqCalibrateResult(IReadOnlyList<double> Beta, BetaMixtureDto GoldStandardFit, BetaMixtureDto SampleFit);

/// <summary>Result of predict_roadmap_chromatin_state; <paramref name="State"/> is the 1-based ChromHMM state number.</summary>
public record RoadmapChromatinStateResult(
    int State, string Mnemonic, double Posterior, string? CollapsedState,
    IReadOnlyList<string> Marks, IReadOnlyList<double> Posteriors);

/// <summary>A segment of consecutive bins in one state (1-based state number).</summary>
public record ChromatinStateSegmentDto(string Chromosome, int Start, int End, int State, string StateName);

/// <summary>Result of segment_chromatin_states.</summary>
public record SegmentChromatinStatesResult(
    IReadOnlyList<string> Marks, IReadOnlyList<ChromatinStateSegmentDto> Segments, double[][]? Posteriors);

/// <summary>Result of binarize_read_counts (0 = absent, 1 = present, 2 = missing).</summary>
public record BinarizeReadCountsResult(IReadOnlyList<int> Calls);

/// <summary>Allele-resolved read counts of one gene or region.</summary>
public record AlleleCountGeneDto(
    string GeneId, int Start, int End,
    long MaternalMethylated, long MaternalUnmethylated, long PaternalMethylated, long PaternalUnmethylated);

/// <summary>An imprinted gene called from allele counts.</summary>
public record AlleleImprintedGeneDto(
    string GeneId, int Start, int End, double ImprintingScore, string ParentalOrigin, bool HasDMR, double PValue, double QValue);

/// <summary>Result of predict_imprinted_genes_from_allele_counts.</summary>
public record PredictImprintedGenesFromAlleleCountsResult(IReadOnlyList<AlleleImprintedGeneDto> Imprinted);

/// <summary>A differentially methylated region passed to / returned by annotate_dmrs.</summary>
public record AnnotatableDmrDto(
    int Start, int End, double MeanDifference, double PValue, int CpGCount, string Annotation, double? QValue = null);

/// <summary>Result of annotate_dmrs.</summary>
public record AnnotateDmrsResult(IReadOnlyList<AnnotatableDmrDto> Regions);

/// <summary>Result of fisher_exact_test.</summary>
public record FisherExactTestResult(double TableProbability, double TwoSidedPValue);

/// <summary>Result of get_methylation_context (context null = not a classifiable cytosine).</summary>
public record MethylationContextResult(string? Context);

/// <summary>A pair of strand sites held back by the discordance cut-off.</summary>
public record DiscordantPairDto(MethylationSiteDto Top, MethylationSiteDto Bottom);

/// <summary>Result of merge_methylation_strands.</summary>
public record MergeMethylationStrandsResult(
    IReadOnlyList<MethylationSiteDto> Sites, IReadOnlyList<DiscordantPairDto> DiscordantPairs);

/// <summary>Result of filter_methylation_by_coverage.</summary>
public record FilterMethylationByCoverageResult(IReadOnlyList<MethylationSiteDto> Sites);

/// <summary>Result of normalize_methylation_coverage: one site list per input sample, in input order.</summary>
public record NormalizeMethylationCoverageResult(IReadOnlyList<IReadOnlyList<MethylationSiteDto>> Samples);

/// <summary>
/// MCP tools for the epigenetic clocks, the ChromHMM model layer and the remaining public
/// <see cref="EpigeneticsAnalyzer"/> methods; every tool delegates to the library.
/// </summary>
public partial class AnnotationTools
{
    /// <summary>Clinical Phenotypic Age (Levine 2018).</summary>
    [McpServerTool(Name = "phenotypic_age", Title = "Epigenetics — Clinical Phenotypic Age", ReadOnly = true)]
    [Description("Clinical (blood-chemistry) Phenotypic Age of Levine et al. 2018 and its 10-year all-cause mortality score (Gompertz model) from nine biomarkers and chronological age. This is the target of the DNAm PhenoAge methylation clock, not the clock itself.")]
    public static PhenotypicAgeResult PhenotypicAge(
        [Description("Chronological age, years")] double ageYears,
        [Description("Serum albumin, g/L")] double albuminGPerL,
        [Description("Serum creatinine, umol/L")] double creatinineUmolPerL,
        [Description("Serum glucose, mmol/L")] double glucoseMmolPerL,
        [Description("C-reactive protein, mg/dL (> 0)")] double cReactiveProteinMgPerDl,
        [Description("Lymphocyte percentage, %")] double lymphocytePercent,
        [Description("Mean cell volume, fL")] double meanCellVolumeFl,
        [Description("Red cell distribution width, %")] double redCellDistributionWidthPercent,
        [Description("Alkaline phosphatase, U/L")] double alkalinePhosphataseUPerL,
        [Description("White blood cell count, 1000 cells/uL")] double whiteBloodCellCount1000PerUl)
    {
        var biomarkers = new EpigeneticsAnalyzer.PhenotypicAgeBiomarkers(
            ageYears, albuminGPerL, creatinineUmolPerL, glucoseMmolPerL, cReactiveProteinMgPerDl, lymphocytePercent,
            meanCellVolumeFl, redCellDistributionWidthPercent, alkalinePhosphataseUPerL, whiteBloodCellCount1000PerUl);
        return new PhenotypicAgeResult(
            EpigeneticsAnalyzer.CalculatePhenotypicAge(biomarkers),
            EpigeneticsAnalyzer.CalculatePhenotypicMortalityScore(biomarkers));
    }

    /// <summary>Horvath inverse age calibration.</summary>
    [McpServerTool(Name = "horvath_anti_transform", Title = "Epigenetics — Horvath Inverse Age Transform", ReadOnly = true)]
    [Description("Horvath 2013 inverse calibration anti.trafo (adult.age = 20): maps a clock's linear predictor to years, (1+20)·exp(x) − 1 for x < 0, else (1+20)·x + 20.")]
    public static HorvathAntiTransformResult HorvathAntiTransform(
        [Description("Linear predictor (transformed age)")] double transformedAge)
    {
        if (!double.IsFinite(transformedAge))
            throw new ArgumentException("transformedAge must be finite.", nameof(transformedAge));
        return new HorvathAntiTransformResult(EpigeneticsAnalyzer.HorvathAntiTransform(transformedAge));
    }

    /// <summary>biolearn hybrid_impute for a sample matrix.</summary>
    [McpServerTool(Name = "hybrid_impute_clock_matrix", Title = "Epigenetics — Hybrid Impute Clock Matrix", ReadOnly = true)]
    [Description("Cohort imputation of clock CpGs as biolearn's hybrid_impute: a CpG measured (present, not NaN) in at least threshold of the samples takes the cohort mean where missing; every other clock CpG takes the reference mean in all samples (default: Sesame 450K medians; referenceSet 'sesame_epic' = Sesame EPIC medians). Returns one complete map per sample over the clock's CpGs; feed it to epigenetic_age.")]
    public static HybridImputeClockMatrixResult HybridImputeClockMatrix(
        [Description("One CpG ID → β map per sample")] IReadOnlyList<Dictionary<string, double>> samples,
        [Description("Clock whose CpGs are completed: 'horvath2013', 'skin_blood', 'phenoage' or 'custom' (requiredCpGs)")] string model = "horvath2013",
        [Description("CpG IDs to complete (model 'custom' only)")] string[]? requiredCpGs = null,
        [Description("Reference mean β per CpG (overrides referenceSet)")] Dictionary<string, double>? referenceMeans = null,
        [Description("Minimum observed fraction (0, 1] to use the cohort mean (biolearn default 0.8)")] double threshold = 0.8,
        [Description("Built-in reference when referenceMeans is absent: 'sesame450k' (default, as biolearn) or 'sesame_epic' (Sesame EPIC blood medians)")] string referenceSet = "sesame450k")
    {
        ArgumentNullException.ThrowIfNull(samples);
        if (samples.Any(s => s is null))
            throw new ArgumentException("A sample map is null.", nameof(samples));
        var clock = ParseDmrChoice(model, nameof(model),
            ("horvath2013", ClockModel.Horvath2013), ("skin_blood", ClockModel.SkinBlood),
            ("phenoage", ClockModel.PhenoAge), ("custom", ClockModel.Custom));
        if (clock == ClockModel.Custom != (requiredCpGs is { Length: > 0 }))
            throw new ArgumentException("requiredCpGs is required for model 'custom' and only allowed there.", nameof(requiredCpGs));
        IEnumerable<string> required = clock switch
        {
            ClockModel.Horvath2013 => EpigeneticsAnalyzer.HorvathMultiTissueCoefficients.Keys,
            ClockModel.SkinBlood => EpigeneticsAnalyzer.HorvathSkinBloodCoefficients.Keys,
            ClockModel.PhenoAge => EpigeneticsAnalyzer.PhenoAgeCoefficients.Keys,
            _ => requiredCpGs!
        };
        return new HybridImputeClockMatrixResult(EpigeneticsAnalyzer.HybridImputeClockMatrix(
            samples,
            referenceMeans ?? ParseDmrChoice(referenceSet, nameof(referenceSet),
                ("sesame450k", EpigeneticsAnalyzer.GetClockReferenceMedians(EpigeneticsAnalyzer.ClockReferencePlatform.Hm450)),
                ("sesame_epic", EpigeneticsAnalyzer.GetClockReferenceMedians(EpigeneticsAnalyzer.ClockReferencePlatform.Epic))),
            required, threshold));
    }

    /// <summary>Horvath BMIQcalibration against a caller gold standard.</summary>
    [McpServerTool(Name = "bmiq_calibrate", Title = "Epigenetics — BMIQ Calibration", ReadOnly = true)]
    [Description("Beta-mixture quantile calibration of one methylation profile to a gold-standard profile of the same probes (Horvath's BMIQcalibration, NORMALIZATION.R, default arguments). Returns the calibrated β-values and the two fitted three-state beta mixtures. For Horvath's 21368-probe gold standard use epigenetic_age with normalizeBmiq.")]
    public static BmiqCalibrateResult BmiqCalibrate(
        [Description("β-values of the sample, one per probe, finite")] double[] sampleBeta,
        [Description("Gold-standard β-values of the same probes in the same order, in [0, 1]")] double[] goldStandardBeta)
    {
        var result = EpigeneticsAnalyzer.BmiqCalibrate(sampleBeta, goldStandardBeta);
        static BetaMixtureDto Map(EpigeneticsAnalyzer.BetaMixtureFit f) => new(f.A, f.B, f.Weights);
        return new BmiqCalibrateResult(result.Beta, Map(result.GoldStandardFit), Map(result.SampleFit));
    }

    /// <summary>Bioconductor impute.knn.</summary>
    [McpServerTool(Name = "impute_knn", Title = "Epigenetics — k-Nearest-Neighbour Imputation", ReadOnly = true)]
    [Description("k-nearest-neighbour imputation of a rows × columns matrix as Bioconductor impute::impute.knn (impute 1.76.0; Troyanskaya 2001): a missing entry takes the mean of that column over the k nearest rows (mean squared difference over the columns both rows observe). Rows with more than rowMax of the columns missing are mean-imputed; more than maxP rows are split by two-means clustering on R's RNG. In Horvath's pipeline rows are CpGs and columns samples. Missing = null.")]
    public static ImputeKnnResult ImputeKnn(
        [Description("Rows × columns matrix (CpGs × samples); null = missing")] double?[][] matrix,
        [Description("Number of neighbours (impute.knn default 10)")] int k = 10,
        [Description("Largest tolerated fraction of missing entries per row, [0, 1] (default 0.5)")] double rowMax = 0.5,
        [Description("Largest tolerated fraction of missing entries per column, [0, 1] (default 0.8)")] double colMax = 0.8,
        [Description("Largest block of rows imputed at once (default 1500)")] int maxP = 1500,
        [Description("Seed of R's generator for the clustering branch (default 362436069)")] int rngSeed = EpigeneticsAnalyzer.ImputeKnnDefaultSeed)
    {
        ArgumentNullException.ThrowIfNull(matrix);
        if (matrix.Length == 0 || matrix.Any(r => r is null) || matrix.Any(r => r.Length != matrix[0].Length))
            throw new ArgumentException("matrix must be a non-empty rectangular array of rows.", nameof(matrix));
        var data = new double[matrix.Length, matrix[0].Length];
        for (int i = 0; i < matrix.Length; i++)
            for (int j = 0; j < matrix[i].Length; j++)
            {
                double v = matrix[i][j] ?? double.NaN;
                if (double.IsInfinity(v)) throw new ArgumentException("matrix values must be finite or null.", nameof(matrix));
                data[i, j] = v;
            }

        var imputed = EpigeneticsAnalyzer.ImputeKnn(data, k, rowMax, colMax, maxP, rngSeed);
        var rows = new double?[matrix.Length][];
        for (int i = 0; i < rows.Length; i++)
        {
            rows[i] = new double?[matrix[0].Length];
            for (int j = 0; j < rows[i].Length; j++)
                rows[i][j] = double.IsNaN(imputed[i, j]) ? null : imputed[i, j];
        }

        return new ImputeKnnResult(rows);
    }

    /// <summary>Horvath calculator for a cohort.</summary>
    [McpServerTool(Name = "epigenetic_age_cohort", Title = "Epigenetics — Epigenetic Age of a Cohort", ReadOnly = true)]
    [Description("Horvath (2013) DNAm age of several samples as the multi-sample path of StepwiseAnalysis.R: missing β are imputed by cohort impute.knn (CpGs × samples, k = 10) when there is more than one sample and fewer than 3000 missing per sample, otherwise by the gold standard (single sample) or left missing (3000 or more; then no BMIQ); optional BMIQ calibration of every sample to the 21,368-probe gold standard; 353-CpG clock + anti.trafo. Probes of the gold standard that no row supplies take their gold-standard value. Missing = null; an age is null when a clock CpG stays missing.")]
    public static EpigeneticAgeCohortToolResult EpigeneticAgeCohort(
        [Description("Illumina CpG identifier of every row (the row order matters for ties and for the clustering branch of impute.knn)")] string[] probes,
        [Description("β-values, one row per probe, one column per sample; null = missing")] double?[][] beta,
        [Description("BMIQ-calibrate every sample to the gold standard (script default TRUE)")] bool normalizeBmiq = true)
    {
        ArgumentNullException.ThrowIfNull(probes);
        ArgumentNullException.ThrowIfNull(beta);
        if (beta.Length != probes.Length || beta.Length == 0 || beta.Any(r => r is null) || beta.Any(r => r.Length != beta[0].Length))
            throw new ArgumentException("beta must be a rectangular array with one row per probe.", nameof(beta));
        var data = new double[beta.Length, beta[0].Length];
        for (int i = 0; i < beta.Length; i++)
            for (int j = 0; j < beta[i].Length; j++)
                data[i, j] = beta[i][j] ?? double.NaN;

        var result = EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort(probes, data, normalizeBmiq);
        return new EpigeneticAgeCohortToolResult(
            result.Ages.Select(a => double.IsNaN(a) ? (double?)null : a).ToList(),
            result.MissingPerSample, result.KnnImputed, result.Normalized);
    }

    /// <summary>Single-locus decoding with a ChromHMM model.</summary>
    [McpServerTool(Name = "predict_roadmap_chromatin_state", Title = "Epigenetics — Roadmap Chromatin State", ReadOnly = true)]
    [Description("Decode one locus without genomic context with a ChromHMM model: P(state | marks) ∝ prior · Π P(mark | state). Models: the embedded Roadmap 'Roadmap18' (default; mark order H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3) or 'Roadmap15' (H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3), or any ChromHMM model file text. Returns the maximum-posterior state (1-based), its Roadmap mnemonic, posterior, the nine-class summary (Roadmap models only) and all posteriors.")]
    public static RoadmapChromatinStateResult PredictRoadmapChromatinState(
        [Description("One value per mark in the model's mark order (see marks in the result): 0 = absent, 1 = present, 2 = missing")] int[] observation,
        [Description("'Roadmap18' (default) or 'Roadmap15'; ignored with modelText")] string model = "Roadmap18",
        [Description("ChromHMM model file text to use instead of the embedded models")] string? modelText = null,
        [Description("State prior: 'Stationary' (default), 'Initial' or 'Uniform'")] string prior = "Stationary")
    {
        ArgumentNullException.ThrowIfNull(observation);
        var (hmm, collapse) = SelectChromHmm(model, modelText);
        var statePrior = ParseDmrChoice(prior, nameof(prior),
            ("Stationary", EpigeneticsAnalyzer.ChromHmmPrior.Stationary),
            ("Initial", EpigeneticsAnalyzer.ChromHmmPrior.Initial),
            ("Uniform", EpigeneticsAnalyzer.ChromHmmPrior.Uniform));
        var (state, posterior) = hmm.DecodeLocus(observation, statePrior);
        string name = hmm.StateNames[state];
        return new RoadmapChromatinStateResult(
            state + 1, name, posterior, collapse?.Invoke(name).ToString(), hmm.MarkNames,
            hmm.LocusPosterior(observation, statePrior));
    }

    /// <summary>ChromHMM MakeSegmentation.</summary>
    [McpServerTool(Name = "segment_chromatin_states", Title = "Epigenetics — Segment Chromatin States", ReadOnly = true)]
    [Description("Segment one chromosome into chromatin states as ChromHMM MakeSegmentation: forward-backward over the binarized bins, each bin takes its maximum-posterior state, equal neighbours are merged. Models: embedded 'Roadmap18' (default; mark order H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3) / 'Roadmap15' (the same without H3K27ac) or ChromHMM model file text. Segments use 1-based state numbers and can be fed to the chromatin_* tools. many / scaleBeta are the jar's -many and -scalebeta numerical switches (default: neither, as the jar).")]
    public static SegmentChromatinStatesResult SegmentChromatinStates(
        [Description("Binarized bins in genomic order, one 0/1/2 value per mark in the model's mark order (see marks in the result)")] int[][] bins,
        [Description("'Roadmap18' (default) or 'Roadmap15'; ignored with modelText")] string model = "Roadmap18",
        [Description("ChromHMM model file text to use instead of the embedded models")] string? modelText = null,
        [Description("Bin size in bp (ChromHMM default 200)")] int binSize = 200,
        [Description("Chromosome name written on the segments")] string chromosome = "chr1",
        [Description("Also return the posterior probability of every state for every bin")] bool includePosteriors = false,
        [Description("-many: numerically stable emission procedure (several hundred marks)")] bool many = false,
        [Description("-scalebeta: rescale the backward variables by their sum, floor alpha/beta at 1e-300")] bool scaleBeta = false)
    {
        ArgumentNullException.ThrowIfNull(bins);
        var (hmm, _) = SelectChromHmm(model, modelText);
        var rows = bins.Select(b => (IReadOnlyList<int>)b).ToList();
        var segments = EpigeneticsAnalyzer.SegmentChromatinStates(hmm, rows, binSize, many, scaleBeta)
            .Select(s => new ChromatinStateSegmentDto(chromosome, s.Start, s.End, s.StateIndex + 1, s.StateName))
            .ToList();
        return new SegmentChromatinStatesResult(hmm.MarkNames, segments, includePosteriors ? hmm.Posterior(rows, many, scaleBeta) : null);
    }

    /// <summary>ChromHMM BinarizeSignal.</summary>
    [McpServerTool(Name = "binarize_read_counts", Title = "Epigenetics — Binarize Read Counts", ReadOnly = true)]
    [Description("Binarize per-bin read counts of one mark with ChromHMM's Poisson background (BinarizeSignal/BinarizeBed): present when the count reaches the largest t with P(X >= t) >= poissonThreshold, X ~ Poisson(mean count, or the control-scaled mean). Output 0/1, 2 for missing bins (count -1).")]
    public static BinarizeReadCountsResult BinarizeReadCounts(
        [Description("Read count per bin; -1 = missing")] int[] counts,
        [Description("Control read counts per bin (same length)")] int[]? control = null,
        [Description("Poisson tail probability (-p, default 0.0001)")] double poissonThreshold = 0.0001,
        [Description("Require a tail probability strictly below the threshold (-strictthresh)")] bool strictThreshold = false,
        [Description("Pseudocount added to every control bin (-u)")] int pseudocountControl = 1,
        [Description("Half-width of the control smoothing window in bins (-w)")] int flankWidthControl = 5,
        [Description("Also require count >= fold x lambda (-f; 0 = off)")] double foldThreshold = 0,
        [Description("Also require count >= this value (-g; 0 = off)")] double signalThreshold = 0)
    {
        return new BinarizeReadCountsResult(EpigeneticsAnalyzer.BinarizeReadCounts(
            counts, control, poissonThreshold, strictThreshold, pseudocountControl, flankWidthControl,
            foldThreshold, signalThreshold));
    }

    /// <summary>Allele-count imprinting test.</summary>
    [McpServerTool(Name = "predict_imprinted_genes_from_allele_counts", Title = "Epigenetics — Imprinted Genes From Allele Counts", ReadOnly = true)]
    [Description("Test allele-specific methylation from read counts: two-sided Fisher exact test per gene, Benjamini-Hochberg over all genes; report genes with q < maxQValue and |maternal - paternal fraction| > minDifference (defaults 0.001 and 0.20, Akbari et al. 2022). imprintingScore is |Δ|; parentalOrigin the more methylated allele.")]
    public static PredictImprintedGenesFromAlleleCountsResult PredictImprintedGenesFromAlleleCounts(
        [Description("Per-gene methylated / unmethylated read counts of the maternal and paternal alleles")] IReadOnlyList<AlleleCountGeneDto> genes,
        [Description("q-value cutoff in (0, 1], strict")] double maxQValue = 0.001,
        [Description("Minimum |Δ| in [0, 1], strict")] double minDifference = 0.20)
    {
        ArgumentNullException.ThrowIfNull(genes);
        var hits = EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts(
                genes.Select(g => (g.GeneId, g.Start, g.End, g.MaternalMethylated, g.MaternalUnmethylated,
                    g.PaternalMethylated, g.PaternalUnmethylated)), maxQValue, minDifference)
            .Select(g => new AlleleImprintedGeneDto(
                g.GeneId, g.Start, g.End, g.ImprintingScore, g.ParentalOrigin, g.HasDMR, g.PValue!.Value, g.QValue!.Value))
            .ToList();
        return new PredictImprintedGenesFromAlleleCountsResult(hits);
    }

    /// <summary>Label DMRs with overlapping features.</summary>
    [McpServerTool(Name = "annotate_dmrs", Title = "Epigenetics — Annotate DMRs", ReadOnly = true)]
    [Description("Replace the annotation of every DMR (e.g. from find_dmrs) that overlaps a feature with the id of the first overlapping feature; features are half-open [start, end), DMRs inclusive [start, end]. Other regions are returned unchanged.")]
    public static AnnotateDmrsResult AnnotateDmrs(
        [Description("Differentially methylated regions")] IReadOnlyList<AnnotatableDmrDto> regions,
        [Description("Feature intervals (id, start, end; half-open)")] IReadOnlyList<GeneIntervalInputDto> genes)
    {
        ArgumentNullException.ThrowIfNull(regions);
        ArgumentNullException.ThrowIfNull(genes);
        var dmrs = regions.Select(r => new EpigeneticsAnalyzer.DifferentiallyMethylatedRegion(
            r.Start, r.End, r.MeanDifference, r.PValue, r.CpGCount, r.Annotation, r.QValue ?? double.NaN));
        var annotated = EpigeneticsAnalyzer
            .AnnotateDMRs(dmrs, genes.Select(g => new EpigeneticsAnalyzer.GeneAnnotation(g.Id, g.Start, g.End)))
            .Select(r => new AnnotatableDmrDto(r.Start, r.End, r.MeanDifference, r.PValue, r.CpGCount, r.Annotation,
                double.IsNaN(r.QValue) ? null : r.QValue))
            .ToList();
        return new AnnotateDmrsResult(annotated);
    }

    /// <summary>Fisher exact test of a 2x2 table.</summary>
    [McpServerTool(Name = "fisher_exact_test", Title = "Epigenetics — Fisher Exact Test (2x2)", ReadOnly = true)]
    [Description("Fisher's exact test of a 2x2 count table [[a, b], [c, d]] (e.g. methylated/unmethylated reads of two samples): the hypergeometric probability of the observed table and the two-sided p-value (as R fisher.test).")]
    public static FisherExactTestResult FisherExactTest(
        [Description("Row 1, column 1 count")] long a,
        [Description("Row 1, column 2 count")] long b,
        [Description("Row 2, column 1 count")] long c,
        [Description("Row 2, column 2 count")] long d)
    {
        return new FisherExactTestResult(
            EpigeneticsAnalyzer.FisherExactProbability(a, b, c, d),
            StatisticsHelper.FisherExactTwoSidedPValue(a, b, c, d));
    }

    /// <summary>Methylation context of one cytosine.</summary>
    [McpServerTool(Name = "get_methylation_context", Title = "Epigenetics — Methylation Context", ReadOnly = true)]
    [Description("Methylation context (CpG, CHG or CHH; Bismark rules) of the cytosine at a 0-based position, on the supplied strand or (reverseStrand) on the opposite strand, where index is the position of the G. null when it is not a cytosine or the context is incomplete or contains non-ACGT letters.")]
    public static MethylationContextResult GetMethylationContext(
        [Description("Forward-strand DNA sequence")] string sequence,
        [Description("0-based position on the forward strand")] int index,
        [Description("Classify the cytosine of the complementary strand")] bool reverseStrand = false)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(sequence));
        if (index < 0 || index >= sequence.Length)
            throw new ArgumentOutOfRangeException(nameof(index), index, "index must lie inside the sequence.");
        return new MethylationContextResult(
            EpigeneticsAnalyzer.GetMethylationContext(sequence, index, reverseStrand)?.ToString());
    }

    /// <summary>Merge the two strands of symmetric sites.</summary>
    [McpServerTool(Name = "merge_methylation_strands", Title = "Epigenetics — Merge Methylation Strands", ReadOnly = true)]
    [Description("Pool the read counts of the two strands of every CpG (optionally CHG) site into one unit at the top-strand C (Schultz 2012; Bismark coverage2cytosine --merge_CpG; methylKit destrand). With maxStrandDiscordance, discordant pairs are not merged but returned separately.")]
    public static MergeMethylationStrandsResult MergeMethylationStrands(
        [Description("Measured sites with reverseStrand set per strand")] IReadOnlyList<MethylationSiteDto> sites,
        [Description("Also pair CHG sites")] bool mergeChg = false,
        [Description("Do not merge a pair whose strand levels differ by more than this fraction (Bismark --discordance / 100)")] double? maxStrandDiscordance = null)
    {
        ArgumentNullException.ThrowIfNull(sites);
        var merged = EpigeneticsAnalyzer.MergeStrands(sites.Select(FromDto), mergeChg, maxStrandDiscordance, out var discordant);
        return new MergeMethylationStrandsResult(
            merged.Select(ToDto).ToList(),
            discordant.Select(p => new DiscordantPairDto(ToDto(p.Top), ToDto(p.Bottom))).ToList());
    }

    /// <summary>methylKit filterByCoverage for one sample.</summary>
    [McpServerTool(Name = "filter_methylation_by_coverage", Title = "Epigenetics — Filter Methylation Sites by Coverage", ReadOnly = true)]
    [Description("methylKit filterByCoverage (Akalin 2012) for one sample: keeps sites with coverage >= loCount and < hiCount; loPerc / hiPerc (0..100, R quantile type 7 of the sample's coverage) override the count cut-offs. Use hiPerc (e.g. 99.9) to remove PCR-duplicate artefacts and loCount (e.g. 10) for better statistics. Sites of coverage 0 are dropped when any cut-off is given.")]
    public static FilterMethylationByCoverageResult FilterMethylationByCoverage(
        [Description("The sample's methylation sites")] IReadOnlyList<MethylationSiteDto> sites,
        [Description("Lower coverage cut-off, inclusive (lo.count)")] double? loCount = null,
        [Description("Lower coverage percentile 0..100 (lo.perc; overrides loCount)")] double? loPerc = null,
        [Description("Upper coverage cut-off, exclusive (hi.count)")] double? hiCount = null,
        [Description("Upper coverage percentile 0..100 (hi.perc; overrides hiCount)")] double? hiPerc = null)
    {
        ArgumentNullException.ThrowIfNull(sites);
        return new FilterMethylationByCoverageResult(
            EpigeneticsAnalyzer.FilterByCoverage(sites.Select(FromDto), loCount, loPerc, hiCount, hiPerc).Select(ToDto).ToList());
    }

    /// <summary>methylKit normalizeCoverage across samples.</summary>
    [McpServerTool(Name = "normalize_methylation_coverage", Title = "Epigenetics — Normalize Methylation Coverage", ReadOnly = true)]
    [Description("methylKit normalizeCoverage: scales every sample's coverage by max(x)/x, x = the sample's median (default) or mean coverage, rounding with R's round-half-to-even; methylated and unmethylated counts are rescaled and rounded separately, and a returned site carries coverage = methylated' + unmethylated'.")]
    public static NormalizeMethylationCoverageResult NormalizeMethylationCoverage(
        [Description("One site list per sample")] IReadOnlyList<IReadOnlyList<MethylationSiteDto>> samples,
        [Description("'median' (default) or 'mean'")] string method = "median")
    {
        ArgumentNullException.ThrowIfNull(samples);
        var kind = ParseDmrChoice(method, nameof(method),
            ("median", EpigeneticsAnalyzer.CoverageNormalization.Median),
            ("mean", EpigeneticsAnalyzer.CoverageNormalization.Mean));
        if (samples.Any(static s => s is null))
            throw new ArgumentException("A sample is null.", nameof(samples));
        var normalized = EpigeneticsAnalyzer.NormalizeCoverage(samples.Select(s => s.Select(FromDto)).ToList(), kind);
        return new NormalizeMethylationCoverageResult(normalized.Select(s => (IReadOnlyList<MethylationSiteDto>)s.Select(ToDto).ToList()).ToList());
    }

    private static (EpigeneticsAnalyzer.ChromHmmModel Model, Func<string, EpigeneticsAnalyzer.ChromatinState>? Collapse)
        SelectChromHmm(string model, string? modelText)
    {
        if (modelText is not null)
            return (ParseChromHmm(modelText), null);
        return ParseDmrChoice<(EpigeneticsAnalyzer.ChromHmmModel, Func<string, EpigeneticsAnalyzer.ChromatinState>?)>(
            model, nameof(model),
            ("Roadmap18", (EpigeneticsAnalyzer.ChromHmmModel.Roadmap18CoreK27ac, EpigeneticsAnalyzer.CollapseRoadmap18Mnemonic)),
            ("Roadmap15", (EpigeneticsAnalyzer.ChromHmmModel.Roadmap15CoreMarks, EpigeneticsAnalyzer.CollapseRoadmap15Mnemonic)));
    }

    /// <summary>M-bias table of bisulfite reads (Bismark methylation extractor).</summary>
    [McpServerTool(Name = "bisulfite_mbias", Title = "Epigenetics — Bisulfite M-bias", ReadOnly = true)]
    [Description("M-bias table of aligned bisulfite reads (Bismark methylation extractor M-bias.txt; Hansen 2012): methylated and unmethylated call counts per read number, context (CpG/CHG/CHH) and 1-based read position in sequencing orientation, used to choose the ignore* end trimming of methylation_from_bisulfite. Give bisulfiteReads (single-end) or readPairs (paired-end).")]
    public static BisulfiteMBiasResult BisulfiteMBias(
        [Description("Reference DNA sequence")] string referenceSequence,
        [Description("Single-end bisulfite reads; not together with readPairs")] IReadOnlyList<BisulfiteReadDto>? bisulfiteReads = null,
        [Description("Paired-end reads; not together with bisulfiteReads")] IReadOnlyList<BisulfiteReadPairDto>? readPairs = null,
        [Description("Bases ignored at the 5' end of every read (read 1 of a pair); default 0")] int ignoreFivePrime = 0,
        [Description("Bases ignored at the 3' end (read 1); default 0")] int ignoreThreePrime = 0,
        [Description("Paired-end: bases ignored at the 5' end of read 2; default 0")] int ignoreFivePrimeRead2 = 0,
        [Description("Paired-end: bases ignored at the 3' end of read 2; default 0")] int ignoreThreePrimeRead2 = 0,
        [Description("Paired-end: count the overlap of the two mates twice (--include_overlap); default false")] bool includeOverlap = false,
        [Description("Skip calls of bases with Phred quality below this value (needs qualities); default 0 = off")] int minBaseQuality = 0)
    {
        if (string.IsNullOrEmpty(referenceSequence))
            throw new ArgumentException("Reference sequence cannot be null or empty", nameof(referenceSequence));

        var options = new EpigeneticsAnalyzer.BisulfiteCallingOptions
        {
            IgnoreFivePrime = ignoreFivePrime,
            IgnoreThreePrime = ignoreThreePrime,
            IgnoreFivePrimeRead2 = ignoreFivePrimeRead2,
            IgnoreThreePrimeRead2 = ignoreThreePrimeRead2,
            IncludeOverlap = includeOverlap,
            MinBaseQuality = minBaseQuality,
        };

        var table = IsPaired(bisulfiteReads, readPairs)
            ? EpigeneticsAnalyzer.ComputeMBiasPairs(referenceSequence, readPairs!.Select(ToReadPair), options)
            : EpigeneticsAnalyzer.ComputeMBias(referenceSequence, bisulfiteReads!.Select(ToRead), options);

        return new BisulfiteMBiasResult(table
            .Select(r => new MBiasPositionDto(
                r.ReadNumber, r.Context.ToString(), r.Position, r.Methylated, r.Unmethylated, r.MethylationLevel))
            .ToList());
    }

    /// <summary>Call narrow peaks from aligned reads (MACS3 callpeak).</summary>
    [McpServerTool(Name = "call_peaks", Title = "Epigenetics — Call Peaks (MACS3 callpeak)", ReadOnly = true)]
    [Description("Call ATAC-/ChIP-seq narrow peaks from aligned reads with the MACS3 3.1.0 callpeak algorithm (Zhang 2008): duplicate filtering, paired-peak fragment-size model (needs >= 100 paired peaks; otherwise use noModel or fixBimodal) or fixed extension, pileup, local lambda from control, Poisson -log10 p and Benjamini-Hochberg q scores. Optional --call-summits (sub-peaks a, b, ...), --broad (bdgbroadcall: broadPeak/gappedPeak regions, --broad-cutoff), --cutoff-analysis table and --down-sample with --seed (numpy RandomState parity); --ratio (custom treatment/control scaling; needs a control) and --SPMR (signal per million reads in the returned track; needs includeTrack); verified against macs3 3.1.0 output files. Input files: parse_alignment_reads turns BED/BEDPE/SAM/ELAND/ELANDMULTI/ELANDEXPORT/BOWTIE text, BAMPE SAM text and binary BAM / BAMPE files (base64) into the reads and fragments passed here. Not provided: FRAG input.")]
    public static CallPeaksResult CallPeaks(
        [Description("Treatment reads (0-based half-open, with strand) or, with pairedEnd, fragments")] IReadOnlyList<ReadIntervalDto> treatment,
        [Description("Control (input) reads or fragments; omit for no control")] IReadOnlyList<ReadIntervalDto>? control = null,
        [Description("Effective genome size (-g); default 2913022398 (hs)")] double effectiveGenomeSize = 2_913_022_398,
        [Description("The intervals are sequenced fragments (-f BEDPE); default false")] bool pairedEnd = false,
        [Description("Skip the fragment-size model and extend reads to extensionSize (--nomodel); default false")] bool noModel = false,
        [Description("Fragment length for noModel / fixBimodal (--extsize); default 200")] int extensionSize = 200,
        [Description("Shift of the 5' ends (--shift); default 0")] int shift = 0,
        [Description("Fall back to extensionSize when the model cannot be built (--fix-bimodal); default false")] bool fixBimodal = false,
        [Description("Lower fold-enrichment bound of model peaks (-m); default 5")] int modelFoldLower = 5,
        [Description("Upper fold-enrichment bound of model peaks (-m); default 50")] int modelFoldUpper = 50,
        [Description("Model band width (--bw); default 300")] int bandWidth = 300,
        [Description("q-value cutoff (-q); default 0.05")] double qValueCutoff = 0.05,
        [Description("p-value cutoff (-p); when given, replaces the q-value cutoff")] double? pValueCutoff = null,
        [Description("Duplicates kept per position and strand (--keep-dup N); default 1")] int keepDuplicates = 1,
        [Description("Keep all duplicates (--keep-dup all); default false")] bool keepAllDuplicates = false,
        [Description("Choose the duplicate limit by the binomial rule (--keep-dup auto); default false")] bool autoKeepDuplicates = false,
        [Description("Tag size (-s); default: mean length of the first 10 treatment reads")] int? tagSize = null,
        [Description("Minimum peak length (--min-length); default the fragment size")] int? minLength = null,
        [Description("Maximum gap merged inside a peak (--max-gap); default the tag size")] int? maxGap = null,
        [Description("Small local lambda window (--slocal); default 1000, 0 = off")] int smallLocal = 1000,
        [Description("Large local lambda window (--llocal); default 10000, 0 = off")] int largeLocal = 10000,
        [Description("Use the background lambda only (--nolambda); default false")] bool noLambda = false,
        [Description("Scale the smaller dataset to the larger (--scale-to large); default false")] bool scaleToLarge = false,
        [Description("Minimum fold enrichment (--fe-cutoff); default 1.0")] double foldEnrichmentCutoff = 1.0,
        [Description("Also return the pileup, lambda, p and q score tracks; default false")] bool includeTrack = false,
        [Description("Split regions at their pileup sub-summits (--call-summits); not with broad; default false")] bool callSummits = false,
        [Description("Call broad regions (--broad: strong regions linked through weak ones; broadPeak and gappedPeak fields); default false")] bool broad = false,
        [Description("Weak-region cutoff of broad calling (--broad-cutoff, a q-value, or p-value when pValueCutoff is given); default 0.1")] double broadCutoff = 0.1,
        [Description("Return the cutoff analysis table (--cutoff-analysis); default false")] bool cutoffAnalysis = false,
        [Description("Down-sample the larger library to the size of the smaller (--down-sample; needs a control); default false")] bool downSample = false,
        [Description("Random seed of the down-sampling (--seed); default none (0)")] int? seed = null,
        [Description("Custom treatment-to-control scaling ratio (--ratio, > 0) replacing the library-size ratio; needs a control; default none (1 = library sizes)")] double? ratio = null,
        [Description("Signal per million reads (--SPMR): divide the returned track's treatment and lambda values by the depth in millions of the library both were scaled to; needs includeTrack; peaks and scores unchanged; default false")] bool spmr = false,
        [Description("Also return the text of every file macs3 callpeak writes (files: file name -> text, byte-equal to macs3 3.1.0): <name>_peaks.xls, <name>_peaks.narrowPeak + <name>_summits.bed (or <name>_peaks.broadPeak + <name>_peaks.gappedPeak with broad), <name>_model.r when the fragment-size model was built, <name>_treat_pileup.bdg + <name>_control_lambda.bdg with includeTrack (-B) and <name>_cutoff_analysis.txt with cutoffAnalysis; default false")] bool outputFiles = false,
        [Description("The -n name: prefix of the file names and of the peak names (<name>_peak_N); only used with outputFiles; default NA (the macs3 default)")] string name = "NA",
        [Description("Text recorded after '# Command line: ' in the _peaks.xls header (macs3 writes sys.argv[1:]); only used with outputFiles; default 'callpeak -n <name>'")] string? commandLine = null,
        [Description("Treatment file names recorded in the _peaks.xls header ('# ChIP-seq file = [...]'); only used with outputFiles; default ['treatment.bed']")] IReadOnlyList<string>? treatmentFileNames = null,
        [Description("Control file names recorded in the _peaks.xls header; required with outputFiles exactly when a control is given; default ['control.bed']")] IReadOnlyList<string>? controlFileNames = null,
        [Description("The -f format name recorded in the _peaks.xls header (BED, BEDPE, SAM, ...); only used with outputFiles; default BED, or BEDPE with pairedEnd")] string? inputFormat = null,
        [Description("--trackline: UCSC track lines at the top of the peak / summit / bedGraph files; only used with outputFiles; default false")] bool trackLine = false,
        [Description("Summation order of the model cross-correlation: avx512 (OpenBLAS SKYLAKEX kernel inside NumPy, default) or avx2 (HASWELL / ZEN kernel); only the last digits of _model.r depend on it, so it matters for byte equality with macs3 on the CPU that wrote the file")] string modelDotKernel = "avx512")
    {
        ArgumentNullException.ThrowIfNull(treatment);
        ArgumentException.ThrowIfNullOrEmpty(name);
        var kernel = modelDotKernel?.ToLowerInvariant() switch
        {
            "avx512" => EpigeneticsAnalyzer.NumpyDotKernel.Avx512,
            "avx2" => EpigeneticsAnalyzer.NumpyDotKernel.Avx2,
            _ => throw new ArgumentException("modelDotKernel must be 'avx512' or 'avx2'.", nameof(modelDotKernel)),
        };

        var options = new EpigeneticsAnalyzer.PeakCallingOptions
        {
            EffectiveGenomeSize = effectiveGenomeSize,
            PairedEnd = pairedEnd,
            NoModel = noModel,
            ExtensionSize = extensionSize,
            Shift = shift,
            FixBimodal = fixBimodal,
            ModelFoldLower = modelFoldLower,
            ModelFoldUpper = modelFoldUpper,
            BandWidth = bandWidth,
            QValueCutoff = qValueCutoff,
            PValueCutoff = pValueCutoff,
            KeepDuplicates = keepAllDuplicates ? null : keepDuplicates,
            AutoKeepDuplicates = autoKeepDuplicates,
            TagSize = tagSize,
            MinLength = minLength,
            MaxGap = maxGap,
            SmallLocal = smallLocal,
            LargeLocal = largeLocal,
            NoLambda = noLambda,
            ScaleToLarge = scaleToLarge,
            FoldEnrichmentCutoff = foldEnrichmentCutoff,
            IncludeTrack = includeTrack,
            CallSummits = callSummits,
            Broad = broad,
            BroadCutoff = broadCutoff,
            CutoffAnalysis = cutoffAnalysis,
            DownSample = downSample,
            Seed = seed,
            ScalingRatio = ratio,
            Spmr = spmr,
            ModelDotKernel = kernel,
        };

        var result = EpigeneticsAnalyzer.CallPeaks(treatment.Select(ToInterval), control?.Select(ToInterval), options);

        Dictionary<string, string>? files = null;
        if (outputFiles)
        {
            var run = new EpigeneticsAnalyzer.PeakCallingRunInfo(
                commandLine ?? $"callpeak -n {name}", treatmentFileNames ?? ["treatment.bed"], control is null ? null : controlFileNames ?? ["control.bed"])
            {
                InputFormat = inputFormat,
            };
            files = result.OutputFiles(name, run, trackLine).ToDictionary(f => f.FileName, f => f.Text);
        }

        return new CallPeaksResult(
            result.Peaks.Select(p => new CalledPeakDto(
                p.Chromosome, p.Start, p.End, p.Summit, p.Pileup, p.FoldEnrichment, p.PValueScore, p.QValueScore, p.PeakId)).ToList(),
            result.FragmentSize, result.TagSize, result.TreatmentTotal, result.ControlTotal, result.AlternativeFragmentSizes,
            includeTrack
                ? result.Track.Select(s => new PeakTrackSegmentDto(
                    s.Chromosome, s.Start, s.End, s.Treatment, s.Lambda, s.PValueScore, s.QValueScore)).ToList()
                : null,
            broad ? result.BroadPeaks.Select(b => new BroadPeakDto(
                b.Chromosome, b.Start, b.End, b.PeakNumber, b.Pileup, b.FoldEnrichment, b.PValueScore, b.QValueScore,
                b.Score, b.ThickStart, b.ThickEnd, b.BlockSizes, b.BlockStarts)).ToList() : null,
            cutoffAnalysis ? result.CutoffAnalysis.Select(r => new CutoffAnalysisRowDto(
                r.PValueScore, r.QValueScore, r.PeakCount, r.TotalLength, r.AverageLength)).ToList() : null,
            result.UsedTreatmentTotal, result.UsedControlTotal, files);
    }

    /// <summary>Parse BED / BEDPE / SAM / ELAND / ELANDMULTI / ELANDEXPORT / BOWTIE / BAMPE text into call_peaks intervals (MACS3 parsers).</summary>
    [McpServerTool(Name = "parse_alignment_reads", Title = "Epigenetics — Parse Alignment Reads (MACS3 -f formats)", ReadOnly = true)]
    [Description("Parse alignment text the way macs3 callpeak -f reads it: BED (+/- strand, 5' end), BEDPE (fragments, first three columns), SAM text (flag filter, CIGAR-aware reverse 5' end, reference-name .fa suffix cut), ELAND (unique U0/U1/U2 lines), ELANDMULTI (unique hits of eland_multi lines), ELANDEXPORT (export alignment columns), BOWTIE (Bowtie 1 default output) or BAMPE (paired-end fragments: the MACS3 BAMPE rule min(POS, PNEXT) .. + |TLEN| for first mates of proper pairs, from SAM text records or, with bamBase64, from a binary BAM file) or BAM (binary single-end BAM given as base64 in bamBase64: macs3 callpeak -f BAM, flag filter 4/256/512/2048 and paired-read rules, reverse 5' end past the CIGAR M/D/N/=/X, reference names kept as they are, tag size = mean l_seq of the first 10 records). Returns call_peaks intervals, the tag size MACS3 derives (mean read length of the first 10 reads/lines; mean fragment length for BEDPE/BAMPE) and whether the intervals are fragments (pass that as pairedEnd). Binary input is decoded by the BAM reader of the IO library (equal to samtools view); verified against macs3 3.1.0 callpeak / filterdup on BAM files.")]
    public static ParsedAlignmentReadsResult ParseAlignmentReads(
        [Description("File text (in the given format; for BAMPE without bamBase64 the SAM text of a paired-end BAM); ignored for BAM and for BAMPE with bamBase64")] string text = "",
        [Description("Format: BED, BEDPE, SAM, ELAND, ELANDMULTI, ELANDEXPORT, BOWTIE, BAM (binary, needs bamBase64) or BAMPE (SAM text, or binary with bamBase64)")] string format = "BED",
        [Description("The BAM file bytes as base64 (formats BAM and BAMPE)")] string? bamBase64 = null)
    {
        ArgumentNullException.ThrowIfNull(text);
        string upper = (format ?? "").ToUpperInvariant();
        if (upper == "BAM" && bamBase64 is null)
            throw new ArgumentException("format BAM needs bamBase64 (the BAM file bytes as base64).", nameof(bamBase64));
        if (bamBase64 is not null && upper is not ("BAM" or "BAMPE"))
            throw new ArgumentException("bamBase64 is only used with the formats BAM and BAMPE.", nameof(bamBase64));
        var parsed = upper switch
        {
            "BAM" => EpigeneticsAnalyzer.ParseBamReads(Convert.FromBase64String(bamBase64!)),
            "BAMPE" when bamBase64 is not null => EpigeneticsAnalyzer.ParseBamFragments(Convert.FromBase64String(bamBase64)),
            "BED" => EpigeneticsAnalyzer.ParseBedReads(text),
            "BEDPE" => EpigeneticsAnalyzer.ParseBedpeFragments(text),
            "SAM" => EpigeneticsAnalyzer.ParseSamReads(text),
            "ELAND" => EpigeneticsAnalyzer.ParseElandReads(text),
            "ELANDMULTI" => EpigeneticsAnalyzer.ParseElandMultiReads(text),
            "ELANDEXPORT" => EpigeneticsAnalyzer.ParseElandExportReads(text),
            "BOWTIE" => EpigeneticsAnalyzer.ParseBowtieReads(text),
            "BAMPE" => EpigeneticsAnalyzer.ParseSamFragments(text),
            _ => throw new ArgumentException("format must be BED, BEDPE, SAM, ELAND, ELANDMULTI, ELANDEXPORT, BOWTIE, BAM or BAMPE.", nameof(format)),
        };
        return new ParsedAlignmentReadsResult(
            parsed.Reads.Select(r => new ReadIntervalDto(r.Chromosome, r.Start, r.End, r.ReverseStrand)).ToList(),
            parsed.TagSize, parsed.PairedEnd, parsed.Reads.Count);
    }

    /// <summary>Compare two bedGraph tracks (MACS3 bdgcmp).</summary>
    [McpServerTool(Name = "compare_bedgraphs", Title = "Epigenetics — Compare bedGraphs (MACS3 bdgcmp)", ReadOnly = true)]
    [Description("Combine a treatment and a control bedGraph over their common chromosomes like macs3 bdgcmp: method ppois / qpois (-log10 Poisson p / BH q), subtract, logFE, FE, logLR, slogLR or max, with pseudocount (-p) and scaling factor (-S). Segments are the union of both tracks' breakpoints; output rows merge neighbours whose scores differ by <= 1e-5. Verified against macs3 3.1.0 output files.")]
    public static IReadOnlyList<BedGraphRecordDto> CompareBedGraphs(
        [Description("Treatment bedGraph text (chrom start end value; track/#/browse lines skipped)")] string treatment,
        [Description("Control bedGraph text")] string control,
        [Description("Method: ppois, qpois, subtract, logFE, FE, logLR, slogLR, max")] string method = "ppois",
        [Description("Pseudocount added to both tracks (-p); default 0")] double pseudocount = 0.0,
        [Description("Scaling factor (-S); default 1")] double scalingFactor = 1.0)
    {
        ArgumentNullException.ThrowIfNull(treatment);
        ArgumentNullException.ThrowIfNull(control);
        var m = method switch
        {
            "ppois" => EpigeneticsAnalyzer.BedGraphComparison.PoissonPValue,
            "qpois" => EpigeneticsAnalyzer.BedGraphComparison.PoissonQValue,
            "subtract" => EpigeneticsAnalyzer.BedGraphComparison.Subtract,
            "logFE" => EpigeneticsAnalyzer.BedGraphComparison.LogFoldEnrichment,
            "FE" => EpigeneticsAnalyzer.BedGraphComparison.FoldEnrichment,
            "logLR" => EpigeneticsAnalyzer.BedGraphComparison.LogLikelihoodRatio,
            "slogLR" => EpigeneticsAnalyzer.BedGraphComparison.SymmetricLogLikelihoodRatio,
            "max" => EpigeneticsAnalyzer.BedGraphComparison.Max,
            _ => throw new ArgumentException("method must be one of ppois, qpois, subtract, logFE, FE, logLR, slogLR, max.", nameof(method)),
        };
        return EpigeneticsAnalyzer.CompareBedGraphs(
                EpigeneticsAnalyzer.ParseBedGraph(treatment), EpigeneticsAnalyzer.ParseBedGraph(control), m, pseudocount, scalingFactor)
            .Select(r => new BedGraphRecordDto(r.Chromosome, r.Start, r.End, r.Value)).ToList();
    }

    private static EpigeneticsAnalyzer.ParsedReads ToParsedReads(IReadOnlyList<ReadIntervalDto> reads, bool pairedEnd, int? tagSize)
    {
        ArgumentNullException.ThrowIfNull(reads);
        return EpigeneticsAnalyzer.CreateParsedReads(reads.Select(ToInterval), pairedEnd, tagSize);
    }

    private static List<ReadIntervalDto> ToDtos(EpigeneticsAnalyzer.ParsedReads parsed) =>
        parsed.Reads.Select(r => new ReadIntervalDto(r.Chromosome, r.Start, r.End, r.ReverseStrand)).ToList();

    private static List<BedGraphRecordDto> ToDtos(IEnumerable<EpigeneticsAnalyzer.BedGraphRecord> rows) =>
        rows.Select(r => new BedGraphRecordDto(r.Chromosome, r.Start, r.End, r.Value)).ToList();

    /// <summary>Remove duplicate reads (MACS3 filterdup).</summary>
    [McpServerTool(Name = "filter_duplicate_reads", Title = "Epigenetics — Filter Duplicate Reads (MACS3 filterdup)", ReadOnly = true)]
    [Description("macs3 filterdup: keep at most N reads per strand and 5' position (fragments with the same left and right end when pairedEnd), N = keepDuplicates: 'auto' (default; the smallest x with P(Binomial(reads, 1/effectiveGenomeSize) <= x) > 1 - pValue), 'all' (nothing removed) or an integer (the first read of a position is always kept, also for 0). Returns the kept reads as MACS3 stores them (single-end 5' ends extended to the tag size, + strand then - strand, chromosomes in ordinal order), the counts and the BED text of macs3 filterdup -o. MACS3 3.1.0 ignores -p in the auto rule; this tool honours pValue (identical at the default 1e-5). Verified against macs3 3.1.0 output on 20 inputs.")]
    public static FilterDuplicateReadsResult FilterDuplicateReads(
        [Description("Reads (0-based half-open, with strand) or, with pairedEnd, fragments (parse_alignment_reads output)")] IReadOnlyList<ReadIntervalDto> reads,
        [Description("The intervals are sequenced fragments (-f BEDPE); default false")] bool pairedEnd = false,
        [Description("--keep-dup: 'auto', 'all' or a non-negative integer; default auto")] string keepDuplicates = "auto",
        [Description("Effective genome size (-g) of the auto rule; default 2913022398 (hs)")] double effectiveGenomeSize = 2_913_022_398,
        [Description("p-value of the auto rule (-p); default 1e-5")] double pValue = 1e-5,
        [Description("Tag size of the output (-s); default the mean length of the first 10 reads")] int? tagSize = null)
    {
        var parsed = ToParsedReads(reads, pairedEnd, tagSize);
        var mode = (keepDuplicates ?? "").Trim().ToLowerInvariant();
        int? limit = null;
        if (mode is not ("auto" or "all"))
        {
            if (!int.TryParse(mode, System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out int n))
                throw new ArgumentException("keepDuplicates must be auto, all or a non-negative integer.", nameof(keepDuplicates));
            limit = n;
        }
        var options = new EpigeneticsAnalyzer.DuplicateFilterOptions
        {
            EffectiveGenomeSize = effectiveGenomeSize,
            PValue = pValue,
            TagSize = tagSize,
            AutoKeepDuplicates = mode == "auto",
            KeepDuplicates = limit,
        };
        var result = EpigeneticsAnalyzer.FilterDuplicateReads(parsed, options);
        return new FilterDuplicateReadsResult(
            ToDtos(result.Reads), result.TotalBefore, result.TotalAfter, result.MaxDuplicates, result.Reads.TagSize, pairedEnd,
            EpigeneticsAnalyzer.FormatReadsAsBed(result.Reads));
    }

    /// <summary>Randomly sample reads (MACS3 randsample).</summary>
    [McpServerTool(Name = "random_sample_reads", Title = "Epigenetics — Random Sample Reads (MACS3 randsample)", ReadOnly = true)]
    [Description("macs3 randsample: keep a random subset of the reads, percentage percent of them or number of them (converted to a percentage of the total). Every chromosome and strand is shuffled with numpy's RandomState seeded by seed, cut to int(round(n * fraction, 5)) and sorted again, so the result equals macs3's for the same seed (single-end: np.random.seed; paired-end: RandomState(MT19937(SeedSequence(seed)))). MACS3 3.1.0 visits single-end chromosomes in the order of a hash-randomised Python set; this tool uses ordinal order (what macs3 gives for the PYTHONHASHSEED values that produce that order). Verified against macs3 3.1.0 output.")]
    public static ParsedAlignmentReadsResult RandomSampleReads(
        [Description("Reads or, with pairedEnd, fragments")] IReadOnlyList<ReadIntervalDto> reads,
        [Description("Percentage of the reads to keep (-p), in (0, 100]; exclusive with number")] double? percentage = null,
        [Description("Number of reads to keep (-n), at most the total; exclusive with percentage")] long? number = null,
        [Description("Random seed (--seed), non-negative; omit for an unseeded run")] int? seed = null,
        [Description("The intervals are sequenced fragments (-f BEDPE); default false")] bool pairedEnd = false,
        [Description("Tag size of the output; default the mean length of the first 10 reads")] int? tagSize = null)
    {
        var sampled = EpigeneticsAnalyzer.RandomSampleReads(ToParsedReads(reads, pairedEnd, tagSize), percentage, number, seed);
        return new ParsedAlignmentReadsResult(ToDtos(sampled), sampled.TagSize, sampled.PairedEnd, sampled.Reads.Count);
    }

    /// <summary>Predict the fragment size of a library (MACS3 predictd).</summary>
    [McpServerTool(Name = "predict_fragment_size", Title = "Epigenetics — Predict Fragment Size (MACS3 predictd)", ReadOnly = true)]
    [Description("macs3 predictd: the fragment size d of a library. Single-end: the paired-peak cross-correlation model of callpeak without duplicate filtering (needs >= 100 paired plus/minus-strand peaks, else an error as in MACS3); also returns the other candidate maxima. Paired-end: the mean fragment length (MACS3 ignores genome size, bandwidth and the other options there). Verified against macs3 3.1.0 on 10 simulated libraries.")]
    public static PredictedFragmentSizeResult PredictFragmentSize(
        [Description("Reads or, with pairedEnd, fragments")] IReadOnlyList<ReadIntervalDto> reads,
        [Description("The intervals are sequenced fragments (-f BEDPE); default false")] bool pairedEnd = false,
        [Description("Effective genome size (-g); default 2913022398 (hs)")] double effectiveGenomeSize = 2_913_022_398,
        [Description("Model band width (--bw); default 300")] int bandWidth = 300,
        [Description("Minimum fragment size candidate (--d-min); default 20")] int minFragmentSize = 20,
        [Description("Lower fold-enrichment bound of model peaks (-m); default 5")] int modelFoldLower = 5,
        [Description("Upper fold-enrichment bound of model peaks (-m); default 50")] int modelFoldUpper = 50,
        [Description("Tag size (-s); default the mean length of the first 10 reads")] int? tagSize = null)
    {
        var p = EpigeneticsAnalyzer.PredictFragmentSize(
            ToParsedReads(reads, pairedEnd, tagSize), effectiveGenomeSize, bandWidth, minFragmentSize, modelFoldLower, modelFoldUpper, tagSize);
        return new PredictedFragmentSizeResult(p.FragmentSize, p.AlternativeSizes, p.TagSize, p.TotalTags, p.PairedPeaks);
    }

    /// <summary>Pile up reads into a bedGraph track (MACS3 pileup).</summary>
    [McpServerTool(Name = "pileup_reads", Title = "Epigenetics — Pileup Reads (MACS3 pileup)", ReadOnly = true)]
    [Description("macs3 pileup: the coverage track of the reads extended from their 5' ends by extensionSize (single-end: +strand to the right, -strand to the left; with bothDirections each read is extended extensionSize on both sides of its 5' end, i.e. -B), or the fragment coverage for paired-end input. Returns bedGraph rows (chromosome, start, end, value; neighbouring equal values merged; chromosomes in order of first appearance for single-end, sorted for paired-end, as MACS3). Verified against macs3 3.1.0 on 8 libraries.")]
    public static IReadOnlyList<BedGraphRecordDto> PileupReads(
        [Description("Reads or, with pairedEnd, fragments")] IReadOnlyList<ReadIntervalDto> reads,
        [Description("The intervals are sequenced fragments (-f BEDPE); default false")] bool pairedEnd = false,
        [Description("Extension size (--extsize); default 200")] int extensionSize = 200,
        [Description("Extend to both sides of the 5' end (-B/--both-direction); default false")] bool bothDirections = false)
    {
        return ToDtos(EpigeneticsAnalyzer.PileupReads(ToParsedReads(reads, pairedEnd, null), extensionSize, bothDirections));
    }

    /// <summary>Operate on a bedGraph track (MACS3 bdgopt).</summary>
    [McpServerTool(Name = "bedgraph_operate", Title = "Epigenetics — bedGraph Operation (MACS3 bdgopt)", ReadOnly = true)]
    [Description("macs3 bdgopt: modify the score column of a bedGraph track with multiply, add, max (larger of value and parameter), min, or p2q (-log10 p-values to -log10 Benjamini-Hochberg q-values over the length-weighted scores; no parameter). Arithmetic in double, stored as float32; multiply/add/max/min do not merge rows, p2q does. MACS3 3.1.0 has the BH rank update of p2q commented out (q = p - log10(N)); this tool implements the documented rank version of MACS2 2.2.9.1 / MACS3 3.0.2, against which it is verified.")]
    public static IReadOnlyList<BedGraphRecordDto> BedGraphOperate(
        [Description("bedGraph text (chrom start end value; track/#/browse lines skipped)")] string bedGraph,
        [Description("Method: multiply, add, max, min or p2q")] string method,
        [Description("The parameter of multiply/add/max/min (-p); ignored by p2q; default 0")] double parameter = 0)
    {
        ArgumentNullException.ThrowIfNull(bedGraph);
        var op = (method ?? "").ToLowerInvariant() switch
        {
            "multiply" => EpigeneticsAnalyzer.BedGraphOperation.Multiply,
            "add" => EpigeneticsAnalyzer.BedGraphOperation.Add,
            "max" => EpigeneticsAnalyzer.BedGraphOperation.Max,
            "min" => EpigeneticsAnalyzer.BedGraphOperation.Min,
            "p2q" => EpigeneticsAnalyzer.BedGraphOperation.PValueToQValue,
            _ => throw new ArgumentException("method must be one of multiply, add, max, min, p2q.", nameof(method)),
        };
        return ToDtos(EpigeneticsAnalyzer.OperateBedGraph(EpigeneticsAnalyzer.ParseBedGraph(bedGraph), op, parameter));
    }

    /// <summary>Combine replicate bedGraph tracks (MACS3 cmbreps).</summary>
    [McpServerTool(Name = "combine_bedgraph_replicates", Title = "Epigenetics — Combine bedGraph Replicates (MACS3 cmbreps)", ReadOnly = true)]
    [Description("macs3 cmbreps: combine the score tracks of replicates (at least two) over the chromosomes they all contain: method fisher (Fisher's combined probability test of -log10 p-value tracks: -log10 of the chi-square upper tail with 2n degrees of freedom at 2*sum/log10(e)), max or mean. The tracks are cut at the union of their breakpoints up to the end of the shortest track; neighbouring rows of equal value merge. Verified against macs3 3.1.0 on 11 replicate sets.")]
    public static IReadOnlyList<BedGraphRecordDto> CombineBedGraphReplicates(
        [Description("bedGraph text of each replicate (at least two)")] IReadOnlyList<string> replicates,
        [Description("Method: fisher, max or mean; default fisher")] string method = "fisher")
    {
        ArgumentNullException.ThrowIfNull(replicates);
        if (replicates.Any(r => r is null))
            throw new ArgumentException("A replicate bedGraph is null.", nameof(replicates));
        var m = (method ?? "").ToLowerInvariant() switch
        {
            "fisher" => EpigeneticsAnalyzer.BedGraphCombination.Fisher,
            "max" => EpigeneticsAnalyzer.BedGraphCombination.Max,
            "mean" => EpigeneticsAnalyzer.BedGraphCombination.Mean,
            _ => throw new ArgumentException("method must be fisher, max or mean.", nameof(method)),
        };
        return ToDtos(EpigeneticsAnalyzer.CombineBedGraphReplicates(
            replicates.Select(r => (IEnumerable<EpigeneticsAnalyzer.BedGraphRecord>)EpigeneticsAnalyzer.ParseBedGraph(r)).ToList(), m));
    }

    /// <summary>Differential peaks between two conditions (MACS3 bdgdiff).</summary>
    [McpServerTool(Name = "differential_peaks", Title = "Epigenetics — Differential Peaks (MACS3 bdgdiff)", ReadOnly = true)]
    [Description("macs3 bdgdiff: differential regions between two conditions from the treatment pileup and control lambda bedGraphs of callpeak -B (not --SPMR). Per segment three log10 likelihood ratios on (value + 0.01) * depth factor (float32; the larger library is scaled down): treatment1 vs control1, treatment2 vs control2, treatment1 vs treatment2; condition-1 / condition-2 / common regions at cutoff, merged at maxGap and kept at minLength. MACS3 pairs each flagged row with the interval of the preceding segment (also in MACS2); that behaviour is reproduced. Verified against macs3 3.1.0 on 12 runs (regions and scores to the printed %.6g).")]
    public static DifferentialPeaksResult DifferentialPeaks(
        [Description("Treatment pileup bedGraph of condition 1")] string treatment1,
        [Description("Control lambda bedGraph of condition 1")] string control1,
        [Description("Treatment pileup bedGraph of condition 2")] string treatment2,
        [Description("Control lambda bedGraph of condition 2")] string control2,
        [Description("Log10 likelihood-ratio cutoff (-C); default 3")] double cutoff = 3,
        [Description("Minimum region length (-l); default 200")] int minLength = 200,
        [Description("Maximum gap merged inside a region (-g); must be below minLength; default 100")] int maxGap = 100,
        [Description("Sequencing depth of condition 1 (--d1); only the ratio to depth2 matters; default 1")] double depth1 = 1,
        [Description("Sequencing depth of condition 2 (--d2); default 1")] double depth2 = 1,
        [Description("Prefix of the region names in the text outputs (--o-prefix); default 'diff'")] string namePrefix = "diff")
    {
        ArgumentNullException.ThrowIfNull(treatment1);
        ArgumentNullException.ThrowIfNull(control1);
        ArgumentNullException.ThrowIfNull(treatment2);
        ArgumentNullException.ThrowIfNull(control2);
        ArgumentNullException.ThrowIfNull(namePrefix);
        var r = EpigeneticsAnalyzer.CallDifferentialPeaks(
            EpigeneticsAnalyzer.ParseBedGraph(treatment1), EpigeneticsAnalyzer.ParseBedGraph(control1),
            EpigeneticsAnalyzer.ParseBedGraph(treatment2), EpigeneticsAnalyzer.ParseBedGraph(control2),
            cutoff, minLength, maxGap, depth1, depth2);
        static List<DifferentialPeakDto> Dtos(IEnumerable<EpigeneticsAnalyzer.DifferentialPeak> peaks) =>
            peaks.Select(p => new DifferentialPeakDto(p.Chromosome, p.Start, p.End, p.Score)).ToList();
        return new DifferentialPeaksResult(
            Dtos(r.Condition1), Dtos(r.Condition2), Dtos(r.Common),
            EpigeneticsAnalyzer.FormatDifferentialPeaks(r.Condition1, namePrefix + "_cond1_"),
            EpigeneticsAnalyzer.FormatDifferentialPeaks(r.Condition2, namePrefix + "_cond2_"),
            EpigeneticsAnalyzer.FormatDifferentialPeaks(r.Common, namePrefix + "_common_"));
    }

    /// <summary>Refine peak summits from strand-specific tag counts (MACS3 refinepeak).</summary>
    [McpServerTool(Name = "refine_peak_summits", Title = "Epigenetics — Refine Peak Summits (MACS3 refinepeak)", ReadOnly = true)]
    [Description("Move each peak summit to the position that maximises the SPP-style strand-balance score 2*sqrt(Wleft*Cright) - Wright - Cleft over the 5' ends of + and - reads within windowSize bp, scanning the peak extended by windowSize on both sides (macs3 refinepeak). Peaks scoring above the cutoff are named *_R, others *_F. Verified against macs3 3.1.0 output.")]
    public static IReadOnlyList<RefinedSummitDto> RefinePeakSummits(
        [Description("Single-end reads (0-based half-open, with strand)")] IReadOnlyList<ReadIntervalDto> reads,
        [Description("Peak rows: 'chrom start end name' per line")] string peaks,
        [Description("Scan window on both sides (-w); default 100")] int windowSize = 100,
        [Description("Score cutoff for _R (-c); default 5")] double cutoff = 5.0)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(peaks);
        return EpigeneticsAnalyzer.RefinePeakSummits(reads.Select(ToInterval), EpigeneticsAnalyzer.ParsePeakRegions(peaks), windowSize, cutoff)
            .Select(r => new RefinedSummitDto(r.Chromosome, r.Position, r.Name, r.Score)).ToList();
    }

    /// <summary>Variants inside peak regions from SAM alignments (MACS3 callvar, --fermi auto|on|off).</summary>
    [McpServerTool(Name = "call_variants_in_peaks", Title = "Epigenetics — Call Variants in Peaks (MACS3 callvar)", ReadOnly = true)]
    [Description("macs3 callvar (SAPPER): SNVs and small indels inside peak regions from coordinate-sorted SAM text or binary BAM files (treatment and optional control; BAM as base64 in treatmentBamBase64 / controlBamBase64, decoded by the BAM reader of the IO library and processed as the SAM text samtools view -h prints for it; verified against macs3 callvar on BAM files). Reads need MD tags (samtools calmd) or pass the reference sequences and the tags are computed (calmd semantics). Per peak the reference is rebuilt from CIGAR + MD, every position gets treatment/control allele counts and Phred base qualities, the two top alleles are scored by four binomial-quality models (homozygous major/minor, heterozygous without/with allele preference, BIC) and the genotype of the best model is reported when its genotype quality passes the cut-offs; deletions are merged and anchored as MACS3 does (including its str(bytes) anchor quirk). Returns the variants and the VCF text macs3 writes (Python %.2f rounding, single-precision values). --fermi auto (default; assembles a peak whose first-pass calls contain an indel or a reference-biased 0/1 call) and --fermi on (always) assemble the reads of each peak locally with a C# port of fermi-lite (error correction, FMD-index unitigs, graph cleaning), align the unitigs to the peak reference (Smith-Waterman of swalign.c), map the reads onto the unitigs and call the variants from the unitig columns; --fermi off keeps the first pass. Verified against macs3 3.1.0 on 74 simulated --fermi off runs and 130 --fermi auto|on runs (option sweeps, edge cases; rows identical) and against the fermi-lite C code on 28 read sets (unitigs identical). With --fermi on a peak without any unitig makes macs3 fail with a TypeError, the tool reports an error. Reads are taken from the peak chromosome only (macs3 3.1.0 mixes in the reads of neighbouring chromosomes from a shared BGZF block, a defect); a peak with N-operation reads shorter than the peak reference fails as in macs3 (error).")]
    public static CallVariantsInPeaksResult CallVariantsInPeaks(
        [Description("Peak rows: 'chrom start end' per line (BED, 0-based half-open; further columns ignored)")] string peaks,
        [Description("Treatment alignments as SAM text with @SQ header lines, coordinate sorted, MD tags unless references are given; omit when treatmentBamBase64 is given")] string? treatmentSam = null,
        [Description("Control alignments as SAM text (-c); omit for none")] string? controlSam = null,
        [Description("Reference sequences; when given the MD tags of both SAM inputs are computed from them (samtools calmd)")] IReadOnlyList<ReferenceSequenceDto>? references = null,
        [Description("Minimum base quality (-Q); default 20")] int minBaseQuality = 20,
        [Description("Maximum duplicate reads kept per position/strand/CIGAR (-D); default 1")] int maxDuplicates = 1,
        [Description("Minimum genotype quality of a heterozygous call (-g, truncated to an integer); default 0")] double minHeterozygousGenotypeQuality = 0,
        [Description("Minimum genotype quality of a homozygous call (-G, truncated to an integer); default 0")] double minHomozygousGenotypeQuality = 0,
        [Description("Minimum top2/top1 allele count ratio for a heterozygous call (--top2alleles-mratio); default 0.8")] double top2AllelesMinRatio = 0.8,
        [Description("Minimum alternative allele count (--altallele-count); default 2")] int minAlternativeAlleleCount = 2,
        [Description("Maximum allele ratio of the major allele in a heterozygous call (--max-ar); default 0.95")] double maxAlleleRatio = 0.95,
        [Description("Local assembly with fermi-lite (-F / --fermi): auto (default), on or off")] string fermi = "auto",
        [Description("Minimal read overlap of the assembly (--fermi-overlap); default 30 (the second round uses half of it)")] int fermiOverlap = 30,
        [Description("Include the VCF header in vcf; default true")] bool includeVcfHeader = true,
        [Description("##fileDate of the VCF header (yyyyMMdd); default today")] string? fileDate = null,
        [Description("Treatment alignments as a binary BAM file (base64), coordinate sorted, MD tags unless references are given; alternative to treatmentSam")] string? treatmentBamBase64 = null,
        [Description("Control alignments as a binary BAM file (base64); alternative to controlSam")] string? controlBamBase64 = null)
    {
        ArgumentNullException.ThrowIfNull(peaks);
        ArgumentNullException.ThrowIfNull(fermi);
        if ((treatmentSam is null) == (treatmentBamBase64 is null))
            throw new ArgumentException("Give exactly one of treatmentSam and treatmentBamBase64.", nameof(treatmentSam));
        if (controlSam is not null && controlBamBase64 is not null)
            throw new ArgumentException("Give at most one of controlSam and controlBamBase64.", nameof(controlSam));
        var fermiMode = fermi.ToLowerInvariant() switch
        {
            "auto" => EpigeneticsAnalyzer.CallVariantsFermiMode.Auto,
            "on" => EpigeneticsAnalyzer.CallVariantsFermiMode.On,
            "off" => EpigeneticsAnalyzer.CallVariantsFermiMode.Off,
            _ => throw new ArgumentException("fermi must be auto, on or off.", nameof(fermi)),
        };
        var options = new EpigeneticsAnalyzer.CallVariantsOptions
        {
            Fermi = fermiMode,
            FermiMinimumOverlap = fermiOverlap,
            MinBaseQuality = minBaseQuality,
            MaxDuplicates = maxDuplicates,
            MinHeterozygousGenotypeQuality = minHeterozygousGenotypeQuality,
            MinHomozygousGenotypeQuality = minHomozygousGenotypeQuality,
            Top2AllelesMinRatio = top2AllelesMinRatio,
            MinAlternativeAlleleCount = minAlternativeAlleleCount,
            MaxAlleleRatio = maxAlleleRatio,
        };
        IReadOnlyDictionary<string, string>? referenceMap = null;
        if (references is not null)
        {
            var map = new Dictionary<string, string>(StringComparer.Ordinal);
            foreach (var r in references)
            {
                if (r is null || string.IsNullOrEmpty(r.Name) || r.Sequence is null)
                    throw new ArgumentException("A reference needs a name and a sequence.", nameof(references));
                if (!map.TryAdd(r.Name, r.Sequence))
                    throw new ArgumentException($"Duplicate reference name '{r.Name}'.", nameof(references));
            }

            referenceMap = map;
        }

        // a BAM file is the SAM text samtools view -h prints for it (the header lists the references)
        string treatmentText = treatmentSam ?? Seqeron.Genomics.IO.BamReader.Read(Convert.FromBase64String(treatmentBamBase64!)).ToSamText();
        string? controlText = controlBamBase64 is null ? controlSam : Seqeron.Genomics.IO.BamReader.Read(Convert.FromBase64String(controlBamBase64)).ToSamText();
        var variants = EpigeneticsAnalyzer.CallVariantsInPeaks(peaks, treatmentText, controlText, options, referenceMap);
        string vcf = EpigeneticsAnalyzer.FormatVariantsAsVcf(
            variants, EpigeneticsAnalyzer.ReadSamReferences(treatmentText.Split('\n')), fileDate, programArguments: null, includeHeader: includeVcfHeader);
        return new CallVariantsInPeaksResult(variants.Select(ToDto).ToList(), vcf);
    }

    private static PeakVariantDto ToDto(EpigeneticsAnalyzer.PeakVariant v) => new(
        v.Chromosome, v.Position, v.ReferenceAllele, v.AlternateAllele, v.Quality, v.Filter, v.Model, v.MutationType, v.Genotype, v.Depth,
        v.DepthTreatment, v.DepthControl, v.Top1Allele, v.Top2Allele, v.Top1Treatment, v.Top2Treatment, v.Top1Control, v.Top2Control,
        v.Top1PlusStrand, v.Top2PlusStrand, v.Top1MinusStrand, v.Top2MinusStrand, v.DeltaBic, v.BicHomoMajor, v.BicHomoMinor, v.BicHeterNoAs, v.BicHeterAs,
        v.AlleleRatio, v.PhredLikelihood00, v.PhredLikelihood01, v.PhredLikelihood11);

    /// <summary>ATAC-seq accessible regions with HMMRATAC (MACS3 hmmratac).</summary>
    [McpServerTool(Name = "call_hmmratac", Title = "Epigenetics — HMMRATAC Accessible Regions (MACS3 hmmratac)", ReadOnly = true)]
    [Description("MACS3 hmmratac (HMMRATAC, Tarbell & Liu 2019) on paired-end ATAC-seq fragments: EM estimate of the mono-/di-/tri-nucleosomal fragment-length means and stddevs, four digested fragment-size signals, fold-change training regions (lower..upper), a 3-state Gaussian (full covariance) or Poisson HMM trained with Baum-Welch (hmmlearn parity, seeded), posterior decoding of the candidate regions, and the nucleosome-open-nucleosome accessible regions refined on the fold-change signal. Input: BEDPE (chrom left right) or FRAG (chrom left right barcode count) text, or a binary BAM file (format BAMPE, bamBase64: the MACS3 BAMPE rule min(POS, PNEXT) .. + |TLEN| for first mates of proper pairs). Optional: --model JSON of an earlier run (skips training), -t training regions, -e blacklist, --remove-dup (BEDPE only), --pileup-short, --no-fragem, --barcodes / --max-count (FRAG), --cutoff-analysis-only. Reproduces every macs3 3.1.0 output file value for value (narrowPeak, states, likelihoods, model JSON, cutoff analysis); the last accessible region of the file is not reported, as in MACS3. Verified against macs3 hmmratac -f BAMPE on a BAM file.")]
    public static CallHmmRatacResult CallHmmRatac(
        [Description("Fragment file text (BEDPE or FRAG); ignored for BAMPE")] string fragments = "",
        [Description("Format: BEDPE (default), FRAG or BAMPE (binary BAM in bamBase64)")] string format = "BEDPE",
        [Description("Lower fold-change cutoff of the training regions (-l); default 10")] double lowerCutoff = 10,
        [Description("Upper fold-change cutoff of the training regions (-u); default 20")] double upperCutoff = 20,
        [Description("Four initial fragment-length means (--means); default 50 200 400 600")] IReadOnlyList<double>? fragmentMeans = null,
        [Description("Four initial fragment-length stddevs (--stddevs); default 20 20 20 20")] IReadOnlyList<double>? fragmentStandardDeviations = null,
        [Description("Skip the fragment-length EM (--no-fragem); default false")] bool skipFragmentEm = false,
        [Description("Minimum fragment probability (--min-frag-p); default 0.001")] double minFragmentProbability = 0.001,
        [Description("EM jump factor (--jump); default 0.5")] double emJump = 0.5,
        [Description("HMM bin size (--binsize); default 10")] int binSize = 10,
        [Description("At most this many training regions, picked with Python random seeded by randomSeed (--maxTrain); default 1000")] int maxTrainingRegions = 1000,
        [Description("Flanking added to the training and candidate regions, also the gap joining peaks (--training-flanking); default 1000")] int trainingFlanking = 1000,
        [Description("Emission model: gaussian (default) or poisson (--hmm-type)")] string hmmType = "gaussian",
        [Description("Fold-change cutoff of the pre-scan for candidate regions (-c), > 1; default 1.2")] double prescanCutoff = 1.2,
        [Description("Minimum length of an accessible region (--minlen); default 100")] int openRegionMinLength = 100,
        [Description("Use the short-fragment signal only for the fold-change track (--pileup-short); default false")] bool pileupShort = false,
        [Description("Random seed of the EM sample, the training pick and the HMM (--randomSeed); default 10151")] int randomSeed = 10151,
        [Description("Candidate regions decoded together (--decoding-steps); default 5000")] int decodingSteps = 5000,
        [Description("Remove duplicate fragments (--remove-dup, BEDPE only); default false")] bool removeDuplicates = false,
        [Description("Training regions as 'chrom start end' lines (-t); used as given, no flanking")] string? trainingRegions = null,
        [Description("Blacklist as 'chrom start end' lines (-e)")] string? blacklist = null,
        [Description("Model JSON of a previous run (--model); training is skipped")] string? modelJson = null,
        [Description("FRAG: keep only these barcodes (--barcodes)")] IReadOnlyList<string>? barcodes = null,
        [Description("FRAG: cap on the count column (--max-count); default 0 = none")] int maxCount = 0,
        [Description("Cutoff analysis range maximum (--cutoff-analysis-max); default 100")] double cutoffAnalysisMax = 100,
        [Description("Cutoff analysis steps (--cutoff-analysis-steps); default 100")] int cutoffAnalysisSteps = 100,
        [Description("Return only the cutoff analysis table (--cutoff-analysis-only); default false")] bool cutoffAnalysisOnly = false,
        [Description("Also return the posterior probability bedGraphs of the three states; default false")] bool includeLikelihoods = false,
        [Description("Also return the background state runs in states; default false (MACS3 writes open and nuc only)")] bool includeBackgroundStates = false,
        [Description("The BAM file bytes as base64 (format BAMPE)")] string? bamBase64 = null)
    {
        ArgumentNullException.ThrowIfNull(fragments);
        static List<EpigeneticsAnalyzer.GenomicInterval>? Intervals(string? text) => string.IsNullOrWhiteSpace(text)
            ? null
            : text.Split('\n', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries)
                .Select(l => l.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries))
                .Select(f => f.Length < 3 ? throw new ArgumentException("Region lines need 'chrom start end'.") : new EpigeneticsAnalyzer.GenomicInterval(f[0], int.Parse(f[1], System.Globalization.CultureInfo.InvariantCulture), int.Parse(f[2], System.Globalization.CultureInfo.InvariantCulture)))
                .ToList();
        var emission = (hmmType ?? "").ToLowerInvariant() switch
        {
            "gaussian" => EpigeneticsAnalyzer.HmmRatacEmission.Gaussian,
            "poisson" => EpigeneticsAnalyzer.HmmRatacEmission.Poisson,
            _ => throw new ArgumentException("hmmType must be gaussian or poisson.", nameof(hmmType)),
        };
        var options = new EpigeneticsAnalyzer.HmmRatacOptions
        {
            FragmentMeans = fragmentMeans ?? [50, 200, 400, 600],
            FragmentStandardDeviations = fragmentStandardDeviations ?? [20, 20, 20, 20],
            SkipFragmentEm = skipFragmentEm,
            MinFragmentProbability = minFragmentProbability,
            EmJump = emJump,
            BinSize = binSize,
            LowerCutoff = lowerCutoff,
            UpperCutoff = upperCutoff,
            MaxTrainingRegions = maxTrainingRegions,
            TrainingFlanking = trainingFlanking,
            TrainingRegions = Intervals(trainingRegions),
            Model = string.IsNullOrWhiteSpace(modelJson) ? null : EpigeneticsAnalyzer.HmmRatacModel.FromJson(modelJson),
            Emission = emission,
            PrescanCutoff = prescanCutoff,
            OpenRegionMinLength = openRegionMinLength,
            PileupShort = pileupShort,
            RandomSeed = randomSeed,
            DecodingSteps = decodingSteps,
            Blacklist = Intervals(blacklist),
            RemoveDuplicates = removeDuplicates,
            CutoffAnalysisMax = cutoffAnalysisMax,
            CutoffAnalysisSteps = cutoffAnalysisSteps,
            Barcodes = barcodes is null ? null : new HashSet<string>(barcodes),
            MaxCount = maxCount,
        };
        string upperFormat = (format ?? "").ToUpperInvariant();
        bool frag = upperFormat switch
        {
            "BEDPE" or "BAMPE" => false,
            "FRAG" => true,
            _ => throw new ArgumentException("format must be BEDPE, FRAG or BAMPE.", nameof(format)),
        };
        if (upperFormat == "BAMPE" && bamBase64 is null)
            throw new ArgumentException("format BAMPE needs bamBase64 (the BAM file bytes as base64).", nameof(bamBase64));
        if (bamBase64 is not null && upperFormat != "BAMPE")
            throw new ArgumentException("bamBase64 is only used with the format BAMPE.", nameof(bamBase64));
        // BEDPE and BAMPE both give paired-end fragments; FRAG has its own record type
        EpigeneticsAnalyzer.ParsedReads Pairs() => upperFormat == "BAMPE"
            ? EpigeneticsAnalyzer.ParseBamFragments(Convert.FromBase64String(bamBase64!))
            : EpigeneticsAnalyzer.ParseBedpeFragments(fragments);
        if (cutoffAnalysisOnly)
        {
            string report = frag
                ? EpigeneticsAnalyzer.HmmRatacCutoffAnalysis(EpigeneticsAnalyzer.ParseFragFragments(fragments), options)
                : EpigeneticsAnalyzer.HmmRatacCutoffAnalysis(Pairs(), options);
            return new CallHmmRatacResult(report, null, null, 0, null, null, null, null, null, null, null);
        }

        var r = frag
            ? EpigeneticsAnalyzer.CallHmmRatac(EpigeneticsAnalyzer.ParseFragFragments(fragments), options)
            : EpigeneticsAnalyzer.CallHmmRatac(Pairs(), options);
        static List<BedGraphRecordDto> Track(IEnumerable<EpigeneticsAnalyzer.BedGraphRecord> t) => t.Select(b => new BedGraphRecordDto(b.Chromosome, b.Start, b.End, b.Value)).ToList();
        return new CallHmmRatacResult(
            r.CutoffAnalysis, r.FragmentMeans, r.FragmentStandardDeviations, r.FragmentCount, r.Model.ToJson(), r.ModelConverged,
            r.States.Where(s => includeBackgroundStates || s.State != "bg").Select(s => new HmmRatacStateDto(s.Chromosome, s.Start, s.End, s.State)).ToList(),
            r.AccessibleRegions.Select(a => new HmmRatacAccessibleRegionDto(a.Chromosome, a.Start, a.End, a.Summit, a.Score)).ToList(),
            r.ToNarrowPeak(),
            r.TrainingRegions.Select(t => new HmmRatacStateDto(t.Chromosome, t.Start, t.End, "training")).ToList(),
            includeLikelihoods ? new HmmRatacLikelihoodsDto(Track(r.OpenLikelihood), Track(r.NucleosomalLikelihood), Track(r.BackgroundLikelihood)) : null);
    }

    /// <summary>Align bisulfite reads to a reference (Bismark scheme).</summary>
    [McpServerTool(Name = "align_bisulfite_reads", Title = "Epigenetics — Align Bisulfite Reads (Bismark)", ReadOnly = true)]
    [Description("Align single-end bisulfite reads like bismark --bowtie2 (Krueger & Andrews 2011): reads and the reference are converted C->T / G->A in silico, aligned with the library's Bowtie 2 port to the four strands (OT, OB; with library NonDirectional also CTOT, CTOB; Pbat = CTOT/CTOB only) and the unique best hit is kept (Bismark check_results_single_end; defaults --score_min L,0,-0.2, gaps 5+3n, mismatch 6, --ignore-quals; local=true is --local with --score_min G,20,8 and Bismark's local MAPQ table). Returns per read status (Unique / Unaligned / Ambiguous / ContextUnavailable), chromosome, 0-based position, strand, CIGAR, alignment score, second-best score, Bismark MAPQ and the --non_bs_mm count, optionally the --ambig_bam record of ambiguous reads, plus the mapping-report counts and the --un / --ambiguous read routing. Bowtie 2 parameters -L -N -D -R, --rdg and --rfg and --phred64-quals are exposed. The two converted genomes are indexed once and shared by every read (the index is not rebuilt per read).")]
    public static AlignBisulfiteReadsResult AlignBisulfiteReads(
        [Description("Reference chromosomes (unique names)")] IReadOnlyList<BisulfiteChromosomeDto> chromosomes,
        [Description("Single-end reads (name, sequence, optional Phred+33 qualities; Phred+64 with phred64)")] IReadOnlyList<BisulfiteReadInputDto> reads,
        [Description("Library: Directional (default), NonDirectional or Pbat")] string library = "Directional",
        [Description("Bismark --score_min intercept (L,intercept,slope end-to-end; G,intercept,slope local); default 0 end-to-end, 20 local")] double? scoreMinIntercept = null,
        [Description("Bismark --score_min slope; default -0.2 end-to-end (minimum score -0.2 x read length), 8 local (20 + 8 ln length)")] double? scoreMinSlope = null,
        [Description("Bismark --local: soft-clipped local alignment")] bool local = false,
        [Description("Bismark --phred64-quals: the qualities are Phred+64")] bool phred64 = false,
        [Description("Bismark -L: seed length 1..32; default 22 (end-to-end) / 20 (local)")] int? seedLength = null,
        [Description("Bismark -N: seed mismatches 0 or 1; default 0")] int seedMismatches = 0,
        [Description("Bismark -D: consecutive seed extension failures; default 15")] int maxDpFailures = 15,
        [Description("Bismark -R: re-seeding rounds; default 2")] int reseeds = 2,
        [Description("Bismark --rdg open: read gap open penalty; default 5")] int readGapOpen = 5,
        [Description("Bismark --rdg extend; default 3")] int readGapExtend = 3,
        [Description("Bismark --rfg open: reference gap open penalty; default 5")] int referenceGapOpen = 5,
        [Description("Bismark --rfg extend; default 3")] int referenceGapExtend = 3,
        [Description("Return the --ambig_bam record (Bowtie 2 line) of reads ambiguous within one instance")] bool includeAmbiguousRecords = false,
        [Description("Bismark --un: route unaligned (and, without writeAmbiguous, ambiguous) reads to the unmapped list")] bool writeUnmapped = false,
        [Description("Bismark --ambiguous: route ambiguous reads to the ambiguous list")] bool writeAmbiguous = false,
        [Description("Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam")] bool slam = false,
        [Description("Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores")] bool icpc = false)
    {
        var genome = ToGenome(chromosomes, slam);
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, ToReadInputs(reads), ToAlignmentOptions(
            library, scoreMinIntercept, scoreMinSlope, local, phred64, seedLength, seedMismatches, maxDpFailures, reseeds, readGapOpen, readGapExtend, referenceGapOpen, referenceGapExtend, icpc: icpc));
        var routing = EpigeneticsAnalyzer.RouteBisulfiteAlignments(alignments, writeUnmapped, writeAmbiguous);
        return new AlignBisulfiteReadsResult(
            alignments.Select(a => new BisulfiteAlignmentDto(
                a.ReadName, a.Status.ToString(), a.Chromosome,
                a.Strand is null ? null : a.Position, a.Strand is null ? null : a.ReferenceEnd,
                a.Strand?.ToString(), a.Cigar, a.Strand is null ? null : a.Score, a.SecondBestScore, a.Strand is null ? null : a.Mapq,
                a.NonBisulfiteMismatches, includeAmbiguousRecords ? ToDto(a.FirstAmbiguousAlignment) : null)).ToList(),
            ToReportDto(EpigeneticsAnalyzer.SummarizeBisulfiteAlignments(alignments)),
            ToRoutingDto(routing, alignments.Select(a => a.ReadName).ToList()));
    }

    /// <summary>Bismark chain: align bisulfite reads, then call methylation.</summary>
    [McpServerTool(Name = "methylation_from_bisulfite_reads", Title = "Epigenetics — Methylation From Unaligned Bisulfite Reads (Bismark)", ReadOnly = true)]
    [Description("The Bismark chain for single-end reads: align_bisulfite_reads, then methylation_call + methylation extractor on the uniquely aligned reads (per-cytosine methylated / unmethylated calls on both strands, per chromosome, with optional M-bias end trimming and a base-quality filter). Gapped alignments are called on Bismark's read-aligned context; a cytosine whose gapped reads see a different context is reported once per context, as Bismark's context files do. The alignment options of align_bisulfite_reads (local, phred64, -L -N -D -R, gap penalties) apply.")]
    public static MethylationFromBisulfiteReadsResult MethylationFromBisulfiteReads(
        [Description("Reference chromosomes (unique names)")] IReadOnlyList<BisulfiteChromosomeDto> chromosomes,
        [Description("Single-end reads (name, sequence, optional Phred+33 qualities; Phred+64 with phred64)")] IReadOnlyList<BisulfiteReadInputDto> reads,
        [Description("Library: Directional (default), NonDirectional or Pbat")] string library = "Directional",
        [Description("Contexts to report: any of CpG, CHG, CHH (case-insensitive); default [\"CpG\"]")] IReadOnlyList<string>? contexts = null,
        [Description("Bismark --score_min intercept; default 0 end-to-end, 20 local")] double? scoreMinIntercept = null,
        [Description("Bismark --score_min slope; default -0.2 end-to-end, 8 local")] double? scoreMinSlope = null,
        [Description("Bases ignored at the 5' end of every read (Bismark --ignore); default 0")] int ignoreFivePrime = 0,
        [Description("Bases ignored at the 3' end of every read (Bismark --ignore_3prime); default 0")] int ignoreThreePrime = 0,
        [Description("Skip calls of bases with Phred quality below this value (needs qualities on every read); default 0 = off")] int minBaseQuality = 0,
        [Description("Bismark --local")] bool local = false,
        [Description("Bismark --phred64-quals")] bool phred64 = false,
        [Description("Bismark -L; default 22 / 20 local")] int? seedLength = null,
        [Description("Bismark -N; default 0")] int seedMismatches = 0,
        [Description("Bismark -D; default 15")] int maxDpFailures = 15,
        [Description("Bismark -R; default 2")] int reseeds = 2,
        [Description("Bismark --rdg open; default 5")] int readGapOpen = 5,
        [Description("Bismark --rdg extend; default 3")] int readGapExtend = 3,
        [Description("Bismark --rfg open; default 5")] int referenceGapOpen = 5,
        [Description("Bismark --rfg extend; default 3")] int referenceGapExtend = 3,
        [Description("Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam")] bool slam = false,
        [Description("Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores")] bool icpc = false)
    {
        var genome = ToGenome(chromosomes, slam);
        var contextSet = ParseCytosineContexts(contexts is { Count: > 0 } ? contexts : new[] { "CpG" }, nameof(contexts));
        var options = new EpigeneticsAnalyzer.BisulfiteCallingOptions
        {
            IgnoreFivePrime = ignoreFivePrime,
            IgnoreThreePrime = ignoreThreePrime,
            MinBaseQuality = minBaseQuality,
        };

        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReads(genome, ToReadInputs(reads), ToAlignmentOptions(
            library, scoreMinIntercept, scoreMinSlope, local, phred64, seedLength, seedMismatches, maxDpFailures, reseeds, readGapOpen, readGapExtend, referenceGapOpen, referenceGapExtend, icpc: icpc));
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteAlignments(genome, alignments, contextSet, options);
        return new MethylationFromBisulfiteReadsResult(
            sites.Select(kv => new ChromosomeMethylationSitesDto(kv.Key, kv.Value.Select(ToDto).ToList())).ToList(),
            ToReportDto(EpigeneticsAnalyzer.SummarizeBisulfiteAlignments(alignments)));
    }

    /// <summary>Align bisulfite read pairs to a reference (Bismark paired-end).</summary>
    [McpServerTool(Name = "align_bisulfite_read_pairs", Title = "Epigenetics — Align Bisulfite Read Pairs (Bismark -1/-2)", ReadOnly = true)]
    [Description("Align paired-end bisulfite reads like bismark --bowtie2 -1 -2 (v0.24.2): Bowtie 2 in pair mode (--no-mixed --no-discordant --dovetail, -I/-X) on up to four converted instances (directional OT+OB, PBAT CTOT+CTOB, non-directional all four), the pair kept by the best sum of the mates' scores (Bismark check_results_paired_end, equal to the real tool on 359 pairs x 3 library modes) with Bismark's pair MAPQ. Returns per pair status, chromosome, both 0-based positions and CIGARs, both scores, the pair score sum, second-best sum, MAPQ and the --non_bs_mm counts of both mates, optionally the two --ambig_bam records of ambiguous pairs, the mapping report and the --un / --ambiguous routing. Local alignment (--local), --phred64-quals, -L -N -D -R, --rdg and --rfg, -I and -X and --no_dovetail are exposed. The two converted genomes are indexed once and shared by every pair (the index is not rebuilt per pair).")]
    public static AlignBisulfiteReadPairsResult AlignBisulfiteReadPairs(
        [Description("Reference chromosomes (unique names)")] IReadOnlyList<BisulfiteChromosomeDto> chromosomes,
        [Description("Read pairs (name, mate 1 and mate 2 sequences in sequencing orientation, optional qualities)")] IReadOnlyList<BisulfitePairInputDto> pairs,
        [Description("Library: Directional (default), NonDirectional or Pbat")] string library = "Directional",
        [Description("Bismark --score_min intercept; default 0 end-to-end, 20 local")] double? scoreMinIntercept = null,
        [Description("Bismark --score_min slope; default -0.2 end-to-end, 8 local")] double? scoreMinSlope = null,
        [Description("Bismark --local")] bool local = false,
        [Description("Bismark --phred64-quals")] bool phred64 = false,
        [Description("Bismark -I / --minins: minimum fragment length; default 0")] int minFragmentLength = 0,
        [Description("Bismark -X / --maxins: maximum fragment length; default 500 (must stay below the 1000 N spacer between chromosomes)")] int maxFragmentLength = 500,
        [Description("Bismark --no_dovetail turns this off: a mate may extend past the start of the other; default true")] bool dovetail = true,
        [Description("Bismark -L; default 22 / 20 local")] int? seedLength = null,
        [Description("Bismark -N; default 0")] int seedMismatches = 0,
        [Description("Bismark -D; default 15")] int maxDpFailures = 15,
        [Description("Bismark -R; default 2")] int reseeds = 2,
        [Description("Bismark --rdg open; default 5")] int readGapOpen = 5,
        [Description("Bismark --rdg extend; default 3")] int readGapExtend = 3,
        [Description("Bismark --rfg open; default 5")] int referenceGapOpen = 5,
        [Description("Bismark --rfg extend; default 3")] int referenceGapExtend = 3,
        [Description("Return the --ambig_bam records of pairs ambiguous within one instance")] bool includeAmbiguousRecords = false,
        [Description("Bismark --un")] bool writeUnmapped = false,
        [Description("Bismark --ambiguous")] bool writeAmbiguous = false,
        [Description("Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam")] bool slam = false,
        [Description("Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores")] bool icpc = false)
    {
        var genome = ToGenome(chromosomes, slam);
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(genome, ToPairInputs(pairs), ToAlignmentOptions(
            library, scoreMinIntercept, scoreMinSlope, local, phred64, seedLength, seedMismatches, maxDpFailures, reseeds, readGapOpen, readGapExtend, referenceGapOpen, referenceGapExtend,
            minFragmentLength, maxFragmentLength, dovetail, icpc: icpc));
        var routing = EpigeneticsAnalyzer.RouteBisulfitePairAlignments(alignments, writeUnmapped, writeAmbiguous);
        return new AlignBisulfiteReadPairsResult(
            alignments.Select(a =>
            {
                bool placed = a.Strand is not null;
                return new BisulfitePairAlignmentDto(
                    a.PairName, a.Status.ToString(), a.Chromosome, placed ? a.Position1 : null, placed ? a.Position2 : null, placed ? a.ReferenceEnd1 : null, placed ? a.ReferenceEnd2 : null,
                    a.Strand?.ToString(), a.Cigar1, a.Cigar2, placed ? a.Score1 : null, placed ? a.Score2 : null, placed ? a.ScoreSum : null, a.SecondBestScoreSum, placed ? a.Mapq : null,
                    a.NonBisulfiteMismatches1, a.NonBisulfiteMismatches2, includeAmbiguousRecords ? ToDto(a.FirstAmbiguousAlignment) : null);
            }).ToList(),
            ToReportDto(EpigeneticsAnalyzer.SummarizeBisulfitePairAlignments(alignments)),
            ToRoutingDto(routing, alignments.Select(a => a.PairName).ToList()));
    }

    /// <summary>Bismark chain for pairs: align bisulfite read pairs, then call methylation (bismark_methylation_extractor -p).</summary>
    [McpServerTool(Name = "methylation_from_bisulfite_read_pairs", Title = "Epigenetics — Methylation From Unaligned Bisulfite Read Pairs (Bismark)", ReadOnly = true)]
    [Description("The Bismark chain for paired-end reads: align_bisulfite_read_pairs, then the methylation extractor in paired mode on the uniquely aligned pairs (per-cytosine calls per chromosome; the overlap of the mates is counted once unless includeOverlap, as bismark_methylation_extractor -p; gapped mates included, 0 differences from the real extractor on 359 pairs; per-mate 5'/3' trimming and a base-quality filter). The alignment options of align_bisulfite_read_pairs apply.")]
    public static MethylationFromBisulfiteReadsResult MethylationFromBisulfiteReadPairs(
        [Description("Reference chromosomes (unique names)")] IReadOnlyList<BisulfiteChromosomeDto> chromosomes,
        [Description("Read pairs (name, mate 1 and mate 2 sequences, optional qualities)")] IReadOnlyList<BisulfitePairInputDto> pairs,
        [Description("Library: Directional (default), NonDirectional or Pbat")] string library = "Directional",
        [Description("Contexts to report: any of CpG, CHG, CHH; default [\"CpG\"]")] IReadOnlyList<string>? contexts = null,
        [Description("Bismark --score_min intercept; default 0 end-to-end, 20 local")] double? scoreMinIntercept = null,
        [Description("Bismark --score_min slope; default -0.2 end-to-end, 8 local")] double? scoreMinSlope = null,
        [Description("Bases ignored at the 5' end of mate 1 (--ignore); default 0")] int ignoreFivePrime = 0,
        [Description("Bases ignored at the 3' end of mate 1 (--ignore_3prime); default 0")] int ignoreThreePrime = 0,
        [Description("Bases ignored at the 5' end of mate 2 (--ignore_r2); default 0")] int ignoreFivePrimeRead2 = 0,
        [Description("Bases ignored at the 3' end of mate 2 (--ignore_3prime_r2); default 0")] int ignoreThreePrimeRead2 = 0,
        [Description("Count the bases of the overlap of the mates twice (--include_overlap); default false")] bool includeOverlap = false,
        [Description("Skip calls of bases with Phred quality below this value; default 0 = off")] int minBaseQuality = 0,
        [Description("Bismark --local")] bool local = false,
        [Description("Bismark --phred64-quals")] bool phred64 = false,
        [Description("Bismark -I; default 0")] int minFragmentLength = 0,
        [Description("Bismark -X; default 500")] int maxFragmentLength = 500,
        [Description("Dovetail pairs allowed (Bismark default); false = --no_dovetail")] bool dovetail = true,
        [Description("Bismark -L; default 22 / 20 local")] int? seedLength = null,
        [Description("Bismark -N; default 0")] int seedMismatches = 0,
        [Description("Bismark -D; default 15")] int maxDpFailures = 15,
        [Description("Bismark -R; default 2")] int reseeds = 2,
        [Description("Bismark --rdg open; default 5")] int readGapOpen = 5,
        [Description("Bismark --rdg extend; default 3")] int readGapExtend = 3,
        [Description("Bismark --rfg open; default 5")] int referenceGapOpen = 5,
        [Description("Bismark --rfg extend; default 3")] int referenceGapExtend = 3,
        [Description("Bismark --slam (SLAM-seq): the reference and reads are converted T->C / A->G instead of C->T / G->A and the methylation call counts T that stayed T (z) and T read as C (Z); the genome must be one prepared with --slam")] bool slam = false,
        [Description("Bismark --icpc: truncate read identifiers at the first space or tab instead of replacing spaces and tabs by underscores")] bool icpc = false)
    {
        var genome = ToGenome(chromosomes, slam);
        var contextSet = ParseCytosineContexts(contexts is { Count: > 0 } ? contexts : new[] { "CpG" }, nameof(contexts));
        var options = new EpigeneticsAnalyzer.BisulfiteCallingOptions
        {
            IgnoreFivePrime = ignoreFivePrime,
            IgnoreThreePrime = ignoreThreePrime,
            IgnoreFivePrimeRead2 = ignoreFivePrimeRead2,
            IgnoreThreePrimeRead2 = ignoreThreePrimeRead2,
            IncludeOverlap = includeOverlap,
            MinBaseQuality = minBaseQuality,
        };
        var alignments = EpigeneticsAnalyzer.AlignBisulfiteReadPairs(genome, ToPairInputs(pairs), ToAlignmentOptions(
            library, scoreMinIntercept, scoreMinSlope, local, phred64, seedLength, seedMismatches, maxDpFailures, reseeds, readGapOpen, readGapExtend, referenceGapOpen, referenceGapExtend,
            minFragmentLength, maxFragmentLength, dovetail, icpc: icpc));
        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairAlignments(genome, alignments, contextSet, options);
        return new MethylationFromBisulfiteReadsResult(
            sites.Select(kv => new ChromosomeMethylationSitesDto(kv.Key, kv.Value.Select(ToDto).ToList())).ToList(),
            ToReportDto(EpigeneticsAnalyzer.SummarizeBisulfitePairAlignments(alignments)));
    }

    private static EpigeneticsAnalyzer.BisulfiteGenome ToGenome(IReadOnlyList<BisulfiteChromosomeDto> chromosomes, bool slam = false)
    {
        if (chromosomes is not { Count: > 0 })
            throw new ArgumentException("Give at least one reference chromosome", nameof(chromosomes));
        return new EpigeneticsAnalyzer.BisulfiteGenome(chromosomes.Select(c => new KeyValuePair<string, string>(c.Name, c.Sequence)), slam: slam);
    }

    private static List<EpigeneticsAnalyzer.BisulfiteReadInput> ToReadInputs(IReadOnlyList<BisulfiteReadInputDto> reads)
    {
        ArgumentNullException.ThrowIfNull(reads);
        return reads.Select(r => new EpigeneticsAnalyzer.BisulfiteReadInput(r.Name, r.Sequence, r.Qualities)).ToList();
    }

    private static List<EpigeneticsAnalyzer.BisulfitePairInput> ToPairInputs(IReadOnlyList<BisulfitePairInputDto> pairs)
    {
        ArgumentNullException.ThrowIfNull(pairs);
        return pairs.Select(p => new EpigeneticsAnalyzer.BisulfitePairInput(p.Name, p.Sequence1, p.Sequence2, p.Qualities1, p.Qualities2)).ToList();
    }

    private static EpigeneticsAnalyzer.BisulfiteAlignmentOptions ToAlignmentOptions(
        string library, double? intercept, double? slope, bool local, bool phred64, int? seedLength, int seedMismatches, int maxDpFailures, int reseeds,
        int readGapOpen, int readGapExtend, int referenceGapOpen, int referenceGapExtend, int minFragmentLength = 0, int maxFragmentLength = 500, bool dovetail = true, bool icpc = false)
    {
        if (intercept is { } i && !double.IsFinite(i) || slope is { } s && !double.IsFinite(s))
            throw new ArgumentException("The score_min intercept and slope must be finite numbers", nameof(intercept));
        return new EpigeneticsAnalyzer.BisulfiteAlignmentOptions
        {
            Library = ParseDmrChoice(library, nameof(library),
                ("Directional", EpigeneticsAnalyzer.BisulfiteLibrary.Directional),
                ("NonDirectional", EpigeneticsAnalyzer.BisulfiteLibrary.NonDirectional),
                ("Pbat", EpigeneticsAnalyzer.BisulfiteLibrary.Pbat)),
            Local = local,
            // Bismark's defaults for the mode: L,0,-0.2 end-to-end, G,20,8 local; either number may be overridden alone.
            ScoreMin = ScoreMinFunction(local, intercept, slope),
            QualityEncoding = phred64 ? EpigeneticsAnalyzer.BisulfiteQualityEncoding.Phred64 : EpigeneticsAnalyzer.BisulfiteQualityEncoding.Phred33,
            Search = new Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2SearchOptions
            {
                SeedLength = seedLength,
                SeedMismatches = seedMismatches,
                FailStreak = maxDpFailures,
                Rounds = reseeds,
            },
            ReadGap = (readGapOpen, readGapExtend),
            ReferenceGap = (referenceGapOpen, referenceGapExtend),
            MinFragmentLength = minFragmentLength,
            MaxFragmentLength = maxFragmentLength,
            Dovetail = dovetail,
            Icpc = icpc,
        };
    }

    private static Seqeron.Genomics.Alignment.SequenceAssembler.BowtieFunction? ScoreMinFunction(bool local, double? intercept, double? slope)
    {
        if (intercept is null && slope is null)
            return null;
        return local
            ? new Seqeron.Genomics.Alignment.SequenceAssembler.BowtieFunction('G', intercept ?? 20, slope ?? 8)
            : new Seqeron.Genomics.Alignment.SequenceAssembler.BowtieFunction('L', intercept ?? 0, slope ?? -0.2);
    }

    private static BisulfiteAmbiguousRecordDto? ToDto(EpigeneticsAnalyzer.BisulfiteAmbiguousRecord? r)
    {
        if (r is null)
            return null;
        return new BisulfiteAmbiguousRecordDto(r.Chromosome, ToDto(r.Mate1), r.Mate2 is null ? null : ToDto(r.Mate2));
    }

    private static BisulfiteBowtieRecordDto ToDto(EpigeneticsAnalyzer.BisulfiteBowtieRecord r) =>
        new(r.Flag, r.Position, r.Mapq, r.Cigar, r.TemplateLength, r.Sequence, r.Qualities, r.Score, r.SecondBestScore);

    private static BisulfiteRoutingDto ToRoutingDto(EpigeneticsAnalyzer.BisulfiteReadRouting r, IReadOnlyList<string> names) =>
        new(r.Unmapped.Select(i => names[i]).ToList(), r.Ambiguous.Select(i => names[i]).ToList());

    private static BisulfiteAlignmentReportDto ToReportDto(EpigeneticsAnalyzer.BisulfiteAlignmentReport r) =>
        new(r.Sequences, r.UniqueBest, r.Unaligned, r.Ambiguous, r.ContextUnavailable, r.PerStrand[0], r.PerStrand[1], r.PerStrand[2], r.PerStrand[3]);

    private static EpigeneticsAnalyzer.ReadInterval ToInterval(ReadIntervalDto r) =>
        new(r.Chromosome, r.Start, r.End, r.ReverseStrand);

    private static EpigeneticsAnalyzer.BisulfiteRead ToRead(BisulfiteReadDto r) =>
        new(r.ReadSequence, r.StartPosition, r.ReverseStrand) { ComplementaryStrand = r.ComplementaryStrand, Qualities = r.Qualities, Cigar = r.Cigar };

    private static EpigeneticsAnalyzer.BisulfiteReadPair ToReadPair(BisulfiteReadPairDto p) =>
        new(ToRead(p.Read1), ToRead(p.Read2));

    // Exactly one of the single-end reads and the read pairs must be given; true for pairs.
    private static bool IsPaired(IReadOnlyList<BisulfiteReadDto>? reads, IReadOnlyList<BisulfiteReadPairDto>? pairs)
    {
        bool single = reads is { Count: > 0 };
        bool paired = pairs is { Count: > 0 };
        if (single == paired)
            throw new ArgumentException("Give either bisulfiteReads or readPairs (non-empty)", nameof(reads));
        return paired;
    }
}
