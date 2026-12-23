using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;
using CountModel = Seqeron.Genomics.Annotation.TranscriptomeAnalyzer.CountModel;
using CountModelContrast = Seqeron.Genomics.Annotation.TranscriptomeAnalyzer.CountModelContrast;
using CountModelDesign = Seqeron.Genomics.Annotation.TranscriptomeAnalyzer.CountModelDesign;
using CountModelVariable = Seqeron.Genomics.Annotation.TranscriptomeAnalyzer.CountModelVariable;
using CountNormalization = Seqeron.Genomics.Annotation.TranscriptomeAnalyzer.CountNormalization;

namespace Seqeron.Mcp.Annotation.Tools;

// Count models, normalisation factors, gene set enrichment and splicing tests over TranscriptomeAnalyzer.
public partial class AnnotationTools
{
    #region Normalisation factors

    /// <summary>Median-of-ratios size factors.</summary>
    [McpServerTool(Name = "calculate_size_factors", Title = "Transcriptome — Size Factors", ReadOnly = true)]
    [Description("Size factor of every sample by the median-of-ratios method (Anders & Huber 2010; DESeq2). Divide the counts of a sample by its factor. By default only genes with reads in every sample are used; for sparse data (metagenomes, single cells) use method 'poscounts'.")]
    public static CalculateSizeFactorsResult CalculateSizeFactors(
        [Description("Raw counts, one list per sample, genes in the same order")] IReadOnlyList<IReadOnlyList<double>> samples,
        [Description("'medianOfRatios' (genes with reads in every sample) or 'poscounts' (all genes, geometric means of the positive counts; DESeq2)")] string method = "medianOfRatios") =>
        new(TranscriptomeAnalyzer.CalculateSizeFactors(samples, ToSizeFactorMethod(method)));

    /// <summary>TMM normalisation factors.</summary>
    [McpServerTool(Name = "calculate_tmm_factors", Title = "Transcriptome — TMM Factors", ReadOnly = true)]
    [Description("Normalisation factor of every sample by the trimmed mean of M-values (Robinson & Oshlack 2010; edgeR calcNormFactors). The effective library size of a sample is its number of reads times its factor; the factors do not contain the sequencing depth.")]
    public static CalculateTmmFactorsResult CalculateTmmFactors(
        [Description("Raw counts, one list per sample, genes in the same order")] IReadOnlyList<IReadOnlyList<double>> samples,
        [Description("Index of the sample the others are compared with; chosen by the upper quartile when omitted")] int? referenceSample = null,
        [Description("Fraction of the genes left out at each end of the log ratios, in [0, 0.5)")] double logRatioTrim = 0.3,
        [Description("Fraction of the genes left out at each end of the mean expression, in [0, 0.5)")] double sumTrim = 0.05) =>
        new(TranscriptomeAnalyzer.CalculateTmmFactors(samples, referenceSample, logRatioTrim, sumTrim));

    #endregion

    #region Count model

    /// <summary>Wald test of a contrast of a negative binomial count model.</summary>
    [McpServerTool(Name = "count_model_wald_test", Title = "Transcriptome — Count Model Wald Test", ReadOnly = true)]
    [Description("Differential expression from raw read counts with any design (covariates, more than two groups, custom matrix): negative binomial model as in DESeq2 and the Wald test of one contrast. For two groups without covariates use differential_expression with method 'negative-binomial'.")]
    public static CountModelWaldTestResult CountModelWaldTest(
        [Description("Raw (not normalised) read counts per gene, in the order of the samples of the design; optionally weights (of every count in the likelihood) and normalizationFactors (per sample, instead of size factors) for all genes")] IReadOnlyList<GeneCountsInputDto> genes,
        [Description("Design: { variables: [{ name, levels, reference? } | { name, values }] } for an additive model with intercept, or { coefficientNames, matrix } with a row per sample")] CountModelDesignDto design,
        [Description("What to test: { factor, numerator, denominator } for two levels, { coefficient } for one coefficient, or { weights } for any combination")] CountModelContrastDto contrast,
        [Description("Significance threshold of the adjusted p-value; also the target of the independent filtering")] double alpha = 0.05,
        [Description("Threshold of |log2 fold change|: a filter on the estimates, or part of the tested hypothesis, see alternative")] double log2FoldChangeThreshold = 0,
        [Description("Leave genes with low mean counts out of the multiple-testing correction where that gives more significant genes")] bool independentFiltering = true,
        [Description("Detect count outliers by Cook's distance (groups of three or more replicates)")] bool handleOutliers = true,
        [Description("What a significant test shows about the log2 fold change b and the threshold: 'notZero' (b differs from 0; the threshold only filters), 'greaterAbs' (|b| above it), 'lessAbs' (|b| below it), 'greater' (b above it) or 'less' (b below minus the threshold); DESeq2 altHypothesis")] string alternative = "notZero",
        [Description("Estimation of the size factors: 'medianOfRatios' (genes with reads in every sample) or 'poscounts' (sparse data)")] string sizeFactorMethod = "medianOfRatios",
        [Description("Known size factor of every sample, used instead of estimated ones")] IReadOnlyList<double>? sizeFactors = null)
    {
        ArgumentNullException.ThrowIfNull(contrast);
        var foldChangeAlternative = ToFoldChangeAlternative(alternative);
        CountModel model = FitCountModel(genes, design, handleOutliers, sizeFactorMethod, sizeFactors);
        return new CountModelWaldTestResult(
            model.Design.CoefficientNames,
            model.WaldTest(ToContrast(contrast, model.Design), alpha, log2FoldChangeThreshold, independentFiltering, foldChangeAlternative)
                .Select(r => new CountWaldTestDto(r.GeneId, r.BaseMean, r.Log2FoldChange, r.StandardError, r.Dispersion,
                    r.PValue, r.AdjustedPValue, r.IsSignificant, r.Regulation)).ToList());
    }

    /// <summary>Likelihood-ratio test of a negative binomial count model against a reduced one.</summary>
    [McpServerTool(Name = "count_model_likelihood_ratio_test", Title = "Transcriptome — Count Model Likelihood-Ratio Test", ReadOnly = true)]
    [Description("Test all coefficients that a reduced design leaves out at once, for example any difference between more than two groups or over time: likelihood-ratio test of the negative binomial model of raw read counts (DESeq2 nbinomLRT).")]
    public static CountModelLikelihoodRatioTestResult CountModelLikelihoodRatioTest(
        [Description("Raw (not normalised) read counts per gene, in the order of the samples of the design; optionally weights (of every count in the likelihood) and normalizationFactors (per sample, instead of size factors) for all genes")] IReadOnlyList<GeneCountsInputDto> genes,
        [Description("Full design: { variables: [{ name, levels, reference? } | { name, values }] } for an additive model with intercept, or { coefficientNames, matrix } with a row per sample")] CountModelDesignDto design,
        [Description("Reduced design in the same form, usually the full one without the tested variables; the intercept alone when omitted")] CountModelDesignDto? reducedDesign = null,
        [Description("Significance threshold of the adjusted p-value; also the target of the independent filtering")] double alpha = 0.05,
        [Description("Leave genes with low mean counts out of the multiple-testing correction where that gives more significant genes")] bool independentFiltering = true,
        [Description("Detect count outliers by Cook's distance (groups of three or more replicates)")] bool handleOutliers = true,
        [Description("Estimation of the size factors: 'medianOfRatios' (genes with reads in every sample) or 'poscounts' (sparse data)")] string sizeFactorMethod = "medianOfRatios",
        [Description("Known size factor of every sample, used instead of estimated ones")] IReadOnlyList<double>? sizeFactors = null)
    {
        CountModel model = FitCountModel(genes, design, handleOutliers, sizeFactorMethod, sizeFactors);
        CountModelDesign reduced = reducedDesign is null
            ? CountModelDesign.InterceptOnly(model.Design.SampleCount)
            : ToDesign(reducedDesign, model.Design.SampleCount);
        return new CountModelLikelihoodRatioTestResult(
            model.Design.CoefficientNames,
            reduced.CoefficientNames,
            model.LikelihoodRatioTest(reduced, alpha, independentFiltering)
                .Select(r => new CountLikelihoodRatioDto(
                    r.GeneId, r.BaseMean, r.Dispersion, r.Statistic, r.PValue, r.AdjustedPValue, r.IsSignificant)).ToList());
    }

    /// <summary>Shrinks the fold changes of one coefficient or contrast of a negative binomial count model.</summary>
    [McpServerTool(Name = "count_model_shrink_fold_changes", Title = "Transcriptome — Shrink Fold Changes", ReadOnly = true)]
    [Description("Shrink the log2 fold changes of one coefficient or contrast of a count model towards 0, strongly where the counts carry little information, for ranking and plots. Also gives false sign rates and s-values. Tests are done by count_model_wald_test.")]
    public static CountModelShrinkFoldChangesResult CountModelShrinkFoldChanges(
        [Description("Raw (not normalised) read counts per gene, in the order of the samples of the design; optionally weights (of every count in the likelihood) and normalizationFactors (per sample, instead of size factors) for all genes")] IReadOnlyList<GeneCountsInputDto> genes,
        [Description("Design: { variables: [{ name, levels, reference? } | { name, values }] } for an additive model with intercept, or { coefficientNames, matrix } with a row per sample")] CountModelDesignDto design,
        [Description("Coefficient to shrink; factor coefficients are named name_level_vs_reference. Give either this or contrast")] string? coefficient = null,
        [Description("'cauchy' (apeglm, Zhu et al. 2019; keeps large fold changes) or 'normal' (Love et al. 2014)")] string prior = "cauchy",
        [Description("Detect count outliers by Cook's distance (groups of three or more replicates)")] bool handleOutliers = true,
        [Description("Estimation of the size factors: 'medianOfRatios' (genes with reads in every sample) or 'poscounts' (sparse data)")] string sizeFactorMethod = "medianOfRatios",
        [Description("Known size factor of every sample, used instead of estimated ones")] IReadOnlyList<double>? sizeFactors = null,
        [Description("Shrink this contrast instead of a coefficient: { factor, numerator, denominator } for two levels, { coefficient }, or { weights } for any combination")] CountModelContrastDto? contrast = null)
    {
        var foldChangePrior = prior switch
        {
            "cauchy" => TranscriptomeAnalyzer.FoldChangePrior.Cauchy,
            "normal" => TranscriptomeAnalyzer.FoldChangePrior.Normal,
            _ => throw new ArgumentException($"Unknown prior '{prior}'; use 'cauchy' or 'normal'.", nameof(prior)),
        };
        if (coefficient is null == contrast is null)
            throw new ArgumentException("Either coefficient or contrast is needed.", nameof(coefficient));
        CountModel model = FitCountModel(genes, design, handleOutliers, sizeFactorMethod, sizeFactors);
        var shrinkage = model.ShrinkFoldChanges(
            contrast is null ? model.Design.Contrast(coefficient!) : ToContrast(contrast, model.Design), foldChangePrior);
        return new CountModelShrinkFoldChangesResult(
            shrinkage.PriorScale,
            shrinkage.Genes.Select(g => new ShrunkenFoldChangeDto(
                g.GeneId, g.Log2FoldChange, g.PosteriorDeviation, g.FalseSignRate, g.SValue)).ToList());
    }

    private static TranscriptomeAnalyzer.FoldChangeAlternative ToFoldChangeAlternative(string alternative) => alternative switch
    {
        "notZero" => TranscriptomeAnalyzer.FoldChangeAlternative.NotZero,
        "greaterAbs" => TranscriptomeAnalyzer.FoldChangeAlternative.GreaterAbsolute,
        "lessAbs" => TranscriptomeAnalyzer.FoldChangeAlternative.LessAbsolute,
        "greater" => TranscriptomeAnalyzer.FoldChangeAlternative.Greater,
        "less" => TranscriptomeAnalyzer.FoldChangeAlternative.Less,
        _ => throw new ArgumentException(
            $"Unknown alternative '{alternative}'; use 'notZero', 'greaterAbs', 'lessAbs', 'greater' or 'less'.", nameof(alternative)),
    };

    private static TranscriptomeAnalyzer.SizeFactorMethod ToSizeFactorMethod(string method) => method switch
    {
        "medianOfRatios" => TranscriptomeAnalyzer.SizeFactorMethod.MedianOfRatios,
        "poscounts" => TranscriptomeAnalyzer.SizeFactorMethod.PositiveCounts,
        _ => throw new ArgumentException($"Unknown size-factor method '{method}'; use 'medianOfRatios' or 'poscounts'.", nameof(method)),
    };

    private static CountNormalization ToNormalization(string sizeFactorMethod, IReadOnlyList<double>? sizeFactors)
    {
        var method = ToSizeFactorMethod(sizeFactorMethod);
        if (sizeFactors is not null) return CountNormalization.FromSizeFactors(sizeFactors);
        return method == TranscriptomeAnalyzer.SizeFactorMethod.PositiveCounts
            ? CountNormalization.PositiveCounts
            : CountNormalization.MedianOfRatios;
    }

    private static CountModel FitCountModel(
        IReadOnlyList<GeneCountsInputDto> genes, CountModelDesignDto design, bool handleOutliers,
        string sizeFactorMethod, IReadOnlyList<double>? sizeFactors)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(design);
        if (genes.Count == 0)
            throw new ArgumentException("genes cannot be empty.", nameof(genes));

        CountNormalization normalization = ToNormalization(sizeFactorMethod, sizeFactors);
        if (OfAllGenes(genes, g => g.NormalizationFactors, "normalizationFactors") is { } geneFactors)
        {
            if (sizeFactors is not null)
                throw new ArgumentException("Give either sizeFactors or the normalizationFactors of the genes.", nameof(sizeFactors));
            normalization = CountNormalization.FromGeneFactors(geneFactors);
        }

        return TranscriptomeAnalyzer.FitCountModel(
            genes.Select(g => (g.GeneId, g.Counts)), ToDesign(design, genes[0].Counts.Count), handleOutliers, normalization,
            OfAllGenes(genes, g => g.Weights, "weights"));
    }

    // Null when no gene has the values.
    private static List<IReadOnlyList<double>>? OfAllGenes(
        IReadOnlyList<GeneCountsInputDto> genes, Func<GeneCountsInputDto, IReadOnlyList<double>?> values, string name)
    {
        var given = genes.Select(values).OfType<IReadOnlyList<double>>().ToList();
        if (given.Count == 0) return null;
        return given.Count == genes.Count
            ? given
            : throw new ArgumentException($"Either all genes need {name} or none.", nameof(genes));
    }

    private static CountModelDesign ToDesign(CountModelDesignDto design, int sampleCount)
    {
        if (design.Matrix is null)
        {
            if (design.CoefficientNames is not null || design.Variables is null)
                throw new ArgumentException("A design needs either variables or coefficientNames and matrix.", nameof(design));
            return design.Variables.Count == 0
                ? CountModelDesign.InterceptOnly(sampleCount)
                : CountModelDesign.Create(design.Variables.Select(ToVariable).ToArray());
        }

        if (design.Variables is not null || design.CoefficientNames is null)
            throw new ArgumentException("A design matrix needs coefficientNames and no variables.", nameof(design));
        var matrix = new double[design.Matrix.Count, design.CoefficientNames.Count];
        for (int j = 0; j < design.Matrix.Count; j++)
        {
            if (design.Matrix[j].Count != design.CoefficientNames.Count)
                throw new ArgumentException("Every row of the design matrix needs a value for every coefficient.", nameof(design));
            for (int i = 0; i < design.CoefficientNames.Count; i++) matrix[j, i] = design.Matrix[j][i];
        }

        return CountModelDesign.FromMatrix(design.CoefficientNames, matrix);
    }

    private static CountModelVariable ToVariable(CountModelVariableDto variable) => variable switch
    {
        { Levels: { } levels, Values: null } => CountModelVariable.Factor(variable.Name, levels, variable.Reference),
        { Levels: null, Values: { } values, Reference: null } => CountModelVariable.Covariate(variable.Name, values),
        _ => throw new ArgumentException($"Variable '{variable.Name}' needs either levels (with an optional reference) or values."),
    };

    private static CountModelContrast ToContrast(CountModelContrastDto contrast, CountModelDesign design) => contrast switch
    {
        { Factor: { } factor, Numerator: { } numerator, Denominator: { } denominator, Coefficient: null, Weights: null } =>
            design.Contrast(factor, numerator, denominator),
        { Factor: null, Numerator: null, Denominator: null, Coefficient: { } coefficient, Weights: null } => design.Contrast(coefficient),
        { Factor: null, Numerator: null, Denominator: null, Coefficient: null, Weights: { } weights } => design.Contrast(weights),
        _ => throw new ArgumentException(
            "A contrast needs exactly one of: factor with numerator and denominator, coefficient, weights.", nameof(contrast)),
    };

    #endregion

    /// <summary>Pre-ranked gene set enrichment analysis of many gene sets.</summary>
    [McpServerTool(Name = "gene_set_enrichment_analysis", Title = "Transcriptome — Gene Set Enrichment Analysis", ReadOnly = true)]
    [Description("Pre-ranked GSEA of many gene sets (Subramanian et al. 2005): enrichment score, normalised score, gene-permutation p-value with Benjamini-Hochberg adjustment, GSEA FDR q-value over all sets, and leading edge. For the score of a single set use enrichment_score.")]
    public static GeneSetEnrichmentAnalysisResult GeneSetEnrichmentAnalysis(
        [Description("All genes with their ranking metric (e.g. log2 fold change), in any order")] IReadOnlyList<RankedGeneInputDto> genes,
        [Description("Gene sets")] IReadOnlyList<PathwayInputDto> geneSets,
        [Description("Exponent of the ranking metric (1 = GSEA default, 0 = unweighted)")] double weight = 1.0,
        [Description("Number of gene permutations")] int permutations = 1000,
        [Description("Sets with fewer genes in the list are skipped")] int minSize = 15,
        [Description("Sets with more genes in the list are skipped")] int maxSize = 500,
        [Description("Random seed of the permutations")] int seed = 1)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(geneSets);
        return new GeneSetEnrichmentAnalysisResult(TranscriptomeAnalyzer.PerformGeneSetEnrichmentAnalysis(
                genes.Select(g => (g.GeneId, g.Metric)),
                geneSets.Select(s => (s.PathwayId, s.PathwayName, (IReadOnlySet<string>)new HashSet<string>(s.Genes))),
                weight, permutations, minSize, maxSize, seed)
            .Select(r => new GeneSetEnrichmentDto(r.GeneSetId, r.GeneSetName, r.Size, r.EnrichmentScore,
                r.NormalizedEnrichmentScore, r.PValue, r.AdjustedPValue, r.FdrQValue, r.LeadingEdge)).ToList());
    }

    #region Splicing events and isoform usage

    /// <summary>Finds local alternative-splicing events from annotated isoforms.</summary>
    [McpServerTool(Name = "find_alternative_splicing_events", Title = "Transcriptome — Find Alternative Splicing Events", ReadOnly = true)]
    [Description("Find the local alternative-splicing events of annotated isoforms by the definitions of SUPPA (skipped exon, retained intron, alternative 5'/3' splice site, mutually exclusive exons, alternative first/last exon) and the PSI of each from the isoform expression. Splice sites in a sequence are predicted by detect_alternative_splicing.")]
    public static FindAlternativeSplicingEventsResult FindAlternativeSplicingEvents(
        [Description("Isoforms: { transcriptId, geneId, exons: [{ start, end }], strand ('+' or '-'), sequenceName, expression }; exons are inclusive, on the forward axis")] IReadOnlyList<AnnotatedIsoformInputDto> isoforms,
        [Description("'Strict': all flanking splice sites are shared by the two forms (SUPPA S); 'Variable': the sites around the variable part may differ by boundaryTolerance (SUPPA V)")] string boundary = "Strict",
        [Description("Largest distance in bases of flanking sites that count as the same, for 'Variable'")] int boundaryTolerance = 10)
    {
        ArgumentNullException.ThrowIfNull(isoforms);
        if (!TryParseEnum<TranscriptomeAnalyzer.SplicingBoundary>(boundary, out var boundaryKind))
            throw new ArgumentException($"Unknown boundary '{boundary}'; use 'Strict' or 'Variable'.", nameof(boundary));

        var input = isoforms.Select(i => ToIsoform(i.TranscriptId, i.GeneId, i.Expression, i.Exons) with
        {
            Strand = i.Strand is { Length: 1 }
                ? i.Strand[0]
                : throw new ArgumentException($"Transcript '{i.TranscriptId}' has strand '{i.Strand}'; use '+' or '-'."),
            SequenceName = i.SequenceName,
        });
        return new FindAlternativeSplicingEventsResult(TranscriptomeAnalyzer
            .FindAlternativeSplicingEvents(input, boundaryKind, boundaryTolerance)
            .Select(e => new LocalSplicingEventDto(e.EventId, e.GeneId, e.Type.ToString(), e.Strand.ToString(), e.Start, e.End,
                e.InclusionTranscripts, e.ExclusionTranscripts, e.InclusionLevel)).ToList());
    }

    /// <summary>PSI of splicing events in several samples.</summary>
    [McpServerTool(Name = "calculate_event_psi", Title = "Transcriptome — Event PSI per Sample", ReadOnly = true)]
    [Description("PSI and total expression of splicing events in every sample from transcript expression (SUPPA psiPerEvent): the input of test_differential_splicing. PSI is \"NaN\" when no transcript of the event is expressed, both values when a transcript is missing from the sample.")]
    public static CalculateEventPsiResult CalculateEventPsi(
        [Description("Events with their inclusionTranscripts and exclusionTranscripts, from find_alternative_splicing_events")] IReadOnlyList<SplicingEventTranscriptsInputDto> events,
        [Description("Per sample, the expression (e.g. TPM) by transcript id, e.g. [{ \"TX1\": 3.2, \"TX2\": 0 }]")] IReadOnlyList<Dictionary<string, double>> samples)
    {
        ArgumentNullException.ThrowIfNull(events);
        ArgumentNullException.ThrowIfNull(samples);
        return new CalculateEventPsiResult(events.Select(e =>
        {
            var splicingEvent = new TranscriptomeAnalyzer.AlternativeSplicingEvent(
                e.EventId, "", default, '+', 0, 0, e.InclusionTranscripts, e.ExclusionTranscripts, double.NaN);
            var values = samples.Select(s => TranscriptomeAnalyzer.CalculateEventPSI(splicingEvent, s)).ToList();
            return new EventPsiDto(e.EventId, values.ConvertAll(v => v.PSI), values.ConvertAll(v => v.TotalExpression));
        }).ToList());
    }

    /// <summary>Empirical test of differential splicing between two conditions.</summary>
    [McpServerTool(Name = "test_differential_splicing", Title = "Transcriptome — Test Differential Splicing (Empirical)", ReadOnly = true)]
    [Description("Test splicing events for a difference in PSI between two conditions with replicates (SUPPA2 diffSplice, empirical method): each difference is compared with those between replicates at similar expression. Needs many events and at least two replicates in one condition; pass all events, not a selection.")]
    public static TestDifferentialSplicingResult TestDifferentialSplicing(
        [Description("Per event, PSI and total expression in every replicate of the two conditions (from calculate_event_psi); \"NaN\" marks a missing value")] IReadOnlyList<SplicingReplicatesInputDto> events,
        [Description("Events with a smaller |delta-PSI| get p = 1")] double minimumDeltaPsi = 0,
        [Description("Number of replicate differences of similar expression an event is compared with")] int window = 1000)
    {
        ArgumentNullException.ThrowIfNull(events);
        return new TestDifferentialSplicingResult(TranscriptomeAnalyzer.TestDifferentialSplicing(
                events.Select(e => (e.EventId, e.Psi1, e.Expression1, e.Psi2, e.Expression2)), minimumDeltaPsi, window)
            .Select(r => new DifferentialSplicingTestDto(r.EventId, r.DeltaPSI, r.MeanLog10Expression, r.PValue, r.AdjustedPValue))
            .ToList());
    }

    /// <summary>Rank test of differential splicing between two conditions.</summary>
    [McpServerTool(Name = "test_differential_splicing_by_rank", Title = "Transcriptome — Test Differential Splicing (Rank)", ReadOnly = true)]
    [Description("Test every splicing event on its own for a difference in PSI between two conditions: Mann-Whitney U test, or Wilcoxon signed-rank test for paired replicates (SUPPA2 diffSplice, classical method). Needs many replicates: with 3 against 3 the smallest p-value is 0.1.")]
    public static TestDifferentialSplicingByRankResult TestDifferentialSplicingByRank(
        [Description("Per event, the PSI (0..1) in every replicate of the two conditions; \"NaN\" marks a missing value")] IReadOnlyList<PsiReplicatesInputDto> events,
        [Description("Replicate k of condition 1 and replicate k of condition 2 belong together")] bool paired = false,
        [Description("Delta-PSI from medians instead of means")] bool useMedian = false,
        [Description("Largest fraction of missing values allowed in a condition; events with more are not tested")] double maximumMissingFraction = 0)
    {
        ArgumentNullException.ThrowIfNull(events);
        return new TestDifferentialSplicingByRankResult(TranscriptomeAnalyzer.TestDifferentialSplicingByRank(
                events.Select(e => (e.EventId, e.Psi1, e.Psi2)), paired, useMedian, maximumMissingFraction)
            .Select(r => new SplicingRankTestDto(r.EventId, r.DeltaPSI, r.PValue, r.AdjustedPValue)).ToList());
    }

    /// <summary>Likelihood-ratio test of differential splicing from read counts.</summary>
    [McpServerTool(Name = "test_differential_splicing_by_likelihood_ratio", Title = "Transcriptome — Test Differential Splicing (Read Counts)", ReadOnly = true)]
    [Description("Test splicing events for |PSI1 - PSI2| above a threshold from the inclusion and skipping read counts of the replicates of two conditions: the hierarchical model of Shen et al. 2014 (the rMATS paper; the values are not those of the rMATS program). p-values are too small with few replicates when the true difference equals the threshold.")]
    public static TestDifferentialSplicingByLikelihoodRatioResult TestDifferentialSplicingByLikelihoodRatio(
        [Description("Per event, inclusion and skipping read counts per replicate of the two conditions, and the effective lengths of the two forms (default 1)")] IReadOnlyList<SplicingReadCountsInputDto> events,
        [Description("Largest PSI difference under the null hypothesis, in [0, 1); 0 tests for equality")] double threshold = 0.05,
        [Description("Replicate k of condition 1 and replicate k of condition 2 belong together")] bool paired = false)
    {
        ArgumentNullException.ThrowIfNull(events);
        return new TestDifferentialSplicingByLikelihoodRatioResult(TranscriptomeAnalyzer.TestDifferentialSplicingByLikelihoodRatio(
                events.Select(e => new TranscriptomeAnalyzer.SplicingReadCounts(
                    e.EventId, e.Inclusion1, e.Skipping1, e.Inclusion2, e.Skipping2, e.InclusionLength, e.SkippingLength)), threshold, paired)
            .Select(r => new SplicingLikelihoodRatioDto(r.EventId, r.PSI1, r.PSI2, r.DeltaPSI, r.StandardDeviation1, r.StandardDeviation2,
                r.Correlation, r.LikelihoodRatio, r.PValue, r.AdjustedPValue)).ToList());
    }

    /// <summary>Isoform switches between two conditions with replicates, with p-values.</summary>
    [McpServerTool(Name = "test_isoform_switching", Title = "Transcriptome — Test Isoform Switching", ReadOnly = true)]
    [Description("Find isoform switches between two conditions with replicates and test the change in usage of both isoforms (SUPPA2 differential transcript usage). All isoforms given make up the null distribution, so pass the whole transcriptome; at least two replicates in one condition are needed. Without replicates use detect_isoform_switching.")]
    public static TestIsoformSwitchingResult TestIsoformSwitching(
        [Description("Every isoform with its expression (e.g. TPM) in each replicate of the two conditions")] IReadOnlyList<IsoformReplicatesInputDto> isoforms,
        [Description("Smallest change of the isoform fraction (0..1, exclusive)")] double switchThreshold = 0.3,
        [Description("Number of replicate differences of similar expression an isoform is compared with")] int window = 1000)
    {
        ArgumentNullException.ThrowIfNull(isoforms);
        return new TestIsoformSwitchingResult(TranscriptomeAnalyzer.TestIsoformSwitching(
                isoforms.Select(i => (ToIsoform(i.TranscriptId, i.GeneId, 0, []), i.Expression1, i.Expression2)), switchThreshold, window)
            .Select(s => new IsoformSwitchTestDto(s.GeneId, s.DecreasedTranscript, s.IncreasedTranscript,
                s.DecreasedUsageChange, s.IncreasedUsageChange, s.SwitchScore,
                s.DecreasedPValue, s.IncreasedPValue, s.DecreasedAdjustedPValue, s.IncreasedAdjustedPValue)).ToList());
    }

    private static TranscriptomeAnalyzer.TranscriptIsoform ToIsoform(
        string transcriptId, string geneId, double expression, IReadOnlyList<ExonRangeDto> exons) =>
        new(transcriptId, geneId, exons.Sum(e => e.End - e.Start + 1), exons.Count, expression, IsProteinCoding: false,
            exons.Select(e => (e.Start, e.End)).ToList());

    #endregion
}
