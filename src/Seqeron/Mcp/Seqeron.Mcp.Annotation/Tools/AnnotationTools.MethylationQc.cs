using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Mcp.Annotation.Tools;

/// <summary>A united CpG site: counts of methylated (C) and unmethylated (T) reads per sample.</summary>
public record MethylSiteInput(string Chromosome, long Start, long End, double[] NumCs, double[] NumTs, string Strand = "+");

/// <summary>A site of a calculateDiffMeth result.</summary>
public record MethylDiffSiteInput(string Chromosome, long Start, long End, double QValue, double MethDiff, double? PValue = null, string Strand = "+");

/// <summary>Result of percent_methylation.</summary>
public record PercentMethylationResult(IReadOnlyList<string> SampleIds, IReadOnlyList<string>? RowIds, IReadOnlyList<double?[]> Percent);

/// <summary>Result of methylation_correlation.</summary>
public record MethylationCorrelationResult(IReadOnlyList<string> SampleIds, IReadOnlyList<double?[]> Correlation);

/// <summary>Per-chromosome row of diff_meth_per_chromosome.</summary>
public record ChromosomeDiffResult(string Chromosome, int NumberHyper, double PercentHyper, int NumberHypo, double PercentHypo);

/// <summary>Result of diff_meth_per_chromosome.</summary>
public record DiffMethPerChromosomeToolResult(IReadOnlyList<ChromosomeDiffResult> PerChromosome, int NumberHyper, double PercentHyper, int NumberHypo, double PercentHypo);

/// <summary>Result of cluster_methylation_samples (R hclust object).</summary>
public record MethylationClusteringResult(IReadOnlyList<string> Labels, IReadOnlyList<int[]> Merge, IReadOnlyList<double> Height, IReadOnlyList<int> Order, IReadOnlyList<double> Distances);

/// <summary>Result of pca_methylation_samples (R prcomp object).</summary>
public record MethylationPcaResult(IReadOnlyList<double> StandardDeviations, IReadOnlyList<double> ProportionOfVariance, IReadOnlyList<double> CumulativeProportion,
    IReadOnlyList<double[]> Rotation, IReadOnlyList<double[]> Scores);

/// <summary>Result of methylation_segments_bed: the BED text.</summary>
public record MethylSegmentsBedResult(string Bed);

/// <summary>A segment of methylation_segmentation.</summary>
public record MethylSegmentResult(string Chromosome, long Start, long End, string Id, int NumMark, double SegMean, int StartRow, int EndRow, string? SegGroup);

/// <summary>A scored site of methylation_segmentation.</summary>
public record MethylScoreSiteInput(string Chromosome, long Start, long End, double Score);

/// <summary>MCP tools around methylKit <c>calculateDiffMeth</c> (audit R6-A6); every tool delegates to <see cref="EpigeneticsAnalyzer"/>.</summary>
public partial class AnnotationTools
{
    private static EpigeneticsAnalyzer.MethylBase ToMethylBase(IReadOnlyList<string> sampleIds, IReadOnlyList<MethylSiteInput> sites)
    {
        ArgumentNullException.ThrowIfNull(sampleIds);
        ArgumentNullException.ThrowIfNull(sites);
        if (sites.Any(s => s is null || s.NumCs is null || s.NumTs is null))
            throw new ArgumentException("every site needs numCs and numTs.", nameof(sites));
        return new EpigeneticsAnalyzer.MethylBase(sampleIds,
            sites.Select(s => new EpigeneticsAnalyzer.MethylBaseSite(s.Chromosome, s.Start, s.End, string.IsNullOrEmpty(s.Strand) ? '*' : s.Strand[0], s.NumCs, s.NumTs)).ToList());
    }

    private static double?[] Nullable(double[] row) => row.Select(v => double.IsNaN(v) ? (double?)null : v).ToArray();

    /// <summary>percMethylation.</summary>
    [McpServerTool(Name = "percent_methylation", Title = "Epigenetics — Percent Methylation (methylKit percMethylation)", ReadOnly = true)]
    [Description("methylKit percMethylation: 100 · numCs / (numCs + numTs) of every united site and sample. Null = coverage 0 (R's NaN). Row ids 'chr.start.end' on request.")]
    public static PercentMethylationResult PercentMethylation(
        [Description("Sample ids (column names)")] IReadOnlyList<string> sampleIds,
        [Description("United sites with the counts of every sample")] IReadOnlyList<MethylSiteInput> sites,
        [Description("Return the row ids chr.start.end")] bool rowIds = false)
    {
        var result = EpigeneticsAnalyzer.PercentMethylation(ToMethylBase(sampleIds, sites), rowIds);
        return new PercentMethylationResult(result.SampleIds, result.RowIds, result.Percent.Select(Nullable).ToList());
    }

    /// <summary>getCorrelation.</summary>
    [McpServerTool(Name = "methylation_correlation", Title = "Epigenetics — Sample Correlation (methylKit getCorrelation)", ReadOnly = true)]
    [Description("methylKit getCorrelation: pairwise correlation of the samples' methylation fractions over the united sites (R cor with use='na.or.complete'): 'pearson' (default), 'kendall' (tau-b) or 'spearman'.")]
    public static MethylationCorrelationResult MethylationCorrelation(
        [Description("Sample ids")] IReadOnlyList<string> sampleIds,
        [Description("United sites")] IReadOnlyList<MethylSiteInput> sites,
        [Description("'pearson' (default), 'kendall' or 'spearman'")] string method = "pearson")
    {
        var kind = ParseDmrChoice(method, nameof(method), ("pearson", EpigeneticsAnalyzer.MethylationCorrelationMethod.Pearson),
            ("kendall", EpigeneticsAnalyzer.MethylationCorrelationMethod.Kendall), ("spearman", EpigeneticsAnalyzer.MethylationCorrelationMethod.Spearman));
        var matrix = EpigeneticsAnalyzer.GetCorrelation(ToMethylBase(sampleIds, sites), kind);
        return new MethylationCorrelationResult(sampleIds, matrix.Select(Nullable).ToList());
    }

    /// <summary>diffMethPerChr.</summary>
    [McpServerTool(Name = "diff_meth_per_chromosome", Title = "Epigenetics — Differential Methylation per Chromosome (methylKit diffMethPerChr)", ReadOnly = true)]
    [Description("methylKit diffMethPerChr: per chromosome the number and percentage of hyper-methylated (q < cutoff and meth.diff >= methCutoff) and hypo-methylated (q < cutoff and meth.diff <= -methCutoff) sites, plus the totals over all sites; chromosomes ordered by their numeric part, others last.")]
    public static DiffMethPerChromosomeToolResult DiffMethPerChromosome(
        [Description("Sites of a calculateDiffMeth result")] IReadOnlyList<MethylDiffSiteInput> sites,
        [Description("q-value cut-off (strict)")] double qvalueCutoff = 0.01,
        [Description("Methylation difference cut-off in percent points (inclusive)")] double methCutoff = 25,
        [Description("List chromosomes without hyper / hypo sites")] bool keepEmptyChromosomes = false)
    {
        ArgumentNullException.ThrowIfNull(sites);
        var result = EpigeneticsAnalyzer.DiffMethPerChromosome(
            sites.Select(s => new EpigeneticsAnalyzer.MethylDiffSite(s.Chromosome, s.Start, s.End, string.IsNullOrEmpty(s.Strand) ? '*' : s.Strand[0], s.PValue ?? double.NaN, s.QValue, s.MethDiff)).ToList(),
            qvalueCutoff, methCutoff, keepEmptyChromosomes);
        return new DiffMethPerChromosomeToolResult(
            result.PerChromosome.Select(c => new ChromosomeDiffResult(c.Chromosome, c.NumberHyper, c.PercentHyper, c.NumberHypo, c.PercentHypo)).ToList(),
            result.NumberHyper, result.PercentHyper, result.NumberHypo, result.PercentHypo);
    }

    /// <summary>clusterSamples.</summary>
    [McpServerTool(Name = "cluster_methylation_samples", Title = "Epigenetics — Cluster Samples (methylKit clusterSamples)", ReadOnly = true)]
    [Description("methylKit clusterSamples: R hclust of the samples on the methylation fractions. Sites with NA are dropped and low-variation sites removed (standard deviation above the quantile sdThreshold, or above sdThreshold itself with filterByQuantile=false). dist 'correlation' (1 − |r|, default), 'euclidean', 'maximum', 'manhattan', 'canberra', 'binary' or 'minkowski' on the column-scaled matrix; method 'ward' (= ward.D, default), 'ward.D2', 'single', 'complete', 'average', 'mcquitty', 'median' or 'centroid'. Merge uses R's coding (negative = sample, positive = earlier step).")]
    public static MethylationClusteringResult ClusterMethylationSamples(
        [Description("Sample ids")] IReadOnlyList<string> sampleIds,
        [Description("United sites")] IReadOnlyList<MethylSiteInput> sites,
        [Description("Distance (default 'correlation')")] string dist = "correlation",
        [Description("Agglomeration method (default 'ward')")] string method = "ward",
        [Description("Remove low-variation sites")] bool sdFilter = true,
        [Description("Quantile (default 0.5) or standard-deviation cut-off")] double sdThreshold = 0.5,
        [Description("Interpret sdThreshold as a quantile")] bool filterByQuantile = true)
    {
        var distance = ParseDmrChoice(dist, nameof(dist), ("correlation", EpigeneticsAnalyzer.SampleClusteringDistance.Correlation),
            ("euclidean", EpigeneticsAnalyzer.SampleClusteringDistance.Euclidean), ("maximum", EpigeneticsAnalyzer.SampleClusteringDistance.Maximum),
            ("manhattan", EpigeneticsAnalyzer.SampleClusteringDistance.Manhattan), ("canberra", EpigeneticsAnalyzer.SampleClusteringDistance.Canberra),
            ("binary", EpigeneticsAnalyzer.SampleClusteringDistance.Binary), ("minkowski", EpigeneticsAnalyzer.SampleClusteringDistance.Minkowski));
        var linkage = ParseDmrChoice(method, nameof(method), ("ward", RHierarchicalClustering.Linkage.WardD), ("ward.D", RHierarchicalClustering.Linkage.WardD),
            ("ward.D2", RHierarchicalClustering.Linkage.WardD2), ("single", RHierarchicalClustering.Linkage.Single), ("complete", RHierarchicalClustering.Linkage.Complete),
            ("average", RHierarchicalClustering.Linkage.Average), ("mcquitty", RHierarchicalClustering.Linkage.Mcquitty), ("median", RHierarchicalClustering.Linkage.Median),
            ("centroid", RHierarchicalClustering.Linkage.Centroid));
        var result = EpigeneticsAnalyzer.ClusterSamples(ToMethylBase(sampleIds, sites), distance, linkage, sdFilter, sdThreshold, filterByQuantile);
        return new MethylationClusteringResult(result.Labels, result.Tree.Merge.Select(m => new[] { m.A, m.B }).ToList(), result.Tree.Height, result.Tree.Order, result.Distances);
    }

    /// <summary>PCASamples.</summary>
    [McpServerTool(Name = "pca_methylation_samples", Title = "Epigenetics — PCA of Samples (methylKit PCASamples)", ReadOnly = true)]
    [Description("methylKit PCASamples: R prcomp of the methylation fractions (NA sites dropped, low-variation sites removed as in cluster_methylation_samples). transpose=true (default) makes the samples the observations. Returns sdev, proportion and cumulative proportion of variance, rotation and scores. The sign of a component is arbitrary (largest absolute loading positive here).")]
    public static MethylationPcaResult PcaMethylationSamples(
        [Description("Sample ids")] IReadOnlyList<string> sampleIds,
        [Description("United sites")] IReadOnlyList<MethylSiteInput> sites,
        [Description("Scale the variables to unit variance")] bool scale = true,
        [Description("Centre the variables")] bool center = true,
        [Description("Samples are the observations")] bool transpose = true,
        [Description("Remove low-variation sites")] bool sdFilter = true,
        [Description("Quantile (default 0.5) or standard-deviation cut-off")] double sdThreshold = 0.5,
        [Description("Interpret sdThreshold as a quantile")] bool filterByQuantile = true)
    {
        var r = EpigeneticsAnalyzer.PcaSamples(ToMethylBase(sampleIds, sites), scale, center, transpose, sdFilter, sdThreshold, filterByQuantile);
        return new MethylationPcaResult(r.StandardDeviations, r.ProportionOfVariance, r.CumulativeProportion, r.Rotation, r.Scores);
    }

    private static EpigeneticsAnalyzer.MethSegOptions ToMethSegOptions(
        bool joinNeighbours, int fastsegType, double alpha, double[]? segMedianT, int minSeg, double? eps, int delta, int maxInt, double cyberWeight,
        int[]? mclustGroups, string[]? mclustModels, int[]? mclustSubset) =>
        new(joinNeighbours, fastsegType, alpha, segMedianT, minSeg, eps, delta, maxInt, cyberWeight, mclustGroups, mclustModels, mclustSubset);

    private static IReadOnlyList<MethylSegmentResult> ToResults(IReadOnlyList<EpigeneticsAnalyzer.MethylSegment> segments) =>
        segments.Select(s => new MethylSegmentResult(s.Chromosome, s.Start, s.End, s.Id, s.NumMark, s.SegMean, s.StartRow, s.EndRow, s.SegGroup)).ToList();

    /// <summary>methSeg.</summary>
    [McpServerTool(Name = "methylation_segmentation", Title = "Epigenetics — Methylation Segmentation (methylKit methSeg)", ReadOnly = true)]
    [Description("methylKit methSeg: fastseg segmentation (local t-statistic breakpoints, type 1 or 2) of the methylation (percent) or methylation-difference track of every chromosome, then BIC-selected univariate Gaussian mixture (mclust, 1-9 components, models E / V) of the segment means giving seg.group; optional joining of neighbouring segments of one group. Sites must be sorted per chromosome (unsorted input is sorted). More than 2000 segments need mclustSubset (R draws a random subset). num.mark = endRow - startRow as in R.")]
    public static IReadOnlyList<MethylSegmentResult> MethylationSegmentation(
        [Description("Scored sites: percent methylation (100*numCs/coverage) or meth.diff; NaN = NA")] IReadOnlyList<MethylScoreSiteInput> sites,
        [Description("Score column name reported in every segment (meth or meth.diff)")] string id = "meth",
        [Description("join.neighbours: merge neighbouring segments of one group")] bool joinNeighbours = false,
        [Description("fastseg type: 1 or 2 (segmentCyberT)")] int fastsegType = 1,
        [Description("fastseg alpha: fraction in (0,1) or integer count")] double alpha = 0.05,
        [Description("fastseg segMedianT (one value v = ±|v|; null = median ± 1.5 sd; 0,0 = no merging)")] double[]? segMedianT = null,
        [Description("fastseg minSeg")] int minSeg = 4,
        [Description("fastseg eps (null = 0, the fastseg() default)")] double? eps = null,
        [Description("fastseg delta")] int delta = 5,
        [Description("fastseg maxInt")] int maxInt = 40,
        [Description("fastseg cyberWeight")] double cyberWeight = 10,
        [Description("Mclust G (default 1-9)")] int[]? mclustGroups = null,
        [Description("Mclust modelNames: 'E' and / or 'V'")] string[]? mclustModels = null,
        [Description("1-based segments that initialise mclust (required above 2000 segments)")] int[]? mclustSubset = null)
    {
        ArgumentNullException.ThrowIfNull(sites);
        var scored = sites.Select(s => new EpigeneticsAnalyzer.MethSegSite(s.Chromosome, s.Start, s.End, s.Score)).ToList();
        return ToResults(EpigeneticsAnalyzer.MethSeg(scored, id, ToMethSegOptions(joinNeighbours, fastsegType, alpha, segMedianT, minSeg, eps, delta, maxInt, cyberWeight, mclustGroups, mclustModels, mclustSubset)));
    }

    /// <summary>methSeg2bed.</summary>
    [McpServerTool(Name = "methylation_segments_bed", Title = "Epigenetics — Segments to BED (methylKit methSeg2bed)", ReadOnly = true)]
    [Description("methylKit methSeg2bed: BED text of methSeg segments as rtracklayer writes it: track line, chromosome, start-1, end, group, segment mean, strand '.', thickStart, thickEnd and an itemRgb colour ramp gray - green - darkgreen of the scaled segment mean (no name / thick / colour columns when colorRamp is false or there is one segment).")]
    public static MethylSegmentsBedResult MethylationSegmentsBed(
        [Description("Segments of methylation_segmentation")] IReadOnlyList<MethylSegmentResult> segments,
        [Description("Track line (null / empty = none)")] string? trackLine = EpigeneticsAnalyzer.DefaultMethSegTrackLine,
        [Description("Colour the segments")] bool colorRamp = true)
    {
        ArgumentNullException.ThrowIfNull(segments);
        var converted = segments.Select(s => new EpigeneticsAnalyzer.MethylSegment(s.Chromosome, s.Start, s.End, s.Id, s.NumMark, s.SegMean, s.StartRow, s.EndRow, s.SegGroup)).ToList();
        return new MethylSegmentsBedResult(EpigeneticsAnalyzer.MethSegToBed(converted, string.IsNullOrWhiteSpace(trackLine) ? null : trackLine, colorRamp));
    }
}
