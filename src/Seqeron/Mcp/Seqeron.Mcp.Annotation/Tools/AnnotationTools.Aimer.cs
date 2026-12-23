using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Mcp.Annotation.Tools;

/// <summary>Methylated / unmethylated CpG calls of one read inside a bin.</summary>
public record AimerReadDto(int Methylated, int Unmethylated);

/// <summary>A bin of aimer_get_bin / input of aimer_bin_extension.</summary>
public record AimerBinDto(
    string Chromosome, int Start, int End, double M1, double M2, int Group1Reads, int Group2Reads,
    double AverageMethylation, int CpGCount, double Alpha);

/// <summary>Result of aimer_get_bin (null bin = too few reads or CpGs).</summary>
public record AimerGetBinResult(
    AimerBinDto? Bin, double? Diff, double? MinorFraction);

/// <summary>An extended region of aimer_bin_extension / input of aimer_get_amr.</summary>
public record AimerRegionDto(
    string Chromosome, int Start, int End, double Score, int MaxCpG, double Ratio, int BinCount);

/// <summary>Result of aimer_bin_extension.</summary>
public record AimerBinExtensionResult(IReadOnlyList<AimerRegionDto> Regions);

/// <summary>Logistic coefficients of get_amr.</summary>
public record AimerLogisticModelDto(double Intercept, double Score, double Length, double CpG, double Ratio);

/// <summary>A gene for the TSS annotation.</summary>
public record AimerGeneDto(string Name, string Chromosome, int Start, int End, bool ReverseStrand = false);

/// <summary>A known imprinted DMR.</summary>
public record AimerKnownDmrDto(string Chromosome, int Start, int End, string Name);

/// <summary>A tissue and its tissue-specific genes.</summary>
public record AimerTissueGenesDto(string Tissue, IReadOnlyList<string> Genes);

/// <summary>An annotated AMR.</summary>
public record AimerAmrDto(
    AimerRegionDto Region, double Probability, IReadOnlyList<string> Genes, IReadOnlyList<string> KnownDmrs, IReadOnlyList<string> Tissues);

/// <summary>Result of aimer_get_amr.</summary>
public record AimerGetAmrResult(IReadOnlyList<AimerAmrDto> Amrs);

/// <summary>MCP tools for the AIMER imprinting-like allele-specific methylated region caller; every tool delegates to <see cref="EpigeneticsAnalyzer"/>.</summary>
public partial class AnnotationTools
{
    private static AimerBinDto ToDto(EpigeneticsAnalyzer.AimerBin b) =>
        new(b.Chromosome, b.Start, b.End, b.M1, b.M2, b.Group1Reads, b.Group2Reads, b.AverageMethylation, b.CpGCount, b.Alpha);

    private static AimerRegionDto ToDto(EpigeneticsAnalyzer.AimerRegion r) =>
        new(r.Chromosome, r.Start, r.End, r.Score, r.MaxCpG, r.Ratio, r.BinCount);

    /// <summary>AIMER get_bin for one bin.</summary>
    [McpServerTool(Name = "aimer_get_bin", Title = "Epigenetics — AIMER get_bin (two-group EM of one bin)", ReadOnly = true)]
    [Description("AIMER get_bin for one genomic bin (Luo et al. 2024): split the reads of the bin into a hyper- and a hypo-methylated group with the paper's EM on the per-read CpG methylation counts (E-step Q = a_j p(x|j)/p(x), M-step m_j = sum Q M / sum Q l, a1 = mean Q; at most 100 cycles). Returns m1, m2, group read counts, pooled level and a1 (null when the bin has <= coverageCutoff informative reads or fewer than minCpGCount CpGs). The sliding of the window and the assignment of reads to bins are done by the caller.")]
    public static AimerGetBinResult AimerGetBin(
        [Description("Chromosome name")] string chromosome,
        [Description("0-based bin start")] int start,
        [Description("0-based exclusive bin end")] int end,
        [Description("Number of reference CpGs in the bin")] int cpgCount,
        [Description("Per-read methylated / unmethylated CpG counts inside the bin")] IReadOnlyList<AimerReadDto> reads,
        [Description("The bin needs more reads than this")] int coverageCutoff = 10,
        [Description("The bin needs at least this many CpGs")] int minCpGCount = 5,
        [Description("EM start m1 in (0, 1) (the paper starts randomly)")] double m1Init = 0.9,
        [Description("EM start m2 in (0, 1)")] double m2Init = 0.1,
        [Description("EM start alpha1 in (0, 1)")] double alpha1Init = 0.5)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var bin = EpigeneticsAnalyzer.CallAimerBin(chromosome, start, end, cpgCount,
            reads.Select(r => new EpigeneticsAnalyzer.AimerReadCalls(r.Methylated, r.Unmethylated)),
            coverageCutoff, minCpGCount, m1Init, m2Init, alpha1Init);
        return bin is null
            ? new AimerGetBinResult(null, null, null)
            : new AimerGetBinResult(ToDto(bin), bin.Diff, bin.MinorFraction);
    }

    /// <summary>AIMER bin_extension.</summary>
    [McpServerTool(Name = "aimer_bin_extension", Title = "Epigenetics — AIMER bin_extension", ReadOnly = true)]
    [Description("AIMER bin_extension (Luo et al. 2024, Methods 2.4): valid bins (|m1-m2| > validDiffScore, minor fraction > validMinorFraction) are chained while the distance to the previous valid bin is <= maxGap; bins in between belong to the region. A region is kept when its mean diff score > minMeanDiffScore, its largest CpG count > minMaxCpGCount and its mean minor fraction > minMeanMinorFraction; the longest region per chromosome is returned unless longestPerChromosome is false.")]
    public static AimerBinExtensionResult AimerBinExtension(
        [Description("Bins of aimer_get_bin")] IReadOnlyList<AimerBinDto> bins,
        [Description("Valid bin: diff score greater than this")] double validDiffScore = 0.85,
        [Description("Valid bin: minor fraction greater than this")] double validMinorFraction = 0.3,
        [Description("Maximum distance (bp) between chained valid bins")] int maxGap = 700,
        [Description("Region: mean diff score greater than this")] double minMeanDiffScore = 0.9,
        [Description("Region: largest CpG count greater than this")] int minMaxCpGCount = 10,
        [Description("Region: mean minor fraction greater than this")] double minMeanMinorFraction = 0.4,
        [Description("Keep only the longest region of each chromosome")] bool longestPerChromosome = true)
    {
        ArgumentNullException.ThrowIfNull(bins);
        var regions = EpigeneticsAnalyzer.ExtendAimerBins(
            bins.Select(b => new EpigeneticsAnalyzer.AimerBin(
                b.Chromosome, b.Start, b.End, b.M1, b.M2, b.Group1Reads, b.Group2Reads, b.AverageMethylation, b.CpGCount, b.Alpha)),
            new EpigeneticsAnalyzer.AimerExtensionOptions
            {
                ValidDiffScore = validDiffScore,
                ValidMinorFraction = validMinorFraction,
                MaxGap = maxGap,
                MinMeanDiffScore = minMeanDiffScore,
                MinMaxCpGCount = minMaxCpGCount,
                MinMeanMinorFraction = minMeanMinorFraction,
                LongestPerChromosome = longestPerChromosome,
            });
        return new AimerBinExtensionResult(regions.Select(ToDto).ToList());
    }

    /// <summary>AIMER get_amr.</summary>
    [McpServerTool(Name = "aimer_get_amr", Title = "Epigenetics — AIMER get_amr", ReadOnly = true)]
    [Description("AIMER get_amr: logistic probability that an extended region is an imprinting-like AMR from its diff score, length, largest CpG count and minor fraction, with optional gene (TSS +/- tssWindow), known imprinted DMR and tissue-specific gene annotation, and removal of regions annotated to excludedTissue. The five logistic coefficients are not published (Luo et al. 2024 names the four predictors only) and must be supplied; results are ordered by decreasing probability.")]
    public static AimerGetAmrResult AimerGetAmr(
        [Description("Regions of aimer_bin_extension")] IReadOnlyList<AimerRegionDto> regions,
        [Description("Logistic coefficients: p = 1/(1+exp(-(intercept + score*Score + length*Length + cpG*MaxCpG + ratio*Ratio)))")] AimerLogisticModelDto model,
        [Description("Optional genes (TSS annotation)")] IReadOnlyList<AimerGeneDto>? genes = null,
        [Description("Optional known imprinted DMRs")] IReadOnlyList<AimerKnownDmrDto>? knownDmrs = null,
        [Description("Optional tissue -> tissue-specific genes (needs genes)")] IReadOnlyList<AimerTissueGenesDto>? tissueGenes = null,
        [Description("Drop regions annotated to this tissue (needs tissueGenes)")] string? excludedTissue = null,
        [Description("Half-width of the TSS window, bp")] int tssWindow = 3000)
    {
        ArgumentNullException.ThrowIfNull(regions);
        ArgumentNullException.ThrowIfNull(model);
        var amrs = EpigeneticsAnalyzer.ScoreAimerRegions(
            regions.Select(r => new EpigeneticsAnalyzer.AimerRegion(r.Chromosome, r.Start, r.End, r.Score, r.MaxCpG, r.Ratio, r.BinCount)),
            new EpigeneticsAnalyzer.AimerLogisticModel(model.Intercept, model.Score, model.Length, model.CpG, model.Ratio),
            genes?.Select(g => new EpigeneticsAnalyzer.AimerGene(g.Name, g.Chromosome, g.Start, g.End, g.ReverseStrand)),
            knownDmrs?.Select(d => new EpigeneticsAnalyzer.AimerKnownDmr(d.Chromosome, d.Start, d.End, d.Name)),
            tissueGenes?.ToDictionary(t => t.Tissue, t => (IReadOnlyCollection<string>)t.Genes),
            excludedTissue,
            tssWindow);
        return new AimerGetAmrResult(amrs
            .Select(a => new AimerAmrDto(ToDto(a.Region), a.Probability, a.Genes, a.KnownDmrs, a.Tissues))
            .ToList());
    }
}
