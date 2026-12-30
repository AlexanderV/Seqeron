using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Mcp.Annotation.Tools;

/// <summary>A segmentation row; <paramref name="State"/> is the 1-based ChromHMM state number (E1 = 1).</summary>
public record ChromatinSegmentDto(string Chromosome, int Start, int End, int State);

/// <summary>An interval of an external annotation.</summary>
public record ChromatinAnnotationIntervalDto(string Chromosome, int Start, int End, double? Signal = null);

/// <summary>A named external annotation.</summary>
public record ChromatinAnnotationSetDto(string Name, IReadOnlyList<ChromatinAnnotationIntervalDto> Intervals);

/// <summary>An anchor position (strand "+" or "-").</summary>
public record ChromatinAnchorDto(string Chromosome, int Position, string Strand = "+", double? Signal = null);

/// <summary>Result of learn_chromatin_model / reorder_chromatin_model.</summary>
public record ChromatinModelResult(
    string Model, IReadOnlyList<string> Marks, double[][] Emissions, double[][] Transitions,
    double? LogLikelihood, int? Iterations, IReadOnlyList<string> MarkDisplayOrder,
    IReadOnlyList<ChromatinSegmentDto>? Segments = null);

/// <summary>Result of load_chromatin_binary_files: the binarized files of a LearnModel input directory in ChromHMM's file order.</summary>
public record ChromatinBinaryDataResult(
    IReadOnlyList<string> FileNames, IReadOnlyList<string> Cells, IReadOnlyList<string> Chromosomes, IReadOnlyList<string> Marks,
    int[][][] Sequences, IReadOnlyList<string> Warnings);

/// <summary>Result of chromatin_overlap_enrichment.</summary>
public record ChromatinOverlapEnrichmentResult(
    IReadOnlyList<int> States, IReadOnlyList<string> Categories, IReadOnlyList<double> GenomePercent,
    double[][] FoldEnrichment, IReadOnlyList<double> CategoryGenomePercent, double[][]? NegativeLog10PValue);

/// <summary>Result of chromatin_neighborhood_enrichment (null = no anchor on a segmented bin in that column).</summary>
public record ChromatinNeighborhoodEnrichmentResult(
    IReadOnlyList<int> States, IReadOnlyList<int> Offsets, double?[][] FoldEnrichment);

/// <summary>Result of compare_chromatin_models.</summary>
public record CompareChromatinModelsResult(double[][] BestCorrelation);

/// <summary>Result of chromatin_browser_bed.</summary>
public record ChromatinBrowserBedResult(string Bed);

/// <summary>
/// MCP tools for ChromHMM model learning and segmentation utilities; each delegates to
/// <see cref="EpigeneticsAnalyzer"/> (EPIGEN-CHROM-001).
/// </summary>
public partial class AnnotationTools
{
    /// <summary>ChromHMM LearnModel.</summary>
    [McpServerTool(Name = "learn_chromatin_model", Title = "Epigenetics — Learn Chromatin State Model", ReadOnly = true)]
    [Description("Learn a ChromHMM chromatin-state model (LearnModel of ChromHMM v1.28, Ernst & Kellis 2012) by Baum-Welch from binarized marks: one matrix per chromosome/cell type, each row one bin of 0/1/2 (2 = missing) per mark. Defaults are ChromHMM's (information initialisation, seed 999, incremental EM, 200 iterations, convergence 0.001, emission state ordering). Pass the matrices in ordinal file-name order to reproduce the jar. Returns the model file text (ChromHMM format), emissions, transitions and the log-likelihood.")]
    public static ChromatinModelResult LearnChromatinModel(
        [Description("Binarized data: sequences x bins x marks (0, 1 or 2)")] int[][][] sequences,
        [Description("Mark names in column order (no white space)")] string[] markNames,
        [Description("Number of states")] int numStates,
        [Description("'information' (default), 'random' or 'load'")] string initialization = "information",
        [Description("ChromHMM model file text to start from (initialization 'load')")] string? initialModel = null,
        [Description("Random seed (-s)")] int seed = 999,
        [Description("Maximum passes over the data (-r)")] int maxIterations = 200,
        [Description("Stop when the log-likelihood gain is below this (-d); negative disables")] double convergenceDifference = 0.001,
        [Description("Standard Baum-Welch (-p) instead of ChromHMM's incremental EM")] bool standardEm = false,
        [Description("Add pseudocounts (-pseudo)")] bool pseudocounts = false,
        [Description("State ordering: 'emission' (default), 'transition' or 'fixed'")] string stateOrdering = "emission",
        [Description("Smoothing of the information initialisation (-h)")] double informationSmoothing = 0.02,
        [Description("Eliminate transitions below 10^-z (-z)")] int zeroTransitionPower = 8,
        [Description("Emission smoothing of a loaded model (-e; initialization 'load')")] double loadSmoothEmission = 0.02,
        [Description("Transition smoothing of a loaded model (-t; initialization 'load')")] double loadSmoothTransition = 0.5,
        [Description("Sequences sampled for the information initialisation and each standard-EM pass (-n; 0 = all)")] int sequencesPerIteration = 0,
        [Description("With pseudocounts: none for the initial probabilities and the last mark (-nopseudolast)")] bool noPseudocountForLastMark = false,
        [Description("Rescale emission products mark by mark (-many; very many marks)")] bool scaleEmissions = false,
        [Description("Normalise the backward variables and floor alpha/beta (-scalebeta)")] bool scaleBeta = false)
    {
        ArgumentNullException.ThrowIfNull(sequences);
        ArgumentNullException.ThrowIfNull(markNames);
        var ordering = ParseStateOrdering(stateOrdering);
        var options = new EpigeneticsAnalyzer.ChromHmmLearnOptions
        {
            Initialization = ParseDmrChoice(initialization, nameof(initialization),
                ("information", EpigeneticsAnalyzer.ChromHmmInitialization.Information),
                ("random", EpigeneticsAnalyzer.ChromHmmInitialization.Random),
                ("load", EpigeneticsAnalyzer.ChromHmmInitialization.Load)),
            InitialModel = initialModel == null ? null : ParseChromHmm(initialModel),
            Seed = seed,
            MaxIterations = maxIterations,
            ConvergenceDifference = convergenceDifference,
            StandardEm = standardEm,
            Pseudocounts = pseudocounts,
            StateOrdering = ordering,
            InformationSmoothing = informationSmoothing,
            ZeroTransitionPower = zeroTransitionPower,
            LoadSmoothEmission = loadSmoothEmission,
            LoadSmoothTransition = loadSmoothTransition,
            SequencesPerIteration = sequencesPerIteration,
            NoPseudocountForLastMark = noPseudocountForLastMark,
            ScaleEmissions = scaleEmissions,
            ScaleBeta = scaleBeta
        };
        var data = sequences.Select(s => (IReadOnlyList<IReadOnlyList<int>>)s!).ToList();
        var result = EpigeneticsAnalyzer.LearnChromHmmModel(data, markNames, numStates, options);
        return ToModelResult(result.Model, ordering, result.LogLikelihood, result.Iterations, result.MarkDisplayOrder);
    }

    /// <summary>ChromHMM LearnModel input directory.</summary>
    [McpServerTool(Name = "load_chromatin_binary_files", Title = "Epigenetics — Load Binarized ChromHMM Files", ReadOnly = true)]
    [Description("Load the binarized files of a ChromHMM LearnModel input directory (loadDataFileStubs of v1.28): of the given files only those whose name contains _binary and does not start with a dot are used, sorted by name; a name ending in .gz is gzip (send its bytes as base64, or the decompressed text). Each file is 'cell TAB chromosome', the mark header and one 0/1/2 value per mark per line. Returns the file order, cells, chromosomes, marks and the sequences (files x bins x marks) that learn_chromatin_model takes; header-name mismatches are returned as the jar's warnings.")]
    public static ChromatinBinaryDataResult LoadChromatinBinaryFiles(
        [Description("Files (name, text; or name ending in .gz with gzip bytes as base64)")] IReadOnlyList<ChromatinTextFileDto> files)
    {
        ArgumentNullException.ThrowIfNull(files);
        var data = EpigeneticsAnalyzer.LoadChromHmmBinaryData(ToFileMap(files, nameof(files)));
        return new ChromatinBinaryDataResult(
            data.FileNames, data.Cells, data.Chromosomes, data.Marks,
            data.Sequences.Select(s => s.Select(b => b.ToArray()).ToArray()).ToArray(), data.Warnings);
    }

    /// <summary>ChromHMM Reorder.</summary>
    [McpServerTool(Name = "reorder_chromatin_model", Title = "Epigenetics — Reorder Chromatin State Model", ReadOnly = true)]
    [Description("Reorder the states of a ChromHMM model (ChromHMM Reorder): by an explicit order (stateOrder[newPosition] = old 1-based state) or by the emission-correlation / transition ordering. Returns the reordered model text, emissions and transitions; an optional segmentation of the old model is relabelled with the new state numbers.")]
    public static ChromatinModelResult ReorderChromatinModel(
        [Description("ChromHMM model file text")] string model,
        [Description("Explicit order: element k is the old (1-based) state placed at position k+1")] int[]? stateOrder = null,
        [Description("Used without stateOrder: 'emission' (default) or 'transition'")] string stateOrdering = "emission",
        [Description("Segmentation (chromosome, start, end, 1-based state) of the old model to relabel")] IReadOnlyList<ChromatinSegmentDto>? segments = null)
    {
        var parsed = ParseChromHmm(model);
        var ordering = ParseStateOrdering(stateOrdering);
        int[] order = stateOrder?.Select(s => s - 1).ToArray() ?? parsed.ComputeStateOrder(ordering);
        var reordered = parsed.ReorderStates(order);
        var result = ToModelResult(reordered, stateOrder == null ? ordering : null, null, null, reordered.ComputeMarkOrder());
        if (segments == null)
            return result;
        var relabelled = EpigeneticsAnalyzer.ReorderSegments(ToSegments(segments), order)
            .Select(s => new ChromatinSegmentDto(s.Chromosome, s.Start, s.End, s.StateIndex + 1))
            .ToList();
        return result with { Segments = relabelled };
    }

    /// <summary>ChromHMM CompareModels.</summary>
    [McpServerTool(Name = "compare_chromatin_models", Title = "Epigenetics — Compare Chromatin State Models", ReadOnly = true)]
    [Description("ChromHMM CompareModels: for each state of the reference model, the largest Pearson correlation of its emission vector with any state of each other model (marks matched by name). bestCorrelation[referenceState][model].")]
    public static CompareChromatinModelsResult CompareChromatinModels(
        [Description("Reference ChromHMM model file text")] string referenceModel,
        [Description("ChromHMM model file texts to compare")] string[] models)
    {
        ArgumentNullException.ThrowIfNull(models);
        return new CompareChromatinModelsResult(EpigeneticsAnalyzer.CompareModels(
            ParseChromHmm(referenceModel), models.Select(ParseChromHmm).ToList()));
    }

    /// <summary>ChromHMM OverlapEnrichment.</summary>
    [McpServerTool(Name = "chromatin_overlap_enrichment", Title = "Epigenetics — Chromatin State Overlap Enrichment", ReadOnly = true)]
    [Description("ChromHMM OverlapEnrichment: fold enrichment of every chromatin state for external annotations, at base resolution (BED coordinates), with genome %, the Base row and, with center, -log10 hypergeometric (binomial with multiCount/useSignal) p-values.")]
    public static ChromatinOverlapEnrichmentResult ChromatinOverlapEnrichment(
        [Description("Segmentation (chromosome, start, end, 1-based state)")] IReadOnlyList<ChromatinSegmentDto> segments,
        [Description("Named annotations (name, intervals)")] IReadOnlyList<ChromatinAnnotationSetDto> annotations,
        [Description("Bin size of the segmentation (-b)")] int binSize = 200,
        [Description("Use only interval centres (-center)")] bool center = false,
        [Description("Count overlapping intervals separately (-multicount)")] bool multiCount = false,
        [Description("Weight by interval signal (-signal)")] bool useSignal = false,
        [Description("Base resolution (false = -binres)")] bool baseResolution = true)
    {
        ArgumentNullException.ThrowIfNull(annotations);
        var result = EpigeneticsAnalyzer.OverlapEnrichment(
            ToSegments(segments),
            annotations.Select(a => new EpigeneticsAnalyzer.AnnotationSet(a.Name,
                (a.Intervals ?? []).Select(i => new EpigeneticsAnalyzer.AnnotationInterval(i.Chromosome, i.Start, i.End, i.Signal)).ToList())).ToList(),
            new EpigeneticsAnalyzer.ChromHmmOverlapOptions
            {
                BinSize = binSize, Center = center, MultiCount = multiCount, UseSignal = useSignal, BaseResolution = baseResolution
            });
        return new ChromatinOverlapEnrichmentResult(
            result.StateIndices.Select(s => s + 1).ToList(), result.Categories, result.GenomePercent, result.FoldEnrichment,
            result.CategoryGenomePercent, result.NegativeLog10PValue);
    }

    /// <summary>ChromHMM NeighborhoodEnrichment.</summary>
    [McpServerTool(Name = "chromatin_neighborhood_enrichment", Title = "Epigenetics — Chromatin State Neighborhood Enrichment", ReadOnly = true)]
    [Description("ChromHMM NeighborhoodEnrichment: fold enrichment of every state at fixed positions around anchor points (e.g. TSSs), oriented by strand.")]
    public static ChromatinNeighborhoodEnrichmentResult ChromatinNeighborhoodEnrichment(
        [Description("Segmentation (chromosome, start, end, 1-based state)")] IReadOnlyList<ChromatinSegmentDto> segments,
        [Description("Anchors (chromosome, position, strand, signal)")] IReadOnlyList<ChromatinAnchorDto> anchors,
        [Description("Bin size (-b)")] int binSize = 200,
        [Description("Positions upstream (-l)")] int left = 10,
        [Description("Positions downstream (-r)")] int right = 10,
        [Description("Spacing in bp (-s); default the bin size")] int? spacing = null,
        [Description("Orient by strand (false = -nostrand)")] bool useStrand = true,
        [Description("Weight by anchor signal (-signal)")] bool useSignal = false,
        [Description("Subtracted from anchor positions (-o)")] int anchorOffset = 0)
    {
        ArgumentNullException.ThrowIfNull(anchors);
        var result = EpigeneticsAnalyzer.NeighborhoodEnrichment(
            ToSegments(segments),
            anchors.Select(a => new EpigeneticsAnalyzer.AnchorPosition(a.Chromosome, a.Position,
                a.Strand is { Length: 1 } ? a.Strand[0] : '?', a.Signal)).ToList(),
            binSize, left, right, spacing, useStrand, useSignal, anchorOffset);
        return new ChromatinNeighborhoodEnrichmentResult(
            result.StateIndices.Select(s => s + 1).ToList(), result.Offsets,
            result.FoldEnrichment.Select(r => r.Select(v => double.IsNaN(v) ? (double?)null : v).ToArray()).ToArray());
    }

    /// <summary>ChromHMM MakeBrowserFiles.</summary>
    [McpServerTool(Name = "chromatin_browser_bed", Title = "Epigenetics — Chromatin State Browser BED", ReadOnly = true)]
    [Description("ChromHMM MakeBrowserFiles: UCSC browser BED (itemRgb) from a segmentation, 'dense' (one BED9 row per segment) or 'expanded' (one BED12 row per state and chromosome). palette 'default' = ChromHMM's colours, 'roadmap15' / 'roadmap18' = the Roadmap colormaps; stateColors overrides.")]
    public static ChromatinBrowserBedResult ChromatinBrowserBed(
        [Description("Segmentation (chromosome, start, end, 1-based state)")] IReadOnlyList<ChromatinSegmentDto> segments,
        [Description("Track name")] string trackName,
        [Description("'dense' (default) or 'expanded'")] string view = "dense",
        [Description("'default', 'roadmap15' or 'roadmap18'")] string palette = "default",
        [Description("'r,g,b' per state 1..n (overrides palette)")] string[]? stateColors = null,
        [Description("Label per state 1..n")] string[]? stateLabels = null,
        [Description("Include the track header lines")] bool includeHeader = true)
    {
        var rows = ToSegments(segments);
        bool expanded = ParseDmrChoice(view, nameof(view), ("dense", false), ("expanded", true));
        IReadOnlyList<string>? colors = stateColors ?? ParseDmrChoice<IReadOnlyList<string>?>(palette, nameof(palette),
            ("default", null),
            ("roadmap15", EpigeneticsAnalyzer.Roadmap15StateColors),
            ("roadmap18", EpigeneticsAnalyzer.Roadmap18StateColors));
        return new ChromatinBrowserBedResult(expanded
            ? EpigeneticsAnalyzer.ToBrowserExpandedBed(rows, trackName, colors, stateLabels, includeHeader: includeHeader)
            : EpigeneticsAnalyzer.ToBrowserDenseBed(rows, trackName, colors, stateLabels, includeHeader: includeHeader));
    }

    private static List<EpigeneticsAnalyzer.ChromosomeStateSegment> ToSegments(IReadOnlyList<ChromatinSegmentDto> segments)
    {
        ArgumentNullException.ThrowIfNull(segments);
        return segments.Select(s => new EpigeneticsAnalyzer.ChromosomeStateSegment(s.Chromosome, s.Start, s.End, s.State - 1)).ToList();
    }

    private static EpigeneticsAnalyzer.ChromHmmModel ParseChromHmm(string model)
    {
        if (string.IsNullOrWhiteSpace(model))
            throw new ArgumentException("A ChromHMM model file text is required.", nameof(model));
        using var reader = new StringReader(model);
        return EpigeneticsAnalyzer.ChromHmmModel.Parse(reader);
    }

    private static EpigeneticsAnalyzer.ChromHmmStateOrdering ParseStateOrdering(string value)
        => ParseDmrChoice(value, "stateOrdering",
            ("emission", EpigeneticsAnalyzer.ChromHmmStateOrdering.Emission),
            ("transition", EpigeneticsAnalyzer.ChromHmmStateOrdering.Transition),
            ("fixed", EpigeneticsAnalyzer.ChromHmmStateOrdering.Fixed));

    private static ChromatinModelResult ToModelResult(
        EpigeneticsAnalyzer.ChromHmmModel model, EpigeneticsAnalyzer.ChromHmmStateOrdering? ordering,
        double? logLikelihood, int? iterations, IReadOnlyList<int> markOrder)
    {
        char code = ordering switch
        {
            EpigeneticsAnalyzer.ChromHmmStateOrdering.Emission => 'E',
            EpigeneticsAnalyzer.ChromHmmStateOrdering.Transition => 'T',
            EpigeneticsAnalyzer.ChromHmmStateOrdering.Fixed => 'F',
            _ => 'U'
        };
        using var writer = new StringWriter();
        model.Write(writer, code, logLikelihood ?? 0, iterations ?? 0);
        var states = Enumerable.Range(0, model.StateCount).ToArray();
        return new ChromatinModelResult(
            writer.ToString(), model.MarkNames,
            states.Select(s => Enumerable.Range(0, model.MarkNames.Count).Select(m => model.GetEmissionProbability(s, m)).ToArray()).ToArray(),
            states.Select(s => states.Select(t => model.GetTransitionProbability(s, t)).ToArray()).ToArray(),
            logLikelihood, iterations, markOrder.Select(m => model.MarkNames[m]).ToList());
    }
}
