using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;
using static Seqeron.Genomics.Alignment.SequenceAssembler.PeExtend;
using static Seqeron.Genomics.Alignment.SequenceAssembler.PeResolve;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The <c>pe_params.info</c> parameters (<c>pe.params</c>) read by the PathExtend stage of SPAdes 3.15.5 for paired-end libraries in the default (<c>base</c>) mode
/// (<c>scaffolding_mode old_pe_2015</c>, <c>use_scaffolder</c>, <c>avoid_rc_connections</c>: <c>config.info</c>).
/// </summary>
public sealed record SpadesPathExtendOptions
{
    /// <summary><c>use_scaffolder</c> and <c>scaffolder.enabled</c> (true): the scaffolding extender over the scaffolding index (<c>SmoothingDistanceEstimator</c>) joins path ends with gaps or overlaps; false = no scaffolding extender and no loop traversal (stretches of N can still come from the loop resolver of tandem repeats and from the polisher).</summary>
    public bool Scaffolding { get; init; } = true;

    /// <summary><c>normalize_weight</c> (true).</summary>
    public bool NormalizeWeight { get; init; } = true;

    /// <summary><c>extension_options.single_threshold</c> (0.1): minimal normalised weight of an edge of the path to count as covered.</summary>
    public double SingleThreshold { get; init; } = 0.1;

    /// <summary><c>extension_options.weight_threshold</c> (0.5): minimal total weight of the best extension.</summary>
    public double WeightThreshold { get; init; } = 0.5;

    /// <summary><c>extension_options.priority_coeff</c> (1.5): extensions with weight at least best / this are kept as alternatives (a unique one is required).</summary>
    public double PriorityCoefficient { get; init; } = 1.5;

    /// <summary><c>scaffolder.cl_threshold</c> (0): minimal summed weight of the paired points of a scaffolding candidate.</summary>
    public double ClusterThreshold { get; init; }

    /// <summary><c>scaffolder.var_coeff</c> (3.0): the insert size deviation multiplier of the candidate window and of the "must overlap" bound.</summary>
    public double VarianceCoefficient { get; init; } = 3.0;

    /// <summary><c>scaffolder.use_la_gap_joiner</c> (true): local-alignment (SSW) overlap detection before the Hamming one.</summary>
    public bool UseLocalAlignmentGapJoiner { get; init; } = true;

    /// <summary><c>scaffolder.min_gap_score</c> (0.7).</summary>
    public double MinGapScore { get; init; } = 0.7;

    /// <summary><c>scaffolder.max_can_overlap</c> (1.0): estimated gaps above this times the deviation are not checked for an overlap.</summary>
    public double MaxCanOverlap { get; init; } = 1.0;

    /// <summary><c>scaffolder.short_overlap</c> (6).</summary>
    public int ShortOverlap { get; init; } = 6;

    /// <summary><c>scaffolder.artificial_gap</c> (10): minimal gap inserted when no overlap is found.</summary>
    public int ArtificialGap { get; init; } = 10;

    /// <summary><c>scaffolder.min_overlap_length</c> (10).</summary>
    public int MinOverlapLength { get; init; } = 10;

    /// <summary><c>scaffolder.flank_multiplication_coefficient</c> (0.5).</summary>
    public double FlankMultiplicationCoefficient { get; init; } = 0.5;

    /// <summary><c>scaffolder.flank_addition_coefficient</c> (5).</summary>
    public int FlankAdditionCoefficient { get; init; } = 5;

    /// <summary><c>scaffolder.basic_overlap_coeff</c> (2.0): <c>(int) coefficient * read length</c> is the longest overlap the Hamming joiner tests.</summary>
    public double BasicOverlapCoefficient { get; init; } = 2.0;

    /// <summary><c>overlap_removal.enabled</c> (true).</summary>
    public bool OverlapRemoval { get; init; } = true;

    /// <summary><c>avoid_rc_connections</c> (true): never scaffold an edge to its conjugate and cut paths ending in an interstrand bulge.</summary>
    public bool AvoidReverseComplementConnections { get; init; } = true;

    /// <summary><c>loop_traversal.min_edge_length</c> (1000) / <c>max_component_size</c> (10) / <c>max_path_length</c> (1000); <see cref="LoopTraversal"/> = false disables the stage (it also needs <see cref="Scaffolding"/>).</summary>
    public bool LoopTraversal { get; init; } = true;

    /// <summary><c>loop_traversal.min_edge_length</c> (1000).</summary>
    public int LoopTraversalMinEdgeLength { get; init; } = 1000;

    /// <summary><c>loop_traversal.max_component_size</c> (10).</summary>
    public int LoopTraversalMaxComponentSize { get; init; } = 10;

    /// <summary><c>loop_traversal.max_path_length</c> (1000).</summary>
    public int LoopTraversalMaxPathLength { get; init; } = 1000;

    /// <summary>Upper bound of the gaps the path polisher closes (<c>max_polisher_gap</c>): <c>null</c> = the largest right insert size quantile of the libraries (<c>FindMaxISRightQuantile</c>).</summary>
    public int? MaxPolisherGap { get; init; }

    /// <summary><c>contig_output.output_broken_scaffolds</c> = <c>break_gaps</c> (true, default): the contigs are the scaffolds broken at stretches of N; false = <c>break_all</c> (every overlap shorter than k breaks as well).</summary>
    public bool BreakGapsOnly { get; init; } = true;
}

/// <summary>A path of the final PathExtend result (<c>exSPAnder paths</c>).</summary>
/// <param name="Edges">Edge ids in path order (ids of <see cref="SpadesGraphEdge"/>).</param>
/// <param name="Gaps">Gap before each edge (<c>Gap::gap</c>, 0 for adjacent edges of the graph; the first entry is 0).</param>
/// <param name="Sequence">The scaffold sequence (<c>ScaffoldSequenceMaker</c>; stretches of N fill the gaps).</param>
/// <param name="Coverage">Length-weighted mean coverage of the edges (<c>BidirectionalPath::Coverage</c>).</param>
public sealed record SpadesPathExtendPath(IReadOnlyList<int> Edges, IReadOnlyList<int> Gaps, string Sequence, double Coverage);

/// <summary>Result of <see cref="SequenceAssembler.ExtendSpadesPaths"/>.</summary>
/// <param name="Distances">The <c>DistanceEstimation</c> result the stage ran on.</param>
/// <param name="Scaffolds">The final paths with their scaffold sequences, longest first (<c>scaffolds.fasta</c>; one entry per path pair).</param>
/// <param name="Contigs">The contigs (<c>contigs.fasta</c>): the scaffolds broken at the gaps, deduplicated, longest first.</param>
public sealed record SpadesPathExtendResult(
    SpadesDistanceEstimationResult Distances, IReadOnlyList<SpadesPathExtendPath> Scaffolds, IReadOnlyList<SpadesPathExtendPath> Contigs);

public static partial class SequenceAssembler
{
    /// <summary>
    /// The <c>RepeatResolution</c> stage of SPAdes (PathExtend / exSPAnder, <c>modules/path_extend/pipeline/launcher.cpp</c>, tag v3.15.5) for paired-end libraries on the result of <see cref="EstimateSpadesDistances"/>
    /// (<c>scaffolding_mode old_pe_2015</c>, base mode): <c>MakeSimpleSeeds</c> over the canonical edges (longest first), <c>CompositeExtender</c> growth of every seed in both directions by the extenders in order
    /// <b>SimpleExtender</b> per library (<c>PathCoverWeightCounter</c> over the clustered index, <c>SimpleExtensionChooser</c>: trivial / bulge / no-ideal-info / ambiguous exclusion, weight threshold 0.5, priority 1.5),
    /// <b>ScaffoldingPathExtender</b> per library (<c>ScaffoldingExtensionChooser</c> over the scaffolding index, <c>CompositeGapAnalyzer</c> = local alignment (SSW) + Hamming overlap),
    /// loop-resolving <b>SimpleExtender</b> (<c>investigate_short_loops</c>); then <c>Deduplicate</c>, <c>OverlapRemover</c> (<c>MarkOverlaps</c> + <c>PathSplitter</c>), interstrand-bulge filtering, uncovered edges,
    /// the <c>PathPolisher</c> (<c>DijkstraGapCloser</c>), <c>LoopTraverser</c>, the same finalisation again; the contigs are the scaffolds broken at gaps (<c>ScaffoldBreaker</c>) and deduplicated.
    /// <para><b>Declared deviations:</b> edge ids are those of <see cref="SpadesGraphEdge"/> (SPAdes: ids of its own numbering), so ties SPAdes resolves by id (path order of equal length, the canonical edge of a pair, the order of the outgoing edges of a vertex,
    /// the vertex order of the loop traverser) follow this numbering; the coverage check of <c>CombinedLoopEstimator</c> (flanking coverage of the edge ends, <c>CoverageLoopEstimator</c>) is not available, the paired-info cycle count stands;
    /// mate-pair, long-read / contig libraries, the RNA / meta / plasmid / moleculo pipelines, <c>use_coordinated_coverage</c>, strand-specific selection and path filtration (<c>path_cleaning_presets ""</c> in base mode) are not part of the stage;
    /// the <c>IS</c> unique-edge storage (<c>NeedsUniqueEdgeStorage</c> is false for paired-end only data) is therefore not used.</para>
    /// </summary>
    /// <param name="distances">Result of <see cref="EstimateSpadesDistances"/> (clustered index and scaffolding index per library).</param>
    /// <param name="options">Stage parameters; <c>null</c> = SPAdes defaults.</param>
    /// <exception cref="ArgumentNullException"><paramref name="distances"/> is null.</exception>
    public static SpadesPathExtendResult ExtendSpadesPaths(SpadesDistanceEstimationResult distances, SpadesPathExtendOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(distances);
        options ??= new SpadesPathExtendOptions();
        var pairInfo = distances.PairInfo;
        if (pairInfo.Edges.Count == 0 || distances.Libraries.Count == 0)
            return new SpadesPathExtendResult(distances, Array.Empty<SpadesPathExtendPath>(), Array.Empty<SpadesPathExtendPath>());

        var g = new PeGraph(new SpadesDeGraph(pairInfo.Edges));
        double covSum = 0.0, lenSum = 0.0;
        foreach (int e in g.Edges) { covSum += g.Coverage(e) * g.Length(e); lenSum += g.Length(e); }
        double avgCoverage = covSum / lenSum;
        long totalNucl = pairInfo.Libraries.Sum(l => l.TotalNucleotides);
        int datasetReadLength = pairInfo.Libraries.Max(l => l.ReadLength);

        var libs = new List<(PeLib Clustered, PeLib Scaffolding)>();
        foreach (var d in distances.Libraries)
        {
            var li = pairInfo.Libraries[d.Library];
            libs.Add((new PeLib(g, li.Estimate!, li.ReadLength, d.Clustered, li.TotalNucleotides, d.Library),
                      new PeLib(g, li.Estimate!, li.ReadLength, d.Scaffolding, li.TotalNucleotides, d.Library)));
        }

        long maxIs = libs.Max(l => (long)l.Clustered.IsMax);
        long maxPathDiff = maxIs;
        var seeds = MakeSimpleSeeds(g);
        seeds.SortByLength();
        var map = new PeCoverMap();
        var basic = new List<LoopDetectingExtender>();
        var scaff = new List<LoopDetectingExtender>();
        var loops = new List<LoopDetectingExtender>();
        foreach (var (clus, scf) in libs)
        {
            double libCov = (double)clus.TotalNucleotides / (double)totalNucl * avgCoverage;
            var wc = new PathCoverWeightCounter(clus, new GlobalIdealProvider(clus, libCov), options.NormalizeWeight, options.SingleThreshold);
            basic.Add(new SimpleExtender(g, map, new SimpleChooser(g, wc, options.WeightThreshold, options.PriorityCoefficient), false, clus.IsMax, options.WeightThreshold));
            if (options.Scaffolding)
            {
                var joiners = new List<SpadesGapAnalyzers.IGapAnalyzer>();
                if (options.UseLocalAlignmentGapJoiner)
                    joiners.Add(new SpadesGapAnalyzers.LaGapAnalyzer(g, options.MinOverlapLength, options.FlankMultiplicationCoefficient, options.FlankAdditionCoefficient));
                joiners.Add(new SpadesGapAnalyzers.HammingGapAnalyzer(g, options.MinGapScore, options.ShortOverlap, (int)options.BasicOverlapCoefficient * datasetReadLength));
                var gap = new SpadesGapAnalyzers.CompositeGapAnalyzer(joiners, (int)XMath.Round(options.MaxCanOverlap * scf.IsVariation),
                    (int)XMath.Round(-options.VarianceCoefficient * scf.IsVariation), options.ArtificialGap);
                scaff.Add(new ScaffoldingExtender(g, map, new ScaffoldingChooser(g, scf, options.ClusterThreshold, options.VarianceCoefficient), gap, scf.IsMax, false, options.AvoidReverseComplementConnections));
            }

            var wc2 = new PathCoverWeightCounter(clus, new GlobalIdealProvider(clus, libCov), options.NormalizeWeight, options.SingleThreshold);
            loops.Add(new SimpleExtender(g, map, new SimpleChooser(g, wc2, options.WeightThreshold, options.PriorityCoefficient), true, clus.IsMax, options.WeightThreshold));
        }

        var composite = new CompositeExtender(map, basic.Concat(scaff).Concat(loops).ToList());
        var paths = new PeContainer();
        composite.GrowAll(seeds, paths);

        void FinalizePaths(PeContainer c, PeCoverMap m)
        {
            Deduplicate(g, c, m, 0, maxPathDiff);
            if (options.OverlapRemoval) RemoveOverlaps(g, c, m, 0, maxPathDiff, false, false);
            if (options.AvoidReverseComplementConnections) FilterInterstrandBulges(c);
            AddUncoveredEdges(g, c, m);
            c.SortByLength();
        }

        FinalizePaths(paths, map);
        var closer = new DijkstraGapCloser(g, options.MaxPolisherGap ?? maxIs);
        var contigPaths = PolishPaths(g, paths, new List<DijkstraGapCloser> { closer });
        contigPaths.SortByLength();
        var polishedMap = new PeCoverMap();
        polishedMap.AddPaths(contigPaths, true);
        if (options.Scaffolding && options.LoopTraversal)
        {
            new LoopTraverser(g, polishedMap, options.LoopTraversalMinEdgeLength, options.LoopTraversalMaxComponentSize, options.LoopTraversalMaxPathLength).TraverseAll();
            contigPaths.SortByLength();
        }

        FinalizePaths(contigPaths, polishedMap);

        SpadesPathExtendPath Describe(PePath p) => new(p.Edges.ToList(), p.Gaps.Select(x => x.Value).ToList(), MakeSequence(g, p), p.Coverage());
        var scaffolds = SortOutput(g, contigPaths, Describe);

        int minOverlap = options.BreakGapsOnly ? 0 : g.K;
        var broken = BreakScaffolds(g, contigPaths, minOverlap);
        var brokenMap = new PeCoverMap();
        brokenMap.AddPaths(broken, true);
        Deduplicate(g, broken, brokenMap, 0, 0);
        broken.FilterEmpty();
        broken.SortByLength();
        var contigs = SortOutput(g, broken, Describe);
        return new SpadesPathExtendResult(distances, scaffolds, contigs);
    }

    private static List<SpadesPathExtendPath> SortOutput(PeGraph g, PeContainer paths, Func<PePath, SpadesPathExtendPath> describe)
    {
        var list = new List<SpadesPathExtendPath>();
        foreach (var (p, _) in paths.Data)
        {
            if (p.Length <= 0) continue;
            var d = describe(p);
            if (d.Sequence.Length >= g.K) list.Add(d);
        }

        // ContigWriter::OutputPaths: by length, then by coverage (math::gr), std::sort
        list.Sort(static (a, b) =>
        {
            if (a.Sequence.Length != b.Sequence.Length) return b.Sequence.Length.CompareTo(a.Sequence.Length);
            if (XMath.Gr(a.Coverage, b.Coverage)) return -1;
            return XMath.Gr(b.Coverage, a.Coverage) ? 1 : 0;
        });
        return list;
    }

    /// <summary><see cref="AssembleDeBruijnSpadesDistances"/> followed by <see cref="ExtendSpadesPaths"/>: reads to the contigs and scaffolds of the SPAdes <c>RepeatResolution</c> stage (opt-in; <see cref="AssembleDeBruijnSpades"/> is unchanged).</summary>
    public static SpadesPathExtendResult AssembleDeBruijnSpadesPathExtend(
        IReadOnlyList<string> reads, IReadOnlyList<int> kSizes, IReadOnlyList<SpadesPairedLibrary> libraries,
        double? coverageBound = null, double? meanCoverage = null, bool careful = false,
        SpadesSimplificationOptions? options = null, SpadesPairInfoOptions? pairOptions = null, SpadesDistanceEstimationOptions? distanceOptions = null,
        SpadesPathExtendOptions? pathExtendOptions = null)
        => ExtendSpadesPaths(AssembleDeBruijnSpadesDistances(reads, kSizes, libraries, coverageBound, meanCoverage, careful, options, pairOptions, distanceOptions), pathExtendOptions);
}
