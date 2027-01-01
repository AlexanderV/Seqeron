namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Insert size estimate of one paired library (<c>InsertSizeCounter</c> + <c>find_mean</c> + <c>find_median</c> + <c>GetISInterval</c>, <c>paired_info/is_counter.hpp</c>,
/// <c>insert_size_refiner.hpp</c>): the values SPAdes writes to <c>final.lib_data</c> (<c>insert size mean/deviation/left quantile/right quantile/median/mad/distribution</c>).
/// </summary>
/// <param name="Mean"><c>mean_insert_size</c>: mean of the histogram after two 5-sigma crops (the first around the median, the second around the mean).</param>
/// <param name="Deviation"><c>insert_size_deviation</c>: standard deviation of the same crop.</param>
/// <param name="Median"><c>median_insert_size</c>: median of the histogram cropped to median ± 5 · 1.4826 · MAD.</param>
/// <param name="MedianAbsoluteDeviation"><c>insert_size_mad</c> of the cropped histogram.</param>
/// <param name="LeftQuantile"><c>insert_size_left_quantile</c>: lower end of the 80 % interval of the cropped histogram.</param>
/// <param name="RightQuantile"><c>insert_size_right_quantile</c>.</param>
/// <param name="Distribution"><c>insert_size_distribution</c>: the cropped histogram, insert size → number of read pairs.</param>
public sealed record SpadesInsertSizeEstimate(
    double Mean, double Deviation, double Median, double MedianAbsoluteDeviation, double LeftQuantile, double RightQuantile,
    IReadOnlyDictionary<int, long> Distribution);

/// <summary>An edge of the final SPAdes graph (both strands are listed; <see cref="Conjugate"/> is the id of the reverse-complement edge).</summary>
/// <param name="Id">Edge id (unique within one result, not SPAdes' internal id).</param>
/// <param name="Conjugate">Id of the conjugate edge.</param>
/// <param name="Sequence">Edge sequence (k + length nucleotides).</param>
/// <param name="Length">Edge length in k-mers (<c>Graph::length</c> = sequence length − k).</param>
/// <param name="Coverage">Edge coverage.</param>
public sealed record SpadesGraphEdge(int Id, int Conjugate, string Sequence, int Length, double Coverage)
{
    /// <summary><c>FlankingCoverage::CoverageOfStart</c>: mean coverage of the first <c>flanking_range</c> (55) k-mers of the edge (the coverage of its end is the value of the conjugate edge); <c>null</c> = not known, the coverage is used.</summary>
    public double? FlankingCoverage { get; init; }

    /// <summary>The vertex keys of the edge when the graph was loaded from an assembly graph (vertices come from the links); null = the terminal k-mers of <see cref="Sequence"/>.</summary>
    internal string? StartVertex { get; init; }

    internal string? EndVertex { get; init; }
}

/// <summary>A raw (unclustered) paired-info point: reads of edge <see cref="First"/> and edge <see cref="Second"/> at <see cref="Distance"/> (<c>RawPoint</c>), weight = number of read pairs.</summary>
/// <param name="First">Edge of the first mate.</param>
/// <param name="Second">Edge of the second mate.</param>
/// <param name="Distance">Distance between the starts of the two edges implied by the read pair (k-mer units, <c>LatePairedIndexFiller</c>).</param>
/// <param name="Weight">Summed weight.</param>
public sealed record SpadesRawPairedPoint(int First, int Second, int Distance, double Weight);

/// <summary>Result of the <c>PairInfoCount</c> stage for one paired-end library.</summary>
/// <param name="Library">Index into the libraries that were passed.</param>
/// <param name="Usable">False when SPAdes could not estimate the insert size ("Unable to estimate insert size for paired library", <c>mean_insert_size = 0</c>): no raw index is built and the later stages skip the library.</param>
/// <param name="Estimate">Insert size estimate (<c>null</c> when <paramref name="Usable"/> is false).</param>
/// <param name="TotalPairs">Read pairs processed (<c>hist_counter.total()</c>).</param>
/// <param name="MappedPairs">Pairs counted into the histogram (<c>mapped()</c>: both mates on the same long edge with a positive insert size).</param>
/// <param name="NegativePairs">Pairs on the same long edge with a non-positive insert size (<c>negative()</c>).</param>
/// <param name="DistinctEdgePairs">Number of distinct (edge 1, edge 2) pairs seen over all mapped reads (SPAdes logs a HyperLogLog estimate of it: "Edge pairs").</param>
/// <param name="RawIndex">The raw paired index (both conjugate-symmetric directions); empty when not usable.</param>
public sealed record SpadesLibraryPairInfo(
    int Library, bool Usable, SpadesInsertSizeEstimate? Estimate, long TotalPairs, long MappedPairs, long NegativePairs, long DistinctEdgePairs,
    IReadOnlyList<SpadesRawPairedPoint> RawIndex)
{
    /// <summary>The read paths of a library of a mate-pair-only dataset (<c>HasOnlyMP</c>: no paired-end, unpaired or contig library): SPAdes then maps the library's unpaired reads and both mates of every pair
    /// as single reads (<c>ShouldObtainSingleReadsPaths</c>) and adds a single-read path extender for the library. Null otherwise.</summary>
    public SpadesSingleReadLibrary? SingleReadPaths { get; init; }

    /// <summary><c>unmerged_read_length</c> of the library: the longest read (used by the distance estimation, <c>GraphDistanceFinder</c>).</summary>
    public int ReadLength { get; init; }

    /// <summary><c>total_nucls</c> of the library: the number of nucleotides of all reads of both mates (PathExtend weights a library by its share of the nucleotides, <c>PELaunchSupport::EstimateLibCoverage</c>).</summary>
    public long TotalNucleotides { get; init; }

    /// <summary>Library type: a <see cref="SpadesLibraryType.HighQualityMatePairs"/> raw index is not filtered or rounded, and DistanceEstimation does not process it.</summary>
    public SpadesLibraryType Type { get; init; }

    /// <summary><c>SSCoverageContainer</c> of the library (<c>--rna</c>): mapped (k+1)-mers per base of every edge; null in the other modes.</summary>
    public IReadOnlyDictionary<int, double>? StrandCoverage { get; init; }
}

/// <summary>The <c>distance_estimation.info</c> <c>de</c> parameters read by the <c>PairInfoCount</c> stage (defaults of the file) and <c>min_edge_length_for_is_count</c> of <c>config.info</c>.</summary>
public sealed record SpadesPairInfoOptions
{
    /// <summary>The <c>de</c> block of the config files of <paramref name="mode"/>: <c>--sc</c> (<c>mda_mode.info</c>) sets <c>raw_filter_threshold 0</c> (no raw filtering), every other mode keeps the defaults.</summary>
    public static SpadesPairInfoOptions ForMode(SpadesAssemblyMode mode)
        => mode switch
        {
            SpadesAssemblyMode.SingleCell => new SpadesPairInfoOptions { RawFilterThreshold = 0 },
            // meta_mode.info: raw_filter_threshold 1, min_edge_length_for_is_count 900; PairInfoCount takes no N50 bound in a metagenomic pipeline
            SpadesAssemblyMode.Meta or SpadesAssemblyMode.RnaViral or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral => new SpadesPairInfoOptions { RawFilterThreshold = 1, MinEdgeLengthForInsertSize = SequenceAssembler.SpadesMetaPairInfoMinEdgeLength, BoundByN50 = false },
            // rna_mode.info: raw_filter_threshold 0, min_edge_length_for_is_count 500, calculate_coverage_for_each_lib
            SpadesAssemblyMode.Rna => new SpadesPairInfoOptions { RawFilterThreshold = 0, MinEdgeLengthForInsertSize = SequenceAssembler.SpadesRnaPairInfoMinEdgeLength, LibraryStrandCoverage = true, RnaAlignment = true },
            _ => new SpadesPairInfoOptions(),
        };

    /// <summary><c>calculate_coverage_for_each_lib</c> (<c>rna_mode.info</c>): per-library edge coverage for the coverage extender and the strand selection of the transcripts.</summary>
    public bool LibraryStrandCoverage { get; init; }

    /// <summary>The <c>pacbio_processor</c> of <c>rna_mode.info</c> for the long-read and untrusted-contig libraries (<c>rna_filtering</c>, shorter limits, gap closing for <c>--fl-rna</c> only).</summary>
    public bool RnaAlignment { get; init; }

    /// <summary><c>--ss</c>: with a strand-specific library the coverage is not added to the reverse-complement edge.</summary>
    public SpadesStrandSpecificity StrandSpecificity { get; init; }

    /// <summary>The bound of the insert-size edges is also at least the N50 of the edge lengths (every pipeline but the metagenomic ones).</summary>
    public bool BoundByN50 { get; init; } = true;

    /// <summary><c>min_edge_length_for_is_count</c> (0; 900 for <c>--meta</c>): lower bound of the length of an edge that insert-size pairs must lie on; the stage uses <c>max(this, N50 of the edge lengths)</c> (<c>Nx(graph, 50)</c>).</summary>
    public int MinEdgeLengthForInsertSize { get; init; }

    /// <summary><c>de.raw_filter_threshold</c> (2): a pair of edges is kept only when more than this many read pairs link it (counted through the pair and its conjugate); 0 = no filtering.</summary>
    public int RawFilterThreshold { get; init; } = 2;

    /// <summary><c>de.max_distance_coeff</c> (2.0).</summary>
    public double MaxDistanceCoefficient { get; init; } = 2.0;

    /// <summary><c>de.rounding_coeff</c> (0.5): distances are rounded to <c>min(max_distance_coeff · deviation · rounding_coeff, rounding_threshold)</c>.</summary>
    public double RoundingCoefficient { get; init; } = 0.5;

    /// <summary><c>de.rounding_threshold</c> (0): upper bound of the rounding step (0 = distances are never rounded).</summary>
    public double RoundingThreshold { get; init; }
}

/// <summary>Result of <see cref="SequenceAssembler.AssembleDeBruijnSpadesPairInfo"/>.</summary>
/// <param name="Assembly">The graph's edges as contigs (identical to <see cref="SequenceAssembler.AssembleDeBruijnSpades"/>, SPAdes' <c>before_rr.fasta</c>).</param>
/// <param name="Edges">Both strands of every edge of the final graph.</param>
/// <param name="MinEdgeLengthForEstimation">The edge length bound of the insert size estimation ("Min edge length for estimation").</param>
/// <param name="Libraries">One entry per library, in input order.</param>
public sealed record SpadesPairInfoResult(
    SequenceAssembler.AssemblyResult Assembly, IReadOnlyList<SpadesGraphEdge> Edges, int MinEdgeLengthForEstimation, IReadOnlyList<SpadesLibraryPairInfo> Libraries)
{
    /// <summary>The graph was loaded from <c>--assembly-graph</c> instead of constructed from the reads.</summary>
    public bool AssemblyGraphInput { get; init; }

    /// <summary>No k stage ran (no reads, or every k not smaller than the read length): there is no graph and <c>spades.py</c> has no output files.</summary>
    internal bool NoStageRan { get; init; }

    /// <summary>The <c>spades.py</c> mode of the assembly: <see cref="SequenceAssembler.EstimateSpadesDistances"/> and <see cref="SequenceAssembler.ExtendSpadesPaths"/> take its presets when no options are given.</summary>
    public SpadesAssemblyMode Mode { get; init; }

    /// <summary>The strand specificity the pair info was counted with (<c>--ss</c>); the default of the path extension.</summary>
    public SpadesStrandSpecificity StrandSpecificity { get; init; }

    /// <summary>The contig libraries (<c>--trusted-contigs</c>) mapped on the final graph (<c>HybridLibrariesAligning</c>); their library indices follow the paired libraries. Empty without a contig library.</summary>
    public IReadOnlyList<SpadesContigLibraryPaths> ContigLibraries { get; init; } = Array.Empty<SpadesContigLibraryPaths>();

    /// <summary>The unpaired reads (the <c>-s</c> library) mapped on the final graph (<c>PairInfoCount::ProcessSingleReads</c>); null without unpaired reads.</summary>
    public SpadesSingleReadLibrary? SingleReads { get; init; }

    /// <summary>The second and further unpaired-read libraries (<c>--s2</c>, ...), each mapped on its own.</summary>
    public IReadOnlyList<SpadesSingleReadLibrary> AdditionalSingleReads { get; init; } = Array.Empty<SpadesSingleReadLibrary>();

    /// <summary><c>first_pe_contigs.fasta</c>: the contigs of the preliminary repeat resolution of <c>--meta</c> (<c>two_step_rr</c>), which the second phase uses as a library of its own (<see cref="SpadesContigLibraryPaths.FirstPhaseContigs"/>). Empty in the other modes.</summary>
    public IReadOnlyList<string> FirstPhaseContigs { get; init; } = Array.Empty<string>();

    /// <summary>
    /// <c>--meta</c>: the first of the two repeat resolutions had no usable library (no insert size estimate on the preliminarily simplified graph and no PacBio / Nanopore library). <c>RepeatResolution::run</c>
    /// then returns before it restores <c>pe_params</c>, so the second resolution runs with the <c>prelim_pe</c> settings (<see cref="SpadesPathExtendOptions.KeepPreliminarySettings"/>).
    /// </summary>
    public bool PreliminaryRepeatResolutionSkipped { get; init; }

    /// <summary>The <c>ChromosomeRemoval</c> report of <c>--plasmid</c> (<see cref="SpadesAssemblyMode.Plasmid"/>); <see cref="Edges"/> are then the graph after the removal and <see cref="ExtendSpadesPaths"/> applies
    /// the plasmid rules of path extension. Null in the other modes.</summary>
    public SpadesChromosomeRemovalReport? ChromosomeRemoval { get; init; }

    /// <summary>The reference vertex iteration order of the graph (vertex id order), when known: the PathExtend stage breaks ties over vertices (bounded Dijkstra, <c>LoopTraverser</c> components) in it.</summary>
    internal IReadOnlyDictionary<string, int>? VertexPositions { get; init; }

    /// <summary><c>--meta</c>: the preliminary repeat resolution (its contigs are <c>first_pe_contigs.fasta</c>, its graph <c>strain_graph.gfa</c>); null in the other modes.</summary>
    internal SpadesPathExtendResult? FirstPhaseAssembly { get; init; }

    internal (IReadOnlyList<SpadesGraphEdge> Edges, IReadOnlyDictionary<string, int>? VertexPositions)? SimplifiedGraph { get; init; }
}

public static partial class SequenceAssembler
{
    #region SPAdes PairInfoCount (insert size estimation + raw paired index)

    /// <summary>
    /// The <c>PairInfoCount</c> stage of SPAdes (<c>late_pair_info_count</c>, <c>projects/spades/pair_info_count.cpp</c>, tag v3.15.5) on the final graph of
    /// <see cref="AssembleDeBruijnSpades"/> (after <c>MismatchCorrection</c>): for every paired-end library the reads of both mates are mapped on the graph edges by
    /// <c>BasicSequenceMapper</c> (the k-mer index of all edges + the k-mer map of the glued bulges), the insert size is estimated from the pairs whose mates lie on one edge of
    /// length ≥ <c>max(min_edge_length_for_is_count, N50 of the edge lengths)</c> (<c>InsertSizeCounter</c>: <c>is = start2 − start1 + |read2|</c>, histogram, <c>find_mean</c>/<c>find_median</c>/<c>GetISInterval(0.8)</c>)
    /// and the raw paired index is filled (<c>LatePairedIndexFiller</c>: for every pair of mapped edges the point <c>(read distance + end2 − start1 + mapped1.start − mapped2.end, weight)</c>, weight 1 when the pair of edges
    /// (or its conjugate) is linked by more than <see cref="SpadesPairInfoOptions.RawFilterThreshold"/> read pairs (<c>DEFilter</c>), the point and its conjugate point stored together).
    /// The assembly parameters are those of <see cref="AssembleDeBruijnSpades"/>.
    /// <para><b>Declared deviations:</b> "Edge pairs" is the HyperLogLog estimate of <c>hll::hll&lt;24&gt;</c> (sparse registers; the estimate equals the reference one because the linear-counting branch depends only on the zero-register count); the <c>DEFilter</c> is the counting Bloom filter of the reference (<see cref="SpadesPairHashing"/>, XXH3 of the edge ids), so collisions over-count exactly as in the reference when the edge ids are the reference ids; a library of type <see cref="SpadesLibraryType.MatePairs"/> and a paired-end library whose reads are all shorter than k are
    /// mapped with the BWA-mem mapper (<c>ChooseProperMapper</c>: <see cref="BwaMemIndex"/> over the canonical edges, one <c>lrand48</c> value per aligned read as in the process of <c>spades-core</c>; reference ties between identical edge
    /// sequences follow the port's edge order).</para>
    /// </summary>
    /// <param name="reads">Reads of all libraries (cut at N as in <see cref="AssembleDeBruijnSpades"/>).</param>
    /// <param name="kSizes">Strictly increasing odd k sizes ≥ 3.</param>
    /// <param name="libraries">Paired-end libraries over <paramref name="reads"/> (each: consecutive mates or explicit pairs).</param>
    /// <param name="coverageBound">See <see cref="AssembleDeBruijnSpades"/>.</param>
    /// <param name="meanCoverage">See <see cref="AssembleDeBruijnSpades"/>.</param>
    /// <param name="careful">See <see cref="AssembleDeBruijnSpades"/>.</param>
    /// <param name="options">Simplification options; <c>null</c> = SPAdes defaults.</param>
    /// <param name="pairOptions">Pair info options; <c>null</c> = SPAdes defaults of <paramref name="mode"/> (<see cref="SpadesPairInfoOptions.ForMode"/>).</param>
    /// <param name="mode">See <see cref="AssembleDeBruijnSpades"/> (<c>--sc</c> / <c>--isolate</c>).</param>
    /// <param name="coverageCutoff">See <see cref="AssembleDeBruijnSpades"/> (<c>--cov-cutoff</c>).</param>
    /// <param name="contigLibraries"><c>--trusted-contigs</c> libraries (opt-in): their k-mers join the graph of every k and the contigs are mapped on the final graph (<see cref="SpadesPairInfoResult.ContigLibraries"/>); <c>--untrusted-contigs</c>, <c>--pacbio</c>, <c>--nanopore</c> and <c>--sanger</c> libraries are aligned by the <c>GAligner</c> and may close gaps of the graph before the read mapping.</param>
    /// <exception cref="ArgumentNullException"><paramref name="libraries"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Invalid k sizes, libraries or options.</exception>
    /// <exception cref="ArgumentException">A contig or long-read library without any read (<c>spades.py</c> refuses a dataset without a graph-constructable read library).</exception>
    public static SpadesPairInfoResult AssembleDeBruijnSpadesPairInfo(
        IReadOnlyList<string> reads, IReadOnlyList<int>? kSizes, IReadOnlyList<SpadesPairedLibrary> libraries,
        double? coverageBound = null, double? meanCoverage = null, bool careful = false,
        SpadesSimplificationOptions? options = null, SpadesPairInfoOptions? pairOptions = null,
        SpadesAssemblyMode mode = SpadesAssemblyMode.Default, SpadesCoverageCutoff? coverageCutoff = null,
        IReadOnlyList<SpadesContigLibrary>? contigLibraries = null)
    {
        ArgumentNullException.ThrowIfNull(libraries);
        pairOptions ??= SpadesDefaultPairOptions(mode, options);
        ArgumentOutOfRangeException.ThrowIfNegative(pairOptions.MinEdgeLengthForInsertSize);
        ArgumentOutOfRangeException.ThrowIfNegative(pairOptions.RawFilterThreshold);
        ArgumentOutOfRangeException.ThrowIfNegative(pairOptions.MaxDistanceCoefficient);
        ArgumentOutOfRangeException.ThrowIfNegative(pairOptions.RoundingCoefficient);
        ArgumentOutOfRangeException.ThrowIfNegative(pairOptions.RoundingThreshold);
        if (contigLibraries is { Count: > 0 } && reads is { Count: 0 })
            throw new ArgumentException("spades.py: you should specify at least one unpaired, paired-end, or high-quality mate-pairs library (contig and long-read libraries alone are refused).", nameof(reads));
        return SpadesPairInfoStage(reads, kSizes, libraries, coverageBound, meanCoverage, careful, options, pairOptions, mode, coverageCutoff, contigLibraries, repeatResolution: true);
    }

    /// <summary>The graph stages and <c>PairInfoCount</c>; <paramref name="repeatResolution"/> (<c>rr_enable</c>) also selects the two-step pipeline of <c>--meta</c>.</summary>
    private static SpadesPairInfoResult SpadesPairInfoStage(
        IReadOnlyList<string> reads, IReadOnlyList<int>? kSizes, IReadOnlyList<SpadesPairedLibrary> libraries, double? coverageBound, double? meanCoverage, bool careful,
        SpadesSimplificationOptions? options, SpadesPairInfoOptions pairOptions, SpadesAssemblyMode mode, SpadesCoverageCutoff? coverageCutoff,
        IReadOnlyList<SpadesContigLibrary>? contigLibraries, bool repeatResolution, string? assemblyGraph = null)
    {
        var firstDistributions = new List<IReadOnlyDictionary<int, long>?>();
        var firstAssembly = new List<SpadesPathExtendResult>();
        Func<SpadesRun, IReadOnlyList<string>>? firstPhase = repeatResolution && mode == SpadesAssemblyMode.Meta ? r => SpadesMetaFirstPhase(r, libraries, pairOptions, firstDistributions, firstAssembly, contigLibraries) : null;
        var (assembly, run) = AssembleSpadesCore(reads, kSizes, coverageBound, meanCoverage, careful, 0, options, libraries.Count > 0 ? libraries[0] : null, libraries.Skip(1).ToList(), mode, coverageCutoff, contigLibraries, firstPhase, assemblyGraph);
        if (run == null)
        {
            // no graph (no reads, or every k >= the read length): one unusable entry per paired library of a dataset with reads, as for a graph without edges
            var unusable = (reads?.Count ?? 0) == 0
                ? new List<SpadesLibraryPairInfo>()
                : libraries.Where(l => l.Type != SpadesLibraryType.SingleReads)
                    .Select((l, i) => new SpadesLibraryPairInfo(i, false, null, 0, 0, 0, 0, Array.Empty<SpadesRawPairedPoint>()) { Type = l.Type }).ToList();
            return new SpadesPairInfoResult(assembly, Array.Empty<SpadesGraphEdge>(), 0, unusable) { Mode = mode, StrandSpecificity = pairOptions.StrandSpecificity, NoStageRan = true };
        }

        // RepeatResolution::HasValidLibs of the first resolution (F4051): the distributions are null for the libraries without an insert size estimate
        bool preliminarySkipped = firstDistributions.Count > 0 && firstDistributions.TrueForAll(d => d == null) && contigLibraries is not { Count: > 0 };
        return SpadesPairInfoOfRun(run, assembly, libraries, pairOptions, contigLibraries, firstDistributions)
            with { Mode = mode, StrandSpecificity = pairOptions.StrandSpecificity, PreliminaryRepeatResolutionSkipped = preliminarySkipped, FirstPhaseAssembly = firstAssembly.LastOrDefault() };
    }

    /// <summary><c>HybridLibrariesAligning</c> + <c>PairInfoCount</c> on the graph of <paramref name="run"/>.</summary>
    private static SpadesPairInfoResult SpadesPairInfoOfRun(SpadesRun run, AssemblyResult assembly, IReadOnlyList<SpadesPairedLibrary> libraries,
        SpadesPairInfoOptions pairOptions, IReadOnlyList<SpadesContigLibrary>? contigLibraries, IReadOnlyList<IReadOnlyDictionary<int, long>?>? previousDistributions = null)
    {
        var graph = run.Graph!;
        var random = new BwaLrand48();       // the lrand48 stream of the process: one value per read the BWA-mem mapper aligns
        // HybridLibrariesAligning: the GAligner libraries close gaps of the graph before anything is mapped on it
        var hybrid = graph.AlignHybridLibraries(contigLibraries ?? Array.Empty<SpadesContigLibrary>(), random, pairOptions.RnaAlignment);
        var edges = graph.PairInfoEdges();
        int threshold = pairOptions.BoundByN50 ? Math.Max(pairOptions.MinEdgeLengthForInsertSize, graph.NxEdgeLength(50)) : pairOptions.MinEdgeLengthForInsertSize;
        var infos = new List<SpadesLibraryPairInfo>();
        var bwa = new Lazy<SpadesBwaMapper>(() => new SpadesBwaMapper(edges.Count == 0 ? null : new SpadesDeGraph(edges), random));        // the BWAIndex of ChooseProperMapper
        var paired = libraries.Where(l => l.Type != SpadesLibraryType.SingleReads).ToList();
        // HasOnlyMP skips the path-extend-contigs libraries
        bool onlyMatePairs = run.SingleLibraries.Count == 0 && (contigLibraries?.All(l => l.Type == SpadesContigLibraryType.PathExtendContigs) ?? true) && paired.All(l => IsSpadesMatePair(l.Type));
        for (int li = 0; li < paired.Count; li++)
        {
            var info = graph.CountPairInfo(li, paired[li], run.ReadPairs![li], threshold, pairOptions, bwa,
                previousDistributions != null && li < previousDistributions.Count ? previousDistributions[li] : null);
            // PairInfoCount::run: a library whose insert size could not be estimated is skipped altogether (`continue`)
            if (onlyMatePairs && info.Usable)
            {
                // single_binary_readers(including_paired_and_merged)
                var reads1 = run.ReadPairs[li].Singles.Concat(run.ReadPairs[li].Pairs.SelectMany(p => new[] { p.First, p.Second })).Concat(run.ReadPairs[li].Merged.Select(m => m.Read)).ToList();
                info = info with { SingleReadPaths = graph.MapSingleReads(reads1, paired[li].Type == SpadesLibraryType.MatePairs ? bwa.Value : null) };
            }

            if (pairOptions.LibraryStrandCoverage)
                info = info with { StrandCoverage = graph.StrandCoverage(run.ReadPairs![li].Pairs.SelectMany(p => new[] { p.First, p.Second }).Concat(run.ReadPairs[li].Singles).Concat(run.ReadPairs[li].Merged.Select(m => m.Read)), pairOptions.StrandSpecificity == SpadesStrandSpecificity.None) };
            infos.Add(info);
        }

        SpadesSingleReadLibrary SingleLibrary(IReadOnlyList<string> l, int i)
        {
            if (run.Metagenomic)
                return new SpadesSingleReadLibrary(Array.Empty<SpadesReadPath>(), l.Sum(r => (long)r.Length), l.Count == 0 ? 0 : l.Max(r => r.Length)) { Mapped = false };
            var library = graph.MapSingleReads(l);
            return pairOptions.LibraryStrandCoverage && paired.Count == 0 && i == 0
                ? library with { StrandCoverage = graph.StrandCoverage(l, pairOptions.StrandSpecificity == SpadesStrandSpecificity.None) }
                : library;
        }

        var singles = run.SingleLibraries.Select(SingleLibrary).ToList();
        var contigPaths = new List<SpadesContigLibraryPaths>();
        for (int ci = 0; contigLibraries != null && ci < contigLibraries.Count; ci++)
        {
            var library = contigLibraries[ci];
            IReadOnlyList<SpadesContigPath> paths = Array.Empty<SpadesContigPath>();
            if (library.Type == SpadesContigLibraryType.Trusted)
                paths = graph.MapTrustedContigs(library.Contigs.SelectMany(PreprocessContig).ToList());
            else if (library.Type == SpadesContigLibraryType.PathExtendContigs)
                paths = graph.MapFirstPhaseContigs(library.Contigs.SelectMany(PreprocessContig).ToList());
            else if (hybrid.TryGetValue(ci, out var storage))
                paths = storage.Paths.Select(p => new SpadesContigPath(p.Path, new int[p.Path.Length], new string?[p.Path.Length]) { Weight = p.Weight }).ToList();
            contigPaths.Add(new SpadesContigLibraryPaths(paired.Count + ci, library.Type, paths));
        }

        // SecondPhaseSetup: the first-phase contigs are a further library (PathExtendContigs)
        if (run.FirstPhaseContigs is { } firstContigs)
            contigPaths.Add(new SpadesContigLibraryPaths(paired.Count + contigPaths.Count, SpadesContigLibraryType.PathExtendContigs, graph.MapFirstPhaseContigs(firstContigs)) { FirstPhaseContigs = true });

        return new SpadesPairInfoResult(assembly, edges, threshold, infos) { ContigLibraries = contigPaths, SingleReads = singles.Count > 0 ? singles[0] : null, AdditionalSingleReads = singles.Skip(1).ToList(), VertexPositions = graph.ReferenceVertexPositions(), ChromosomeRemoval = run.ChromosomeRemoval, FirstPhaseContigs = run.FirstPhaseContigs ?? Array.Empty<string>(), SimplifiedGraph = run.SimplifiedGraph, AssemblyGraphInput = run.LoadedGraph };
    }

    private sealed partial class SpadesGraph
    {
        /// <summary>All edges (both strands) as public records.</summary>
        public List<SpadesGraphEdge> PairInfoEdges()
            => EdgeIds.Select(e => LoadedEnds(_edges[e]) is var (s, t)
                ? new SpadesGraphEdge(e, _edges[e].Conj, _edges[e].Seq, Length(e), Cov(e)) { FlankingCoverage = FlankCov(e), StartVertex = s, EndVertex = t }
                : null!).ToList();

        /// <summary><c>Nx(graph, percent)</c> (<c>basic_graph_stats.hpp</c>) over all edges of both strands, lengths in k-mers.</summary>
        public int NxEdgeLength(double percent)
        {
            var lengths = new List<long>();
            long sum = 0;
            foreach (int e in EdgeIds)
            {
                lengths.Add(Length(e));
                sum += Length(e);
            }

            lengths.Sort();
            double lenPerc = (1.0 - percent * 0.01) * (double)sum;
            foreach (long l in lengths)
            {
                if ((double)l >= lenPerc) return (int)l;
                lenPerc -= (double)l;
            }

            return 0;
        }

        /// <summary>One library of <c>PairInfoCount::run</c>: <c>CollectLibInformation</c>, the <c>DEFilter</c> pass and the <c>LatePairedIndexFiller</c> pass.</summary>
        public SpadesLibraryPairInfo CountPairInfo(int libraryIndex, SpadesPairedLibrary library, SpadesReadPairs readPairs, int edgeLengthThreshold, SpadesPairInfoOptions o, Lazy<SpadesBwaMapper> bwaMapper,
            IReadOnlyDictionary<int, long>? previousDistribution = null)
        {
            int k1 = _k + 1;
            // data.unmerged_read_length / total_nucls of the read converter: the pairs and the library's single reads
            int maxReadLength = Math.Max(readPairs.SingleMaxLength, readPairs.Pairs.Count == 0 ? 0 : readPairs.Pairs.Max(p => Math.Max(p.First.Length, p.Second.Length)));
            long totalNucleotides = readPairs.SingleNucleotides + readPairs.Pairs.Sum(p => (long)p.First.Length + p.Second.Length) + readPairs.Merged.Sum(m => (long)m.Read.Length);
            // maxReadLength is the unmerged read length; the merged reads join the pairs of every PairInfoCount pass as unmerged pairs
            var (pairs, trimOffsets) = readPairs.WithUnmerged(maxReadLength);
            // ChooseProperMapper: mate-pair libraries and paired-end libraries of reads shorter than k are mapped with the BWA-mem mapper (the SPAdes pass over the library maps every pair again for each stage)
            bool useBwa = library.Type == SpadesLibraryType.MatePairs || (maxReadLength < _k && library.Type == SpadesLibraryType.PairedEnd);
            var index = BuildEdgeIndex();
            NormalizeKmerMap();
            (List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)> P1, List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)> P2, int Read2Length, int TrimOffset)[] MapPairs()
            {
                var list = new (List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)> P1, List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)> P2, int Read2Length, int TrimOffset)[pairs.Count];
                void Map(int i)
                {
                    var (r1, r2) = pairs[i];
                    var p1 = useBwa ? bwaMapper.Value.AlignSequence(r1) : MapSequence(r1, k1, index);
                    var p2 = useBwa ? bwaMapper.Value.AlignSequence(r2) : MapSequence(r2, k1, index);
                    list[i] = (p1, p2, r2.Length, trimOffsets?[i] ?? 0);
                }

                // BasicSequenceMapper only reads the graph, so the pairs are mapped in parallel; the BWA mapper is used by one thread
                if (useBwa)
                    for (int i = 0; i < list.Length; i++) Map(i);
                else
                    Parallel.For(0, list.Length, Map);
                return list;
            }

            var mapped = MapPairs();
            long total = 0, counted = 0, negative = 0;
            var hist = new SortedDictionary<int, long>();
            var hll = new SpadesPairHashing.HyperLogLog();
            foreach (var (path1, path2, read2Length, trimOffset) in mapped)
            {
                total++;
                foreach (var a in path1)
                    foreach (var b in path2)
                        hll.Add(SpadesPairHashing.EdgePairHash(a.edge, b.edge));
                // InsertSizeCounter::ProcessPairedRead: is_delta = first.GetLeftOffset() + second.GetRightOffset() (the N trimming)
                if (path1.Count == 1 && path2.Count == 1 && path1[0].edge == path2[0].edge && Length(path1[0].edge) >= edgeLengthThreshold)
                {
                    int start1 = path1[0].mapStart - path1[0].initStart;
                    int start2 = path2[0].mapStart - path2[0].initStart;
                    int insert = start2 - start1 + read2Length + trimOffset;
                    if (insert > 0)
                    {
                        hist[insert] = hist.GetValueOrDefault(insert) + 1;
                        counted++;
                    }
                    else
                    {
                        negative++;
                    }
                }
            }

            long distinctEdgePairs = (long)hll.Cardinality();      // "Edge pairs": the HyperLogLog estimate (size_t cast)
            var empty = Array.Empty<SpadesRawPairedPoint>();
            if (counted == 0)
                return new SpadesLibraryPairInfo(libraryIndex, false, null, total, counted, negative, distinctEdgePairs, empty) { ReadLength = maxReadLength, TotalNucleotides = totalNucleotides, Type = library.Type };
            var estimate = EstimateInsertSize(hist, previousDistribution);
            if (estimate.Median < _k + 2 || estimate.Distribution.Count == 0)
                return new SpadesLibraryPairInfo(libraryIndex, false, null, total, counted, negative, distinctEdgePairs, empty) { ReadLength = maxReadLength, TotalNucleotides = totalNucleotides, Type = library.Type };

            // DEFilter: (e1, e2) and (conj e2, conj e1) of every combination of mapped edges, counted by the counting Bloom filter of 12 * "Edge pairs" 2-bit cells
            SpadesPairHashing.CountingBloomFilter? filter = null;
            if (o.RawFilterThreshold > 0 && library.Type == SpadesLibraryType.PairedEnd)       // "Only filter paired-end libraries" (pair_info_count.cpp)
            {
                filter = new SpadesPairHashing.CountingBloomFilter(12UL * (ulong)distinctEdgePairs);
                foreach (var (p1, p2, _, _) in useBwa ? MapPairs() : mapped)         // the DEFilter pass maps the library again
                {
                    foreach (var a in p1)
                    {
                        foreach (var b in p2)
                        {
                            filter.Add(a.edge, b.edge);
                            filter.Add(_edges[b.edge].Conj, _edges[a.edge].Conj);
                        }
                    }
                }
            }

            uint roundThreshold = filter == null ? 0u : (uint)Math.Min(o.MaxDistanceCoefficient * estimate.Deviation * o.RoundingCoefficient, o.RoundingThreshold);
            int readDistance = (int)(long)estimate.Mean;       // paired_binary_readers(..., (size_t) data.mean_insert_size, ...)
            var raw = new Dictionary<(int, int), SortedDictionary<int, double>>();
            foreach (var (p1, p2, read2Length, trimOffset) in useBwa ? MapPairs() : mapped)        // the paired-index pass maps the library once more
            {
                foreach (var a in p1)
                {
                    foreach (var b in p2)
                    {
                        double weight = filter == null || filter.Lookup(a.edge, b.edge) > o.RawFilterThreshold ? 1.0 : 0.0;
                        if (!(weight > 0.0)) continue;
                        // PairedRead::distance() = corrected_insert_size() - second.size() (paired_read.hpp), the insert being (size_t) mean_insert_size (F1000)
                        long kmerDistance = (long)readDistance - trimOffset - read2Length + b.initEnd - a.initStart;
                        int edgeDistance = (int)kmerDistance + a.mapStart - b.mapEnd;
                        if (roundThreshold > 1)
                            edgeDistance = (int)Math.Round(edgeDistance / (double)roundThreshold, MidpointRounding.AwayFromZero) * (int)roundThreshold;
                        AddRawPoint(raw, a.edge, b.edge, edgeDistance, weight);
                    }
                }
            }

            var points = new List<SpadesRawPairedPoint>();
            foreach (var ((e1, e2), h) in raw.OrderBy(x => x.Key.Item1).ThenBy(x => x.Key.Item2))
                foreach (var (d, w) in h)
                    points.Add(new SpadesRawPairedPoint(e1, e2, d, w));
            return new SpadesLibraryPairInfo(libraryIndex, true, estimate, total, counted, negative, distinctEdgePairs, points) { ReadLength = maxReadLength, TotalNucleotides = totalNucleotides, Type = library.Type };
        }

        /// <summary><c>PairedBufferBase::Add</c>: the point of (e1, e2) and, in gap-normalised form (<c>d − length(e1)</c>), the point of the conjugate pair (conj e2, conj e1); a self-conjugate pair gets the point twice.</summary>
        private void AddRawPoint(Dictionary<(int, int), SortedDictionary<int, double>> raw, int e1, int e2, int distance, double weight)
        {
            int c1 = _edges[e1].Conj, c2 = _edges[e2].Conj;
            bool selfConjugate = e1 == c2;
            Put((e1, e2), distance, selfConjugate ? 2 * weight : weight);
            if (!selfConjugate)
                Put((c2, c1), distance - Length(e1) + Length(e2), weight);

            void Put((int, int) key, int d, double w)
            {
                if (!raw.TryGetValue(key, out var h)) raw[key] = h = new SortedDictionary<int, double>();
                h[d] = h.GetValueOrDefault(d) + w;
            }
        }
    }

    /// <summary><c>find_median</c> + <c>find_mean</c> + <c>GetISInterval(0.8, ...)</c> of <c>insert_size_refiner.hpp</c> on an insert size histogram.</summary>
    private static SpadesInsertSizeEstimate EstimateInsertSize(SortedDictionary<int, long> hist, IReadOnlyDictionary<int, long>? previousDistribution = null)
    {
        double MedianOf(SortedDictionary<int, long> h)
        {
            double s = 0;
            foreach (var kv in h) s += kv.Value;
            double sum = s;
            foreach (var kv in h)
            {
                sum -= kv.Value;
                if (sum <= s / 2) return kv.Key;
            }

            return -1;
        }

        double Mad(SortedDictionary<int, long> h, double median)
        {
            var h2 = new SortedDictionary<int, long>();
            foreach (var kv in h)
                h2[Math.Abs(kv.Key - (int)median)] = kv.Value;       // hist2[x] = count: a later key overwrites an earlier one with the same distance
            return MedianOf(h2);
        }

        // find_mean on the full histogram
        double med = MedianOf(hist);
        double mad = Mad(hist, med);
        double low = med - 5.0 * 1.4826 * mad, high = med + 5.0 * 1.4826 * mad;
        (double mean, double delta) Moments(double lo, double hi)
        {
            long n = 0;
            double sum = 0, sum2 = 0;
            foreach (var kv in hist)
            {
                if (kv.Key < lo || kv.Key > hi) continue;
                n += kv.Value;
                sum += kv.Value * 1.0 * kv.Key;
                sum2 += kv.Value * 1.0 * kv.Key * kv.Key;
            }

            double m = sum / n;
            return (m, Math.Sqrt(sum2 / n - m * m));
        }

        var (mean, delta) = Moments(low, high);
        (mean, delta) = Moments(mean - 5 * delta, mean + 5 * delta);

        // find_median: crop to median +- 5 * 1.4826 * MAD, then median and MAD of the crop
        // hist_crop inserts into the library's insert_size_distribution with std::map::insert: what an earlier estimation of the same library left there (the first phase of --meta) stays,
        // only new insert sizes are added, and the median, MAD and quantiles are those of the merged map
        var cropped = previousDistribution == null ? new SortedDictionary<int, long>() : new SortedDictionary<int, long>(previousDistribution.ToDictionary(kv => kv.Key, kv => kv.Value));
        foreach (var kv in hist)
            if (kv.Key >= low && kv.Key <= high) cropped.TryAdd(kv.Key, kv.Value);
        double median = MedianOf(cropped);
        double croppedMad = Mad(cropped, median);

        // GetISInterval(0.8, cropped)
        double total = 0;
        foreach (var kv in cropped) total += kv.Value;
        double lval = total * (1 - 0.8) / 2, rval = total * (1 + 0.8) / 2;
        double isMin = cropped.Keys.First(), isMax = cropped.Keys.Last(), cumulative = 0;
        foreach (var kv in cropped)
        {
            if (cumulative <= lval) isMin = kv.Key;
            else if (cumulative <= rval) isMax = kv.Key;
            cumulative += kv.Value;
        }

        return new SpadesInsertSizeEstimate(mean, delta, median, croppedMad, isMin, isMax, cropped);
    }

    #endregion
}
