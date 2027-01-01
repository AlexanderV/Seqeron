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
    /// <summary>The <c>pe.params</c> block of the config files of <paramref name="mode"/>: <c>--sc</c> (<c>mda_mode.info</c>) sets <c>extension_options.single_threshold 0.3</c> and <c>weight_threshold 0.6</c>; the other modes keep the defaults.</summary>
    public static SpadesPathExtendOptions ForMode(SpadesAssemblyMode mode)
        => mode switch
        {
            SpadesAssemblyMode.Moleculo => SequenceAssembler.SpadesMoleculoPathExtendOptions(),
            SpadesAssemblyMode.SingleCell => new SpadesPathExtendOptions { SingleThreshold = 0.3, WeightThreshold = 0.6, OldScaffoldingMode = true, UnevenDepth = true },
            SpadesAssemblyMode.Meta or SpadesAssemblyMode.RnaViral or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral => SequenceAssembler.SpadesMetaPathExtendOptions(),
            SpadesAssemblyMode.Rna => SequenceAssembler.SpadesRnaPathExtendOptions(),
            _ => new SpadesPathExtendOptions(),
        };

    /// <summary><c>max_path_diff</c> of the path deduplication and overlap removal; null = the largest right insert-size quantile of the libraries; 0 in metagenomic pipelines (<c>--meta</c>).</summary>
    public long? MaxPathDifference { get; init; }

    /// <summary>
    /// <c>--meta</c> after a skipped first repeat resolution (<see cref="SpadesPairInfoResult.PreliminaryRepeatResolutionSkipped"/>): true (reference, <c>spades.py</c> 3.15.5) = the second resolution keeps
    /// <c>prelim_pe</c>'s <see cref="OldScaffoldingMode"/> true, <see cref="OverlapRemoval"/> false and <see cref="UseCoordinatedCoverage"/> false whatever these options say; false = these options as given.
    /// No effect otherwise.
    /// </summary>
    public bool KeepPreliminarySettings { get; init; } = true;

    /// <summary><c>overlap_removal.cut_all</c> (false; true for <c>--meta</c>): overlaps are cut from both paths.</summary>
    public bool OverlapRemovalCutAll { get; init; }

    /// <summary><c>long_reads.meta_untrusted_contigs</c>: the chooser parameters of the first-phase contigs of <c>--meta</c>.</summary>
    public SpadesLongReadsOptions FirstPhaseContigsLongReads { get; init; } = new(0.0, 10000.0, 10000.0, 200);

    /// <summary>
    /// <c>pe.params.scaffolding_mode old</c> (<c>mda_mode.info</c>, i.e. <c>--sc</c>; F1843): <c>NeedsUniqueEdgeStorage</c> is false (no unique-edge storage at all), the launcher "will not use mate-pairs in this mode" and
    /// "will not use new long read scaffolding algorithm": hq-mate-pair libraries add no extender (their paired index still reaches the library list of the polisher and the gap and insert limits),
    /// trusted-contig libraries keep only the <c>TrustedContigsExtensionChooser</c> extender (no <c>LongReadsLibConnectionCondition</c> scaffolder).
    /// </summary>
    public bool OldScaffoldingMode { get; init; }

    /// <summary>
    /// <c>uneven_depth</c> (<c>mode mda</c>, i.e. <c>--sc</c>; F1844): <c>ExtendersGenerator::MakePEExtender</c> builds its weight counter on a <c>CoverageAwareIdealInfoProvider</c> (the coverage of the path = the minimum edge coverage along it)
    /// instead of the <c>GlobalCoverageAwareIdealInfoProvider</c> (library coverage), and the <c>LongReadsUniqueEdgeAnalyzer</c> of the trusted-contig chooser skips <c>FindAllUniqueCoverageEdges</c>.
    /// </summary>
    public bool UnevenDepth { get; init; }

    /// <summary><c>mode moleculo</c>: the paired-end extender of a library is <c>MakeLongEdgePEExtender</c> (<c>LongEdgeExtensionChooser</c>: path edges shorter than 200 are not counted; ideal pair info without coverage
    /// scaling) and the short-loop extender uses the <c>CoverageAwareIdealInfoProvider</c>.</summary>
    public bool LongEdgeExtension { get; init; }

    /// <summary><c>multi_path_extend</c> (<c>rna_mode.info</c>): the paired libraries also get the coverage extender and the <c>RNAExtensionChooser</c> <c>MultiExtender</c>, the unpaired and contig libraries the
    /// <c>LongReadsRNAExtensionChooser</c>, and the scaffolder is the <c>RNAScaffoldingPathExtender</c> over the unclustered paired index.</summary>
    public bool MultiPathExtend { get; init; }

    /// <summary><c>--ss</c>: every path is turned to the strand with the higher coverage (<c>rf</c>: the antisense coverage) of the first library.</summary>
    public SpadesStrandSpecificity StrandSpecificity { get; init; }

    /// <summary><c>use_coordinated_coverage</c> (false in every shipped config; F1840): appends the <c>MakeCoordCoverageExtender</c> of library 0 (<c>CoverageAwareIdealInfoProvider</c>, <c>IdealBasedExtensionChooser</c> joined with the <c>CoordinatedCoverageExtensionChooser</c>) after all other extenders.</summary>
    public bool UseCoordinatedCoverage { get; init; }

    /// <summary><c>coordinated_coverage.max_edge_length_repeat</c> (300): edges up to this length belong to a repeat component.</summary>
    public int CoordinatedCoverageMaxEdgeLength { get; init; } = 300;

    /// <summary><c>coordinated_coverage.delta</c> (0.5): an edge is compatible when its coverage is at least path coverage times this.</summary>
    public double CoordinatedCoverageDelta { get; init; } = 0.5;

    /// <summary><c>coordinated_coverage.min_path_len</c> (1000): shorter paths are not extended by this chooser.</summary>
    public int CoordinatedCoverageMinPathLength { get; init; } = 1000;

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

    /// <summary><c>scaffolding2015.unique_length_upper_bound</c> (2000): the minimal length of the edges of the main unique-edge storage is the larger of this and the largest mean insert size of the mate-pair libraries (<c>FindMaxMPIS</c>); only used with mate-pair libraries.</summary>
    public int UniqueLengthUpperBound { get; init; } = 2000;

    /// <summary><c>scaffolding2015.unique_length_lower_bound</c> (500): the shortest storage of the series of decreasing lengths (<c>max(this, UniqueLengthStep)</c>).</summary>
    public int UniqueLengthLowerBound { get; init; } = 500;

    /// <summary><c>scaffolding2015.unique_length_step</c> (300): the series of unique-edge storages (and so mate-pair extenders) goes from the main length minus this down by this step.</summary>
    public int UniqueLengthStep { get; init; } = 300;

    /// <summary><c>uniqueness_analyser.unique_coverage_variation</c> (0.5): an edge is unique when its coverage lies strictly within the median of the long edges times (1 +- this).</summary>
    public double UniqueCoverageVariation { get; init; } = 0.5;

    /// <summary><c>uniqueness_analyser.enabled</c> (true): detect the uniformity of the coverage (<c>CoverageUniformityAnalyzer</c>) and raise the main unique length to the mate-pair insert size; false = both stay as configured.</summary>
    public bool UniquenessAnalyser { get; init; } = true;

    /// <summary><c>scaffold_graph { construct, output }</c> (false in every shipped configuration): when set, the result carries <see cref="SpadesPathExtendResult.ScaffoldGraph"/>. Contigs and scaffolds do not change.</summary>
    public SpadesScaffoldGraphOptions? ScaffoldGraph { get; init; }

    /// <summary><c>uniqueness_analyser.nonuniform_coverage_variation</c> (50): the variation used when the coverage of the long edges is not uniform.</summary>
    public double NonuniformCoverageVariation { get; init; } = 50;

    /// <summary><c>uniqueness_analyser.uniformity_fraction_threshold</c> (0.8): the share of the long-edge length near the median that makes the coverage uniform (strictly greater).</summary>
    public double UniformityFractionThreshold { get; init; } = 0.8;

    /// <summary><c>extension_options.max_repeat_length</c> (8000): an edge longer than this is unique for <c>LongReadsUniqueEdgeAnalyzer</c> (contig / long-read libraries); also the length from which an edge counts for the coverage-based uniqueness.</summary>
    public int MaxRepeatLength { get; init; } = 8000;

    /// <summary><c>long_reads.contigs</c> of <c>pe_params.info</c> (trusted contigs): <c>filtering</c> 0.0, <c>weight_priority</c> 1.5, <c>unique_edge_priority</c> 2.0, <c>min_significant_overlap</c> 0.</summary>
    public SpadesLongReadsOptions ContigsLongReads { get; init; } = new(0.0, 1.5, 2.0, 0);

    /// <summary><c>long_reads.pacbio_reads</c> of <c>pe_params.info</c> (<c>--pacbio</c>, <c>--nanopore</c>, <c>--sanger</c>): <c>filtering</c> 2.5, <c>weight_priority</c> 1.2, <c>unique_edge_priority</c> 5.0, <c>min_significant_overlap</c> 0.</summary>
    public SpadesLongReadsOptions PacBioLongReads { get; init; } = new(2.5, 1.2, 5.0, 0);

    /// <summary><c>long_reads.single_reads</c> of <c>pe_params.info</c> (the single-read library, <c>-s</c>): <c>filtering</c> 1.25, <c>weight_priority</c> 5.0, <c>unique_edge_priority</c> 10000, <c>min_significant_overlap</c> 0.</summary>
    public SpadesLongReadsOptions SingleReadsLongReads { get; init; } = new(1.25, 5.0, 10000.0, 0);

    /// <summary><c>scaffolding2015.relative_weight_cutoff</c> (2.0): <c>ExtensionChooser2015</c> keeps the next-best unique edge only when twice its weight exceeds the weight of the better one.</summary>
    public double RelativeWeightCutoff { get; init; } = 2.0;

    /// <summary><c>scaffolding2015.graph_connectivity_max_edges</c> (200000): the connectivity bonus of <c>ExtensionChooser2015</c> (weight times 2 for unique edges reachable in the graph) is used when the graph has at most this many vertices.</summary>
    public int GraphConnectivityMaxEdges { get; init; } = 200000;

    /// <summary>
    /// <c>path_cleaning_presets</c> (default none, as the base pipeline): the preset named <c>default</c> cleans the final paths (so the scaffolds and the contigs); every other preset leaves its cleaned copy of the final
    /// paths in <see cref="SpadesPathExtendResult.FilteredPaths"/> (<c>&lt;name&gt;_filtered_final_paths.fasta</c>). The presets are visited in the order of their names.
    /// </summary>
    public IReadOnlyList<SpadesPathFiltration> PathFiltrations { get; init; } = Array.Empty<SpadesPathFiltration>();

    /// <summary><c>contig_output.output_broken_scaffolds</c> = <c>break_gaps</c> (true, default): the contigs are the scaffolds broken at stretches of N; false = <c>break_all</c> (every overlap shorter than k breaks as well).</summary>
    public bool BreakGapsOnly { get; init; } = true;
}

/// <summary>A <c>long_reads</c> block of <c>pe_params.info</c> (<c>pe_config::LongReads</c>).</summary>
/// <param name="Filtering"><c>filtering</c>: minimal total weight of the best extension.</param>
/// <param name="WeightPriority"><c>weight_priority</c>: the best extension wins when its weight exceeds this multiple of the second best (weaker ones, below best / this, are dropped).</param>
/// <param name="UniqueEdgePriority"><c>unique_edge_priority</c>: the weight ratio at which diverging contig paths still leave an edge unique.</param>
/// <param name="MinSignificantOverlap"><c>min_significant_overlap</c>: a unique edge supports an extension only when it is at least this long.</param>
public sealed record SpadesLongReadsOptions(double Filtering, double WeightPriority, double UniqueEdgePriority, long MinSignificantOverlap);

/// <summary>
/// A path-cleaning preset (<c>path_cleaning_presets</c>, the <c>path_cleaning</c> / <c>&lt;name&gt;_path_cleaning</c> blocks of <c>pe_params.info</c>; only <c>rna_mode.info</c> of the shipped configs defines them, as <c>default</c>, <c>soft</c> and <c>hard</c>):
/// <c>PathExtendLauncher::CleanPaths</c> removes the paths of at most <c>max(rel_cutoff * RL, min_length) - k</c> bases, those of at most <c>max(rel_low_covered_cutoff * RL, min_length_for_low_covered) - k</c> bases
/// whose edges all have a coverage of at most <c>min_coverage</c>, and the isolated paths (at most two edges, a start without incoming and an end without outgoing edges) of at most
/// <c>max(rel_isolated_cutoff * RL, isolated_min_length) - k</c> bases with all coverages at most <c>isolated_min_cov</c> (<c>RL</c> = the read length of the dataset).
/// </summary>
public sealed record SpadesPathFiltration(
    string Name, int MinLength, double RelativeCutoff, int IsolatedMinLength, double IsolatedMinCoverage, double RelativeIsolatedCutoff,
    int MinLengthForLowCovered, double RelativeLowCoveredCutoff, double MinCoverage)
{
    /// <summary>The <c>path_cleaning</c> block of <c>rna_mode.info</c>.</summary>
    public static SpadesPathFiltration Default { get; } = new("default", 110, 1.3, 130, 4, 1.5, 140, 1.6, 2);

    /// <summary>The <c>soft_path_cleaning</c> block of <c>rna_mode.info</c>.</summary>
    public static SpadesPathFiltration Soft { get; } = new("soft", 85, 1.05, 100, 2, 1.2, 130, 1.5, 1);

    /// <summary>The <c>hard_path_cleaning</c> block of <c>rna_mode.info</c>.</summary>
    public static SpadesPathFiltration Hard { get; } = new("hard", 130, 1.5, 180, 8, 2.0, 180, 2.0, 3);
}

/// <summary>A path of the final PathExtend result (<c>exSPAnder paths</c>).</summary>
/// <param name="Edges">Edge ids in path order (ids of <see cref="SpadesGraphEdge"/>).</param>
/// <param name="Gaps">Gap before each edge (<c>Gap::gap</c>, 0 for adjacent edges of the graph; the first entry is 0).</param>
/// <param name="Sequence">The scaffold sequence (<c>ScaffoldSequenceMaker</c>; stretches of N fill the gaps).</param>
/// <param name="Coverage">Length-weighted mean coverage of the edges (<c>BidirectionalPath::Coverage</c>).</param>
public sealed record SpadesPathExtendPath(IReadOnlyList<int> Edges, IReadOnlyList<int> Gaps, string Sequence, double Coverage)
{
    /// <summary><c>--plasmid</c>: the connected component of the graph that holds the first edge of the path (<c>_component_N</c> of the contig name; 0 = the largest); null in the other modes.</summary>
    public int? ComponentId { get; init; }

    /// <summary><c>--metaplasmid</c> / <c>--metaviral</c>: the header of the <c>contigs.fasta</c> record (<c>…_cutoff_X_type_T</c>); null in the other modes (the path then has no <see cref="Edges"/> of one graph).</summary>
    public string? Name { get; init; }
}

/// <summary>Result of <see cref="SequenceAssembler.ExtendSpadesPaths"/>.</summary>
/// <param name="Distances">The <c>DistanceEstimation</c> result the stage ran on.</param>
/// <param name="Scaffolds">The final paths with their scaffold sequences, longest first (<c>scaffolds.fasta</c>; one entry per path pair).</param>
/// <param name="Contigs">The contigs (<c>contigs.fasta</c>): the scaffolds broken at the gaps, deduplicated, longest first.</param>
public sealed record SpadesPathExtendResult(
    SpadesDistanceEstimationResult Distances, IReadOnlyList<SpadesPathExtendPath> Scaffolds, IReadOnlyList<SpadesPathExtendPath> Contigs)
{
    /// <summary>The graph view and the final path pairs ("exSPAnder paths"), read by the HMM stage (<see cref="SequenceAssembler.AnalyzeSpadesDomains"/>).</summary>
    internal (SequenceAssembler.PeCore.PeGraph Graph, SequenceAssembler.PeCore.PeContainer Paths)? DomainPaths { get; init; }

    /// <summary>The broken scaffolds (<c>contig_paths</c> of <c>ContigOutput</c>) in container order, for the metaplasmid contig output.</summary>
    internal IReadOnlyList<SpadesPathExtendPath> BrokenPaths { get; init; } = Array.Empty<SpadesPathExtendPath>();

    /// <summary>The scaffold graph of <see cref="SpadesPathExtendOptions.ScaffoldGraph"/>; <c>null</c> without that option or when the stage did not run.</summary>
    public SpadesScaffoldGraph? ScaffoldGraph { get; init; }

    /// <summary>The unique-edge storages of the mate-pair stage in the order SPAdes creates them (the main storage, then the series of decreasing lengths); empty without a mate-pair library.</summary>
    public IReadOnlyList<SpadesUniqueEdgeStorage> UniqueEdgeStorages { get; init; } = Array.Empty<SpadesUniqueEdgeStorage>();

    /// <summary>The cleaned copies of the final paths of the path-cleaning presets other than <c>default</c> (name -> paths, longest first); empty without such a preset.</summary>
    public IReadOnlyDictionary<string, IReadOnlyList<SpadesPathExtendPath>> FilteredPaths { get; init; } = new Dictionary<string, IReadOnlyList<SpadesPathExtendPath>>();
}

/// <summary>A <c>ScaffoldingUniqueEdgeStorage</c> of the mate-pair stage: the length cutoff and the unique edges (both strands, ascending ids; <see cref="SpadesGraphEdge.Id"/>).</summary>
public sealed record SpadesUniqueEdgeStorage(int MinLength, IReadOnlyList<int> Edges);

public static partial class SequenceAssembler
{
    /// <summary>
    /// The <c>RepeatResolution</c> stage of SPAdes (PathExtend / exSPAnder, <c>modules/path_extend/pipeline/launcher.cpp</c>, tag v3.15.5) for paired-end libraries on the result of <see cref="EstimateSpadesDistances"/>
    /// (<c>scaffolding_mode old_pe_2015</c>, base mode): <c>MakeSimpleSeeds</c> over the canonical edges (longest first), <c>CompositeExtender</c> growth of every seed in both directions by the extenders in order
    /// <b>SimpleExtender</b> per library (<c>PathCoverWeightCounter</c> over the clustered index, <c>SimpleExtensionChooser</c>: trivial / bulge / no-ideal-info / ambiguous exclusion, weight threshold 0.5, priority 1.5),
    /// <b>ScaffoldingPathExtender</b> per library (<c>ScaffoldingExtensionChooser</c> over the scaffolding index, <c>CompositeGapAnalyzer</c> = local alignment (SSW) + Hamming overlap),
    /// loop-resolving <b>SimpleExtender</b> (<c>investigate_short_loops</c>); then <c>Deduplicate</c>, <c>OverlapRemover</c> (<c>MarkOverlaps</c> + <c>PathSplitter</c>), interstrand-bulge filtering, uncovered edges,
    /// the <c>PathPolisher</c> (<c>DijkstraGapCloser</c>), <c>LoopTraverser</c>, the same finalisation again; the contigs are the scaffolds broken at gaps (<c>ScaffoldBreaker</c>) and deduplicated.
    /// <para>Edge ids are those of <see cref="SpadesGraphEdge"/> (the reference's ids with the default <see cref="SpadesEdgeIdOrder.KmerIndex"/>), so ties SPAdes resolves by id (path order of equal length, the canonical edge
    /// of a pair, the vertex order of the loop traverser) follow them; for a dataset of mate-pair libraries only (<c>HasOnlyMP</c>) the reads of every library with an estimated insert size are also single-read paths with their own extender.</para>
    /// <para>The adjacency of a vertex is visited as in the reference (<c>graph_core.hpp</c>: outgoing edges kept sorted by id, incoming edges by the id of their conjugate).</para>
    /// <para><b>Declared deviations:</b> the RNA / meta / moleculo pipelines and strand-specific selection are not part of the stage;
    /// the <c>IS</c> unique-edge storage (<c>NeedsUniqueEdgeStorage</c> is false for paired-end only data) is therefore not used.</para>
    /// </summary>
    /// <param name="distances">Result of <see cref="EstimateSpadesDistances"/> (clustered index and scaffolding index per library).</param>
    /// <param name="options">Stage parameters; <c>null</c> = SPAdes defaults of the mode (and strand specificity) of <paramref name="distances"/>' pair info (<see cref="SpadesPathExtendOptions.ForMode"/>).</param>
    /// <exception cref="ArgumentNullException"><paramref name="distances"/> is null.</exception>
    public static SpadesPathExtendResult ExtendSpadesPaths(SpadesDistanceEstimationResult distances, SpadesPathExtendOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(distances);
        var pairInfo = distances.PairInfo;
        options ??= SpadesPathExtendOptions.ForMode(pairInfo.Mode) with { StrandSpecificity = pairInfo.StrandSpecificity };
        if (pairInfo.PreliminaryRepeatResolutionSkipped && options.KeepPreliminarySettings)
            options = options with { OldScaffoldingMode = true, OverlapRemoval = false, UseCoordinatedCoverage = false };
        bool hasMatePairs = pairInfo.Libraries.Any(l => IsSpadesMatePair(l.Type));
        var contigLibs = pairInfo.ContigLibraries.OrderBy(l => SpadesExtenderPriority(l.Type)).ThenBy(l => l.Library).ToList();        // ExtenderTriplet order
        var singles = pairInfo.SingleReads == null ? new List<SpadesSingleReadLibrary>() : pairInfo.AdditionalSingleReads.Prepend(pairInfo.SingleReads).ToList();
        // the libraries that were mapped (every one but those of a metagenomic pipeline) have an extender and make the stage run
        var mappedSingles = singles.Where(l => l.Mapped).ToList();
        // the libraries of a mate-pair-only dataset whose reads were mapped as single reads (HasOnlyMP)
        var mateSingles = pairInfo.Libraries.Where(l => l.SingleReadPaths != null).OrderBy(l => l.Type == SpadesLibraryType.MatePairs ? 1 : 0).ThenBy(l => l.Library).ToList();        // ExtenderTriplet order
        if (pairInfo.Edges.Count == 0)
            return new SpadesPathExtendResult(distances, Array.Empty<SpadesPathExtendPath>(), Array.Empty<SpadesPathExtendPath>());
        // RepeatResolution::run: without a library with an estimated insert size (or a contig library) and without single reads the stage does not run: contigs.fasta is before_rr.fasta.
        // --rna: transcripts.fasta is written by that stage only, so a skipped stage leaves no transcripts (before_rr.fasta is no transcript set)
        if (distances.Libraries.Count == 0 && contigLibs.Count == 0 && mappedSingles.Count == 0 && mateSingles.Count == 0 && !pairInfo.Libraries.Any(l => l.Usable && IsSpadesMatePair(l.Type)))
            return new SpadesPathExtendResult(distances, Array.Empty<SpadesPathExtendPath>(),
                pairInfo.Mode == SpadesAssemblyMode.Rna ? Array.Empty<SpadesPathExtendPath>() : BeforeRepeatResolutionContigs(pairInfo));

        // --plasmid (PathExtendLauncher, IsPlasmidPipeline / cfg.pd): no single-read, contig or long-read extenders, no main unique-edge storage, full unrolling of short loops
        bool plasmid = pairInfo.ChromosomeRemoval != null;
        bool componentNames = plasmid && pairInfo.Mode == SpadesAssemblyMode.Plasmid;        // MakeContigNameGenerator: _component_N for `mode plasmid` only
        var g = new PeGraph(new SpadesDeGraph(pairInfo.Edges), pairInfo.VertexPositions) { PlasmidFullLoops = plasmid };
        var components = componentNames ? SpadesConnectedComponents(pairInfo.Edges, pairInfo.VertexPositions) : null;
        double covSum = 0.0, lenSum = 0.0;
        foreach (int e in g.Edges) { covSum += g.Coverage(e) * g.Length(e); lenSum += g.Length(e); }
        // cfg.ds.average_coverage is set by the Simplification and ChromosomeRemoval stages only: with --assembly-graph (no Simplification) and without chromosome removal it stays 0
        double avgCoverage = pairInfo.AssemblyGraphInput && !plasmid ? 0.0 : covSum / lenSum;
        // TotalNuclsInGraph / dataset RL: the graph-constructable libraries (mate-pair libraries `--mp` are not)
        long totalNucl = pairInfo.Libraries.Where(l => l.Type != SpadesLibraryType.MatePairs).Sum(l => l.TotalNucleotides);
        // cfg.ds.RL is set by the Construction stage; with --assembly-graph it stays 0
        int datasetReadLength = pairInfo.Libraries.Where(l => l.Type != SpadesLibraryType.MatePairs).Select(l => l.ReadLength).DefaultIfEmpty(0).Max();
        foreach (var single in singles)
        {
            totalNucl += single.TotalNucleotides;
            datasetReadLength = Math.Max(datasetReadLength, single.ReadLength);
        }
        if (pairInfo.AssemblyGraphInput) datasetReadLength = 0;

        var libs = new List<(PeLib Clustered, PeLib Scaffolding)>();
        foreach (var d in distances.Libraries)
        {
            var li = pairInfo.Libraries[d.Library];
            // multi_path_extend: the RNA scaffolder reads the unclustered index (scaffolder.cluster_info false, preserve_raw_paired_index true)
            var scaffolding = options.MultiPathExtend ? li.RawIndex.Select(p => new SpadesClusteredPoint(p.First, p.Second, p.Distance, p.Weight, 0.0)).ToList() : d.Scaffolding;
            libs.Add((new PeLib(g, li.Estimate!, li.ReadLength, d.Clustered, li.TotalNucleotides, d.Library),
                      new PeLib(g, li.Estimate!, li.ReadLength, scaffolding, li.TotalNucleotides, d.Library)));
        }

        // mate-pair libraries: the raw (unclustered) index of the library; its PeLib is also used by the MatePairGapCloser
        var mateLibs = new List<(PeLib Raw, PeLib Chosen)>();
        foreach (var li in pairInfo.Libraries)
        {
            if (!IsSpadesMatePair(li.Type)) continue;
            var points = li.RawIndex.Select(p => new SpadesClusteredPoint(p.First, p.Second, p.Distance, p.Weight, 0.0)).ToList();
            var raw = new PeLib(g, li.Estimate, li.ReadLength, points, li.TotalNucleotides, li.Library);
            // MakeMatePairScaffoldingExtender: "paired_indices[lib_index].size() > clustered_indices[lib_index].size()" (the clustered index of a mate-pair library holds only the (e, e, 0) points: one per edge)
            var chosen = points.Count > pairInfo.Edges.Count ? raw : new PeLib(g, li.Estimate, li.ReadLength, Array.Empty<SpadesClusteredPoint>(), li.TotalNucleotides, li.Library);
            mateLibs.Add((raw, chosen));
        }

        long maxIs = Math.Max(libs.Count == 0 ? 0 : libs.Max(l => (long)l.Clustered.IsMax), mateLibs.Count == 0 ? 0 : mateLibs.Max(l => (long)l.Raw.IsMax));
        long maxPathDiff = options.MaxPathDifference ?? maxIs;
        var seeds = MakeSimpleSeeds(g);
        seeds.SortByLength();
        var map = new PeCoverMap();
        var basic = new List<LoopDetectingExtender>();
        var scaff = new List<LoopDetectingExtender>();
        var loops = new List<LoopDetectingExtender>();
        foreach (var (clus, scf) in libs)
        {
            double libCov = (double)clus.TotalNucleotides / (double)totalNucl * avgCoverage;
            var wc = new PathCoverWeightCounter(clus, new GlobalIdealProvider(clus, libCov, options.UnevenDepth ? g : null), options.NormalizeWeight, options.SingleThreshold);
            var chooser = options.LongEdgeExtension
                ? new LongEdgeChooser(g, new PathCoverWeightCounter(clus, new GlobalIdealProvider(clus), options.NormalizeWeight, options.SingleThreshold), options.WeightThreshold, options.PriorityCoefficient)
                : new SimpleChooser(g, wc, options.WeightThreshold, options.PriorityCoefficient);
            basic.Add(new SimpleExtender(g, map, chooser, false, clus.IsMax, options.WeightThreshold));
            if (options.MultiPathExtend)
            {
                // simple_coverage_resolver, then the RNA MultiExtender (both after the paired-end extender of the library)
                if (pairInfo.Libraries[clus.LibraryIndex].StrandCoverage is { } coverage)
                    basic.Add(new SimpleExtender(g, map, new CoverageChooser(g, coverage), false, 1000, 0.0));
                var rnaWc = new PathCoverWeightCounter(clus, new GlobalIdealProvider(clus, libCov, options.UnevenDepth ? g : null), options.NormalizeWeight, options.SingleThreshold);
                basic.Add(new MultiExtender(g, map, new RnaChooser(g, rnaWc, options.WeightThreshold, options.PriorityCoefficient), clus.IsMax, options.WeightThreshold));
            }

            if (options.Scaffolding && !options.MultiPathExtend)
            {
                var joiners = new List<SpadesGapAnalyzers.IGapAnalyzer>();
                if (options.UseLocalAlignmentGapJoiner)
                    joiners.Add(new SpadesGapAnalyzers.LaGapAnalyzer(g, options.MinOverlapLength, options.FlankMultiplicationCoefficient, options.FlankAdditionCoefficient));
                joiners.Add(new SpadesGapAnalyzers.HammingGapAnalyzer(g, options.MinGapScore, options.ShortOverlap, (int)options.BasicOverlapCoefficient * datasetReadLength));
                var gap = new SpadesGapAnalyzers.CompositeGapAnalyzer(joiners, (int)XMath.Round(options.MaxCanOverlap * scf.IsVariation),
                    (int)XMath.Round(-options.VarianceCoefficient * scf.IsVariation), options.ArtificialGap);
                scaff.Add(new ScaffoldingExtender(g, map, new ScaffoldingChooser(g, scf, options.ClusterThreshold, options.VarianceCoefficient), gap, scf.IsMax, false, options.AvoidReverseComplementConnections));
            }
            else if (options.Scaffolding)
            {
                // MakeRNAScaffoldingExtender: scaffolder.cutoff 1 / hard_cutoff 5, rel_cov_cutoff 0.1, min_overlap_for_rna_scaffolding 8
                var joiners = new List<SpadesGapAnalyzers.IGapAnalyzer>();
                if (options.UseLocalAlignmentGapJoiner)
                    joiners.Add(new SpadesGapAnalyzers.LaGapAnalyzer(g, options.MinOverlapLength, options.FlankMultiplicationCoefficient, options.FlankAdditionCoefficient));
                joiners.Add(new SpadesGapAnalyzers.HammingGapAnalyzer(g, options.MinGapScore, options.ShortOverlap, (int)options.BasicOverlapCoefficient * datasetReadLength));
                var gap = new SpadesGapAnalyzers.CompositeGapAnalyzer(joiners, (int)XMath.Round(options.MaxCanOverlap * scf.IsVariation),
                    (int)XMath.Round(-options.VarianceCoefficient * scf.IsVariation), options.ArtificialGap);
                scaff.Add(new ScaffoldingExtender(g, map, new ScaffoldingChooser(g, scf, 1.0, options.VarianceCoefficient, 0.1), gap, scf.IsMax, false, false)
                {
                    StrictChooser = new ScaffoldingChooser(g, scf, 5.0, options.VarianceCoefficient, 0.1),
                    MinOverlap = 8,
                });
            }

            var wc2 = new PathCoverWeightCounter(clus, new GlobalIdealProvider(clus, libCov, options.UnevenDepth || options.LongEdgeExtension ? g : null), options.NormalizeWeight, options.SingleThreshold);
            loops.Add(new SimpleExtender(g, map, new SimpleChooser(g, wc2, options.WeightThreshold, options.PriorityCoefficient), true, clus.IsMax, options.WeightThreshold));
        }

        // unique-edge storages (PELaunchSupport::NeedsUniqueEdgeStorage: mate-pair libraries or a long-read / contig scaffolding library; launcher.cpp EstimateUniqueEdgesParams / FillUniqueEdgeStorage / ConstructMPExtenders)
        PeMate.UniqueStorage[] pbStorages = Array.Empty<PeMate.UniqueStorage>();
        var mainStorage = new PeMate.UniqueStorage();
        var extra = new List<PeMate.UniqueStorage>();
        var mate = new List<LoopDetectingExtender>();
        bool needsUniqueStorage = !options.OldScaffoldingMode && (hasMatePairs || contigLibs.Any(l => l.Type != SpadesContigLibraryType.PathExtendContigs));      // PELaunchSupport::NeedsUniqueEdgeStorage: false for sm_old
        if (needsUniqueStorage)
        {
            long minUnique = options.UniqueLengthUpperBound;
            double variation = options.UniqueCoverageVariation;
            if (options.UniquenessAnalyser && !plasmid)
            {
                long maxMpIs = pairInfo.Libraries.Where(l => IsSpadesMatePair(l.Type)).Select(l => l.Usable ? (long)l.Estimate!.Mean : 0L).DefaultIfEmpty(0).Max();
                minUnique = Math.Max(minUnique, maxMpIs);
                double median = PeMate.CountMedianCoverage(g, minUnique);
                double fraction = PeMate.UniformityFraction(g, minUnique, variation, median);
                if (!XMath.Gr(fraction, options.UniformityFractionThreshold)) variation = options.NonuniformCoverageVariation;
            }

            if (!plasmid) mainStorage = PeMate.FillUniqueEdgeStorage(g, minUnique, variation);        // the shorter storages of the mate-pair extenders are filled also with --plasmid
            if (hasMatePairs && !options.OldScaffoldingMode)
            {
                long cur = minUnique - options.UniqueLengthStep;
                long lower = Math.Max(options.UniqueLengthLowerBound, options.UniqueLengthStep);
                while (cur > lower)
                {
                    extra.Add(PeMate.FillUniqueEdgeStorage(g, cur, variation));
                    cur -= options.UniqueLengthStep;
                }

                if (minUnique > lower) extra.Add(PeMate.FillUniqueEdgeStorage(g, lower, variation));
                bool useGraphConnectivity = g.Vertices().Count <= options.GraphConnectivityMaxEdges;
                foreach (var storage in new[] { mainStorage }.Concat(extra))
                {
                    foreach (var (_, chosen) in mateLibs)
                    {
                        var condition = new PeMate.PairedLibConnectionCondition(g, chosen);
                        var chooser = new PeMate.ExtensionChooser2015(g, condition, storage, options.RelativeWeightCutoff, useGraphConnectivity);
                        mate.Add(new ScaffoldingExtender(g, map, chooser, null, chosen.IsMax, false, options.AvoidReverseComplementConnections, false));
                    }
                }
            }
        }

        // contig and long-read libraries: FillLongReadsCoverageMaps, MakeLongReadsExtender (basic extenders, ordered by ExtenderTriplet::GetPriority: --sanger, --pacbio, --nanopore, --trusted-contigs before the
        // paired-end ones, --untrusted-contigs after them), FillPBUniqueEdgeStorages + MakePBScaffoldingExtenders (after the basic, scaffolding and loop extenders)
        var longBasic = new List<LoopDetectingExtender>();
        var untrustedBasic = new List<LoopDetectingExtender>();
        var longScaffolding = new List<LoopDetectingExtender>();
        if (contigLibs.Count > 0 && !plasmid)
        {
            var longMaps = new List<PeCoverMap>();
            foreach (var lib in contigLibs)
            {
                PeCoverMap lmap;
                if (options.MultiPathExtend)
                {
                    // MakeLongReadsRNAExtender for every contig and long-read library (long_reads.rna_long_reads)
                    lmap = lib.Type == SpadesContigLibraryType.Trusted
                        ? PeLong.BuildLibrary(g, lib).Item2
                        : PeSingle.BuildCoverageMap(g, new SpadesSingleReadLibrary(lib.Paths.Select(p => new SpadesReadPath(p.Edges, (int)p.Weight)).ToList(), 0, 0));
                    bool afterPaired = lib.Type is SpadesContigLibraryType.Untrusted or SpadesContigLibraryType.FlRna;
                    (afterPaired ? untrustedBasic : longBasic).Add(new MultiExtender(g, map, new RnaLongReadsChooser(g, lmap, 0.1, 0), 10000, 0.0));
                    continue;
                }

                if (lib.Type == SpadesContigLibraryType.Trusted)
                {
                    (_, lmap) = PeLong.BuildLibrary(g, lib);
                    var lr = options.ContigsLongReads;
                    var tc = new PeLong.TrustedContigsChooser(g, lmap, lr.Filtering, lr.WeightPriority, lr.UniqueEdgePriority, lr.MinSignificantOverlap, options.MaxRepeatLength, options.UnevenDepth);
                    longBasic.Add(new PeLong.TrustedContigsExtender(g, map, tc, true, 10000));
                }
                else
                {
                    // PathStorage -> PathContainer (paths of at least two edges, with their weight, and their conjugates) -> LongReadsExtensionChooser
                    lmap = PeSingle.BuildCoverageMap(g, new SpadesSingleReadLibrary(lib.Paths.Select(p => new SpadesReadPath(p.Edges, (int)p.Weight)).ToList(), 0, 0));
                    bool pathExtendContigs = lib.Type == SpadesContigLibraryType.PathExtendContigs;
                    bool untrusted = lib.Type == SpadesContigLibraryType.Untrusted;
                    var parameters = untrusted ? options.ContigsLongReads : options.PacBioLongReads;
                    if (pathExtendContigs) parameters = options.FirstPhaseContigsLongReads;
                    var chooser = new PeSingle.LongReadsChooser(g, lmap, parameters, options.MaxRepeatLength, options.UnevenDepth);
                    // ExtenderTriplet::GetPriority: TSLReads, PathExtendContigs and UntrustedContigs extend after the paired-end extenders
                    (untrusted || pathExtendContigs || lib.Type == SpadesContigLibraryType.Tslr ? untrustedBasic : longBasic).Add(new SimpleExtender(g, map, chooser, true, 10000, 0.0, false));
                }

                if (lib.Type != SpadesContigLibraryType.PathExtendContigs) longMaps.Add(lmap);        // no scaffolding extender (IsForSingleReadScaffolder)
            }

            // ScaffoldingUniqueEdgeAnalyzer(gp, 500, 0.5).FillUniqueEdgeStorage (not uneven depth); sm_old: "Will not use new long read scaffolding algorithm in this mode" (no PB storage, no scaffolder)
            var pbStorage = options.OldScaffoldingMode ? null : PbUniqueEdgeStorage(g, distances, contigLibs, longMaps, options);
            if (pbStorage != null) pbStorages = new[] { pbStorage };
            for (int ci = 0; pbStorage != null && ci < longMaps.Count; ci++)
            {
                var condition = new PeLong.LongReadsLibConnectionCondition(2, longMaps[ci]);
                var chooser = new PeMate.ExtensionChooser2015(g, condition, pbStorage, options.RelativeWeightCutoff, true);
                // MakePBScaffoldingExtenders: "jump only from tips" is off (check_sink false), so the estimated distance is the gap and no gap analyzer is used
                longScaffolding.Add(new ScaffoldingExtender(g, map, chooser, null, 10000, false, options.AvoidReverseComplementConnections, false));
            }
        }

        // PathExtendLauncher::MakeAndOutputScaffoldGraph (before the paths are resolved): the clustered index of a paired-end library, the unclustered one of a mate-pair library
        var scaffoldGraph = options.ScaffoldGraph is not { } graphOptions ? null : BuildSpadesScaffoldGraph(g,
            libs.Select(l => (l.Clustered.LibraryIndex, l.Clustered)).Concat(mateLibs.Select(l => (l.Raw.LibraryIndex, l.Raw))).ToList(), mainStorage, graphOptions);

        // PathExtendLauncher::ConstructExtenders: the coordinated coverage extender of library 0 is appended last
        var coordinated = new List<LoopDetectingExtender>();
        if (options.UseCoordinatedCoverage && libs.Count > 0 && libs[0].Clustered.LibraryIndex == 0)
        {
            var lib0 = libs[0].Clustered;
            var provider = new GlobalIdealProvider(lib0, 0.0, g);
            var wcc = new PathCoverWeightCounter(lib0, provider, options.NormalizeWeight, options.SingleThreshold);
            var joint = new JointChooser(new IdealBasedChooser(g, wcc, options.WeightThreshold, options.PriorityCoefficient),
                new CoordinatedCoverageChooser(g, provider, options.CoordinatedCoverageMaxEdgeLength, options.CoordinatedCoverageDelta, options.CoordinatedCoverageMinPathLength));
            coordinated.Add(new SimpleExtender(g, map, joint, false, long.MaxValue, options.WeightThreshold));
        }

        // the single-read libraries (MakeLongReadsExtender; their priority is above the paired-end ones), one extender per library. With only single-read libraries (HasOnlySingleReads), and for the
        // high-quality mate-pair libraries of a dataset of mate-pair libraries with estimated insert sizes (HasOnlyMPLibs), short loops are resolved by coverage (UseCoverageResolverForSingleReads)
        var singleBasic = new List<LoopDetectingExtender>();
        var mateBasic = new List<LoopDetectingExtender>();
        SimpleExtender SingleReadExtender(SpadesSingleReadLibrary library, bool useCoverage)
        {
            var chooser = new PeSingle.LongReadsChooser(g, PeSingle.BuildCoverageMap(g, library), options.SingleReadsLongReads, options.MaxRepeatLength, options.UnevenDepth);
            return new SimpleExtender(g, map, chooser, useCoverage, Math.Max(10000, library.ReadLength), 0.0, useCoverage);
        }

        bool onlySingle = pairInfo.Libraries.Count == 0 && contigLibs.Count == 0;
        LoopDetectingExtender RnaLongReadsExtender(PeCoverMap reads, SpadesLongReadsOptions o, long repeatBound)
            => new MultiExtender(g, map, new RnaLongReadsChooser(g, reads, o.Filtering, (int)o.MinSignificantOverlap), repeatBound, 0.0);
        foreach (var single in plasmid ? new List<SpadesSingleReadLibrary>() : mappedSingles)
            singleBasic.Add(options.MultiPathExtend
                ? RnaLongReadsExtender(PeSingle.BuildCoverageMap(g, single), options.SingleReadsLongReads, Math.Max(10000, single.ReadLength))
                : SingleReadExtender(single, onlySingle));
        bool onlyMatePairLibraries = singles.Count == 0 && contigLibs.Count == 0 && pairInfo.Libraries.All(l => IsSpadesMatePair(l.Type) && l.Usable);
        foreach (var l in plasmid ? mateSingles.Take(0) : mateSingles)
            mateBasic.Add(SingleReadExtender(l.SingleReadPaths!, onlyMatePairLibraries && l.Type == SpadesLibraryType.HighQualityMatePairs));

        var used = new PeMate.UsedUniqueStorage(mainStorage, g);
        var all = longBasic.Concat(singleBasic).Concat(basic).Concat(mateBasic).Concat(untrustedBasic).Concat(scaff).Concat(loops).Concat(longScaffolding).Concat(mate).Concat(coordinated).ToList();
        foreach (var ex in all) ex.Used = used;
        var composite = new CompositeExtender(map, all, used);
        var paths = new PeContainer();
        composite.GrowAll(seeds, paths);

        void FinalizePaths(PeContainer c, PeCoverMap m)
        {
            Deduplicate(g, c, m, 0, maxPathDiff);
            if (options.OverlapRemoval) RemoveOverlaps(g, c, m, 0, maxPathDiff, false, options.OverlapRemovalCutAll);
            if (options.AvoidReverseComplementConnections) FilterInterstrandBulges(c);
            AddUncoveredEdges(g, c, m);
            c.SortByLength();
        }

        FinalizePaths(paths, map);

        // PathExtendParamsContainer: max_polisher_gap = FindMaxISRightQuantile(dataset); with a long-read or contig library (HasLongReads) at least 10000
        long polisherGap = options.MaxPolisherGap ?? (contigLibs.Count > 0 ? Math.Max(maxIs, 10000) : maxIs);
        var closers = new List<IPathGapCloser> { new DijkstraGapCloser(g, polisherGap) };
        foreach (var (raw, _) in mateLibs) closers.Add(new PeMate.MatePairGapCloser(g, polisherGap, raw, mainStorage));
        var contigPaths = PolishPaths(g, paths, closers);
        contigPaths.SortByLength();
        var polishedMap = new PeCoverMap();
        polishedMap.AddPaths(contigPaths, true);
        if (options.Scaffolding && options.LoopTraversal)
        {
            new LoopTraverser(g, polishedMap, options.LoopTraversalMinEdgeLength, options.LoopTraversalMaxComponentSize, options.LoopTraversalMaxPathLength).TraverseAll();
            contigPaths.SortByLength();
        }

        FinalizePaths(contigPaths, polishedMap);

        // PathExtendLauncher::AddFLPaths: every aligned path of a --fl-rna library (and its conjugate) joins the transcripts, which are then deduplicated
        var fullLength = contigLibs.Where(l => l.Type == SpadesContigLibraryType.FlRna).SelectMany(l => l.Paths).ToList();
        if (fullLength.Count > 0)
        {
            foreach (var path in fullLength)
            {
                var (p, c) = contigPaths.Create(g, path.Edges);
                p.Weight = c.Weight = (int)path.Weight;
            }

            var flMap = new PeCoverMap();
            flMap.AddPaths(contigPaths, true);
            Deduplicate(g, contigPaths, flMap, 0, maxPathDiff);
            contigPaths.SortByLength();
        }

        // PathExtendLauncher::SelectStrandSpecificPaths (--ss): the coverage of the first library decides the strand of every path
        if (options.StrandSpecificity != SpadesStrandSpecificity.None
            && ((pairInfo.Libraries.Count > 0 ? pairInfo.Libraries[0].StrandCoverage : null) ?? (singles.Count > 0 ? singles[0].StrandCoverage : null)) is { } strand)
        {
            bool antisense = options.StrandSpecificity == SpadesStrandSpecificity.Reverse;
            double PathCoverage(PePath p)
            {
                double sum = 0, length = 0;
                foreach (int e in p.Edges)
                {
                    sum += strand.GetValueOrDefault(antisense ? g.Conj(e) : e) * g.Length(e);
                    length += g.Length(e);
                }

                return sum / length;
            }

            for (int i = 0; i < contigPaths.Count; i++)
            {
                var (p, c) = contigPaths.Data[i];
                if (XMath.Ls(PathCoverage(p), PathCoverage(c))) contigPaths.Data[i] = (c, p);
            }
        }

        SpadesPathExtendPath Describe(PePath p) => new(p.Edges.ToList(), p.Gaps.Select(x => x.Value).ToList(), MakeSequence(g, p), p.Coverage())
            { ComponentId = components?[p.Edges[0]] };
        // PathExtendLauncher::FilterPaths: the presets in the order of their names (std::map); "default" cleans the final paths after the others
        var filtered = new Dictionary<string, IReadOnlyList<SpadesPathExtendPath>>();
        SpadesPathFiltration? defaultFiltration = null;
        foreach (var pf in options.PathFiltrations.OrderBy(x => x.Name, StringComparer.Ordinal))
        {
            if (pf.Name == "default") { defaultFiltration = pf; continue; }
            var toClean = contigPaths.CopyPairs();
            CleanPaths(g, toClean, pf, datasetReadLength);
            filtered[pf.Name] = SortOutput(g, toClean, Describe);
        }

        if (defaultFiltration != null) CleanPaths(g, contigPaths, defaultFiltration, datasetReadLength);
        var storages = needsUniqueStorage
            ? new[] { mainStorage }.Concat(pbStorages).Concat(extra).Select(st => new SpadesUniqueEdgeStorage(st.MinLength, st.Edges.ToList())).ToList()
            : new List<SpadesUniqueEdgeStorage>();
        if (contigPaths.Count == 0)
        {
            // ContigOutput::run: "output_contig_paths = ... && contig_paths.size()": without a path (the cleaning removed every one) no scaffolds are written and
            // final_contigs.fasta is OutputEdgeSequences(graph): the sequence of every canonical edge
            // --rna: transcripts.fasta holds paths only (no edge fallback)
            IReadOnlyList<SpadesPathExtendPath> edgeContigs = pairInfo.Mode == SpadesAssemblyMode.Rna ? Array.Empty<SpadesPathExtendPath>()
                : g.CanonicalEdges().Select(e => new SpadesPathExtendPath(new[] { e }, new[] { 0 }, g.Sequence(e), g.Coverage(e))).ToList();
            return new SpadesPathExtendResult(distances, Array.Empty<SpadesPathExtendPath>(), edgeContigs) { UniqueEdgeStorages = storages, FilteredPaths = filtered, ScaffoldGraph = scaffoldGraph };
        }

        var scaffolds = SortOutput(g, contigPaths, Describe);

        if (options.MultiPathExtend)        // rna_mode.info contig_output: scaffolds_name transcripts, output_broken_scaffolds none
            return new SpadesPathExtendResult(distances, scaffolds, scaffolds) { UniqueEdgeStorages = storages, FilteredPaths = filtered, ScaffoldGraph = scaffoldGraph, DomainPaths = (g, contigPaths) };

        int minOverlap = options.BreakGapsOnly ? 0 : g.K;
        var broken = BreakScaffolds(g, contigPaths, minOverlap);
        var brokenMap = new PeCoverMap();
        brokenMap.AddPaths(broken, true);
        Deduplicate(g, broken, brokenMap, 0, 0);
        broken.FilterEmpty();
        broken.SortByLength();
        var contigs = SortOutput(g, broken, Describe);
        var brokenPaths = broken.Data.Select(x => x.Item1).Where(p => p.Length > 0).Select(Describe).Where(d => d.Sequence.Length >= g.K).ToList();
        return new SpadesPathExtendResult(distances, scaffolds, contigs) { UniqueEdgeStorages = storages, FilteredPaths = filtered, ScaffoldGraph = scaffoldGraph, BrokenPaths = brokenPaths, DomainPaths = (g, contigPaths) };
    }

    /// <summary><c>before_rr.fasta</c>: one single-edge path per canonical edge.</summary>
    /// <summary><c>ExtenderTriplet::GetPriority</c> of a contig / long-read library (the smaller value extends first; paired-end libraries lie between trusted and untrusted contigs).</summary>
    private static int SpadesExtenderPriority(SpadesContigLibraryType type) => type switch
    {
        SpadesContigLibraryType.Sanger => 0,
        SpadesContigLibraryType.PacBio => 1,
        SpadesContigLibraryType.Nanopore => 2,
        SpadesContigLibraryType.Trusted => 3,
        SpadesContigLibraryType.Tslr => 4,
        SpadesContigLibraryType.PathExtendContigs => 5,
        SpadesContigLibraryType.FlRna => 7,
        _ => 6,
    };

    private static List<SpadesPathExtendPath> BeforeRepeatResolutionContigs(SpadesPairInfoResult info)
        => info.Edges.Where(e => e.Id <= e.Conjugate)
            .Select(e => new SpadesPathExtendPath(new[] { e.Id }, new[] { 0 }, e.Sequence, e.Coverage)).ToList();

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
        LibstdcxxSort.Sort(list, static (a, b) =>
            a.Sequence.Length != b.Sequence.Length ? a.Sequence.Length > b.Sequence.Length : XMath.Gr(a.Coverage, b.Coverage));
        return list;
    }

    /// <summary>
    /// <see cref="AssembleDeBruijnSpadesDistances"/> followed by <see cref="ExtendSpadesPaths"/>: reads to the contigs and scaffolds of the SPAdes <c>RepeatResolution</c> stage (<see cref="AssembleDeBruijnSpades"/> returns these contigs). Reads in no library are unpaired reads (<c>-s</c>, <see cref="SpadesPairedLibrary.SingleReadIndices"/>); <paramref name="libraries"/> may be empty.
    /// <paramref name="disableRepeatResolution"/> is <c>spades.py --disable-rr</c> (<c>rr_enable false</c>): the pair info, distance estimation and path extension stages do not run, <c>contigs.fasta</c> is <c>before_rr.fasta</c> (the
    /// canonical edges of the simplified graph, one single-edge path each, in edge id order) and there is no <c>scaffolds.fasta</c>; the extension options are then not used.
    /// </summary>
    /// <param name="mode"><c>--sc</c> / <c>--isolate</c>: see <see cref="AssembleDeBruijnSpades"/>; <paramref name="pathExtendOptions"/>, <paramref name="distanceOptions"/> and <paramref name="pairOptions"/> default to the presets of the mode.</param>
    /// <param name="coverageCutoff"><c>--cov-cutoff</c>: see <see cref="AssembleDeBruijnSpades"/>.</param>
    /// <param name="disableRepeatResolution"><c>--disable-rr</c>.</param>
    /// <remarks>The sequences are those of <c>spades-core</c>: with <paramref name="careful"/> only the careful configuration applies. <c>spades.py --careful</c> then corrects contigs and scaffolds with its mismatch corrector
    /// (<see cref="CorrectSpadesContigMismatches"/>; <see cref="AssembleDeBruijnSpades"/>, <see cref="AssembleDeBruijnSpadesPlasmid"/> and <see cref="AssembleDeBruijnSpadesHmm"/> run it).</remarks>
    public static SpadesPathExtendResult AssembleDeBruijnSpadesPathExtend(
        IReadOnlyList<string> reads, IReadOnlyList<int>? kSizes, IReadOnlyList<SpadesPairedLibrary> libraries,
        double? coverageBound = null, double? meanCoverage = null, bool careful = false,
        SpadesSimplificationOptions? options = null, SpadesPairInfoOptions? pairOptions = null, SpadesDistanceEstimationOptions? distanceOptions = null,
        SpadesPathExtendOptions? pathExtendOptions = null, SpadesAssemblyMode mode = SpadesAssemblyMode.Default, SpadesCoverageCutoff? coverageCutoff = null,
        bool disableRepeatResolution = false, IReadOnlyList<SpadesContigLibrary>? contigLibraries = null)
        => SpadesPathExtendAssembly(reads, kSizes, libraries, coverageBound, meanCoverage, careful, options, pairOptions, distanceOptions, pathExtendOptions, mode, coverageCutoff,
            disableRepeatResolution, contigLibraries, assemblyGraph: null);

    private static SpadesPathExtendResult SpadesPathExtendAssembly(
        IReadOnlyList<string> reads, IReadOnlyList<int>? kSizes, IReadOnlyList<SpadesPairedLibrary> libraries,
        double? coverageBound, double? meanCoverage, bool careful, SpadesSimplificationOptions? options, SpadesPairInfoOptions? pairOptions, SpadesDistanceEstimationOptions? distanceOptions,
        SpadesPathExtendOptions? pathExtendOptions, SpadesAssemblyMode mode, SpadesCoverageCutoff? coverageCutoff, bool disableRepeatResolution,
        IReadOnlyList<SpadesContigLibrary>? contigLibraries, string? assemblyGraph)
    {
        ArgumentNullException.ThrowIfNull(libraries);
        if (IsSpadesMetaPlasmid(mode))        // the records of contigs.fasta = scaffolds.fasta; with --disable-rr the reference writes neither (no repeat resolution in any round)
        {
            var metaPlasmid = disableRepeatResolution
                ? (Assembly: new SpadesExtrachromosomalAssembly(Array.Empty<SpadesExtrachromosomalContig>(), Array.Empty<string>(), kSizes ?? Array.Empty<int>()),
                   PairInfo: SpadesPairInfoStage(reads, kSizes, libraries, coverageBound, meanCoverage, careful, options, pairOptions ?? SpadesDefaultPairOptions(mode, options), mode, coverageCutoff, contigLibraries, repeatResolution: false))
                : SpadesMetaPlasmid(reads ?? Array.Empty<string>(), kSizes, libraries, options, contigLibraries, mode, careful, coverageCutoff, assemblyGraph);
            var records = metaPlasmid.Assembly.Contigs.Select(c => new SpadesPathExtendPath(Array.Empty<int>(), Array.Empty<int>(), c.Sequence, c.Coverage) { Name = c.Name }).ToList();
            var pairInfo = metaPlasmid.PairInfo ?? new SpadesPairInfoResult(new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0), Array.Empty<SpadesGraphEdge>(), 0, Array.Empty<SpadesLibraryPairInfo>()) { Mode = mode };
            return new SpadesPathExtendResult(new SpadesDistanceEstimationResult(pairInfo, Array.Empty<SpadesLibraryDistances>()), records, records) { DomainPaths = metaPlasmid.Assembly.DomainPaths };
        }

        if (disableRepeatResolution)
        {
            var info = SpadesPairInfoStage(reads, kSizes, libraries, coverageBound, meanCoverage, careful, options, pairOptions ?? SpadesDefaultPairOptions(mode, options), mode, coverageCutoff, contigLibraries, repeatResolution: false);
            var contigs = BeforeRepeatResolutionContigs(info);
            return new SpadesPathExtendResult(new SpadesDistanceEstimationResult(info, Array.Empty<SpadesLibraryDistances>()), Array.Empty<SpadesPathExtendPath>(), contigs);
        }

        if (assemblyGraph != null)
        {
            var loaded = SpadesPairInfoStage(reads, kSizes, libraries, coverageBound, meanCoverage, careful, options, pairOptions ?? SpadesDefaultPairOptions(mode, options), mode, coverageCutoff,
                contigLibraries, repeatResolution: true, assemblyGraph);
            return ExtendSpadesPaths(EstimateSpadesDistances(loaded, distanceOptions ?? SpadesDistanceEstimationOptions.ForMode(mode)), pathExtendOptions);
        }

        // without pathExtendOptions ExtendSpadesPaths takes the preset of the mode with the strand specificity of the pair-info result
        return ExtendSpadesPaths(AssembleDeBruijnSpadesDistances(reads, kSizes, libraries, coverageBound, meanCoverage, careful, options, pairOptions, distanceOptions, mode, coverageCutoff, contigLibraries),
            pathExtendOptions);
    }
}
