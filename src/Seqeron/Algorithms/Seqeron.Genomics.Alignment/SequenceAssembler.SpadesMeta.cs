using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;

namespace Seqeron.Genomics.Alignment;

// spades.py --meta (metaSPAdes), ablab/spades v3.15.5: the config layers mda_mode.info + meta_mode.info (spades_iteration_stage.add_configs), the two_step_rr pipeline of
// projects/spades/pipeline.cpp (preliminary simplification, preliminary repeat resolution, SecondPhaseSetup) and the meta-only graph algorithms of common/stages/simplification.cpp.

public static partial class SequenceAssembler
{
    #region SPAdes --meta (metaSPAdes)

    // meta_mode.info simp / preliminary_simp conditions
    private const string SpadesMetaTipCondition = "{ rl 0.2 } { rlmk 2., rctc 2.0 }";
    private const string SpadesMetaFinalTipCondition = "{ lb 500, rctc 0.4 } { lb 850, rctc 0.2 }";
    private const string SpadesMetaInitTipCondition = "{ tc_lb 3.5, cb 2.1 }";
    private const string SpadesMetaPreliminaryInitTipCondition = "loop 2 { rlmk 1., cb 1.2, mmm 2 } { rlmk 1., cb 1.2, mmm 0.05 } { rl 0.2, cb 1.2 }";
    private const int SpadesMetaFlankRange = 30;                    // meta_mode.info flanking_range
    internal const int SpadesMetaPairInfoMinEdgeLength = 900;       // meta_mode.info min_edge_length_for_is_count
    private const int SpadesMetaUniquenessLength = 1500;            // isec.uniqueness_length / her.uniqueness_length

    /// <summary>The <c>simp</c> option values of <c>mda_mode.info</c> + <c>meta_mode.info</c> that are not engine values: the post-simplification removers of metaSPAdes.</summary>
    internal static SpadesSimplificationOptions SpadesMetaSimplification() => new()
    {
        FinalTipClipperCondition = SpadesMetaFinalTipCondition,
        FinalBulgeRemover = true,
        ComplexTipClipper = true,
        ComplexBulgeRemover = true,
        RelativeCoverageComponentRemover = true,
        RelativeCoverageComponentGap = 5.0,
        RelativeCoverageComponentLengthCoefficient = 3.0,
        RelativeCoverageComponentLengthWithTipsCoefficient = 5.0,
        RelativeCoverageComponentMaxVertexCount = 100,
        RelativeCoverageComponentMaxEcLengthCoefficient = 300,
        RelativeCoverageComponentMaxCoverageCoefficient = -1.0,
        RelativeEdgeDisconnector = true,
        RelativeEdgeDisconnectorDiffMultiplier = 10.0,
        RelativeEdgeDisconnectorUnconditionalMultiplier = 50.0,
    };

    internal static SpadesPathExtendOptions SpadesMetaPathExtendOptions() => SpadesMetaPathExtend(preliminary: false);

    /// <summary>The engine values of <c>meta_mode.info</c> for the main (<paramref name="preliminary"/> false) and the <c>preliminary_simp</c> configuration.</summary>
    private static SpadesConfig SpadesMetaPlasmidConfig(SpadesSimplificationOptions options)
    {
        // metaviral_mode.info subspecies_br: max_bulge_length_coefficient 30, max_coverage 1e6, max_relative_coverage 15, max_delta 45, max_relative_delta 0.2, min_identity 0.7 (two_step_rr false: no preliminary stage)
        var subspecies = new SpadesConfig(30.0, 100, 1000000.0, 15.0, 45, 0.2, 1000, 3000, false, -1.0, true, options with { BulgeMinIdentity = 0.7 });
        return SpadesMetaConfig(options, preliminary: false) with { SubspeciesBulge = subspecies, Preliminary = null };
    }

    private static SpadesConfig SpadesMetaConfig(SpadesSimplificationOptions options, bool preliminary)
    {
        // br: max_coverage 1e6, max_relative_coverage 5 (preliminary 0.5), max_delta 10, max_relative_delta 0.1; the other values are those of simplification.info
        var main = new SpadesConfig(3.0, 100, 1000000.0, preliminary ? 0.5 : 5.0, 10, 0.1, 1000, 3000, false, -1.0, true, options)
        {
            Meta = true,
            CycleIterations = 3,
            TipConditionText = SpadesMetaTipCondition,
            EcTipCoefficient = null,
            EcLengthBonus = 30,
            CycleEcBound = 2.5,                                       // ec.condition { ec_lb 30, icb 2.5 }
            InitTipCondition = preliminary ? SpadesMetaPreliminaryInitTipCondition : SpadesMetaInitTipCondition,
            InitEcLengthBonus = preliminary ? 0 : 10,
            InitEcBound = preliminary ? 0.9 : 1.5,
            DisconnectFlankCoverage = preliminary ? 0.8 : -1.0,
        };
        if (preliminary) return main;
        // final_br (main_iteration_only): max_bulge_length_coefficient 30, max_relative_coverage 0.5, max_delta 45, max_relative_delta 0.1, min_identity 0.7
        var finalBr = new SpadesConfig(30.0, 100, 1000000.0, 0.5, 45, 0.1, 1000, 3000, false, -1.0, true, options with { BulgeMinIdentity = 0.7 });
        return main with { FinalBulge = finalBr, Preliminary = SpadesMetaConfig(options, preliminary: true) };
    }

    /// <summary>The <c>pe.params</c> of <c>mda_mode.info</c> + <c>meta_mode.info</c>; <paramref name="preliminary"/> = the <c>prelim_pe</c> block of the first repeat resolution.</summary>
    private static SpadesPathExtendOptions SpadesMetaPathExtend(bool preliminary)
    {
        var main = new SpadesPathExtendOptions
        {
            UnevenDepth = true,
            SingleThreshold = 0.3,
            WeightThreshold = 0.6,
            MaxRepeatLength = 1000000,
            OverlapRemovalCutAll = true,
            MaxPathDifference = 0,
            PacBioLongReads = new SpadesLongReadsOptions(1.9, 20.0, 10.0, 1000),        // long_reads.pacbio_reads of meta_mode.info
            UseCoordinatedCoverage = true,
            CoordinatedCoverageMinPathLength = 10000,
        };
        return preliminary
            ? main with { OldScaffoldingMode = true, OverlapRemoval = false, UseCoordinatedCoverage = false }
            : main;
    }

    /// <summary>The BayesHammer options of <paramref name="mode"/>: <c>spades.py</c> sets <c>count_filter_singletons</c> for <c>--meta</c> and <c>--large-genome</c> (<c>options_parser.py</c>).</summary>
    private static BayesHammerOptions? SpadesHammerOptionsFor(SpadesAssemblyMode mode, BayesHammerOptions? options)
        => mode is SpadesAssemblyMode.LargeGenome or SpadesAssemblyMode.Meta or SpadesAssemblyMode.RnaViral or SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral ? (options ?? new BayesHammerOptions()) with { FilterSingletons = true } : options;

    /// <summary>
    /// The input restrictions of <c>spades.py --meta</c>: exactly one paired-end library (its own single reads included) and at most one further library of any kind (mate pairs, high-quality
    /// mate pairs, an <c>--s</c> single-read library, trusted or untrusted contigs, Sanger, PacBio or Nanopore reads): <c>options_parser.py</c> counts the libraries and
    /// <c>MetaCompatibleLibraries</c> of <c>spades-core</c> refuses more than two. <c>--metaplasmid</c> / <c>--metaviral</c> have only the <c>spades.py</c> count (one further library of any kind
    /// besides one long-read library, or two when there are two long-read libraries). No <c>--careful</c>, <c>--mismatch-correction</c> or <c>--cov-cutoff</c>.
    /// </summary>
    private static void ValidateSpadesMeta(IReadOnlyList<string>? reads, IReadOnlyList<SpadesPairedLibrary> libraries, IReadOnlyList<SpadesContigLibrary>? contigLibraries,
        bool careful, SpadesCoverageCutoff? coverageCutoff, SpadesAssemblyMode mode, bool assemblyGraph = false)
    {
        const string Libraries = "spades.py: you cannot specify any data types except a single paired-end library (optionally accompanied by a single library of PacBio reads or Nanopore reads) in metaSPAdes mode" +
            " (one further library of another kind is accepted as well).";
        if (careful) throw new ArgumentException("spades.py: you cannot specify --careful, --mismatch-correction or --cov-cutoff in metagenomic mode.", nameof(careful));
        if (coverageCutoff is { Enabled: true })
            throw new ArgumentException("spades.py: you cannot specify --careful, --mismatch-correction or --cov-cutoff in metagenomic mode.", nameof(coverageCutoff));
        if (libraries.Count(l => l.Type == SpadesLibraryType.PairedEnd) != 1)
            throw new ArgumentException(Libraries, nameof(libraries));
        int longReads = contigLibraries?.Count(l => l?.Type is SpadesContigLibraryType.PacBio or SpadesContigLibraryType.Nanopore) ?? 0;
        int further = libraries.Count - 1 + (contigLibraries?.Count ?? 0)
            + (reads is { Count: > 0 } && SpadesUnpairedReads(reads, libraries).Single.Count > 0 ? 1 : 0);
        // an assembly graph is a library of its own: it takes the second place of MetaCompatibleLibraries (--bio) and the graph slot of the spades.py count
        int limit = (mode == SpadesAssemblyMode.Meta ? 1 : 1 + Math.Max(1, longReads)) - (assemblyGraph ? 1 : 0);
        if (further > limit)
            throw new ArgumentException(Libraries, contigLibraries is { Count: > 0 } ? nameof(contigLibraries) : nameof(libraries));
    }

    /// <summary>
    /// The first phase of <c>two_step_rr</c> at the last k, on the preliminarily simplified graph: <c>PairInfoCount</c>, <c>DistanceEstimation</c> and <c>RepeatResolution</c> with the <c>prelim_pe</c>
    /// parameters; the contigs (<c>first_pe_contigs.fasta</c>) become the <c>PathExtendContigs</c> library of the second phase (<see cref="SpadesContigLibraryPaths.FirstPhaseContigs"/>).
    /// </summary>
    private static IReadOnlyList<string> SpadesMetaFirstPhase(SpadesRun run, IReadOnlyList<SpadesPairedLibrary> libraries, SpadesPairInfoOptions pairOptions,
        List<IReadOnlyDictionary<int, long>?> insertSizeDistributions, List<SpadesPathExtendResult> firstAssembly, IReadOnlyList<SpadesContigLibrary>? contigLibraries)
    {
        var assembly = new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0);
        var info = SpadesPairInfoOfRun(run, assembly, libraries, pairOptions, contigLibraries: null);
        insertSizeDistributions.AddRange(info.Libraries.Select(l => l.Estimate?.Distribution));
        // the contig and long-read libraries are in the dataset but HybridLibrariesAligning has not run: PairInfoCount skips them ("was mapped earlier"), so they have no paths, yet they
        // make RepeatResolution::HasValidLibs true and get their (empty) extenders. A path-extend-contigs library is no hybrid library: PairInfoCount maps it now
        if (contigLibraries is { Count: > 0 })
            info = info with
            {
                ContigLibraries = contigLibraries.Select((l, i) => new SpadesContigLibraryPaths(info.Libraries.Count + i, l.Type,
                    l.Type == SpadesContigLibraryType.PathExtendContigs ? run.Graph!.MapFirstPhaseContigs(l.Contigs.SelectMany(PreprocessContig).ToList()) : Array.Empty<SpadesContigPath>())).ToList(),
            };
        var distances = EstimateSpadesDistances(info, SpadesDistanceEstimationOptions.ForMode(SpadesAssemblyMode.Meta));
        var first = ExtendSpadesPaths(distances, SpadesMetaPathExtend(preliminary: true));
        firstAssembly.Add(first);        // first_pe_contigs.fasta and strain_graph.gfa
        return first.Contigs.Select(c => c.Sequence).ToList();
    }

    /// <summary><c>FillPBUniqueEdgeStorages</c>: by coverage, or from the long-read paths with <c>uneven_depth</c>. <paramref name="longMaps"/> are those of the scaffolding libraries (every contig library but the path-extend contigs).</summary>
    private static PeMate.UniqueStorage PbUniqueEdgeStorage(PeGraph g, SpadesDistanceEstimationResult distances, IReadOnlyList<SpadesContigLibraryPaths> contigLibraries,
        IReadOnlyList<PeCoverMap> longMaps, SpadesPathExtendOptions options)
    {
        if (!options.UnevenDepth) return PeMate.FillUniqueEdgeStorage(g, 500, 0.5);
        // GetLongReadsConfig: the contig libraries use `contigs`, the long-read libraries `pacbio_reads`
        var libraries = contigLibraries.Where(l => l.Type != SpadesContigLibraryType.PathExtendContigs)
            .Select((l, i) => (longMaps[i], (l.Type is SpadesContigLibraryType.Trusted or SpadesContigLibraryType.Untrusted ? options.ContigsLongReads : options.PacBioLongReads).UniqueEdgePriority)).ToList();
        return FillUniqueEdgesWithLongReads(g, new SpadesDeGraph(distances.PairInfo.Edges), libraries, distances.Libraries.Select(d => d.Clustered).ToList());
    }

    /// <summary>
    /// <c>FillPBUniqueEdgeStorages</c> with <c>uneven_depth</c>: the unique edges of the long-read scaffolder come from the long-read paths
    /// (<c>ScaffoldingUniqueEdgeAnalyzer(500)::FillUniqueEdgesWithLongReads</c>: an edge of at least 500 (k+1)-mers whose paths agree on the next long edge in both directions) and lose those
    /// whose clustered paired-end neighbours do not meet again (<c>ClearLongEdgesWithPairedLib</c>).
    /// </summary>
    private static PeMate.UniqueStorage FillUniqueEdgesWithLongReads(PeGraph g, SpadesDeGraph graph, IReadOnlyList<(PeCoverMap Map, double UniqueEdgePriority)> longLibraries,
        IReadOnlyList<IReadOnlyList<SpadesClusteredPoint>> pairedIndices)
    {
        const int LengthCutoff = 500, MaxDifferentEdges = 20, OverwhelmingMajority = 10;
        var storage = new PeMate.UniqueStorage { MinLength = LengthCutoff };

        bool Conservative(int e, PeCoverMap map, double priority, int direction)
        {
            var active = new List<(PePath Path, int Position)>();
            long loopWeight = 0, otherWeight = 0;
            foreach (var path in map.Covering(e))
            {
                var positions = path.FindAll(e);
                long weight = (long)XMath.Round(path.Weight);
                if (positions.Count > 1) loopWeight += weight;
                else
                {
                    if (path.Size > 1) otherWeight += weight;
                    active.Add((path, positions[0]));
                }
            }

            if (loopWeight > 2 && loopWeight * OverwhelmingMajority > otherWeight) return false;
            while (active.Count > 0)
            {
                var voting = new SortedDictionary<int, long>();
                for (int i = 0; i < active.Count; i++)
                {
                    var (path, position) = active[i];
                    int current = position + direction;
                    active[i] = (path, path.Size);
                    for (; current >= 0 && current < path.Size; current += direction)
                    {
                        if (g.Length(path.At(current)) < LengthCutoff) continue;
                        voting[path.At(current)] = voting.GetValueOrDefault(path.At(current)) + (long)XMath.Round(path.Weight);
                        active[i] = (path, current);
                        break;
                    }
                }

                if (voting.Count == 0) break;
                int next = -1;
                long best = 0, alternative = 0;
                foreach (var (edge, weight) in voting)
                    if (weight > best) (next, best) = (edge, weight);
                foreach (var (edge, weight) in voting)
                    if (edge != next && weight > 2) alternative += weight;
                if (XMath.Ls((double)best, priority * alternative)) return false;
                active.RemoveAll(a => a.Position >= a.Path.Size || a.Path.At(a.Position) != next);
            }

            return true;
        }

        foreach (var (map, priority) in longLibraries)
            foreach (int e in g.Edges)
                if (g.Length(e) >= LengthCutoff && Conservative(e, map, priority, 1) && Conservative(e, map, priority, -1))
                    storage.Edges.Add(e);

        foreach (var index in pairedIndices)
        {
            var byFirst = index.GroupBy(p => p.First).ToDictionary(x => x.Key, x => x.GroupBy(p => p.Second).OrderBy(y => y.Key)
                .Select(y => (Edge: y.Key, Weight: y.Sum(p => p.Weight))).ToList());
            var erase = new HashSet<int>();
            foreach (int from in storage.Edges)
            {
                if (!byFirst.TryGetValue(from, out var neighbours)) continue;
                var next = neighbours.Where(n => n.Edge != from && n.Edge != g.Conj(from) && XMath.Gr(n.Weight, 1.0))
                    .ToList();
                // std::sort by math::gr, then resize(max_different_edges)
                LibstdcxxSort.Sort(next, static (a, b) => XMath.Gr(a.Weight, b.Weight));
                if (next.Count > MaxDifferentEdges) next.RemoveRange(MaxDifferentEdges, next.Count - MaxDifferentEdges);
                if (!CommonChildren(next)) { erase.Add(from); erase.Add(g.Conj(from)); }
            }

            storage.Edges.ExceptWith(erase);
        }

        return storage;

        // FindCommonChildren: every two comparably supported neighbours reach a common vertex (bounded Dijkstra: length 1000, 1000 vertices)
        bool CommonChildren(IReadOnlyList<(int Edge, double Weight)> next)
        {
            var cache = new Dictionary<string, HashSet<string>>(StringComparer.Ordinal);
            HashSet<string> Children(string v)
            {
                if (cache.TryGetValue(v, out var known)) return known;
                var dijkstra = new SpadesDistanceEstimation.Dijkstra(graph, 1000, 1000);
                dijkstra.Run(v);
                return cache[v] = new HashSet<string>(dijkstra.Dist.Keys, StringComparer.Ordinal) { v };
            }

            for (int i = 0; i < next.Count; i++)
                for (int j = i + 1; j < next.Count; j++)
                {
                    if (!(next[i].Weight * OverwhelmingMajority > next[j].Weight && next[j].Weight * OverwhelmingMajority > next[i].Weight)) continue;
                    var first = Children(g.End(next[i].Edge));
                    var second = Children(g.End(next[j].Edge));
                    if (!first.Contains(g.Start(next[j].Edge)) && !second.Contains(g.Start(next[i].Edge)) && !first.Overlaps(second)) return false;
                }

            return true;
        }
    }

    private sealed partial class SpadesGraph
    {
        /// <summary><c>MismatchTipCondition</c> (<c>mmm</c>): a longer outgoing edge of the start vertex differs from the edge in at most <paramref name="maxDiff"/> positions after the first k
        /// (a value below 1 is a fraction of the edge length); the edge or its conjugate.</summary>
        private bool MismatchTip(int e, double maxDiff) => MismatchTipOneStrand(e, maxDiff) || MismatchTipOneStrand(Conj(e), maxDiff);

        private bool MismatchTipOneStrand(int e, double maxDiff)
        {
            int length = Length(e);
            long bound = SpadesRound(XMath.Ge(maxDiff, 1.0) ? maxDiff : maxDiff * length);
            string sequence = _edges[e].Seq;
            foreach (int other in Outs(St(e)))
            {
                if (other == e || length >= Length(other)) continue;
                string alternative = _edges[other].Seq;
                int mismatches = 0;
                for (int i = _k; i < sequence.Length; i++)
                    if (sequence[i] != alternative[i]) mismatches++;
                if (mismatches <= bound) return true;
            }

            return false;
        }

        /// <summary><c>LowFlankDisconnectorInstance</c>: <c>DisconnectionAlgorithm</c> of the edges of a branching vertex whose flanking coverage at the start is at most <paramref name="bound"/>.</summary>
        private PersistentAlgo NewLowFlankDisconnector(double bound)
            => new RelativeDisconnector(this, e => OutCount(St(e)) > 1 && XMath.Le(FlankCov(e), bound));

        /// <summary><c>Thorn remover (meta)</c>: a short edge (≤ k + 100) that is highly covered around on four sides (flanking coverage, gap 2), follows a unique edge and jumps to the conjugate of its
        /// end by a path of at most 5 edges and 15000 (k+1)-mers (<c>TopologicalThornCondition</c>).</summary>
        private PersistentAlgo NewMetaThornRemover()
        {
            int maxLength = _k + 100;                                   // isec.max_ec_length_coefficient
            const int SpanDistance = 15000, MaxEdgeCount = 5;
            return new MetaThornRemover(this, e => Length(e) <= maxLength && HighlyCoveredOnFourSides(e, 2.0)
                && InCount(St(e)) == 1 && UniquePathLengthLowerBound(St(e).In!.First(), SpadesMetaUniquenessLength)
                && ShortThorn(e, SpanDistance, MaxEdgeCount));
        }

        private sealed class MetaThornRemover : PersistentAlgo
        {
            private readonly Func<int, bool> _cond;

            public MetaThornRemover(SpadesGraph g, Func<int, bool> cond) : base(g) { _cond = cond; }

            // ParallelEdgeRemovingAlgorithm defaults: canonical_only false, identity priority, changes tracked
            protected override bool CanonicalOnly => false;
            protected override bool Interesting(int e) => _cond(e);

            protected override bool Process(int e)
            {
                if (!_cond(e)) return false;
                G.DeleteEdge(e);
                return true;
            }
        }

        /// <summary><c>RelativeCoverageHelper::AnyHighlyCoveredOnFourSides</c>: at both ends of the edge an incoming and an outgoing edge have flanking coverage above <paramref name="gap"/> times its own.</summary>
        private bool HighlyCoveredOnFourSides(int e, double gap)
        {
            bool Side(SpadesVertex v, double local)
                => AnyHighlyCovered(Ins(v), v, local, gap) && AnyHighlyCovered(Outs(v), v, local, gap);

            return Side(St(e), FlankCov(e)) && Side(En(e), FlankCov(Conj(e)));
        }

        /// <summary><c>TopologicalThornCondition</c> with <c>max_edge_cnt</c>: start → conjugate end in at most <paramref name="maxEdges"/> edges of total length at most <paramref name="span"/>.</summary>
        private bool ShortThorn(int e, int span, int maxEdges)
        {
            SpadesVertex s = St(e), t = En(e);
            if (s == t || OutCount(s) != 2 || InCount(s) != 1 || OutCount(t) != 1 || InCount(t) != 2) return false;
            SpadesVertex target = t.Conj;
            if (target == s) return true;
            // shortest length to every vertex reachable with 1, 2, ... maxEdges edges
            var frontier = new Dictionary<SpadesVertex, long>() { [s] = 0 };
            for (int step = 0; step < maxEdges && frontier.Count > 0; step++)
            {
                var next = new Dictionary<SpadesVertex, long>();
                foreach (var (v, distance) in frontier)
                    foreach (int x in Outs(v))
                    {
                        long d = distance + Length(x);
                        if (d > span) continue;
                        SpadesVertex w = En(x);
                        if (w == target) return true;
                        if (!next.TryGetValue(w, out long old) || d < old) next[w] = d;
                    }

                frontier = next;
            }

            return false;
        }

        /// <summary><c>MetaHiddenECRemover</c>: at a vertex with one unique incoming edge and two outgoing edges that are each other's conjugate, the outgoing edge of the lower flanking coverage is
        /// disconnected when <paramref name="relativeThreshold"/> times it is below the other one, otherwise both are.</summary>
        private void RemoveMetaHiddenEc(int uniquenessLength, double relativeThreshold)
        {
            bool Suspicious(SpadesVertex v)
            {
                if (InCount(v) != 1 || OutCount(v) != 2) return false;
                var outgoing = Outs(v);
                return Conj(outgoing[0]) == outgoing[1] && UniquePathLengthLowerBound(v.In!.First(), uniquenessLength);
            }

            int trim = _k + 1;
            bool changed = true;
            while (changed)
            {
                var candidates = InIdOrder(Vertices().Where(Suspicious));
                int triggered = 0;
                foreach (SpadesVertex v in candidates)
                {
                    if (!Suspicious(v)) continue;
                    var edges = Outs(v).ToList();
                    if (XMath.Gr(FlankCov(edges[0]), FlankCov(edges[^1]))) edges.Reverse();
                    if (XMath.Gr(FlankCov(edges[^1]), FlankCov(edges[0]) * relativeThreshold))
                        Disconnect(edges[0], trim, true);
                    else
                        while (OutCount(v) > 0) Disconnect(v.Out!.First(), trim, false);
                    triggered++;
                }

                changed = triggered > 0;
            }
        }

        /// <summary>
        /// <c>GappedPathExtractor</c> (<c>long_read_mapper.cpp</c>: <c>path-extend-contigs</c> and <c>tslr</c> libraries): equal consecutive edges are merged, an edge needs more than 100 mapped bases or a
        /// mapped share above 0.3, gaps between the edges are closed by <c>TryCloseGap</c>, otherwise the path is cut.
        /// </summary>
        private List<List<int>> GappedContigPaths(SpadesDeGraph deGraph, List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)> mapping)
        {
            var result = new List<List<int>>();
            var kept = new List<int>();
            int at = 0, previous = -1;
            foreach (var m in mapping)
            {
                if (m.edge == previous) continue;            // MappingPathFixer::DeleteSameEdges
                previous = m.edge;
                while (mapping[at].edge != m.edge) at++;
                long mapped = 0;
                for (; at < mapping.Count && mapping[at].edge == m.edge; at++) mapped += mapping[at].initEnd - mapping[at].initStart;
                if (mapped > 100 || XMath.Gr((double)mapped / Length(m.edge), 0.3)) kept.Add(m.edge);
            }

            var piece = new List<int>();
            foreach (int edge in kept)
            {
                if (piece.Count > 0 && deGraph.End(piece[^1]) != deGraph.Start(edge))
                {
                    var closure = TryCloseGap(deGraph, deGraph.End(piece[^1]), deGraph.Start(edge));
                    if (closure.Count > 0) piece.AddRange(closure);
                    else
                    {
                        result.Add(piece);
                        piece = new List<int>();
                    }
                }

                piece.Add(edge);
            }

            if (piece.Count > 0) result.Add(piece);
            return result;
        }

        /// <summary>
        /// The <c>LongReadMapper</c> of a <c>PathExtendContigs</c> library: every first-phase contig is mapped on the final graph and split by <c>GappedPathExtractor</c>
        /// (an edge needs more than 100 mapped bases or a mapped share above 0.3; gaps are closed by <c>TryCloseGap</c>, otherwise the path is cut); equal paths add their weight.
        /// </summary>
        public List<SpadesContigPath> MapFirstPhaseContigs(IReadOnlyList<string> contigs)
        {
            if (_edges.Count == 0) return new List<SpadesContigPath>();        // nothing to map on (--plasmid can remove every edge)
            int k1 = _k + 1;
            var index = BuildEdgeIndex();
            NormalizeKmerMap();
            var deGraph = new SpadesDeGraph(PairInfoEdges());
            var storage = new Dictionary<string, (List<int> Edges, int Weight)>(StringComparer.Ordinal);
            foreach (string contig in contigs)
            {
                foreach (var piece in GappedContigPaths(deGraph, MapSequence(contig, k1, index).ToList()))
                {
                    string id = string.Join(',', piece);
                    storage[id] = storage.TryGetValue(id, out var entry) ? (entry.Edges, entry.Weight + 1) : (piece, 1);
                }
            }

            var paths = storage.Values.ToList();
            paths.Sort(static (a, b) =>
            {
                for (int i = 0; i < a.Edges.Count && i < b.Edges.Count; i++)
                    if (a.Edges[i] != b.Edges[i]) return a.Edges[i].CompareTo(b.Edges[i]);
                return a.Edges.Count.CompareTo(b.Edges.Count);
            });
            return paths.Select(p => new SpadesContigPath(p.Edges, new int[p.Edges.Count], new string?[p.Edges.Count]) { Weight = p.Weight }).ToList();
        }
    }

    #endregion
}
