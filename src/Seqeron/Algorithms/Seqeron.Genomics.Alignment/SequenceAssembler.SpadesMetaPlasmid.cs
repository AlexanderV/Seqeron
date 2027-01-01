using System.Globalization;
using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;

namespace Seqeron.Genomics.Alignment;

// spades.py --metaplasmid / --metaviral, ablab/spades v3.15.5: mda_mode.info + meta_mode.info + plasmid_mode.info + metaplasmid_mode.info | metaviral_mode.info
// ("mode metaextrachromosomal", two_step_rr false); pipeline.cpp AddMetaplasmidStages (RepeatResolution and contig output, then ChromosomeRemoval(cov) / RepeatResolution / contig output for
// cov = 5, 10, 15, ... < 600); ChromosomeRemover::RunMetaPipeline; PairedIndexHandler (the paired index follows the merged and deleted edges); contig_output_stage.cpp (circular, linear-repeat and
// linear records); spades_pipeline/scripts/plasmid_glue.py.

/// <summary>Which of the three record files of a coverage cutoff a metaplasmidSPAdes contig comes from.</summary>
public enum SpadesExtrachromosomalType
{
    /// <summary><c>*.circular.fasta</c>: a circular path of at least 1000 k-mers not mostly used before.</summary>
    Circular,
    /// <summary><c>*.linearrepeat.fasta</c> (<c>--metaviral</c>): a linear genome with a terminal repeat (a tip and a self-loop, the "nine shape").</summary>
    LinearRepeat,
    /// <summary><c>*.linears.fasta</c> (<c>--metaviral</c>): a path of at least 500 k-mers between two of the initial dead ends.</summary>
    Linear,
}

/// <summary>One record of <c>contigs.fasta</c> of <c>spades.py --metaplasmid</c> / <c>--metaviral</c>.</summary>
/// <param name="Name"><c>NODE_i_length_L_cov_C_cutoff_X_type_T</c> (numbering restarts in every file of a cutoff, as in the reference; unlike <c>--plasmid</c> there is no <c>_component_N</c>).</param>
/// <param name="Sequence">The sequence.</param>
/// <param name="Coverage">The k-mer coverage of the path.</param>
/// <param name="Cutoff">The coverage cutoff of the <c>ChromosomeRemoval</c> round (0 = the graph before the first round).</param>
/// <param name="Type">The file of the record.</param>
public sealed record SpadesExtrachromosomalContig(string Name, string Sequence, double Coverage, int Cutoff, SpadesExtrachromosomalType Type);

/// <summary>Result of <see cref="SequenceAssembler.AssembleDeBruijnSpadesMetaPlasmid"/>.</summary>
/// <param name="Contigs"><c>contigs.fasta</c> (SPAdes writes the same file as <c>scaffolds.fasta</c>), ordered by cutoff and, within a cutoff, circular, linear-repeat, linear. The reference concatenates the files in the
/// order the file system lists them, which is not reproducible.</param>
/// <param name="BeforeRepeatResolution"><c>before_rr.fasta</c> of the last k.</param>
/// <param name="KSizes">The k list used.</param>
public sealed record SpadesExtrachromosomalAssembly(IReadOnlyList<SpadesExtrachromosomalContig> Contigs, IReadOnlyList<string> BeforeRepeatResolution, IReadOnlyList<int> KSizes)
{
    internal (SequenceAssembler.PeCore.PeGraph Graph, SequenceAssembler.PeCore.PeContainer Paths)? DomainPaths { get; init; }
}

public static partial class SequenceAssembler
{
    #region SPAdes --metaplasmid / --metaviral

    private const int SpadesMinCircularLength = 1000;        // plasmid.min_circular_length
    private const int SpadesMinLinearLength = 500;           // plasmid.min_linear_length
    private const double SpadesUsedPathFraction = 0.8;       // contig_output_stage.cpp LARGE_FRACTION
    private const int SpadesPlasmidAdditiveStep = 5;         // plasmid.additive_step
    private const double SpadesPlasmidRelativeStep = 1.3;    // plasmid.relative_step
    private const int SpadesPlasmidMaxCoverage = 600;        // pipeline.cpp max_cov

    internal static bool IsSpadesMetaPlasmid(SpadesAssemblyMode mode) => mode is SpadesAssemblyMode.MetaPlasmid or SpadesAssemblyMode.MetaViral;

    /// <summary>The coverage cutoffs of the chromosome removal rounds: 5, 10, 15, 20, 26, 33, 42, ... below 600.</summary>
    internal static IEnumerable<int> SpadesMetaPlasmidCutoffs()
    {
        for (int cov = SpadesPlasmidAdditiveStep; cov < SpadesPlasmidMaxCoverage; cov = Math.Max(cov + SpadesPlasmidAdditiveStep, (int)(cov * SpadesPlasmidRelativeStep)))
            yield return cov;
    }

    /// <summary>
    /// <c>spades.py --metaplasmid</c> (metaplasmidSPAdes) or, with <paramref name="viral"/>, <c>spades.py --metaviral</c> (metaviralSPAdes) on reads: the metaSPAdes graph (plasmid k list, one repeat
    /// resolution), then repeatedly the removal of the edges below a rising coverage cutoff with repeat resolution on what is left, collecting circular (and for <c>--metaviral</c> linear) sequences.
    /// Input restrictions of <c>--meta</c> (one paired-end library, optionally PacBio or Nanopore reads; no <c>--careful</c> / <c>--cov-cutoff</c>). BayesHammer is a separate stage
    /// (<see cref="AssembleDeBruijnSpadesCorrectedPaired"/>).
    /// </summary>
    /// <param name="reads">Reads of the library (consecutive mates, or explicit pairs).</param>
    /// <param name="libraries">Exactly one paired-end library.</param>
    /// <param name="kSizes">Strictly increasing odd k sizes; <c>null</c> = <see cref="SpadesPlasmidAutoKSizes"/> of the estimated read length.</param>
    /// <param name="viral"><c>--metaviral</c>.</param>
    /// <param name="options">Simplification options; <c>null</c> = the values of the mode.</param>
    /// <param name="contigLibraries">A PacBio or Nanopore library (hybrid gap closing only: the plasmid pipeline has no long-read extenders).</param>
    /// <param name="assemblyGraph">
    /// <c>--assembly-graph</c>: the text of a GFA 1 file. The graph is loaded (<c>LoadGraph</c>) instead of constructed and simplified from the reads, which only supply the pair information: a segment
    /// per edge with raw coverage <c>KC:i</c>, links with one odd overlap k (the only k; <paramref name="kSizes"/> null = that k), no flanking coverage, read length 0 in the length cut-offs.
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="reads"/> or <paramref name="libraries"/> is null.</exception>
    /// <exception cref="ArgumentException">A library set or option that <c>spades.py</c> refuses in metagenomic mode.</exception>
    public static SpadesExtrachromosomalAssembly AssembleDeBruijnSpadesMetaPlasmid(
        IReadOnlyList<string> reads, IReadOnlyList<SpadesPairedLibrary> libraries, IReadOnlyList<int>? kSizes = null, bool viral = false,
        SpadesSimplificationOptions? options = null, IReadOnlyList<SpadesContigLibrary>? contigLibraries = null, string? assemblyGraph = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(libraries);
        var mode = viral ? SpadesAssemblyMode.MetaViral : SpadesAssemblyMode.MetaPlasmid;
        return SpadesMetaPlasmid(reads, kSizes, libraries, options, contigLibraries, mode, careful: false, coverageCutoff: null, assemblyGraph).Assembly;
    }

    private static (SpadesExtrachromosomalAssembly Assembly, SpadesPairInfoResult? PairInfo) SpadesMetaPlasmid(
        IReadOnlyList<string> reads, IReadOnlyList<int>? kSizes, IReadOnlyList<SpadesPairedLibrary> libraries, SpadesSimplificationOptions? options,
        IReadOnlyList<SpadesContigLibrary>? contigLibraries, SpadesAssemblyMode mode, bool careful, SpadesCoverageCutoff? coverageCutoff, string? assemblyGraph = null)
    {
        var empty = new SpadesExtrachromosomalAssembly(Array.Empty<SpadesExtrachromosomalContig>(), Array.Empty<string>(), kSizes ?? Array.Empty<int>());
        if (reads.Count == 0) return (empty, null);
        ValidateSpadesMeta(reads, libraries, contigLibraries, careful, coverageCutoff, mode, assemblyGraph != null);
        var k = kSizes ?? (assemblyGraph != null ? new[] { SpadesGfaGraph.Parse(assemblyGraph).K } : ResolveSpadesKSizes(null, reads, libraries, mode));
        var (assembly, run) = AssembleSpadesCore(reads, k, null, null, careful, 0, options, libraries.Count > 0 ? libraries[0] : null, libraries.Skip(1).ToList(), mode, coverageCutoff, contigLibraries, assemblyGraph: assemblyGraph);
        if (run?.Graph == null) return (empty with { KSizes = k }, null);
        var graph = run.Graph;
        var pairOptions = SpadesPairInfoOptions.ForMode(mode);
        var info = SpadesPairInfoOfRun(run, assembly, libraries, pairOptions, contigLibraries) with { Mode = mode };
        var distances = EstimateSpadesDistances(info, SpadesDistanceEstimationOptions.ForMode(mode));
        // ContigOutput(GetBeforeRROutput) is part of the construction branch: no before_rr.fasta with an assembly graph
        var beforeRr = run.LoadedGraph ? new List<string>() : info.Edges.Where(e => e.Id <= e.Conjugate).Select(e => e.Sequence).ToList();
        // cfg.pd is loaded: the plasmid rules of path extension (no single-read / contig extenders, full unrolling of short loops) hold already for the first resolution
        var plasmidRules = new SpadesChromosomeRemovalReport(0, 0, 0, 0);

        var indices = distances.Libraries.Select(d => (Clustered: new SpadesPlasmidPairIndex(d.Clustered, info.Edges), Scaffolding: new SpadesPlasmidPairIndex(d.Scaffolding, info.Edges))).ToList();
        var used = new SpadesUsedEdges(graph);
        var records = new List<SpadesExtrachromosomalContig>();
        (PeGraph Graph, PeContainer Paths)? domainPaths = null;        // the "exSPAnder paths" the HMM stage reads: those of the last resolution
        HashSet<string>? forbidden = null;
        var observers = new List<ISpadesGraphObserver> { used };
        foreach (var (clustered, scaffolding) in indices)
        {
            observers.Add(clustered);
            observers.Add(scaffolding);
        }

        Output(0, info with { ChromosomeRemoval = plasmidRules }, distances.Libraries, new List<IReadOnlyList<int>>());
        foreach (var o in observers) graph.Observers.Add(o);
        try
        {
            foreach (int cov in SpadesMetaPlasmidCutoffs())
            {
                forbidden ??= graph.DeadEndVertices();
                var nineShapes = graph.RemoveChromosomeByCoverage(cov, forbidden, outputLinear: mode == SpadesAssemblyMode.MetaViral);
                var current = info with { Edges = graph.PairInfoEdges(), VertexPositions = graph.ReferenceVertexPositions(), ChromosomeRemoval = plasmidRules };
                var libs = distances.Libraries.Select((d, i) => d with { Clustered = indices[i].Clustered.Points(), Scaffolding = indices[i].Scaffolding.Points() }).ToList();
                Output(cov, current, libs, nineShapes);
            }
        }
        finally
        {
            graph.Observers.Clear();
        }

        return (new SpadesExtrachromosomalAssembly(records, beforeRr, k) { DomainPaths = domainPaths }, info);

        // ContigOutput(PlasmidContigs) after RepeatResolution
        void Output(int cutoff, SpadesPairInfoResult current, IReadOnlyList<SpadesLibraryDistances> libs, IReadOnlyList<IReadOnlyList<int>> nineShapes)
        {
            domainPaths = null;        // an emptied graph has no paths: the reference's last resolution replaces the previous ones
            if (current.Edges.Count == 0) return;
            var result = ExtendSpadesPaths(new SpadesDistanceEstimationResult(current, libs));
            domainPaths = result.DomainPaths;
            // output_contig_paths = ... && contig_paths.size(); PlasmidContigs writes nothing otherwise
            if (result.Scaffolds.Count == 0) return;
            var edges = current.Edges.ToDictionary(e => e.Id);
            int kmer = current.Edges[0].Sequence.Length - current.Edges[0].Length;

            var circulars = new List<SpadesPathExtendPath>();
            foreach (var path in result.BrokenPaths)
            {
                // BidirectionalPath::IsCircular: the start vertex of the first edge is the end vertex of the last
                bool circular = (edges[path.Edges[0]].StartVertex ?? edges[path.Edges[0]].Sequence[..kmer]) == (edges[path.Edges[^1]].EndVertex ?? edges[path.Edges[^1]].Sequence[^kmer..]);
                if (!circular || used.CheckUsedPath(path.Edges) || path.Sequence.Length - kmer < SpadesMinCircularLength) continue;
                circulars.Add(path);
            }

            Write(cutoff, SpadesExtrachromosomalType.Circular, circulars);
            if (mode != SpadesAssemblyMode.MetaViral) return;

            var repeats = nineShapes.Select(edgesOfPath => SpadesPathRecord(edgesOfPath, edges, kmer)).ToList();
            Write(cutoff, SpadesExtrachromosomalType.LinearRepeat, repeats);

            if (forbidden == null) return;
            var linears = new List<SpadesPathExtendPath>();
            foreach (var path in result.BrokenPaths)
            {
                if (path.Sequence.Length - kmer < SpadesMinLinearLength || used.CheckUsedPath(path.Edges)
                    || !forbidden.Contains(edges[path.Edges[0]].StartVertex ?? edges[path.Edges[0]].Sequence[..kmer])
                    || !forbidden.Contains(edges[path.Edges[^1]].EndVertex ?? edges[path.Edges[^1]].Sequence[^kmer..])) continue;
                linears.Add(path);
            }

            Write(cutoff, SpadesExtrachromosomalType.Linear, linears);
        }

        void Write(int cutoff, SpadesExtrachromosomalType type, List<SpadesPathExtendPath> paths)
        {
            var sorted = new List<SpadesPathExtendPath>(paths);
            LibstdcxxSort.Sort(sorted, static (a, b) => a.Sequence.Length != b.Sequence.Length ? a.Sequence.Length > b.Sequence.Length : XMath.Gr(a.Coverage, b.Coverage));
            string suffix = type switch { SpadesExtrachromosomalType.Circular => "circular", SpadesExtrachromosomalType.LinearRepeat => "linearrepeat", _ => "linears" };
            for (int i = 0; i < sorted.Count; i++)
            {
                var p = sorted[i];
                records.Add(new SpadesExtrachromosomalContig(
                    SpadesPlasmidContigName(i + 1, p.Sequence.Length, p.Coverage, null) + "_cutoff_" + cutoff.ToString(CultureInfo.InvariantCulture) + "_type_" + suffix,
                    p.Sequence, p.Coverage, cutoff, type));
            }
        }
    }

    /// <summary>A path of consecutive edges (the nine-shape "Plasmid paths"): its sequence and length-weighted coverage.</summary>
    private static SpadesPathExtendPath SpadesPathRecord(IReadOnlyList<int> path, IReadOnlyDictionary<int, SpadesGraphEdge> edges, int k)
    {
        var sequence = new System.Text.StringBuilder(edges[path[0]].Sequence);
        for (int i = 1; i < path.Count; i++) sequence.Append(edges[path[i]].Sequence.AsSpan(k));
        double sum = 0, length = 0;
        foreach (int e in path)
        {
            sum += edges[e].Coverage * edges[e].Length;
            length += edges[e].Length;
        }

        return new SpadesPathExtendPath(path, new int[path.Count], sequence.ToString(), sum / length);
    }

    /// <summary>A graph action handler: merges are announced before the old edges are deleted, for the path and for its reverse complement (<c>PairedHandlerApplier</c>).</summary>
    internal interface ISpadesGraphObserver
    {
        void Merge(IReadOnlyList<int> oldEdges, int newEdge);
        void Delete(int edge);
    }

    /// <summary><c>UsedEdgeHandler</c>: the bases of every edge already written as a circular or linear sequence; merged edges inherit the sum.</summary>
    private sealed class SpadesUsedEdges : ISpadesGraphObserver
    {
        private readonly SpadesGraph _graph;
        private readonly Dictionary<int, long> _used = new();

        public SpadesUsedEdges(SpadesGraph graph) => _graph = graph;

        public void Merge(IReadOnlyList<int> oldEdges, int newEdge) => _used[newEdge] = oldEdges.Sum(e => _used.GetValueOrDefault(e));

        public void Delete(int edge) => _used.Remove(edge);

        /// <summary><c>CheckUsedPath</c>: whether at least 0.8 of the path is used already; marks the path and its conjugate used either way.</summary>
        public bool CheckUsedPath(IReadOnlyList<int> path)
        {
            long used = 0, total = 0;
            foreach (int e in path)
            {
                total += _graph.Length(e);
                used += _used.GetValueOrDefault(e);
            }

            foreach (int e in path)
            {
                _used[e] = _graph.Length(e);
                _used[_graph.Conj(e)] = _graph.Length(e);
            }

            return XMath.Ge((double)used, total * SpadesUsedPathFraction);
        }
    }

    /// <summary>
    /// <c>PairedIndex&lt;PointTraits&gt;</c> with its <c>PairedIndexHandler</c>: points are stored as gaps (distance − length of the first edge, float) in histograms that a pair of edges shares with its conjugate
    /// pair; points at equal distance combine to the hull of their variance bounds with the summed weight.
    /// </summary>
    private sealed class SpadesPlasmidPairIndex : ISpadesGraphObserver
    {
        private record struct Point(float Gap, float Weight, float Variance);

        private readonly Dictionary<int, SortedDictionary<int, List<Point>>> _storage = new();
        private readonly Dictionary<int, (int Length, int Conjugate)> _edges = new();
        private SpadesGraph? _graph;

        public SpadesPlasmidPairIndex(IReadOnlyList<SpadesClusteredPoint> points, IReadOnlyList<SpadesGraphEdge> edges)
        {
            foreach (var e in edges) _edges[e.Id] = (e.Length, e.Conjugate);
            foreach (var p in points)
            {
                var pair = (p.First, p.Second);
                var conjugate = (_edges[p.Second].Conjugate, _edges[p.First].Conjugate);
                if (pair.CompareTo(conjugate) > 0) continue;        // the view of the histogram of the conjugate pair
                var histogram = Histogram(p.First, p.Second, out bool created);
                histogram.Add(new Point((float)p.Distance - _edges[p.First].Length, (float)p.Weight, (float)p.Variance));
                histogram.Sort(static (a, b) => a.Gap.CompareTo(b.Gap));
                if (created && pair != conjugate) View(conjugate.Item1, conjugate.Item2, histogram);
            }
        }

        public void Attach(SpadesGraph graph) => _graph = graph;

        private List<Point> Histogram(int first, int second, out bool created)
        {
            if (!_storage.TryGetValue(first, out var map)) _storage[first] = map = new SortedDictionary<int, List<Point>>();
            created = !map.TryGetValue(second, out var histogram);
            if (created) map[second] = histogram = new List<Point>();
            return histogram!;
        }

        private void View(int first, int second, List<Point> histogram)
        {
            if (!_storage.TryGetValue(first, out var map)) _storage[first] = map = new SortedDictionary<int, List<Point>>();
            map[second] = histogram;
        }

        private (int Length, int Conjugate) Edge(int e)
        {
            if (_edges.TryGetValue(e, out var known)) return known;
            return _edges[e] = (_graph!.Length(e), _graph.Conj(e));
        }

        private void Refresh(int e) => _edges[e] = (_graph!.Length(e), _graph.Conj(e));

        /// <summary><c>Histogram::merge_point</c> with <c>PointT::operator+</c>.</summary>
        private static void MergePoint(List<Point> histogram, Point point)
        {
            int at = 0;
            while (at < histogram.Count && XMath.Ls(histogram[at].Gap, point.Gap)) at++;
            if (at == histogram.Count || XMath.Ls(point.Gap, histogram[at].Gap))
            {
                histogram.Insert(at, point);
                return;
            }

            var old = histogram[at];
            float left = Math.Min(old.Gap - old.Variance, point.Gap - point.Variance);
            float right = Math.Max(old.Gap + old.Variance, point.Gap + point.Variance);
            histogram[at] = new Point((left + right) * 0.5f, old.Weight + point.Weight, (right - left) * 0.5f);
        }

        /// <summary><c>PairedIndex::Add</c> = <c>InsertWithConj</c> of the gap point.</summary>
        private void Add(int first, int second, float distance, float weight, float variance)
        {
            var point = new Point(distance - Edge(first).Length, weight, variance);
            var pair = (first, second);
            var conjugate = (Edge(second).Conjugate, Edge(first).Conjugate);
            var min = pair.CompareTo(conjugate) < 0 ? pair : conjugate;
            var max = min == pair ? conjugate : pair;
            var histogram = Histogram(min.Item1, min.Item2, out bool created);
            MergePoint(histogram, point);
            if (pair == conjugate) MergePoint(histogram, point);        // "this would double the weight of self-conjugate pairs"
            else if (created) View(max.Item1, max.Item2, histogram);
        }

        public void Delete(int edge)
        {
            if (!_storage.TryGetValue(edge, out var map)) return;
            foreach (int second in map.Keys.ToList())
            {
                var conjugate = (Edge(second).Conjugate, Edge(edge).Conjugate);
                Remove(conjugate.Item1, conjugate.Item2);
                Remove(edge, second);
            }
        }

        private void Remove(int first, int second)
        {
            if (!_storage.TryGetValue(first, out var map) || !map.Remove(second)) return;
            if (map.Count == 0) _storage.Remove(first);
        }

        public void Merge(IReadOnlyList<int> oldEdges, int newEdge)
        {
            // edge ids are reused: the new edge (and its conjugate) may carry the id of an edge deleted earlier, whose cached length is stale
            Refresh(newEdge);
            Refresh(Edge(newEdge).Conjugate);
            var shifts = new Dictionary<int, long>();
            var forbidden = new HashSet<int>();
            long shift = 0;
            foreach (int e in oldEdges)
            {
                shifts[e] = shift;
                shift += Edge(e).Length;
                forbidden.Add(Edge(e).Conjugate);
            }

            int length = Edge(newEdge).Length;
            foreach (int e in oldEdges)
            {
                if (!_storage.TryGetValue(e, out var map)) continue;
                var toAdd = new List<(int Second, float Distance, float Weight, float Variance)>();
                foreach (var (other, histogram) in map)
                {
                    int next = other;
                    if (forbidden.Contains(next)) continue;
                    long negative = 0;
                    if (shifts.TryGetValue(next, out long s))
                    {
                        negative = s;
                        next = newEdge;
                    }

                    foreach (var p in histogram)
                    {
                        float distance = p.Gap + Edge(e).Length;
                        distance += (float)((double)shifts[e] - negative);
                        if (length > distance && newEdge != next) continue;
                        toAdd.Add((next, distance, p.Weight, p.Variance));
                    }
                }

                foreach (var (second, distance, weight, variance) in toAdd) Add(newEdge, second, distance, weight, variance);
            }
        }

        /// <summary>Both orientations of every pair, ascending by edge ids and distance.</summary>
        public IReadOnlyList<SpadesClusteredPoint> Points()
        {
            var points = new List<SpadesClusteredPoint>();
            foreach (var (first, map) in _storage.OrderBy(p => p.Key))
                foreach (var (second, histogram) in map)
                    foreach (var p in histogram)
                        points.Add(new SpadesClusteredPoint(first, second, p.Gap + (float)Edge(first).Length, p.Weight, p.Variance));
            return points;
        }
    }

    private sealed partial class SpadesGraph
    {
        /// <summary>Handlers that follow the merges and deletions of the metaplasmid rounds.</summary>
        public List<ISpadesGraphObserver> Observers { get; } = new();

        /// <summary><c>FillForbiddenSet</c>: the vertices that are a dead start or a dead end.</summary>
        public HashSet<string> DeadEndVertices()
            => Vertices().Where(v => InCount(v) == 0 || OutCount(v) == 0).Select(v => v.Name).ToHashSet(StringComparer.Ordinal);

        private void PlasmidSimplify(IReadOnlySet<string> forbidden)
        {
            for (int i = 0; i < 10; i++)
            {
                var clipper = new PlasmidDeadEndRemover(this, forbidden);
                clipper.Run();
                clipper.Detach();
            }
        }

        /// <summary><c>ChromosomeRemover::RunMetaPipeline</c>: coverage filter at <paramref name="cutoff"/>, dead-end clipping that keeps the initial tips, small-component filter; returns the nine-shape paths.</summary>
        public IReadOnlyList<IReadOnlyList<int>> RemoveChromosomeByCoverage(double cutoff, IReadOnlySet<string> forbidden, bool outputLinear)
        {
            ClearIdState();                                       // ChromosomeRemoval stage
            foreach (var observer in Observers)
                if (observer is SpadesPlasmidPairIndex index) index.Attach(this);

            // OutputSuspiciousComponents: the component sizes before this round (FilterSmallComponents compares with them)
            var components = new PlasmidComponents();
            foreach (int e in EdgeIds.ToList())
                if (e <= Conj(e) && !components.Edge.ContainsKey(e)) components.Calculate(this, e);

            foreach (int e in EdgeIds.Where(e => e <= Conj(e)).ToList())        // CoverageFilter
            {
                if (!Exists(e) || St(e) == En(e) || XMath.Ge(Cov(e), cutoff)) continue;
                DeleteNow(e);
            }

            PlasmidCompressAll();
            PlasmidSimplify(forbidden);
            FilterSmallComponents(components, cutoff, forbidden);        // ChromosomeRemover: chromosome_coverage_ is ext_limit_, the cutoff of the round
            return outputLinear ? NineShapeComponents() : Array.Empty<IReadOnlyList<int>>();
        }

        /// <summary><c>GetNineShapeComponents</c>: two-edge-pair components made of a short incoming tip and a self-loop at its end; the scan stops at the first 4-edge component of another shape.</summary>
        private List<IReadOnlyList<int>> NineShapeComponents()
        {
            var seen = new HashSet<int>();
            var result = new List<IReadOnlyList<int>>();
            foreach (int first in EdgeIds.ToList())
            {
                if (seen.Contains(first)) continue;
                var component = new List<int>();
                var next = new Stack<int>();
                next.Push(first);
                long size = 0;
                int deadEnds = 0;
                while (next.Count > 0)
                {
                    int cur = next.Pop();
                    if (!seen.Add(cur)) continue;
                    component.Add(cur);
                    size += Length(cur);
                    SpadesVertex s = St(cur), t = En(cur);
                    if (InCount(s) == 0) deadEnds++;
                    if (OutCount(t) == 0) deadEnds++;
                    foreach (int x in Outs(s).Concat(Ins(s)).Concat(Outs(t)).Concat(Ins(t)).Append(Conj(cur))) next.Push(x);
                }

                if (component.Count != 4) continue;
                if (deadEnds != 2) break;
                component.Sort();
                int incoming = component.FindIndex(e => InCount(St(e)) == 0 && Length(e) < 0.3 * (size / 2));
                if (incoming < 0) break;
                int tip = component[incoming];
                int loop = component.FindIndex(e => St(e) == En(e) && St(e) == En(tip));
                if (loop < 0) break;
                result.Add(new[] { tip, component[loop] });
            }

            return result;
        }
    }

    #endregion
}
