using System.Globalization;

namespace Seqeron.Genomics.Alignment;

/// <summary>What the <c>ChromosomeRemoval</c> stage of <c>spades.py --plasmid</c> did to the graph of the last k.</summary>
/// <param name="ChromosomeCoverage">The median coverage of the edges longer than 1000 before the first removal (<c>chromosome_coverage_</c>; 0 when there is no such edge: "Plasmid detection failed, not enough long edges").</param>
/// <param name="UniformityFraction">The share of the long-edge length within 30% of that median (SPAdes warns below 0.8); 0 without long edges.</param>
/// <param name="EdgesBefore">Edges (both strands) of the simplified graph before the stage.</param>
/// <param name="EdgesAfter">Edges (both strands) left for repeat resolution.</param>
public sealed record SpadesChromosomeRemovalReport(double ChromosomeCoverage, double UniformityFraction, int EdgesBefore, int EdgesAfter);

/// <summary>One record of <c>contigs.fasta</c> / <c>scaffolds.fasta</c> of <c>spades.py --plasmid</c>.</summary>
/// <param name="Name">The SPAdes header: <c>NODE_i_length_L_cov_C_component_N</c> (without <c>_component_N</c> when the file is the edge list of the graph, e.g. <c>--disable-rr</c>).</param>
/// <param name="Sequence">The sequence (gaps of scaffolds are runs of N).</param>
/// <param name="Coverage">The k-mer coverage of the path.</param>
/// <param name="ComponentId">The connected component of the final graph that holds the path (0 = the component of the largest total length); <c>null</c> when the header has none.</param>
public sealed record SpadesPlasmidContig(string Name, string Sequence, double Coverage, int? ComponentId);

/// <summary>Result of <see cref="SequenceAssembler.AssembleDeBruijnSpadesPlasmid"/>.</summary>
/// <param name="Contigs"><c>contigs.fasta</c> in file order.</param>
/// <param name="Scaffolds"><c>scaffolds.fasta</c> in file order; empty when SPAdes writes none (<c>--disable-rr</c>, no resolvable path).</param>
/// <param name="ChromosomeRemoval">The report of the chromosome removal stage; <c>null</c> when the graph was never built (no reads).</param>
/// <param name="KSizes">The k list used.</param>
public sealed record SpadesPlasmidAssembly(
    IReadOnlyList<SpadesPlasmidContig> Contigs, IReadOnlyList<SpadesPlasmidContig> Scaffolds, SpadesChromosomeRemovalReport? ChromosomeRemoval, IReadOnlyList<int> KSizes);

public static partial class SequenceAssembler
{
    #region SPAdes --plasmid (plasmidSPAdes)

    // plasmid_mode.info, section "plasmid" (the values the isolate pipeline reads)
    private const int SpadesPlasmidLongEdgeLength = 1000;
    private const double SpadesPlasmidRelativeCoverage = 0.3;
    private const long SpadesPlasmidSmallComponentSize = 10000;
    private const double SpadesPlasmidSmallComponentRelativeCoverage = 1.5;
    private const long SpadesPlasmidMinComponentLength = 10000;
    private const int SpadesPlasmidMinIsolatedLength = 1000;

    /// <summary><c>options_storage.K_MERS_PLASMID_100</c> / <c>K_MERS_PLASMID_LONG</c>.</summary>
    private static readonly int[] SpadesKMersPlasmid100 = { 21, 33, 55, 77 };
    private static readonly int[] SpadesKMersPlasmidLong = { 21, 33, 55, 77, 99, 127 };

    /// <summary>
    /// The <c>-k auto</c> list of <c>spades.py --plasmid</c> (<c>spades_stage.generateK</c>): 21,33,55,77 for an estimated read length below 150, else 21,33,55,77,99,127; k values that are not smaller than the read length are dropped.
    /// </summary>
    public static IReadOnlyList<int> SpadesPlasmidAutoKSizes(int readLength)
    {
        int[] current = readLength >= 150 ? SpadesKMersPlasmidLong : SpadesKMersPlasmid100;
        return readLength <= current[^1] ? current.Where(k => k < readLength).ToArray() : current;
    }

    /// <summary>
    /// <c>spades.py --plasmid</c> (plasmidSPAdes 3.15.5) on reads: the k iterations and simplification of the default pipeline with the plasmid k list, then the <c>ChromosomeRemoval</c> stage
    /// (<c>modules/chromosome_remover.cpp</c>, <c>RunIsolatedPipeline</c>: edges longer than 1000 whose coverage is within 30% of the median of the long edges are removed unless they lie in a
    /// dead-end-free component below 300000; dead ends up to 1000 are clipped; small components are filtered), then pair info, distance estimation and path extension on what is left
    /// (no single-read / contig extenders, no main unique-edge storage, short loops of less than 1000 bases are unrolled completely). Contig names carry the graph component
    /// (<c>_component_N</c>). The same assembly without names is <see cref="AssembleDeBruijnSpades"/> with <see cref="SpadesAssemblyMode.Plasmid"/>.
    /// </summary>
    /// <param name="reads">Reads of all libraries.</param>
    /// <param name="kSizes">Strictly increasing odd k sizes; <c>null</c> = <see cref="SpadesPlasmidAutoKSizes"/> of the estimated read length.</param>
    /// <param name="libraries">Paired libraries over <paramref name="reads"/>; null or empty = single reads.</param>
    /// <param name="careful"><c>--careful</c>.</param>
    /// <param name="coverageCutoff"><c>--cov-cutoff</c>.</param>
    /// <param name="options">Simplification options; <c>null</c> = SPAdes defaults.</param>
    /// <param name="disableRepeatResolution"><c>--disable-rr</c>: the result is the edge list of the graph after chromosome removal.</param>
    /// <param name="mismatchCorrection">The mismatch corrector on contigs and scaffolds; <c>null</c> = as <paramref name="careful"/>.</param>
    /// <param name="contigLibraries"><c>--trusted-contigs</c>, <c>--untrusted-contigs</c>, <c>--pacbio</c> ... libraries (they join the graph or close gaps; plasmid mode has no extenders for them).</param>
    /// <exception cref="ArgumentNullException"><paramref name="reads"/> is null.</exception>
    public static SpadesPlasmidAssembly AssembleDeBruijnSpadesPlasmid(
        IReadOnlyList<string> reads, IReadOnlyList<int>? kSizes = null, IReadOnlyList<SpadesPairedLibrary>? libraries = null, bool careful = false,
        SpadesCoverageCutoff? coverageCutoff = null, SpadesSimplificationOptions? options = null, bool disableRepeatResolution = false, bool? mismatchCorrection = null,
        IReadOnlyList<SpadesContigLibrary>? contigLibraries = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        libraries ??= Array.Empty<SpadesPairedLibrary>();
        if (reads.Count == 0)
            return new SpadesPlasmidAssembly(Array.Empty<SpadesPlasmidContig>(), Array.Empty<SpadesPlasmidContig>(), null, kSizes ?? Array.Empty<int>());

        var k = kSizes ?? ResolveSpadesKSizes(null, reads, libraries, SpadesAssemblyMode.Plasmid);
        var result = AssembleDeBruijnSpadesPathExtend(reads, k, libraries, careful: careful, options: options, mode: SpadesAssemblyMode.Plasmid,
            coverageCutoff: coverageCutoff, disableRepeatResolution: disableRepeatResolution, contigLibraries: contigLibraries);

        bool correct = mismatchCorrection ?? careful;
        IReadOnlyList<SpadesPlasmidContig> Records(IReadOnlyList<SpadesPathExtendPath> paths)
        {
            IReadOnlyList<string> sequences = paths.Select(p => p.Sequence).ToList();
            if (correct && sequences.Count > 0) sequences = CorrectSpadesContigMismatches(sequences, reads, libraries);
            return paths.Select((p, i) => new SpadesPlasmidContig(
                SpadesPlasmidContigName(i + 1, sequences[i].Length, p.Coverage, p.ComponentId), sequences[i], p.Coverage, p.ComponentId)).ToList();
        }

        return new SpadesPlasmidAssembly(Records(result.Contigs), Records(result.Scaffolds), result.Distances.PairInfo.ChromosomeRemoval, k);
    }

    /// <summary><c>io::MakeContigId</c> (+ <c>AddComponentId</c>): <c>NODE_{number}_length_{length}_cov_{coverage:%f}</c>.</summary>
    internal static string SpadesPlasmidContigName(int number, int length, double coverage, int? componentId)
        => string.Create(CultureInfo.InvariantCulture, $"NODE_{number}_length_{length}_cov_{coverage:F6}")
           + (componentId is { } c ? "_component_" + c.ToString(CultureInfo.InvariantCulture) : "");

    /// <summary>
    /// <c>ConnectedComponentCounter::CalculateComponents</c>: the connected component of every edge (conjugates and edges sharing a vertex are connected), numbered by decreasing total edge length of the
    /// component; components of equal length in reverse order of discovery. Discovery follows <c>ConstEdgeBegin</c>: the outgoing edges (by id) of every vertex in vertex order
    /// (<paramref name="vertexPositions"/>, the reference vertex ids; without them ascending edge id).
    /// </summary>
    internal static IReadOnlyDictionary<int, int> SpadesConnectedComponents(IReadOnlyList<SpadesGraphEdge> edges, IReadOnlyDictionary<string, int>? vertexPositions = null)
    {
        var byId = edges.ToDictionary(e => e.Id);
        var atVertex = new Dictionary<string, List<int>>(StringComparer.Ordinal);
        (string Start, string End) Ends(SpadesGraphEdge e)
        {
            int k = e.Sequence.Length - e.Length;
            return (e.StartVertex ?? e.Sequence[..k], e.EndVertex ?? e.Sequence[^k..]);
        }

        foreach (var e in edges)
        {
            var (s, t) = Ends(e);
            foreach (string v in new[] { s, t })
            {
                if (!atVertex.TryGetValue(v, out var list)) atVertex[v] = list = new List<int>();
                list.Add(e.Id);
            }
        }

        var found = new Dictionary<int, int>();
        var sizes = new List<(long Length, int Component)>();
        foreach (var first in edges.OrderBy(e => vertexPositions?.GetValueOrDefault(Ends(e).Start, int.MaxValue) ?? 0).ThenBy(e => e.Id))
        {
            if (found.ContainsKey(first.Id)) continue;
            int component = sizes.Count;
            long length = 0;
            var next = new Stack<int>();
            next.Push(first.Id);
            while (next.Count > 0)
            {
                int id = next.Pop();
                if (!found.TryAdd(id, component)) continue;
                var e = byId[id];
                length += e.Length;
                next.Push(e.Conjugate);
                var (s, t) = Ends(e);
                foreach (int n in atVertex[s]) next.Push(n);
                foreach (int n in atVertex[t]) next.Push(n);
            }

            sizes.Add((length, component));
        }

        var rank = new int[sizes.Count];
        sizes.Sort((a, b) => a.Length != b.Length ? b.Length.CompareTo(a.Length) : b.Component.CompareTo(a.Component));
        for (int i = 0; i < sizes.Count; i++) rank[sizes[i].Component] = i;
        return found.ToDictionary(p => p.Key, p => rank[p.Value]);
    }

    private sealed partial class SpadesGraph
    {
        /// <summary><c>EdgeRemovingAlgorithm</c> with <c>DeadEndCondition ∧ LengthUpperBound</c> (a fresh instance per run, canonical edges in id order, new edges included).</summary>
        private sealed class PlasmidDeadEndRemover : PersistentAlgo
        {
            private readonly IReadOnlySet<string>? _forbidden;        // IsAllowedCondition (metaplasmid: the initial tip ends)

            public PlasmidDeadEndRemover(SpadesGraph g, IReadOnlySet<string>? forbidden = null) : base(g) => _forbidden = forbidden;

            protected override bool Interesting(int e) => true;

            protected override bool Process(int e)
            {
                SpadesVertex s = G.St(e), t = G.En(e);
                bool DeadEnd(SpadesVertex v) => InCount(v) * OutCount(v) == 0;
                if (!((DeadEnd(t) || DeadEnd(s)) && OutCount(t) + InCount(s) >= 1) || G.Length(e) > SpadesPlasmidLongEdgeLength) return false;
                if (_forbidden != null && (_forbidden.Contains(s.Name) || _forbidden.Contains(t.Name))) return false;
                G.DeleteEdge(e);
                return true;
            }
        }

        /// <summary>The component bookkeeping of <c>ChromosomeRemover</c> (<c>long_component_</c>, <c>long_vertex_component_</c>, <c>deadends_count_</c>).</summary>
        private sealed class PlasmidComponents
        {
            public readonly Dictionary<int, long> Edge = new();
            public readonly Dictionary<SpadesVertex, long> Vertex = new();
            public readonly Dictionary<int, int> DeadEnds = new();

            public void Clear() { Edge.Clear(); Vertex.Clear(); DeadEnds.Clear(); }

            /// <summary><c>CalculateComponentSize</c>: the total length (both strands) and the number of dead ends of the component of <paramref name="first"/>.</summary>
            public void Calculate(SpadesGraph g, int first)
            {
                var used = new HashSet<int>();
                var next = new Stack<int>();
                next.Push(first);
                long size = 0;
                int deadEnds = 0;
                while (next.Count > 0)
                {
                    int cur = next.Pop();
                    if (!used.Add(cur)) continue;
                    size += g.Length(cur);
                    SpadesVertex s = g.St(cur), t = g.En(cur);
                    if (InCount(s) == 0) deadEnds++;
                    if (OutCount(t) == 0) deadEnds++;
                    next.Push(g.Conj(cur));
                    foreach (int x in Outs(s)) next.Push(x);
                    foreach (int x in g.Ins(s)) next.Push(x);
                    foreach (int x in Outs(t)) next.Push(x);
                    foreach (int x in g.Ins(t)) next.Push(x);
                }

                foreach (int e in used)
                {
                    Edge[e] = size;
                    Vertex[g.St(e)] = size;
                    Vertex[g.En(e)] = size;
                    DeadEnds[e] = deadEnds;
                }
            }
        }

        private int VertexCount() => Vertices().Count();

        /// <summary><c>ChromosomeRemover::CompressAll</c>: <c>Graph::CompressVertex</c> (the edge pair at the vertex, not the longest path of <c>Compressor</c>) of every vertex, both strands, in id order;
        /// vertices without edges are already gone.</summary>
        private void PlasmidCompressAll()
        {
            foreach (SpadesVertex v in InIdOrder(Vertices()))
                Compress(v);
        }

        private void PlasmidSimplify()
        {
            for (int i = 0; i < 10; i++)
            {
                var clipper = new PlasmidDeadEndRemover(this);
                clipper.Run();
                clipper.Detach();
            }
        }

        /// <summary><c>CoverageUniformityAnalyzer</c> over the edges longer than 1000: (median coverage by length, share of length within 30% of it), or null without such an edge.</summary>
        private (double Median, double Fraction)? PlasmidLongEdgeCoverage()
        {
            var long_ = EdgeIds.Where(e => Length(e) > SpadesPlasmidLongEdgeLength).Select(e => (Coverage: Cov(e), Length: (long)Length(e))).ToList();
            long total = long_.Sum(x => x.Length);
            if (total == 0) return null;
            long_.Sort((a, b) => a.Coverage != b.Coverage ? a.Coverage.CompareTo(b.Coverage) : a.Length.CompareTo(b.Length));
            long current = 0;
            int i = 0;
            while (current < total / 2 && i < long_.Count) current += long_[i++].Length;
            double median = long_[i - 1].Coverage;
            long near = long_.Where(x => x.Coverage < median * (1 + SpadesPlasmidRelativeCoverage) && x.Coverage > median * (1 - SpadesPlasmidRelativeCoverage)).Sum(x => x.Length);
            return (median, (double)near / total);
        }

        /// <summary><c>RemoveLongGenomicEdges</c>: returns the median coverage used (0 = no long edge).</summary>
        private double RemoveLongGenomicEdges(PlasmidComponents components, double externalCoverage)
        {
            var coverage = PlasmidLongEdgeCoverage();
            if (coverage == null) return 0;
            double median = externalCoverage;
            if (externalCoverage < 1.0)
            {
                median = coverage.Value.Median;
                foreach (int e in EdgeIds.ToList())
                    if (!components.Edge.ContainsKey(e)) components.Calculate(this, e);
            }

            foreach (int e in EdgeIds.ToList())
            {
                if (!Exists(e) || Length(e) <= SpadesPlasmidLongEdgeLength) continue;
                double c = Cov(e);
                if (c >= median * (1 + SpadesPlasmidRelativeCoverage) || c <= median * (1 - SpadesPlasmidRelativeCoverage)) continue;
                if (components.Edge.TryGetValue(e, out long size) && 300000 > size && components.DeadEnds[e] == 0) continue;
                DeleteNow(e);
            }

            PlasmidCompressAll();
            return median;
        }

        /// <summary><c>ChromosomeRemover::RunIsolatedPipeline</c> + <c>FilterSmallComponents</c>.</summary>
        public SpadesChromosomeRemovalReport RemoveChromosome()
        {
            const int maxIterations = 30;
            ClearIdState();                                       // ChromosomeRemoval stage
            int edgesBefore = _edges.Count;
            var first = PlasmidLongEdgeCoverage();
            var components = new PlasmidComponents();
            double chromosome = RemoveLongGenomicEdges(components, 0);
            PlasmidSimplify();
            for (int i = 0; i < maxIterations; i++)
            {
                int size = VertexCount();
                RemoveLongGenomicEdges(components, chromosome);
                PlasmidSimplify();
                if (VertexCount() == size) break;
            }

            FilterSmallComponents(components, chromosome);
            return new SpadesChromosomeRemovalReport(chromosome, first?.Fraction ?? 0, edgesBefore, _edges.Count);
        }

        private void FilterSmallComponents(PlasmidComponents components, double chromosome, IReadOnlySet<string>? forbidden = null)
        {
            // the component sizes the vertices had before this subroutine
            var oldVertexWeights = new Dictionary<SpadesVertex, long>(components.Vertex);
            for (int i = 0; i < 30; i++)
            {
                int size = VertexCount();
                components.Clear();
                foreach (int e in EdgeIds.ToList())
                    if (e <= Conj(e) && !components.Edge.ContainsKey(e)) components.Calculate(this, e);

                // isolated edges that were in a much larger component
                foreach (int e in EdgeIds.ToList())
                {
                    if (!Exists(e)) continue;
                    long component = components.Edge.GetValueOrDefault(e);
                    if (component >= 2 * SpadesPlasmidSmallComponentSize) continue;
                    if (OutCount(En(e)) == 0 && InCount(St(e)) == 0 && oldVertexWeights.TryGetValue(St(e), out long old)
                        && old > component + SpadesPlasmidLongEdgeLength * 2)
                        DeleteNow(e);
                }

                // edges of chromosome coverage in small components that split off a large one
                foreach (int e in EdgeIds.ToList())
                {
                    if (!Exists(e) || components.Edge.GetValueOrDefault(e) >= 2 * SpadesPlasmidSmallComponentSize) continue;
                    if (oldVertexWeights.TryGetValue(St(e), out long old) && old > SpadesPlasmidSmallComponentSize * 4
                        && Cov(e) < chromosome * (1 + SpadesPlasmidSmallComponentRelativeCoverage)
                        && Cov(e) > chromosome * (1 - SpadesPlasmidSmallComponentRelativeCoverage))
                        DeleteNow(e);
                }

                // small components with dead ends and relatively short edges
                foreach (int e in EdgeIds.ToList())
                {
                    if (!Exists(e)) continue;
                    bool leave = components.DeadEnds.GetValueOrDefault(e) == 0 && Length(e) > SpadesPlasmidMinIsolatedLength;
                    if (components.Edge.GetValueOrDefault(e) < 2 * SpadesPlasmidMinComponentLength && !leave)
                        DeleteNow(e);
                }

                PlasmidCompressAll();
                if (forbidden == null) PlasmidSimplify();
                else PlasmidSimplify(forbidden);
                if (VertexCount() == size) break;
            }
        }
    }

    #endregion
}
