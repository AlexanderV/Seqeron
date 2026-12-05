namespace Seqeron.Genomics.Alignment;

// SGA string-graph visitors outside the earlier clean-up (SGVisitors.cpp, read as text 2026-12-05): SGGraphStatsVisitor,
// SGDuplicateVisitor (+ Vertex::markDuplicateEdges), SGContainRemoveVisitor. Not in this file because SGA has no such class:
// SGPopBubbleVisitor and SGErrorCorrectVisitor do not exist in jts/sga master (the bubble visitor is SGSmoothingVisitor, done in
// CleanStringGraph; read correction is the separate `sga correct`, outside the `assemble` pipeline of assemble.cpp).
public static partial class SequenceAssembler
{
    #region String graph visitors: statistics, duplicate edges, contained vertices

    /// <summary>
    /// SGA <c>SGGraphStatsVisitor</c>: summary statistics of a string graph. A vertex is a read (both orientations); its <i>sense</i> edges are
    /// the out-edges of its forward node and its <i>antisense</i> edges those of its reverse-complement node (single-stranded graphs: out-edges
    /// and in-edges). The printf line of SGA is <see cref="ToString"/>.
    /// </summary>
    /// <param name="Vertices">Vertices (<c>num_vertex</c>).</param>
    /// <param name="Edges">Sum over the vertices of sense + antisense edges (<c>num_edges</c>; a twin pair counts twice, as in SGA).</param>
    /// <param name="Islands">Vertices with no edge (<c>num_island</c>).</param>
    /// <param name="Tips">Vertices with edges on one side only (<c>num_terminal</c>, printed "Tips").</param>
    /// <param name="Monobranch">Vertices with more than one edge on one side only.</param>
    /// <param name="Dibranch">Vertices with more than one edge on both sides.</param>
    /// <param name="Simple">Vertices with exactly one edge on at least one side.</param>
    /// <param name="SumEdgeLength">Sum of the edge lengths (overhangs, <c>getSeqLen</c>) over all vertex edge lists (<c>sum_edgeLen</c>).</param>
    public readonly record struct StringGraphStats(
        int Vertices, int Edges, int Islands, int Tips, int Monobranch, int Dibranch, int Simple, long SumEdgeLength)
    {
        /// <summary>SGA's report line: <c>Vertices: n Edges: n Islands: n Tips: n Monobranch: n Dibranch: n Simple: n</c>.</summary>
        public override string ToString()
            => $"Vertices: {Vertices} Edges: {Edges} Islands: {Islands} Tips: {Tips} Monobranch: {Monobranch} Dibranch: {Dibranch} Simple: {Simple}";
    }

    private static StringGraphStats ComputeStringGraphStats(int vertices, IReadOnlyList<(int Sense, int Antisense)> degrees, long sumEdgeLength)
    {
        int islands = 0, terminal = 0, monobranch = 0, dibranch = 0, simple = 0, edges = 0;
        for (int v = 0; v < vertices; v++)
        {
            var (s, a) = degrees[v];
            if (s == 0 && a == 0) islands++;
            else if (s == 0 || a == 0) terminal++;
            if (s > 1 && a > 1) dibranch++;
            else if (s > 1 || a > 1) monobranch++;
            if (s == 1 || a == 1) simple++;
            edges += s + a;
        }

        return new StringGraphStats(vertices, edges, islands, terminal, monobranch, dibranch, simple, sumEdgeLength);
    }

    /// <summary>SGA <c>SGGraphStatsVisitor</c> on an explicit edge list over <paramref name="nodeCount"/> oriented nodes.</summary>
    /// <exception cref="ArgumentOutOfRangeException">An endpoint outside [0, nodeCount), or an odd node count when double-stranded.</exception>
    public static StringGraphStats GetStringGraphStats(int nodeCount, IReadOnlyList<StringGraphEdge> edges, bool doubleStranded = true)
    {
        ArgumentNullException.ThrowIfNull(edges);
        ArgumentOutOfRangeException.ThrowIfNegative(nodeCount);
        int strands = doubleStranded ? 2 : 1;
        if (nodeCount % strands != 0)
            throw new ArgumentOutOfRangeException(nameof(nodeCount), nodeCount, "A double-stranded graph has two nodes per read.");
        int vertices = nodeCount / strands;
        var sense = new int[vertices];
        var anti = new int[vertices];
        long sum = 0;
        foreach (var e in edges)
        {
            if (e.From < 0 || e.From >= nodeCount || e.To < 0 || e.To >= nodeCount)
                throw new ArgumentOutOfRangeException(nameof(edges), e, "Edge endpoint outside [0, nodeCount).");
            if (doubleStranded)
            {
                if ((e.From & 1) == 0) sense[e.From / 2]++;
                else anti[e.From / 2]++;
            }
            else
            {
                sense[e.From]++;
                anti[e.To]++;
            }

            sum += e.Overhang;
        }

        var degrees = new (int, int)[vertices];
        for (int v = 0; v < vertices; v++) degrees[v] = (sense[v], anti[v]);
        return ComputeStringGraphStats(vertices, degrees, sum);
    }

    /// <summary>SGA statistics of the compacted graph (units = vertices) the clean-up works on.</summary>
    private static StringGraphStats CompactGraphStats(CompactGraph g)
    {
        var degrees = new List<(int, int)>();
        long sum = 0;
        var inDegree = new int[g.Units];
        if (g.Strands == 1)
        {
            foreach (var list in g.Out)
                foreach (var e in list) inDegree[e.To]++;
        }

        for (int u = 0; u < g.Units; u++)
        {
            if (g.Dead[u]) continue;
            if (g.Strands == 2)
            {
                degrees.Add((g.Out[2 * u].Count, g.Out[2 * u + 1].Count));
                sum += g.Out[2 * u].Sum(e => (long)e.Overhang) + g.Out[2 * u + 1].Sum(e => (long)e.Overhang);
            }
            else
            {
                degrees.Add((g.Out[u].Count, inDegree[u]));
                sum += g.Out[u].Sum(e => (long)e.Overhang);
            }
        }

        return ComputeStringGraphStats(degrees.Count, degrees, sum);
    }

    /// <summary>
    /// SGA <c>SGDuplicateVisitor</c> / <c>Vertex::markDuplicateEdges</c>: when a vertex has several edges in one direction to the <i>same
    /// neighbour vertex</i> (whatever the neighbour's orientation), only the shortest (by edge length, ties by input order) is kept; every other
    /// one is deleted together with its twin. Vertices are processed independently on the original edge lists and the marks are united, as in
    /// SGA (so a kept edge can still lose its twin when the neighbour sorts its own pair the other way round). SGA runs this when it loads the
    /// ASQG file (<c>SGUtil::loadASQG</c>, after the super-repeat visitor).
    /// </summary>
    /// <param name="edges">Dovetail edges (node id = read · 2 + orientation when double-stranded, so the twin of u → v is v ^ 1 → u ^ 1).</param>
    /// <param name="doubleStranded">Two nodes per read.</param>
    /// <returns>The edges that remain, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="edges"/> is null.</exception>
    public static IReadOnlyList<StringGraphEdge> RemoveDuplicateStringGraphEdges(IReadOnlyList<StringGraphEdge> edges, bool doubleStranded = true)
    {
        ArgumentNullException.ThrowIfNull(edges);
        int strands = doubleStranded ? 2 : 1;
        var byFrom = new Dictionary<int, List<int>>();
        for (int i = 0; i < edges.Count; i++)
        {
            if (edges[i].From < 0 || edges[i].To < 0)
                throw new ArgumentOutOfRangeException(nameof(edges), edges[i], "Negative edge endpoint.");
            if (!byFrom.TryGetValue(edges[i].From, out var l)) byFrom[edges[i].From] = l = new List<int>();
            l.Add(i);
        }

        var twinOf = new Dictionary<(int, int), List<int>>();
        for (int i = 0; i < edges.Count; i++)
        {
            var key = (edges[i].From, edges[i].To);
            if (!twinOf.TryGetValue(key, out var l)) twinOf[key] = l = new List<int>();
            l.Add(i);
        }

        var doomed = new bool[edges.Count];
        foreach (var list in byFrom.Values)
        {
            // sortAdjListByLen, then per direction: the first edge to a vertex is kept (stable by input order)
            var sorted = list.OrderBy(i => edges[i].Overhang).ToList();
            var seen = new HashSet<int>();
            foreach (int i in sorted)
            {
                if (seen.Add(edges[i].To / strands)) continue;
                doomed[i] = true;
                if (doubleStranded && twinOf.TryGetValue((edges[i].To ^ 1, edges[i].From ^ 1), out var twins))
                    foreach (int t in twins) doomed[t] = true;
            }

        }

        return edges.Where((_, i) => !doomed[i]).ToList();
    }

    /// <summary>
    /// SGA <c>SGContainRemoveVisitor</c> for a complete (not transitively reduced) overlap graph or exact mode — the branch of
    /// <c>SGContainRemoveVisitor::visit</c> that does not call <c>remodelVertexForExcision</c>: every contained vertex is deleted with all its
    /// edges. (SGA remodels the neighbours only for a transitively reduced graph with <c>-e</c> &gt; 0; the string-graph pipeline of this library
    /// removes contained reads <i>before</i> the overlap graph is built, so that case never arises.)
    /// </summary>
    /// <param name="edges">Dovetail edges.</param>
    /// <param name="containedReads">Per read: contained (removed).</param>
    /// <param name="doubleStranded">Two nodes per read.</param>
    /// <returns>The edges between non-contained reads, in input order.</returns>
    public static IReadOnlyList<StringGraphEdge> RemoveContainedStringGraphVertices(
        IReadOnlyList<StringGraphEdge> edges, IReadOnlyList<bool> containedReads, bool doubleStranded = true)
    {
        ArgumentNullException.ThrowIfNull(edges);
        ArgumentNullException.ThrowIfNull(containedReads);
        int strands = doubleStranded ? 2 : 1;
        foreach (var e in edges)
        {
            if (e.From < 0 || e.To < 0 || e.From / strands >= containedReads.Count || e.To / strands >= containedReads.Count)
                throw new ArgumentOutOfRangeException(nameof(edges), e, "Edge endpoint outside the read range.");
        }

        return edges.Where(e => !containedReads[e.From / strands] && !containedReads[e.To / strands]).ToList();
    }

    #endregion
}
