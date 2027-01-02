using System.Globalization;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region String graph cleanup (SGA assemble: edge cap, trim, small repeats, smoothing)

    /// <summary>The <c>-variants.fa</c> text of <c>SGSmoothingVisitor</c> (one visitor object over all smoothing rounds: <c>m_numRemovedTotal</c> numbers the removed bubbles).</summary>
    internal sealed class SgaVariantLog
    {
        private readonly System.Text.StringBuilder _fasta = new();

        /// <summary><c>m_numRemovedTotal</c>.</summary>
        public int Total;

        public string Text => _fasta.ToString();
        public int Length => _fasta.Length;

        /// <summary><c>writeFastaRecord(&amp;m_outFile, id, seq)</c> with the default 80-column line length.</summary>
        public void Write(string id, string seq)
        {
            _fasta.Append('>').Append(id).Append(' ').Append(seq.Length.ToString(CultureInfo.InvariantCulture)).Append('\n');
            for (int i = 0; i < seq.Length; i += 80)
                _fasta.Append(seq, i, Math.Min(80, seq.Length - i)).Append('\n');
        }
    }

    /// <summary>C++ <c>ostream &lt;&lt; double</c> with the default precision 6 (<c>%g</c>): shortest of fixed / scientific, trailing zeros removed, two-digit exponent; NaN prints as <c>-nan</c> (the x86-64 result of 0.0 / 0.0).</summary>
    internal static string CppDouble(double v)
    {
        if (double.IsNaN(v)) return "-nan";
        if (double.IsPositiveInfinity(v)) return "inf";
        if (double.IsNegativeInfinity(v)) return "-inf";
        if (v == 0) return BitConverter.DoubleToInt64Bits(v) < 0 ? "-0" : "0";
        string e5 = v.ToString("E5", CultureInfo.InvariantCulture); // d.dddddE+xxx, correctly rounded to 6 significant digits
        int ePos = e5.IndexOf('E');
        int exp = int.Parse(e5.AsSpan(ePos + 1), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture);
        if (exp < -4 || exp >= 6)
        {
            string mant = e5[..ePos];
            if (mant.Contains('.')) mant = mant.TrimEnd('0').TrimEnd('.');
            return mant + "e" + (exp < 0 ? "-" : "+") + Math.Abs(exp).ToString("00", CultureInfo.InvariantCulture);
        }

        string fixedText = v.ToString("F" + (5 - exp).ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        if (fixedText.Contains('.')) fixedText = fixedText.TrimEnd('0').TrimEnd('.');
        return fixedText;
    }

    /// <summary>Outcome of <see cref="CleanStringGraph"/>.</summary>
    /// <param name="RemovedReads">Per read: removed by tip trimming or bubble smoothing.</param>
    /// <param name="Edges">Edges that remain (both endpoints are kept reads; edge cap and small-repeat deletions applied).</param>
    /// <param name="SuperRepeatReads">Reads marked as super repeats by the edge cap (their edges are deleted, the reads stay).</param>
    /// <param name="TipReads">Reads removed with dead-end unitigs.</param>
    /// <param name="SmallRepeatEdges">Edges removed by small-repeat resolution (a twin pair counts once).</param>
    /// <param name="Bubbles">Bubbles collapsed (simple + complex).</param>
    /// <param name="ComplexBubbles">Bubbles with more than two branches.</param>
    /// <param name="BubbleReads">Reads removed with collapsed bubble branches.</param>
    /// <param name="DuplicateEdges">Edges deleted by <see cref="RemoveDuplicateStringGraphEdges"/> (SGA <c>SGDuplicateVisitor</c>; twins count too).</param>
    /// <param name="InputStats">SGA <c>SGGraphStatsVisitor</c> of the read-level graph the clean-up received (after edge cap and duplicate removal).</param>
    /// <param name="FinalStats">SGA <c>SGGraphStatsVisitor</c> of the final compacted graph (the "[Stats] Final graph" line of <c>sga assemble</c>).</param>
    public sealed record StringGraphCleanupResult(
        IReadOnlyList<bool> RemovedReads, IReadOnlyList<StringGraphEdge> Edges,
        int SuperRepeatReads, int TipReads, int SmallRepeatEdges, int Bubbles, int ComplexBubbles, int BubbleReads,
        int DuplicateEdges = 0, StringGraphStats? InputStats = null, StringGraphStats? FinalStats = null);

    private const int SmallRepeatMaxEdges = 10;   // SGA SGSmallRepeatResolveVisitor: MAX_EDGES
    private const int BubbleSearchMaxNodes = 500; // SGA SGSearch::findVariantWalks: findCollapsedWalks(..., 500, ...)

    /// <summary>
    /// The graph clean-up of SGA <c>assemble</c> on an already transitively reduced string graph, in SGA order: the edge cap
    /// (<c>--max-edges</c>, super repeats), then on the compacted graph (unbranched chains merged, <c>Bigraph::simplify</c>) tip trimming
    /// (<c>SGTrimVisitor</c>, <see cref="StringGraphOptions.MinTipLength"/> rounds of <see cref="StringGraphOptions.TipRounds"/>), small-repeat
    /// resolution (<c>SGSmallRepeatResolveVisitor</c>, until no change), a second compaction and finally variation smoothing
    /// (<c>SGSmoothingVisitor</c> with the breadth-first <c>SGSearch::findVariantWalks</c>, <see cref="StringGraphOptions.BubbleRounds"/> rounds).
    /// Vertices are visited in read order (SGA iterates a hash map, order undefined); a bubble's branches are ordered by creation in the
    /// search tree (SGA: by heap address, undefined).
    /// </summary>
    /// <param name="nodeSequences">Sequence of every oriented node (node 2r / 2r+1 = read r forward / reverse complement when double-stranded).</param>
    /// <param name="edges">Dovetail edges; with <paramref name="doubleStranded"/> edges are expected with their twin (To^1 → From^1); a missing twin is tolerated (the twin path is spelled from the forward edge).</param>
    /// <param name="coverage">Coverage of every read (SGA vertex coverage; ≥ 1).</param>
    /// <param name="doubleStranded">Two oriented nodes per read (bidirected graph).</param>
    /// <param name="options">Clean-up parameters (<see cref="StringGraphOptions"/>).</param>
    public static StringGraphCleanupResult CleanStringGraph(
        IReadOnlyList<string> nodeSequences, IReadOnlyList<StringGraphEdge> edges, IReadOnlyList<int> coverage,
        bool doubleStranded, StringGraphOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(nodeSequences);
        ArgumentNullException.ThrowIfNull(edges);
        ArgumentNullException.ThrowIfNull(coverage);
        var opt = options ?? new StringGraphOptions();
        int strands = doubleStranded ? 2 : 1;
        int total = nodeSequences.Count;
        if (total % strands != 0 || coverage.Count != total / strands)
            throw new ArgumentException("nodeSequences / coverage sizes do not match the strand count.");
        int reads = total / strands;
        foreach (var e in edges)
        {
            if (e.From < 0 || e.From >= total || e.To < 0 || e.To >= total)
                throw new ArgumentOutOfRangeException(nameof(edges), e, "Edge endpoint outside the node range.");
            // the overhang is the part of To that the edge appends, so it cannot be longer than To
            if (e.Overhang < 0 || e.Overlap < 0 || e.Overhang > (nodeSequences[e.To]?.Length ?? 0))
                throw new ArgumentOutOfRangeException(nameof(edges), e, "An edge needs overlap >= 0 and 0 <= overhang <= length of the target node.");
        }

        var oriented = nodeSequences.ToList();
        var removed = new bool[reads];
        var work = edges.ToList();

        // (a) Edge cap / super repeats (applied while "loading" the graph).
        int superReads = 0;
        work = ApplyEdgeCap(work, reads, strands, opt.MaxEdges, out superReads);

        // (a') SGDuplicateVisitor (SGUtil::loadASQG: after the super-repeat visitor, before the first stats line).
        int duplicateEdges = 0;
        if (opt.RemoveDuplicateEdges)
        {
            int before = work.Count;
            work = RemoveDuplicateStringGraphEdges(work, doubleStranded).ToList();
            duplicateEdges = before - work.Count;
        }

        var inputStats = GetStringGraphStats(total, work, doubleStranded);

        // (b) Tip trimming on the compacted graph, rounds without re-compaction.
        var graph = new CompactGraph(oriented, work, removed, strands, coverage);
        int tipReads = 0;
        if (opt.MinTipLength > 0)
        {
            for (int round = 0; round < opt.TipRounds; round++)
            {
                var doomed = new List<int>();
                for (int u = 0; u < graph.Units; u++)
                {
                    if (graph.Dead[u]) continue;
                    bool deadEnd = strands == 2
                        ? graph.Out[2 * u].Count == 0 || graph.Out[2 * u + 1].Count == 0
                        : graph.Out[u].Count == 0 || graph.InDegree(u) == 0;
                    if (deadEnd && graph.Seq[u * strands].Length < opt.MinTipLength) doomed.Add(u);
                }

                if (doomed.Count == 0) break;
                foreach (int u in doomed) tipReads += graph.Kill(u, removed);
                graph.Prune();
            }
        }

        // (c) Small-repeat resolution, repeated until nothing changes (SGA: while(visit(...))).
        var deleted = new HashSet<(int, int)>();
        int smallEdges = 0;
        if (opt.SmallRepeatResolveLength > 0)
        {
            bool changed = true;
            while (changed)
            {
                changed = false;
                for (int u = 0; u < graph.Units; u++)
                    if (!graph.Dead[u] && ResolveSmallRepeats(graph, u, opt.SmallRepeatResolveLength, deleted, ref smallEdges))
                        changed = true;
            }
        }

        work = work.Where(e => !removed[e.From / strands] && !removed[e.To / strands] && !deleted.Contains((e.From, e.To))).ToList();

        // (d) Compaction + variation smoothing rounds.
        int bubbles = 0, complex = 0, bubbleReads = 0;
        if (opt.BubbleRounds > 0)
        {
            graph = new CompactGraph(oriented, work, removed, strands, coverage);
            for (int round = 0; round < opt.BubbleRounds; round++)
            {
                var red = new bool[graph.Units];
                int simpleNow = 0, complexNow = 0;
                for (int u = 0; u < graph.Units; u++)
                    SmoothVertex(graph, u, opt, red, ref simpleNow, ref complexNow);
                for (int u = 0; u < graph.Units; u++)
                    if (red[u]) bubbleReads += graph.Kill(u, removed);
                graph.Prune();
                bubbles += simpleNow + complexNow;
                complex += complexNow;
                if (simpleNow + complexNow == 0) break;
            }

            work = work.Where(e => !removed[e.From / strands] && !removed[e.To / strands]).ToList();
        }

        var finalStats = CompactGraphStats(new CompactGraph(oriented, work, removed, strands, coverage));
        return new StringGraphCleanupResult(removed, work, superReads, tipReads, smallEdges, bubbles, complex, bubbleReads,
            duplicateEdges, inputStats, finalStats);
    }

    /// <summary>SGA <c>createEdgesFromOverlap</c> + <c>SGSuperRepeatVisitor</c>: edges are added in order unless an endpoint read already has more than maxEdges edges (both reads then become super repeats); finally all edges of super repeats are deleted.</summary>
    private static List<StringGraphEdge> ApplyEdgeCap(List<StringGraphEdge> edges, int reads, int strands, int maxEdges, out int superReads)
    {
        var count = new int[reads];
        var super = new bool[reads];
        var seen = new HashSet<(int, int)>();
        var dropped = new HashSet<(int, int)>();
        foreach (var e in edges)
        {
            if (!seen.Add((e.From, e.To))) continue;
            if (strands == 2) seen.Add((e.To ^ 1, e.From ^ 1));
            int a = e.From / strands, b = e.To / strands;
            if (count[a] > maxEdges || count[b] > maxEdges)
            {
                super[a] = super[b] = true;
                dropped.Add((e.From, e.To));
                if (strands == 2) dropped.Add((e.To ^ 1, e.From ^ 1));
                continue;
            }

            count[a]++;
            count[b]++;
        }

        superReads = super.Count(x => x);
        if (superReads == 0) return edges;
        return edges.Where(e => !dropped.Contains((e.From, e.To)) && !super[e.From / strands] && !super[e.To / strands]).ToList();
    }

    /// <summary>An edge between compacted vertices (SGA edge of a simplified graph).</summary>
    /// <param name="From">Oriented compacted node.</param>
    /// <param name="To">Oriented compacted node entered.</param>
    /// <param name="Overhang">SGA <c>getSeqLen</c>: |To| − overlap on To.</param>
    /// <param name="Overlap">Match length on the From side.</param>
    /// <param name="OverlapTo">Match length on the To side.</param>
    /// <param name="ReadFrom">Oriented read-level source of the underlying edge.</param>
    /// <param name="ReadTo">Oriented read-level target of the underlying edge.</param>
    private readonly record struct CEdge(int From, int To, int Overhang, int Overlap, int OverlapTo, int ReadFrom, int ReadTo);

    /// <summary>SGA <c>Bigraph::simplify</c> result: every unbranched chain of reads is one vertex (unit); node 2u / 2u+1 = unit forward / reverse.</summary>
    private sealed class CompactGraph
    {
        public int Strands { get; }
        public int Units { get; }
        public List<int[]> Paths { get; } = new();
        public string[] Seq { get; }
        public long[] Coverage { get; }
        public bool[] Dead { get; }
        public List<CEdge>[] Out { get; }

        public CompactGraph(List<string> oriented, List<StringGraphEdge> edges, bool[] removedReads, int strands, IReadOnlyList<int> readCoverage)
        {
            Strands = strands;
            int total = oriented.Count;
            var alive = edges.Where(e => !removedReads[e.From / strands] && !removedReads[e.To / strands]).ToList();
            var layout = BuildUnitigs(total, strands, alive, removedReads, oriented);
            Units = layout.Paths.Count;
            Dead = new bool[Units];
            Coverage = new long[Units];
            var nodePath = new List<int[]>();
            for (int u = 0; u < Units; u++)
            {
                var p = layout.Paths[u].ToArray();
                Paths.Add(p);
                Coverage[u] = p.Sum(n => (long)readCoverage[n / strands]);
                nodePath.Add(p);
                if (strands == 2) nodePath.Add(p.Reverse().Select(n => n ^ 1).ToArray());
            }

            var byPair = new Dictionary<(int, int), StringGraphEdge>();
            foreach (var e in alive) byPair.TryAdd((e.From, e.To), e);
            Seq = new string[nodePath.Count];
            for (int c = 0; c < nodePath.Count; c++)
            {
                var p = nodePath[c];
                var sb = new System.Text.StringBuilder(oriented[p[0]]);
                for (int i = 1; i < p.Length; i++)
                {
                    int oh = 0;
                    if (byPair.TryGetValue((p[i - 1], p[i]), out var pe)) oh = pe.Overhang;
                    else if (byPair.TryGetValue((p[i] ^ 1, p[i - 1] ^ 1), out var twin)) oh = oriented[p[i]].Length - twin.Overlap;
                    sb.Append(oriented[p[i]], oriented[p[i]].Length - oh, oh);
                }

                Seq[c] = sb.ToString();
            }

            var head = new Dictionary<int, int>();
            for (int c = 0; c < nodePath.Count; c++) head.TryAdd(nodePath[c][0], c);
            Out = new List<CEdge>[nodePath.Count];
            for (int c = 0; c < nodePath.Count; c++)
            {
                Out[c] = new List<CEdge>();
                int tail = nodePath[c][^1];
                foreach (var e in alive.Where(x => x.From == tail))
                {
                    if (!head.TryGetValue(e.To, out int to)) continue;
                    int overlapTo = oriented[e.To].Length - e.Overhang;
                    Out[c].Add(new CEdge(c, to, Seq[to].Length - overlapTo, e.Overlap, overlapTo, e.From, e.To));
                }

                Out[c].Sort((a, b) => a.Overhang != b.Overhang ? a.Overhang.CompareTo(b.Overhang) : a.To.CompareTo(b.To));
            }
        }

        /// <summary>A graph given directly as oriented unit nodes (node 2u / 2u+1 = unit forward / reverse complement) with their edges: the <c>ProcessSgaStringGraph</c> model after <c>Bigraph::simplify</c>.</summary>
        private CompactGraph(string[] seq, long[] coverage, List<CEdge>[] outs)
        {
            Strands = 2;
            Units = coverage.Length;
            Seq = seq;
            Coverage = coverage;
            Out = outs;
            Dead = new bool[Units];
        }

        public static CompactGraph FromUnits(string[] seq, long[] coverage, List<CEdge>[] outs) => new(seq, coverage, outs);

        public int InDegree(int unitNode)
        {
            int n = 0;
            foreach (var l in Out) foreach (var e in l) if (e.To == unitNode) n++;
            return n;
        }

        /// <summary>Marks a unit dead and its reads removed; returns the number of reads.</summary>
        public int Kill(int unit, bool[] removedReads)
        {
            Dead[unit] = true;
            int n = 0;
            foreach (int node in Paths[unit])
            {
                if (removedReads[node / Strands]) continue;
                removedReads[node / Strands] = true;
                n++;
            }

            return n;
        }

        /// <summary>Drops the edges of dead units (SGA <c>sweepVertices</c>).</summary>
        public void Prune()
        {
            for (int c = 0; c < Out.Length; c++)
            {
                if (Dead[c / Strands]) { Out[c].Clear(); continue; }
                Out[c].RemoveAll(e => Dead[e.To / Strands]);
            }
        }

        public void RemoveEdge(CEdge e) => Out[e.From].RemoveAll(x => x.To == e.To && x.ReadFrom == e.ReadFrom && x.ReadTo == e.ReadTo);

        public CEdge? Twin(CEdge e)
        {
            if (Strands != 2) return null;
            foreach (var x in Out[e.To ^ 1])
                if (x.To == (e.From ^ 1) && x.ReadFrom == (e.ReadTo ^ 1) && x.ReadTo == (e.ReadFrom ^ 1)) return x;
            return null;
        }

        /// <summary>Units adjacent to unit u in either direction (SGA <c>Vertex::getEdges()</c>).</summary>
        public IEnumerable<int> Neighbours(int u)
        {
            for (int d = 0; d < Strands; d++)
                foreach (var e in Out[u * Strands + d]) yield return e.To / Strands;
            if (Strands == 1)
                foreach (var l in Out) foreach (var e in l) if (e.To == u) yield return e.From;
        }
    }

    /// <summary>
    /// SGA <c>SGSmallRepeatResolveVisitor::visit</c> for one vertex (both directions): with 2–10 edges in a direction, the edge with the
    /// largest label (X→Y, the shortest overlap) is deleted — with its twin — when Y has a longer other edge on the same side, and both the
    /// X-side and Y-side overlap are more than <paramref name="minDiff"/> shorter than the longest one.
    /// </summary>
    private static bool ResolveSmallRepeats(CompactGraph g, int u, int minDiff, HashSet<(int, int)> deleted, ref int removedEdges)
    {
        bool changed = false;
        for (int d = 0; d < g.Strands; d++)
        {
            int x = u * g.Strands + d;
            var xe = g.Out[x].ToList();
            if (xe.Count < 2 || xe.Count > SmallRepeatMaxEdges) continue;

            var xy = xe[^1];
            int xyLen = xy.Overlap, xLongest = xe[0].Overlap;
            if (xyLen == xLongest) continue;

            // Edges of Y on the side of the twin edge Y→X: out-edges of the twin node (bidirected) or in-edges (directed).
            var back = new List<(CEdge Edge, int YSide)>();
            if (g.Strands == 2) foreach (var e in g.Out[xy.To ^ 1]) back.Add((e, e.Overlap));
            else foreach (var l in g.Out) foreach (var e in l) if (e.To == xy.To) back.Add((e, e.OverlapTo));
            if (back.Count > SmallRepeatMaxEdges) continue;

            int yxLen = xy.OverlapTo;
            int yLongest = 0;
            foreach (var (e, ySide) in back)
            {
                bool isYx = g.Strands == 2
                    ? e.To == (x ^ 1) && e.ReadFrom == (xy.ReadTo ^ 1) && e.ReadTo == (xy.ReadFrom ^ 1)
                    : e.Equals(xy);
                if (isYx) continue;
                if (ySide > yLongest) yLongest = ySide;
            }

            if (yLongest > yxLen && xLongest - xyLen > minDiff && yLongest - yxLen > minDiff)
            {
                var twin = g.Twin(xy);
                g.RemoveEdge(xy);
                deleted.Add((xy.ReadFrom, xy.ReadTo));
                if (twin is { } t)
                {
                    g.RemoveEdge(t);
                    deleted.Add((t.ReadFrom, t.ReadTo));
                }

                removedEdges++;
                changed = true;
            }
        }

        return changed;
    }

    /// <summary>Breadth-first search tree of SGA <c>GraphSearchTree</c> (goal-less, as used by <c>findCollapsedWalks</c>).</summary>
    private sealed class SearchTree
    {
        private readonly CompactGraph _g;
        private readonly List<(int Cn, int Parent, CEdge? Edge, long Dist)> _nodes = new();
        private List<int> _expand = new();
        private readonly List<int> _done = new();
        private readonly long _distanceLimit;
        private readonly int _nodeLimit;
        private int _total = 1;

        public bool Aborted { get; private set; }

        public SearchTree(CompactGraph g, int start, long distanceLimit, int nodeLimit)
        {
            _g = g;
            _distanceLimit = distanceLimit;
            _nodeLimit = nodeLimit;
            _nodes.Add((start, -1, null, 0));
            _expand.Add(0);
        }

        private int Unit(int node) => _nodes[node].Cn / _g.Strands;

        public bool StepOnce()
        {
            if (_expand.Count == 0) return false;
            if (_total > _nodeLimit)
            {
                _done.AddRange(_expand);
                _expand.Clear();
                Aborted = true;
                return false;
            }

            var incoming = new List<int>();
            foreach (int node in _expand)
            {
                if (_nodes[node].Dist > _distanceLimit) { _done.Add(node); continue; }
                int created = 0;
                foreach (var e in _g.Out[_nodes[node].Cn])
                {
                    _nodes.Add((e.To, node, e, _nodes[node].Dist + e.Overhang));
                    incoming.Add(_nodes.Count - 1);
                    created++;
                }

                _total += created;
                if (created == 0) _done.Add(node);
            }

            _expand = incoming;
            return true;
        }

        private int FindInBranch(int leaf, int unit)
        {
            for (int n = leaf; n > 0; n = _nodes[n].Parent)
                if (Unit(n) == unit) return n;
            return -1;
        }

        /// <summary>SGA <c>hasSearchConverged</c>: a vertex (≠ the root) of the expand queue that lies on every branch.</summary>
        public bool HasConverged(out int unit)
        {
            var leaves = _expand.Concat(_done).ToList();
            foreach (int node in _expand)
            {
                int cand = Unit(node);
                if (cand == Unit(0)) continue;
                if (leaves.All(l => FindInBranch(l, cand) != -1)) { unit = cand; return true; }
            }

            unit = -1;
            return false;
        }

        /// <summary>SGA <c>buildWalksContainingVertex</c>: for each branch the occurrence nearest to the leaf; distinct nodes in creation order.</summary>
        public List<List<CEdge>> WalksContaining(int unit)
        {
            var found = new SortedSet<int>();
            foreach (int leaf in _expand.Concat(_done)) found.Add(FindInBranch(leaf, unit));
            var walks = new List<List<CEdge>>();
            foreach (int n in found)
            {
                var w = new List<CEdge>();
                for (int c = n; c > 0; c = _nodes[c].Parent) w.Add(_nodes[c].Edge!.Value);
                w.Reverse();
                walks.Add(w);
            }

            return walks;
        }
    }

    /// <summary>SGA <c>SGSearch::findVariantWalks</c>: collapsed walks from node x that can be removed cleanly; empty if none.</summary>
    private static List<List<CEdge>> FindVariantWalks(CompactGraph g, int x, StringGraphOptions opt)
    {
        var none = new List<List<CEdge>>();
        var tree = new SearchTree(g, x, opt.MaxBubbleDistance, BubbleSearchMaxNodes);
        List<List<CEdge>>? walks = null;
        bool done = false;
        while (!done)
        {
            done = !tree.StepOnce();
            if (tree.Aborted) break;
            if (tree.HasConverged(out int unit)) { walks = tree.WalksContaining(unit); break; }
        }

        if (walks is null || walks.Count <= 1 || walks.Count > opt.MaxBubbleWalks) return none;

        int lastNode = walks[0][^1].To;
        var set = new HashSet<int> { x / g.Strands };
        foreach (var w in walks)
        {
            if (w[^1].To != lastNode) return none; // different orientation of the end vertex
            foreach (var e in w) set.Add(e.To / g.Strands);
        }

        int lastUnit = lastNode / g.Strands;
        bool clean = g.Out[x].All(e => set.Contains(e.To / g.Strands));
        var backNeighbours = g.Strands == 2
            ? g.Out[lastNode ^ 1].Select(e => e.To / g.Strands)
            : g.Out.SelectMany(l => l).Where(e => e.To == lastNode).Select(e => e.From);
        clean = clean && backNeighbours.All(set.Contains);
        foreach (int v in set)
        {
            if (v == x / g.Strands || v == lastUnit) continue;
            clean = clean && g.Neighbours(v).All(set.Contains);
        }

        return clean ? walks : none;
    }

    /// <summary>SGA <c>SGSmoothingVisitor::visit</c> for one vertex (both directions).</summary>
    private static void SmoothVertex(CompactGraph g, int u, StringGraphOptions opt, bool[] red, ref int simple, ref int complex, SgaVariantLog? log = null)
    {
        if (g.Dead[u] || red[u]) return;
        for (int d = 0; d < g.Strands; d++)
        {
            int x = u * g.Strands + d;
            var edges = g.Out[x];
            if (edges.Count <= 1) continue;
            if (edges.Any(e => red[e.To / g.Strands])) return;

            var walks = FindVariantWalks(g, x, opt);
            if (walks.Count == 0) continue;

            bool degenerate = false;
            int selected = -1;
            long selectedCoverage = 0;
            int minOverlapX = int.MaxValue, minOverlapY = int.MaxValue;
            for (int i = 0; i < walks.Count; i++)
            {
                if (walks[i].Count <= 1) degenerate = true;
                long cov = 0;
                for (int j = 0; j < walks[i].Count - 1; j++) cov += g.Coverage[walks[i][j].To / g.Strands];
                if (cov > selectedCoverage || selectedCoverage == 0) { selected = i; selectedCoverage = cov; }
                minOverlapX = Math.Min(minOverlapX, walks[i][0].Overlap);
                minOverlapY = Math.Min(minOverlapY, walks[i][^1].OverlapTo);
            }

            // SGA builds the walk strings in the orientation of the start vertex: an antisense walk (a reverse-strand start node here) is spelled right to left, i.e. the reverse complement of the string
            // spelled from the oriented node (SGWalk::getString reverseAll; the interior offsets mirror exactly). The alignment tie-breaks and the logged variant sequences depend on that orientation.
            bool flip = d == 1 && g.Strands == 2;
            var fullStrings = new List<string>();
            var interior = new List<string>();
            foreach (var w in walks)
            {
                var sb = new System.Text.StringBuilder(g.Seq[x]);
                foreach (var e in w) sb.Append(g.Seq[e.To], g.Seq[e.To].Length - e.Overhang, e.Overhang);
                string full = sb.ToString();
                int posStart = g.Seq[x].Length - minOverlapX;
                int posEnd = full.Length - (g.Seq[w[^1].To].Length - minOverlapY);
                string inside = posEnd > posStart ? full.Substring(posStart, posEnd - posStart) : string.Empty;
                fullStrings.Add(flip ? ReverseComplement(full) : full);
                interior.Add(flip ? ReverseComplement(inside) : inside);
            }

            bool fail = degenerate;
            var stats = new BubbleBranchStats[walks.Count];
            for (int i = 0; i < walks.Count; i++)
            {
                if (i == selected) continue;
                stats[i] = CompareBubbleInteriors(interior[selected], interior[i]);
                var st = stats[i];
                if (st.Columns > 0
                    && !((double)st.Differences / st.Columns <= opt.MaxBubbleDivergence
                        && (double)st.GapLength / st.Columns <= opt.MaxBubbleGapDivergence
                        && (opt.CumulativeIndelLength ? st.MaxGapLength : st.MaxGapRun) <= opt.MaxBubbleIndelLength))
                    fail = true;
            }

            if (fail) continue;

            if (log is not null)
            {
                // SGSmoothingVisitor writes the kept walk as variant-N/0 and every other walk as variant-N/i with its alignment figures (writeFastaRecord: '>' id ' ' length, 80 columns).
                int variantIdx = 0;
                log.Write("variant-" + log.Total.ToString(CultureInfo.InvariantCulture) + "/" + (variantIdx++).ToString(CultureInfo.InvariantCulture), fullStrings[selected]);
                for (int i = 0; i < walks.Count; i++)
                {
                    if (i == selected) continue;
                    var st = stats[i];
                    log.Write("variant-" + log.Total.ToString(CultureInfo.InvariantCulture) + "/" + (variantIdx++).ToString(CultureInfo.InvariantCulture)
                        + " IGD:" + CppDouble((double)st.GapLength / st.Columns) + " ITD:" + CppDouble((double)st.Differences / st.Columns)
                        + " MID: " + st.MaxGapLength.ToString(CultureInfo.InvariantCulture) + " InternalCigar:" + st.Cigar, fullStrings[i]);
                }
            }

            var onSelected = new HashSet<int>(walks[selected].Select(e => e.To / g.Strands));
            for (int i = 0; i < walks.Count; i++)
            {
                if (i == selected) continue;
                for (int j = 0; j < walks[i].Count - 1; j++)
                {
                    int unit = walks[i][j].To / g.Strands;
                    if (!onSelected.Contains(unit)) red[unit] = true;
                }
            }

            if (walks.Count == 2) simple++; else complex++;
            if (log is not null) log.Total++;
        }
    }

    #endregion
}
