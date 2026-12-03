namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region String graph assembly (Myers 2005; SGA)

    /// <summary>
    /// A dovetail edge of the string graph over oriented reads (node id = read * 2 + orientation when double-stranded,
    /// so the twin of node u is u ^ 1). The edge <c>From → To</c> means a suffix of <c>From</c> equals (or aligns to) a prefix
    /// of <c>To</c>; walking it appends <paramref name="Overhang"/> bases (<c>|To| − overlap in To</c>) to the string spelled so far.
    /// </summary>
    /// <param name="From">Oriented node whose suffix overlaps.</param>
    /// <param name="To">Oriented node whose prefix overlaps.</param>
    /// <param name="Overhang">Bases of <c>To</c> not covered by the overlap (Myers' edge length, SGA <c>getSeqLen</c>).</param>
    /// <param name="Overlap">Bases of <c>From</c> in the overlap (SGA <c>getMatchLength</c>).</param>
    public readonly record struct StringGraphEdge(int From, int To, int Overhang, int Overlap);

    /// <summary>Tuning of the string-graph pipeline (defaults: Myers 2005 / SGA <c>assemble</c>; see <see cref="AssembleStringGraph"/>).</summary>
    public sealed record StringGraphOptions
    {
        /// <summary>Fuzz of the transitive reduction (Myers 2005; SGA <c>SGTransitiveReductionVisitor</c> <c>FUZZ = 10</c>); ≥ 0.</summary>
        public int Fuzz { get; init; } = 10;

        /// <summary>
        /// Terminal-branch removal (SGA <c>assemble -l</c>): a unitig with no edge at one end shorter than this many bases
        /// is removed. 0 (default) disables tip removal (SGA's default 300 would also remove short genome ends).
        /// </summary>
        public int MinTipLength { get; init; }

        /// <summary>Maximum tip-removal rounds (SGA <c>-x</c>, default 10).</summary>
        public int TipRounds { get; init; } = 10;

        /// <summary>Bubble-removal rounds (SGA <c>-b</c>, default 3); 0 disables bubble removal.</summary>
        public int BubbleRounds { get; init; } = 3;

        /// <summary>Remove a bubble only if every branch differs from the kept one by at most this fraction of columns (SGA <c>-d</c>, 0.05).</summary>
        public double MaxBubbleDivergence { get; init; } = 0.05;

        /// <summary>... and by at most this fraction of gap columns (SGA <c>-g</c>, 0.01).</summary>
        public double MaxBubbleGapDivergence { get; init; } = 0.01;

        /// <summary>... and with no indel run longer than this (SGA <c>--max-indel</c>, 20).</summary>
        public int MaxBubbleIndelLength { get; init; } = 20;
    }

    /// <summary>Sizes of the stages of a string-graph assembly.</summary>
    /// <param name="Reads">Input reads.</param>
    /// <param name="ContainedReads">Reads removed as contained in another read.</param>
    /// <param name="OverlapEdges">Dovetail edges of the oriented overlap graph (a twin pair counts twice).</param>
    /// <param name="EdgesAfterReduction">Edges left after the transitive reduction.</param>
    /// <param name="TipReads">Reads removed with short dead-end unitigs.</param>
    /// <param name="Bubbles">Bubbles collapsed.</param>
    /// <param name="BubbleReads">Reads removed with the collapsed bubble branches.</param>
    /// <param name="Unitigs">Unbranched paths laid out (a unitig and its reverse complement count once).</param>
    public readonly record struct StringGraphSummary(
        int Reads, int ContainedReads, int OverlapEdges, int EdgesAfterReduction,
        int TipReads, int Bubbles, int BubbleReads, int Unitigs);

    private const int BubbleMaxWalks = 10;       // SGA smoothing: MAX_WALKS
    private const int BubbleMaxDistance = 5000;  // SGA smoothing: MAX_DISTANCE

    /// <summary>
    /// Myers' (2005) transitive edge reduction (Algorithm 1, as implemented by SGA <c>SGTransitiveReductionVisitor</c>) of a
    /// string graph: for every node <c>v</c> with out-edges sorted by length (ties by target), an edge <c>v → x</c> is removed when
    /// a path <c>v → w → x</c> exists with <c>len(v,w) + len(w,x) ≤ longest(v) + fuzz</c> (stage 1), or when <c>w → x</c> is the shortest
    /// edge of <c>w</c> or shorter than <paramref name="fuzz"/> (stage 2). Decisions use the original graph; with
    /// <paramref name="doubleStranded"/> the twin edge (To ^ 1 → From ^ 1) is removed with it.
    /// </summary>
    /// <returns>The edges that remain, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="edges"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="nodeCount"/> or <paramref name="fuzz"/> negative, or an edge endpoint outside [0, nodeCount).</exception>
    public static IReadOnlyList<StringGraphEdge> TransitiveReduceStringGraph(
        IReadOnlyList<StringGraphEdge> edges, int nodeCount, int fuzz = 10, bool doubleStranded = false)
    {
        ArgumentNullException.ThrowIfNull(edges);
        ArgumentOutOfRangeException.ThrowIfNegative(nodeCount);
        ArgumentOutOfRangeException.ThrowIfNegative(fuzz);
        foreach (var e in edges)
        {
            if (e.From < 0 || e.From >= nodeCount || e.To < 0 || e.To >= nodeCount)
                throw new ArgumentOutOfRangeException(nameof(edges), e, "Edge endpoint outside [0, nodeCount).");
        }

        var removed = TransitiveEdgeSet(nodeCount, edges, fuzz, doubleStranded);
        return edges.Where(e => !removed.Contains((e.From, e.To))).ToList();
    }

    private static List<StringGraphEdge>[] OutEdges(int nodeCount, IEnumerable<StringGraphEdge> edges)
    {
        var outs = new List<StringGraphEdge>[nodeCount];
        for (int i = 0; i < nodeCount; i++) outs[i] = new List<StringGraphEdge>();
        foreach (var e in edges) outs[e.From].Add(e);
        foreach (var list in outs)
            list.Sort((a, b) => a.Overhang != b.Overhang ? a.Overhang.CompareTo(b.Overhang) : a.To.CompareTo(b.To));
        return outs;
    }

    private static HashSet<(int, int)> TransitiveEdgeSet(
        int nodeCount, IEnumerable<StringGraphEdge> edges, int fuzz, bool twins)
    {
        var outs = OutEdges(nodeCount, edges);
        var existing = new HashSet<(int, int)>(outs.SelectMany(l => l).Select(e => (e.From, e.To)));
        var removed = new HashSet<(int, int)>();
        const byte Inplay = 1, Eliminated = 2;
        var mark = new byte[nodeCount];

        for (int v = 0; v < nodeCount; v++)
        {
            var vEdges = outs[v];
            if (vEdges.Count == 0) continue;

            foreach (var e in vEdges) mark[e.To] = Inplay;
            int longest = vEdges[^1].Overhang + fuzz;

            // Stage 1: v -> w -> x with len(v,w) + len(w,x) <= longest, x an out-neighbour of v.
            foreach (var vw in vEdges)
            {
                if (mark[vw.To] != Inplay) continue;
                foreach (var wx in outs[vw.To])
                {
                    if (vw.Overhang + wx.Overhang > longest) break;
                    if (mark[wx.To] == Inplay) mark[wx.To] = Eliminated;
                }
            }

            // Stage 2: the shortest edge of w, and every edge of w shorter than the fuzz.
            foreach (var vw in vEdges)
            {
                var wEdges = outs[vw.To];
                for (int j = 0; j < wEdges.Count; j++)
                {
                    if (j != 0 && wEdges[j].Overhang >= fuzz) break;
                    if (mark[wEdges[j].To] == Inplay) mark[wEdges[j].To] = Eliminated;
                }
            }

            foreach (var e in vEdges)
            {
                if (mark[e.To] == Eliminated)
                {
                    removed.Add((e.From, e.To));
                    if (twins && existing.Contains((e.To ^ 1, e.From ^ 1))) removed.Add((e.To ^ 1, e.From ^ 1));
                }

                mark[e.To] = 0;
            }
        }

        return removed;
    }

    /// <summary>
    /// <see cref="AssembleStringGraph(IEnumerable{string}, AssemblyParameters?, bool, bool, OverlapAlignment.Scoring?, StringGraphOptions?)"/>
    /// returning the contigs together with the stage sizes.
    /// </summary>
    public static (AssemblyResult Result, StringGraphSummary Summary) AssembleStringGraphWithSummary(
        IEnumerable<string> reads,
        AssemblyParameters? parameters = null,
        bool includeReverseComplement = true,
        bool allowIndels = false,
        OverlapAlignment.Scoring? scoring = null,
        StringGraphOptions? options = null)
    {
        var param = parameters ?? DefaultParameters;
        ValidateOverlapThresholds(param.MinOverlap, param.MinIdentity);
        var opt = options ?? new StringGraphOptions();
        ArgumentOutOfRangeException.ThrowIfNegative(opt.Fuzz);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MinTipLength);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.TipRounds);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.BubbleRounds);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MaxBubbleIndelLength);
        if (double.IsNaN(opt.MaxBubbleDivergence) || opt.MaxBubbleDivergence < 0 ||
            double.IsNaN(opt.MaxBubbleGapDivergence) || opt.MaxBubbleGapDivergence < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "Bubble divergence limits must be non-negative.");

        var list = reads?.ToList() ?? new List<string>();
        if (list.Count == 0)
            return (new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0), default);
        RequireNoNullReads(list, nameof(reads));

        int n = list.Count;
        int strands = includeReverseComplement ? 2 : 1;
        string[]? reverse = includeReverseComplement ? list.Select(ReverseComplement).ToArray() : null;

        // (1) Containment removal (Myers 2005: contained reads are not vertices of the string graph).
        var (containedIn, nodeIndex, nodeOf) = RemoveContainedReads(list, reverse, param);
        int m = nodeIndex.Count;
        var oriented = new List<string>(m * strands);
        foreach (int r in nodeIndex)
        {
            oriented.Add(list[r]);
            if (includeReverseComplement) oriented.Add(reverse![r]);
        }

        // (2) Overlap graph: dovetail edges with overhang lengths.
        var (found, alignments) = FindOrientedOverlaps(oriented, strands, param, allowIndels, scoring);
        var edges = new List<StringGraphEdge>();
        foreach (var o in found)
        {
            int to = o.ReadIndex2;
            int overlapTo = alignments is null ? o.OverlapLength : alignments[(o.ReadIndex1, to)].Length2;
            int overhang = oriented[to].Length - overlapTo;
            if (overhang < 1) continue; // the target would lie inside the source: a containment
            edges.Add(new StringGraphEdge(o.ReadIndex1, to, overhang, oriented[o.ReadIndex1].Length - o.Position1));
        }

        int total = m * strands;
        int overlapEdges = edges.Count;

        // (3) Myers transitive reduction.
        var transitive = TransitiveEdgeSet(total, edges, opt.Fuzz, includeReverseComplement);
        edges = edges.Where(e => !transitive.Contains((e.From, e.To))).ToList();
        int reducedEdges = edges.Count;

        // Coverage of a node = the read itself plus the contained reads placed on it (SGA vertex coverage).
        var placedByRoot = PlaceContainedReads(list, containedIn, nodeOf);
        var coverage = new int[m];
        for (int i = 0; i < m; i++)
            coverage[i] = 1 + (placedByRoot.TryGetValue(nodeIndex[i], out var placed) ? placed.Count : 0);

        var removed = new bool[m];

        // (4a) Tip removal: dead-end unitigs shorter than MinTipLength, in rounds.
        int tipReads = 0;
        if (opt.MinTipLength > 0)
        {
            for (int round = 0; round < opt.TipRounds; round++)
            {
                var graph = BuildUnitigs(total, strands, edges, removed, oriented);
                int before = tipReads;
                foreach (var u in graph.Paths)
                {
                    bool deadEnd = graph.InDegree[u[0]] == 0 || graph.Out[u[^1]].Count == 0;
                    if (!deadEnd || UnitigLength(u, oriented, graph.OverhangTo) >= opt.MinTipLength) continue;
                    foreach (int x in u)
                    {
                        if (removed[x / strands]) continue;
                        removed[x / strands] = true;
                        tipReads++;
                    }
                }

                if (tipReads == before) break;
                edges = edges.Where(e => !removed[e.From / strands] && !removed[e.To / strands]).ToList();
            }
        }

        // (4b) Simple bubble removal (SGA SGSmoothingVisitor), in rounds.
        int bubbles = 0, bubbleReads = 0;
        for (int round = 0; round < opt.BubbleRounds; round++)
        {
            int removedNow = RemoveBubblesOnce(total, strands, edges, removed, oriented, coverage, opt, out int found1);
            if (found1 == 0) break;
            bubbles += found1;
            bubbleReads += removedNow;
            edges = edges.Where(e => !removed[e.From / strands] && !removed[e.To / strands]).ToList();
        }

        // (5) Unitig layout and consensus.
        var final = BuildUnitigs(total, strands, edges, removed, oriented);
        var contigs = new List<(string Contig, int ReadCount)>();
        foreach (var path in final.Paths)
        {
            var (contig, readCount) = SpellLayoutContig(
                path, final.OverlapNext, strands, nodeIndex, list, reverse, oriented, placedByRoot, alignments);
            contigs.Add((includeReverseComplement ? SmallerStrand(contig) : contig, readCount));
        }

        var kept = contigs.Where(c => c.Contig.Length >= param.MinContigLength).ToList();
        var result = CalculateStats(kept.Select(c => c.Contig).ToList(), n, kept.Sum(c => c.ReadCount));
        var summary = new StringGraphSummary(n, n - m, overlapEdges, reducedEdges, tipReads, bubbles, bubbleReads, final.Paths.Count);
        return (result, summary);
    }

    /// <summary>
    /// Assembles reads with a <b>string graph</b> (Myers 2005, <i>The fragment assembly string graph</i>, Bioinformatics 21 Suppl 2:ii79;
    /// SGA, Simpson &amp; Durbin 2012, Genome Res 22:549): (1) contained reads are removed; (2) the overlap graph of the remaining reads
    /// is built from the existing overlap detection (<see cref="FindAllOverlaps"/>, or <see cref="FindAllOverlapsGapped"/> with
    /// <paramref name="allowIndels"/>) as dovetail edges with their overhang lengths — with <paramref name="includeReverseComplement"/> over
    /// both orientations of every read (bidirected graph, an edge and its twin are always removed together); (3) transitive edges are
    /// removed with Myers' Algorithm 1 (<see cref="TransitiveReduceStringGraph"/>, fuzz = <see cref="StringGraphOptions.Fuzz"/>);
    /// (4) short dead-end unitigs (tips, opt-in) and simple bubbles (SGA smoothing: converging unbranched branches, the best-covered branch is
    /// kept if the others are within the divergence limits) are removed; (5) the unbranched paths (unitigs) of what is left are laid out
    /// and each is spelled by the same majority-vote consensus as <see cref="AssembleOLC(IReadOnlyList{string}, AssemblyParameters?, bool)"/>.
    /// A branching node (a repeat longer than the reads) ends unitigs, so unlike the greedy layout of OLC no read is placed by guessing.
    /// </summary>
    /// <remarks>
    /// Each {contig, reverse complement} pair is reported once, as the ordinally smaller string. Contigs shorter than
    /// <see cref="AssemblyParameters.MinContigLength"/> are dropped. Edge length ties in the reduction are broken by the target node.
    /// Differences from SGA are listed in docs/algorithms/Assembly/String_Graph_Assembly.md.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">Invalid thresholds or options.</exception>
    /// <exception cref="ArgumentException">A read is null.</exception>
    public static AssemblyResult AssembleStringGraph(
        IEnumerable<string> reads,
        AssemblyParameters? parameters = null,
        bool includeReverseComplement = true,
        bool allowIndels = false,
        OverlapAlignment.Scoring? scoring = null,
        StringGraphOptions? options = null)
        => AssembleStringGraphWithSummary(reads, parameters, includeReverseComplement, allowIndels, scoring, options).Result;

    private sealed class SgLayout
    {
        public required List<List<int>> Paths { get; init; }
        public required List<StringGraphEdge>[] Out { get; init; }
        public required int[] InDegree { get; init; }
        public required int[] OverlapNext { get; init; }
        public required int[] OverhangTo { get; init; }
    }

    private static int UnitigLength(List<int> path, List<string> oriented, int[] overhangTo)
    {
        int len = oriented[path[0]].Length;
        for (int i = 1; i < path.Count; i++) len += overhangTo[path[i - 1]];
        return len;
    }

    /// <summary>Maximal unbranched paths: u → v is merged iff out(u) = 1 and in(v) = 1 (a unitig and its twin are listed once).</summary>
    private static SgLayout BuildUnitigs(
        int total, int strands, List<StringGraphEdge> edges, bool[] removed, List<string> oriented)
    {
        var lists = BuildGraphLists(total, strands, edges, removed);
        var outs = lists.Out;
        var inDegree = lists.InDegree;

        var next = new int[total];
        var overlapNext = new int[total];
        var overhangTo = new int[total];
        var hasPred = new bool[total];
        Array.Fill(next, -1);
        for (int u = 0; u < total; u++)
        {
            if (removed[u / strands] || outs[u].Count != 1) continue;
            var e = outs[u][0];
            if (inDegree[e.To] != 1 || e.To / strands == u / strands) continue;
            next[u] = e.To;
            overlapNext[u] = e.Overlap;
            overhangTo[u] = e.Overhang;
            hasPred[e.To] = true;
        }

        var visited = new bool[total / strands];
        var paths = new List<List<int>>();
        void Walk(int start)
        {
            var path = new List<int>();
            var inPath = new HashSet<int>();
            for (int cur = start; cur != -1 && inPath.Add(cur / strands); cur = next[cur])
            {
                visited[cur / strands] = true;
                path.Add(cur);
            }

            paths.Add(path);
        }

        for (int s = 0; s < total; s++)
            if (!removed[s / strands] && !hasPred[s] && !visited[s / strands]) Walk(s);
        for (int s = 0; s < total; s++) // cycles
            if (!removed[s / strands] && !visited[s / strands]) Walk(s);

        return new SgLayout { Paths = paths, Out = outs, InDegree = inDegree, OverlapNext = overlapNext, OverhangTo = overhangTo };
    }

    /// <summary>
    /// One pass of SGA <c>SGSmoothingVisitor</c> over simple bubbles: a node X with ≥ 2 out-edges whose branches are unbranched chains
    /// (each inner node in = out = 1) that all end at one node Y (in(Y) = number of branches), at most 10 branches, each within 5000
    /// bases, none a direct edge X → Y (degenerate). The branch with the highest summed coverage of its inner nodes (first on ties) is kept;
    /// the others are removed if their spelled interior (from the minimum overlap on X to the minimum overlap on Y) aligns to the kept one
    /// (global affine alignment, BLAST scoring as SGA <c>aln_param_blast</c>) within the divergence, gap-divergence and indel-length limits.
    /// </summary>
    private static int RemoveBubblesOnce(
        int total, int strands, List<StringGraphEdge> edges, bool[] removed, List<string> oriented,
        int[] coverage, StringGraphOptions opt, out int bubblesFound)
    {
        var g = BuildGraphLists(total, strands, edges, removed);
        var outs = g.Out;
        var inDegree = g.InDegree;
        bubblesFound = 0;
        int removedReads = 0;

        for (int x = 0; x < total; x++)
        {
            if (removed[x / strands] || outs[x].Count < 2) continue;
            if (outs[x].Any(e => removed[e.To / strands])) continue; // SGA: an end already marked RED

            var walks = new List<List<StringGraphEdge>>();
            int y = -1;
            bool ok = outs[x].Count <= BubbleMaxWalks;
            foreach (var first in outs[x])
            {
                if (!ok) break;
                var walk = new List<StringGraphEdge> { first };
                int cur = first.To, dist = first.Overhang;
                var seen = new HashSet<int> { x / strands, cur / strands };
                while (outs[cur].Count == 1 && inDegree[cur] == 1)
                {
                    var e = outs[cur][0];
                    if (!seen.Add(e.To / strands)) { ok = false; break; }
                    walk.Add(e);
                    dist += e.Overhang;
                    cur = e.To;
                    if (dist > BubbleMaxDistance) { ok = false; break; }
                }

                if (!ok || (y != -1 && y != cur)) { ok = false; break; }
                y = cur;
                walks.Add(walk);
            }

            if (!ok || y == -1 || y / strands == x / strands || inDegree[y] != walks.Count) continue;
            if (walks.Any(w => w.Count <= 1)) continue; // degenerate: x -> y next to x -> .. -> y
            if (walks.SelectMany(w => w.Take(w.Count - 1)).Any(e => e.To / strands == y / strands)) continue;

            // Highest internal coverage wins, first on ties.
            int selected = 0;
            long bestCoverage = -1;
            for (int i = 0; i < walks.Count; i++)
            {
                long c = walks[i].Take(walks[i].Count - 1).Sum(e => coverage[e.To / strands]);
                if (c > bestCoverage) { bestCoverage = c; selected = i; }
            }

            int minOverlapX = walks.Min(w => w[0].Overlap);
            int maxOverhangLast = walks.Max(w => w[^1].Overhang);
            var interior = new List<string>();
            foreach (var w in walks)
            {
                var sb = new System.Text.StringBuilder(oriented[x]);
                foreach (var e in w) sb.Append(oriented[e.To], oriented[e.To].Length - e.Overhang, e.Overhang);
                string full = sb.ToString();
                int posStart = oriented[x].Length - minOverlapX;
                int posEnd = full.Length - maxOverhangLast; // |Y| - min overlap on Y
                interior.Add(posEnd > posStart ? full.Substring(posStart, posEnd - posStart) : string.Empty);
            }

            bool fail = false;
            for (int i = 0; i < walks.Count && !fail; i++)
            {
                if (i == selected) continue;
                fail = !BubbleBranchWithinLimits(interior[selected], interior[i], opt);
            }

            if (fail) continue;

            var keep = new HashSet<int>(walks[selected].Take(walks[selected].Count - 1).Select(e => e.To / strands));
            for (int i = 0; i < walks.Count; i++)
            {
                if (i == selected) continue;
                foreach (var e in walks[i].Take(walks[i].Count - 1))
                {
                    int read = e.To / strands;
                    if (keep.Contains(read) || removed[read]) continue;
                    removed[read] = true;
                    removedReads++;
                }
            }

            bubblesFound++;
        }

        return removedReads;
    }

    private static SgLayout BuildGraphLists(int total, int strands, List<StringGraphEdge> edges, bool[] removed)
    {
        var outs = OutEdges(total, edges.Where(e => !removed[e.From / strands] && !removed[e.To / strands]));
        var inDegree = new int[total];
        foreach (var l in outs) foreach (var e in l) inDegree[e.To]++;
        return new SgLayout
        {
            Paths = new List<List<int>>(), Out = outs, InDegree = inDegree,
            OverlapNext = Array.Empty<int>(), OverhangTo = Array.Empty<int>(),
        };
    }

    /// <summary>SGA divergence test of a bubble branch against the kept one (an empty interior = a pure indel: everything differs).</summary>
    private static bool BubbleBranchWithinLimits(string kept, string other, StringGraphOptions opt)
    {
        int columns, diff, gapColumns, maxGapRun;
        if (kept.Length == 0 || other.Length == 0)
        {
            columns = diff = gapColumns = Math.Max(kept.Length, other.Length);
            maxGapRun = 0; // SGA leaves maxGapLength at 0 in this degenerate case
        }
        else
        {
            var aln = SequenceAligner.GlobalAlignAffine(kept, other, SequenceAligner.BlastDna);
            string a = aln.AlignedSequence1, b = aln.AlignedSequence2;
            columns = a.Length;
            diff = 0; gapColumns = 0; maxGapRun = 0;
            int runA = 0, runB = 0;
            for (int i = 0; i < columns; i++)
            {
                bool gapA = a[i] == '-', gapB = b[i] == '-';
                if (gapA || gapB) gapColumns++;
                if (gapA || gapB || a[i] != b[i]) diff++;
                runA = gapA ? runA + 1 : 0;
                runB = gapB ? runB + 1 : 0;
                maxGapRun = Math.Max(maxGapRun, Math.Max(runA, runB));
            }
        }

        if (columns == 0) return true;
        return (double)diff / columns <= opt.MaxBubbleDivergence
            && (double)gapColumns / columns <= opt.MaxBubbleGapDivergence
            && maxGapRun <= opt.MaxBubbleIndelLength;
    }

    #endregion
}
