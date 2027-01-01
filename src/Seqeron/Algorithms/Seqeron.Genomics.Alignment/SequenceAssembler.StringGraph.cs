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

    /// <summary>How <see cref="AssembleStringGraph(IEnumerable{string}, AssemblyParameters?, bool, bool, OverlapAlignment.Scoring?, StringGraphOptions?)"/> turns reads into contigs.</summary>
    public enum StringGraphLayout
    {
        /// <summary>
        /// The real program (default): <c>sga preprocess -p 0</c> (<see cref="SgaPreprocess(IReadOnlyList{SgaRead}, SgaPreprocessOptions)"/>), <c>sga overlap</c> with its record order (<see cref="SgaOverlapAsqg"/>) and <c>sga assemble</c>
        /// (<see cref="AssembleSgaAsqg"/>: vertex hash order, <c>assemble()</c> step order, <c>contig-N</c> naming, contig strand, <c>-variants.fa</c>).
        /// Double-stranded and ungapped only (SGA has no single-strand or gapped mode).
        /// </summary>
        Sga = 0,

        /// <summary>
        /// The earlier route: contained-read removal, Myers' transitive reduction, tip/bubble clean-up on the compact graph and unitigs spelled by the OLC majority-vote consensus; each
        /// {contig, reverse complement} pair is reported once as the ordinally smaller string. Needed for single-strand graphs and gapped overlaps (<c>allowIndels</c>).
        /// </summary>
        CompactUnitig = 1,
    }

    /// <summary>Tuning of the string-graph pipeline (defaults: Myers 2005 / SGA <c>assemble</c>; see <see cref="AssembleStringGraph"/>).</summary>
    public sealed record StringGraphOptions
    {
        /// <summary>
        /// Contig layout. null (default) = <see cref="StringGraphLayout.Sga"/> when the graph is double-stranded and ungapped, else <see cref="StringGraphLayout.CompactUnitig"/>.
        /// With <see cref="StringGraphLayout.Sga"/> the options <see cref="Fuzz"/>, <see cref="CumulativeIndelLength"/>, <see cref="MaxBubbleWalks"/>, <see cref="MaxBubbleDistance"/>,
        /// <see cref="RemoveDuplicateEdges"/> have no switch in <c>sga assemble</c> and must keep their defaults; the overlap options (<see cref="OverlapMethod"/>, <see cref="FmIrreducibleOnly"/>) are
        /// fixed (<c>sga overlap</c> with irreducible overlaps), <see cref="FmSeedLength"/>, <see cref="FmSeedStride"/> and <see cref="FmMaxSeeds"/> are <c>overlap -l/-s</c> and the seed abort.
        /// </summary>
        public StringGraphLayout? Layout { get; init; }

        /// <summary>
        /// <see cref="StringGraphLayout.Sga"/> only: read identifiers (the vertex hash keys, hence the order of the contigs; default <c>r0, r1, ...</c> by input index). Must have one unique id per read.
        /// </summary>
        public IReadOnlyList<string>? ReadIds { get; init; }

        /// <summary><see cref="StringGraphLayout.Sga"/> only: the <c>sga preprocess</c> switches; null = the program's defaults (minimum length 40, primer check on).</summary>
        public SgaPreprocessOptions? Preprocess { get; init; }

        /// <summary><see cref="StringGraphLayout.Sga"/> only: <c>sga assemble --transitive-reduction</c> (default off). The compact-unitig layout always reduces (<see cref="Fuzz"/>).</summary>
        public bool SgaTransitiveReduction { get; init; }

        /// <summary>Fuzz of the transitive reduction (Myers 2005; SGA <c>SGTransitiveReductionVisitor</c> <c>FUZZ = 10</c>); ≥ 0.</summary>
        public int Fuzz { get; init; } = 10;

        /// <summary>
        /// Terminal-branch removal (SGA <c>assemble -l</c>): a unitig with no edge at one end shorter than this many bases
        /// is removed. Default 300 = SGA's default (<c>assemble.cpp</c>:73 <c>trimLengthThreshold = 300</c>); 0 disables tip removal.
        /// </summary>
        public int MinTipLength { get; init; } = 300;

        /// <summary>Maximum tip-removal rounds (SGA <c>-x</c>, default 10).</summary>
        public int TipRounds { get; init; } = 10;

        /// <summary>Bubble-removal rounds (SGA <c>-b</c>, default 3); 0 disables bubble removal.</summary>
        public int BubbleRounds { get; init; } = 3;

        /// <summary>Remove a bubble only if every branch differs from the kept one by at most this fraction of columns (SGA <c>-d</c>; <c>assemble.cpp</c> <c>maxBubbleDivergence = 0.05f</c>: the double of the float literal, 0.0500000007).</summary>
        public double MaxBubbleDivergence { get; init; } = 0.05f;

        /// <summary>... and by at most this fraction of gap columns (SGA <c>-g</c>; <c>maxBubbleGapDivergence = 0.01f</c>: the double of the float literal, 0.00999999978, so a branch with exactly 1 % gap columns is rejected).</summary>
        public double MaxBubbleGapDivergence { get; init; } = 0.01f;

        /// <summary>... and with no indel longer than this (SGA <c>--max-indel</c>, 20); see <see cref="CumulativeIndelLength"/>.</summary>
        public int MaxBubbleIndelLength { get; init; } = 20;

        /// <summary>
        /// true (default, SGA behaviour): the indel length compared with <see cref="MaxBubbleIndelLength"/> is the <b>cumulative</b> number of
        /// gap columns of the whole alignment — SGA <c>SGSmoothingVisitor::visit</c> adds every I/D CIGAR length to <c>gapLength</c> and sets
        /// <c>maxGapLength = gapLength</c> when it grows, so <c>maxGapLength</c> ends equal to the total gap length. false: the longest single
        /// indel run (what the SGA help text &quot;--max-indel&quot; describes).
        /// </summary>
        public bool CumulativeIndelLength { get; init; } = true;

        /// <summary>Most branches of a bubble (SGA <c>SGSmoothingVisitor</c> <c>MAX_WALKS</c> = 10).</summary>
        public int MaxBubbleWalks { get; init; } = 10;

        /// <summary>Longest walk of a bubble search in bases (SGA <c>MAX_DISTANCE</c> = 5000).</summary>
        public int MaxBubbleDistance { get; init; } = 5000;

        /// <summary>
        /// Small-repeat resolution (SGA <c>assemble -r/--resolve-small=LEN</c>, <c>SGSmallRepeatResolveVisitor</c>): the shortest edge of a vertex is
        /// removed when both it and the longest competing edge at the other end differ from their longest edge by more than LEN. ≤ 0 (default,
        /// as SGA) disables it.
        /// </summary>
        public int SmallRepeatResolveLength { get; init; }

        /// <summary>
        /// Edge cap per vertex (SGA <c>assemble --max-edges</c>, default 128; <c>SGAlgorithms::createEdgesFromOverlap</c> + <c>SGSuperRepeatVisitor</c>):
        /// once a read already has more than this many edges, any further overlap of it is dropped and both reads are marked super repeats; all
        /// edges of super-repeat reads are then deleted. Applied to the (transitively reduced) overlap graph in overlap order.
        /// </summary>
        public int MaxEdges { get; init; } = 128;

        /// <summary>
        /// SGA <c>SGDuplicateVisitor</c> (run by <c>SGUtil::loadASQG</c>): of several edges of a vertex in one direction to the same neighbour
        /// vertex only the shortest is kept (<see cref="RemoveDuplicateStringGraphEdges"/>).
        /// </summary>
        public bool RemoveDuplicateEdges { get; init; } = true;

        /// <summary>
        /// Overlap detection (default <see cref="OverlapMethod.SuffixArray"/>). <see cref="OverlapMethod.FmIndex"/> is SGA's own bidirectional
        /// FM-index search (<see cref="FindOverlapsFmIndex(IReadOnlyList{string}, int, double, FmOverlapOptions?)"/>): with identity 1.0 or
        /// <see cref="FmIrreducibleOnly"/> = false it returns exactly the same edges as the suffix array (a performance choice), so the
        /// default stays. Not available with <c>allowIndels</c>; reads must be over A, C, G, T.
        /// </summary>
        public OverlapMethod OverlapMethod { get; init; } = OverlapMethod.SuffixArray;

        /// <summary>
        /// With <see cref="OverlapMethod.FmIndex"/>: keep only irreducible overlaps like <c>sga overlap</c> (the default there; here off, because the
        /// graph is transitively reduced afterwards anyway). The irreducible set is a subset of the all-overlaps set, so edges (and, with an edge cap,
        /// the super-repeat decisions) can differ.
        /// </summary>
        public bool FmIrreducibleOnly { get; init; }

        /// <summary>With <see cref="OverlapMethod.FmIndex"/> and identity &lt; 1: SGA <c>overlap -l</c> seed length (0 = guarantee all overlaps).</summary>
        public int FmSeedLength { get; init; }

        /// <summary>With <see cref="OverlapMethod.FmIndex"/>: SGA <c>overlap -s</c> seed stride (default = the seed length).</summary>
        public int FmSeedStride { get; init; }

        /// <summary>With <see cref="OverlapMethod.FmIndex"/> and identity &lt; 1: abort the search of a read with more live seeds than this (−1 = never).</summary>
        public int FmMaxSeeds { get; init; } = -1;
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
    /// <param name="ComplexBubbles">Of <paramref name="Bubbles"/>, those with more than two branches (SGA "complex" bubbles).</param>
    /// <param name="SmallRepeatEdges">Edges removed by small-repeat resolution (twin pairs count once).</param>
    /// <param name="SuperRepeatReads">Reads whose edges were deleted by the edge cap (super repeats).</param>
    /// <param name="DuplicateEdges">Edges deleted as duplicates (SGA <c>SGDuplicateVisitor</c>; twins count too).</param>
    /// <param name="InputStats">SGA <c>SGGraphStatsVisitor</c> line of the graph entering the clean-up ("[Stats] Input graph").</param>
    /// <param name="FinalStats">SGA <c>SGGraphStatsVisitor</c> line of the final compacted graph ("[Stats] Final graph").</param>
    public readonly record struct StringGraphSummary(
        int Reads, int ContainedReads, int OverlapEdges, int EdgesAfterReduction,
        int TipReads, int Bubbles, int BubbleReads, int Unitigs,
        int ComplexBubbles = 0, int SmallRepeatEdges = 0, int SuperRepeatReads = 0,
        int DuplicateEdges = 0, StringGraphStats? InputStats = null, StringGraphStats? FinalStats = null);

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
        var (minOverlap, minIdentity, minContigLength) = (parameters ?? DefaultParameters).ResolveStringGraph();
        var param = new ResolvedOverlapParameters(minOverlap, minIdentity);
        ValidateOverlapThresholds(param.MinOverlap, param.MinIdentity);
        var opt = options ?? new StringGraphOptions();
        ArgumentOutOfRangeException.ThrowIfNegative(opt.Fuzz);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MinTipLength);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.TipRounds);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.BubbleRounds);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MaxBubbleIndelLength);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MaxBubbleWalks);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MaxBubbleDistance);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MaxEdges);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.FmSeedLength);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.FmSeedStride);
        if (double.IsNaN(opt.MaxBubbleDivergence) || opt.MaxBubbleDivergence < 0 ||
            double.IsNaN(opt.MaxBubbleGapDivergence) || opt.MaxBubbleGapDivergence < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "Bubble divergence limits must be non-negative.");

        var list = reads?.ToList() ?? new List<string>();
        if (list.Count == 0)
            return (new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0), default);
        RequireNoNullReads(list, nameof(reads));

        var layout = opt.Layout ?? (includeReverseComplement && !allowIndels ? StringGraphLayout.Sga : StringGraphLayout.CompactUnitig);
        if (layout == StringGraphLayout.Sga)
        {
            if (!includeReverseComplement)
                throw new ArgumentException("StringGraphLayout.Sga is double-stranded (sga has no single-strand mode); use StringGraphLayout.CompactUnitig.", nameof(includeReverseComplement));
            if (allowIndels)
                throw new ArgumentException("StringGraphLayout.Sga has no gapped overlaps (sga overlap is ungapped); use StringGraphLayout.CompactUnitig.", nameof(allowIndels));
            var sga = AssembleSgaPipeline(list, param, minContigLength, opt);
            return (sga.Result, sga.Summary);
        }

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
        IEnumerable<Overlap> found;
        Dictionary<(int, int), GappedOverlap>? alignments = null;
        if (opt.OverlapMethod == OverlapMethod.FmIndex)
        {
            if (allowIndels)
                throw new ArgumentException("OverlapMethod.FmIndex does not support gapped overlaps (allowIndels).", nameof(allowIndels));
            // SGA's FM-index over the kept reads; the oriented node ids are read * 2 + orientation, the same as `oriented`
            var keptReads = nodeIndex.Select(r => list[r]).ToList();
            found = FindOverlapsFmIndex(keptReads, param.MinOverlap, 1.0 - param.MinIdentity, new FmOverlapOptions
            {
                IrreducibleOnly = opt.FmIrreducibleOnly,
                SeedLength = opt.FmSeedLength,
                SeedStride = opt.FmSeedStride,
                MaxSeeds = opt.FmMaxSeeds,
                BothStrands = includeReverseComplement,
            }).Overlaps;
        }
        else
        {
            (found, alignments) = FindOrientedOverlaps(oriented, strands, param, allowIndels, scoring);
        }

        var edges = DovetailEdges(found, oriented, alignments);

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

        // (4) SGA assemble: edge cap / super repeats, tip trimming, small-repeat resolution, variation smoothing.
        var cleaned = CleanStringGraph(oriented, edges, coverage, includeReverseComplement, opt);
        edges = cleaned.Edges.ToList();
        var removed = cleaned.RemovedReads.ToArray();
        int tipReads = cleaned.TipReads, bubbles = cleaned.Bubbles, bubbleReads = cleaned.BubbleReads;

        // (5) Unitig layout and consensus.
        var final = BuildUnitigs(total, strands, edges, removed, oriented);
        var contigs = new List<(string Contig, int ReadCount)>();
        foreach (var path in final.Paths)
        {
            var (contig, readCount) = SpellLayoutContig(
                path, final.OverlapNext, strands, nodeIndex, list, reverse, oriented, placedByRoot, alignments);
            contigs.Add((includeReverseComplement ? SmallerStrand(contig) : contig, readCount));
        }

        var kept = contigs.Where(c => c.Contig.Length >= minContigLength).ToList();
        var result = CalculateStats(kept.Select(c => c.Contig).ToList(), n, kept.Sum(c => c.ReadCount));
        var summary = new StringGraphSummary(n, n - m, overlapEdges, reducedEdges, tipReads, bubbles, bubbleReads, final.Paths.Count,
            cleaned.ComplexBubbles, cleaned.SmallRepeatEdges, cleaned.SuperRepeatReads,
            cleaned.DuplicateEdges, cleaned.InputStats, cleaned.FinalStats);
        return (result, summary);
    }

    /// <summary>
    /// <b>Default (<see cref="StringGraphOptions.Layout"/> null / <see cref="StringGraphLayout.Sga"/>, double-stranded, ungapped): the real SGA pipeline</b> — <see cref="SgaPreprocess(IReadOnlyList{SgaRead}, SgaPreprocessOptions)"/> (<c>sga preprocess -p 0</c>),
    /// <see cref="SgaOverlapAsqg"/> (<c>sga index</c> + <c>sga overlap -m -e</c>, irreducible overlaps in the ED record order of the real program) and <see cref="AssembleSgaAsqg"/> (<c>sga assemble</c>: vertex hash order,
    /// <c>assemble()</c> step order, <c>contig-N</c> naming, contig strand); see <see cref="AssembleSgaStringGraph"/> for the contig ids, <c>-variants.fa</c> and <c>-graph.asqg</c>. Byte-equal to <c>sga</c> 0.10.15 on
    /// every tested assembly without a heap-address-sensitive bubble (a tie of the best branch coverage or three or more branches: SGA orders the walks by node pointer there). The route described next is
    /// <see cref="StringGraphLayout.CompactUnitig"/> (single-strand graphs, <paramref name="allowIndels"/>, or on request).
    /// <para>
    /// Compact-unitig route: assembles reads with a <b>string graph</b> (Myers 2005, <i>The fragment assembly string graph</i>, Bioinformatics 21 Suppl 2:ii79;
    /// SGA, Simpson &amp; Durbin 2012, Genome Res 22:549): (1) contained reads are removed; (2) the overlap graph of the remaining reads
    /// is built from the existing overlap detection (<see cref="FindAllOverlaps"/>, or <see cref="FindAllOverlapsGapped"/> with
    /// <paramref name="allowIndels"/>) as dovetail edges with their overhang lengths — with <paramref name="includeReverseComplement"/> over
    /// both orientations of every read (bidirected graph, an edge and its twin are always removed together); (3) transitive edges are
    /// removed with Myers' Algorithm 1 (<see cref="TransitiveReduceStringGraph"/>, fuzz = <see cref="StringGraphOptions.Fuzz"/>);
    /// (4) short dead-end unitigs (tips, <see cref="StringGraphOptions.MinTipLength"/> default 300 = SGA <c>assemble -l</c>; 0 = off) and simple bubbles (SGA smoothing: converging unbranched branches, the best-covered branch is
    /// kept if the others are within the divergence limits) are removed; (5) the unbranched paths (unitigs) of what is left are laid out
    /// and each is spelled by the same majority-vote consensus as <see cref="AssembleOLC(IReadOnlyList{string}, AssemblyParameters?, bool)"/>.
    /// A branching node (a repeat longer than the reads) ends unitigs, so unlike the greedy layout of OLC no read is placed by guessing.
    /// </para>
    /// </summary>
    /// <remarks>
    /// Compact-unitig route: each {contig, reverse complement} pair is reported once, as the ordinally smaller string; the SGA route returns the contigs of <c>-contigs.fa</c> as they are. Contigs shorter than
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

    /// <summary>
    /// What <c>SGSmoothingVisitor::visit</c> measures between the kept walk's interior string and another walk's (<c>aln_stdaln</c> global alignment with the BLAST parameters, <see cref="SgaStdAlnGlobal"/>):
    /// <c>matchLen</c> columns, <c>totalDiff</c> blank <c>outm</c> columns, the cumulative gap length (<c>gapLength</c>), <c>maxGapLength</c> (SGA's running maximum of the cumulative length: equal to it, 0 for an empty interior), the longest single I/D run and the CIGAR.
    /// </summary>
    internal readonly record struct BubbleBranchStats(int Columns, int Differences, int GapLength, int MaxGapLength, int MaxGapRun, string Cigar);

    /// <summary>
    /// SGA's comparison of two bubble interiors. An empty interior (an isolated indel: walks x -> y -> z and x -> z) is not aligned: <c>matchLen = totalDiff = gapLength = max(len)</c>, <c>maxGapLength</c> stays 0 and the
    /// CIGAR stays empty.
    /// </summary>
    internal static BubbleBranchStats CompareBubbleInteriors(string kept, string other)
    {
        if (kept.Length == 0 || other.Length == 0)
        {
            int len = Math.Max(kept.Length, other.Length);
            return new BubbleBranchStats(len, len, len, 0, 0, string.Empty);
        }

        var aln = SgaStdAlnGlobal(kept, other);
        int run = 0, longest = 0;
        char open = ' ';
        for (int i = 0; i < aln.AlignedFirst.Length; i++)
        {
            char gap = ' ';
            if (aln.AlignedFirst[i] == '-') gap = 'I';
            else if (aln.AlignedSecond[i] == '-') gap = 'D';
            if (gap == ' ') { run = 0; open = ' '; continue; }
            run = gap == open ? run + 1 : 1;
            open = gap;
            longest = Math.Max(longest, run);
        }

        return new BubbleBranchStats(aln.Columns, aln.Differences, aln.GapLength, aln.MaxGapLength, longest, aln.Cigar);
    }

    /// <summary>SGA divergence test of a bubble branch against the kept one (an empty interior = a pure indel: everything differs).</summary>
    internal static bool BubbleBranchWithinLimits(string kept, string other, StringGraphOptions opt)
    {
        var st = CompareBubbleInteriors(kept, other);
        if (st.Columns == 0)
            return true; // 0 / 0 is NaN in SGA and NaN > limit is false
        return (double)st.Differences / st.Columns <= opt.MaxBubbleDivergence
            && (double)st.GapLength / st.Columns <= opt.MaxBubbleGapDivergence
            && (opt.CumulativeIndelLength ? st.MaxGapLength : st.MaxGapRun) <= opt.MaxBubbleIndelLength;
    }

    #endregion
}
