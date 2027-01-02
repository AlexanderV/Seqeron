namespace Seqeron.Genomics.Alignment;

/// <summary>A vertex (read) of an SGA string graph in ASQG form (<c>VT</c> record).</summary>
/// <param name="Id">Unique read id; SGA orders vertices (and edge descriptors) by this string.</param>
/// <param name="Sequence">Read sequence.</param>
/// <param name="SubstringContained">The <c>SS:i:1</c> tag: the read is a substring of another read and is marked contained at load.</param>
public sealed record SgaVertexInput(string Id, string Sequence, bool SubstringContained = false);

/// <summary>An overlap (<c>ED</c>/<c>OV</c> record of an ASQG file): two read ids, the matching interval (inclusive, 0-based) and read length of each read, the orientation and the number of differences.</summary>
/// <param name="Id1">First read id.</param>
/// <param name="Id2">Second read id.</param>
/// <param name="Start1">Start of the match in read 1.</param>
/// <param name="End1">Inclusive end of the match in read 1.</param>
/// <param name="Length1">Length of read 1.</param>
/// <param name="Start2">Start of the match in read 2 (in the frame of the forward read 2).</param>
/// <param name="End2">Inclusive end of the match in read 2.</param>
/// <param name="Length2">Length of read 2.</param>
/// <param name="IsReverse">Read 2 matches read 1 as its reverse complement.</param>
/// <param name="NumDiffs">Number of differences (not used by the visitors; SGA recomputes the error rate from the sequences).</param>
public sealed record SgaOverlapInput(
    string Id1, string Id2, int Start1, int End1, int Length1, int Start2, int End2, int Length2, bool IsReverse, int NumDiffs = -1);

/// <summary>
/// Graph parameters of <c>SGUtil::loadASQG</c> and <c>sga assemble</c>. Since F2265 the defaults are those of <c>sga assemble</c> 0.10.15 (exact mode, the whole
/// <c>assemble()</c> step sequence: containment rounds, <c>simplify</c>, ten trim rounds below 300 bp, <c>simplify</c>, three smoothing rounds, <c>simplify</c>, <c>renameVertices</c>);
/// <see cref="GraphPrimitives"/> selects the bare loading + containment model used before.
/// </summary>
/// <param name="ErrorRate">ASQG header <c>ER</c> (SGA stores it as <c>float</c>, so it is rounded to single precision, as <c>SQG::FloatTag</c> does).</param>
/// <param name="MinOverlap">ASQG header <c>OL</c> (<c>pGraph-&gt;setMinOverlap</c>): the minimum overlap of the overlap set; used by <c>remodelVertexForExcision</c>.</param>
/// <param name="HasTransitive">ASQG header <c>HT</c>: the overlap set still contains transitive edges (a complete graph). SGA's <c>SGContainRemoveVisitor</c> remodels the neighbours of a deleted vertex only when this is false and <paramref name="ExactMode"/> is false.</param>
/// <param name="ExactMode"><c>setExactMode(true)</c>: no remodelling (default true: <c>sga assemble</c> 0.10.15; false = remodel the neighbours of a removed contained vertex).</param>
/// <param name="LoadMinOverlap">The <c>-m</c> argument of <c>loadASQG</c> (default 0): overlaps whose smaller match is shorter are not loaded.</param>
/// <param name="MaxEdges"><c>--max-edges</c> (default 128): a vertex with more edges is marked a super repeat and has all edges deleted after loading.</param>
/// <param name="ResolveSmallRepeatLength"><c>sga assemble --resolve-small</c> (<c>opt::resolveSmallRepeatLen</c>, default off = 0): when positive, <c>SGSmallRepeatResolveVisitor(minDiff)</c> runs repeatedly (<c>while (visit)</c>) after the containment rounds, on the adjacency lists in the order the graph operations left them (only <c>--transitive-reduction</c>, off by default, sorts them by length first).</param>
/// <param name="HasContainmentHeader">ASQG header <c>CN</c> (<c>setContainmentFlag</c>): null = no tag, SGA conservatively assumes containments are present; the flag is raised again by every contained vertex or containment edge.</param>
/// <param name="SmoothingRounds"><c>sga assemble --bubble</c> (SGA default 3; 0 = off): rounds of <c>SGSmoothingVisitor</c> after the first <c>simplify()</c>, followed by a second <c>simplify()</c> (implies <paramref name="Simplify"/>).</param>
/// <param name="MaxBubbleDivergence"><c>-d</c> (<c>maxBubbleDivergence = 0.05f</c>, the double of the float literal).</param>
/// <param name="MaxBubbleGapDivergence"><c>-g</c> (<c>maxBubbleGapDivergence = 0.01f</c>).</param>
/// <param name="MaxBubbleIndelLength"><c>--max-indel</c> (default 20; compared with the cumulative gap length as <c>SGSmoothingVisitor::visit</c> does).</param>
/// <param name="HashOrder">Vertices are kept in the bucket order of SGA's <c>google::sparse_hash_map&lt;string, Vertex*, std::hash&lt;string&gt;&gt;</c> (<see cref="SequenceAssembler"/> <c>SgaHashVertexTable</c>) instead of ascending id order: every visitor, <c>simplify</c>, <c>sweepVertices</c>, <c>renameVertices</c> and the written ASQG/FASTA then follow the order of the real <c>sga assemble</c> (default true; false = ascending id order, the earlier convention).</param>
/// <param name="FullAssemble">Run the steps in the order of <c>assemble.cpp</c> (<c>assemble()</c>): containment rounds, <c>simplify</c>, <c>-x</c> trim rounds of <c>SGTrimVisitor(-l)</c>, small-repeat resolution, <c>simplify</c>, smoothing rounds, <c>simplify</c>, <c>renameVertices</c> (default true, as the real program always does; false: small repeats before the first simplify, no trimming, no renaming).</param>
/// <param name="TrimRounds">With <paramref name="FullAssemble"/>: <c>-x</c> (default 10).</param>
/// <param name="TrimLength">With <paramref name="FullAssemble"/>: <c>-l</c> (default 300): a vertex with no edge in a direction (or no edge at all) shorter than this is removed.</param>
/// <param name="TransitiveReduction"><c>sga assemble --transitive-reduction</c> (default off, as SGA): after the containment rounds and before <c>simplify</c>, <c>SGTransitiveReductionVisitor</c> (Myers 2005, fuzz 10) sorts every adjacency list by edge length, deletes the transitive edges with their twins and clears the transitive flag (<c>TE:i:0</c>). The sorted lists are what <c>--resolve-small</c> then reads. Needs a graph without containments (SGA asserts).</param>
/// <param name="RenamePrefix">With <paramref name="FullAssemble"/>: the prefix of <c>renameVertices</c> (SGA <c>contig-</c>); null keeps the read ids.</param>
/// <param name="Simplify"><c>sga assemble</c> step <c>pGraph-&gt;simplify()</c> (<c>Bigraph::simplify</c>, after the small-repeat resolution): every chain of vertices joined by single edges is merged into one vertex (<c>Bigraph::merge</c>, <c>Vertex::merge</c>, <c>Edge::join/extend</c>); the sequences and coverages of the result are then the contigs (default true; with <paramref name="FullAssemble"/> the step always runs).</param>
public sealed record SgaGraphOptions(
    double ErrorRate = 0.0, int MinOverlap = 0, bool HasTransitive = false, bool ExactMode = true, int LoadMinOverlap = 0, int MaxEdges = 128,
    bool? HasContainmentHeader = null, int ResolveSmallRepeatLength = 0, bool Simplify = true,
    int SmoothingRounds = 3, double MaxBubbleDivergence = 0.05f, double MaxBubbleGapDivergence = 0.01f, int MaxBubbleIndelLength = 20,
    bool HashOrder = true, bool FullAssemble = true, int TrimRounds = 10, int TrimLength = 300, string? RenamePrefix = "contig-", bool TransitiveReduction = false)
{
    /// <summary>The graph primitives only (the default before F2265): remodelling containment removal, no <c>simplify</c>, trimming, smoothing or renaming. Refine with <c>with</c>.</summary>
    public static SgaGraphOptions GraphPrimitives { get; } = new(ExactMode: false, Simplify: false, SmoothingRounds: 0, FullAssemble: false);
}

/// <summary>An edge as seen from its start vertex (<c>Edge</c> in SGA's <c>Bigraph</c>).</summary>
/// <param name="To">End vertex id.</param>
/// <param name="Antisense">Edge direction <c>ED_ANTISENSE</c> (the match is at the start of this vertex).</param>
/// <param name="ReverseComplement">Edge complement <c>EC_REVERSE</c>.</param>
/// <param name="MatchStart">Start of the match coordinate in the start vertex.</param>
/// <param name="MatchEnd">Inclusive end of the match coordinate.</param>
/// <param name="SeqLength">Sequence length of the start vertex (the coordinate's <c>seqlen</c>).</param>
public sealed record SgaEdgeRecord(string To, bool Antisense, bool ReverseComplement, int MatchStart, int MatchEnd, int SeqLength);

/// <summary>A vertex with its adjacency list in SGA's order.</summary>
/// <param name="Id">Vertex id.</param>
/// <param name="Contained">The vertex is marked contained.</param>
/// <param name="Edges">Edges in adjacency order.</param>
/// <param name="Sequence">Vertex sequence (the merged contig after <see cref="SgaGraphOptions.Simplify"/>).</param>
/// <param name="Coverage">Vertex coverage (SGA <c>uint16_t</c>, 1 per read, summed by <c>Vertex::merge</c>).</param>
public sealed record SgaVertexRecord(string Id, bool Contained, IReadOnlyList<SgaEdgeRecord> Edges, string Sequence = "", int Coverage = 1);

/// <summary>Result of <see cref="SequenceAssembler.ProcessSgaStringGraph"/>.</summary>
/// <param name="Vertices">Remaining vertices in ascending id order, each with its edges in adjacency order.</param>
/// <param name="HasContainment">The graph's containment flag at the end (a round that creates no containment clears it).</param>
/// <param name="ContainRounds">Rounds of <c>SGContainRemoveVisitor</c> run (<c>while(hasContainment) visit</c>).</param>
/// <param name="IdenticalRemoved">Vertices removed by <c>SGIdenticalRemoveVisitor</c>.</param>
/// <param name="ContainedRemoved">Vertices removed by <c>SGContainRemoveVisitor</c>.</param>
/// <param name="DuplicateEdgesRemoved">Edges removed by <c>SGDuplicateVisitor</c> at load (twin edges counted separately, as SGA's <c>sweepEdges</c>).</param>
/// <param name="SimpleBubblesRemoved"><c>SGSmoothingVisitor</c>: bubbles of two walks removed over all rounds (0 when smoothing is off).</param>
/// <param name="ComplexBubblesRemoved"><c>SGSmoothingVisitor</c>: bubbles of 3-10 walks removed.</param>
/// <param name="VariantsFasta">Text of the <c>-variants.fa</c> file <c>sga assemble --bubble</c> writes: per removed bubble the kept walk as <c>variant-N/0</c> and every removed walk as
/// <c>variant-N/i IGD:.. ITD:.. MID: .. InternalCigar:..</c> (empty when smoothing is off or nothing was removed).</param>
/// <param name="TipReads">Reads (summed vertex coverage) removed by <c>SGTrimVisitor</c> over all trim rounds (0 when not run).</param>
/// <param name="BubbleReads">Reads (summed vertex coverage) removed with the collapsed bubble branches by <c>SGSmoothingVisitor</c>.</param>
public sealed record SgaGraphResult(
    IReadOnlyList<SgaVertexRecord> Vertices, bool HasContainment, int ContainRounds, int IdenticalRemoved, int ContainedRemoved, int DuplicateEdgesRemoved,
    int SimpleBubblesRemoved = 0, int ComplexBubblesRemoved = 0, string VariantsFasta = "", int TipReads = 0, int BubbleReads = 0);

public static partial class SequenceAssembler
{
    #region SGA string-graph containment removal with remodelling (SGContainRemoveVisitor, SGIdenticalRemoveVisitor)

    /// <summary>
    /// Loads an SGA string graph from ASQG-style records and runs <c>sga assemble</c> on it (the defaults of <see cref="SgaGraphOptions"/>; <see cref="SgaGraphOptions.GraphPrimitives"/> stops after the containment visitors). Sources (jts/sga master, opened as text):
    /// <c>StringGraph/SGUtil.cpp</c> (<c>loadASQG</c>), <c>SGAlgorithms.cpp</c> (<c>createEdgesFromOverlap</c>, <c>remodelVertexForExcision</c>, <c>inferTransitiveOverlap</c>, <c>isOverlapTransitive</c>,
    /// <c>partitionTransitiveOverlaps</c>, <c>removeSubmaximalOverlaps</c>, <c>calcErrorRate</c>), <c>StringGraph/RemovalAlgorithm.cpp</c> (<c>computeRequiredOverlaps</c>, <c>findPotentialOverlaps</c>,
    /// <c>eliminateReachableEdges</c>, <c>enqueueEdges</c>), <c>SGVisitors.cpp</c> (<c>SGSuperRepeatVisitor</c>, <c>SGDuplicateVisitor</c>, <c>SGIdenticalRemoveVisitor</c>, <c>SGContainRemoveVisitor</c>),
    /// <c>Bigraph/{Bigraph,Vertex,Edge,EdgeDesc}.cpp</c>, <c>Util/{Match,SeqCoord,Util}.cpp</c>.
    /// <para><b>Loading</b> — every overlap whose smaller match is at least <see cref="SgaGraphOptions.LoadMinOverlap"/> becomes a twin edge pair (a containment: two pairs, one per direction; a match that is not
    /// terminal in either read marks the contained read and creates no edge); vertices with more than <see cref="SgaGraphOptions.MaxEdges"/> edges are cleared (super repeats); each vertex's edge list is sorted by
    /// edge length (libstdc++ <c>std::sort</c>) and all but the shortest edge to the same neighbour in a direction are deleted with their twins (<c>SGDuplicateVisitor</c>).</para>
    /// <para><b>Visitors</b> — <paramref name="removeIdentical"/>: a contained vertex that has a containment edge to an identical sequence of the same length is deleted without remodelling.
    /// <paramref name="removeContained"/>: <c>while (hasContainment) visit(SGContainRemoveVisitor)</c> as in <c>sga assemble</c>: for each contained vertex, unless the graph has transitive edges or is in exact mode,
    /// each neighbour edge (shortest first) is remodelled — the overlaps the neighbour needs once the vertex is gone (<c>computeRequiredOverlaps</c>: edges of the deleted vertex that are not transitive through
    /// the remaining edges of the neighbour, the error rate checked on the sequences) are added — then all edges of the vertex are deleted and the vertex is swept.</para>
    /// <para><b>Conventions</b> where SGA's order is the memory/hash order and cannot be reproduced: vertices are visited in ascending id order; <c>EdgeDesc</c> order is SGA's (vertex id, direction, complement).
    /// Not modelled: quality/trusted flags, <c>SGGraphStatsVisitor</c> printing, non-extreme (substring) overlaps beyond marking the contained read, an <c>assert</c> failure of SGA (an invalid coordinate) is an <see cref="InvalidOperationException"/>.</para>
    /// </summary>
    /// <param name="vertices">Vertices (<c>VT</c> records), unique ids.</param>
    /// <param name="overlaps">Overlap records in file order (ids must name a vertex; unknown ids are skipped as in SGA).</param>
    /// <param name="options">Graph parameters.</param>
    /// <param name="removeIdentical">Run <c>SGIdenticalRemoveVisitor</c> first (commented out in <c>loadASQG</c>; opt-in).</param>
    /// <param name="removeContained">Run <c>SGContainRemoveVisitor</c> until the containment flag stays clear (<c>sga assemble</c>).</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Duplicate vertex ids.</exception>
    public static SgaGraphResult ProcessSgaStringGraph(
        IReadOnlyList<SgaVertexInput> vertices, IReadOnlyList<SgaOverlapInput> overlaps, SgaGraphOptions? options = null,
        bool removeIdentical = false, bool removeContained = true)
    {
        var run = RunSgaGraph(vertices, overlaps, options, removeIdentical, removeContained);
        return run.G.ToResult(run.Rounds, run.Identical, run.Contained, run.Dups);
    }

    private static (SgaGraph G, int Rounds, int Identical, int Contained, int Dups) RunSgaGraph(
        IReadOnlyList<SgaVertexInput> vertices, IReadOnlyList<SgaOverlapInput> overlaps, SgaGraphOptions? options, bool removeIdentical, bool removeContained)
    {
        ArgumentNullException.ThrowIfNull(vertices);
        ArgumentNullException.ThrowIfNull(overlaps);
        options ??= new SgaGraphOptions();
        var g = new SgaGraph(options);
        foreach (var v in vertices)
            g.AddVertex(v);
        foreach (var o in overlaps)
        {
            var ovr = new SgaOverlap(o.Id1, o.Id2, new SgaMatch(
                new SgaCoord(o.Start1, o.End1, o.Length1), new SgaCoord(o.Start2, o.End2, o.Length2), o.IsReverse, o.NumDiffs));
            if (ovr.Match.MinOverlapLength >= options.LoadMinOverlap)
                g.CreateEdgesFromOverlap(ovr, true, options.MaxEdges);
        }

        g.SuperRepeatVisitor();
        int dups = g.DuplicateVisitor();
        int identical = removeIdentical ? g.IdenticalVisitor() : 0;
        int rounds = 0, contained = 0;
        if (removeContained)
        {
            while (g.HasContainment)
            {
                contained += g.ContainRemoveVisitor();
                rounds++;
            }
        }

        if (options.TransitiveReduction)
            g.TransitiveReductionVisitor(); // assemble.cpp: if(opt::bPerformTR) pGraph->visit(trVisit)

        if (options.FullAssemble)
        {
            RunSgaAssembleTail(g, options);
            return (g, rounds, identical, contained, dups);
        }

        if (options.ResolveSmallRepeatLength > 0)
        {
            int resolveRounds = 0;
            while (g.SmallRepeatResolveVisitor(options.ResolveSmallRepeatLength))
                resolveRounds++; // assemble.cpp: while (pGraph->visit(smallRepeatVisit)) ++totalSmallRepeatRounds
        }

        if (options.Simplify || options.SmoothingRounds > 0)
            g.Simplify(); // assemble.cpp: pGraph->simplify()
        if (options.SmoothingRounds > 0)
        {
            var smoothing = new StringGraphOptions { MaxBubbleDivergence = options.MaxBubbleDivergence, MaxBubbleGapDivergence = options.MaxBubbleGapDivergence, MaxBubbleIndelLength = options.MaxBubbleIndelLength };
            g.SmoothingRounds(options.SmoothingRounds, smoothing); // assemble.cpp: while (numSmooth-- > 0) pGraph->visit(smoothingVisit)
            g.Simplify();
        }

        return (g, rounds, identical, contained, dups);
    }

    /// <summary>
    /// <c>assemble()</c> of <c>sga assemble</c> after the containment rounds (<c>assemble.cpp</c>): <c>simplify</c>; <c>-x</c> rounds of <c>SGTrimVisitor(-l)</c>; <c>SGSmallRepeatResolveVisitor</c> while it modifies the graph
    /// (<c>-r</c> &gt; 0); <c>simplify</c>; <c>-b</c> rounds of <c>SGSmoothingVisitor</c> and a last <c>simplify</c> when <c>-b</c> &gt; 0; <c>renameVertices</c>.
    /// </summary>
    private static void RunSgaAssembleTail(SgaGraph g, SgaGraphOptions options)
    {
        g.Simplify();
        g.TrimRounds(options.TrimRounds, options.TrimLength);
        if (options.ResolveSmallRepeatLength > 0)
        {
            bool modified;
            do
                modified = g.SmallRepeatResolveVisitor(options.ResolveSmallRepeatLength);
            while (modified);
        }

        g.Simplify();
        if (options.SmoothingRounds > 0)
        {
            var smoothing = new StringGraphOptions { MaxBubbleDivergence = options.MaxBubbleDivergence, MaxBubbleGapDivergence = options.MaxBubbleGapDivergence, MaxBubbleIndelLength = options.MaxBubbleIndelLength };
            g.SmoothingRounds(options.SmoothingRounds, smoothing);
            g.Simplify();
        }

        if (options.RenamePrefix != null)
            g.RenameVertices(options.RenamePrefix);
    }

    /// <summary><c>SeqCoord</c> (<c>Util/SeqCoord.h</c>): an inclusive interval and the sequence length.</summary>
    private sealed class SgaCoord
    {
        public int Start, End, SeqLen;

        public SgaCoord() { Start = 0; End = -1; SeqLen = 0; }

        public SgaCoord(int s, int e, int l)
        {
            Start = s;
            End = e;
            SeqLen = l;
            if (!IsValid)
                throw new InvalidOperationException($"SGA assertion isValid() failed for interval [{s},{e}] of a sequence of length {l}.");
        }

        public SgaCoord Clone() => new() { Start = Start, End = End, SeqLen = SeqLen };
        public int Length => End - Start + 1;
        public bool IsLeftExtreme => Start == 0;
        public bool IsRightExtreme => End + 1 == SeqLen;
        public bool IsExtreme => IsLeftExtreme || IsRightExtreme;
        public bool IsContained => IsLeftExtreme && IsRightExtreme;
        public bool IsFull => Length == SeqLen;
        public bool IsEmpty => Start == 0 && End == -1;
        public bool IsValid => IsEmpty || (Start <= End && Start >= 0 && End < SeqLen);
        public int LeftDist => Start;
        public int RightDist => SeqLen - End - 1;

        public void Flip()
        {
            int tmp = SeqLen - Start - 1;
            Start = SeqLen - End - 1;
            End = tmp;
            if (Start > End)
                throw new InvalidOperationException("SGA assertion failed in SeqCoord::flip.");
        }

        /// <summary><c>SeqCoord::complement</c>: the unmatched part.</summary>
        public SgaCoord Complement()
        {
            var o = new SgaCoord { SeqLen = SeqLen };
            if (IsFull)
            {
                o.Start = 0;
                o.End = -1;
            }
            else if (IsEmpty)
            {
                o.Start = 0;
                o.End = SeqLen - 1;
            }
            else if (IsLeftExtreme)
            {
                o.Start = Math.Max(Start, End) + 1;
                o.End = o.SeqLen - 1;
            }
            else
            {
                o.Start = 0;
                o.End = Math.Min(Start, End) - 1;
            }

            return o;
        }

        public string Substring(string s) => IsEmpty ? string.Empty : s.Substring(Start, Length);
    }

    /// <summary><c>Match</c> (<c>Util/Match.cpp</c>).</summary>
    private sealed class SgaMatch
    {
        public SgaCoord C0, C1;
        public bool IsRc;
        public int NumDiff;

        public SgaMatch(SgaCoord c0, SgaCoord c1, bool isRc, int nd)
        {
            C0 = c0;
            C1 = c1;
            IsRc = isRc;
            NumDiff = nd;
        }

        public SgaMatch Clone() => new(C0.Clone(), C1.Clone(), IsRc, NumDiff);
        public SgaCoord Coord(int i) => i == 0 ? C0 : C1;
        public int MinOverlapLength => Math.Min(C0.Length, C1.Length);
        public bool IsContainment => C0.IsContained || C1.IsContained;

        public void Swap() => (C0, C1) = (C1, C0);

        private void Canonize()
        {
            if (IsRc)
                C1.Flip();
            IsRc = false;
        }

        private void Decanonize()
        {
            if (!IsRc)
                C1.Flip();
            IsRc = true;
        }

        private int CalculateTranslation()
        {
            if (!IsRc)
                return C1.Start - C0.Start;
            var f = C1.Clone();
            f.Flip();
            return f.Start - C0.Start;
        }

        /// <summary><c>Match::translate(SeqCoord)</c>: from the frame of coord[0] to coord[1].</summary>
        public SgaCoord Translate(SgaCoord c)
        {
            int t = CalculateTranslation();
            var o = new SgaCoord { SeqLen = C1.SeqLen, Start = c.Start + t, End = c.End + t };
            if (IsRc)
                o.Flip();
            return o;
        }

        /// <summary><c>Match::inverseTranslate(SeqCoord)</c>: from the frame of coord[1] to coord[0].</summary>
        public SgaCoord InverseTranslate(SgaCoord c)
        {
            int t;
            if (!IsRc)
                t = C0.Start - C1.Start;
            else
            {
                var f = C0.Clone();
                f.Flip();
                t = f.Start - C1.Start;
            }

            var o = new SgaCoord { SeqLen = C0.SeqLen, Start = c.Start + t, End = c.End + t };
            if (IsRc)
                o.Flip();
            return o;
        }

        /// <summary><c>Match::infer</c>: the match between y and z given matches x-y and x-z (coord[0] of both is x).</summary>
        public static SgaMatch Infer(SgaMatch xy, SgaMatch xz)
        {
            int s = Math.Max(xy.C0.Start, xz.C0.Start);
            int e = Math.Min(xy.C0.End, xz.C0.End);
            var ry = new SgaCoord(s, e, xy.C0.SeqLen);
            var rz = new SgaCoord(s, e, xz.C0.SeqLen);
            var ty = xy.Translate(ry);
            var tz = xz.Translate(rz);
            ty.SeqLen = xy.C1.SeqLen;
            tz.SeqLen = xz.C1.SeqLen;
            return new SgaMatch(ty, tz, xy.IsRc != xz.IsRc, -1);
        }

        public static bool DoMatchesIntersect(SgaMatch xy, SgaMatch xz) =>
            Math.Max(xy.C0.Start, xz.C0.Start) <= Math.Min(xy.C0.End, xz.C0.End);

        /// <summary><c>Match::expand</c>: extend outwards until one coordinate is left-terminal and one right-terminal.</summary>
        public void Expand()
        {
            bool flipped = false;
            if (IsRc)
            {
                flipped = true;
                Canonize();
            }

            if (!C0.IsLeftExtreme || !C1.IsLeftExtreme)
            {
                int dist = Math.Min(C0.LeftDist, C1.LeftDist);
                C0.Start -= dist;
                C1.Start -= dist;
            }

            if (!C0.IsRightExtreme || !C1.IsRightExtreme)
            {
                int dist = Math.Min(C0.RightDist, C1.RightDist);
                C0.End += dist;
                C1.End += dist;
            }

            if (flipped)
                Decanonize();
        }

        public int CountDifferences(string s1, string s2)
        {
            string m1 = C0.Substring(s1);
            string m2 = C1.Substring(s2);
            if (IsRc)
                m2 = ReverseComplement(m2);
            int d = 0;
            for (int i = 0; i < m1.Length; i++)
                if (m1[i] != m2[i])
                    d++;
            return d;
        }
    }

    /// <summary><c>Overlap</c>: two ids and a match.</summary>
    private sealed class SgaOverlap
    {
        public string Id0, Id1;
        public SgaMatch Match;

        public SgaOverlap(string id0, string id1, SgaMatch m)
        {
            Id0 = id0;
            Id1 = id1;
            Match = m;
        }

        public SgaOverlap Clone() => new(Id0, Id1, Match.Clone());
        public bool IsContainment => Match.IsContainment;
        public int OverlapLength(int idx) => Match.Coord(idx).Length;

        public void Swap()
        {
            (Id0, Id1) = (Id1, Id0);
            Match.Swap();
        }

        /// <summary><c>Overlap::getContainedIdx</c>: both contained → the lexicographically lower id is kept (index 1 returned when id[0] &lt; id[1]).</summary>
        public int ContainedIdx
        {
            get
            {
                if (Match.C0.IsContained && Match.C1.IsContained)
                    return string.CompareOrdinal(Id0, Id1) < 0 ? 1 : 0;
                return Match.C0.IsContained ? 0 : 1;
            }
        }
    }

    private enum SgColor { White, Gray, Black, Red }

    private sealed class SgaVertex
    {
        public string Id = "";
        public string Seq = "";
        public bool Contained;
        public bool SuperRepeat;
        public ushort Coverage = 1; // Vertex::m_coverage (uint16_t, initialised to 1)
        public SgColor Color = SgColor.White;
        public List<SgaEdge> Edges = new();

        public List<SgaEdge> GetEdges(bool antisense) => Edges.Where(e => e.Antisense == antisense).ToList();
    }

    private sealed class SgaEdge
    {
        public SgaVertex End = null!;
        public SgaEdge Twin = null!;
        public bool Antisense;
        public bool Reverse;
        public SgaCoord MatchCoord = null!;
        public SgColor Color = SgColor.White;

        public SgaVertex Start => Twin.End;
        public int SeqLen => Twin.MatchCoord.Complement().Length;
        public SgaDesc Desc => new(End, Antisense, Reverse);

        /// <summary><c>Edge::getLabel</c>: the sequence the end vertex adds (its unmatched part, reverse-complemented for an EC_REVERSE edge).</summary>
        public string Label
        {
            get
            {
                string label = Twin.MatchCoord.Complement().Substring(End.Seq);
                return Reverse ? ReverseComplement(label) : label;
            }
        }

        /// <summary><c>Edge::join</c>: this edge (V2 to X) takes over the start of <paramref name="edge"/> (V1 to V2).</summary>
        public void Join(SgaEdge edge)
        {
            var m12 = edge.GetMatch();
            var m23 = GetMatch();
            MatchCoord = m12.InverseTranslate(m23.C0);
            if (edge.Reverse)
            {
                Antisense = !Antisense; // Edge::flip: flipComp + flipDir
                Reverse = !Reverse;
            }

            Twin.Extend(edge.Twin);
        }

        /// <summary><c>Edge::extend</c>: this edge ends where <paramref name="edge"/> ends.</summary>
        public void Extend(SgaEdge edge)
        {
            if (edge.Reverse)
                Reverse = !Reverse;
            End = edge.End;
        }

        /// <summary><c>Edge::extendMatchFullLength</c>.</summary>
        public void ExtendMatchFullLength()
        {
            if (MatchCoord.IsLeftExtreme)
                MatchCoord.End = MatchCoord.SeqLen - 1;
            else
                MatchCoord.Start = 0;
        }

        /// <summary><c>Edge::getMatch</c>.</summary>
        public SgaMatch GetMatch() => new(MatchCoord.Clone(), Twin.MatchCoord.Clone(), Reverse, -1);

        public SgaOverlap GetOverlap() => new(Start.Id, End.Id, GetMatch());
    }

    /// <summary><c>EdgeDesc</c>: ordered by (vertex id, direction, complement).</summary>
    private readonly record struct SgaDesc(SgaVertex V, bool Antisense, bool Reverse) : IComparable<SgaDesc>
    {
        public bool TransitiveDir => Reverse ? !Antisense : Antisense;

        public int CompareTo(SgaDesc o)
        {
            int c = string.CompareOrdinal(V.Id, o.V.Id);
            if (c != 0)
                return c;
            c = Antisense.CompareTo(o.Antisense);
            return c != 0 ? c : Reverse.CompareTo(o.Reverse);
        }

        public bool SameAs(SgaDesc o) => CompareTo(o) == 0;
    }

    /// <summary>The ordered <c>std::map&lt;EdgeDesc, Overlap&gt;</c> (insert keeps the first value of a key).</summary>
    private sealed class SgaOverlapMap
    {
        public readonly SortedList<SgaDesc, SgaOverlap> Items = new();
        public void Insert(SgaDesc d, SgaOverlap o)
        {
            if (!Items.ContainsKey(d))
                Items.Add(d, o);
        }
        public int Count => Items.Count;
        public List<KeyValuePair<SgaDesc, SgaOverlap>> Snapshot() => Items.ToList();
    }

    /// <summary><c>std::priority_queue</c> with libstdc++'s <c>push_heap</c>/<c>pop_heap</c> (<see cref="LibstdcxxSort"/>: ties are ordered as in a gcc build); comp(a, b) = a before b = lower priority.</summary>
    private sealed class SgaHeap<T>
    {
        private readonly List<T> _a = new();
        private readonly Func<T, T, bool> _comp;

        public SgaHeap(Func<T, T, bool> comp) => _comp = comp;
        public int Count => _a.Count;

        public void Push(T v)
        {
            _a.Add(v);
            LibstdcxxSort.PushHeap(_a, _comp);
        }

        public T Pop()
        {
            T top = _a[0];
            LibstdcxxSort.PopHeap(_a, _comp);
            _a.RemoveAt(_a.Count - 1);
            return top;
        }
    }

    private sealed partial class SgaGraph
    {
        // Util.h: static double tolerance = 0.000001f (a float literal)
        private const double Tolerance = 0.000001f;
        private readonly SgaVertexTable _vertices;
        private readonly SgaGraphOptions _o;
        private readonly double _errorRate;
        private bool _transitiveRemoved;
        public bool HasContainment;

        public SgaGraph(SgaGraphOptions o)
        {
            _o = o;
            _vertices = new SgaVertexTable(o.HashOrder);
            _errorRate = (double)(float)o.ErrorRate;
            HasContainment = o.HasContainmentHeader ?? true; // header without CN tag: "conservatively assume containments are present"
        }

        private static bool ErrorRateAcceptable(double er, double threshold) => er - Tolerance <= threshold;

        public void AddVertex(SgaVertexInput v)
        {
            ArgumentNullException.ThrowIfNull(v);
            var vx = new SgaVertex { Id = v.Id, Seq = v.Sequence ?? string.Empty };
            if (v.SubstringContained)
            {
                vx.Contained = true;
                HasContainment = true;
            }

            if (!_vertices.TryAdd(v.Id, vx))
                throw new ArgumentException($"Duplicate vertex id '{v.Id}'.", nameof(v));
        }

        private SgaVertex? Get(string id) => _vertices.GetValueOrDefault(id);

        private static void AddEdge(SgaVertex v, SgaEdge e) => v.Edges.Add(e);

        /// <summary><c>SGAlgorithms::createEdgesFromOverlap</c> (the edges are added to the graph; nothing when the overlap is skipped).</summary>
        public void CreateEdgesFromOverlap(SgaOverlap o, bool allowContained, int maxEdges)
        {
            var pv = new[] { Get(o.Id0), Get(o.Id1) };
            if (pv[0] == null || pv[1] == null)
                return;
            bool isContainment = o.Match.IsContainment;
            if (!allowContained && isContainment)
                throw new InvalidOperationException("SGA assertion allowContained || !isContainment failed.");
            bool rc = o.Match.IsRc;
            for (int idx = 0; idx < 2; idx++)
            {
                if (!o.Match.Coord(idx).IsExtreme)
                {
                    pv[1 - idx]!.Color = SgColor.Red;
                    HasContainment = true;
                    return;
                }
            }

            if (pv[0]!.Edges.Count > maxEdges || pv[1]!.Edges.Count > maxEdges)
            {
                pv[0]!.SuperRepeat = true;
                pv[1]!.SuperRepeat = true;
                return;
            }

            if (!isContainment)
            {
                var e = new SgaEdge[2];
                for (int idx = 0; idx < 2; idx++)
                {
                    var coord = o.Match.Coord(idx);
                    e[idx] = new SgaEdge { End = pv[1 - idx]!, Antisense = coord.IsLeftExtreme, Reverse = rc, MatchCoord = coord.Clone() };
                }

                e[0].Twin = e[1];
                e[1].Twin = e[0];
                AddEdge(pv[0]!, e[0]);
                AddEdge(pv[1]!, e[1]);
                return;
            }

            var ec = new SgaEdge[4];
            for (int idx = 0; idx < 2; idx++)
            {
                var coord = o.Match.Coord(idx);
                ec[idx] = new SgaEdge { End = pv[1 - idx]!, Antisense = false, Reverse = rc, MatchCoord = coord.Clone() };
                ec[idx + 2] = new SgaEdge { End = pv[1 - idx]!, Antisense = true, Reverse = rc, MatchCoord = coord.Clone() };
            }

            ec[0].Twin = ec[1];
            ec[1].Twin = ec[0];
            ec[2].Twin = ec[3];
            ec[3].Twin = ec[2];
            AddEdge(pv[0]!, ec[0]);
            AddEdge(pv[0]!, ec[2]);
            AddEdge(pv[1]!, ec[1]);
            AddEdge(pv[1]!, ec[3]);
            // updateContainFlags(pGraph, pVerts[0], pEdges[0]->getDesc(), o)
            if (o.ContainedIdx == 0)
                pv[0]!.Contained = true;
            else
                pv[1]!.Contained = true;
            HasContainment = true;
            return;
        }

        public void SuperRepeatVisitor()
        {
            foreach (var v in _vertices.Values().ToList())
                if (v.SuperRepeat)
                    DeleteEdges(v);
        }

        private static void RemoveEdge(SgaVertex v, SgaEdge e)
        {
            int i = v.Edges.IndexOf(e);
            if (i < 0)
                throw new InvalidOperationException("SGA assertion iter != m_edges.end() failed.");
            v.Edges.RemoveAt(i);
        }

        /// <summary><c>Vertex::deleteEdges</c>: every edge and its twin.</summary>
        private static void DeleteEdges(SgaVertex v)
        {
            foreach (var e in v.Edges)
                RemoveEdge(e.End, e.Twin);
            v.Edges.Clear();
        }

        private static void SortByLength(SgaVertex v) =>
            LibstdcxxSort.Sort(v.Edges, (a, b) => a.SeqLen < b.SeqLen);

        private void SetColors(SgColor c)
        {
            foreach (var v in _vertices.Values())
            {
                v.Color = c;
                foreach (var e in v.Edges)
                    e.Color = c;
            }
        }

        /// <summary><c>SGDuplicateVisitor</c>: <c>Vertex::markDuplicateEdges</c> then <c>sweepEdges(GC_RED)</c>.</summary>
        public int DuplicateVisitor()
        {
            SetColors(SgColor.White);
            bool has = false;
            foreach (var v in _vertices.Values())
            {
                SortByLength(v);
                foreach (bool dir in new[] { false, true })
                {
                    foreach (var e in v.Edges)
                    {
                        if (e.Antisense != dir)
                            continue;
                        if (e.End.Color == SgColor.Black)
                        {
                            e.Twin.Color = SgColor.Red;
                            e.Color = SgColor.Red;
                        }
                        else
                        {
                            e.End.Color = SgColor.Black;
                        }
                    }

                    foreach (var e in v.Edges)
                        e.End.Color = SgColor.White;
                    has = true;
                }
            }

            int removed = 0;
            if (has)
            {
                foreach (var v in _vertices.Values())
                    removed += v.Edges.RemoveAll(e => e.Color == SgColor.Red);
            }

            return removed;
        }

        /// <summary><c>Bigraph::sweepVertices(GC_BLACK)</c>.</summary>
        private int SweepVertices()
        {
            int n = 0;
            foreach (var v in _vertices.Values().ToList())
            {
                if (v.Color != SgColor.Black)
                    continue;
                DeleteEdges(v);
                _vertices.Remove(v.Id);
                n++;
            }

            return n;
        }

        /// <summary>
        /// <c>SGTransitiveReductionVisitor</c> (SGVisitors.cpp; Myers 2005): previsit sorts every adjacency list by edge length (<c>sortVertexAdjListsByLen</c>); per vertex and direction the neighbours are marked,
        /// those reached through a neighbour within the longest edge + <c>FUZZ</c> (10), or by a neighbour's shortest edge or an edge shorter than <c>FUZZ</c>, are transitive; postvisit sweeps those edges and their twins
        /// and clears the transitive flag. Containments must have been removed first (SGA asserts).
        /// </summary>
        public void TransitiveReductionVisitor()
        {
            if (HasContainment)
                throw new InvalidOperationException("SGA assertion !pGraph->hasContainment() failed in SGTransitiveReductionVisitor: remove the contained reads first.");
            const int Fuzz = 10;
            SetColors(SgColor.White);
            foreach (var v in _vertices.Values())
                SortByLength(v);
            foreach (var v in _vertices.Values())
            {
                foreach (bool dir in new[] { false, true })
                {
                    var edges = v.GetEdges(dir);
                    if (edges.Count == 0)
                        continue;
                    foreach (var vw in edges)
                        vw.End.Color = SgColor.Gray;
                    int longest = edges[^1].SeqLen + Fuzz;
                    foreach (var vw in edges) // stage 1
                    {
                        if (vw.End.Color != SgColor.Gray)
                            continue;
                        foreach (var wx in vw.End.GetEdges(!vw.Twin.Antisense))
                        {
                            if (vw.SeqLen + wx.SeqLen > longest)
                                break;
                            if (wx.End.Color == SgColor.Gray)
                                wx.End.Color = SgColor.Black;
                        }
                    }

                    foreach (var vw in edges) // stage 2
                    {
                        var wEdges = vw.End.GetEdges(!vw.Twin.Antisense);
                        for (int j = 0; j < wEdges.Count; j++)
                        {
                            if (wEdges[j].SeqLen >= Fuzz && j != 0)
                                break;
                            if (wEdges[j].End.Color == SgColor.Gray)
                                wEdges[j].End.Color = SgColor.Black;
                        }
                    }

                    foreach (var vw in edges)
                    {
                        if (vw.End.Color == SgColor.Black)
                            vw.Color = vw.Twin.Color = SgColor.Black;
                        vw.End.Color = SgColor.White;
                    }
                }
            }

            foreach (var v in _vertices.Values())
                v.Edges.RemoveAll(e => e.Color == SgColor.Black);
            _transitiveRemoved = true; // pGraph->setTransitiveFlag(false)
        }

        /// <summary><c>SGIdenticalRemoveVisitor</c>.</summary>
        public int IdenticalVisitor()
        {
            SetColors(SgColor.White);
            int count = 0;
            foreach (var v in _vertices.Values().ToList())
            {
                if (!v.Contained)
                    continue;
                foreach (var e in v.Edges.ToList())
                {
                    var other = e.End;
                    if (v.Seq.Length != other.Seq.Length)
                        continue;
                    var ovr = e.GetOverlap();
                    if (!ovr.IsContainment || ovr.ContainedIdx != 0)
                        continue;
                    if (string.Equals(v.Seq, other.Seq, StringComparison.Ordinal))
                    {
                        v.Color = SgColor.Black;
                        count++;
                        break;
                    }
                }
            }

            SweepVertices();
            return count;
        }

        /// <summary><c>SGContainRemoveVisitor</c>: one round; returns the number of vertices removed.</summary>
        public int ContainRemoveVisitor()
        {
            SetColors(SgColor.White);
            HasContainment = false;
            foreach (var v in _vertices.Values().ToList())
            {
                if (!v.Contained)
                    continue;
                var neighbours = v.Edges.ToList();
                if (!_o.HasTransitive && !_o.ExactMode)
                {
                    LibstdcxxSort.Sort(neighbours, (a, b) => a.SeqLen < b.SeqLen);
                    foreach (var ne in neighbours)
                        RemodelVertexForExcision(ne.End, ne.Twin);
                }

                foreach (var ne in neighbours)
                {
                    RemoveEdge(ne.End, ne.Twin);
                    RemoveEdge(v, ne);
                }

                v.Color = SgColor.Black;
            }

            return SweepVertices();
        }

        // --- SGAlgorithms ------------------------------------------------------------------------------------------

        private void RemodelVertexForExcision(SgaVertex x, SgaEdge deleteEdge)
        {
            if (deleteEdge.GetOverlap().IsContainment)
                return;
            var addMap = ComputeRequiredOverlaps(x, deleteEdge, _errorRate, _o.MinOverlap);
            foreach (var kv in addMap.Snapshot())
                CreateEdgesFromOverlap(kv.Value, false, int.MaxValue);
        }

        private static SgaOverlap InferTransitiveOverlap(SgaOverlap xy, SgaOverlap yz)
        {
            var yx = xy.Match.Clone();
            yx.Swap();
            var mxz = SgaMatch.Infer(yx, yz.Match.Clone());
            mxz.Expand();
            return new SgaOverlap(xy.Id0, yz.Id1, mxz);
        }

        private static double CalcErrorRate(SgaVertex x, SgaVertex y, SgaOverlap xy) =>
            (double)xy.Match.CountDifferences(x.Seq, y.Seq) / xy.Match.MinOverlapLength;

        private static bool IsOverlapTransitive(SgaVertex y, SgaVertex z, SgaOverlap xy, SgaOverlap xz, double maxER, int minOverlap)
        {
            var yx = xy.Clone();
            yx.Swap();
            var yzO = InferTransitiveOverlap(yx, xz);
            if (yzO.Match.IsContainment)
                return false;
            if (yzO.OverlapLength(0) < minOverlap)
                return false;
            return ErrorRateAcceptable(CalcErrorRate(y, z, yzO), maxER);
        }

        private static SgaDesc OverlapToEdgeDesc(SgaVertex y, SgaOverlap xy) =>
            new(y, xy.Match.C0.IsLeftExtreme, xy.Match.IsRc);

        private static bool HasTransitiveOverlap(SgaOverlap xy, SgaOverlap yz)
        {
            var yx = xy.Match.Clone();
            yx.Swap();
            return SgaMatch.DoMatchesIntersect(yx, yz.Match);
        }

        /// <summary><c>partitionTransitiveOverlaps</c> (the transitive ones are dropped: <c>pTransitive == NULL</c>).</summary>
        private static void PartitionTransitiveOverlaps(SgaOverlapMap map, double maxER, int minLength)
        {
            var queue = new SgaHeap<KeyValuePair<SgaDesc, SgaOverlap>>((a, b) => a.Value.Match.C0.Length < b.Value.Match.C0.Length);
            foreach (var kv in map.Snapshot())
                queue.Push(kv);
            while (queue.Count > 0)
            {
                var (edXY, ovrXY) = queue.Pop();
                foreach (var kv in map.Snapshot())
                {
                    var (edXZ, ovrXZ) = kv;
                    bool move = false;
                    if (!edXZ.SameAs(edXY) && edXY.Antisense == edXZ.Antisense && ovrXY.OverlapLength(0) > ovrXZ.OverlapLength(0))
                        move = IsOverlapTransitive(edXY.V, edXZ.V, ovrXY, ovrXZ, maxER, minLength);
                    if (move)
                        map.Items.Remove(edXZ);
                }
            }
        }

        private static void RemoveSubmaximalOverlaps(SgaOverlapMap map)
        {
            var queue = new SgaHeap<KeyValuePair<SgaDesc, SgaOverlap>>((a, b) => a.Value.Match.C0.Length < b.Value.Match.C0.Length);
            foreach (var kv in map.Snapshot())
                queue.Push(kv);
            map.Items.Clear();
            var seen = new HashSet<string>(StringComparer.Ordinal);
            while (queue.Count > 0)
            {
                var kv = queue.Pop();
                if (seen.Add(kv.Key.V.Id))
                    map.Insert(kv.Key, kv.Value);
            }
        }

        // --- RemovalAlgorithm --------------------------------------------------------------------------------------

        private static SgaOverlapMap ComputeRequiredOverlaps(SgaVertex x, SgaEdge removalEdge, double maxER, int minLength)
        {
            if (removalEdge.GetOverlap().IsContainment)
                throw new InvalidOperationException("SGA assertion !pRemovalEdge->getOverlap().isContainment() failed.");
            var outMap = new SgaOverlapMap();
            FindPotentialOverlaps(x, removalEdge, maxER, minLength, outMap);
            EliminateReachableEdges(x, removalEdge, maxER, minLength, outMap);
            return outMap;
        }

        private static void FindPotentialOverlaps(SgaVertex x, SgaEdge removalEdge, double maxER, int minLength, SgaOverlapMap outMap)
        {
            var queue = new Queue<(SgaDesc Ed, SgaOverlap Ovr)>();
            var y = removalEdge.End;
            var ovrXY = removalEdge.GetOverlap();
            var edXY = removalEdge.Desc;
            var visited = new SortedSet<SgaDesc>();
            bool dirY = !removalEdge.Twin.Antisense;
            EnqueueEdges(y, dirY, ovrXY, minLength, queue, visited);
            while (queue.Count > 0)
            {
                var (edXZ, ovrXZ) = queue.Dequeue();
                var z = edXZ.V;
                int overlapLen = ovrXZ.OverlapLength(0);
                if (ReferenceEquals(z, x))
                    continue;
                if (overlapLen >= minLength)
                {
                    double er = CalcErrorRate(x, z, ovrXZ);
                    if (ErrorRateAcceptable(er, maxER))
                        outMap.Insert(edXZ, ovrXZ);
                    else
                        EnqueueEdges(z, edXZ.TransitiveDir, ovrXZ, minLength, queue, visited);
                }
            }

            _ = edXY;
            RemoveSubmaximalOverlaps(outMap);
        }

        private static void EliminateReachableEdges(SgaVertex vertex, SgaEdge removalEdge, double maxER, int minLength, SgaOverlapMap outMap)
        {
            PartitionTransitiveOverlaps(outMap, maxER, minLength);
            int shortest = -1;
            foreach (var kv in outMap.Items)
            {
                int cur = kv.Value.OverlapLength(0);
                if (shortest == -1 || cur < shortest)
                    shortest = cur;
            }

            var visited = new SortedSet<SgaDesc>();
            var queue = new Queue<(SgaDesc Ed, SgaOverlap Ovr)>();
            bool dirX = removalEdge.Antisense;
            foreach (var edge in vertex.GetEdges(dirX))
            {
                if (ReferenceEquals(edge, removalEdge))
                    continue;
                var ed = edge.Desc;
                var ovr = edge.GetOverlap();
                if (ovr.OverlapLength(0) >= shortest && !ovr.IsContainment)
                {
                    queue.Enqueue((ed, ovr));
                    visited.Add(ed);
                }
            }

            while (queue.Count > 0)
            {
                if (outMap.Count == 0)
                    return;
                var (edXY, ovrXY) = queue.Dequeue();
                foreach (var kv in outMap.Snapshot())
                {
                    var (edXZ, ovrXZ) = kv;
                    bool eliminate = false;
                    if (ovrXY.OverlapLength(0) >= ovrXZ.OverlapLength(0))
                        eliminate = ReferenceEquals(edXY.V, edXZ.V) || IsOverlapTransitive(edXY.V, edXZ.V, ovrXY, ovrXZ, maxER, minLength);
                    if (eliminate)
                        outMap.Items.Remove(edXZ);
                }

                if (outMap.Count > 0)
                    EnqueueEdges(edXY.V, edXY.TransitiveDir, ovrXY, shortest, queue, visited);
            }
        }

        private static void EnqueueEdges(
            SgaVertex y, bool dirY, SgaOverlap ovrXY, int minOverlap, Queue<(SgaDesc, SgaOverlap)> outQueue, SortedSet<SgaDesc> seen)
        {
            foreach (var edge in y.GetEdges(dirY))
            {
                var z = edge.End;
                var ovrYZ = edge.GetOverlap();
                if (!ovrYZ.IsContainment && HasTransitiveOverlap(ovrXY, ovrYZ))
                {
                    var ovrXZ = InferTransitiveOverlap(ovrXY, ovrYZ);
                    var edXZ = OverlapToEdgeDesc(z, ovrXZ);
                    if (!seen.Contains(edXZ) && ovrXZ.OverlapLength(0) >= minOverlap)
                    {
                        outQueue.Enqueue((edXZ, ovrXZ));
                        seen.Add(edXZ);
                    }
                }
            }
        }

        /// <summary>
        /// <c>Bigraph::writeASQG</c>: header <c>HT VN:i:1 ER:f: OL:i: CN:i: TE:i:</c> (the tags SGA sets), one <c>VT id seq</c> per vertex in id order, then per vertex in id order the
        /// <c>ED</c> records of its edges in adjacency order: only the canonical direction (<c>id[0] &lt;= id[1]</c>), a containment once (the sense edge). Fields are tab separated, the
        /// overlap is <c>id1 id2 s1 e1 l1 s2 e2 l2 isReverse -1</c> (<c>Edge::getMatch</c> carries no difference count).
        /// </summary>
        public string WriteAsqg()
        {
            var sb = new System.Text.StringBuilder();
            sb.Append("HT\tVN:i:1\tER:f:").Append(FormatCFloat((float)_o.ErrorRate)).Append("\tOL:i:").Append(_o.MinOverlap)
              .Append("\tCN:i:").Append(HasContainment ? 1 : 0).Append("\tTE:i:").Append(_o.HasTransitive && !_transitiveRemoved ? 1 : 0).Append('\n');
            foreach (var v in _vertices.Values())
                sb.Append("VT\t").Append(v.Id).Append('\t').Append(v.Seq).Append('\n');
            foreach (var v in _vertices.Values())
            {
                foreach (var e in v.Edges)
                {
                    var ovr = e.GetOverlap();
                    if (string.CompareOrdinal(ovr.Id0, ovr.Id1) > 0)
                        continue;
                    if (ovr.IsContainment && e.Antisense)
                        continue;
                    var m = ovr.Match;
                    sb.Append("ED\t").Append(ovr.Id0).Append(' ').Append(ovr.Id1).Append(' ')
                      .Append(m.C0.Start).Append(' ').Append(m.C0.End).Append(' ').Append(m.C0.SeqLen).Append(' ')
                      .Append(m.C1.Start).Append(' ').Append(m.C1.End).Append(' ').Append(m.C1.SeqLen).Append(' ')
                      .Append(m.IsRc ? 1 : 0).Append(' ').Append(-1).Append('\n');
                }
            }

            return sb.ToString();
        }

        /// <summary>One round of <c>SGTrimVisitor</c>: islands and vertices without an edge in one direction shorter than <paramref name="minLength"/> are marked and swept.</summary>
        public void TrimVisitor(int minLength)
        {
            SetColors(SgColor.White);
            foreach (var v in _vertices.Values())
            {
                if (v.Edges.Count == 0)
                {
                    if (v.Seq.Length < minLength)
                        v.Color = SgColor.Black;
                    continue;
                }

                foreach (bool dir in new[] { false, true })
                    if (v.Seq.Length < minLength && !v.Edges.Any(e => e.Antisense == dir))
                        v.Color = SgColor.Black;
            }

            foreach (var v in _vertices.Values())
                if (v.Color == SgColor.Black) TipReads += v.Coverage;
            SweepVertices();
        }

        /// <summary><c>-x</c> trim rounds; a round that removes no vertex leaves the graph unchanged, so the remaining rounds are skipped.</summary>
        public void TrimRounds(int rounds, int minLength)
        {
            for (int round = 0; round < rounds; round++)
            {
                int before = _vertices.Count;
                TrimVisitor(minLength);
                if (_vertices.Count == before) break;
            }
        }

        /// <summary><c>-b</c> smoothing rounds; a round that removes no vertex and writes no variant is a fixed point, so the remaining rounds are skipped.</summary>
        public void SmoothingRounds(int rounds, StringGraphOptions opt)
        {
            for (int round = 0; round < rounds; round++)
            {
                int before = _vertices.Count, variants = Variants.Length;
                SmoothingVisitor(opt);
                if (_vertices.Count == before && Variants.Length == variants) break;
            }
        }

        /// <summary><c>Bigraph::renameVertices</c>.</summary>
        public void RenameVertices(string prefix) => _vertices.Rename(prefix);

        /// <summary>The vertices in iteration order with their sequence and coverage (what <c>SGFastaVisitor</c> writes).</summary>
        public List<(string Id, string Seq, int Coverage)> Contigs() => _vertices.Values().Select(v => (v.Id, v.Seq, (int)v.Coverage)).ToList();

        /// <summary>
        /// <c>SGSmallRepeatResolveVisitor</c> (SGVisitors.cpp): per vertex and direction with 2-10 edges, the shortest edge X-&gt;Y is deleted together with its twin when Y has a longer
        /// edge in the twin's direction than Y-&gt;X (Y with at most 10 edges there) and both length gaps (X's longest minus X-&gt;Y, Y's longest other minus Y-&gt;X) exceed <paramref name="minDiff"/>.
        /// Edge lists are taken as they stand ("already sorted": longest overlap first). <c>postvisit</c> sweeps red edges.
        /// </summary>
        public bool SmallRepeatResolveVisitor(int minDiff)
        {
            const int MaxEdges = 10;
            bool modified = false;
            foreach (var x in _vertices.Values().ToList())
            {
                bool changed = false;
                foreach (bool dir in new[] { false, true })
                {
                    var xEdges = x.GetEdges(dir);
                    if (xEdges.Count < 2 || xEdges.Count > MaxEdges)
                        continue;
                    var xy = xEdges[^1];
                    int xyLen = xy.MatchCoord.Length;
                    int xLongest = xEdges[0].MatchCoord.Length;
                    if (xyLen == xLongest)
                        continue;
                    var yx = xy.Twin;
                    var y = xy.End;
                    var yEdges = y.GetEdges(yx.Antisense);
                    if (yEdges.Count > MaxEdges)
                        continue;
                    int yxLen = yx.MatchCoord.Length;
                    int yLongest = 0;
                    foreach (var yz in yEdges)
                    {
                        if (ReferenceEquals(yz, yx))
                            continue;
                        int len = yz.MatchCoord.Length;
                        if (len > yLongest)
                            yLongest = len;
                    }

                    if (yLongest > yxLen && xLongest - xyLen > minDiff && yLongest - yxLen > minDiff)
                    {
                        RemoveEdge(x, xy);
                        RemoveEdge(y, yx);
                        changed = true;
                    }
                }

                modified = changed || modified;
            }

            foreach (var v in _vertices.Values())
                v.Edges.RemoveAll(e => e.Color == SgColor.Red);
            return modified;
        }

        /// <summary><c>Vertex::merge(Edge*)</c>: append (sense) or prepend (antisense) the label of the end vertex, add its coverage and move the match coordinates.</summary>
        private static void MergeVertexData(SgaVertex v, SgaEdge edge)
        {
            var twin = edge.Twin;
            string label = edge.Label;
            int labelLen = label.Length;
            edge.MatchCoord.SeqLen = v.Seq.Length + labelLen; // updateSeqLen
            bool prepend = false;
            if (!edge.Antisense)
                v.Seq += label;
            else
            {
                v.Seq = label + v.Seq;
                prepend = true;
            }

            v.Coverage = unchecked((ushort)(v.Coverage + edge.End.Coverage));
            edge.MatchCoord.End += labelLen; // extendMatch
            twin.ExtendMatchFullLength();
            int newLen = v.Seq.Length;
            foreach (var e in v.Edges)
            {
                e.MatchCoord.SeqLen = newLen;
                if (prepend && !e.Antisense && !ReferenceEquals(e, edge))
                {
                    e.MatchCoord.Start += labelLen; // offsetMatch
                    e.MatchCoord.End += labelLen;
                }
            }
        }

        /// <summary><c>Bigraph::merge(Vertex*, Edge*)</c>: merge the end vertex of <paramref name="edge"/> into <paramref name="v1"/>.</summary>
        private void Merge(SgaVertex v1, SgaEdge edge)
        {
            var v2 = edge.End;
            MergeVertexData(v1, edge);
            var twin = edge.Twin;
            foreach (var t in v2.GetEdges(!twin.Antisense))
            {
                v2.Edges.Remove(t);
                t.Join(edge);
                v1.Edges.Add(t);
            }

            v1.Edges.Remove(edge);
            v2.Edges.Remove(twin);
            _vertices.Remove(v2.Id);
        }

        /// <summary><c>Bigraph::simplify()</c>: sense direction, then antisense; the containment flag must be clear.</summary>
        public void Simplify()
        {
            if (HasContainment)
                throw new InvalidOperationException("SGA assertion !hasContainment() failed in Bigraph::simplify: remove the contained reads first.");
            Simplify(false);
            Simplify(true);
        }

        /// <summary><c>Bigraph::simplify(EdgeDir)</c>: repeat while a vertex with a single non-self edge in the direction whose end vertex has a single edge back can be merged (vertices in id order).</summary>
        private void Simplify(bool antisense)
        {
            bool changed = true;
            while (changed)
            {
                changed = false;
                foreach (string id in _vertices.Keys().ToList())
                {
                    if (!_vertices.TryGetValue(id, out var v))
                        continue; // erased by an earlier merge (std::map iteration skips it)
                    var edges = v.GetEdges(antisense);
                    if (edges.Count == 1 && !ReferenceEquals(edges[0].Start, edges[0].End))
                    {
                        var single = edges[0];
                        if (single.End.GetEdges(single.Twin.Antisense).Count == 1)
                        {
                            Merge(v, single);
                            changed = true;
                        }
                    }
                }
            }
        }

        public int SimpleBubbles, ComplexBubbles, TipReads, BubbleReads;

        /// <summary>The <c>-variants.fa</c> of the <c>SGSmoothingVisitor</c> object (shared by all rounds).</summary>
        public readonly SgaVariantLog Variants = new();

        /// <summary>
        /// <c>SGSmoothingVisitor</c> (previsit: all white; <c>visit</c> per vertex in id order; postvisit: <c>sweepVertices(GC_RED)</c>). The walk search, the variant checks and the choice of the kept walk are
        /// <see cref="SmoothVertex"/> / <see cref="FindVariantWalks"/> of the compact graph, run on this graph's vertices as oriented nodes (sense edges leave the forward node, antisense edges the reverse node; adjacency order kept), so
        /// there is one implementation of the search; the red vertices and their edges are then deleted here (<c>removeConnectedVertex</c>).
        /// </summary>
        public void SmoothingVisitor(StringGraphOptions opt)
        {
            var vs = _vertices.Values().ToList();
            var index = new Dictionary<SgaVertex, int>();
            for (int i = 0; i < vs.Count; i++)
                index[vs[i]] = i;
            var seq = new string[2 * vs.Count];
            var cov = new long[vs.Count];
            var outs = new List<CEdge>[2 * vs.Count];
            for (int i = 0; i < vs.Count; i++)
            {
                seq[2 * i] = vs[i].Seq;
                seq[2 * i + 1] = ReverseComplement(vs[i].Seq);
                cov[i] = vs[i].Coverage;
                outs[2 * i] = new List<CEdge>();
                outs[2 * i + 1] = new List<CEdge>();
            }

            for (int i = 0; i < vs.Count; i++)
            {
                foreach (var e in vs[i].Edges)
                {
                    int from = 2 * i + (e.Antisense ? 1 : 0);
                    int to = 2 * index[e.End] + (e.Antisense ^ e.Reverse ? 1 : 0);
                    outs[from].Add(new CEdge(from, to, e.SeqLen, e.MatchCoord.Length, e.Twin.MatchCoord.Length, from, to));
                }
            }

            var graph = CompactGraph.FromUnits(seq, cov, outs);
            var red = new bool[vs.Count];
            int simple = 0, complex = 0;
            for (int u = 0; u < vs.Count; u++)
                SmoothVertex(graph, u, opt, red, ref simple, ref complex, Variants);
            for (int u = 0; u < vs.Count; u++)
            {
                if (!red[u])
                    continue;
                BubbleReads += vs[u].Coverage;
                foreach (var e in vs[u].Edges.ToList())
                    e.End.Edges.Remove(e.Twin);
                vs[u].Edges.Clear();
                _vertices.Remove(vs[u].Id);
            }

            SimpleBubbles += simple;
            ComplexBubbles += complex;
        }

        public SgaGraphResult ToResult(int rounds, int identical, int contained, int dups) =>
            new(_vertices.Values().Select(v => new SgaVertexRecord(v.Id, v.Contained,
                v.Edges.Select(e => new SgaEdgeRecord(e.End.Id, e.Antisense, e.Reverse, e.MatchCoord.Start, e.MatchCoord.End, e.MatchCoord.SeqLen)).ToList(), v.Seq, v.Coverage)).ToList(),
                HasContainment, rounds, identical, contained, dups, SimpleBubbles, ComplexBubbles, Variants.Text, TipReads, BubbleReads);
    }

    #endregion
}
