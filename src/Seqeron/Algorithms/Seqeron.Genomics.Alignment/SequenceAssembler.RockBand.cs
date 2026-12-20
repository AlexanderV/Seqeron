namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region Long-read repeat resolution (Velvet Rock Band)

    /// <summary>
    /// Resolves repeats of the de Bruijn graph with long reads after Velvet's <b>Rock Band</b> (Zerbino and Birney 2008; Velvet 1.2.10
    /// <c>readCoherentGraph.c</c> <c>readCoherentGraph</c>, <c>trimLongReadTips</c>, <c>uniqueNodesConnect</c>, <c>bypass</c>, <c>updateMembers</c>,
    /// <c>admitGroupies</c>, <c>goesToNode</c>, <c>isUniqueSolexa</c>; <c>run2.c</c> pipeline order; <c>passageMarker.c</c> marker semantics, opened as text).
    /// Opt-in: <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?)"/> is unchanged.
    /// <list type="number">
    /// <item><description><b>Nodes</b>: unitigs of the double-stranded k-mer graph of <paramref name="reads"/> and <paramref name="longReads"/> (both feed the graph and its coverage, as with <c>velveth -short … -long …</c>); node length = number of k-mers.</description></item>
    /// <item><description><b>Unique nodes</b> (<c>isUniqueSolexa</c>): length &gt; 50 and <c>ln2/2 + L/(2E)·(E² − d²/2) &gt; 5</c> (<c>E</c> = <paramref name="expectedCoverage"/>, Velvet <c>-exp_cov</c>).</description></item>
    /// <item><description><b>Read tracking</b>: every long read is a chain of passage markers (node, first/last k-mer in the read, start offset and finish offset inside the node), each with a twin on the reverse-complement chain.</description></item>
    /// <item><description><b>Tip trimming</b> (<c>trimLongReadTips</c>): the leading and trailing parts of every long-read path that lie on non-unique nodes are removed.</description></item>
    /// <item><description><b>Coherent paths</b> (<c>uniqueNodesConnect</c>): from a unique node, every long read leaving it (finish offset ≤ 2k) is followed to the first unique node it reaches (start offset ≤ 2k); the reached node must be supported by ≥ <paramref name="longMultCutoff"/> reads (<c>-long_mult_cutoff</c>), be the only such node, differ from the node and its twin, and the reverse direction from it must be reciprocal; otherwise the node (or the destination) is demoted to non-unique.</description></item>
    /// <item><description><b>Expansion</b> (<c>bypass</c>, <c>updateMembers</c>, <c>admitGroupies</c>): the path of the first supporting read is absorbed into the start node (non-unique nodes contribute the read's own bases, the unique destination its sequence and coverage), the markers of other reads are merged, advanced or offset, the destination's markers move to the new node and the destination is destroyed; repeated to convergence over all unique nodes and their twins; then 1-1 chains are concatenated (<c>concatenateGraph</c>).</description></item>
    /// </list>
    /// <para>The pre-Rock-Band cleaning of <c>run2.c</c> (<c>removeLowLongCoverageNodesAndDenounceDubiousReads</c> / <c>-long_cov_cutoff</c>, <c>clipTipsHard</c>, <c>correctGraph</c>) and the short-read start annotations (<c>adjustShortReads</c>, <c>concatenateReadStarts</c>) have landed (F563, F730, F731; see <c>VelvetGraph</c> read starts). <b>Not modelled</b> by this older unitig-string model (the opt-in <c>velvetGraph: true</c> route, F954-F957, runs <c>readCoherentGraph.c</c> on <see cref="VelvetGraph"/> with Velvet's own node, arc and marker objects, does not count long reads into the coverage and equals the real <c>velvetg</c> on 60 assemblies): the reference category (<c>-reference</c>, open in both routes), the explicit arc objects (arcs are the (k−1)-overlaps of the node sequences), the marker order produced by Velvet's roadmap annotation (here: reads in input order, newest marker first, as <c>insertPassageMarker</c> prepends) and the unimplemented consensus (marked as to-do in the source) of the aligned long reads (the first supporting read's bases are used). The destination markers' start offset is shifted by the full length of the extended node exactly as <c>admitGroupies</c> does (<c>incrementFinishOffset(getTwinMarker(marker), getNodeLength(bypass))</c>).</para>
    /// </summary>
    /// <param name="reads">Short reads (non-ACGT folded to A).</param>
    /// <param name="longReads">Long reads that are tracked along the graph.</param>
    /// <param name="k">k-mer size (≥ 2; odd recommended).</param>
    /// <param name="expectedCoverage">Velvet <c>-exp_cov</c> (k-mer coverage of unique regions, &gt; 0); <c>null</c> = <c>-exp_cov auto</c> (<c>estimated_cov</c>; Velvet node graph only).</param>
    /// <param name="longMultCutoff">Velvet <c>-long_mult_cutoff</c> (default 2): minimum number of long reads required to merge two nodes.</param>
    /// <param name="minContigLength">Contigs shorter than this are dropped (default 0 = all nodes).</param>
    /// <param name="velvetGraph">Opt-in (default false = the unitig-string model below): run Rock Band on Velvet's node graph with long-read passage markers (<see cref="VelvetReadCoherent"/>, <c>readCoherentGraph.c</c> on <see cref="VelvetGraph"/>), as <c>velvetg</c> does: long reads are not counted into the coverage (<c>threadSequenceThroughGraph</c>), the pre-cleaning (Tour Bus, <c>-cov_cutoff</c>, <c>-long_cov_cutoff</c>, <c>clipTipsHard</c>) runs on the marker graph, and the single Pebble round of <c>run2.c</c> follows (<see cref="ResolveRepeatsWithLibraries"/>). Needs an odd k (or <paramref name="velvethHashLength"/>); pass <paramref name="cleanGraph"/> = true for the whole of <c>velvetg</c>.</param>
    /// <param name="autoCoverageCutoff">Velvet <c>-cov_cutoff auto</c> (node graph only); note that <c>-exp_cov auto</c> without <c>-cov_cutoff</c> sets it as well (<c>run2.c</c>).</param>
    /// <param name="coverageMask">Velvet <c>-coverage_mask</c> (node graph only; 0 = off): regions covered by fewer reads are lower case, long-read markers count (<see cref="VelvetCoverageMask"/>).</param>
    /// <param name="velvethHashLength">Opt-in <c>velveth</c> hash length (<see cref="VelvethHashLength"/>; node graph only).</param>
    /// <returns>Contigs (strand-canonical, longest first).</returns>
    public static IReadOnlyList<string> ResolveRepeatsWithLongReads(
        IReadOnlyList<string> reads, IReadOnlyList<string> longReads, int k, double? expectedCoverage,
        int longMultCutoff = 2, int minContigLength = 0, double longCoverageCutoff = -1, double coverageCutoff = 0, bool cleanGraph = false,
        bool velvetGraph = false, bool autoCoverageCutoff = false, int coverageMask = 0, bool velvethHashLength = false)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(longReads);
        if (velvetGraph)
        {
            // the faithful model: Velvet's node graph with long-read passage markers (R10-WP16: readCoherentGraph.c on VelvetGraph; Pebble's single-read round follows as in run2.c)
            return ResolveRepeatsWithLibraries(reads, [], k, expectedCoverage, 5, 0.1, minContigLength, true, true, cleanGraph, coverageCutoff, true, true,
                autoCoverageCutoff, coverageMask, velvethHashLength, longReads, longMultCutoff, longCoverageCutoff);
        }

        ValidateDeBruijnK(k);
        if (expectedCoverage is not { } exp)
            throw new ArgumentException("-exp_cov auto needs Velvet's node graph (velvetGraph: true); the older model needs a number.", nameof(expectedCoverage));
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(exp);
        ArgumentOutOfRangeException.ThrowIfNegative(longMultCutoff);
        ArgumentOutOfRangeException.ThrowIfNegative(minContigLength);
        if (double.IsNaN(coverageCutoff) || coverageCutoff < 0 || double.IsNaN(longCoverageCutoff))
            throw new ArgumentOutOfRangeException(nameof(coverageCutoff), coverageCutoff, "The coverage cut-offs must be numbers (-cov_cutoff >= 0; -long_cov_cutoff < 0 = off).");

        var shortFolded = reads.Select(r => r == null ? string.Empty : FoldToAcgt(r)).ToList();
        var longFolded = longReads.Select(r => r == null ? string.Empty : FoldToAcgt(r)).ToList();
        return new RockBandGraph(shortFolded, longFolded, k, exp, longMultCutoff, longCoverageCutoff, coverageCutoff, cleanGraph).Run(minContigLength);
    }

    /// <summary>Velvet passage marker (<c>passageMarker.c</c>): a long read's stay in one node, paired with its twin on the reverse-complement chain.</summary>
    private sealed class RbMarker
    {
        public RbMarker Twin = null!;
        public RbMarker? Next;   // nextInSequence
        public int Node;         // signed node id
        public int Seq;          // signed read id (1-based)
        public long Start;       // PassageMarker.start; finish = Twin.Start (descending for Seq &lt; 0)
        public long FinishOffset;// StartOffset == Twin.FinishOffset
        public bool Alive = true;
        public long StartOffset => Twin.FinishOffset;
        public long Length => Seq > 0 ? Twin.Start - Start : Start - Twin.Start;
    }

    /// <summary>Velvet read-coherent graph working state (see <see cref="ResolveRepeatsWithLongReads"/>).</summary>
    private sealed class RockBandGraph
    {
        private readonly int _k, _cutoff;
        private readonly List<string> _long;
        private readonly Dictionary<int, string> _nodes = new();
        private readonly Dictionary<int, long> _cov = new();
        private readonly Dictionary<int, bool> _uniq = new();
        private readonly Dictionary<int, List<RbMarker>> _markers = new(); // signed node -> markers, top (newest) first
        private readonly Dictionary<int, bool> _status = new();
        private RbMarker? _path;

        public RockBandGraph(List<string> shortReads, List<string> longReads, int k, double expCov, int cutoff, double longCovCutoff,
            double covCutoff, bool cleanGraph)
        {
            _k = k; _cutoff = cutoff; _long = longReads;
            var all = new List<string>(shortReads);
            all.AddRange(longReads);
            var built = BuildUnitigNodes(all, k, expCov, cleanGraph, covCutoff);
            if (longCovCutoff >= 0) built = RemoveLowLongCoverage(built, longReads, all, k, expCov, longCovCutoff);
            for (int i = 0; i < built.Count; i++)
            {
                int id = i + 1;
                _nodes[id] = built[i].Seq; _cov[id] = built[i].Cov; _uniq[id] = built[i].Unique;
                _markers[id] = new List<RbMarker>(); _markers[-id] = new List<RbMarker>();
            }
            AnnotateLongReads();
        }

        /// <summary>
        /// Velvet <c>removeLowLongCoverageNodesAndDenounceDubiousReads</c> (<c>graphStats.c</c>, <c>-long_cov_cutoff</c>): the long coverage of a node is the sum of its
        /// passage-marker lengths = the occurrences of its k-mers in the long reads (both strands); a node whose <i>integer</i> quotient
        /// (<c>Coordinate</c> division) long coverage / length is below the cut-off goes with its twin; the graph is re-concatenated
        /// (<c>concatenateGraph</c>) and the test repeated on the merged nodes (second loop, <c>!terminalReferenceMarker</c> = true without reference reads);
        /// a final <c>concatenateGraph</c> merges again. Total coverage and <c>isUniqueSolexa</c> are those of the merged nodes (<c>readCoherentGraph</c> runs afterwards).
        /// </summary>
        private static List<(string Seq, long Cov, bool Unique)> RemoveLowLongCoverage(List<(string Seq, long Cov, bool Unique)> built,
            List<string> longReads, List<string> allReads, int k, double expCov, double cutoff)
        {
            var longCounts = new Dictionary<string, int>(StringComparer.Ordinal);
            foreach (string r in longReads)
                foreach (string s in new[] { r, ReverseComplement(r) })
                    foreach (var (kmer, n) in s.AsSpan().CountKmersSpan(k))
                        longCounts[kmer] = longCounts.GetValueOrDefault(kmer) + n;

            long LongCoverage(string seq)
            {
                long c = 0;
                var lookup = longCounts.GetAlternateLookup<ReadOnlySpan<char>>(); // span key: no per-position Substring
                var span = seq.AsSpan();
                for (int p = 0; p + k <= span.Length; p++) c += lookup.TryGetValue(span.Slice(p, k), out int n) ? n : 0;
                return c;
            }

            var nodes = new Dictionary<int, string>();
            for (int i = 0; i < built.Count; i++) nodes[i + 1] = built[i].Seq;
            for (int pass = 0; pass < 2; pass++)
            {
                foreach (int id in nodes.Keys.ToList())
                {
                    string seq = nodes[id];
                    long length = seq.Length - k + 1;
                    if (LongCoverage(seq) / length < cutoff) nodes.Remove(id);
                }

                ConcatenateOneToOneChains(nodes, k);
            }

            return DescribeUnitigs(nodes.Values.Select(s => CanonicalKmer(s)).Distinct(StringComparer.Ordinal).OrderBy(s => s, StringComparer.Ordinal).ToList(),
                allReads, k, expCov);
        }

        private string Seq(int i) => i > 0 ? _nodes[i] : ReverseComplement(_nodes[-i]);
        private int Len(int i) => Seq(i).Length - _k + 1;
        private bool U(int i) => _uniq.GetValueOrDefault(Math.Abs(i));
        private List<int> Ids() => _nodes.Keys.SelectMany(i => new[] { i, -i }).OrderBy(i => i).ToList();
        private bool HasArc(int i)
        {
            string tail = Seq(i)[^(_k - 1)..];
            return Ids().Any(j => Seq(j).StartsWith(tail, StringComparison.Ordinal));
        }
        private void SetSeq(int signedNode, string s) => _nodes[Math.Abs(signedNode)] = signedNode > 0 ? s : ReverseComplement(s);

        // ---- passage marker list primitives (passageMarker.c / graph.c) ----

        private void Insert(RbMarker m, int node)
        {
            m.Node = node; m.Twin.Node = -node;
            _markers[node].Insert(0, m);
            _markers[-node].Insert(0, m.Twin);
        }

        private void Extract(RbMarker m)
        {
            if (m.Node == 0) return;
            _markers[m.Node].Remove(m);
            _markers[m.Twin.Node].Remove(m.Twin);
            m.Node = 0; m.Twin.Node = 0;
        }

        private void Destroy(RbMarker m)
        {
            var twin = m.Twin;
            Extract(m);
            if (m.Next != null && m.Next.Twin.Next == twin) m.Next.Twin.Next = null;
            if (twin.Next != null && twin.Next.Twin.Next == m) twin.Next.Twin.Next = null;
            m.Alive = false; twin.Alive = false;
        }

        private static RbMarker? Previous(RbMarker m) => m.Twin.Next?.Twin;
        private static bool IsTerminal(RbMarker m) => m.Next == null;
        private static bool IsInitial(RbMarker m) => m.Twin.Next == null;

        private static void SetPrevious(RbMarker? previous, RbMarker next) =>
            next.Twin.Next = previous?.Twin;

        private static void DisconnectNext(RbMarker m)
        {
            var middle = m.Next!;
            var next = middle.Next;
            if (next != null) SetPrevious(m, next);
            // concatenatePassageMarkers(m, middle)
            m.FinishOffset = middle.FinishOffset;
            m.Twin.Start = middle.Twin.Start;
            m.Next = middle.Next;
            middle.Next = null;
            SetPrevious(null, middle);
        }

        // ---- read tracking: every long read becomes a chain of markers on the unitig nodes ----

        private void AnnotateLongReads()
        {
            var index = new Dictionary<string, (int Node, int Pos)>(StringComparer.Ordinal);
            foreach (int id in Ids())
            {
                string s = Seq(id);
                for (int p = 0; p + _k <= s.Length; p++) index[s.Substring(p, _k)] = (id, p);
            }
            for (int ri = 0; ri < _long.Count; ri++)
            {
                string read = _long[ri];
                if (read.Length < _k) continue;
                int kmers = read.Length - _k + 1;
                RbMarker? previous = null;
                int j = 0;
                while (j < kmers)
                {
                    if (!index.TryGetValue(read.Substring(j, _k), out var at)) { j++; continue; } // removed node: deleteNextPassageMarker splices the chain
                    int e = j + 1, pos = at.Pos;
                    while (e < kmers && index.TryGetValue(read.Substring(e, _k), out var nx) && nx.Node == at.Node && nx.Pos == pos + 1) { e++; pos++; }
                    var m = new RbMarker { Seq = ri + 1, Start = j, FinishOffset = Len(at.Node) - (pos + 1) };
                    var twin = new RbMarker { Seq = -(ri + 1), Start = e, FinishOffset = at.Pos };
                    m.Twin = twin; twin.Twin = m;
                    Insert(m, at.Node);
                    if (previous != null) { previous.Next = m; SetPrevious(previous, m); }
                    previous = m;
                    j = e;
                }
            }
        }

        // ---- readCoherentGraph.c ----

        private void TrimLongReadTips()
        {
            foreach (int id in _nodes.Keys.OrderBy(x => x).ToList())
            {
                if (U(id)) continue;
                foreach (var start in _markers[id].ToList())
                {
                    var marker = start;
                    if (!marker.Alive) continue;
                    if (!IsInitial(marker) && !IsTerminal(marker)) continue;
                    if (IsTerminal(marker)) marker = marker.Twin;
                    while (!U(marker.Node))
                    {
                        if (marker.Next != null)
                        {
                            marker = marker.Next;
                            Destroy(Previous(marker)!);
                        }
                        else
                        {
                            Destroy(marker);
                            break;
                        }
                    }
                }
            }
        }

        private sealed class Entry { public int Node; public RbMarker? Marker; public int Mult; }

        private List<Entry> CollectDestinations(int node, bool keepMarker)
        {
            var list = new List<Entry>(); // newest first (prepend)
            int bound = 2 * _k;
            foreach (var startMarker in _markers[node].ToList())
            {
                if (startMarker.FinishOffset > bound) continue;
                for (var cur = startMarker.Next; cur != null; cur = cur.Next)
                {
                    if (!U(cur.Node)) continue;
                    if (_status.GetValueOrDefault(cur.Node))
                    {
                        if (cur.StartOffset > bound) break;
                        var found = list.FirstOrDefault(e => e.Node == cur.Node) ?? throw new InvalidOperationException("node status set without list entry");
                        found.Mult++;
                        break;
                    }
                    if (cur.StartOffset > bound) break;
                    _status[cur.Node] = true;
                    list.Insert(0, new Entry { Node = cur.Node, Marker = keepMarker ? startMarker : null, Mult = 1 });
                    break;
                }
            }
            return list;
        }

        private bool UniqueNodesConnect(int start)
        {
            if (!HasArc(start)) return false;
            if (_markers[start].Count == 0) return false;

            int destination = 0;
            bool multipleHits = false;
            foreach (var e in CollectDestinations(start, true))
            {
                _status[e.Node] = false;
                if (e.Mult >= _cutoff)
                {
                    if (destination == 0) { destination = e.Node; _path = e.Marker; }
                    else if (destination != e.Node) multipleHits = true;
                }
            }
            if (multipleHits) { _uniq[Math.Abs(start)] = false; return false; }
            if (destination == 0 || destination == start || destination == -start) return false;

            // reciprocity
            foreach (var e in CollectDestinations(-destination, false))
            {
                _status[e.Node] = false;
                if (e.Mult >= _cutoff && e.Node != -start) multipleHits = true;
            }
            if (multipleHits) { _uniq[Math.Abs(destination)] = false; return false; }
            return true;
        }

        private bool GoesToNode(RbMarker marker, int node)
        {
            int start = marker.Node, twinStart = -start;
            for (var cur = marker.Next; cur != null; cur = cur.Next)
            {
                int n = cur.Node;
                if (n == start || n == twinStart) return false;
                if (n == node) return true;
                if (U(n)) return false;
            }
            return false;
        }

        private void UpdateMembers(int bypass, int nextNode)
        {
            int nextLength = Len(nextNode);
            foreach (var marker in _markers[bypass].ToList())
            {
                if (!marker.Alive) continue;
                if (!IsTerminal(marker) && marker.Next!.Node == nextNode)
                {
                    var next = marker.Next;
                    DisconnectNext(marker);
                    Destroy(next);
                }
                else if (U(nextNode) && GoesToNode(marker, nextNode))
                {
                    while (marker.Next!.Node != nextNode)
                    {
                        var next = marker.Next;
                        DisconnectNext(marker);
                        Destroy(next);
                    }
                    var last = marker.Next;
                    DisconnectNext(marker);
                    Destroy(last);
                }
                else
                {
                    marker.FinishOffset += nextLength;
                }
            }
        }

        private void AdmitGroupies(int source, int bypass)
        {
            foreach (var marker in _markers[source].ToList())
            {
                Extract(marker);
                Insert(marker, bypass);
                marker.Twin.FinishOffset += Len(bypass);
            }
        }

        private int Bypass()
        {
            var path = _path!;
            int bypass = path.Node;
            int next = 0;
            while (!IsTerminal(path))
            {
                var nextMarker = path.Next;
                next = nextMarker!.Node;
                while (next == bypass)
                {
                    DisconnectNext(path);
                    Destroy(nextMarker!);
                    nextMarker = path.Next;
                    if (nextMarker == null) return bypass;
                    next = nextMarker.Node;
                }

                if (!U(next))
                {
                    var guide = path.Next!;
                    long len = guide.Length;
                    if (len > 0)
                    {
                        string dirRead = guide.Seq > 0 ? _long[guide.Seq - 1] : ReverseComplement(_long[-guide.Seq - 1]);
                        int kmers = _long[Math.Abs(guide.Seq) - 1].Length - _k + 1;
                        long dirStart = guide.Seq > 0 ? guide.Start : kmers - guide.Start;
                        SetSeq(bypass, string.Concat(Seq(bypass), dirRead.AsSpan((int)dirStart + _k - 1, (int)len)));
                    }
                }
                else
                {
                    _cov[Math.Abs(bypass)] += _cov[Math.Abs(next)];
                    SetSeq(bypass, Seq(bypass) + Seq(next)[(_k - 1)..]);
                }

                UpdateMembers(bypass, next);

                if (IsTerminal(path) || U(next)) break;
            }

            AdmitGroupies(next, bypass);
            _nodes.Remove(Math.Abs(next));
            _markers.Remove(next); _markers.Remove(-next);
            return bypass;
        }

        public IReadOnlyList<string> Run(int minContigLength)
        {
            TrimLongReadTips();
            int previousCount = -1;
            while (previousCount != _nodes.Count)
            {
                previousCount = _nodes.Count;
                foreach (int index in _nodes.Keys.OrderBy(x => x).ToList())
                {
                    if (!_nodes.ContainsKey(index) || !U(index)) continue;
                    int node = index;
                    while (UniqueNodesConnect(node)) node = Bypass();
                    node = -node;
                    while (UniqueNodesConnect(node)) node = Bypass();
                }
            }
            ConcatenateOneToOneChains(_nodes, _k);
            return CanonicalContigs(_nodes, minContigLength);
        }
    }

    #endregion
}
