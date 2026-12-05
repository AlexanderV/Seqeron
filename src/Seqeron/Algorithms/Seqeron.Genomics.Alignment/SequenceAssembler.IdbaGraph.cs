namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region IDBA-UD hash graph (read-adjacency edges)

    /// <summary>A vertex of IDBA's <c>HashGraph</c>: occurrence count and the 4-bit (+ 4 shadow bits) in/out edge masks of the canonical strand.</summary>
    private sealed class IdbaVertex
    {
        public int Count;
        public int In;
        public int Out;
    }

    /// <summary>
    /// The k-mer table of IDBA-UD's <c>HashGraph</c> (<c>graph/hash_graph.cpp</c>, <c>graph_hash_graph_vertex.h</c>): one vertex per canonical k-mer
    /// with a count and edge bit masks; the reverse strand of a vertex sees <c>in</c> and <c>out</c> swapped (<c>HashGraphVertexAdaptor</c>).
    /// Used for the first iteration (<c>BuildHashGraph</c>); the later iterations' graph is expressed through the equivalent
    /// vertex set + read-adjacency (k+1)-mer set (see <see cref="IdbaIterateHashGraph"/>).
    /// </summary>
    private sealed class IdbaHashGraph
    {
        private readonly int _k;
        private readonly Dictionary<string, IdbaVertex> _table = new(StringComparer.Ordinal);

        public IdbaHashGraph(int k) => _k = k;

        private static string Key(string kmer)
        {
            string rc = ReverseComplement(kmer);
            return StringComparer.Ordinal.Compare(kmer, rc) <= 0 ? kmer : rc;
        }

        private (IdbaVertex Vertex, bool Reverse)? Find(string kmer)
        {
            string key = Key(kmer);
            return _table.TryGetValue(key, out var v) ? (v, key != kmer) : null;
        }

        private (IdbaVertex Vertex, bool Reverse) FindOrInsert(string kmer)
        {
            string key = Key(kmer);
            if (!_table.TryGetValue(key, out var v))
                _table[key] = v = new IdbaVertex();
            return (v, key != kmer);
        }

        private static int GetIn((IdbaVertex V, bool Rev) a) => a.Rev ? a.V.Out : a.V.In;
        private static int GetOut((IdbaVertex V, bool Rev) a) => a.Rev ? a.V.In : a.V.Out;

        private static void AddIn((IdbaVertex V, bool Rev) a, int bit)
        {
            if (a.Rev) a.V.Out |= 1 << bit; else a.V.In |= 1 << bit;
        }

        private static void AddOut((IdbaVertex V, bool Rev) a, int bit)
        {
            if (a.Rev) a.V.In |= 1 << bit; else a.V.Out |= 1 << bit;
        }

        private static void RemoveOut((IdbaVertex V, bool Rev) a, int bit)
        {
            if (a.Rev) a.V.In &= ~(1 << bit); else a.V.Out &= ~(1 << bit);
        }

        /// <summary><c>InsertKmersWithPrefix</c> (all prefixes) / <c>InsertUncountKmers</c>.</summary>
        public void InsertKmers(string seq, bool counted, int shadow = 0)
        {
            for (int i = _k - 1; i < seq.Length; i++)
            {
                var a = FindOrInsert(seq.Substring(i + 1 - _k, _k));
                if (counted)
                    a.Vertex.Count++;
                if (i + 1 > _k)
                    AddIn(a, 3 - BaseIndex(seq[i - _k]) + shadow);
                if (i + 1 < seq.Length)
                    AddOut(a, BaseIndex(seq[i + 1]) + shadow);
            }
        }

        public void RefreshVertices(int minCount)
        {
            foreach (string key in _table.Where(p => p.Value.Count < minCount).Select(p => p.Key).ToList())
                _table.Remove(key);
        }

        /// <summary><c>RefreshEdgesFunc</c>: an edge to a missing k-mer is dropped on both strands.</summary>
        public void RefreshEdges()
        {
            foreach (var (key, v) in _table)
            {
                foreach (bool rev in new[] { false, true })
                {
                    var a = (v, rev);
                    string kmer = rev ? ReverseComplement(key) : key;
                    for (int b = 0; b < 4; b++)
                        if (((GetOut(a) >> b) & 1) != 0 && Find(string.Concat(kmer.AsSpan(1), DnaBases[b].ToString())) == null)
                            RemoveOut(a, b);
                }

                if ((_k & 1) == 0 && key == ReverseComplement(key))
                    v.In = v.Out = v.In | v.Out;
            }
        }

        /// <summary><c>RestoreAndMergeEdges</c>: the shadow bits (4..7) join the real ones.</summary>
        public void RestoreAndMergeEdges()
        {
            foreach (var v in _table.Values)
            {
                v.In = (v.In >> 4) | (v.In & 15);
                v.Out = (v.Out >> 4) | (v.Out & 15);
            }
        }

        /// <summary><c>HashGraph::InsertInternalKmers</c> (single thread = read order): fills the gap between k-mers of a read that are in the table
        /// when neither side has a real edge across it, and extends the read's two ends past a dead-end vertex.</summary>
        public void InsertInternalKmers(string seq, int minCount)
        {
            int n = seq.Length;
            var foundIndex = new List<int>();
            var found = new List<(IdbaVertex V, bool Rev)>();
            for (int i = _k - 1; i < n; i++)
            {
                if (Find(seq.Substring(i + 1 - _k, _k)) is not { } a)
                    continue;
                if (i + 1 > _k)
                    AddIn(a, 3 - BaseIndex(seq[i - _k]) + 4);
                if (i + 1 < n)
                    AddOut(a, BaseIndex(seq[i + 1]) + 4);
                if (a.Vertex.Count >= minCount)
                {
                    foundIndex.Add(i);
                    found.Add(a);
                }
            }

            var flags = new bool[n];
            for (int t = 0; t + 1 < foundIndex.Count; t++)
            {
                if ((GetOut(found[t]) & 15) == 0 && (GetIn(found[t + 1]) & 15) == 0)
                    for (int j = foundIndex[t] + 1; j < foundIndex[t + 1]; j++)
                        flags[j] = true;
            }

            if (foundIndex.Count > 0)
            {
                if (GetIn(found[0]) == 0)
                    for (int j = _k - 1; j < foundIndex[0]; j++)
                        flags[j] = true;
                if (GetOut(found[^1]) == 0)
                    for (int j = foundIndex[^1] + 1; j < n; j++)
                        flags[j] = true;
            }

            for (int i = _k - 1; i < n; i++)
            {
                if (!flags[i])
                    continue;
                var a = FindOrInsert(seq.Substring(i + 1 - _k, _k));
                a.Vertex.Count++;
                if (i + 1 > _k)
                    AddIn(a, 3 - BaseIndex(seq[i - _k]) + 4);
                if (i + 1 < n)
                    AddOut(a, BaseIndex(seq[i + 1]) + 4);
            }
        }

        /// <summary>The vertex set (both strands) and the arc set (both strands: <c>kmer + base</c> for each out bit) of the table.</summary>
        public (HashSet<string> Kmers, HashSet<string> Arcs) ToKmersAndArcs()
        {
            var kmers = new HashSet<string>(StringComparer.Ordinal);
            var arcs = new HashSet<string>(StringComparer.Ordinal);
            foreach (var (key, v) in _table)
            {
                foreach (bool rev in new[] { false, true })
                {
                    string kmer = rev ? ReverseComplement(key) : key;
                    kmers.Add(kmer);
                    for (int b = 0; b < 4; b++)
                        if (((GetOut((v, rev)) >> b) & 1) != 0)
                            arcs.Add(kmer + DnaBases[b]);
                }
            }

            return (kmers, arcs);
        }
    }

    /// <summary>
    /// IDBA-UD <c>BuildHashGraph</c> for the first k (<c>idba_ud.cpp</c>): k-mers with at least <paramref name="minCount"/> occurrences
    /// (<c>BuildKmerFile</c>, <c>--min_count</c>), <c>RefreshEdges</c>, <c>InsertInternalKmers</c>, <c>RestoreAndMergeEdges</c>, <c>RefreshEdges</c>,
    /// then the unitigs of <c>HashGraph::Assemble</c> (the <c>ContigGraph</c> cleaning that follows in IDBA is not modelled).
    /// </summary>
    private static List<string> IdbaBuildHashGraph(IReadOnlyList<string> reads, int k, int minCount)
    {
        var graph = new IdbaHashGraph(k);
        foreach (string read in reads)
            graph.InsertKmers(read, counted: true);
        graph.RefreshVertices(minCount);
        graph.RefreshEdges();
        foreach (string read in reads)
            graph.InsertInternalKmers(read, minCount);
        graph.RestoreAndMergeEdges();
        graph.RefreshEdges();
        var (kmers, arcs) = graph.ToKmersAndArcs();
        return IdbaUnitigs(kmers, arcs, k);
    }

    /// <summary>
    /// IDBA-UD <c>IterateHashGraph</c> + <c>Iterate</c> with the hash graph's own edges (<c>assembly_utility.cpp</c>, <c>idba_ud.cpp</c>, opened as text):
    /// <list type="number">
    /// <item><description>the k′-mers of the old contigs with <b>all</b> edges (<c>InsertUncountKmers</c> + <c>AddAllEdges</c> = every (k′−1)-overlap between them) are
    /// assembled to unitigs; their first and last min(k, |c|) bases give the end k′-mers (<c>old_hash_graph</c>);</description></item>
    /// <item><description>read k-mers whose d + 1 consecutive k′-mers are all end k′-mers are inserted with their count (<c>InsertIterativeKmers</c>), those with count &lt;
    /// <paramref name="minSupport"/> are dropped (<c>RefreshVertices</c>);</description></item>
    /// <item><description>every k-mer of the old contigs is added (<c>InsertUncountKmers</c>), then the counts are cleared and the edges are the read adjacencies:
    /// <c>InsertExistKmers</c> and <c>InsertIterativeKmers</c> add to a vertex the edge to the base before and after every occurrence in a read, <c>InsertUncountKmers</c>
    /// those of the contigs; <c>RefreshEdges</c> keeps an edge only when its other end is a vertex. Hence an edge is a (k+1)-mer of a read or of an old contig whose two
    /// k-mers are vertices (the Velvet read-arc model, <see cref="CollectReadArcs"/>), not every (k−1)-overlap of the vertex set.</description></item>
    /// </list>
    /// The contigs are the unitigs (<c>GetNextVertexAdaptor</c>: out-degree 1, next in-degree 1; a palindromic k-mer is never chained). Double strand only.
    /// </summary>
    private static List<string> IdbaIterateHashGraph(
        IReadOnlyList<string> reads, IReadOnlyList<string> oldContigs, int oldK, int newK, int minSupport)
    {
        // (1) re-assemble the old contigs' k'-mers with all edges; end k'-mers of the unitigs
        var oldKmers = new HashSet<string>(StringComparer.Ordinal);
        foreach (string c in oldContigs)
            foreach (string kmer in c.AsSpan().CountKmersSpan(oldK).Keys)
            {
                oldKmers.Add(kmer);
                oldKmers.Add(ReverseComplement(kmer));
            }

        var reassembled = IdbaUnitigs(oldKmers, null, oldK);
        var ends = CollectEndKmers(reassembled.Concat(reassembled.Select(ReverseComplement)), oldK, newK);

        // (2) + (3) vertices: iterative read k-mers (count >= min_support) and all k-mers of the old contigs
        var vertices = CollectIterativeKmers(reads, ends, oldK, newK, minSupport, true);
        foreach (string c in oldContigs)
            foreach (string kmer in c.AsSpan().CountKmersSpan(newK).Keys)
            {
                vertices.Add(kmer);
                vertices.Add(ReverseComplement(kmer));
            }

        // (3) edges: the (k+1)-mers of the reads and of the old contigs
        var arcs = CollectReadArcs(reads.Cast<string?>().ToList(), newK, true);
        arcs.UnionWith(CollectReadArcs(oldContigs.Cast<string?>().ToList(), newK, true));
        return IdbaUnitigs(vertices, arcs, newK);
    }

    /// <summary>
    /// Unitigs of IDBA's <c>HashGraph::Assemble</c> over a vertex set closed under reverse complement. <paramref name="arcs"/> are the (k+1)-mers that
    /// are edges; null = every (k−1)-overlap (<c>AddAllEdges</c>). A vertex chains to the next when it has exactly one out edge, the next exactly one
    /// in edge and neither is a palindrome (<c>GetNextVertexAdaptor</c>). Returns one sequence per strand pair, the ordinal minimum of the contig
    /// and its reverse complement, sorted; an isolated cycle is spelled from its smallest k-mer (the reference's rotation is implementation-defined).
    /// </summary>
    private static List<string> IdbaUnitigs(HashSet<string> vertices, HashSet<string>? arcs, int k)
    {
        bool Palindrome(string x) => (k & 1) == 0 && x == ReverseComplement(x);

        List<char> Outs(string a)
        {
            var r = new List<char>(2);
            foreach (char c in DnaBases)
                if (vertices.Contains(string.Concat(a.AsSpan(1), c.ToString())) && (arcs == null || arcs.Contains(a + c)))
                    r.Add(c);
            return r;
        }

        List<char> Ins(string b)
        {
            var r = new List<char>(2);
            foreach (char c in DnaBases)
                if (vertices.Contains(string.Concat(c.ToString(), b.AsSpan(0, k - 1))) && (arcs == null || arcs.Contains(c + b)))
                    r.Add(c);
            return r;
        }

        string? Next(string a)
        {
            if (Palindrome(a))
                return null;
            var o = Outs(a);
            if (o.Count != 1)
                return null;
            string n = string.Concat(a.AsSpan(1), o[0].ToString());
            return !Palindrome(n) && Ins(n).Count == 1 ? n : null;
        }

        string? Previous(string b)
        {
            if (Palindrome(b))
                return null;
            var i = Ins(b);
            if (i.Count != 1)
                return null;
            string p = string.Concat(i[0].ToString(), b.AsSpan(0, k - 1));
            return !Palindrome(p) && Outs(p).Count == 1 ? p : null;
        }

        var visited = new HashSet<string>(StringComparer.Ordinal);
        var contigs = new HashSet<string>(StringComparer.Ordinal);
        var sorted = vertices.Order(StringComparer.Ordinal).ToList();

        void Chain(string first)
        {
            var sb = new System.Text.StringBuilder(first);
            visited.Add(first);
            string cur = first;
            while (Next(cur) is { } n && n != first && visited.Add(n))
            {
                sb.Append(n[^1]);
                cur = n;
            }

            string contig = sb.ToString();
            string rc = ReverseComplement(contig);
            contigs.Add(StringComparer.Ordinal.Compare(contig, rc) <= 0 ? contig : rc);
        }

        foreach (string a in sorted)
            if (Previous(a) == null)
                Chain(a);
        foreach (string a in sorted)
            if (!visited.Contains(a))
                Chain(a);

        return contigs.Order(StringComparer.Ordinal).ToList();
    }

    #endregion
}
