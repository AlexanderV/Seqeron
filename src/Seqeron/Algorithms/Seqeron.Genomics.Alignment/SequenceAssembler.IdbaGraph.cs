namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region IDBA-UD hash table and hash graph

    /// <summary>A node of IDBA's <c>HashTable&lt;HashGraphVertex, Kmer&gt;</c>: the canonical k-mer, its count, the 4-bit (+ 4 shadow bits) in/out edge masks and the lock flag.</summary>
    private sealed class IdbaVertex
    {
        public string Kmer = "";
        public ulong Hash;
        public int Count;
        public int In;
        public int Out;
        public bool Locked;
        public IdbaVertex? Next;
    }

    /// <summary>
    /// IDBA-UD <c>HashGraph</c> (<c>graph/hash_graph.cpp</c>, <c>hash_graph_vertex.h</c>) over its chained <c>HashTable</c> (<c>container/hash_table.h</c>, <c>basic/kmer.h</c>, opened as text),
    /// as it behaves with <c>--num_threads 1</c>. The table order is part of the result: <c>HashGraph::Assemble</c> visits the vertices bucket by bucket (chain head first), which fixes the
    /// order of the unitigs, their strand (the canonical k-mer of the first visited vertex), the rotation of an isolated cycle and, through the insertion order of the next iteration,
    /// everything downstream. Hence: <c>Kmer::hash</c>; power-of-two bucket count from 4096, doubled before an insertion while size &gt; 2 × buckets; insertion at the chain head;
    /// <c>clear()</c> keeps the bucket count. The canonical k-mer is <c>Kmer::unique_format</c>: the smaller 2-bit integer, i.e. the comparison starts at the <b>last</b> base.
    /// The reverse strand of a vertex sees <c>in</c> and <c>out</c> swapped (<c>HashGraphVertexAdaptor</c>). Characters other than ACGT are IDBA's code 4: no k-mer or edge spans them.
    /// </summary>
    private sealed class IdbaHashGraph
    {
        private const int InitialBuckets = 1 << 12;
        private IdbaVertex?[] _buckets = new IdbaVertex?[InitialBuckets];
        private long _size;
        private int _k;

        public IdbaHashGraph(int k) => SetKmerSize(k);

        public long Size => _size;

        public void SetKmerSize(int k)
        {
            if (k > IdbaMaxKmerSize)
                throw new ArgumentOutOfRangeException(nameof(k), k, $"IDBA k-mers hold at most {IdbaMaxKmerSize} bases (Kmer::max_size).");
            _k = k;
        }

        private static bool Valid(char c) => c is 'A' or 'C' or 'G' or 'T';

        /// <summary><c>Kmer::unique_format</c> of a window: (canonical k-mer, whether the window is its reverse strand).</summary>
        private static (string Key, bool Reverse) Canonical(string kmer)
        {
            string rc = ReverseComplement(kmer);
            for (int i = kmer.Length - 1; i >= 0; i--)
                if (kmer[i] != rc[i])
                    return kmer[i] < rc[i] ? (kmer, false) : (rc, true);
            return (kmer, false);
        }

        /// <summary><c>Kmer::hash</c>: the four 64-bit words (base i at bits 2i, the size in the top byte of the last word) xored, then <c>(x × 1299709 + 104729) % 323780508946331</c>.</summary>
        private static ulong HashOf(string kmer)
        {
            Span<ulong> words = stackalloc ulong[4];
            words.Clear();
            for (int i = 0; i < kmer.Length; i++)
                words[i >> 5] |= (ulong)BaseIndex(kmer[i]) << ((i & 31) << 1);
            words[3] |= (ulong)kmer.Length << 56;
            ulong x = words[0] ^ words[1] ^ words[2] ^ words[3];
            return unchecked(x * 1299709UL + 104729UL) % 323780508946331UL;
        }

        private IdbaVertex? Lookup(string key, ulong hash)
        {
            for (var v = _buckets[(int)(hash & (ulong)(_buckets.Length - 1))]; v != null; v = v.Next)
                if (v.Kmer == key)
                    return v;
            return null;
        }

        private (IdbaVertex V, bool Rev)? Find(string kmer)
        {
            var (key, reverse) = Canonical(kmer);
            var v = Lookup(key, HashOf(key));
            return v == null ? null : (v, reverse);
        }

        /// <summary><c>rehash_if_needed(capacity)</c> / <c>reserve</c>: every old chain is walked head first and each node is pushed to the head of its new bucket.</summary>
        public void Reserve(long capacity)
        {
            if (capacity <= (long)_buckets.Length * 2)
                return;
            long count = _buckets.Length;
            while (capacity > count * 2)
                count *= 2;
            var old = _buckets;
            _buckets = new IdbaVertex?[checked((int)count)];
            foreach (var head in old)
                for (var v = head; v != null;)
                {
                    var next = v.Next;
                    Push(v);
                    v = next;
                }
        }

        private void Push(IdbaVertex v)
        {
            int index = (int)(v.Hash & (ulong)(_buckets.Length - 1));
            v.Next = _buckets[index];
            _buckets[index] = v;
        }

        /// <summary><c>find_or_insert</c> (the growth test precedes the lookup).</summary>
        private IdbaVertex FindOrInsert(string key, ulong hash)
        {
            Reserve(_size);
            var v = Lookup(key, hash);
            if (v != null)
                return v;
            v = new IdbaVertex { Kmer = key, Hash = hash };
            Push(v);
            _size++;
            return v;
        }

        public void Clear()
        {
            Array.Clear(_buckets);
            _size = 0;
        }

        /// <summary>Table iteration order (<c>HashTableIterator</c>, <c>for_each</c>): bucket 0 upwards, chain head first.</summary>
        private IEnumerable<IdbaVertex> Vertices()
        {
            foreach (var head in _buckets)
                for (var v = head; v != null; v = v.Next)
                    yield return v;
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

        /// <summary>Calls <paramref name="visit"/> for every window of k ACGT characters with its end index and the length of the ACGT run ending there (the <c>length</c> counter of the reference's insert loops).</summary>
        private void ForEachKmer(string seq, Action<int, int, string> visit)
        {
            if (seq.Length < _k)
                return;
            int length = 0;
            for (int i = 0; i < seq.Length; i++)
            {
                length = Valid(seq[i]) ? length + 1 : 0;
                if (length >= _k)
                    visit(i, length, seq.Substring(i + 1 - _k, _k));
            }
        }

        private void AddReadEdges((IdbaVertex V, bool Rev) a, string seq, int i, int length, int shadow)
        {
            if (length > _k && Valid(seq[i - _k]))
                AddIn(a, 3 - BaseIndex(seq[i - _k]) + shadow);
            if (i + 1 < seq.Length && Valid(seq[i + 1]))
                AddOut(a, BaseIndex(seq[i + 1]) + shadow);
        }

        /// <summary><c>InsertKmers</c> / <c>InsertKmersWithPrefix</c> (<paramref name="counted"/>) and <c>InsertUncountKmers</c>; with <paramref name="mask"/> only the k-mers of one prefix partition of <c>BuildKmerFile</c>.</summary>
        public void InsertKmers(string seq, bool counted, ulong prefix = 0, ulong mask = 0) =>
            ForEachKmer(seq, (i, length, kmer) =>
            {
                var (key, reverse) = Canonical(kmer);
                ulong hash = HashOf(key);
                if (mask != 0 && ((unchecked(hash * 10619863UL + 17977UL) % 790738119649411319UL) & mask) != prefix)
                    return;
                var v = FindOrInsert(key, hash);
                if (counted)
                    v.Count++;
                AddReadEdges((v, reverse), seq, i, length, 0);
            });

        /// <summary>
        /// <c>BuildKmerFile</c> + <c>ReadKmerFile</c> (<c>assembly_utility.cpp</c>): 2^3 = 8 prefix partitions are counted one after another in one temporary table (cleared, not shrunk),
        /// vertices below <paramref name="minCount"/> are dropped and the survivors dumped in table order; the dump is then inserted into a table reserved for its size.
        /// </summary>
        public static IdbaHashGraph FromKmerFile(IReadOnlyList<string> reads, int k, int minCount)
        {
            const int prefixLength = 3; // option.prefix_length
            var partition = new IdbaHashGraph(k);
            var dump = new List<IdbaVertex>();
            for (int prefix = 0; prefix < 1 << prefixLength; prefix++)
            {
                foreach (string read in reads)
                    partition.InsertKmers(read, counted: true, (ulong)prefix, (1UL << prefixLength) - 1);
                partition.RefreshVertices(minCount);
                dump.AddRange(partition.Vertices());
                partition.Clear();
            }

            var graph = new IdbaHashGraph(k);
            graph.Reserve(dump.Count);
            foreach (var v in dump)
            {
                graph.Reserve(graph._size);
                graph.Push(v);
                graph._size++;
            }

            return graph;
        }

        /// <summary><c>InsertIterativeKmers</c>: a k-mer of a read is inserted (counted) when the d + 1 old k-mers it contains are all in <paramref name="ends"/> (canonical old k-mers).</summary>
        public void InsertIterativeKmers(HashSet<string> ends, int oldK, string seq)
        {
            int span = _k - oldK + 1;
            int length = 0, count = 0;
            for (int j = 0; j < seq.Length; j++)
            {
                length = Valid(seq[j]) ? length + 1 : 0;
                count = length >= oldK && ends.Contains(CanonicalKmer(seq.AsSpan(j + 1 - oldK, oldK))) ? count + 1 : 0;
                if (count < span)
                    continue;
                var (key, reverse) = Canonical(seq.Substring(j + 1 - _k, _k));
                var v = FindOrInsert(key, HashOf(key));
                v.Count++;
                AddReadEdges((v, reverse), seq, j, length, 0);
            }
        }

        /// <summary><c>InsertExistKmers</c>: counts and edges of the read k-mers that are vertices.</summary>
        public void InsertExistKmers(string seq) =>
            ForEachKmer(seq, (i, length, kmer) =>
            {
                if (Find(kmer) is not { } a)
                    return;
                a.V.Count++;
                AddReadEdges(a, seq, i, length, 0);
            });

        public void ClearCount()
        {
            foreach (var v in Vertices())
                v.Count = 0;
        }

        /// <summary><c>RefreshVertices(min_count)</c>: removal keeps the order of the remaining chain nodes.</summary>
        public void RefreshVertices(int minCount)
        {
            for (int i = 0; i < _buckets.Length; i++)
            {
                IdbaVertex? previous = null;
                for (var v = _buckets[i]; v != null; v = v.Next)
                {
                    if (v.Count >= minCount)
                    {
                        previous = v;
                        continue;
                    }

                    if (previous == null)
                        _buckets[i] = v.Next;
                    else
                        previous.Next = v.Next;
                    _size--;
                }
            }
        }

        /// <summary><c>AddAllEdges</c>: every edge, then <see cref="RefreshEdges"/>.</summary>
        public void AddAllEdges()
        {
            foreach (var v in Vertices())
                v.In = v.Out = 15;
            RefreshEdges();
        }

        /// <summary><c>RefreshEdgesFunc</c>: an edge to a missing k-mer is dropped on the strand that has it; the two edge sets of a palindromic vertex are united.</summary>
        public void RefreshEdges()
        {
            foreach (var v in Vertices())
            {
                foreach (bool rev in new[] { false, true })
                {
                    var a = (v, rev);
                    string kmer = rev ? ReverseComplement(v.Kmer) : v.Kmer;
                    for (int b = 0; b < 4; b++)
                        if (((GetOut(a) >> b) & 1) != 0 && Find(string.Concat(kmer.AsSpan(1), DnaBases[b].ToString())) == null)
                            RemoveOut(a, b);
                }

                if ((_k & 1) == 0 && v.Kmer == ReverseComplement(v.Kmer))
                    v.In = v.Out = v.In | v.Out;
            }
        }

        /// <summary><c>RestoreAndMergeEdges</c>: the shadow bits (4..7) join the real ones.</summary>
        public void RestoreAndMergeEdges()
        {
            foreach (var v in Vertices())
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
            ForEachKmer(seq, (i, length, kmer) =>
            {
                if (Find(kmer) is not { } a)
                    return;
                AddReadEdges(a, seq, i, length, 4);
                if (a.V.Count >= minCount)
                {
                    foundIndex.Add(i);
                    found.Add(a);
                }
            });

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

            ForEachKmer(seq, (i, length, kmer) =>
            {
                if (!flags[i])
                    return;
                var (key, reverse) = Canonical(kmer);
                var v = FindOrInsert(key, HashOf(key));
                v.Count++;
                AddReadEdges((v, reverse), seq, i, length, 4);
            });
        }

        /// <summary>The vertex counts (<c>coverage_histgram</c>) in table order.</summary>
        public List<int> Counts() => Vertices().Select(v => v.Count).ToList();

        /// <summary><c>coverage_histgram().mean()</c> (NaN for an empty table).</summary>
        public double MeanCount() => _size == 0 ? double.NaN : Vertices().Sum(v => 1.0 * v.Count) / _size;

        /// <summary>
        /// <c>HashGraph::Assemble</c> (<c>AssembleFunc</c>): every unlocked vertex in table order starts a contig on its canonical strand, which is extended forward and then, reverse
        /// complemented, forward again (<c>GetNextVertexAdaptor</c>: one out edge, next has one in edge and is not a palindrome; <c>IsLoop</c> stops a cycle or hairpin); a palindromic
        /// start is not extended; reaching a locked vertex discards the contig, as in the reference. Each contig carries its <c>ContigInfo</c>.
        /// </summary>
        public List<IdbaUnitigRecord> Assemble()
        {
            var records = new List<IdbaUnitigRecord>();
            foreach (var start in Vertices())
            {
                if (start.Locked)
                    continue;
                start.Locked = true;

                var contig = new System.Text.StringBuilder(start.Kmer);
                var counts = new List<int> { start.Count };
                int inMask = start.In, outMask = start.Out;
                bool discarded = false;
                if (start.Kmer != ReverseComplement(start.Kmer))
                {
                    for (int strand = 0; strand < 2 && !discarded; strand++)
                    {
                        var current = (V: start, Rev: strand == 1);
                        string kmer = strand == 1 ? ReverseComplement(start.Kmer) : start.Kmer;
                        // the contig's first k-mer is fixed while it grows to the right (IsLoop)
                        string first = contig.ToString(0, _k);
                        while (true)
                        {
                            int outs = GetOut(current);
                            if (System.Numerics.BitOperations.PopCount((uint)outs) != 1)
                                break;
                            string nextKmer = string.Concat(kmer.AsSpan(1), DnaBases[System.Numerics.BitOperations.Log2((uint)outs)].ToString());
                            if (Find(nextKmer) is not { } next || nextKmer == ReverseComplement(nextKmer)
                                || System.Numerics.BitOperations.PopCount((uint)GetIn(next)) != 1)
                                break;
                            if (first == nextKmer || kmer == ReverseComplement(nextKmer)) // kmer = the contig's last k-mer
                                break;
                            if (next.V.Locked)
                            {
                                discarded = true;
                                break;
                            }

                            next.V.Locked = true;
                            contig.Append(nextKmer[^1]);
                            counts.Add(next.V.Count);
                            outMask = GetOut(next);
                            current = next;
                            kmer = nextKmer;
                        }

                        if (discarded)
                            break;
                        string reversed = ReverseComplement(contig.ToString());
                        contig.Clear().Append(reversed);
                        counts.Reverse();
                        (inMask, outMask) = (outMask, inMask);
                    }
                }

                if (!discarded)
                    records.Add(new IdbaUnitigRecord(contig.ToString(), counts.ToArray(), inMask, outMask));
            }

            foreach (var v in Vertices())
                v.Locked = false;
            return records;
        }
    }

    /// <summary><c>Kmer::max_size()</c>: 4 × 64 bits minus the 8-bit size field, 2 bits per base.</summary>
    private const int IdbaMaxKmerSize = 124;

    /// <summary>A paired read as <c>ReadSequence(..., deque&lt;ShortSequence&gt;)</c> stores it: trailing non-ACGT trimmed (<c>TrimN</c>), any other non-ACGT is A (2-bit storage).</summary>
    private static string IdbaShortRead(string? read)
    {
        if (read == null)
            return string.Empty;
        int length = read.Length;
        while (length > 0 && SequenceCase.ToUpperAscii(read[length - 1]) is not ('A' or 'C' or 'G' or 'T'))
            length--;
        return FoldToAcgt(read[..length]);
    }

    /// <summary>A <c>--long_read</c> / <c>--read_level_2…5</c> read as a <c>Sequence</c>: upper case, every other character is code 4 (N) and breaks k-mers.</summary>
    private static string IdbaLongRead(string? read) =>
        read == null ? string.Empty : string.Create(read.Length, read, static (span, source) =>
        {
            for (int i = 0; i < span.Length; i++)
            {
                char c = SequenceCase.ToUpperAscii(source[i]);
                span[i] = c is 'A' or 'C' or 'G' or 'T' ? c : 'N';
            }
        });

    /// <summary><c>BuildHashGraph</c> up to (not including) <c>Assemble</c> (<c>idba_ud.cpp</c>).</summary>
    private static IdbaHashGraph IdbaFirstHashGraph(IReadOnlyList<string> reads, int k, int minCount)
    {
        var graph = IdbaHashGraph.FromKmerFile(reads, k, minCount);
        graph.RefreshEdges();
        foreach (string read in reads)
            graph.InsertInternalKmers(read, minCount);
        graph.RestoreAndMergeEdges();
        graph.RefreshEdges();
        return graph;
    }

    /// <summary>
    /// Contig strings of the hash-graph modes without the contig graph: the unitigs are not an output of idba_ud, so each is reported on the ordinal-smaller strand and the list is sorted.
    /// </summary>
    private static List<string> IdbaStrandSorted(IEnumerable<IdbaUnitigRecord> records) =>
        records.Select(r => ReverseComplement(r.Contig) is var rc && StringComparer.Ordinal.Compare(r.Contig, rc) <= 0 ? r.Contig : rc)
            .Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal).ToList();

    /// <summary>
    /// IDBA-UD <c>BuildHashGraph</c> for the first k (<c>idba_ud.cpp</c>): k-mers with at least <paramref name="minCount"/> occurrences
    /// (<c>BuildKmerFile</c>, <c>--min_count</c>), <c>RefreshEdges</c>, <c>InsertInternalKmers</c>, <c>RestoreAndMergeEdges</c>, <c>RefreshEdges</c>,
    /// then the unitigs of <c>HashGraph::Assemble</c> (the <c>ContigGraph</c> cleaning that follows in IDBA is a separate stage: <c>IdbaContigGraph</c>, F584-F589).
    /// </summary>
    private static List<string> IdbaBuildHashGraph(IReadOnlyList<string> reads, int k, int minCount) =>
        IdbaStrandSorted(IdbaFirstHashGraph(reads, k, minCount).Assemble());

    /// <summary><see cref="IdbaFirstHashGraph"/> assembled in IDBA's order, with the unitigs' <c>ContigInfo</c> and the mean vertex count (<c>coverage_histgram().mean()</c>).</summary>
    private static List<IdbaUnitigRecord> IdbaBuildHashGraphRecords(IReadOnlyList<string> reads, int k, int minCount, out double expectedCoverage)
    {
        var graph = IdbaFirstHashGraph(reads, k, minCount);
        expectedCoverage = graph.MeanCount();
        return graph.Assemble();
    }

    /// <summary>
    /// IDBA-UD <c>IterateHashGraph</c> + <c>Iterate</c> with the hash graph's own edges (<c>assembly_utility.cpp</c>, <c>idba_ud.cpp</c>, opened as text):
    /// <list type="number">
    /// <item><description>the k′-mers of the old contigs with <b>all</b> edges (<c>InsertUncountKmers</c> + <c>AddAllEdges</c> = every (k′−1)-overlap between them) are
    /// assembled to unitigs; their first and last min(k, |c|) bases give the end k′-mers (<c>old_hash_graph</c>);</description></item>
    /// <item><description>the same table is cleared (its bucket count stays); read k-mers whose d + 1 consecutive k′-mers are all end k′-mers are inserted with their count
    /// (<c>InsertIterativeKmers</c>), those with count &lt; <paramref name="minSupport"/> are dropped (<c>RefreshVertices</c>);</description></item>
    /// <item><description>every k-mer of the old contigs is added (<c>InsertUncountKmers</c>), then the counts are cleared and recounted on the reads
    /// (<c>InsertExistKmers</c>, which also adds the read edges) and <c>RefreshEdges</c> keeps an edge only when its other end is a vertex. Hence an edge is a (k+1)-mer of a read
    /// or of an old contig (the Velvet read-arc model), not every (k−1)-overlap of the vertex set.</description></item>
    /// </list>
    /// The contigs are the unitigs of <c>HashGraph::Assemble</c>. Double strand only.
    /// </summary>
    private static List<string> IdbaIterateHashGraph(
        IReadOnlyList<string> reads, IReadOnlyList<string> oldContigs, int oldK, int newK, int minSupport) =>
        IdbaStrandSorted(IdbaIterateHashGraphRecords(reads, oldContigs, oldContigs.Sum(c => (long)c.Length), oldK, newK, minSupport, out _));

    /// <summary>
    /// <see cref="IdbaIterateHashGraph"/> in IDBA's order with the unitigs' <c>ContigInfo</c>: each vertex's count is the number of its occurrences in the reads
    /// (<c>ClearCount</c> + <c>InsertExistKmers</c>), the contig info lists them along the unitig, and <paramref name="expectedCoverage"/> is the mean vertex count.
    /// <paramref name="oldContigs"/> are, in idba_ud's order, the contigs of the previous k, the local contigs (pieces) and the pre-coverage graph contigs;
    /// <paramref name="reserve"/> is the summed length of the first group (<c>hash_graph.reserve(sum)</c>).
    /// </summary>
    private static List<IdbaUnitigRecord> IdbaIterateHashGraphRecords(
        IReadOnlyList<string> reads, IReadOnlyList<string> oldContigs, long reserve, int oldK, int newK, int minSupport, out double expectedCoverage)
    {
        var graph = new IdbaHashGraph(oldK);
        graph.Reserve(reserve);
        foreach (string c in oldContigs)
            graph.InsertKmers(c, counted: false);
        graph.AddAllEdges();

        var ends = new HashSet<string>(StringComparer.Ordinal);
        foreach (var record in graph.Assemble())
        {
            string c = record.Contig;
            int n = Math.Min(newK, c.Length);
            for (int i = 0; i + oldK <= n; i++)
            {
                ends.Add(CanonicalKmer(c.AsSpan(i, oldK)));
                ends.Add(CanonicalKmer(c.AsSpan(c.Length - n + i, oldK)));
            }
        }

        graph.Clear();
        graph.SetKmerSize(newK);
        foreach (string read in reads)
            graph.InsertIterativeKmers(ends, oldK, read);
        graph.RefreshVertices(minSupport);
        foreach (string c in oldContigs)
            graph.InsertKmers(c, counted: false);
        graph.ClearCount();
        foreach (string read in reads)
            graph.InsertExistKmers(read);
        graph.RefreshEdges();

        expectedCoverage = graph.MeanCount();
        return graph.Assemble();
    }

    /// <summary>A unitig of <c>HashGraph::Assemble</c> with its <c>ContigInfo</c>: per-k-mer counts, in edges of the first and out edges of the last k-mer (bit i = base i; in bit = 3 − previous base).</summary>
    internal sealed record IdbaUnitigRecord(string Contig, int[] Counts, int In, int Out);

    #endregion
}
