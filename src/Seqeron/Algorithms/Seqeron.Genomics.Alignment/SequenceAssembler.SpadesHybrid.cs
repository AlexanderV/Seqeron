using System.Collections.Concurrent;
using System.Buffers.Binary;
using System.Runtime.InteropServices;
namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary><c>debruijn_graph::PathStorage</c>: the distinct edge paths of one library with their weights, ordered by their edge ids.</summary>
    internal sealed class SpadesPathStorage
    {
        private sealed class PathOrder : IComparer<int[]>
        {
            public static readonly PathOrder Instance = new();

            public int Compare(int[]? a, int[]? b)
            {
                for (int i = 0; i < a!.Length && i < b!.Length; i++)
                    if (a[i] != b[i]) return a[i].CompareTo(b[i]);
                return a.Length.CompareTo(b!.Length);
            }
        }

        private SortedDictionary<int, SortedDictionary<int[], long>> _index = new();

        private void Add(int[] path, long weight)
        {
            if (path.Length == 0) return;
            if (!_index.TryGetValue(path[0], out var set)) _index[path[0]] = set = new SortedDictionary<int[], long>(PathOrder.Instance);
            set[path] = set.GetValueOrDefault(path) + weight;
        }

        /// <summary><c>AddPath(path, 1, add_rc = false)</c>.</summary>
        public void Add(IReadOnlyList<int> path) => Add(path.ToArray(), 1);

        /// <summary><c>AddPath(path, 1, add_rc = true)</c>.</summary>
        public void AddWithConjugate(IReadOnlyList<int> path, Func<int, int> conjugate)
        {
            Add(path.ToArray(), 1);
            Add(path.Reverse().Select(conjugate).ToArray(), 1);
        }

        /// <summary><c>PathStorage::ReplaceEdges</c>: paths that become equal keep the weight of the first of them (<c>std::set::insert</c>).</summary>
        public void ReplaceEdges(IReadOnlyDictionary<int, int> oldToNew)
        {
            var index = new SortedDictionary<int, SortedDictionary<int[], long>>();
            foreach (var (first, set) in _index)
            {
                int newFirst = oldToNew.GetValueOrDefault(first, first);
                var replaced = new SortedDictionary<int[], long>(PathOrder.Instance);
                foreach (var (path, weight) in set) replaced.TryAdd(path.Select(e => oldToNew.GetValueOrDefault(e, e)).ToArray(), weight);
                if (!index.TryGetValue(newFirst, out var target)) index[newFirst] = replaced;
                else
                    foreach (var (path, weight) in replaced) target.TryAdd(path, weight);
            }

            _index = index;
        }

        public IEnumerable<(int[] Path, long Weight)> Paths => _index.Values.SelectMany(s => s.Select(kv => (kv.Key, kv.Value)));
    }

    /// <summary><c>gap_closing::GapStorage</c> (<c>hybrid_gap_closer.hpp</c>): the gap descriptions by their (canonical) left edge.</summary>
    internal sealed class SpadesGapStorage
    {
        private const int MaxFlank = 500;

        private readonly SortedDictionary<int, List<SpadesGapInfo>> _index = new();
        private readonly Func<int, int> _conjugate;

        public SpadesGapStorage(Func<int, int> conjugate) { _conjugate = conjugate; }

        private (int, int) ConjugatePair(int a, int b) => (_conjugate(b), _conjugate(a));

        private bool IsCanonical(int a, int b) => (a, b).CompareTo(ConjugatePair(a, b)) <= 0;

        public void Add(SpadesGapInfo gap)
        {
#pragma warning disable S2234 // the conjugate gap swaps the two edges
            if (!IsCanonical(gap.Left, gap.Right))
                gap = new SpadesGapInfo(_conjugate(gap.Right), _conjugate(gap.Left), gap.RightTrim, gap.LeftTrim, DnaSequence.GetReverseComplementString(gap.Filling));
#pragma warning restore S2234
            if (!_index.TryGetValue(gap.Left, out var list)) _index[gap.Left] = list = new List<SpadesGapInfo>();
            list.Add(gap);
        }

        /// <summary><c>GapDescription::operator&lt;</c>: (left, right, left trim, right trim, distance = filling length, filling).</summary>
        private static int Compare(SpadesGapInfo a, SpadesGapInfo b)
        {
            int c = a.Left.CompareTo(b.Left);
            if (c != 0) return c;
            c = a.Right.CompareTo(b.Right);
            if (c != 0) return c;
            c = a.LeftTrim.CompareTo(b.LeftTrim);
            if (c != 0) return c;
            c = a.RightTrim.CompareTo(b.RightTrim);
            if (c != 0) return c;
            c = a.Filling.Length.CompareTo(b.Filling.Length);
            return c != 0 ? c : string.CompareOrdinal(a.Filling, b.Filling);
        }

        private static IEnumerable<List<SpadesGapInfo>> ByRightEdge(List<SpadesGapInfo> gaps)
        {
            int from = 0;
            for (int i = 1; i <= gaps.Count; i++)
            {
                if (i < gaps.Count && gaps[i].Right == gaps[from].Right) continue;
                yield return gaps.GetRange(from, i - from);
                from = i;
            }
        }

        private void FilterGroups(Func<List<SpadesGapInfo>, bool> remove)
        {
            foreach (int e in _index.Keys.ToList())
            {
                var kept = ByRightEdge(_index[e]).Where(group => !remove(group)).SelectMany(group => group).ToList();
                if (kept.Count == 0) _index.Remove(e);
                else _index[e] = kept;
            }
        }

        /// <summary><c>PrepareGapsForClosure</c>: flanks of at most 500, at least <paramref name="minWeight"/> descriptions per edge pair, no transitive connection, no edge end with two connections.</summary>
        public void Prepare(int minWeight)
        {
            foreach (var list in _index.Values) list.Sort(Compare);

            foreach (int e in _index.Keys.ToList())
            {
                _index[e].RemoveAll(g => g.LeftTrim > MaxFlank || g.RightTrim > MaxFlank);
                if (_index[e].Count == 0) _index.Remove(e);
            }

            FilterGroups(group => group.Count < minWeight);

            var connections = new SortedSet<(int Left, int Right)>();
            foreach (var list in _index.Values)
                foreach (var group in ByRightEdge(list))
                {
                    connections.Add((group[0].Left, group[0].Right));
                    connections.Add(ConjugatePair(group[0].Left, group[0].Right));
                }

            var transitive = new HashSet<(int, int)>();
            foreach (var group in connections.GroupBy(c => c.Left))
            {
                var options = group.Select(c => c.Right).ToList();
                foreach (int i in options)
                    foreach (int j in options)
                    {
                        if (i == j || !connections.Contains((i, j))) continue;
                        transitive.Add(IsCanonical(group.Key, j) ? (group.Key, j) : ConjugatePair(group.Key, j));
                    }
            }

            FilterGroups(group => transitive.Contains((group[0].Left, group[0].Right)));

            var seen = new HashSet<int>();
            var ambiguous = new HashSet<int>();
            foreach (var list in _index.Values)
                foreach (var group in ByRightEdge(list))
                {
                    if (!seen.Add(group[0].Left)) ambiguous.Add(group[0].Left);
                    if (!seen.Add(_conjugate(group[0].Right))) ambiguous.Add(_conjugate(group[0].Right));
                }

            FilterGroups(group => ambiguous.Contains(group[0].Left) || ambiguous.Contains(_conjugate(group[0].Right)));
        }

        /// <summary>Per left edge (in id order) the groups of descriptions of one edge pair.</summary>
        public IEnumerable<List<List<SpadesGapInfo>>> Extensions() => _index.Values.Select(list => ByRightEdge(list).ToList());
    }

    private sealed partial class SpadesGraph
    {
        private const int LongSequenceLimit = 400;          // pacbio_processor.long_seq_limit
        private const int MaxConsensusReads = 20;           // HybridGapCloser max_consensus_reads
        private const int MaxContigsGapFill = 10000;        // pacbio_processor.max_contigs_gap_length

        /// <summary>Set while the hybrid gap closer runs: the edges a new (merged) edge replaces.</summary>
        private Action<List<int>, int>? _mergeObserver;

        /// <summary>
        /// <c>HybridLibrariesAligning</c> (<c>projects/spades/hybrid_aligning.cpp</c>) for the libraries of the <c>GAligner</c> (all but <c>--trusted-contigs</c>), in the reverse order of the dataset: every read is
        /// aligned (<see cref="SpadesGAligner"/>), the alignment paths and their conjugates enter the path storage of the library, the gap descriptions are filtered and closed by <c>HybridGapCloser</c>
        /// (consensus of the gap sequences: <c>TrivialConsenus</c> for contigs) and the paths of the earlier libraries follow the changed edges.
        /// </summary>
        /// <returns>The path storage of every aligned library, by the index of the library.</returns>
        public SortedDictionary<int, SpadesPathStorage> AlignHybridLibraries(IReadOnlyList<SpadesContigLibrary> libraries, BwaLrand48 random, bool rna = false)
        {
            var storages = new SortedDictionary<int, SpadesPathStorage>();
            // is_hybrid_lib: every contig and long-read library but path-extend-contigs (mapped later, by PairInfoCount)
            if (libraries.Any(l => l.Type is not (SpadesContigLibraryType.Trusted or SpadesContigLibraryType.PathExtendContigs))) ClearIdState();       // a new pipeline stage
            for (int li = libraries.Count - 1; li >= 0; li--)
            {
                var library = libraries[li];
                if (library.Type is SpadesContigLibraryType.Trusted or SpadesContigLibraryType.PathExtendContigs || _edges.Count == 0) continue;
                bool contigs = library.Type == SpadesContigLibraryType.Untrusted;
                var sequences = contigs
                    ? library.Contigs.SelectMany(PreprocessContig).ToList()
                    : library.Contigs.Select(FixLongRead).ToList();

                var deGraph = new SpadesDeGraph(PairInfoEdges());
                var storage = storages[li] = new SpadesPathStorage();
                var gaps = new SpadesGapStorage(Conj);
                if (library.Type == SpadesContigLibraryType.Tslr)
                    MapTslrReads(deGraph, library.Contigs, storage, gaps);
                else
                {
                    var aligner = new SpadesGAligner(deGraph, random, rna);
                    foreach (string sequence in sequences)
                    {
                        var (paths, descriptions) = aligner.Align(sequence);
                        foreach (var gap in descriptions) gaps.Add(gap);
                        foreach (var path in paths) storage.AddWithConjugate(path, deGraph.Conj);
                    }
                }

                // rna_mode.info: enable_gap_closing false, enable_fl_gap_closing true
                if (rna && library.Type != SpadesContigLibraryType.FlRna) continue;
                int minQuantity = contigs ? 1 : 2;          // contigs_min_gap_quantity / pacbio_min_gap_quantity
                gaps.Prepare(minQuantity);
                var replacement = CloseHybridGaps(gaps, minQuantity, contigs);
                foreach (var s in storages.Values) s.ReplaceEdges(replacement);
            }

            return storages;
        }

        /// <summary>
        /// <c>HybridLibrariesAligning</c> of a <c>tslr</c> library (no <c>GAligner</c>): every single read is mapped by <c>BasicSequenceMapper::MapRead</c> (split at non-nucleotides, the pieces are joined);
        /// <c>GapTrackingListener::InferGaps</c> describes the gap between two consecutive mapped edges where the first ends in a tip and the second starts in one, and <c>LongReadMapper</c> stores the paths of
        /// <c>GappedPathExtractor</c> (without their conjugates).
        /// </summary>
        private void MapTslrReads(SpadesDeGraph deGraph, IReadOnlyList<string> reads, SpadesPathStorage storage, SpadesGapStorage gaps)
        {
            int k1 = _k + 1;
            var index = BuildEdgeIndex();
            NormalizeKmerMap();
            bool IsTip(string v) => deGraph.Incoming(v).Count + deGraph.Outgoing(v).Count == 1;        // TerminalVertexCondition
            foreach (string? raw in reads)
            {
                string read = (raw ?? string.Empty).ToUpperInvariant();
                var mapping = new List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)>();
                for (int l = 0, i = 0; i <= read.Length; i++)
                {
                    if (i < read.Length && read[i] is 'A' or 'C' or 'G' or 'T') continue;
                    if (i > l)
                        foreach (var m in MapSequence(read[l..i], k1, index))
                            mapping.Add((m.edge, m.initStart + l, m.initEnd + l, m.mapStart, m.mapEnd));
                    l = i + 1;
                }

                for (int i = 0; i + 1 < mapping.Count; i++)
                {
                    var (a, b) = (mapping[i], mapping[i + 1]);
                    int e1 = a.edge, e2 = b.edge;
                    if (e1 == e2 || e1 == Conj(e2) || e1 == Conj(e1) || e2 == Conj(e2) || !IsTip(deGraph.End(e1)) || !IsTip(deGraph.Start(e2))) continue;
                    var gap = SpadesGapInfo.TryCreate(deGraph, read, a.initEnd + _k, b.initStart, e1, a.mapEnd, e2, b.mapStart);
                    // Subseq(SingleRead) (gap_info.cpp): the filling of a tslr gap is read from the raw read and is empty, so no gap, when it holds a non-nucleotide
                    if (gap != null && !gap.Filling.AsSpan().ContainsAnyExcept("ACGT")) gaps.Add(gap);
                }

                foreach (var path in GappedContigPaths(deGraph, mapping)) storage.Add(path);
            }
        }

        /// <summary><c>FixingWrapper</c>: a symbol of a read that is not a nucleotide becomes the nucleotide <c>position % 4</c>.</summary>
        internal static string FixLongRead(string? read)
        {
            var chars = (read ?? string.Empty).ToUpperInvariant().ToCharArray();
            for (int i = 0; i < chars.Length; i++)
                if (chars[i] is not ('A' or 'C' or 'G' or 'T')) chars[i] = "ACGT"[i % 4];
            return new string(chars);
        }

        private IEnumerable<SpadesVertex> Vertices() => _withOut.Concat(_withIn).Where(v => OutCount(v) > 0 || InCount(v) > 0).Distinct();

        /// <summary>Canonical k-mers in the order of the k-mer index: segment, then the position in the segment's minimal perfect hash over all k-mers of the extension index.</summary>
        private List<SpadesVertex> KmerIndexSorted(IReadOnlyList<SpadesVertex> vertices)
        {
            if (_kmerIndexSegments == 0) return vertices.OrderBy(v => v.Name, StringComparer.Ordinal).ToList();
            // the minimal perfect hash of every segment over its k-mers; the k-mers are distinct and their order does not change the positions
            var indexed = _indexedKmerWords;
            int indexedCount = _indexedKmerCount, width = (_k + 31) / 32;
            var placement = new (int Segment, (ulong High, ulong Low) Hash)[indexedCount];
            int count = _kmerIndexSegments;
            if (indexedCount > 0)        // a range partitioner refuses an empty range
                Parallel.ForEach(Partitioner.Create(0, indexedCount, Math.Max(1, indexedCount / (4 * Environment.ProcessorCount))), range =>
                {
                    Span<byte> bytes = stackalloc byte[32];
                    var words = new ulong[width];
                    for (int x = range.Item1; x < range.Item2; x++)
                    {
                        Array.Copy(indexed, x * width, words, 0, width);
                        for (int i = 0; i < words.Length; i++) BinaryPrimitives.WriteUInt64LittleEndian(bytes[(i * 8)..], words[i]);
                        placement[x] = (SpadesKmerIndexOrder.Segment(words, count), SpadesKmerIndexOrder.Xxh3_128(bytes[..(words.Length * 8)]));
                    }
                });

            // the k-mers of every segment, in their order
            var segmentStart = new int[count + 1];
            foreach (var p in placement) segmentStart[p.Segment + 1]++;
            for (int s = 0; s < count; s++) segmentStart[s + 1] += segmentStart[s];
            var bySegment = new int[indexedCount];
            var filled = segmentStart.AsSpan(0, count).ToArray();
            for (int x = 0; x < placement.Length; x++) bySegment[filled[placement[x].Segment]++] = x;

            var placed = new (int Level, ulong Bit)[indexedCount];
            Parallel.For(0, count, s =>
            {
                var keys = bySegment.AsSpan(segmentStart[s], segmentStart[s + 1] - segmentStart[s]);
                if (keys.Length == 0) return;
                var hashes = new (ulong High, ulong Low)[keys.Length];
                for (int i = 0; i < keys.Length; i++) hashes[i] = placement[keys[i]].Hash;
                var result = SpadesKmerIndexOrder.MphfPositions(hashes);
                for (int i = 0; i < keys.Length; i++) placed[keys[i]] = result[i];
            });

            // only the positions of the vertices are looked up
            (ulong, ulong, ulong, ulong) Packed(ReadOnlySpan<ulong> w)
                => (w[0], w.Length > 1 ? w[1] : 0, w.Length > 2 ? w[2] : 0, w.Length > 3 ? w[3] : 0);
            var wanted = new Dictionary<(ulong, ulong, ulong, ulong), SpadesVertex>();
            foreach (var v in vertices)
                if (v.Name.Length == _k) wanted[Packed(SpadesKmerIndexOrder.Words(v.Name))] = v;
            var positions = new Dictionary<SpadesVertex, (int Segment, int Level, ulong Bit)>(wanted.Count);
            for (int x = 0; x < indexedCount; x++)
                if (wanted.TryGetValue(Packed(indexed.AsSpan(x * width, width)), out var name)) positions[name] = (placement[x].Segment, placed[x].Level, placed[x].Bit);

            return vertices.OrderBy(v => positions.GetValueOrDefault(v, (int.MaxValue, 0, 0UL))).ThenBy(v => v.Name, StringComparer.Ordinal).ToList();
        }

        /// <summary><c>HybridGapCloser::operator()</c>: a consensus per edge with a unique extension, <c>MultiGapJoiner</c>, <c>CompressAllVertices</c>; returns <c>EdgeFateTracker::Old2NewMapping</c>.</summary>
        private Dictionary<int, int> CloseHybridGaps(SpadesGapStorage storage, int minWeight, bool contigs)
        {
            var closures = new List<SpadesGapInfo>();
            foreach (var groups in storage.Extensions())
            {
                var candidates = new List<SpadesGapInfo>();
                foreach (var group in groups)
                {
                    var closure = ConsensusGap(group, minWeight, contigs);
                    if (closure != null) candidates.Add(closure);
                }

                if (candidates.Count == 1) closures.Add(candidates[0]);
            }

            // EdgeFateTracker: the original edges each edge of the changed graph stands for
            var fate = new Dictionary<int, SortedSet<int>>();
            SortedSet<int> Originals(int e) => fate.TryGetValue(e, out var s) ? s : new SortedSet<int> { e };
            void Replace(int[] olds, int edge)
            {
                var all = new SortedSet<int>();
                foreach (int e in olds) all.UnionWith(Originals(e));
                fate[edge] = all;
            }

            JoinGaps(closures, Replace, e => fate.Remove(e));
            _mergeObserver = (path, n) =>
            {
                Replace(path.ToArray(), n);
                Replace(path.Select(Conj).Reverse().ToArray(), Conj(n));
                foreach (int e in path)
                {
                    int c = Conj(e);
                    fate.Remove(e);
                    fate.Remove(c);
                }
            };
            try
            {
                CompressAllVertices();
            }
            finally
            {
                _mergeObserver = null;
            }

            var oldToNew = new Dictionary<int, int>();
            foreach (var (edge, originals) in fate.OrderBy(x => x.Key))
                foreach (int old in originals)
                    oldToNew[old] = edge;
            return oldToNew;
        }

        /// <summary><c>ConstructConsensus</c> of one edge pair: <c>PadGaps</c> (common trims; sequences longer than 400 are left out when enough shorter ones remain), then the consensus of the first 20.</summary>
        private SpadesGapInfo? ConsensusGap(List<SpadesGapInfo> group, int minWeight, bool contigs)
        {
            int startTrim = 0, endTrim = 0, longSequences = 0, shortSequences = 0;
            foreach (var gap in group)
            {
                if (gap.Filling.Length > LongSequenceLimit) longSequences++;
                else shortSequences++;
                startTrim = Math.Max(startTrim, gap.LeftTrim);
                endTrim = Math.Max(endTrim, gap.RightTrim);
            }

            bool excludeLong = shortSequences >= minWeight && shortSequences > longSequences;
            var kept = excludeLong ? group.Where(g => g.Filling.Length <= LongSequenceLimit).ToList() : group;
            if (excludeLong)
            {
                startTrim = kept.Max(g => g.LeftTrim);
                endTrim = kept.Max(g => g.RightTrim);
            }

            if (kept.Count < minWeight) return null;
            var variants = new List<string>();
            foreach (var gap in kept)
            {
                string left = _edges[gap.Left].Seq;
                var sb = new System.Text.StringBuilder();
                sb.Append(left, left.Length - startTrim, startTrim - gap.LeftTrim);
                sb.Append(gap.Filling);
                sb.Append(_edges[gap.Right].Seq, gap.RightTrim, endTrim - gap.RightTrim);
                variants.Add(sb.ToString());
                if (variants.Count == MaxConsensusReads) break;
            }

            string consensus;
            if (!contigs) consensus = SpadesPoa.Consensus(variants);
            else consensus = variants[0].Length < MaxContigsGapFill ? variants[0] : string.Empty;        // TrivialConsenus
            return new SpadesGapInfo(group[0].Left, group[0].Right, startTrim, endTrim, consensus);
        }

        /// <summary><c>MultiGapJoiner</c>: an edge that is closed at both ends is first split between the two trimmed ends; then <c>GapJoiner</c> clips the two edges and adds the edge <c>v1 + filling + v2</c> (no coverage).</summary>
        private void JoinGaps(List<SpadesGapInfo> gaps, Action<int[], int> replace, Action<int> delete)
        {
            // positions of the trimmed ends on the canonical edges: the "left" and the "right" trim of an edge
            var leftSplit = new SortedDictionary<int, (int Gap, int Position)>();
            var rightSplit = new SortedDictionary<int, (int Gap, int Position)>();
            void Note(int gap, int e, int position, SortedDictionary<int, (int, int)> primary, SortedDictionary<int, (int, int)> secondary)
            {
                var target = primary;
                if (e > Conj(e))
                {
                    e = Conj(e);
                    position = Length(e) - position;
                    target = secondary;
                }

                target.TryAdd(e, (gap, position));
            }

            for (int i = 0; i < gaps.Count; i++)
            {
                var gap = gaps[i];
                Note(i, gap.Left, Length(gap.Left) - gap.LeftTrim, rightSplit, leftSplit);
                Note(i, gap.Right, gap.RightTrim, leftSplit, rightSplit);
            }

            var ignored = new HashSet<int>();
            foreach (int e in leftSplit.Keys.Where(rightSplit.ContainsKey).ToList())
            {
                int l = leftSplit[e].Position, r = rightSplit[e].Position;
                if (r < l + 2)
                {
                    ignored.Add(leftSplit[e].Gap);
                    ignored.Add(rightSplit[e].Gap);
                    continue;
                }

                int conjugate = Conj(e);
                var (first, second) = SplitEdge(e, (l + r) / 2);
                replace(new[] { e }, first);
                replace(new[] { e }, second);
                replace(new[] { conjugate }, Conj(first));
                replace(new[] { conjugate }, Conj(second));
                delete(e);
                delete(conjugate);
                foreach (int i in new[] { leftSplit[e].Gap, rightSplit[e].Gap })
                {
                    var gap = gaps[i];
                    if (gap.Left == e) gap = gap with { Left = second };
                    else if (gap.Left == conjugate) gap = gap with { Left = Conj(first) };
                    if (gap.Right == e) gap = gap with { Right = first };
                    else if (gap.Right == conjugate) gap = gap with { Right = Conj(second) };
                    gaps[i] = gap;
                }
            }

            // ClipEnd: the last `trim` positions of an edge at a tip are cut off
            int ClipEnd(int e, int trim)
            {
                if (trim == 0) return e;
                int conjugate = Conj(e);
                var (first, second) = SplitEdge(e, Length(e) - trim);
                replace(new[] { e }, first);
                replace(new[] { conjugate }, Conj(first));
                delete(e);
                delete(conjugate);
                DeleteNow(second);
                return first;
            }

            for (int i = 0; i < gaps.Count; i++)
            {
                if (ignored.Contains(i)) continue;
                var gap = gaps[i];
                int start = ClipEnd(gap.Left, gap.LeftTrim);
                int end = Conj(ClipEnd(Conj(gap.Right), gap.RightTrim));
                SpadesVertex v1 = En(start), v2 = St(end);
                int added = AddPair(v1, v2, v1.Kmer + gap.Filling + v2.Kmer, 0);
                replace(Array.Empty<int>(), added);
                replace(Array.Empty<int>(), Conj(added));
            }
        }
    }
}
