namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region SPAdes mismatch correction (KmerMapper + BasicSequenceMapper + MismatchStatistics + MismatchShallNotPass)

    private sealed partial class SpadesGraph
    {
        /// <summary>
        /// <c>KmerMapper</c> (<c>modules/alignment/kmer_mapper.hpp</c>): map from literal (k+1)-mers of glued (removed) bulge edges to the (k+1)-mers of the
        /// edges they were glued onto. Maintained only by the <c>HandleGlue</c> event (<c>Merge</c>/<c>Split</c> do not touch it).
        /// </summary>
        private readonly Dictionary<ReadOnlyMemory<char>, ReadOnlyMemory<char>> _kmerMap = new(SpadesKmerSliceComparer.Instance);   // slices of the glued sequences

        /// <summary><c>KmerMapper::Substitute</c>: follow the chain of images to its root (a cycle would never end in SPAdes; here it is cut after |map| steps).</summary>
        private ReadOnlyMemory<char> SubstituteKmer(ReadOnlyMemory<char> kmer)
        {
            var current = kmer;
            for (int guard = 0; guard <= _kmerMap.Count && _kmerMap.TryGetValue(current, out var next); guard++)
                current = next;
            return current;
        }

        /// <summary><c>UniformPositionAligner::GetPosition</c>.</summary>
        private static long UniformPosition(long upperLength, long lowerLength, long upperPosition)
        {
            if (upperPosition * 2 + 1 >= upperLength)
                return (2 * upperPosition + 1) * lowerLength / (2 * upperLength);
            return lowerLength - 1 - UniformPosition(upperLength, lowerLength, upperLength - 1 - upperPosition);
        }

        /// <summary><c>KmerMapper::RemapKmers(old_s, new_s)</c> as called by <c>HandleGlue</c> (<c>k_</c> = graph k + 1).</summary>
        private void RemapKmers(string oldSeq, string newSeq)
        {
            int k1 = _k + 1;
            long oldLength = oldSeq.Length - k1 + 1, newLength = newSeq.Length - k1 + 1;
            var lookup = _kmerMap.GetAlternateLookup<ReadOnlySpan<char>>();
            for (int i = k1 - 1; i < oldSeq.Length; i++)
            {
                var oldSpan = oldSeq.AsSpan(i - k1 + 1, k1);
                if (lookup.ContainsKey(oldSpan)) continue;
                long oldOffset = i - k1 + 1;
                long newOffset = UniformPosition(oldLength, newLength, oldOffset);
                if (oldOffset * 2 + 1 == oldLength && newLength % 2 == 0)
                {
                    string middle = newSeq.Substring((int)(newLength / 2), k1 - 1);
                    if (string.CompareOrdinal(middle, ReverseComplement(middle)) < 0)
                        newOffset = newLength - 1 - newOffset;
                }

                var newSpan = newSeq.AsSpan((int)newOffset, k1);
                if (oldSpan.SequenceEqual(newSpan)) continue;
                ReadOnlyMemory<char> oldKmer = oldSeq.AsMemory((int)oldOffset, k1), newKmer = newSeq.AsMemory((int)newOffset, k1);
                if (_kmerMap.ContainsKey(newKmer))
                {
                    if (SubstituteKmer(newKmer).Span.SequenceEqual(oldKmer.Span)) _kmerMap.Remove(newKmer);
                    else continue;
                }

                _kmerMap[oldKmer] = newKmer;
            }
        }

        /// <summary><c>HandleGlue</c> of the paired applier: the glue and, unless the glued edge is self-conjugate, the conjugate glue.</summary>
        private void HandleGlue(int glued, int onto, bool selfConjugate)
        {
            SpadesEdge g = _edges[glued], o = _edges[onto];
            RemapKmers(g.Seq, o.Seq);
            if (!selfConjugate) RemapKmers(_edges[g.Conj].Seq, _edges[o.Conj].Seq);
        }

        private static int NuclCode(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };

        /// <summary>
        /// <c>EdgeIndex</c> (<c>EnsureBasicMapping</c>): the (k+1)-mers of the edges (both strands) with (edge, offset). Filled from the graph, a (k+1)-mer met twice (two edges made alike by corrected
        /// mismatches, or a palindromic one on an edge and its conjugate) is not in the index (<c>KmerFreeEdgeIndex</c>). After corrected mismatches it is the index SPAdes keeps attached and updates
        /// through the graph events (<see cref="SpadesAttachedEdgeIndex"/>).
        /// </summary>
        public Dictionary<ReadOnlyMemory<char>, (int edge, int offset)> BuildEdgeIndex()
        {
            if (_edgeIndex != null) return _edgeIndex.Snapshot();
            return FillEdgeIndex(EdgeIds);
        }

        /// <summary>
        /// <c>EdgeIndex::Refill</c> over <paramref name="edges"/> (which name both strands): every (k+1)-mer that occurs exactly once among them, with its (edge, offset). A (k+1)-mer met twice is
        /// NOT_FOUND (a repeated key falls through every level of the <c>boomphf</c> function, and <c>PutInIndex</c> removes an entry that is put again).
        /// </summary>
        private Dictionary<ReadOnlyMemory<char>, (int edge, int offset)> FillEdgeIndex(IEnumerable<int> edges)
        {
            int k1 = _k + 1;
            int windows = 0;        // sized once: growing the dictionary would allocate it several times over
            foreach (int e in edges) windows += Math.Max(0, _edges[e].Seq.Length - k1 + 1);
            var index = new Dictionary<ReadOnlyMemory<char>, (int edge, int offset)>(windows, SpadesKmerSliceComparer.Instance);
            var repeated = new List<ReadOnlyMemory<char>>();
            foreach (int e in edges)
            {
                string s = _edges[e].Seq;
                for (int off = 0; off + k1 <= s.Length; off++)
                {
                    var key = s.AsMemory(off, k1);
                    if (!index.TryAdd(key, (e, off))) repeated.Add(key);
                }
            }

            foreach (var key in repeated) index.Remove(key);
            return index;
        }

        /// <summary><c>KmerMapper::Normalize</c>: every key points to its root.</summary>
        public void NormalizeKmerMap()
        {
            var roots = new Dictionary<ReadOnlyMemory<char>, ReadOnlyMemory<char>>(SpadesKmerSliceComparer.Instance);
            foreach (var key in _kmerMap.Keys) roots[key] = SubstituteKmer(key);
            foreach (var (key, root) in roots) _kmerMap[key] = root;
        }

        /// <summary>
        /// <c>MismatchCorrection::run</c> (<c>projects/spades/mismatch_correction.cpp</c>): <c>EnsureBasicMapping</c> (edge index of the final graph, normalised k-mer map),
        /// <c>MismatchStatistics</c> (potential mismatch positions from the k-mer map, reads and their reverse complements mapped by <c>BasicSequenceMapper</c>) and
        /// <c>MismatchShallNotPass(gp, 2).ParallelStopAllMismatches(1)</c>. 
        /// </summary>
        public void CorrectMismatches(IReadOnlyList<string> reads, double relativeThreshold = 2.0)
        {
            ClearIdState();                                       // MismatchCorrection stage
            int k1 = _k + 1;
            var index = BuildEdgeIndex();
            NormalizeKmerMap();

            // MismatchStatistics::CollectPotentialMismatches
            var candidates = new Dictionary<int, HashSet<int>>();
            foreach (var (fromKmer, to) in _kmerMap)
            {
                var from = fromKmer.Span;
                var target = to.Span;
                if (!index.TryGetValue(to, out var pos)) continue;
                int cnt = 0;
                var quarter = new int[4];
                for (int i = 0; i < k1; i++)
                {
                    if (from[i] == target[i]) continue;
                    cnt++;
                    quarter[i * 4 / k1]++;
                }

                if (cnt == 0 || cnt > k1 / 3 || quarter[0] > k1 / 6 || quarter[3] > k1 / 6) continue;
                if (!candidates.TryGetValue(pos.edge, out var set)) candidates[pos.edge] = set = new HashSet<int>();
                for (int i = 0; i < k1; i++)
                    if (from[i] != target[i]) set.Add(pos.offset + i);
            }

            if (candidates.Count == 0) return;

            // BasicSequenceMapper over every read and its reverse complement, MismatchStatistics::ProcessSingleReadImpl
            var stats = new Dictionary<int, Dictionary<int, int[]>>();
            // blocks of reads are mapped in parallel (the graph is only read), the statistics are collected in the read order
            const int blockSize = 8192;
            var block = new (string Sequence, List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)> Ranges)[2 * Math.Min(blockSize, reads.Count)];
            for (int from = 0; from < reads.Count; from += blockSize)
            {
                int size = Math.Min(blockSize, reads.Count - from);
                Parallel.For(0, 2 * size, i =>
                {
                    string r = (i & 1) == 0 ? reads[from + i / 2] : ReverseComplement(reads[from + i / 2]);
                    block[i] = (r, MapSequence(r, k1, index));
                });
                for (int b = 0; b < 2 * size; b++)
                {
                    var (r, ranges) = block[b];
                    if (ranges.Count != 1) continue;
                    var (e, initStart, initEnd, mapStart, mapEnd) = ranges[0];
                    if (initEnd - initStart != mapEnd - mapStart) continue;
                    if (!candidates.TryGetValue(e, out var cand)) continue;
                    string edgeSeq = _edges[e].Seq;
                    int len = initEnd - initStart + _k;
                    int mismatches = 0;
                    for (int i = 0; i < len; i++)
                        if (r[initStart + i] != edgeSeq[mapStart + i]) mismatches++;
                    if (mismatches > _k / 3) continue;
                    for (int i = 0; i < len; i++)
                    {
                        int position = mapStart + i;
                        if (!cand.Contains(position)) continue;
                        if (!stats.TryGetValue(e, out var perEdge)) stats[e] = perEdge = new Dictionary<int, int[]>();
                        if (!perEdge.TryGetValue(position, out var counts)) perEdge[position] = counts = new int[4];
                        counts[NuclCode(r[initStart + i])]++;
                    }
                }
            }

            // MismatchShallNotPass::CorrectAllEdges: one edge of every conjugate pair, the first one ConstEdgeBegin meets (the vertices in id order, then their outgoing edges). The strand matters:
            // FindMismatches scans it forwards and skips k positions after a correction. Without reference vertex ids the lower edge id is taken.
            var positions = ReferenceVertexPositions();
            // the set is fixed before the first correction (a freed id may be taken by a new edge while the corrections are replayed)
            var chosen = EdgeIds.Where(e =>
            {
                var d = _edges[e];
                if (d.Conj == e) return true;
                int own = positions?.GetValueOrDefault(d.Start.Name, int.MaxValue) ?? int.MaxValue;
                int other = positions?.GetValueOrDefault(_edges[d.Conj].Start.Name, int.MaxValue) ?? int.MaxValue;
                return own == other ? e <= d.Conj : own < other;
            }).ToList();
            foreach (int e in chosen)
            {
                if (!_edges.TryGetValue(e, out var edge)) continue;
                if (!stats.TryGetValue(e, out var perEdge) || Related(edge.Start, edge.End)) continue;
                var chars = edge.Seq.ToCharArray();
                int length = Length(e);
                bool any = false;
                var positionsToCorrect = new List<int>();
                int next = _k;
                while (next < length)
                {
                    int i = next++;
                    var nc = perEdge.TryGetValue(i, out var c) ? c : new int[4];
                    int best = 0;
                    for (int j = 1; j < 4; j++)
                        if (nc[j] > nc[best]) best = j;
                    if (nc[best] > relativeThreshold * nc[NuclCode(edge.Seq[i])] + 1.0)
                    {
                        chars[i] = "ACGT"[best];
                        any = true;
                        positionsToCorrect.Add(i);
                        next = i + 1 + _k;
                    }
                }

                // CorrectNucl splits the edge around every mismatch, glues the corrected piece and compresses the chain again: the edge gets a new id and the attached edge index follows the events
                if (!any) continue;
                AttachEdgeIndex();
                CorrectNucls(e, positionsToCorrect, chars);
            }
        }

        /// <summary>
        /// The id of every vertex of the graph, i.e. its position in the reference graph's vertex iteration (vertex ids ascending). Null without reference ids (<see cref="SpadesEdgeIdOrder.SortedSequence"/>).
        /// </summary>
        public Dictionary<string, int>? ReferenceVertexPositions()
        {
            if (_vertexSlots == null) return null;
            var positions = new Dictionary<string, int>(_vertices.Count, StringComparer.Ordinal);
            foreach (var v in _vertices.Values)
                if (v.Id >= 0) positions.Add(v.Name, v.Id);
            return positions;
        }

        /// <summary><c>BasicSequenceMapper::MapSequence</c> (optimization on): the ranges (edge, read k-mer range, edge k-mer range) of one read.</summary>
        private List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)> MapSequence(
            string sequence, int k1, Dictionary<ReadOnlyMemory<char>, (int edge, int offset)> index)
        {
            var ranges = new List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)>();
            if (sequence.Length < k1) return ranges;

            var lookup = index.GetAlternateLookup<ReadOnlySpan<char>>();
            var mapped = _kmerMap.GetAlternateLookup<ReadOnlySpan<char>>();

            bool FindKmer(ReadOnlySpan<char> kmer, int kmerPos)
            {
                if (!lookup.TryGetValue(kmer, out var position)) return false;
                if (ranges.Count == 0 || ranges[^1].edge != position.edge || kmerPos != ranges[^1].initEnd || position.offset + 1 < ranges[^1].mapEnd)
                {
                    ranges.Add((position.edge, kmerPos, kmerPos + 1, position.offset, position.offset + 1));
                }
                else
                {
                    var last = ranges[^1];
                    ranges[^1] = (last.edge, last.initStart, kmerPos + 1, last.mapStart, position.offset + 1);
                }

                return true;
            }

            bool TryThread(ReadOnlySpan<char> kmer, int kmerPos)
            {
                var last = ranges[^1];
                int edgeLength = Length(last.edge);
                if (last.mapEnd < edgeLength)
                {
                    if (_edges[last.edge].Seq[last.mapEnd + k1 - 1] == kmer[k1 - 1])
                    {
                        ranges[^1] = (last.edge, last.initStart, last.initEnd + 1, last.mapStart, last.mapEnd + 1);
                        return true;
                    }
                }
                else
                {
                    char nucleotide = kmer[k1 - 1];
                    foreach (int next in Outs(En(last.edge)))
                    {
                        if (_edges[next].Seq[k1 - 1] != nucleotide) continue;
                        ranges.Add((next, kmerPos, kmerPos + 1, 0, 1));
                        return true;
                    }
                }

                return false;
            }

            // the k-mer map (KmerMapper) replaces a k-mer by its root; a k-mer without an entry stands for itself
            void FindSubstituted(ReadOnlySpan<char> kmer, int kmerPos)
            {
                if (mapped.TryGetValue(kmer, out var image)) FindKmer(SubstituteKmer(image).Span, kmerPos);
                else FindKmer(kmer, kmerPos);
            }

            bool ProcessKmer(ReadOnlySpan<char> kmer, int kmerPos, bool tryThread)
            {
                if (tryThread)
                {
                    if (!TryThread(kmer, kmerPos))
                    {
                        FindSubstituted(kmer, kmerPos);
                        return false;
                    }

                    return true;
                }

                if (mapped.ContainsKey(kmer))
                {
                    FindSubstituted(kmer, kmerPos);
                    return false;
                }

                return FindKmer(kmer, kmerPos);
            }

            bool thread = ProcessKmer(sequence.AsSpan(0, k1), 0, false);
            for (int i = k1; i < sequence.Length; i++)
                thread = ProcessKmer(sequence.AsSpan(i - k1 + 1, k1), i - k1 + 1, thread);
            return ranges;
        }
    }

    #endregion
}
