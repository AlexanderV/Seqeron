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
        private readonly Dictionary<string, string> _kmerMap = new(StringComparer.Ordinal);

        /// <summary><c>KmerMapper::Substitute</c>: follow the chain of images to its root (a cycle would never end in SPAdes; here it is cut after |map| steps).</summary>
        private string SubstituteKmer(string kmer)
        {
            string current = kmer;
            for (int guard = 0; guard <= _kmerMap.Count && _kmerMap.TryGetValue(current, out string? next); guard++)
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
            for (int i = k1 - 1; i < oldSeq.Length; i++)
            {
                string oldKmer = oldSeq.Substring(i - k1 + 1, k1);
                if (_kmerMap.ContainsKey(oldKmer)) continue;
                long oldOffset = i - k1 + 1;
                long newOffset = UniformPosition(oldLength, newLength, oldOffset);
                if (oldOffset * 2 + 1 == oldLength && newLength % 2 == 0)
                {
                    string middle = newSeq.Substring((int)(newLength / 2), k1 - 1);
                    if (string.CompareOrdinal(middle, ReverseComplement(middle)) < 0)
                        newOffset = newLength - 1 - newOffset;
                }

                string newKmer = newSeq.Substring((int)newOffset, k1);
                if (oldKmer == newKmer) continue;
                if (_kmerMap.ContainsKey(newKmer))
                {
                    if (SubstituteKmer(newKmer) == oldKmer) _kmerMap.Remove(newKmer);
                    else continue;
                }

                _kmerMap[oldKmer] = newKmer;
            }
        }

        /// <summary><c>HandleGlue</c> of the paired applier: the glue and, unless the glued edge is self-conjugate, the conjugate glue.</summary>
        private void HandleGlue(string glued, string onto, bool selfConjugate)
        {
            RemapKmers(glued, onto);
            if (!selfConjugate) RemapKmers(ReverseComplement(glued), ReverseComplement(onto));
        }

        private static int NuclCode(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };

        /// <summary>
        /// <c>EdgeIndex</c> of the final graph (<c>EnsureBasicMapping</c>): every (k+1)-mer of every edge (both strands) with (edge, offset); a k-mer on two edges (palindromic k-mers) resolves to the lowest edge id.
        /// </summary>
        public Dictionary<string, (int edge, int offset)> BuildEdgeIndex()
        {
            int k1 = _k + 1;
            var index = new Dictionary<string, (int edge, int offset)>(StringComparer.Ordinal);
            var repeated = new List<string>();
            foreach (int e in EdgeIds)
            {
                string s = _edges[e].Seq;
                for (int off = 0; off + k1 <= s.Length; off++)
                {
                    string key = s.Substring(off, k1);
                    if (!index.TryAdd(key, (e, off)) && UniqueKmerIndex) repeated.Add(key);
                }
            }

            foreach (string key in repeated) index.Remove(key);
            return index;
        }

        /// <summary>
        /// <c>KmerFreeEdgeIndex::PutInIndex</c>: a (k+1)-mer met twice (possible once corrected mismatches made two edges alike) is removed from the index. Set for <c>--rna</c>; the other modes of this port
        /// keep the first occurrence.
        /// </summary>
        public bool UniqueKmerIndex { get; set; }

        /// <summary><c>KmerMapper::Normalize</c>: every key points to its root.</summary>
        public void NormalizeKmerMap()
        {
            var roots = new Dictionary<string, string>(StringComparer.Ordinal);
            foreach (string key in _kmerMap.Keys) roots[key] = SubstituteKmer(key);
            foreach (var (key, root) in roots) _kmerMap[key] = root;
        }

        /// <summary>
        /// <c>MismatchCorrection::run</c> (<c>projects/spades/mismatch_correction.cpp</c>): <c>EnsureBasicMapping</c> (edge index of the final graph, normalised k-mer map),
        /// <c>MismatchStatistics</c> (potential mismatch positions from the k-mer map, reads and their reverse complements mapped by <c>BasicSequenceMapper</c>) and
        /// <c>MismatchShallNotPass(gp, 2).ParallelStopAllMismatches(1)</c>. 
        /// </summary>
        public void CorrectMismatches(IReadOnlyList<string> reads, double relativeThreshold = 2.0, bool replayEdgeIds = false)
        {
            int k1 = _k + 1;
            var index = BuildEdgeIndex();
            NormalizeKmerMap();

            // MismatchStatistics::CollectPotentialMismatches
            var candidates = new Dictionary<int, HashSet<int>>();
            foreach (var (from, to) in _kmerMap)
            {
                if (!index.TryGetValue(to, out var pos)) continue;
                int cnt = 0;
                var quarter = new int[4];
                for (int i = 0; i < k1; i++)
                {
                    if (from[i] == to[i]) continue;
                    cnt++;
                    quarter[i * 4 / k1]++;
                }

                if (cnt == 0 || cnt > k1 / 3 || quarter[0] > k1 / 6 || quarter[3] > k1 / 6) continue;
                if (!candidates.TryGetValue(pos.edge, out var set)) candidates[pos.edge] = set = new HashSet<int>();
                for (int i = 0; i < k1; i++)
                    if (from[i] != to[i]) set.Add(pos.offset + i);
            }

            if (candidates.Count == 0) return;

            // BasicSequenceMapper over every read and its reverse complement, MismatchStatistics::ProcessSingleReadImpl
            var stats = new Dictionary<int, Dictionary<int, int[]>>();
            foreach (string read in reads)
            {
                foreach (string r in new[] { read, ReverseComplement(read) })
                {
                    var ranges = MapSequence(r, k1, index);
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
                int own = positions?.GetValueOrDefault(d.Start, int.MaxValue) ?? int.MaxValue;
                int other = positions?.GetValueOrDefault(_edges[d.Conj].Start, int.MaxValue) ?? int.MaxValue;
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

                // CorrectNucl splits the edge around the mismatch, glues the corrected piece and compresses the chain again: the net effect is the substituted edge
                if (!any) continue;
                if (replayEdgeIds)
                {
                    CorrectNucls(e, positionsToCorrect, chars);
                    continue;
                }

                string fixedSeq = new string(chars);
                edge.Seq = fixedSeq;
                if (edge.Conj != e) _edges[edge.Conj].Seq = ReverseComplement(fixedSeq);
            }

        }

        /// <summary>
        /// The id of every vertex of the graph, i.e. its position in the reference graph's vertex iteration (vertex ids ascending). Null without reference ids (<see cref="SpadesEdgeIdOrder.SortedSequence"/>).
        /// </summary>
        public Dictionary<string, int>? ReferenceVertexPositions() => _vertexSlots == null ? null : new Dictionary<string, int>(_vertexIds, StringComparer.Ordinal);

        /// <summary><c>BasicSequenceMapper::MapSequence</c> (optimization on): the ranges (edge, read k-mer range, edge k-mer range) of one read.</summary>
        private List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)> MapSequence(
            string sequence, int k1, Dictionary<string, (int edge, int offset)> index)
        {
            var ranges = new List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)>();
            if (sequence.Length < k1) return ranges;

            bool FindKmer(string kmer, int kmerPos)
            {
                if (!index.TryGetValue(kmer, out var position)) return false;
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

            bool TryThread(string kmer, int kmerPos)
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
                    foreach (int next in Outs(En(last.edge)))
                    {
                        if (_edges[next].Seq[k1 - 1] != kmer[k1 - 1]) continue;
                        ranges.Add((next, kmerPos, kmerPos + 1, 0, 1));
                        return true;
                    }
                }

                return false;
            }

            bool ProcessKmer(string kmer, int kmerPos, bool tryThread)
            {
                if (tryThread)
                {
                    if (!TryThread(kmer, kmerPos))
                    {
                        FindKmer(SubstituteKmer(kmer), kmerPos);
                        return false;
                    }

                    return true;
                }

                if (_kmerMap.ContainsKey(kmer))
                {
                    FindKmer(SubstituteKmer(kmer), kmerPos);
                    return false;
                }

                return FindKmer(kmer, kmerPos);
            }

            bool thread = ProcessKmer(sequence.Substring(0, k1), 0, false);
            for (int i = k1; i < sequence.Length; i++)
                thread = ProcessKmer(sequence.Substring(i - k1 + 1, k1), i - k1 + 1, thread);
            return ranges;
        }
    }

    #endregion
}
