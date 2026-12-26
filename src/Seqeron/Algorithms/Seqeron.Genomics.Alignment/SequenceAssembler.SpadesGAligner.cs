namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// <c>sensitive_aligner::GAligner</c> of SPAdes 3.15.5 (<c>modules/alignment/pacbio/{pac_index.hpp,g_aligner.cpp,gap_filler.cpp}</c>, <c>modules/alignment/gap_info.hpp</c>), the aligner of the
    /// <c>--pacbio</c> / <c>--nanopore</c> / <c>--sanger</c> / <c>--untrusted-contigs</c> libraries: BWA-mem hits of the read on the canonical edges (<c>AlignmentMode::PacBio</c> / <c>Ont2D</c>: one option set,
    /// secondary hits kept), the hit filters, the colouring of the hits into chains that are consistent in the graph, and between two hits of a chain the path of the graph whose sequence has the smallest edit
    /// distance to the read (<c>PathProcessor</c> within the length limits of the read gap). Reads and contigs that end at a tip and continue at another tip give <c>GapDescription</c>s.
    /// The values are those of the <c>pacbio_processor</c> block of <c>config.info</c>. <c>restore_ends</c> (off in the pipeline) and the Dijkstra gap filler (<c>run_dijkstra</c> false) are never used.
    /// </summary>
    internal sealed class SpadesGAligner
    {
        // config.info pacbio_processor, and the values of rna_mode.info when rna is set
        private readonly bool _rna;
        private int InternalLengthCutoff => _rna ? 100 : 200;
        private const double CompressionCutoff = 0.6;
        private const double PathLimitStretching = 1.3;
        private const double PathLimitPressing = 0.7;
        private int MaxPathInDijkstra => _rna ? 5000 : 15000;
        private int MaxVertexInDijkstra => _rna ? 1000 : 2000;
        private const int MaxContigsGapLength = 10000;
        private const int ShortSpuriousLength = 500;
        private const int SimilarityLength = 200;

        private readonly SpadesDeGraph _g;
        private readonly SpadesBwaMapper _mapper;
        private readonly Dictionary<(string, string), long> _distances = new();

        public SpadesGAligner(SpadesDeGraph g, BwaLrand48 random, bool rna = false)
        {
            _g = g;
            _rna = rna;
            _mapper = new SpadesBwaMapper(g, random, BwaMemOptions.SpadesPacBio, skipSecondary: false);
        }

        /// <summary><c>MappingInstance</c>: a position on an edge and in the read (k-mer based).</summary>
        private readonly record struct Point(int Edge, int Read);

        /// <summary><c>QualityRange</c> of a BWA hit (two positions; the first is the first trustable one, the second the last).</summary>
        private sealed record QRange(int EdgeId, Point Start, Point End, double Quality)
        {
            public int AverageRead => (Start.Read + End.Read) / 2;
            public int Size => End.Edge - Start.Edge;
        }

        private sealed class RangeOrder : IComparer<QRange>
        {
            public static readonly RangeOrder Instance = new();

            public int Compare(QRange? a, QRange? b)
            {
                int c = a!.AverageRead.CompareTo(b!.AverageRead);
                if (c != 0) return c;
                c = a.EdgeId.CompareTo(b.EdgeId);
                if (c != 0) return c;
                c = a.Start.Edge != b.Start.Edge ? a.Start.Edge.CompareTo(b.Start.Edge) : a.Start.Read.CompareTo(b.Start.Read);
                if (c != 0) return c;
                return a.End.Edge != b.End.Edge ? a.End.Edge.CompareTo(b.End.Edge) : a.End.Read.CompareTo(b.End.Read);
            }
        }

        private readonly record struct Hit(int Edge, int InitStart, int InitEnd, int MapStart, int MapEnd, double Quality);

        /// <summary><c>Range::Intersect</c> (closed intervals).</summary>
        private static bool Intersect(Hit a, Hit b)
            => (a.InitStart <= b.InitStart && b.InitStart <= a.InitEnd) || (a.InitStart <= b.InitEnd && b.InitEnd <= a.InitEnd) || (b.InitStart <= a.InitStart && a.InitStart <= b.InitEnd);

        /// <summary><c>FilterSpuriousAlignments</c>: a short hit that leaves much more unaligned read and edge around it than it covers is dropped.</summary>
        private List<Hit> FilterSpurious(List<Hit> hits, int seqLength)
        {
            var res = new List<Hit>();
            foreach (var h in hits)
            {
                long left = Math.Min(h.InitStart, h.MapStart);
                long right = Math.Min(seqLength - h.InitEnd - _g.K, _g.Length(h.Edge) - h.MapEnd);
                long length = h.InitEnd - h.InitStart;
                if (!(length < ShortSpuriousLength && (length + _g.K) * 2 < left + right)) res.Add(h);
            }

            return res;
        }

        /// <summary><c>FilterShortAlignments</c>: hits longer than <c>internal_length_cutoff</c> that are not mostly covered by hits of comparable quality; otherwise the single best hit (length times quality).</summary>
        private List<Hit> FilterShort(List<Hit> hits)
        {
            var res = new List<Hit>();
            var limits = new List<(long Pos, int Delta)>();
            for (int i = 0; i < hits.Count; i++)
            {
                var a = hits[i];
                long length = a.InitEnd - a.InitStart;
                if (length <= InternalLengthCutoff) continue;
                limits.Clear();
                for (int j = 0; j < hits.Count; j++)
                {
                    var b = hits[j];
                    if (i == j || !Intersect(a, b) || !(a.Quality * 0.7 < b.Quality)) continue;
                    if (_rna && !UndirectedCloseInGraph(a.Edge, b.Edge)) continue;        // pacbio_processor.rna_filtering
                    limits.Add((Math.Max(a.InitStart, b.InitStart) - a.InitStart, 1));
                    limits.Add((Math.Min(a.InitEnd, b.InitEnd) - a.InitStart, -1));
                }

                limits.Sort();
                long covered = 0;
                if (limits.Count > 0)
                {
                    int layers = limits[0].Delta;
                    for (int j = 1; j < limits.Count; j++)
                    {
                        if (layers > 0) covered += limits[j].Pos - limits[j - 1].Pos;
                        layers += limits[j].Delta;
                    }
                }

                if (covered * 2 < length) res.Add(a);
            }

            if (res.Count == 0)
            {
                int best = -1;
                for (int i = 0; i < hits.Count; i++)
                    if (best == -1 || (double)(hits[i].InitEnd - hits[i].InitStart) * hits[i].Quality > (double)(hits[best].InitEnd - hits[best].InitStart) * hits[best].Quality) best = i;
                if (best != -1) res.Add(hits[best]);
            }

            return res;
        }

        /// <summary><c>UndirectedCloseInGraph</c>: a vertex of one edge is less than 1000 bases from a vertex of the other when edge directions are ignored (at most 500 vertices are visited).</summary>
        private bool UndirectedCloseInGraph(int a, int b)
        {
            const long distant = 1000;
            const int maxVertices = 500;
            var targets = new[] { _g.Start(b), _g.End(b) };
            foreach (string source in new[] { _g.Start(a), _g.End(a) })
            {
                var distance = new Dictionary<string, long>(StringComparer.Ordinal) { [source] = 0 };
                var queue = new PriorityQueue<string, long>();
                queue.Enqueue(source, 0);
                var done = new HashSet<string>(StringComparer.Ordinal);
                while (done.Count < maxVertices && queue.TryDequeue(out string? v, out long d))
                {
                    if (!done.Add(v)) continue;
                    foreach (var (e, next) in _g.Outgoing(v).Select(e => (e, _g.End(e))).Concat(_g.Incoming(v).Select(e => (e, _g.Start(e)))))
                    {
                        long candidate = d + _g.Length(e);
                        if (candidate > distant || (distance.TryGetValue(next, out long old) && old <= candidate)) continue;
                        distance[next] = candidate;
                        queue.Enqueue(next, candidate);
                    }
                }

                if (targets.Any(t => distance.TryGetValue(t, out long d) && d < distant)) return true;
            }

            return false;
        }

        private List<QRange> BwaClusters(string read)
        {
            var set = new SortedSet<QRange>(RangeOrder.Instance);
            if (read.Length < _g.K) return set.ToList();
            var hits = _mapper.AlignSequenceWithQuality(read)
                .Select(m => new Hit(m.edge, m.initStart, m.initEnd, m.mapStart, m.mapEnd, m.quality)).ToList();
            foreach (var h in FilterShort(FilterSpurious(hits, read.Length)))
            {
                if (h.MapStart >= h.MapEnd || h.InitStart >= h.InitEnd) continue;
                set.Add(new QRange(h.Edge, new Point(h.MapStart, h.InitStart), new Point(h.MapEnd, h.InitEnd), h.Quality));
            }

            return set.ToList();
        }

#pragma warning disable S2234 // the reference recurses with the two points swapped
        private bool Similar(Point a, Point b, int aLength, int bLength)
        {
            if (b.Read < a.Read) return Similar(b, a, bLength, aLength);
            if (b.Read == a.Read) return Math.Abs(b.Edge - a.Edge) < 2;
            return ((b.Edge - a.Edge >= (b.Read - a.Read) * CompressionCutoff) && ((b.Edge - a.Edge) * CompressionCutoff <= (b.Read - a.Read)))
                   || (aLength > SimilarityLength && bLength > SimilarityLength && (b.Read - a.Read) < aLength + bLength && (b.Edge - a.Edge) < aLength + bLength);
        }

        private static bool SimilarInGraph(Point a, Point b, int shift)
        {
            if (b.Read + shift < a.Read) return SimilarInGraph(b, a, -shift);
            if (b.Read == a.Read) return Math.Abs(b.Edge + shift - a.Edge) < 2;
            return (b.Edge + shift - a.Edge) * CompressionCutoff <= Math.Max(b.Read - a.Read, 3);
        }

#pragma warning restore S2234

        private long Distance(string start, string end)
        {
            if (_distances.TryGetValue((start, end), out long cached)) return cached;
            var dj = new SpadesDistanceEstimation.Dijkstra(_g, MaxPathInDijkstra, MaxVertexInDijkstra);
            dj.Run(start);
            long result = dj.Dist.TryGetValue(end, out long d) ? d : -1;
            _distances[(start, end)] = result;
            return result;
        }

        private bool IsConsistent(QRange a, QRange b)
        {
            if (a.EdgeId == b.EdgeId && Similar(a.End, b.Start, a.End.Read - a.Start.Read, b.End.Read - b.Start.Read)) return true;
            if (a.End.Read + MaxPathInDijkstra < b.Start.Read) return false;
            long result = Distance(_g.End(a.EdgeId), _g.Start(b.EdgeId));
            if (result < 0) return false;
            result += _g.Length(a.EdgeId);
            if (SimilarInGraph(a.End, b.Start, (int)result)) return true;
            return -a.End.Edge + (int)result + b.Start.Edge <= b.Start.Read - a.End.Read + 2 * _g.K && InternalLengthCutoff > 2 * _g.K;
        }

        /// <summary><c>PacBioMappingIndex::GetChainingPaths</c> (with <c>GetRangedColors</c>): the heaviest consistent chain of hits takes a colour, the hits between its members are deleted, and so on; every colour is cut where two neighbours are not consistent.</summary>
        private List<List<QRange>> ChainingPaths(string read)
        {
            const int undefined = -1, deleted = -2;
            var ranges = BwaClusters(read);
            int len = ranges.Count;
            var colors = new int[len];
            Array.Fill(colors, undefined);
            var size = new double[len];
            for (int i = 0; i < len; i++) size[i] = ranges[i].Size * ranges[i].Quality;
            var table = new bool[len, len];
            for (int i = 0; i < len; i++)
                for (int j = i + 1; j < len; j++)
                    table[i, j] = IsConsistent(ranges[i], ranges[j]);

            var maxSize = new double[len];
            var prev = new int[len];
            while (true)
            {
                for (int i = 0; i < len; i++) { maxSize[i] = 0; prev[i] = -1; }
                for (int i = 0; i < len; i++)
                {
                    if (colors[i] != undefined) continue;
                    maxSize[i] = size[i];
                    for (int j = 0; j < i; j++)
                    {
                        if (colors[j] != -1) continue;
                        if (table[j, i] && XMath.Ls(maxSize[i], size[i] + maxSize[j]))
                        {
                            maxSize[i] = maxSize[j] + size[i];
                            prev[i] = j;
                        }
                    }
                }

                double best = 0;
                int maxi = -1;
                for (int j = 0; j < len; j++)
                {
                    if (XMath.Gr(maxSize[j], best))
                    {
                        best = maxSize[j];
                        maxi = j;
                    }
                }

                if (maxi == -1) break;
                int color = maxi;
                colors[maxi] = color;
                int realMaxi = maxi, minI = maxi;
                while (prev[maxi] != -1)
                {
                    minI = maxi;
                    maxi = prev[maxi];
                    colors[maxi] = color;
                }

                for (; realMaxi >= minI; realMaxi--)
                    if (colors[realMaxi] == undefined) colors[realMaxi] = deleted;
            }

            var res = new List<List<QRange>>();
            for (int i = 0; i < len; i++)
            {
                if (colors[i] == deleted) continue;
                var path = new List<QRange>();
                int color = colors[i];
                for (int j = 0; j < len; j++)
                {
                    if (colors[j] != color) continue;
                    path.Add(ranges[j]);
                    colors[j] = deleted;
                }

                int from = 0;
                for (int at = 0; at < path.Count; at++)
                {
                    if (at + 1 == path.Count || !IsConsistent(path[at], path[at + 1]))
                    {
                        res.Add(path.GetRange(from, at + 1 - from));
                        from = at + 1;
                    }
                }
            }

            return res;
        }

        /// <summary><c>GetPathLimits</c>: the graph path length limits of a read gap; <c>null</c> = no path may be searched.</summary>
        private (int Min, int Max)? PathLimits(QRange a, QRange b, int startAdd, int endAdd)
        {
            int seqLength = b.Start.Read - a.End.Read;
            int min = Math.Max((int)Math.Floor((seqLength - _g.K) * PathLimitPressing), 0);
            long stretched = seqLength + 2L * _g.K;
            if (stretched < 0) return null;        // the reference converts a wrapped size_t: INT_MIN, a negative maximum
            int max = (int)(stretched * PathLimitStretching);
            return (Math.Max(min - (startAdd + endAdd), 0), Math.Max(max - (startAdd + endAdd), 0));
        }

        /// <summary><c>GapFiller::Run</c> (brute force): among the graph paths from the end of <paramref name="first"/> to the start of <paramref name="last"/> within the limits, the one whose sequence, with the flanks of the two edges, has the smallest edit distance to the read gap; <c>null</c> = not closed.</summary>
        private List<int>? FillGap(string readGap, int first, int firstPosition, int last, int lastPosition, int minLength, int maxLength)
        {
            string start = _g.End(first), end = _g.Start(last);
            var dj = new SpadesDistanceEstimation.Dijkstra(_g, maxLength, 3000);
            dj.Run(start);
            var paths = new List<List<int>>();
            int error = SpadesDistanceEstimation.ProcessPaths(_g, dj, start, end, minLength, maxLength, p => paths.Add(new List<int>(p)));
            if (paths.Count == 0 || readGap.Length > MaxContigsGapLength) return null;
            string head = _g.Sequence(first).Substring(firstPosition, _g.Length(first) - firstPosition);
            string tail = _g.Sequence(last)[..lastPosition];
            int best = -1, bestScore = int.MaxValue;
            for (int i = 0; i < paths.Count; i++)
            {
                string candidate = head + PathString(paths[i]) + tail;
                int score = ApproximateMatcher.EditDistance(candidate, readGap);
                if (score < bestScore)
                {
                    bestScore = score;
                    best = i;
                }
            }

            if (best < 0 || error != 0) return null;
            var full = new List<int> { first };
            full.AddRange(paths[best]);
            full.Add(last);
            return full;
        }

        /// <summary><c>GapFiller::PathToString</c>: the merged path sequence without its last k bases.</summary>
        private string PathString(List<int> path)
        {
            var sb = new System.Text.StringBuilder();
            foreach (int e in path) sb.Append(_g.Sequence(e), 0, _g.Length(e));
            return sb.ToString();
        }

        /// <summary><c>GAligner::FillGapsInCluster</c>: the chain becomes edge paths; a gap that cannot be filled splits it.</summary>
        private List<List<int>> FillGapsInCluster(List<QRange> cluster, string read)
        {
            var result = new List<List<int>>();
            var edges = new List<int>();
            QRange? previous = null;
            for (int i = 0; i < cluster.Count;)
            {
                var cur = cluster[i];
                if (previous != null)
                {
                    int previousEdge = previous.EdgeId;
                    var first = cur.Start;
                    var last = previous.End;
                    double readGap = first.Read - last.Read;
                    double stretched = (double)(first.Edge + _g.K) + (_g.Length(previousEdge) - last.Edge) * PathLimitStretching;
                    string startVertex = _g.End(previousEdge), endVertex = _g.Start(cur.EdgeId);
                    if (startVertex != endVertex || readGap > stretched)
                    {
                        var limits = PathLimits(previous, cur, first.Edge, _g.Length(previousEdge) - last.Edge);
                        List<int>? intermediate = null;
                        if (limits != null)
                        {
                            int seqStart = last.Read, seqEnd = Math.Max(first.Read, last.Read);
                            int to = Math.Min(seqEnd, read.Length);
                            intermediate = FillGap(read.Substring(seqStart, to - seqStart), previousEdge, last.Edge, cur.EdgeId, first.Edge, limits.Value.Min, limits.Value.Max);
                        }

                        if (intermediate == null)
                        {
                            result.Add(edges);
                            edges = new List<int>();
                            previous = null;
                            continue;
                        }

                        edges.RemoveAt(edges.Count - 1);
                        edges.AddRange(intermediate);
                        edges.RemoveAt(edges.Count - 1);
                    }
                }

                edges.Add(cur.EdgeId);
                previous = cur;
                i++;
            }

            if (edges.Count > 0) result.Add(edges);
            return result;
        }

        private bool IsTip(string vertex) => _g.Incoming(vertex).Count + _g.Outgoing(vertex).Count == 1;

        /// <summary><c>GAligner::GetReadAlignment</c>: the edge paths of a read (or contig) and the gap descriptions between consecutive alignments at tips.</summary>
        public (List<List<int>> Paths, List<SpadesGapInfo> Gaps) Align(string read)
        {
            var paths = new List<List<int>>();
            var startClusters = new List<QRange>();
            var endClusters = new List<QRange>();
            var blocked = new List<bool>();
            foreach (var cluster in ChainingPaths(read))
            {
                var sorted = cluster.OrderBy(r => r.AverageRead).ToList();
                foreach (var edges in FillGapsInCluster(sorted, read))
                {
                    if (edges.Count == 0) continue;
                    startClusters.Add(sorted[0]);
                    endClusters.Add(sorted[^1]);
                    paths.Add(edges);
                    blocked.Add(true);
                }

                if (blocked.Count > 0) blocked[^1] = false;
            }

            var gaps = new List<SpadesGapInfo>();
            for (int i = 0; i + 1 < paths.Count; i++)
            {
                if (blocked[i]) continue;
                int before = paths[i][^1], after = paths[i + 1][0];
                if (before == after || before == _g.Conj(after)) continue;
                if (!(IsTip(_g.End(before)) && IsTip(_g.Start(after)))) continue;
                QRange a = endClusters[i], b = startClusters[i + 1];
                if (a.End.Read >= b.Start.Read) continue;
                var gap = SpadesGapInfo.TryCreate(_g, read, a.End.Read + _g.K, b.Start.Read, a.EdgeId, a.End.Edge, b.EdgeId, b.Start.Edge);
                if (gap != null) gaps.Add(gap);
            }

            return (paths, gaps);
        }
    }

    /// <summary><c>omnigraph::GapDescription</c> with a filling sequence: the trims of the two edges and the sequence between them.</summary>
    internal sealed record SpadesGapInfo(int Left, int Right, int LeftTrim, int RightTrim, string Filling)
    {
        /// <summary><c>CreateGapInfoTryFixOverlap</c>: overlapping alignments are shrunk (left first, then right) until the read sequence between them is not empty; <c>null</c> = not possible.</summary>
        public static SpadesGapInfo? TryCreate(SpadesDeGraph g, string read, int seqStart, int seqEnd, int left, int leftOffset, int right, int rightOffset)
        {
            if (seqStart >= seqEnd)
            {
                int overlap = seqStart - seqEnd + 1;
                int shift = Math.Min(overlap, leftOffset - 1);
                seqStart -= shift;
                leftOffset -= shift;
            }

            if (seqStart >= seqEnd)
            {
                int overlap = seqStart - seqEnd + 1;
                int shift = Math.Min(overlap, g.Length(right) - rightOffset - 1);
                seqEnd += shift;
                rightOffset += shift;
            }

            if (seqStart >= seqEnd || seqStart < 0 || seqEnd > read.Length) return null;
            return new SpadesGapInfo(left, right, g.Length(left) - leftOffset, rightOffset, read.Substring(seqStart, seqEnd - seqStart));
        }
    }
}
