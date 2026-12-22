using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;
using static Seqeron.Genomics.Alignment.SequenceAssembler.PeExtend;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// Mate-pair part of the SPAdes PathExtend stage (<c>sm_old_pe_2015</c> with <c>--hqmp</c> libraries): the unique-edge storages (<c>ScaffoldingUniqueEdgeAnalyzer</c>, <c>UsedUniqueStorage</c>),
    /// the <c>PairedLibConnectionCondition</c> / <c>AssemblyGraphConnectionCondition</c> over the raw index, <c>ExtensionChooser2015</c> and the <c>MatePairGapCloser</c> of the path polisher
    /// (ablab/spades v3.15.5 <c>common/modules/path_extend/scaffolder2015/*</c>, <c>common/assembly_graph/graph_support/scaff_supplementary.*</c>, <c>coverage_uniformity_analyzer.*</c>).
    /// </summary>
    internal static class PeMate
    {
        // ------------------------------------------------------------------ ScaffoldingUniqueEdgeStorage
        /// <summary><c>ScaffoldingUniqueEdgeStorage</c>: the edges (both strands) that are long and have a coverage close to the median coverage of the long edges.</summary>
        internal sealed class UniqueStorage
        {
            public readonly SortedSet<int> Edges = new();
            public int MinLength;
            public bool IsUnique(int e) => Edges.Contains(e);
            public bool Empty => Edges.Count == 0;
        }

        /// <summary><c>CoverageUniformityAnalyzer::CountMedianCoverage</c>: the coverage at which the edges longer than the bound, sorted by (coverage, length), reach half of their total length; -1 without such an edge.</summary>
        internal static double CountMedianCoverage(PeGraph g, long lengthBound)
        {
            var coverages = new List<(double Cov, long Len)>();
            long total = 0;
            foreach (int e in g.Edges)
            {
                if (g.Length(e) > lengthBound)
                {
                    coverages.Add((g.Coverage(e), g.Length(e)));
                    total += g.Length(e);
                }
            }

            if (total == 0) return -1.0;
            coverages.Sort(static (a, b) => a.Cov != b.Cov ? a.Cov.CompareTo(b.Cov) : a.Len.CompareTo(b.Len));
            int i = 0;
            long cur = 0;
            while (cur < total / 2 && i < coverages.Count)
            {
                cur += coverages[i].Len;
                i++;
            }

            return coverages[i - 1].Cov;
        }

        /// <summary><c>CoverageUniformityAnalyzer::UniformityFraction</c>: the share of the length of the edges longer than the bound whose coverage lies strictly within median * (1 +- variation).</summary>
        internal static double UniformityFraction(PeGraph g, long lengthBound, double allowedVariation, double medianCoverage)
        {
            long near = 0, far = 0;
            foreach (int e in g.Edges)
            {
                if (g.Length(e) <= lengthBound) continue;
                if (g.Coverage(e) < medianCoverage * (1 + allowedVariation) && g.Coverage(e) > medianCoverage * (1 - allowedVariation)) near += g.Length(e);
                else far += g.Length(e);
            }

            return near + far == 0 ? 0 : (double)near / (double)(near + far);
        }

        /// <summary>
        /// <c>ScaffoldingUniqueEdgeAnalyzer(gp, length_cutoff, max_relative_coverage)</c> + <c>FillUniqueEdgeStorage</c>. The constructor's <c>SetCoverageBasedCutoff</c> takes the coverage at index <c>i</c> (not <c>i - 1</c>) of the sorted long
        /// edges after the half-length loop; when that index is past the end the reference reads out of the vector (undefined): the last coverage is used. Without a long edge the median is uninitialised in the reference: no edge is unique.
        /// </summary>
        internal static UniqueStorage FillUniqueEdgeStorage(PeGraph g, long lengthCutoff, double relativeVariation)
        {
            var coverages = new List<(double Cov, long Len)>();
            long total = 0;
            foreach (int e in g.Edges)
            {
                if (g.Length(e) > lengthCutoff)
                {
                    coverages.Add((g.Coverage(e), g.Length(e)));
                    total += g.Length(e);
                }
            }

            double median = double.NaN;
            if (total != 0)
            {
                coverages.Sort(static (a, b) => a.Cov != b.Cov ? a.Cov.CompareTo(b.Cov) : a.Len.CompareTo(b.Len));
                int i = 0;
                long cur = 0;
                while (cur < total / 2 && i < coverages.Count)
                {
                    cur += coverages[i].Len;
                    i++;
                }

                median = coverages[Math.Min(i, coverages.Count - 1)].Cov;
            }

            var storage = new UniqueStorage { MinLength = (int)lengthCutoff };
            foreach (int e in g.Edges)
            {
                if (g.Length(e) >= lengthCutoff && g.Coverage(e) > median * (1 - relativeVariation) && g.Coverage(e) < median * (1 + relativeVariation))
                    storage.Edges.Add(e);
            }

            return storage;
        }

        // ------------------------------------------------------------------ UsedUniqueStorage
        /// <summary><c>UsedUniqueStorage</c>: the unique edges (and their conjugates) already used by a path of the launch.</summary>
        internal sealed class UsedUniqueStorage
        {
            private readonly HashSet<int> _used = new();
            private readonly Dictionary<long, HashSet<int>> _byPath = new();
            private readonly UniqueStorage _unique;
            private readonly PeGraph _g;

            public UsedUniqueStorage(UniqueStorage unique, PeGraph g) { _unique = unique; _g = g; }

            public bool UniqueCheckEnabled => !_unique.Empty;

            public void Insert(int e, long pathId)
            {
                if (!_unique.IsUnique(e)) return;
                _used.Add(e);
                _used.Add(_g.Conj(e));
                if (!_byPath.TryGetValue(pathId, out var set)) _byPath[pathId] = set = new HashSet<int>();
                set.Add(e);
                set.Add(_g.Conj(e));
            }

            public bool IsUsed(int e, long pathId) => _byPath.TryGetValue(pathId, out var set) && set.Contains(e);
            public bool IsUsed(int e) => _used.Contains(e);
            public bool IsUsedAndUnique(int e, long pathId) => _unique.IsUnique(e) && IsUsed(e, pathId);
            public bool IsUsedAndUnique(int e) => _unique.IsUnique(e) && IsUsed(e);

            /// <summary><c>UsedUniqueStorage::TryUseEdge</c>.</summary>
            public bool TryUseEdge(PePath path, int e, Gap gap)
            {
                if (UniqueCheckEnabled)
                {
                    if (IsUsedAndUnique(e))
                    {
                        // adding e would give "abce..abce" with a unique e: a cycle if the prefix equals the suffix
                        if (IsUsed(e, path.Id)) path.SetCycleOverlapping(path.FindFirst(e));
                        return false;
                    }

                    Insert(e, path.Id);
                }

                path.PushBack(e, gap);
                return true;
            }
        }

        // ------------------------------------------------------------------ connection conditions
        /// <summary><c>ConnectionCondition</c> as <c>ExtensionChooser2015</c> uses it: the unique edges connected with an edge (edge -> weight, ordered by edge id) and the median gap of a connection.</summary>
        internal interface IConnectionCondition
        {
            SortedDictionary<int, double> ConnectedWith(int e, UniqueStorage storage);
            int GetMedianGap(int e1, int e2);
        }

        /// <summary><c>PairedLibConnectionCondition(graph, lib, lib_index, min_read_count = 0)</c> (the mate-pair connection condition).</summary>
        internal sealed class PairedLibConnectionCondition : IConnectionCondition
        {
            private readonly PeGraph _g;
            private readonly PeLib _lib;
            public readonly int LeftDistDelta, RightDistDelta;

            public PairedLibConnectionCondition(PeGraph g, PeLib lib)
            {
                _g = g; _lib = lib;
                LeftDistDelta = lib.IsMax;
                RightDistDelta = Math.Max(5 * (int)lib.IsVariation, lib.IsMax);
            }

            public double GetWeight(int e1, int e2)
            {
                int len = _g.Length(e1);
                return _lib.CountPairedInfo(e1, e2, len - LeftDistDelta, len + RightDistDelta);
            }

            /// <summary><c>ConnectedWith(e)</c> restricted to the unique edges (<c>ConnectedWith(e, storage)</c>), ordered by edge id: edge -> weight of the points in the window.</summary>
            public SortedDictionary<int, double> ConnectedWith(int e, UniqueStorage storage)
            {
                var res = new SortedDictionary<int, double>();
                int len = _g.Length(e);
                foreach (int edge in _lib.FindJumpEdges(e, len - LeftDistDelta, len + RightDistDelta))
                {
                    double w = GetWeight(e, edge);
                    if (edge != e && edge != _g.Conj(e) && XMath.Ge(w, 0.0) && storage.IsUnique(edge)) res[edge] = w;
                }

                return res;
            }

            /// <summary><c>GetMedianGap</c>: the weighted median of the distances in the window minus the edge length; the reference sizes the vector with one default (0, 0.0) entry per point before appending.</summary>
            public int GetMedianGap(int e1, int e2)
            {
                var (distances, weights) = _lib.CountDistances(e1, e2);
                int len = _g.Length(e1);
                var h = new List<(int D, double W)>(distances.Count * 2);
                for (int i = 0; i < distances.Count; i++) h.Add((0, 0.0));
                for (int i = 0; i < distances.Count; i++)
                    if (distances[i] >= len - LeftDistDelta && distances[i] <= len + RightDistDelta) h.Add((distances[i], weights[i]));
                h.Sort(static (a, b) => a.D != b.D ? a.D.CompareTo(b.D) : a.W.CompareTo(b.W));
                double sum = 0.0, sum2 = 0.0;
                foreach (var x in h) sum += x.W;
                int j = 0;
                for (; j < h.Count; j++)
                {
                    sum2 += h[j].W;
                    if (sum2 * 2 > sum) break;
                }

                if (h.Count == 0) return 0;
                return h[Math.Min(j, h.Count - 1)].D - len;
            }
        }

        /// <summary><c>AssemblyGraphConnectionCondition(g, max_connection_length, unique_edges)</c>: the unique edges reachable from the end of an edge within the length bound.</summary>
        internal sealed class AssemblyGraphConnectionCondition
        {
            private readonly PeGraph _g;
            private readonly long _maxLength;
            private readonly HashSet<int> _interesting;
            private readonly Dictionary<int, HashSet<int>> _stored = new();

            public AssemblyGraphConnectionCondition(PeGraph g, long maxConnectionLength, UniqueStorage unique)
            {
                _g = g; _maxLength = maxConnectionLength; _interesting = new HashSet<int>(unique.Edges);
            }

            public HashSet<int> ConnectedWith(int e)
            {
                if (!_interesting.Contains(e)) throw new InvalidOperationException("VERIFY_MSG(interesting_edge_set_.find(e) != end) failed.");
                if (_stored.TryGetValue(e, out var cached)) return cached;
                var res = new HashSet<int>();
                _stored[e] = res;
                string end = _g.End(e);
                foreach (int connected in _g.Outgoing(end))
                    if (_interesting.Contains(connected)) res.Add(connected);
                var dj = new SpadesDistanceEstimation.Dijkstra(_g.G, _maxLength, int.MaxValue);
                dj.Run(end);
                foreach (var (v, dist) in dj.Dist)
                {
                    if (dist >= _maxLength) continue;
                    foreach (int connected in _g.Outgoing(v))
                        if (_interesting.Contains(connected)) res.Add(connected);
                }

                return res;
            }
        }

        // ------------------------------------------------------------------ ExtensionChooser2015
        /// <summary><c>ExtensionChooser2015</c>: from the last unique edge of a path the next unique edge confirmed by the mate pairs, if it is the only one and the best continuation of both.</summary>
        internal sealed class ExtensionChooser2015 : IExtensionChooser
        {
            private const int MinNQuantity = 10;
            private const int AbsoluteWeightThreshold = 2;
            private const double GraphConnectionBonus = 2;
            private readonly PeGraph _g;
            private readonly IConnectionCondition _lib;
            private readonly UniqueStorage _unique;
            private readonly double _relativeWeightThreshold;
            private readonly AssemblyGraphConnectionCondition _graphCondition;
            private readonly bool _useGraphConnectivity;

            public ExtensionChooser2015(PeGraph g, IConnectionCondition lib, UniqueStorage unique, double relativeThreshold, bool useGraphConnectivity)
            {
                _g = g; _lib = lib; _unique = unique; _relativeWeightThreshold = relativeThreshold; _useGraphConnectivity = useGraphConnectivity;
                _graphCondition = new AssemblyGraphConnectionCondition(g, 2L * unique.MinLength, unique);
            }

            public bool WeightCounterBased => false;

            private List<(int Edge, int Distance)> FindNextUniqueEdge(int from)
            {
                if (!_unique.IsUnique(from)) throw new InvalidOperationException("VERIFY(unique_edges_.IsUnique(from)) failed.");
                var result = new List<(int, int)>();
                var toSort = new List<(double Sum, int Edge, int Gap)>();
                foreach (var (e, w) in _lib.ConnectedWith(from, _unique))
                {
                    double sum = w;
                    if (sum < AbsoluteWeightThreshold) continue;
                    int gap = _lib.GetMedianGap(from, e);
                    if (_useGraphConnectivity && _graphCondition.ConnectedWith(from).Contains(e)) sum *= GraphConnectionBonus;
                    toSort.Add((sum, e, gap));
                }

                // sort(to_sort.rbegin(), to_sort.rend()): descending by (sum, edge, gap)
                toSort.Sort(static (a, b) =>
                {
                    int c = b.Sum.CompareTo(a.Sum);
                    if (c != 0) return c;
                    c = b.Edge.CompareTo(a.Edge);
                    return c != 0 ? c : b.Gap.CompareTo(a.Gap);
                });
                for (int j = 0; j < toSort.Count; j++)
                {
                    if (j == 0 || toSort[j].Sum * _relativeWeightThreshold > toSort[j - 1].Sum) result.Add((toSort[j].Edge, toSort[j].Gap));
                    else break;
                }

                return result;
            }

            public List<(int Edge, int Distance)> Filter(PePath path, List<(int Edge, int Distance)> edges)
            {
                int pos = -1;
                for (int i = path.Size - 1; i >= 0; i--)
                {
                    if (_unique.IsUnique(path.At(i))) { pos = i; break; }
                }

                var result = new List<(int Edge, int Distance)>();
                if (pos < 0) return result;
                int lastUnique = path.At(pos);
                result = FindNextUniqueEdge(lastUnique);
                if (result.Count == 1)
                {
                    // the gap shrinks by the edges that came after the last unique edge
                    result[0] = (result[0].Edge, result[0].Distance - (int)(path.LengthAt(pos) - _g.Length(lastUnique)));
                    var back = FindNextUniqueEdge(_g.Conj(result[0].Edge));
                    if (back.Count != 1 || _g.Conj(back[0].Edge) != lastUnique) result.Clear();
                }

                for (int i = 0; i < result.Count; i++)
                    if (result[i].Distance < MinNQuantity + _g.K) result[i] = (result[i].Edge, MinNQuantity + _g.K);
                return result;
            }
        }

        // ------------------------------------------------------------------ MatePairGapCloser
        /// <summary><c>MatePairGapCloser</c>: closes a gap after a path by following the edges of the bounded paths to the target that the mate pairs of the last unique edge prefer.</summary>
        internal sealed class MatePairGapCloser : PeResolve.TargetEdgeGapCloser
        {
            private const double WeightPriority = 5;
            private readonly PeLib _lib;
            private readonly UniqueStorage _storage;

            public MatePairGapCloser(PeGraph g, long maxPathLen, PeLib lib, UniqueStorage storage) : base(g, maxPathLen)
            {
                _lib = lib; _storage = storage;
            }

            private int FindNext(PePath path, HashSet<int> presentInPaths, string lastV, int target)
            {
                var candidates = new SortedDictionary<int, double>();
                foreach (int edge in G.Outgoing(lastV))
                    if (presentInPaths.Contains(edge)) candidates.TryAdd(edge, 0);
                if (candidates.Count <= 1)
                {
                    if (candidates.Count == 0 || candidates.First().Key == target) return -1;
                    return candidates.First().Key;
                }

                int i = path.Size - 1;
                for (; i >= 0; i--)
                    if (_storage.IsUnique(path.At(i))) break;
                if (i < 0) return -1;
                int lastUnique = path.At(i);
                foreach (int e in candidates.Keys.ToList())
                {
                    var (_, w) = _lib.CountDistances(lastUnique, e);
                    double sum = 0;
                    foreach (double x in w) sum += x;
                    candidates[e] = sum / (double)G.Length(e);
                }

                // std::sort by value, descending (at most 4 outgoing edges: insertion sort, stable)
                var toSort = candidates.Select(kv => (Edge: kv.Key, Value: kv.Value)).OrderByDescending(x => x.Value).ToList();
                if (toSort[0].Value > toSort[1].Value * WeightPriority && toSort[0].Edge != target) return toSort[0].Edge;
                return -1;
            }

            protected override Gap CloseGap(int target, Gap orig, PePath result)
            {
                string targetVertex = G.Start(target);
                if (orig.Value <= MinGap || orig.TrashPrevious > 0) return orig;
                var addition = new List<int>();
                int lastE = result.Back;
                string lastV = G.End(lastE);
                var dj = new SpadesDistanceEstimation.Dijkstra(G.G, MaxPathLen, 3000);
                dj.Run(lastV);
                var paths = new List<List<int>>();
                int code = SpadesDistanceEstimation.ProcessPaths(G.G, dj, lastV, targetVertex, 0, MaxPathLen, p => paths.Add(new List<int>(p)));
                if (code != 0) return orig;
                var present = new HashSet<int>();
                foreach (var p in paths) foreach (int e in p) present.Add(e);
                long total = 0;
                while (lastE != -1)
                {
                    lastE = FindNext(result, present, lastV, target);
                    if (lastE != -1)
                    {
                        lastV = G.End(lastE);
                        addition.Add(lastE);
                        total += G.Length(lastE);
                    }

                    if (total > MaxPathLen) return orig;
                }

                int len = (int)addition.Sum(e => (long)G.Length(e));
                var gap = new Gap(orig.Value - len, 0, 0, false);
                if (gap.Value < MinGap && addition.Count > 0)
                    gap = G.End(addition[^1]) != targetVertex ? new Gap(MinGap, 0, 0, false) : new Gap(0, 0, 0, false);
                foreach (int e in addition) result.PushBack(e);
                return gap;
            }
        }
    }
}
