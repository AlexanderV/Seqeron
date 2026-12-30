using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>Paired library view, ideal paired info, weight counter, extension choosers and path extenders of the SPAdes PathExtend stage (<c>sm_old_pe_2015</c>, paired-end libraries).</summary>
    internal static partial class PeExtend
    {
        // ------------------------------------------------------------------ PairedInfoLibrary + IdealPairInfoCounter
        internal sealed class PeLib
        {
            public readonly PeGraph G;
            public readonly int K, ReadLength, LibraryIndex;
            public readonly long TotalNucleotides;
            public readonly int InsertSize, IsMin, IsMax;
            public readonly double IsVariation;
            private readonly SortedDictionary<int, double> _distrib = new();
            private readonly List<double> _notTotalRight = new() { 0.0 }, _notTotalLeft = new() { 0.0 };
            private readonly Dictionary<(int, int), List<(float D, float W, float V)>> _index = new();
            private readonly Dictionary<int, Dictionary<int, List<(float D, float W, float V)>>> _byFirst = new();
            private readonly Dictionary<(int, int, int), double> _cache = new();

            /// <param name="est">The insert size estimate; <c>null</c> = a library whose insert size could not be estimated (<c>mean_insert_size = 0</c>, every quantile 0).</param>
            public PeLib(PeGraph g, SpadesInsertSizeEstimate? est, int readLength, IEnumerable<SpadesClusteredPoint> index, long totalNucleotides, int libraryIndex)
            {
                est ??= new SpadesInsertSizeEstimate(0, 0, 0, 0, 0, 0, new Dictionary<int, long>());
                G = g; K = g.K; ReadLength = readLength; TotalNucleotides = totalNucleotides; LibraryIndex = libraryIndex;
                InsertSize = (int)(long)est.Mean;
                int left = (int)est.LeftQuantile, right = (int)est.RightQuantile;
                IsMin = left > 0 ? left : 0;
                IsMax = right > 0 ? right : 0;
                IsVariation = est.Deviation;
                double sum = 0;
                foreach (long c in est.Distribution.Values) sum += c;
                foreach (var kv in est.Distribution.OrderBy(x => x.Key))
                    if (kv.Key >= Math.Max(IsMin, 0) && kv.Key <= IsMax) _distrib[kv.Key] = (double)kv.Value / sum;
                for (int i = 1; i < readLength - K + 1; i++)
                {
                    double r = (i + K / 2.0) / readLength;
                    _notTotalRight.Add(_notTotalRight[i - 1] + r);
                    _notTotalLeft.Add(_notTotalLeft[i - 1] + (1 - r));
                }

                foreach (var p in index)
                {
                    var pt = ((float)p.Distance, (float)p.Weight, (float)p.Variance);
                    if (!_index.TryGetValue((p.First, p.Second), out var l)) _index[(p.First, p.Second)] = l = new();
                    l.Add(pt);
                    if (!_byFirst.TryGetValue(p.First, out var m)) _byFirst[p.First] = m = new();
                    if (!m.TryGetValue(p.Second, out var l2)) m[p.Second] = l2 = new();
                    l2.Add(pt);
                }
            }

            private double IdealReads(int len1, int len2, int dist, int isz)
            {
                int k = K, rs = ReadLength;
                if (dist == 0) return len1 - isz + 2 * rs - 2 - k + 1;
                if (dist < 0) { (len1, len2) = (len2, len1); dist = -dist; }
                int gapLen = dist - len1;
                int rightLong = isz - rs - 1;
                int rightShort = gapLen + len2 - 1;
                int leftShort = gapLen + k + 1 - rs;
                int leftLong = isz - rs - len1 - rs + (k + 1);
                int right = Math.Min(rightLong, rightShort);
                int left = Math.Max(leftShort, leftLong);
                double w = Math.Max(right - left + 1, 0);
                return w > 0.0 ? w : 0.0;
            }

            /// <summary><c>IdealPairInfoCounter::IdealPairedInfo(e1, e2, dist)</c>.</summary>
            public double IdealPairedInfo(int e1, int e2, int dist)
            {
                int l1 = G.Length(e1), l2 = G.Length(e2);
                if (_cache.TryGetValue((l1, l2, dist), out double r)) return r;
                r = 0.0;
                foreach (var kv in _distrib)
                    if (kv.Value > 0) r += kv.Value * IdealReads(l1, l2, dist, kv.Key);
                _cache[(l1, l2, dist)] = r;
                return r;
            }

            private static readonly List<(float D, float W, float V)> NoPoints = new();
            public List<(float D, float W, float V)> Points(int e1, int e2) => _index.TryGetValue((e1, e2), out var l) ? l : NoPoints;

            public double CountPairedInfo(int e1, int e2, int distance)
            {
                double weight = 0.0;
                foreach (var (d, w, v) in Points(e1, e2))
                {
                    int pd = XMath.RoundToZero(d);
                    int dev = (int)v;
                    if (pd >= distance - dev && pd <= distance + dev) weight += w;
                }

                return weight;
            }

            /// <summary><c>PairedInfoLibraryWithIndex::CountPairedInfo(e1, e2, dist_min, dist_max)</c>: the weight of the points whose rounded distance lies in the closed range.</summary>
            public double CountPairedInfo(int e1, int e2, int distMin, int distMax)
            {
                double weight = 0.0;
                foreach (var (d, w, _) in Points(e1, e2))
                {
                    int dist = XMath.RoundToZero(d);
                    if (dist >= distMin && dist <= distMax) weight += w;
                }

                return weight;
            }

            public (List<int> Dist, List<double> W) CountDistances(int e1, int e2)
            {
                var dist = new List<int>();
                var w = new List<double>();
                if (e1 == e2) return (dist, w);
                foreach (var (d, ww, _) in Points(e1, e2)) { dist.Add(XMath.RoundToZero(d)); w.Add(ww); }
                return (dist, w);
            }

            public HashSet<int> FindJumpEdges(int e, int minDist, int maxDist, int minLen = 0)
            {
                var res = new HashSet<int>();
                if (!_byFirst.TryGetValue(e, out var m)) return res;
                foreach (var kv in m)
                {
                    if (kv.Key == e || G.Length(kv.Key) < minLen) continue;
                    foreach (var (d, _, _) in kv.Value)
                        if (XMath.Le(d, (float)maxDist) && XMath.Ge(d, (float)minDist)) res.Add(kv.Key);
                }

                return res;
            }
        }

        // ------------------------------------------------------------------ weight counter
        /// <summary><c>GlobalCoverageAwareIdealInfoProvider</c>: ideal info scaled by the library coverage.</summary>
        internal sealed class GlobalIdealProvider
        {
            private readonly PeLib _lib;
            private readonly double _libCoverage;
            private readonly PeGraph? _coverageGraph;
            private readonly bool _basic;

            /// <summary><c>BasicIdealInfoProvider</c> (the default of a weight counter): the ideal pair info as it is, not scaled by a coverage.</summary>
            public GlobalIdealProvider(PeLib lib) { _lib = lib; _basic = true; }

            /// <param name="coverageGraph">Not <c>null</c>: <c>CoverageAwareIdealInfoProvider</c> (the path coverage is the minimum edge coverage along the path, <see cref="EstimatePathCoverage"/>) instead of the library-wide value.</param>
            public GlobalIdealProvider(PeLib lib, double libCoverage, PeGraph? coverageGraph = null) { _lib = lib; _libCoverage = libCoverage; _coverageGraph = coverageGraph; }

            /// <summary><c>CoverageAwareIdealInfoProvider::EstimatePathCoverage</c>: the minimum edge coverage of the path (<c>GlobalCoverageAwareIdealInfoProvider</c>: the library coverage).</summary>
            public double EstimatePathCoverage(PePath path)
            {
                if (_coverageGraph == null) return _libCoverage;
                if (path.Size == 0) throw new InvalidOperationException("VERIFY(path.Size() > 0) failed.");
                double answer = double.MaxValue;
                for (int i = 0; i < path.Size; i++) answer = Math.Min(_coverageGraph.Coverage(path.At(i)), answer);
                return answer;
            }

            public List<(int Index, double Pi)> CoveredEdges(PePath path, int candidate, int gap = 0)
            {
                var covered = new List<(int, double)>();
                for (int i = path.Size - 1; i >= 0; i--)
                {
                    double w = _lib.IdealPairedInfo(path.At(i), candidate, (int)path.LengthAt(i) + gap);
                    if (XMath.Gr(w, 0.0)) covered.Add((i, w));
                }

                if (_basic) return covered;

                double est = Math.Max(EstimatePathCoverage(path), 1.0);
                int rl = _lib.ReadLength, k = _lib.K;
                // (read_length - k) * MAGIC_COEFF: the product is formed first in the reference
                double corr = rl > k ? est / (((double)rl - (double)k) * 2.0) : est;
                return covered.Select(c => (c.Item1, c.Item2 * corr)).ToList();
            }
        }

        /// <summary><c>PathCoverWeightCounter</c>.</summary>
        internal sealed class PathCoverWeightCounter
        {
            public readonly PeLib Lib;
            private readonly GlobalIdealProvider _provider;
            private readonly bool _normalize;
            private readonly double _singleThreshold;

            public PathCoverWeightCounter(PeLib lib, GlobalIdealProvider provider, bool normalize, double singleThreshold)
            {
                Lib = lib; _provider = provider; _normalize = normalize; _singleThreshold = singleThreshold;
            }

            private List<(int Index, double Pi)> CountLib(PePath path, int e, List<(int Index, double Pi)> ideal, int gap)
            {
                var ans = new List<(int, double)>();
                foreach (var (idx, pi) in ideal)
                {
                    double weight = Lib.CountPairedInfo(path.At(idx), e, (int)path.LengthAt(idx) + gap);
                    if (_normalize) weight /= pi;
                    if (XMath.Ge(weight, _singleThreshold)) ans.Add((idx, pi));
                }

                return ans;
            }

            public double CountWeight(PePath path, int e, ISet<int>? excluded = null, int gap = 0)
            {
                excluded ??= new HashSet<int>();
                var ideal = _provider.CoveredEdges(path, e, gap);
                double libWeight = 0.0;
                foreach (var (idx, pi) in CountLib(path, e, ideal, gap))
                    if (!excluded.Contains(idx)) libWeight += pi;
                double total = 0.0;
                foreach (var (idx, pi) in ideal)
                    if (!excluded.Contains(idx)) total += pi;
                return XMath.Eq(total, 0.0) ? 0.0 : libWeight / total;
            }

            public HashSet<int> PairInfoExist(PePath path, int e, int gap = 0)
            {
                var ans = new HashSet<int>();
                foreach (var (idx, pi) in CountLib(path, e, _provider.CoveredEdges(path, e, gap), gap))
                    if (XMath.Gr(pi, 0.0)) ans.Add(idx);
                return ans;
            }
        }

        // ------------------------------------------------------------------ extension choosers
        /// <summary>An extension chooser (<c>ExtensionChooser::Filter</c>).</summary>
        internal interface IExtensionChooser
        {
            List<(int Edge, int Distance)> Filter(PePath path, List<(int Edge, int Distance)> edges);
            bool WeightCounterBased { get; }
        }

        /// <summary><c>SimpleExtensionChooser</c> (an <c>ExcludingExtensionChooser</c>).</summary>
        internal class SimpleChooser : IExtensionChooser
        {
            protected readonly PeGraph _g;
            public readonly PathCoverWeightCounter Wc;
            private readonly double _threshold, _priority;

            public SimpleChooser(PeGraph g, PathCoverWeightCounter wc, double threshold, double priority) { _g = g; Wc = wc; _threshold = threshold; _priority = priority; }
            public virtual bool WeightCounterBased => true;

            private static int ExcludeTrivial(PeGraph g, PePath path, ISet<int> edges, int from)
            {
                int idx = from == -1 ? path.Size - 1 : from;
                if (path.Size <= from) return idx;
                string v = g.End(path.At(idx));
                while (idx >= 0 && g.InCount(v) == 1)
                {
                    int e = g.Incoming(v)[0];
                    v = g.Start(e);
                    edges.Add(idx);
                    idx--;
                }

                return idx;
            }

            protected static void ExcludeTrivialWithBulges(PeGraph g, PePath path, ISet<int> edges)
            {
                if (path.Empty) return;
                int last = path.Size - 1;
                do
                {
                    last = ExcludeTrivial(g, path, edges, last);
                    bool bulge = true;
                    if (last >= 0)
                    {
                        string v = g.End(path.At(last)), u = g.Start(path.At(last));
                        foreach (int e in g.Incoming(v))
                            if (g.Start(e) != u) { bulge = false; break; }
                        if (!bulge) break;
                        last--;
                    }
                }
                while (last >= 0);
            }

            protected bool HasIdeal(int e1, int e2, long dist) => XMath.Gr(Wc.Lib.IdealPairedInfo(e1, e2, (int)dist), 0.0);

            protected virtual HashSet<int> Exclude(PePath path, List<(int Edge, int Distance)> edges)
            {
                var toExclude = new HashSet<int>();
                ExcludeTrivialWithBulges(_g, path, toExclude);
                if (edges.Count < 2) return toExclude;
                int index = path.Size - 1;
                while (index >= 0)
                {
                    if (toExclude.Contains(index)) { index--; continue; }
                    int pe = path.At(index);
                    foreach (var (e, _) in edges)
                        if (!HasIdeal(pe, e, path.LengthAt(index))) toExclude.Add(index);
                    index--;
                }

                var cnt = new Dictionary<int, int>();
                foreach (var (e, _) in edges)
                    foreach (int x in Wc.PairInfoExist(path, e))
                        cnt[x] = cnt.GetValueOrDefault(x) + 1;
                foreach (var kv in cnt)
                    if (kv.Value == edges.Count) toExclude.Add(kv.Key);
                return toExclude;
            }

            public virtual List<(int Edge, int Distance)> Filter(PePath path, List<(int Edge, int Distance)> edges)
            {
                if (edges.Count == 0) return edges;
                var toExclude = Exclude(path, edges);
                var weights = new List<(double W, (int Edge, int Distance) E)>();   // multimap: ascending by weight, insertion order among equals
                foreach (var e in edges)
                {
                    double w = Wc.CountWeight(path, e.Edge, toExclude);
                    int pos = weights.Count;
                    while (pos > 0 && weights[pos - 1].W > w) pos--;
                    weights.Insert(pos, (w, e));
                }

                double maxW = weights[^1].W;
                var top = weights.Where(x => !(x.W < maxW / _priority)).Select(x => x.E).ToList();
                return XMath.Ge(maxW, _threshold) ? top : new List<(int, int)>();
            }
        }

        /// <summary><c>LongEdgeExtensionChooser</c> (moleculo): after the trivial part of the path, edges shorter than 200 are excluded when there are alternatives.</summary>
        internal sealed class LongEdgeChooser : SimpleChooser
        {
            private const int MinPathEdgeLength = 200;

            public LongEdgeChooser(PeGraph g, PathCoverWeightCounter wc, double threshold, double priority) : base(g, wc, threshold, priority) { }

            protected override HashSet<int> Exclude(PePath path, List<(int Edge, int Distance)> edges)
            {
                var toExclude = new HashSet<int>();
                ExcludeTrivialWithBulges(_g, path, toExclude);
                if (edges.Count < 2) return toExclude;
                for (int index = path.Size - 1; index >= 0; index--)
                    if (_g.Length(path.At(index)) < MinPathEdgeLength) toExclude.Add(index);
                return toExclude;
            }
        }

        /// <summary><c>ScaffoldingExtensionChooser</c> over the scaffolding index.</summary>
        internal sealed class ScaffoldingChooser : IExtensionChooser
        {
            private readonly PeGraph _g;
            private readonly PeLib _lib;
            private readonly double _clThreshold, _scatter, _relativeCutoff;

            public ScaffoldingChooser(PeGraph g, PeLib lib, double clThreshold, double isScatterCoefficient, double relativeCutoff = 0.0)
            {
                _g = g; _lib = lib; _clThreshold = clThreshold; _scatter = isScatterCoefficient; _relativeCutoff = relativeCutoff;
            }

            public bool WeightCounterBased => false;

            private bool IsTip(int e) => _g.InCount(_g.Start(e)) == 0;

            private HashSet<int> Candidates(PePath path)
            {
                var jumping = new HashSet<int>();
                int scatter = (int)XMath.Round(_lib.IsVariation * _scatter);
                for (int i = path.Size - 1; i >= 0 && path.LengthAt(i) - _g.Length(path.At(i)) <= _lib.IsMax; i--)
                {
                    var jump = _lib.FindJumpEdges(path.At(i), Math.Max(0, (int)path.LengthAt(i) - scatter), (int)(path.LengthAt(i) + _lib.IsMax + scatter), 0);
                    foreach (int e in jump) if (IsTip(e)) jumping.Add(e);
                }

                return jumping;
            }

            private bool HasIdealPath(PePath path, int e, int gap)
            {
                for (int i = path.Size - 1; i >= 0; i--)
                    if (XMath.Gr(_lib.IdealPairedInfo(path.At(i), e, (int)(gap + path.LengthAt(i))), 0.0)) return true;
                return false;
            }

            private double CountIdeal(PePath path, int edge, int gap)
            {
                double sum = 0.0;
                for (int i = path.Size - 1; i >= 0; i--) sum += _lib.IdealPairedInfo(path.At(i), edge, (int)path.LengthAt(i) + gap);
                double avg = (_g.Coverage(path.Back) + _g.Coverage(edge)) / 2.0;
                double corr = avg / (((double)_lib.ReadLength - (double)_g.K) * 2);
                return sum * corr;
            }

            public List<(int Edge, int Distance)> Filter(PePath path, List<(int Edge, int Distance)> edges)
            {
                if (edges.Count == 0) return edges;
                var cands = Candidates(path);
                foreach (int e in path.Edges) cands.Remove(e);
                var result = new List<(int, int)>();
                foreach (int e in cands.OrderBy(x => x))
                {
                    var hist = new List<(int D, double W)>();
                    for (int j = 0; j < path.Size; j++)
                    {
                        var (dist, w) = _lib.CountDistances(path.At(j), e);
                        for (int l = 0; l < dist.Count; l++)
                            if (XMath.Ge(w[l], 0.0)) hist.Add(((int)(dist[l] - path.LengthAt(j)), w[l]));
                    }

                    double s = 0.0;
                    foreach (var h in hist) s += h.W;
                    if (XMath.Ls(s, _clThreshold)) continue;
                    double dsum = 0.0, wsum = 0.0;
                    foreach (var (d, w) in hist) { dsum += d * w; wsum += w; }
                    int gap = (int)XMath.Round(dsum / wsum);
                    if (XMath.Gr(_relativeCutoff, 0.0))
                    {
                        double iw = CountIdeal(path, e, gap);
                        if (XMath.Ls(s / iw, _relativeCutoff)) continue;
                    }

                    if (HasIdealPath(path, e, gap)) result.Add((e, gap));
                }

                return result;
            }
        }

        // ------------------------------------------------------------------ short loops
        internal static bool GetLoopAndExit(PeGraph g, int fwd, out int back, out int outgoing, out int incoming)
        {
            back = outgoing = incoming = -1;
            string loopEnd = g.End(fwd), loopStart = g.Start(fwd);
            if (g.OutCount(loopEnd) != 2 || g.InCount(loopEnd) != 1 || g.OutCount(loopStart) != 1 || g.InCount(loopStart) != 2) return false;
            int e1 = g.Outgoing(loopEnd)[0], e2 = g.Outgoing(loopEnd)[1];
            if (g.End(e1) == g.End(e2)) return false;
            if (g.End(e1) == g.Start(fwd)) { back = e1; outgoing = e2; }
            else if (g.End(e2) == g.Start(fwd)) { back = e2; outgoing = e1; }
            else return false;
            foreach (int e in g.Incoming(loopStart)) if (e != back) incoming = e;
            return true;
        }

        internal static bool EdgeInShortLoop(PeGraph g, int e) => GetLoopAndExit(g, e, out _, out _, out _);

        internal static bool PrevEdgeInShortLoop(PePath p)
        {
            if (p.Size <= 2) return false;
            var g = p.G;
            int e2 = p.At(p.Size - 1), e1 = p.At(p.Size - 2);
            string v2 = g.End(e1);
            return g.OutCount(v2) == 2 && g.End(e2) == g.Start(e1) && g.End(e1) == g.Start(e2) && EdgeInShortLoop(g, e1);
        }

        /// <summary><c>CoverageLoopEstimator</c>: the cycle count from the coverage of the loop edges relative to the flanking coverage of the incoming and the exit edge.</summary>
        internal sealed class CoverageLoopEstimator
        {
            private readonly PeGraph _g;
            public CoverageLoopEstimator(PeGraph g) { _g = g; }

            public int Estimate(PePath path, int backEdge, int exitEdge)
            {
                if (path.Size <= 1) throw new InvalidOperationException("VERIFY(path.Size() > 1) failed.");
                int fwd = path.Back;
                int incoming = path.At(path.Size - 2);
                double inCov = _g.EndFlank(incoming), outCov = _g.StartFlank(exitEdge);
                double avg = (inCov + outCov) / 2.0;
                // division by zero in the reference: fwd_count and back_count are inf (or nan for 0 / 0), std::max(0.0, std::min(fwd_count - 1.0, back_count)) is inf (or 0.0 for nan) and the
                // (size_t) cast of inf is 0 on x86-64 (gcc emits cvttsd2si of x - 2^63 = 0x8000000000000000 xor 0x8000000000000000; a compiled copy of the expression at -O0 and -O2 prints 0 for both):
                // the estimator reports "no loop" (0), which leaves the paired-info count of CombinedLoopEstimator unchanged (0 is not > 1)
                if (avg == 0.0) return 0;
                double fwdCount = XMath.Round(_g.Coverage(fwd) / avg);
                double backCount = XMath.Round(_g.Coverage(backEdge) / avg);
                return (int)XMath.Round(Math.Max(0.0, Math.Min(fwdCount - 1.0, backCount)));
            }
        }

        /// <summary><c>CombinedLoopEstimator</c>: <c>PairedInfoLoopEstimator</c>; a single cycle is verified by <see cref="CoverageLoopEstimator"/>.</summary>
        internal sealed class PairedInfoLoopEstimator
        {
            private readonly PeGraph _g;
            private readonly PathCoverWeightCounter _wc;
            private readonly double _threshold;
            private readonly CoverageLoopEstimator _cov;
            public PairedInfoLoopEstimator(PeGraph g, PathCoverWeightCounter wc, double threshold) { _g = g; _wc = wc; _threshold = threshold; _cov = new CoverageLoopEstimator(g); }

            public int Estimate(PePath path, int backEdge, int exitEdge)
            {
                int result = EstimateByPairedInfo(path, backEdge);
                if (result == 1 && _cov.Estimate(path, backEdge, exitEdge) > 1) result = 2;
                return result;
            }

            private int EstimateByPairedInfo(PePath path, int backEdge)
            {
                if (path.Size <= 1) throw new InvalidOperationException("VERIFY(path.Size() > 1) failed.");
                int fwd = path.Back;
                double w = _wc.CountWeight(path, backEdge);
                if (!XMath.Gr(w, _threshold)) return 0;
                return NoSelfPairedInfo(backEdge, fwd) ? 1 : 2;
            }

            private bool NoSelfPairedInfo(int backEdge, int fwd)
            {
                long isz = _wc.Lib.IsMax;
                int forwardLen = _g.Length(fwd);
                var cycle = new PePath(_g);
                cycle.PushBack(backEdge);
                while (cycle.Length < isz + _g.Length(backEdge))
                {
                    double w = _wc.CountWeight(cycle, backEdge, null, forwardLen);
                    if (XMath.Gr(w, _threshold)) return false;
                    cycle.PushBack(backEdge, new Gap(forwardLen));
                }

                return true;
            }
        }

        internal sealed class ShortLoopResolver
        {
            private readonly PeGraph _g;
            private readonly Func<PePath, int, int, int> _estimate;

            /// <param name="estimate">The cycle count (path, back edge, exit edge) of the loop estimator.</param>
            public ShortLoopResolver(PeGraph g, Func<PePath, int, int, int> estimate) { _g = g; _estimate = estimate; }

            public void Resolve(PePath path)
            {
                if (path.Size >= 1 && GetLoopAndExit(_g, path.Back, out int back, out int outgoing, out int incoming))
                    MakeBestChoice(path, back, outgoing, incoming);
            }

            private void UndoCycles(PePath p, int back, int loopIncoming)
            {
                if (p.Size <= 2) return;
                int fwd = p.Back;
                int start = p.Size;
                while (start > 2)
                {
                    if (p.At(start - 1) == fwd && p.At(start - 2) == back) start -= 2; else break;
                }

                if (p.At(start - 1) == fwd) p.PopBack(p.Size - start);
                else if (start != p.Size)
                {
                    var gap = p.Gaps[start];
                    p.PopBack(p.Size - start);
                    if (p.Back != loopIncoming)
                        p.PushBack(loopIncoming, new Gap(Math.Max(0, gap.Value - _g.Length(loopIncoming) - _g.Length(fwd)), gap.TrashPrevious, 0));
                    p.PushBack(fwd);
                }
            }

            private void MakeBestChoice(PePath path, int back, int loopOutgoing, int loopIncoming)
            {
                int fwd = path.Back;
                UndoCycles(path, back, loopIncoming);
                int count = _estimate(path, back, loopOutgoing);
                if (count > 0)
                {
                    path.PushBack(back);
                    if (count == 1)
                    {
                        path.PushBack(fwd);
                        path.PushBack(loopOutgoing);
                    }
                    else if (_g.PlasmidFullLoops && (long)count * (_g.Length(fwd) + _g.Length(loopOutgoing)) < 1000)
                    {
                        // "Plasmid mode: full loop resolving"
                        for (int i = 0; i < count - 1; i++)
                        {
                            path.PushBack(fwd);
                            path.PushBack(back);
                        }

                        path.PushBack(fwd);
                        path.PushBack(loopOutgoing);
                    }
                    else
                    {
                        uint overlapping = (uint)Math.Max(_g.K - _g.Length(fwd), 0);
                        path.PushBack(loopOutgoing, new Gap((int)(_g.K + BasicNCount - overlapping), 0, overlapping));
                    }
                }
                else
                {
                    path.PushBack(loopOutgoing);
                }
            }
        }

        // ------------------------------------------------------------------ loop detection by insert size
        internal sealed class IsLoopDetector
        {
            private readonly PeCoverMap _map = new();
            private readonly PeContainer _storage = new();
            private readonly long _minCycleLen;
            public IsLoopDetector(long isz) { _minCycleLen = isz; }

            public static bool CheckCycledNonIs(PePath path)
            {
                if (path.Size <= 2) return false;
                var last = path.SubPath(path.Size - 2);
                int pos = path.FindFirstPath(last);
                if (pos < 0) throw new InvalidOperationException("VERIFY(pos >= 0) failed.");
                return pos != path.Size - 2;
            }

            private int FindPosIs(PePath path)
            {
                int i = path.Size - 1;
                while (i >= 0 && path.LengthAt(i) < _minCycleLen) i--;
                return i;
            }

            public int FindCycleStart(PePath path)
            {
                int i = FindPosIs(path);
                if (i < 0) return -1;
                var last = path.SubPath(i);
                int pos = path.FindFirstPath(last);
                if (pos == i) pos = -1;
                return pos;
            }

            public int RemoveCycle(PePath path)
            {
                int pos = FindCycleStart(path);
                if (pos == -1) return -1;
                int lastEdgePos = FindPosIs(path);
                if (lastEdgePos <= pos) throw new InvalidOperationException("VERIFY(last_edge_pos > pos) failed.");
                path.PopBack(path.Size - lastEdgePos);
                return pos;
            }

            public bool InExistingLoop(PePath path)
            {
                foreach (var (cycle, _) in _map.EdgePaths(path.Back))
                {
                    int pos = path.FindLastPath(cycle);
                    if (pos == -1) continue;
                    int start = pos + cycle.Size;
                    bool only = true;
                    int last = start;
                    for (int i = start; i < path.Size - cycle.Size; i += cycle.Size)
                    {
                        if (!path.CompareFrom(i, cycle)) { only = false; break; }
                        last = i + cycle.Size;
                    }

                    only = only && cycle.CompareFrom(0, path.SubPath(last));
                    if (only) return true;
                }

                return false;
            }

            public void AddCycledEdges(PePath path, int pos)
            {
                if (pos >= path.Size) return;
                var pair = _storage.Add(path.SubPath(pos));
                _map.SubscribePair(pair);
            }
        }

        // ------------------------------------------------------------------ extenders
        internal abstract class LoopDetectingExtender
        {
            protected readonly PeGraph G;
            protected readonly PeCoverMap Map;
            protected readonly bool InvestigateShortLoops;
            protected readonly IsLoopDetector Detector;

            private readonly bool _useCoverageLoopResolver;

            protected LoopDetectingExtender(PeGraph g, PeCoverMap map, bool investigateShortLoops, long isz, bool useCoverageLoopResolver = false)
            {
                G = g; Map = map; InvestigateShortLoops = investigateShortLoops; Detector = new IsLoopDetector(isz); _useCoverageLoopResolver = useCoverageLoopResolver;
            }

            /// <summary><c>LoopDetectingPathExtender::ResolveShortLoopByCov</c>: the two-loop rule, else the cycle count of <see cref="CoverageLoopEstimator"/>.</summary>
            private bool ResolveShortLoopByCoverage(PePath path)
            {
                if (TryTwoLoops(path)) return true;
                long initLen = path.Length;
                bool result = false;
                var resolver = new ShortLoopResolver(G, new CoverageLoopEstimator(G).Estimate);
                while (path.Size >= 1 && EdgeInShortLoop(G, path.Back))
                {
                    resolver.Resolve(path);
                    if (initLen == path.Length) return result;
                    result = true;
                    initLen = path.Length;
                }

                return true;
            }

            /// <summary><c>UsedUniqueStorage</c> shared by the extenders of one launch (<c>null</c> = disabled, as for an empty unique-edge storage).</summary>
            public PeMate.UsedUniqueStorage? Used { get; set; }

            /// <summary><c>paths_storage</c> of <c>GrowPath</c>: the result container, to which <see cref="MultiExtender"/> adds forked paths.</summary>
            public PeContainer? Storage { get; set; }

            /// <summary><c>LoopDetectingPathExtender::TryUseEdge</c> (<c>UsedUniqueStorage::TryUseEdge</c>): with a non-empty unique-edge storage an edge that is unique and already used is not added (and a repeated prefix marks the path as a cycle).</summary>
            protected bool TryUseEdge(PePath path, int e, Gap gap)
            {
                if (Used == null) { path.PushBack(e, gap); return true; }
                return Used.TryUseEdge(path, e, gap);
            }

            protected abstract bool SimpleStep(PePath path);
            protected abstract bool CanInvestigateShortLoop { get; }
            protected abstract bool ResolveShortLoop(PePath path);

            private bool DetectCycle(PePath path)
            {
                if (Detector.FindCycleStart(path) != -1)
                {
                    int pos = Detector.RemoveCycle(path);
                    if (pos != -1)
                    {
                        Detector.AddCycledEdges(path, pos);
                        return true;
                    }
                }

                return false;
            }

            private bool TryTwoLoops(PePath path)
            {
                int last = path.Back;
                string lastV = G.End(last), firstV = G.Start(last);
                var between = G.EdgesBetween(lastV, firstV);
                if (between.Count != 2 || G.OutCount(lastV) != 2 || G.InCount(firstV) != 2 || G.InCount(lastV) != 1 || G.OutCount(firstV) != 1) return false;
                if (path.Size >= 3 && path.At(path.Size - 3) == last)
                {
                    if (path.Size >= 5 && path.Front == last) path.Conj!.PopBack();
                    return false;
                }

                if (G.Coverage(between[0]) > 1.3 * G.Coverage(between[1]) || G.Coverage(between[1]) > 1.3 * G.Coverage(between[0])) return false;
                if (path.Size == 1)
                {
                    path.PushBack(between[0]);
                    path.PushBack(last);
                    path.PushBack(between[1]);
                }
                else
                {
                    path.PushBack(between[0] == path.At(path.Size - 2) ? between[1] : between[0]);
                    path.PushBack(last);
                }

                return true;
            }

            private bool? TryShortLoop(PePath path)
            {
                if (!path.Empty && InvestigateShortLoops && (_useCoverageLoopResolver || CanInvestigateShortLoop))
                {
                    bool Resolve(PePath p) => _useCoverageLoopResolver ? ResolveShortLoopByCoverage(p) : ResolveShortLoop(p);
                    if (EdgeInShortLoop(G, path.Back)) return Resolve(path);
                    if (PrevEdgeInShortLoop(path))
                    {
                        path.PopBack();
                        return Resolve(path);
                    }
                }

                return null;
            }

            public bool MakeGrowStep(PePath path)
            {
                if (path.IsCycle || Detector.InExistingLoop(path) || DetectCycle(path)) return false;
                if (TryTwoLoops(path)) return true;
                if (_useCoverageLoopResolver)
                {
                    var early = TryShortLoop(path);
                    if (early.HasValue) return early.Value;
                }

                bool grown = SimpleStep(path);
                if (DetectCycle(path)) return false;
                var att = TryShortLoop(path);
                if (att.HasValue) return att.Value;
                return grown;
            }
        }

        internal class SimpleExtender : LoopDetectingExtender
        {
            private readonly IExtensionChooser _chooser;
            private readonly ShortLoopResolver? _loopResolver;
            protected IExtensionChooser Chooser => _chooser;

            /// <param name="chooser">A weight-counter based chooser (<see cref="SimpleChooser"/>) or one without a weight counter (<c>JointExtensionChooser</c>: <c>WeightCounterBased</c> false, no short-loop resolution).</param>
            public SimpleExtender(PeGraph g, PeCoverMap map, IExtensionChooser chooser, bool investigateShortLoops, long isz, double weightThreshold, bool useCoverageLoopResolver = false)
                : base(g, map, investigateShortLoops, isz, useCoverageLoopResolver)
            {
                _chooser = chooser;
                if (chooser is SimpleChooser simple)
                    _loopResolver = new ShortLoopResolver(g, new PairedInfoLoopEstimator(g, simple.Wc, weightThreshold).Estimate);
            }

            protected override bool CanInvestigateShortLoop => _chooser.WeightCounterBased;

            protected override bool ResolveShortLoop(PePath path)
            {
                if (!_chooser.WeightCounterBased) return false;
                long initLen = path.Length;
                bool result = false;
                while (path.Size >= 1 && EdgeInShortLoop(G, path.Back))
                {
                    _loopResolver!.Resolve(path);
                    if (initLen == path.Length) return result;
                    result = true;
                    initLen = path.Length;
                }

                return true;
            }

            protected override bool SimpleStep(PePath path)
            {
                if (path.Size == 0) return false;
                List<(int Edge, int Distance)> cands = G.Outgoing(G.End(path.Back)).Select(e => (e, 0)).ToList();
                if (cands.Count == 1 && !InvestigateShortLoops && (EdgeInShortLoop(G, path.Back) || EdgeInShortLoop(G, cands[^1].Edge)) && _chooser.WeightCounterBased) return false;

                return AddCandidates(path, _chooser.Filter(path, cands));
            }

            protected virtual bool AddCandidates(PePath path, List<(int Edge, int Distance)> cands)
            {
                if (cands.Count != 1) return false;
                if (!InvestigateShortLoops && (EdgeInShortLoop(G, path.Back) || EdgeInShortLoop(G, cands[^1].Edge)) && _chooser.WeightCounterBased) return false;
                return TryUseEdge(path, cands[^1].Edge, new Gap(cands[^1].Distance));
            }
        }

        internal sealed class ScaffoldingExtender : LoopDetectingExtender
        {
            private readonly IExtensionChooser _chooser;
            private readonly SpadesGapAnalyzers.IGapAnalyzer? _gap;
            private readonly bool _checkSink;
            private readonly bool _avoidRc;
            private readonly List<(int, int)> _sources;

            /// <param name="checkSink">ScaffoldingPathExtender::check_sink_ (true for the paired-end extender: jumps only from sinks and joins the gap with the gap analyzer; false for the mate-pair extender: any path end, "Gap joiners off").</param>
            public ScaffoldingExtender(PeGraph g, PeCoverMap map, IExtensionChooser chooser, SpadesGapAnalyzers.IGapAnalyzer? gap, long isz, bool investigateShortLoops, bool avoidRc, bool checkSink = true)
                : base(g, map, investigateShortLoops, isz)
            {
                _chooser = chooser; _gap = gap; _avoidRc = avoidRc; _checkSink = checkSink;
                _sources = g.Edges.Where(e => g.InCount(g.Start(e)) == 0).Select(e => (e, 0)).ToList();
            }

            /// <summary><c>RNAScaffoldingPathExtender</c>: the second chooser (<c>hard_cutoff</c>), tried without the overlap requirement when the first one gives no step; null = a plain scaffolding extender.</summary>
            public IExtensionChooser? StrictChooser { get; init; }

            /// <summary><c>min_overlap_for_rna_scaffolding</c>: the first chooser of an <c>RNAScaffoldingPathExtender</c> joins only ends that overlap by this much.</summary>
            public int MinOverlap { get; init; }

            protected override bool CanInvestigateShortLoop => false;
            protected override bool ResolveShortLoop(PePath path) => false;
            private bool IsSink(int e) => G.OutCount(G.End(e)) == 0;

            protected override bool SimpleStep(PePath path)
                => StrictChooser == null ? Step(path, _chooser, null) : Step(path, _chooser, MinOverlap) || Step(path, StrictChooser, null);

            private bool Step(PePath path, IExtensionChooser chooser, int? minOverlap)
            {
                if (path.Size < 1 || (_checkSink && !IsSink(path.Back))) return false;
                var cands = chooser.Filter(path, _sources);
                if (cands.Count != 1) return false;
                var (e, d) = cands[^1];
                if (e == path.Back || (_avoidRc && e == G.Conj(path.Back))) return false;
                var tmp = path.Clone();
                tmp.PushBack(e);
                if (IsLoopDetector.CheckCycledNonIs(tmp)) return false;
                Gap gap;
                if (_checkSink)
                {
                    var fixedGap = _gap!.FixGap(path.Back, e, d - G.K);
                    if (fixedGap == null) return false;
                    var (est, ltrim, rtrim) = fixedGap.Value;
                    gap = new Gap(est + G.K - (int)ltrim - (int)rtrim, ltrim, rtrim, false);
                    if (minOverlap is { } need && gap.OverlapAfterTrim(G.K) < need) return false;        // CheckGap
                }
                else
                {
                    // "Gap joiners off": VERIFY(d > k), the estimated distance is the gap
                    if (d <= G.K) throw new InvalidOperationException("VERIFY(candidates.back().d_ > int(g_.k())) failed.");
                    gap = new Gap(d, 0, 0, false);
                }

                int oat = gap.OverlapAfterTrim(G.K);
                if (oat > 0) gap.TrashCurrent += (uint)oat;
                return TryUseEdge(path, e, gap);
            }
        }

        internal sealed class CompositeExtender
        {
            private readonly PeCoverMap _map;
            private readonly List<LoopDetectingExtender> _extenders;
            private readonly PeMate.UsedUniqueStorage? _used;
            public CompositeExtender(PeCoverMap map, List<LoopDetectingExtender> extenders, PeMate.UsedUniqueStorage? used = null) { _map = map; _extenders = extenders; _used = used; }

            private bool GrowStep(PePath path)
            {
                foreach (var ex in _extenders) if (ex.MakeGrowStep(path)) return true;
                return false;
            }

            private void GrowPath(PePath path)
            {
                bool grown;
                do { grown = GrowStep(path); } while (grown);
            }

            public void GrowAll(PeContainer seeds, PeContainer result)
            {
                foreach (var (p, _) in seeds.Data.ToList())
                {
                    // CompositeExtender::GrowAllPaths: "In 2015 modes do not use a seed already used in paths"
                    if (_used is { UniqueCheckEnabled: true })
                    {
                        bool wasUsed = false;
                        foreach (int eid in p.Edges)
                        {
                            if (_used.IsUsedAndUnique(eid, p.Id)) { wasUsed = true; break; }
                            _used.Insert(eid, p.Id);
                        }

                        if (wasUsed) continue;
                    }

                    if (_map.IsCovered(p)) continue;
                    var path = CreatePath(result, _map, p.Clone());
                    foreach (var ex in _extenders) ex.Storage = result;
                    int count = 0;
                    long cur;
                    do
                    {
                        cur = path.Length;
                        count++;
                        GrowPath(path);
                        GrowPath(path.Conj!);
                    }
                    while (count < 10 && path.Length != cur);
                }

                result.FilterEmpty();
            }
        }
    }
}
