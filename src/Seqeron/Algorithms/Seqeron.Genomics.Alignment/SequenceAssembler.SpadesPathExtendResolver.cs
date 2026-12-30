using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary><c>pe_resolver</c> / <c>OverlapRemover</c> / <c>PathDeduplicator</c> / <c>LoopTraverser</c> / <c>PathPolisher</c> / scaffold output of the SPAdes PathExtend stage.</summary>
    internal static class PeResolve
    {
        // ------------------------------------------------------------------ overlap finding helper
        internal readonly record struct PeRange(int Start, int End)
        {
            public int Size => End - Start;
        }

        internal sealed class OverlapHelper
        {
            private readonly PeGraph _g;
            private readonly PeCoverMap _map;
            private readonly long _minEdgeLen, _maxDiff;
            private readonly bool _tryExtend;

            public OverlapHelper(PeGraph g, PeCoverMap map, long minEdgeLen, long maxDiff)
            {
                _g = g; _map = map; _minEdgeLen = minEdgeLen; _maxDiff = maxDiff; _tryExtend = maxDiff > 0;
            }

            private int ToEnd(PePath p, int pos) => pos < p.Size && p.Gaps[pos].Value + p.LengthAt(pos) <= _maxDiff ? p.Size : pos;
            private int ToStart(PePath p, int pos) => pos > 0 && p.Length - p.LengthAt(pos) <= _maxDiff ? 0 : pos;

            public (PeRange, PeRange) ComparePaths(PePath p1, PePath p2, int start2)
            {
                long md = _maxDiff;
                long shift1 = 0;
                const int start1 = 0;
                int end1 = start1, end2 = start2;
                for (int i = start1; i < p1.Size; i++)
                {
                    if (Math.Abs(shift1) > md) break;
                    bool match = false;
                    int j = end2;
                    long shift2 = 0;
                    for (; j < p2.Size; j++)
                    {
                        if (end1 == 0 && j > start2) break;
                        if (Math.Abs(shift2) > md) break;
                        if (p1.At(i) == p2.At(j) && (end1 == 0 || Math.Abs(shift1 + p1.Gaps[i].Value - shift2 - p2.Gaps[j].Value) <= md))
                        {
                            match = true;
                            break;
                        }

                        shift2 += p2.ShiftLength(j);
                    }

                    if (match)
                    {
                        end1 = i + 1;
                        end2 = j + 1;
                        shift1 = 0;
                    }
                    else
                    {
                        shift1 += p1.ShiftLength(i);
                    }
                }

                if (_tryExtend && end1 > 0)
                {
                    end1 = ToEnd(p1, end1);
                    end2 = ToEnd(p2, end2);
                    start2 = ToStart(p2, start2);
                }

                return (new PeRange(start1, end1), new PeRange(start2, end2));
            }

            public bool IsSubpath(PePath path, PePath other)
            {
                for (int j = 0; j < other.Size; j++)
                {
                    var (r1, _) = ComparePaths(path, other, j);
                    if (r1.End == path.Size) return true;
                }

                return false;
            }

            public (PeRange, PeRange) FindOverlap(PePath p1, PePath p2, bool endStartOnly)
            {
                int maxOverlap = 0;
                var matching = (new PeRange(0, 0), new PeRange(0, 0));
                for (int j = 0; j < p2.Size; j++)
                {
                    var (r1, r2) = ComparePaths(p1, p2, j);
                    if (endStartOnly && r2.End != p2.Size) continue;
                    int ov = r1.Size;
                    if (ov > maxOverlap || (ov == maxOverlap && r2.End == p2.Size))
                    {
                        maxOverlap = ov;
                        matching = (r1, r2);
                    }
                }

                return matching;
            }

            public List<PePath> Candidates(PePath path)
            {
                var cands = new SortedDictionary<long, PePath>();
                long cum = 0;
                for (int i = 0; i < path.Size; i++)
                {
                    if (cum > _maxDiff) break;
                    int e = path.At(i);
                    if (_g.Length(e) >= _minEdgeLen)
                    {
                        foreach (var p in _map.Covering(e)) cands[p.Id] = p;
                        cum += path.ShiftLength(i);
                    }
                }

                return cands.Values.ToList();
            }
        }

        public static void Deduplicate(PeGraph g, PeContainer paths, PeCoverMap map, long minEdgeLen, long maxDiff)
        {
            var helper = new OverlapHelper(g, map, minEdgeLen, maxDiff);
            foreach (var (p, _) in paths.Data.ToList())
            {
                bool redundant = false;
                foreach (var c in helper.Candidates(p))
                {
                    if (c.Id == p.Id || c.Id == p.Conj!.Id) continue;
                    if (helper.IsSubpath(p, c)) { redundant = true; break; }
                }

                if (redundant) p.Clear();
            }

            paths.FilterEmpty();
        }

        private static int AnalyzeOverlaps(OverlapHelper helper, Dictionary<long, SortedSet<int>> splits, PePath path, PePath other, bool endStartOnly, bool retainOneCopy)
        {
            var (r1, r2) = helper.FindOverlap(path, other, endStartOnly);
            int overlap = r1.Size;
            if (overlap == 0) return 0;

            bool Already(PePath p, int pos) => splits.TryGetValue(p.Id, out var s) && s.Contains(pos);
            bool AlreadyRange(PePath p, int s, int e)
            {
                if (s == 0 && Already(p, e)) return true;
                if (e == p.Size && Already(p.Conj!, p.Size - s)) return true;
                return false;
            }

            if (retainOneCopy && AlreadyRange(other, r2.Start, r2.End) && other.Id != path.Conj!.Id && other.Id != path.Id) return 0;
            if (other.Id == path.Id)
            {
                if (overlap == path.Size) return 0;
                overlap = Math.Min(overlap, r2.Start);
            }

            if (other.Id == path.Conj!.Id) overlap = Math.Min(overlap, other.Size - r2.End);
            return overlap;
        }

        private static Dictionary<long, SortedSet<int>> MarkOverlaps(PeGraph g, PeContainer paths, PeCoverMap map, long minEdgeLen, long maxDiff, bool endStartOnly, bool retainOneCopy)
        {
            var helper = new OverlapHelper(g, map, minEdgeLen, maxDiff);
            var splits = new Dictionary<long, SortedSet<int>>();

            void Inner(bool esOnly, bool retain)
            {
                foreach (var (p, cp) in paths.Data)
                {
                    if (p.Size == 0) continue;
                    if (p.IsCycle)
                    {
                        int ov = p.CycleOverlapping;
                        if (ov > 0)
                        {
                            if (!splits.TryGetValue(p.Id, out var s0)) splits[p.Id] = s0 = new SortedSet<int>();
                            s0.Add(ov);
                        }
                    }
                    else
                    {
                        foreach (var pp in new[] { p, cp })
                        {
                            var poss = new SortedSet<int>();
                            foreach (var c in helper.Candidates(pp))
                            {
                                int ov = AnalyzeOverlaps(helper, splits, pp, c, esOnly, retain);
                                if (ov > 0) poss.Add(ov);
                            }

                            if (poss.Count > 0)
                            {
                                if (!splits.TryGetValue(pp.Id, out var s)) splits[pp.Id] = s = new SortedSet<int>();
                                s.UnionWith(poss);
                            }
                        }
                    }
                }
            }

            Inner(true, false);
            if (!endStartOnly) Inner(false, retainOneCopy);
            return splits;
        }

        private static void SplitPaths(PeGraph g, PeContainer paths, PeCoverMap map, Dictionary<long, SortedSet<int>> splits)
        {
            foreach (var (p, cp) in paths.Data.ToList())
            {
                var all = new SortedSet<int>();
                if (splits.TryGetValue(cp.Id, out var cs)) foreach (int pos in cs) all.Add(cp.Size - pos);
                if (splits.TryGetValue(p.Id, out var ps)) all.UnionWith(ps);
                int start = 0;
                foreach (int sp in all)
                {
                    if (sp == 0) continue;
                    if (sp == p.Size) break;
                    CreatePath(paths, map, p.SubPath(start, sp));
                    start = sp;
                }

                p.Conj!.PopBack(start);
            }
        }

        public static void RemoveOverlaps(PeGraph g, PeContainer paths, PeCoverMap map, long minEdgeLen, long maxDiff, bool endStartOnly, bool cutAll)
        {
            if (!cutAll) paths.SortByLength(false);
            var splits = MarkOverlaps(g, paths, map, minEdgeLen, maxDiff, endStartOnly, !cutAll);
            SplitPaths(g, paths, map, splits);
            Deduplicate(g, paths, map, minEdgeLen, maxDiff);
        }

        private static bool InTwoEdgeCycle(PeGraph g, int e)
        {
            string v = g.End(e);
            if (g.OutCount(v) >= 1 && (g.Length(e) < 1000 || g.OutCount(v) > 1))
                foreach (int e1 in g.Outgoing(v))
                    if (g.Start(e) == g.End(e1)) return true;
            return false;
        }

        public static PeContainer MakeSimpleSeeds(PeGraph g)
        {
            var seeds = new PeContainer();
            foreach (int e in g.CanonicalEdges())
            {
                if (PeGraph.IntId(e) <= 0 || InTwoEdgeCycle(g, e)) continue;
                seeds.Create(g, new[] { e });
            }

            return seeds;
        }

        public static void AddUncoveredEdges(PeGraph g, PeContainer paths, PeCoverMap map)
        {
            foreach (int e in g.CanonicalEdges())
            {
                if (map.CoverageOf(e) > 0) continue;
                var p = new PePath(g);
                p.PushBack(e);
                CreatePath(paths, map, p);
            }
        }

        public static bool EndsWithInterstrandBulge(PePath path)
        {
            if (path.Empty) return false;
            var g = path.G;
            int e = path.Back;
            string v1 = g.Start(e), v2 = g.End(e);
            return v2 == PeGraph.ConjVertex(v1) && e != g.Conj(e) && g.OutCount(v1) == 2 && g.InCount(v1) == 1;
        }

        public static void FilterInterstrandBulges(PeContainer paths)
        {
            foreach (var (p, cp) in paths.Data)
            {
                if (EndsWithInterstrandBulge(p)) p.PopBack();
                if (EndsWithInterstrandBulge(cp)) cp.PopBack();
            }
        }

        // ------------------------------------------------------------------ loop traverser
        internal sealed class LoopTraverser
        {
            private readonly PeGraph _g;
            private readonly PeCoverMap _map;
            private readonly long _longEdgeLimit, _componentSizeLimit, _shortestPathLimit;

            public LoopTraverser(PeGraph g, PeCoverMap map, long longEdgeLimit, long componentSizeLimit, long shortestPathLimit)
            {
                _g = g; _map = map; _longEdgeLimit = longEdgeLimit; _componentSizeLimit = componentSizeLimit; _shortestPathLimit = shortestPathLimit;
            }

            private static HashSet<string> ShortEdgeComponent(PeGraph g, string v, long bound)
            {
                var dist = new Dictionary<string, long>(StringComparer.Ordinal);
                var processed = new HashSet<string>(StringComparer.Ordinal);
                var queue = new PriorityQueue<string, (long, string)>();
                queue.Enqueue(v, (0, v));
                while (queue.TryDequeue(out string? x, out var pr))
                {
                    long d = pr.Item1;
                    if (dist.ContainsKey(x)) continue;
                    dist[x] = d;
                    if (d != 0) continue;
                    processed.Add(x);
                    foreach (int e in g.Outgoing(x))
                    {
                        string y = g.End(e);
                        if (!dist.ContainsKey(y)) queue.Enqueue(y, (d + (g.Length(e) <= bound ? 0 : 1), y));
                    }

                    foreach (int e in g.Incoming(x))
                    {
                        string y = g.Start(e);
                        if (!dist.ContainsKey(y)) queue.Enqueue(y, (d + (g.Length(e) <= bound ? 0 : 1), y));
                    }
                }

                return processed;
            }

            /// <summary><c>CreateBoundedDijkstra(collect_traceback)</c> + <c>GetShortestPathTo</c>: the predecessor map is overwritten on every pop, as in the reference.</summary>
            internal static List<int> BoundedDijkstraPath(PeGraph g, string start, string target, long bound, int maxVertices)
            {
                var vid = g.Vertices().Select((v, i) => (v, i)).ToDictionary(x => x.v, x => x.i, StringComparer.Ordinal);
                var dist = new Dictionary<string, long>(StringComparer.Ordinal);
                var prev = new Dictionary<string, (string? V, int E)>(StringComparer.Ordinal) { [start] = (null, -1) };
                var heap = new PriorityQueue<(string V, string? PV, int E, long D), (long, int, int, int)>();
                heap.Enqueue((start, null, -1, 0), (0, vid[start], -1, -1));
                int count = 0;
                while (heap.TryDequeue(out var it, out _))
                {
                    prev[it.V] = (it.PV, it.E);
                    if (dist.ContainsKey(it.V)) continue;
                    dist[it.V] = it.D;
                    count++;
                    if (count > maxVertices || !(count < maxVertices && it.D <= bound)) continue;
                    foreach (int e in g.Outgoing(it.V))
                    {
                        string y = g.End(e);
                        if (dist.ContainsKey(y)) continue;
                        long nd = it.D + g.Length(e);
                        if (nd <= bound) heap.Enqueue((y, it.V, e, nd), (nd, vid[y], vid[it.V], e));
                    }
                }

                var path = new List<int>();
                if (!prev.ContainsKey(target)) return path;
                string cur = target;
                var (pv, ee) = prev[cur];
                while (pv != null)
                {
                    if (g.Start(ee) == pv) path.Insert(0, ee); else path.Add(ee);
                    cur = pv;
                    (pv, ee) = prev[cur];
                }

                return path;
            }

            private bool EndInside(IReadOnlyList<int> edges, HashSet<string> comp)
            {
                if (!comp.Contains(_g.Start(edges[0]))) return false;
                return edges.All(e => comp.Contains(_g.End(e)));
            }

            private bool EndInsidePath(PePath path, int entrance, HashSet<string> comp, bool conjugate = false)
            {
                int i = path.FindLast(entrance);
                if (i == -1) throw new InvalidOperationException("Component edge is not found in the path");
                if (i == path.Size - 1)
                {
                    string v = _g.End(path.Back);
                    return comp.Contains(conjugate ? PeGraph.ConjVertex(v) : v);
                }

                var sub = path.SubPath(i + 1);
                if (conjugate) sub = sub.ConjugateCopy();
                return EndInside(sub.Edges, comp);
            }

            private static int CommonEndSize(PePath sp, PePath ep)
            {
                if (ep.Empty) return 0;
                foreach (int begin in sp.FindAll(ep.Front))
                {
                    int it1 = begin, it2 = 0;
                    while (it2 < ep.Size && sp.At(it1) == ep.At(it2))
                    {
                        it1++;
                        it2++;
                        if (it1 == sp.Size) return it2;
                    }
                }

                return 0;
            }

            private bool TraverseLoop(int start, int end, HashSet<string> comp)
            {
                var scp = _map.Covering(start);
                var ecp = _map.Covering(end);
                foreach (var p in scp) if (p.FindAll(end).Count > 0) return false;
                if (scp.Count < 1 || ecp.Count < 1) return false;
                if (scp.Count > 1 || ecp.Count > 1) return false;
                var sp = scp[0];
                var ep = ecp[0];
                if (sp.Id == ep.Conj!.Id) return false;
                if (!EndInsidePath(sp, start, comp) || !EndInsidePath(ep.Conj!, _g.Conj(end), comp, true)) return false;
                int common = CommonEndSize(sp, ep);
                if (common == 0 && !sp.Empty && !ep.Empty)
                {
                    string lastV = _g.End(sp.Back), firstV = _g.Start(ep.Front);
                    if (firstV != lastV)
                    {
                        var path = BoundedDijkstraPath(_g, lastV, firstV, _shortestPathLimit, 3000);
                        if (path.Count == 0) return false;
                        if (!EndInside(path, comp)) return false;
                    }
                }

                sp.PushBackPath(ep.SubPath(common), new Gap(_g.K + BasicNCount));
                ep.Clear();
                return true;
            }

            public int TraverseAll()
            {
                int traversed = 0;
                var relaxed = new HashSet<string>(StringComparer.Ordinal);
                foreach (string v in _g.Vertices())
                {
                    if (relaxed.Contains(v)) continue;
                    var comp = ShortEdgeComponent(_g, v, _longEdgeLimit);
                    relaxed.UnionWith(comp);
                    relaxed.Add(v);
                    if (comp.Count > _componentSizeLimit) continue;
                    var edges = _g.Edges.Where(e => comp.Contains(_g.Start(e)) && comp.Contains(_g.End(e))).ToList();
                    if (edges.Any(e => _g.Length(e) > _longEdgeLimit)) continue;
                    if (edges.Any(e => _g.InCount(_g.Start(e)) == 0 || _g.OutCount(_g.End(e)) == 0)) continue;
                    int? start = FindBoundary(comp, true), finish = FindBoundary(comp, false);
                    if (start == null || finish == null) continue;
                    if (TraverseLoop(start.Value, finish.Value, comp)) traversed++;
                }

                return traversed;
            }

            private int? FindBoundary(HashSet<string> comp, bool incoming)
            {
                int? res = null;
                foreach (string v in comp.OrderBy(x => x, StringComparer.Ordinal))
                {
                    foreach (int e in incoming ? _g.Incoming(v) : _g.Outgoing(v))
                    {
                        string other = incoming ? _g.Start(e) : _g.End(e);
                        if (!comp.Contains(other))
                        {
                            if (res != null) return null;
                            res = e;
                        }
                    }
                }

                return res;
            }
        }

        // ------------------------------------------------------------------ path polisher: gap closers
        /// <summary><c>PathGapCloser</c> (<c>PathPolisher</c> input).</summary>
        internal interface IPathGapCloser
        {
            PePath CloseGaps(PePath path);
        }

        /// <summary><c>TargetEdgeGapCloser</c> / <c>PathGapCloser::CloseGaps</c>: every non-final gap between edges that are not adjacent in the graph is handed to <see cref="CloseGap"/>.</summary>
        internal abstract class TargetEdgeGapCloser : IPathGapCloser
        {
            protected readonly PeGraph G;
            protected readonly long MaxPathLen;
            protected readonly int MinGap;

            protected TargetEdgeGapCloser(PeGraph g, long maxPathLen) { G = g; MaxPathLen = maxPathLen; MinGap = g.K + 10; }

            protected abstract Gap CloseGap(int target, Gap orig, PePath result);

            public PePath CloseGaps(PePath path)
            {
                bool Bad(int i) => G.End(path.At(i - 1)) != G.Start(path.At(i)) && !path.Gaps[i].IsFinal;
                bool any = false;
                for (int i = 1; i < path.Size; i++) if (Bad(i)) { any = true; break; }
                if (!any) return path.Clone();
                var res = new PePath(G);
                res.PushBack(path.At(0));
                for (int i = 1; i < path.Size; i++)
                {
                    if (!Bad(i)) res.PushBack(path.At(i), path.Gaps[i].Clone());
                    else
                    {
                        var ng = CloseGap(path.At(i), path.Gaps[i], res);
                        res.PushBack(path.At(i), ng);
                    }
                }

                return res;
            }
        }

        // ------------------------------------------------------------------ path polisher: DijkstraGapCloser
        internal sealed class DijkstraGapCloser : TargetEdgeGapCloser
        {
            private readonly PeGraph _g;
            private readonly long _maxPathLen;
            private readonly int _minGap;

            public DijkstraGapCloser(PeGraph g, long maxPathLen) : base(g, maxPathLen) { _g = g; _maxPathLen = maxPathLen; _minGap = g.K + 10; }

            private long CumulativeLength(IEnumerable<int> path) => path.Sum(e => (long)_g.Length(e));

            protected override Gap CloseGap(int target, Gap orig, PePath result)
            {
                var dj = new SpadesDistanceEstimation.Dijkstra(_g.G, _maxPathLen, 3000);
                string start = _g.End(result.Back);
                dj.Run(start);
                var paths = new List<List<int>>();
                int code = SpadesDistanceEstimation.ProcessPaths(_g.G, dj, start, _g.Start(target), 0, _maxPathLen, p => paths.Add(new List<int>(p)));
                if (paths.Count == 0 || code != 0) return orig;
                if (paths.Count > 1)
                {
                    var gap = FillWithMultiplePaths(paths, result);
                    return gap ?? FillWithBridge(orig, paths, result);
                }

                foreach (int e in paths[0]) result.PushBack(e);
                return new Gap(0);
            }

            private static List<int> Lcp(List<List<int>> paths)
            {
                int index = 0, minSize = paths.Min(p => p.Count);
                bool allEqual = true;
                while (index < minSize && allEqual)
                {
                    for (int i = 1; i < paths.Count; i++)
                        if (paths[0][index] != paths[i][index]) { allEqual = false; break; }
                    if (allEqual) index++;
                }

                return paths[0].Take(index).ToList();
            }

            private Gap? FillWithMultiplePaths(List<List<int>> paths, PePath result)
            {
                var left = Lcp(paths);
                foreach (int e in left) result.PushBack(e);
                if (left.Count == 0) return null;
                long minLen = paths.Min(p => CumulativeLength(p));
                return new Gap(Math.Max(_minGap, (int)(minLen - CumulativeLength(left))), 0, 0, false);
            }

            private Gap FillWithBridge(Gap orig, List<List<int>> paths, PePath result)
            {
                var counts = new SortedDictionary<int, int>();
                foreach (var p in paths)
                    foreach (int e in p.Distinct())
                        if (_g.Length(e) >= 300) counts[e] = counts.GetValueOrDefault(e) + 1;
                var bridges = counts.Where(kv => kv.Value == paths.Count).Select(kv => kv.Key).ToList();
                if (bridges.Count == 0) return orig;
                bridges = bridges.OrderByDescending(e => _g.Length(e)).ToList();
                int bridge = bridges[0];
                if (orig.Value < 0 || orig.TrashPrevious != 0 || orig.TrashCurrent != 0) throw new InvalidOperationException("VERIFY(orig_gap.gap >= 0 && orig_gap.NoTrash()) failed.");
                int before = orig.Value, after = orig.Value;
                foreach (var p in paths)
                {
                    long cb = 0;
                    foreach (int e in p)
                    {
                        if (e == bridge) break;
                        cb += _g.Length(e);
                    }

                    long ca = CumulativeLength(p) - cb - _g.Length(bridge);
                    after = Math.Min((int)ca, after);
                    before = Math.Min((int)cb, before);
                }

                after = Math.Max(after, _minGap);
                before = Math.Max(before, _minGap);
                result.PushBack(bridge, new Gap(before, 0, 0, false));
                return new Gap(after, 0, 0, false);
            }

        }

        public static PeContainer PolishPaths(PeGraph g, PeContainer paths, IReadOnlyList<IPathGapCloser> closers)
        {
            var result = new PeContainer();
            foreach (var (p, _) in paths.Data)
            {
                var path = Polish(p, closers);
                var conj = Polish(path.ConjugateCopy(), closers);
                var re = conj.ConjugateCopy();
                result.Data.Add((re, conj));
                Link(re, conj);
            }

            return result;
        }

        private static PePath Polish(PePath init, IReadOnlyList<IPathGapCloser> closers)
        {
            var path = init.Clone();
            if (init.Empty) return path;
            int prevLen = path.Size;
            bool changed = true;
            int count = 0;
            while (changed)
            {
                changed = false;
                foreach (var gc in closers)
                {
                    path = gc.CloseGaps(path);
                    if (path.Size != prevLen)
                    {
                        changed = true;
                        prevLen = path.Size;
                        break;
                    }
                }

                count++;
                if (count > 5) break;
            }

            return path;
        }

        // ------------------------------------------------------------------ path filtration (PathExtendLauncher::CleanPaths / path_filter.hpp)
        /// <summary><c>PathExtendLauncher::GetLengthCutoff</c>: <c>max(0, max(int(rel * RL) - K, abs - K))</c>.</summary>
        public static int LengthCutoff(int absolute, double relative, int readLength, int k)
            => Math.Max(0, Math.Max((int)(relative * (double)readLength) - k, absolute - k));

        private static bool OnlyLowCovered(PeGraph g, PePath p, double minCoverage)
        {
            // CoveragePathCondition: no edge with coverage above the bound
            for (int i = 0; i < p.Size; i++)
                if (XMath.Gr(g.Coverage(p.At(i)), minCoverage)) return false;
            return true;
        }

        private static bool Isolated(PeGraph g, PePath p)
        {
            // IsolatedPathCondition: at most two edges, no edge into the start and none out of the end
            if (p.Empty) return true;
            return p.Size <= 2 && g.InCount(g.Start(p.Front)) == 0 && g.OutCount(g.End(p.Back)) == 0;
        }

        /// <summary><c>PathExtendLauncher::CleanPaths</c>: removes the short paths, the short low-covered paths and the short, low-covered isolated paths.</summary>
        public static void CleanPaths(PeGraph g, PeContainer paths, SpadesPathFiltration pf, int readLength)
        {
            int minLength = LengthCutoff(pf.MinLength, pf.RelativeCutoff, readLength, g.K);
            paths.FilterPaths(p => p.Length <= minLength);
            int lowCovered = LengthCutoff(pf.MinLengthForLowCovered, pf.RelativeLowCoveredCutoff, readLength, g.K);
            paths.FilterPaths(p => OnlyLowCovered(g, p, pf.MinCoverage) && p.Length <= lowCovered);
            int isolated = LengthCutoff(pf.IsolatedMinLength, pf.RelativeIsolatedCutoff, readLength, g.K);
            paths.FilterPaths(p => Isolated(g, p) && p.Length <= isolated && OnlyLowCovered(g, p, pf.IsolatedMinCoverage));
            paths.SortByLength();
        }

        // ------------------------------------------------------------------ output
        public static string MakeSequence(PeGraph g, PePath path)
        {
            int k = g.K;
            if (path.Size == 1 && EndsWithInterstrandBulge(path)) return g.Sequence(path.Back)[k..g.Length(path.Back)];
            if (path.Empty) return "";
            var answer = new System.Text.StringBuilder(g.Sequence(path.At(0))[..k]);
            for (int i = 0; i < path.Size; i++)
            {
                var gap = path.Gaps[i];
                int cut = gap.TrashPrevious <= answer.Length ? answer.Length - (int)gap.TrashPrevious : 0;
                answer.Length = cut;
                int oat = gap.OverlapAfterTrim(k);
                if (oat < 0)
                {
                    answer.Append(gap.Sequence ?? new string('N', -oat));
                    oat = 0;
                }

                answer.Append(g.Sequence(path.At(i))[((int)gap.TrashCurrent + oat)..]);
            }

            return answer.ToString();
        }

        public static PeContainer BreakScaffolds(PeGraph g, PeContainer paths, int minOverlap)
        {
            var res = new PeContainer();
            foreach (var (p, _) in paths.Data)
            {
                int i = 0;
                while (i < p.Size)
                {
                    var q = new PePath(g);
                    q.PushBack(p.At(i));
                    res.Add(q);
                    i++;
                    while (i < p.Size && (p.Gaps[i].OverlapAfterTrim(g.K) >= minOverlap || p.Gaps[i].Sequence != null))
                    {
                        q.PushBack(p.At(i), p.Gaps[i].Clone());
                        i++;
                    }
                }
            }

            res.SortByLength();
            return res;
        }
    }
}
