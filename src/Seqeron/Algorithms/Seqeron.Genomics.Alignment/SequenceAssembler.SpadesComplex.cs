using System.Numerics;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region SPAdes max-flow EC remover (mfec), relative coverage component remover (rcc), complex bulge remover (cbr)

    private sealed partial class SpadesGraph
    {
        private IEnumerable<SpadesVertex> ExistingVertices()
            => InIdOrder(_withOut.Concat(_withIn).Distinct().Where(VertexExists));

        private static void Verify(bool condition, string what)
        {
            if (!condition) throw new InvalidOperationException("SPAdes VERIFY failed: " + what);
        }

        /// <summary>
        /// <c>ObservableGraph::GlueEdges(edge1, edge2)</c>: a new edge of the nucleotides of <paramref name="edge2"/> and the summed coverages is added, <c>HandleGlue</c> is announced
        /// (the <c>KmerMapper</c> of the mismatch correction listens to it), both old edges are announced deleted, the new one added, then the old ones are removed.
        /// </summary>
        private int GlueEdges(int edge1, int edge2)
        {
            var d1 = _edges[edge1];
            var d2 = _edges[edge2];
            long conjFlank = _edges[Conj(edge1)].Flank + _edges[Conj(edge2)].Flank;
            HandleGlue(edge1, edge2, d1.Conj == edge1);
            int n = AddPair(d2.Start, d2.End, d2.Seq, d1.Raw + d2.Raw, d1.Flank + d2.Flank, conjFlank);
            FireDelete(edge1);
            FireDelete(edge2);
            FireAdd(n);
            HiddenDeletePair(edge1);
            HiddenDeletePair(edge2);
            return n;
        }

        /// <summary><c>ComponentRemover::DeleteComponent(edges, alter_vertices)</c>.</summary>
        private void DeleteComponent(List<int> componentEdges, bool alterVertices)
        {
            var edges = new SortedSet<int>();
            var vertices = new List<SpadesVertex>();
            foreach (int e in componentEdges.OrderBy(x => x))
            {
                if (!edges.Contains(Conj(e))) edges.Add(e);
                foreach (SpadesVertex v in new[] { St(e), En(e) })
                    if (!vertices.Contains(v.Conj)) vertices.Add(v);
            }

            foreach (int e in edges)
                if (_edges.ContainsKey(e)) DeleteNow(e);
            if (!alterVertices) return;
            // std::set<VertexId>: vertex id order (it decides which compressed edge takes the first free id)
            foreach (SpadesVertex v in InIdOrder(vertices.Distinct()))
                RemoveIsolatedOrCompress(v);
        }

        // ------------------------------------------------------------ mfec (mf_ec_remover.hpp)
        /// <summary><c>FlowGraph</c>: capacities as a map of maps, a reverse entry (capacity 0) for every added edge, source 0, sink 1.</summary>
        private sealed class FlowGraph
        {
            public readonly SortedDictionary<int, SortedDictionary<int, int>> Cap = new();
            public readonly Dictionary<SpadesVertex, int> Mapping = new();
            public const int Source = 0, Sink = 1;
            private int _count;

            public FlowGraph()
            {
                AddFlowVertex();
                AddFlowVertex();
            }

            private int AddFlowVertex()
            {
                Cap[_count] = new SortedDictionary<int, int>();
                return _count++;
            }

            public void AddVertex(SpadesVertex outer) => Mapping[outer] = AddFlowVertex();

            private void AddEdge(int first, int second, int capacity)
            {
                Cap[first][second] = Cap[first].GetValueOrDefault(second) + capacity;
                Cap[second][first] = Cap[second].GetValueOrDefault(first);
            }

            public void AddEdge(SpadesVertex a, SpadesVertex b, int capacity = 10000) => AddEdge(Mapping[a], Mapping[b], capacity);
            public void AddSource(SpadesVertex v, int capacity) => AddEdge(Source, Mapping[v], capacity);
            public void AddSink(SpadesVertex v, int capacity) => AddEdge(Mapping[v], Sink, capacity);
            public int Capacity(int a, int b) => Cap.TryGetValue(a, out var m) && m.TryGetValue(b, out int c) ? c : 0;
            public bool Connected(int a, int b) => Capacity(a, b) > 0;
            public List<int> Outgoing(int v) => Cap[v].Where(p => p.Value > 0).Select(p => p.Key).ToList();
            public List<int> Incoming(int v) => Cap[v].Keys.Where(u => Connected(u, v)).ToList();

            public void PushFlow(List<int> path, int capacity)
            {
                for (int i = 0; i + 1 < path.Count; i++)
                {
                    Verify(Cap[path[i]][path[i + 1]] >= capacity, "flow push");
                    Cap[path[i]][path[i + 1]] -= capacity;
                    Cap[path[i + 1]][path[i]] += capacity;
                }
            }

            /// <summary><c>BFS::Go</c> (returns when the sink is first seen as a neighbour) + <c>MaxFlowFinder::Find</c>.</summary>
            public void FindMaxFlow()
            {
                while (true)
                {
                    var prev = new Dictionary<int, int> { [Source] = Source };
                    var queue = new Queue<int>();
                    queue.Enqueue(Source);
                    bool found = false;
                    while (queue.Count > 0 && !found)
                    {
                        int cur = queue.Dequeue();
                        foreach (int next in Outgoing(cur))
                        {
                            if (!prev.ContainsKey(next))
                            {
                                queue.Enqueue(next);
                                prev[next] = cur;
                            }

                            if (next == Sink)
                            {
                                found = true;
                                break;
                            }
                        }
                    }

                    if (!found) break;
                    var path = new List<int> { Sink };
                    for (int c = Sink; c != Source;)
                    {
                        c = prev[c];
                        path.Add(c);
                    }

                    path.Reverse();
                    int min = Capacity(path[0], path[1]);
                    for (int i = 1; i + 1 < path.Count; i++) min = Math.Min(min, Capacity(path[i], path[i + 1]));
                    Verify(min > 0, "positive flow");
                    PushFlow(path, min);
                }
            }

            /// <summary><c>StroglyConnectedComponentFinder::ColourComponents</c>: post-order of a DFS over the residual graph, then a DFS over the reversed residual graph in reverse post-order.</summary>
            public Dictionary<int, int> Colour()
            {
                var order = new List<int>();
                var visited = new HashSet<int>();
                foreach (int root in Cap.Keys)
                {
                    if (visited.Contains(root)) continue;
                    var stack = new Stack<(int v, List<int> next, int i)>();
                    visited.Add(root);
                    stack.Push((root, Outgoing(root), 0));
                    while (stack.Count > 0)
                    {
                        var (v, next, i) = stack.Pop();
                        if (i < next.Count)
                        {
                            stack.Push((v, next, i + 1));
                            int u = next[i];
                            if (visited.Add(u)) stack.Push((u, Outgoing(u), 0));
                        }
                        else
                        {
                            order.Add(v);
                        }
                    }
                }

                var colour = new Dictionary<int, int>();
                int cc = 0;
                for (int idx = order.Count - 1; idx >= 0; idx--)
                {
                    if (colour.ContainsKey(order[idx])) continue;
                    var stack = new Stack<int>();
                    colour[order[idx]] = cc;
                    stack.Push(order[idx]);
                    while (stack.Count > 0)
                    {
                        int v = stack.Pop();
                        foreach (int u in Incoming(v))
                            if (!colour.ContainsKey(u))
                            {
                                colour[u] = cc;
                                stack.Push(u);
                            }
                    }

                    cc++;
                }

                return colour;
            }
        }

        /// <summary>
        /// <c>MaxFlowECRemover::Process</c> over <c>LongEdgesExclusiveSplitter(uniqueness_length)</c> (components of the vertices connected by edges of length ≤ uniqueness_length, in vertex order,
        /// every vertex of a component is relaxed), the components deleted with <c>ComponentRemover(…, false)</c> and, at the end, <c>CompressAllVertices</c>.
        /// </summary>
        public void MaxFlowRemoveErroneousEdges(int maxLength, int uniquenessLength, int plausibilityLength)
        {
            Verify(uniquenessLength >= plausibilityLength, "uniqueness_length >= plausibility_length");
            Verify(plausibilityLength > maxLength, "plausibility_length > max_ec_length");
            bool IsTerminal(SpadesVertex v) => OutCount(v) + InCount(v) == 1;
            bool IsTip(int e) => IsTerminal(St(e)) || IsTerminal(En(e));
            bool IsSuspicious(int e) => Length(e) <= maxLength && !IsTip(e);
            bool IsPlausible(int e) => Length(e) >= plausibilityLength && !IsTip(e);
            bool IsUnique(int e) => Length(e) >= uniquenessLength;

            var relaxed = new HashSet<SpadesVertex>();
            foreach (SpadesVertex start in ExistingVertices().ToList())
            {
                if (relaxed.Contains(start)) continue;
                // ShortEdgeComponentFinder: the vertices at distance 0 (edges of length <= bound cost 0, unoriented neighbours)
                var component = new SortedSet<SpadesVertex>(Comparer<SpadesVertex>.Create(CompareVertices)) { start };
                var todo = new Stack<SpadesVertex>();
                todo.Push(start);
                while (todo.Count > 0)
                {
                    SpadesVertex v = todo.Pop();
                    foreach (int e in Ins(v).Concat(Outs(v)))
                    {
                        if (Length(e) > uniquenessLength) continue;
                        foreach (SpadesVertex w in new[] { St(e), En(e) })
                            if (component.Add(w)) todo.Push(w);
                    }
                }

                foreach (SpadesVertex v in component) relaxed.Add(v);

                var fg = new FlowGraph();
                foreach (SpadesVertex v in component) fg.AddVertex(v);
                foreach (SpadesVertex v in component)
                {
                    foreach (int e in Outs(v))
                    {
                        if (!IsUnique(e) && component.Contains(St(e)) && component.Contains(En(e))) fg.AddEdge(St(e), En(e));
                        if (IsPlausible(e) || IsUnique(e)) fg.AddSink(St(e), 1);
                    }

                    foreach (int e in Ins(v))
                        if (IsPlausible(e) || IsUnique(e)) fg.AddSource(En(e), 1);
                }

                fg.FindMaxFlow();
                if (fg.Outgoing(FlowGraph.Source).Count != 0 || fg.Incoming(FlowGraph.Sink).Count != 0) continue;
                var colouring = fg.Colour();
                var toRemove = new List<int>();
                foreach (SpadesVertex s in component)
                    foreach (int e in Outs(s))
                        if (component.Contains(En(e)) && IsSuspicious(e) && colouring[fg.Mapping[s]] != colouring[fg.Mapping[En(e)]])
                            toRemove.Add(e);
                DeleteComponent(toRemove, false);
            }

            CompressAllVertices();
        }

        // ------------------------------------------------------------ rcc (relative_coverage_remover.hpp)
        private sealed record RccParameters(double CoverageGap, long LengthBound, long TipAllowingLengthBound, long LongestConnectingPathBound, double MaxCoverage, int VertexCountLimit);

        /// <summary><c>RelativeCoverageHelper::LocalCoverage(e, v)</c> = <c>FlankingCoverage::LocalCoverage</c>: the flanking coverage of the start (<paramref name="v"/> is the start) or of the end of the edge.</summary>
        private double LocalCoverage(int e, SpadesVertex v)
        {
            if (St(e) == v) return FlankCov(e);
            Verify(En(e) == v, "LocalCoverage: the vertex is not an end of the edge");
            return FlankCov(Conj(e));
        }

        private double MaxLocalCoverage(IEnumerable<int> edges, SpadesVertex v)
        {
            double answer = 0.0;
            foreach (int e in edges) answer = Math.Max(answer, LocalCoverage(e, v));
            return answer;
        }

        private bool AnyHighlyCovered(IEnumerable<int> edges, SpadesVertex v, double baseCoverage, double gap)
            => SpadesGr(MaxLocalCoverage(edges, v), baseCoverage * gap);

        private IEnumerable<int> Incident(SpadesVertex v) => Ins(v).Concat(Outs(v));

        /// <summary><c>relative_coverage::Component</c>.</summary>
        private sealed class RccComponent
        {
            private readonly SpadesGraph _g;
            public readonly SortedSet<int> Edges = new();
            public readonly HashSet<SpadesVertex> Inner = new();
            public readonly SortedSet<SpadesVertex> Border = new(VertexByName);
            public readonly SortedSet<SpadesVertex> Terminating = new(VertexByName);
            public long Length;
            public bool ContainsDeadends;

            public RccComponent(SpadesGraph g, int e)
            {
                _g = g;
                Edges.Add(e);
                Length = g.Length(e);
                Border.Add(g.St(e));
                Border.Add(g.En(e));
            }

            public void MakeInner(SpadesVertex v)
            {
                Verify(Border.Contains(v), "MakeInner: the vertex is not on the border");
                if (OutCount(v) == 0 || InCount(v) == 0) ContainsDeadends = true;
                Inner.Add(v);
                foreach (int e in _g.Incident(v))
                {
                    if (Edges.Contains(e)) continue;
                    Edges.Add(e);
                    Length += _g.Length(e);
                    SpadesVertex other = _g.St(e) == v ? _g.En(e) : _g.St(e);
                    if (!Inner.Contains(other)) Border.Add(other);
                }

                Verify(Border.Remove(v), "RemoveFromBorder");
            }

            public void TerminateOnVertex(SpadesVertex v)
            {
                Terminating.Add(v);
                Verify(Border.Remove(v), "RemoveFromBorder");
            }
        }

        /// <summary><c>component_remover::LongestPathFinder::Find</c>; <c>null</c> = <c>NOT_FOUND</c> (a cycle or no path between terminating vertices).</summary>
        private long? RccLongestPath(RccComponent c)
        {
            var maxDistance = new Dictionary<SpadesVertex, long>();
            var stack = new List<SpadesVertex>();
            bool cycle = false;
            const long MinusInfinity = int.MinValue;

            bool TryGet(SpadesVertex v, out long distance)
            {
                if (maxDistance.TryGetValue(v, out distance)) return true;
                distance = MinusInfinity;
                foreach (int e in Ins(v))
                {
                    SpadesVertex start = St(e);
                    if (!c.Edges.Contains(e)) continue;
                    if (!maxDistance.TryGetValue(start, out long startDistance))
                    {
                        if (stack.Contains(start)) cycle = true;
                        stack.Add(start);
                        return false;
                    }

                    distance = Math.Max(distance, startDistance + Length(e));
                }

                if (c.Terminating.Contains(v)) distance = Math.Max(distance, 0);
                return true;
            }

            long answer = 0;
            foreach (SpadesVertex t in c.Terminating)
            {
                stack.Add(t);
                while (stack.Count > 0)
                {
                    if (cycle) return null;
                    SpadesVertex v = stack[^1];
                    if (TryGet(v, out long d))
                    {
                        maxDistance[v] = d;
                        stack.RemoveAt(stack.Count - 1);
                    }
                }

                if (cycle) return null;
                answer = Math.Max(answer, maxDistance[t]);
            }

            Verify(answer >= 0, "longest path >= 0");
            return answer == 0 ? null : answer;
        }

        /// <summary><c>RelativeCovComponentFinder::operator()</c> (+ <c>InnerComponentSearcher</c>, <c>ComponentChecker</c>): the edges of the relatively low covered component that starts with <paramref name="e"/>, or <c>null</c>.</summary>
        private List<int>? FindRelativeCoverageComponent(int e, RccParameters p)
        {
            SpadesVertex v = St(e);
            if (InCount(v) == 0 || OutCount(v) < 2) return null;
            double localCoverage = LocalCoverage(e, v);
            if (!(AnyHighlyCovered(Ins(v), v, localCoverage, p.CoverageGap) && AnyHighlyCovered(Outs(v), v, localCoverage, p.CoverageGap))) return null;

            var c = new RccComponent(this, e);
            while (c.Border.Count > 0)
            {
                if (c.Inner.Count > p.VertexCountLimit) return null;
                SpadesVertex w = c.Border.Min!;
                double baseCoverage = MaxLocalCoverage(Incident(w).Where(c.Edges.Contains), w);
                bool terminate = AnyHighlyCovered(Outs(w).Where(x => !c.Edges.Contains(x)), w, baseCoverage, p.CoverageGap)
                    && AnyHighlyCovered(Ins(w).Where(x => !c.Edges.Contains(x)), w, baseCoverage, p.CoverageGap);
                if (!terminate)
                {
                    c.MakeInner(w);
                    if (c.Terminating.Contains(w)) return null;
                }
                else
                {
                    c.TerminateOnVertex(w);
                }
            }

            // ComponentChecker::FullCheck
            long? longest = RccLongestPath(c);
            if (longest.HasValue && longest.Value >= p.LongestConnectingPathBound) return null;
            if (!c.ContainsDeadends && c.Length > p.LengthBound) return null;
            if ((c.ContainsDeadends || c.Length <= p.LengthBound) && c.Length > p.TipAllowingLengthBound) return null;

            if (c.Inner.Count > p.VertexCountLimit) return null;
            foreach (int x in c.Edges)
                if (SpadesGr(Cov(x), p.MaxCoverage)) return null;
            return c.Edges.ToList();
        }

        /// <summary><c>RelativeCoverageComponentRemover</c>: a <c>PersistentProcessingAlgorithm</c> over every edge (both strands) in coverage order, without change tracking.</summary>
        private sealed class RelativeCoverageComponentRemover : PersistentAlgo
        {
            private readonly RccParameters _p;

            public RelativeCoverageComponentRemover(SpadesGraph g, RccParameters p) : base(g) { _p = p; }

            protected override bool CanonicalOnly => false;
            protected override bool Interesting(int e) => G.FindRelativeCoverageComponent(e, _p) != null;
            protected override double Key(int e) => G.Cov(e);

            protected override bool Process(int e)
            {
                var component = G.FindRelativeCoverageComponent(e, _p);
                if (component == null) return false;
                Verify(component.Count > 0, "component edges");
                G.DeleteComponent(component, true);
                return true;
            }

            public override int Run(bool primary = false, double progress = 1.0)
            {
                int triggered = base.Run(primary, progress);
                Detach();
                return triggered;
            }
        }

        private PersistentAlgo NewRelativeCoverageComponentRemover(SpadesSimplificationOptions o, int readLength, double ecBound)
            => new RelativeCoverageComponentRemover(this, new RccParameters(
                o.RelativeCoverageComponentGap,
                (long)((double)readLength * o.RelativeCoverageComponentLengthCoefficient),
                (long)((double)readLength * o.RelativeCoverageComponentLengthWithTipsCoefficient),
                _k + o.RelativeCoverageComponentMaxEcLengthCoefficient,
                SpadesGe(o.RelativeCoverageComponentMaxCoverageCoefficient, 0.0) ? ecBound * o.RelativeCoverageComponentMaxCoverageCoefficient : double.MaxValue,
                o.RelativeCoverageComponentMaxVertexCount));

        // ------------------------------------------------------------ cbr (complex_bulge_remover.hpp, dominated_set_finder.hpp)
        /// <summary><c>LocalizedComponent</c>: start vertex, end vertices, the (inclusive) distance range of every vertex, and the multimap height -> vertices.</summary>
        private sealed class CbrComponent
        {
            public readonly SpadesVertex Start;
            public readonly SortedSet<SpadesVertex> Ends = new(VertexByName);
            public readonly Dictionary<SpadesVertex, (long Min, long Max)> Depth = new();
            public readonly SortedDictionary<long, List<SpadesVertex>> Heights = new();

            public CbrComponent(SpadesVertex start)
            {
                Start = start;
                Ends.Add(start);
                Depth[start] = (0, 0);
                Heights[0] = new List<SpadesVertex> { start };
            }

            public bool Contains(SpadesVertex v) => Depth.ContainsKey(v);
            public long Avg(SpadesVertex v) => Depth[v].Min;
            public IEnumerable<SpadesVertex> OnHeight(long h)
                => Heights.TryGetValue(h, out var l) ? l.Distinct().OrderBy(x => x.Name, StringComparer.Ordinal) : Enumerable.Empty<SpadesVertex>();
            public List<long> AvgDistances() => Depth.Values.Select(r => r.Min).Distinct().OrderBy(x => x).ToList();

            public void HeightAdd(long h, SpadesVertex v)
            {
                if (!Heights.TryGetValue(h, out var l)) Heights[h] = l = new List<SpadesVertex>();
                l.Add(v);
            }

            public void Remove(SpadesVertex v)
            {
                Verify(!Ends.Contains(v), "HandleDelete: an end vertex is deleted");
                if (!Depth.TryGetValue(v, out var r)) return;
                Depth.Remove(v);
                Verify(Heights.TryGetValue(r.Min, out var l) && l.Remove(v), "HandleDelete: the vertex is not on its height");
            }
        }

        private List<int> InducedEdges(IEnumerable<SpadesVertex> vertices)
        {
            var set = new HashSet<SpadesVertex>(vertices);
            var edges = new SortedSet<int>();
            foreach (SpadesVertex v in set)
                foreach (int e in Outs(v))
                    if (set.Contains(En(e))) edges.Add(e);
            return edges.ToList();
        }

        /// <summary><c>DominatedSetFinder::FillDominated</c> (no vertex count limit); the dominated map is kept also when the length limit stopped the search.</summary>
        private SortedDictionary<SpadesVertex, (long Min, long Max)> CbrDominated(SpadesVertex start, long maxLength)
        {
            var dominated = new SortedDictionary<SpadesVertex, (long Min, long Max)>(VertexByName) { [start] = (0, 0) };
            var queue = new Queue<SpadesVertex>();
            bool CanBeProcessed(SpadesVertex w) => Ins(w).All(e => dominated.ContainsKey(St(e)));
            void Update(SpadesVertex w)
            {
                foreach (int e in Outs(w))
                    if (CanBeProcessed(En(e))) queue.Enqueue(En(e));
            }

            Update(start);
            while (queue.Count > 0)
            {
                SpadesVertex w = queue.Dequeue();
                long min = long.MaxValue, max = 0;
                Verify(InCount(w) > 0 && CanBeProcessed(w), "NeighbourDistanceRange");
                foreach (int e in Ins(w))
                {
                    var r = dominated[St(e)];
                    long lo = r.Min + Length(e), hi = r.Max + Length(e);
                    if (lo < min) min = lo;
                    if (hi > max) max = hi;
                }

                Verify(max > 0 && min <= max, "NeighbourDistanceRange");
                if (min > maxLength) break;
                if (Outs(w).Any(e => En(e) == start)) continue;
                dominated.TryAdd(w, (min, max));
                Update(w);
            }

            return dominated;
        }

        /// <summary><c>LocalizedComponentFinder</c>.</summary>
        private sealed class CbrComponentFinder
        {
            private const int ExitBound = 32;
            private readonly SpadesGraph _g;
            private readonly long _lengthDiff;
            private readonly SortedDictionary<SpadesVertex, (long Min, long Max)> _dominated;
            private readonly SortedSet<SpadesVertex> _interfering = new(VertexByName);
            public readonly CbrComponent Component;

            public CbrComponentFinder(SpadesGraph g, long maxLength, long lengthDiff, SpadesVertex start)
            {
                _g = g;
                _lengthDiff = lengthDiff;
                Component = new CbrComponent(start);
                _dominated = g.CbrDominated(start, maxLength);
            }

            private bool IsEnd(SpadesVertex v) => !Outs(v).Any(e => Component.Contains(_g.En(e)));

            private void AddVertex(SpadesVertex v, (long Min, long Max) range)
            {
                if (!Component.Depth.ContainsKey(v)) Component.Depth[v] = range;
                Component.HeightAdd(range.Min, v);
                foreach (int e in _g.Ins(v)) Component.Ends.Remove(_g.St(e));
                if (IsEnd(v)) Component.Ends.Add(v);
            }

            private bool ProcessLocality(SpadesVertex v)
            {
                var processed = new List<SpadesVertex>();
                var unprocessed = new List<SpadesVertex>();
                foreach (int e in Outs(v))
                {
                    SpadesVertex w = _g.En(e);
                    if (Component.Contains(w)) processed.Add(w);
                    else unprocessed.Add(w);
                }

                if (processed.Count > 0)
                {
                    foreach (SpadesVertex w in unprocessed)
                    {
                        if (_dominated.ContainsKey(w)) _interfering.Add(w);
                        else return false;
                    }
                }

                return true;
            }

            private bool AddVertexWithBackwardPaths(SpadesVertex v)
            {
                var queue = new Queue<SpadesVertex>();
                queue.Enqueue(v);
                while (queue.Count > 0)
                {
                    SpadesVertex next = queue.Dequeue();
                    if (!ProcessLocality(next)) return false;
                    if (!Component.Contains(next))
                    {
                        Verify(_dominated.ContainsKey(v), "dominated vertex");
                        AddVertex(next, _dominated[next]);
                        foreach (int e in _g.Ins(next)) queue.Enqueue(_g.St(e));
                    }
                }

                return true;
            }

            private bool CloseComponent()
            {
                while (_interfering.Count > 0)
                {
                    SpadesVertex v = _interfering.Min!;
                    _interfering.Remove(v);
                    if (!AddVertexWithBackwardPaths(v)) return false;
                }

                return true;
            }

            private bool CheckCompleteness()
            {
                foreach (SpadesVertex v in Component.Depth.Keys)
                {
                    if (v == Component.Start) continue;
                    bool allIn = Outs(v).All(e => Component.Contains(_g.En(e)));
                    bool allOut = Outs(v).All(e => !Component.Contains(_g.En(e)));
                    if (!allIn && !allOut) return false;
                }

                return true;
            }

            public bool NeedsProjection()
            {
                foreach (SpadesVertex v in Component.Depth.Keys)
                {
                    if (v == Component.Start) continue;
                    Verify(_g.Ins(v).All(e => Component.Contains(_g.St(e))), "Strange component");
                    if (InCount(v) > 1) return true;
                }

                return false;
            }

            public bool ProceedFurther()
            {
                do
                {
                    SpadesVertex? next = null;
                    long min = long.MaxValue;
                    foreach (var (v, r) in _dominated)
                        if (!Component.Contains(v) && r.Min < min)
                        {
                            min = r.Min;
                            next = v;
                        }

                    if (next == null) return false;
                    _interfering.Add(next);
                    if (!CloseComponent()) return false;
                }
                while (!NeedsProjection());

                Verify(_interfering.Count == 0 && CheckCompleteness(), "component completeness");
                foreach (SpadesVertex v in Component.Ends)
                    if (Component.Depth[v].Max - Component.Depth[v].Min > _lengthDiff) return false;
                foreach (int e in _g.InducedEdges(Component.Depth.Keys))
                    if (Component.Avg(_g.En(e)) <= Component.Avg(_g.St(e))) return false;
                var conjugates = new HashSet<SpadesVertex>();
                foreach (SpadesVertex v in Component.Depth.Keys)
                {
                    if (conjugates.Contains(v)) return false;          // ContainsConjugateVertices
                    conjugates.Add(v.Conj);
                }

                return Component.Ends.Count <= ExitBound;
            }
        }

        private sealed class CbrDsu
        {
            private readonly int[] _parent, _size;

            public CbrDsu(int n)
            {
                _parent = Enumerable.Range(0, n).ToArray();
                _size = Enumerable.Repeat(1, n).ToArray();
            }

            public int Find(int x)
            {
                while (_parent[x] != x) x = _parent[x] = _parent[_parent[x]];
                return x;
            }

            public void Unite(int a, int b)
            {
                a = Find(a);
                b = Find(b);
                if (a == b) return;
                if (_size[a] < _size[b]) (a, b) = (b, a);
                _parent[b] = a;
                _size[a] += _size[b];
            }

            public int SetSize(int x) => _size[Find(x)];
        }

        /// <summary><c>ComponentColoring</c>: the colour of a vertex is the set of the exits (bit per exit, in exit order) reachable from it; the colour of an edge is the colour of its end.</summary>
        private sealed class CbrColoring
        {
            private readonly SpadesGraph _g;
            public readonly Dictionary<SpadesVertex, long> Colors = new();
            public readonly int ColorCount;

            public CbrColoring(SpadesGraph g, CbrComponent c)
            {
                _g = g;
                ColorCount = c.Ends.Count;
                Verify(ColorCount <= 63, "exit count");
                int i = 0;
                foreach (SpadesVertex v in c.Ends) Colors[v] = 1L << i++;
                foreach (var (_, vs) in c.Heights.Reverse())
                    foreach (SpadesVertex v in Enumerable.Reverse(vs))
                        if (!Colors.ContainsKey(v)) Colors[v] = Count(v);
            }

            private long Count(SpadesVertex v)
            {
                long answer = 0;
                foreach (int e in Outs(v)) answer |= Color(e);
                return answer;
            }

            public long Color(SpadesVertex v)
            {
                Verify(Colors.ContainsKey(v), "colour of a vertex");
                return Colors[v];
            }

            public long Color(int e) => Color(_g.En(e));
            public static int CountPrimitive(long color)
            {
                int n = BitOperations.PopCount((ulong)color);
                Verify(n > 0, "primitive colours");
                return n;
            }

            public static int AnyPrimitive(long color) => BitOperations.TrailingZeroCount((ulong)color);
            public static bool IsSubset(long super, long sub) => (super | sub) == super;
            public void OnSplit(SpadesVertex newVertex, int secondEdge) => Colors.TryAdd(newVertex, Color(secondEdge));
        }

        /// <summary><c>SkeletonTree</c>.</summary>
        private sealed class CbrTree
        {
            public readonly SortedSet<int> Edges;
            public readonly HashSet<SpadesVertex> Vertices = new();

            public CbrTree(SpadesGraph g, IEnumerable<int> edges)
            {
                Edges = new SortedSet<int>(edges);
                foreach (int e in Edges)
                {
                    Vertices.Add(g.St(e));
                    Vertices.Add(g.En(e));
                }
            }
        }

        /// <summary><c>SkeletonTreeFinder</c>.</summary>
        private sealed class CbrTreeFinder
        {
            private readonly SpadesGraph _g;
            private readonly CbrComponent _c;
            private readonly CbrColoring _col;
            private readonly List<long> _levels;
            private readonly CbrDsu _dsu;
            private readonly HashSet<SpadesVertex> _goodVertices = new();
            private readonly HashSet<int> _goodEdges = new();
            private readonly Dictionary<SpadesVertex, List<int>> _next = new();
            private readonly Dictionary<SpadesVertex, long> _subtree = new();

            public CbrTreeFinder(SpadesGraph g, CbrComponent c, CbrColoring col)
            {
                _g = g;
                _c = c;
                _col = col;
                _levels = c.AvgDistances();
                _dsu = new CbrDsu(c.Ends.Count);
                foreach (SpadesVertex v in c.Ends)
                {
                    _goodVertices.Add(v);
                    _subtree[v] = 0;
                }
            }

            private bool Consistent(long color) => _dsu.SetSize(_dsu.Find(CbrColoring.AnyPrimitive(color))) == CbrColoring.CountPrimitive(color);

            private bool IsGoodEdge(int e)
            {
                SpadesVertex end = _g.En(e);
                return _goodVertices.Contains(end) && Consistent(_col.Color(end));
            }

            private void UpdatePartition(SpadesVertex v)
            {
                Verify(OutCount(v) > 0, "UpdateColorPartitionWithVertex");
                var outs = Outs(v);
                int ds = _dsu.Find(CbrColoring.AnyPrimitive(_col.Color(outs[0])));
                foreach (int e in outs) _dsu.Unite(ds, _dsu.Find(CbrColoring.AnyPrimitive(_col.Color(e))));
            }

            private bool IsGoodVertex(SpadesVertex v)
            {
                if (!Consistent(_col.Color(v))) return false;
                long union = 0;
                foreach (int e in Outs(v))
                    if (_goodEdges.Contains(e)) union |= _col.Color(e);
                return _col.Color(v) == union;
            }

            private long AbsoluteCoverage(int e) => (long)(_g.Cov(e) * (double)_g.Length(e));

            private void UpdateNextEdgesAndCoverage(SpadesVertex v)
            {
                var bestCoverage = new SortedDictionary<long, long>();
                var bestEdge = new SortedDictionary<long, int>();
                foreach (int e in Outs(v))
                {
                    if (!_goodEdges.Contains(e)) continue;
                    SpadesVertex end = _g.En(e);
                    long color = _col.Color(e);
                    Verify(_subtree.ContainsKey(end), "subtree coverage");
                    long candidate = _subtree[end] + AbsoluteCoverage(e);
                    if (candidate >= bestCoverage.GetValueOrDefault(color))
                    {
                        bestCoverage[color] = candidate;
                        bestEdge[color] = e;
                    }
                }

                _next[v] = bestEdge.Values.Distinct().OrderBy(x => x).ToList();
                _subtree[v] = bestCoverage.Values.Sum();
            }

            public bool FindTree()
            {
                for (int level = _levels.Count - 1; level >= 0; level--)
                {
                    var vertices = _c.OnHeight(_levels[level]).ToList();
                    Verify(vertices.Count > 0, "level vertices");
                    foreach (SpadesVertex v in vertices)
                    {
                        if (_c.Ends.Contains(v)) continue;
                        foreach (int e in Outs(v))
                            if (IsGoodEdge(e)) _goodEdges.Add(e);
                    }

                    foreach (SpadesVertex v in vertices)
                    {
                        if (_c.Ends.Contains(v)) continue;
                        UpdatePartition(v);
                        if (IsGoodVertex(v))
                        {
                            _goodVertices.Add(v);
                            UpdateNextEdgesAndCoverage(v);
                        }
                    }
                }

                return _goodVertices.Contains(_c.Start);
            }

            public SortedSet<int> TreeEdges()
            {
                var answer = new SortedSet<int>();
                var queue = new Queue<SpadesVertex>();
                queue.Enqueue(_c.Start);
                while (queue.Count > 0)
                {
                    SpadesVertex v = queue.Dequeue();
                    if (!_next.TryGetValue(v, out var edges)) continue;
                    foreach (int e in edges)
                    {
                        answer.Add(e);
                        queue.Enqueue(_g.En(e));
                    }
                }

                return answer;
            }
        }

        /// <summary><c>CandidateFinder::Check</c>: some candidate component of the vertex has a skeleton tree.</summary>
        private bool CbrCandidate(SpadesVertex v, long maxLength, long lengthDiff)
        {
            var finder = new CbrComponentFinder(this, maxLength, lengthDiff, v);
            while (finder.ProceedFurther())
            {
                var coloring = new CbrColoring(this, finder.Component);
                if (new CbrTreeFinder(this, finder.Component, coloring).FindTree()) return true;
            }

            return false;
        }

        /// <summary>The vertex-removal events of the glue: the start and the end of the removed edge are deleted from the graph when nothing is attached to them any more.</summary>
        private static void CbrVertexDeleted(CbrComponent c, CbrColoring col, CbrTree tree, SpadesVertex v)
        {
            if (VertexExists(v)) return;
            c.Remove(v);
            col.Colors.Remove(v);
            Verify(!tree.Vertices.Contains(v), "SkeletonTree::HandleDelete(vertex)");
        }

        /// <summary><c>ComponentProjector::ProjectComponent</c>; false when a split position was out of the edge (the added vertices are returned for the revert).</summary>
        private bool CbrProject(CbrComponent c, CbrColoring col, CbrTree tree, List<SpadesVertex> added)
        {
            // SplitComponent
            var levels = c.AvgDistances();
            foreach (int original in InducedEdges(c.Depth.Keys))
            {
                SpadesVertex startVertex = St(original), endVertex = En(original);
                long startDist = c.Avg(startVertex), endDist = c.Avg(endVertex);
                long offset = startDist;
                int e = original;
                foreach (long curr in levels.Where(h => h >= startDist && h <= endDist))
                {
                    if (curr == startDist || curr == endDist) continue;
                    long pos = curr - offset;
                    if (pos >= Length(e)) return false;
                    SpadesVertex splitStart = St(e);
                    bool inTree = tree.Edges.Contains(e);
                    var (first, second) = SplitEdge(e, (int)pos);
                    SpadesVertex inner = En(first);
                    added.Add(inner);
                    added.Add(inner.Conj);
                    // LocalizedComponent / ComponentColoring / SkeletonTree HandleSplit
                    var range = c.Depth[splitStart];
                    var shifted = (range.Min + Length(first), range.Max + Length(first));
                    c.Depth.TryAdd(inner, shifted);
                    c.HeightAdd(shifted.Item1, inner);
                    col.OnSplit(inner, second);
                    if (inTree)
                    {
                        tree.Edges.Remove(e);
                        tree.Vertices.Add(inner);
                        tree.Edges.Add(first);
                        tree.Edges.Add(second);
                    }

                    Verify(c.Avg(inner) == curr, "split vertex height");
                    e = second;
                    offset = curr;
                }
            }

            // projection of every edge of the split component onto the tree edge of its colour
            var queue = new SortedSet<int>(InducedEdges(c.Depth.Keys));
            while (queue.Count > 0)
            {
                int e = queue.Min;
                long startHeight = c.Avg(St(e)), endHeight = c.Avg(En(e));
                long color = col.Color(e);
                int target = -1;
                foreach (SpadesVertex v in c.OnHeight(startHeight))
                {
                    if (c.Ends.Contains(v)) continue;
                    foreach (int x in Outs(v))
                    {
                        Verify(c.Avg(En(x)) == endHeight, "CorrespondingTreeEdge: end height");
                        if (tree.Edges.Contains(x) && CbrColoring.IsSubset(col.Color(x), color))
                        {
                            target = x;
                            break;
                        }
                    }

                    if (target >= 0) break;
                }

                Verify(target >= 0, "CorrespondingTreeEdge");
                if (target != e)
                {
                    SpadesVertex s1 = St(e), t1 = En(e);
                    if (c.Contains(s1) && c.Contains(t1))
                    {
                        Verify(c.Contains(St(target)) && c.Contains(En(target)), "ComponentColoring::HandleGlue");
                        Verify(CbrColoring.IsSubset(col.Color(target), col.Color(e)), "ComponentColoring::HandleGlue: subset");
                    }

                    bool targetInTree = tree.Edges.Contains(target);
                    int conjE = Conj(e), conjTarget = Conj(target);
                    int glued = GlueEdges(e, target);
                    if (targetInTree)
                    {
                        tree.Edges.Remove(target);
                        tree.Edges.Add(glued);
                    }

                    queue.Remove(conjE);
                    queue.Remove(conjTarget);
                    queue.Remove(target);
                    CbrVertexDeleted(c, col, tree, s1);
                    CbrVertexDeleted(c, col, tree, t1);
                }

                queue.Remove(e);
            }

            return true;
        }

        /// <summary><c>ComplexBulgeRemover</c>: <c>PersistentProcessingAlgorithm&lt;VertexId&gt;</c> over the vertices that have a candidate component with a skeleton tree, without change tracking.</summary>
        private sealed class ComplexBulgeRemoverAlgo
        {
            private readonly SpadesGraph _g;
            private readonly long _maxLength, _lengthDiff;

            public ComplexBulgeRemoverAlgo(SpadesGraph g, long maxLength, long lengthDiff)
            {
                _g = g;
                _maxLength = maxLength;
                _lengthDiff = lengthDiff;
            }

            public int Run(bool primary, double progress)
            {
                // SmartVertexIterator: all vertices (both strands) in id order; an entry keeps the id it was queued with, because a freed id is given out again
                var queue = new SortedSet<(int Id, SpadesVertex Vertex)>(Comparer<(int Id, SpadesVertex Vertex)>.Create((a, b) =>
                    a.Id != b.Id ? a.Id.CompareTo(b.Id) : string.CompareOrdinal(a.Vertex.Name, b.Vertex.Name)));
                foreach (SpadesVertex v in _g.ExistingVertices().ToList())
                    if (_g.CbrCandidate(v, _maxLength, _lengthDiff)) Enqueue(queue, v);
                int triggered = 0;
                while (queue.Count > 0)
                {
                    var (id, v) = queue.Min;
                    if (VertexExists(v) && (VertexIdOrMax(v)) == id && Process(v, queue)) triggered++;
                    // DynamicQueueIterator::operator++ erases the current element after it is processed, also when it was returned for consideration meanwhile
                    queue.Remove((id, v));
                }

                return triggered;
            }

            private static void Enqueue(SortedSet<(int Id, SpadesVertex Vertex)> queue, SpadesVertex v) => queue.Add((VertexIdOrMax(v), v));

            private bool Process(SpadesVertex v, SortedSet<(int Id, SpadesVertex Vertex)> queue)
            {
                var added = new List<SpadesVertex>();
                var finder = new CbrComponentFinder(_g, _maxLength, _lengthDiff, v);
                while (finder.ProceedFurther())
                {
                    var c = finder.Component;
                    var coloring = new CbrColoring(_g, c);
                    var treeFinder = new CbrTreeFinder(_g, c, coloring);
                    if (!treeFinder.FindTree()) continue;
                    var tree = new CbrTree(_g, treeFinder.TreeEdges());
                    bool projected = _g.CbrProject(c, coloring, tree, added);
                    foreach (SpadesVertex a in added) Enqueue(queue, a);
                    if (!projected) continue;
                    foreach (SpadesVertex p in InIdOrder(c.Depth.Keys))
                    {
                        foreach (var n in _g.Incident(p).SelectMany(e => new[] { _g.St(e), _g.En(e) }).Distinct().ToList())
                            Enqueue(queue, n);
                        _g.Compress(p);
                    }

                    return true;
                }

                // the revert of a failed attempt: the vertices added by the split are compressed
                foreach (SpadesVertex a in InIdOrder(added.Distinct()))
                    _g.Compress(a);
                return false;
            }
        }

        private ComplexBulgeRemoverAlgo NewComplexBulgeRemover(SpadesSimplificationOptions o)
            => new(this, (long)((double)_k * o.ComplexBulgeMaxRelativeLength), o.ComplexBulgeMaxLengthDifference);
    }

    #endregion
}
