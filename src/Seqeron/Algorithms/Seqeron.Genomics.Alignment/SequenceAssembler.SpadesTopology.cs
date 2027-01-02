using System.Globalization;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Topology-based erroneous-connection removal of the SPAdes simplification (<c>topology_simplif_enabled true</c> in <c>simplification.info</c>): the parameters of the
/// <c>tec</c> (topology-based EC remover, also used by the multiplicity-counting remover), <c>trec</c> (topology + reliability), <c>isec</c> (interstrand EC remover /
/// thorn remover) and <c>ttc</c> (topology tip clipper) blocks. Defaults are the values of <c>simplification.info</c> (ablab/spades v3.15.5).
/// </summary>
public sealed record SpadesTopologyOptions
{
    /// <summary><c>tec.max_ec_length_coefficient</c> (max EC length = k + value).</summary>
    public int TecMaxEcLengthCoefficient { get; init; } = 55;
    /// <summary><c>tec.uniqueness_length</c>.</summary>
    public int TecUniquenessLength { get; init; } = 1500;
    /// <summary><c>tec.plausibility_length</c>.</summary>
    public int TecPlausibilityLength { get; init; } = 200;
    /// <summary><c>trec.max_ec_length_coefficient</c>.</summary>
    public int TrecMaxEcLengthCoefficient { get; init; } = 100;
    /// <summary><c>trec.uniqueness_length</c>.</summary>
    public int TrecUniquenessLength { get; init; } = 1500;
    /// <summary><c>trec.unreliable_coverage</c>.</summary>
    public double TrecUnreliableCoverage { get; init; } = 2.5;
    /// <summary><c>isec.max_ec_length_coefficient</c>.</summary>
    public int IsecMaxEcLengthCoefficient { get; init; } = 100;
    /// <summary><c>isec.uniqueness_length</c>.</summary>
    public int IsecUniquenessLength { get; init; } = 1500;
    /// <summary><c>isec.span_distance</c>.</summary>
    public int IsecSpanDistance { get; init; } = 15000;
    /// <summary><c>ttc.length_coeff</c> (tip length bound <c>max(round(min(k, RL/2)·coeff), RL)</c>).</summary>
    public double TtcLengthCoefficient { get; init; } = 3.5;
    /// <summary><c>ttc.plausibility_length</c>.</summary>
    public int TtcPlausibilityLength { get; init; } = 250;
    /// <summary><c>ttc.uniqueness_length</c>.</summary>
    public int TtcUniquenessLength { get; init; } = 1500;

    /// <summary><c>mfec.enabled</c> (default <c>false</c>): the max-flow erroneous-connection remover (<c>MaxFlowECRemover</c>, <c>mf_ec_remover.hpp</c>), the last member of <c>FinalRemoveErroneousEdges</c>.</summary>
    public bool MaxFlowEcRemover { get; init; }
    /// <summary><c>mfec.max_ec_length_coefficient</c> (30): max EC length = k + value.</summary>
    public int MfecMaxEcLengthCoefficient { get; init; } = 30;
    /// <summary><c>mfec.uniqueness_length</c> (1500): also the bound of the edges that connect the vertices of one component.</summary>
    public int MfecUniquenessLength { get; init; } = 1500;
    /// <summary><c>mfec.plausibility_length</c> (200). The reference constructor <c>VERIFY</c>s <c>k + max_ec_length_coefficient &lt; plausibility_length &lt;= uniqueness_length</c>, which release builds compile out; other values run as there.</summary>
    public int MfecPlausibilityLength { get; init; } = 200;
}

public static partial class SequenceAssembler
{
    private sealed partial class SpadesGraph
    {
        // ------------------------------------------------------------ directions / path finders (directions.hpp, path_finders.hpp)
        private IReadOnlyList<int> DirOut(SpadesVertex v, bool forward) => forward ? Outs(v) : Ins(v);
        private IReadOnlyList<int> DirIn(SpadesVertex v, bool forward) => forward ? Ins(v) : Outs(v);
        private SpadesVertex DirStart(int e, bool forward) => forward ? St(e) : En(e);
        private SpadesVertex DirEnd(int e, bool forward) => forward ? En(e) : St(e);

        /// <summary><c>CumulativeLength(UniquePathFinder(e, direction))</c>.</summary>
        private long UniquePathLength(int e, bool forward)
        {
            long total = Length(e);
            int cur = e;
            var was = new HashSet<int>();
            while (DirOut(DirEnd(cur, forward), forward).Count == 1)
            {
                cur = DirOut(DirEnd(cur, forward), forward)[0];
                if (!was.Add(cur)) break;
                total += Length(cur);
            }

            return total;
        }

        /// <summary>
        /// Length of the <c>PlausiblePathFinder</c> path: <c>DFS::find</c> returns the (length, edge) of the longest path through unique-incoming junctions up to the bound (strictly greater
        /// replaces; children in id order) and <c>RestoreAnswer</c> walks back from that edge over the unique incoming edges until the first edge equal to the start edge - on a loop this is
        /// shorter than the DFS length.
        /// </summary>
        private long PlausiblePathLength(int e, bool forward, int bound)
        {
            // DFS::find: the first edge in pre-order with the greatest cumulative length. An explicit stack: on a loop the walk runs until
            // the length reaches the bound, so its depth is bounded only by the bound (ttc.plausibility_length).
            (long length, int edge) Find(int first)
            {
                var result = (length: 0L, edge: first);
                var stack = new Stack<(int Edge, long Length)>();
                stack.Push((first, 0));
                while (stack.Count > 0)
                {
                    var (edge, length) = stack.Pop();
                    length += Length(edge);
                    if (length > result.length) result = (length, edge);
                    SpadesVertex cross = DirEnd(edge, forward);
                    if (length < bound && DirIn(cross, forward).Count == 1)
                    {
                        var next = DirOut(cross, forward);
                        for (int i = next.Count - 1; i >= 0; i--) stack.Push((next[i], length));
                    }
                }

                return result;
            }

            int end = Find(e).edge;
            long total = Length(e);
            while (end != e)
            {
                total += Length(end);
                end = DirIn(DirStart(end, forward), forward)[0];
            }

            return total;
        }

        private bool UniquePathLengthLowerBound(int e, int minLength) => Math.Max(UniquePathLength(e, true), UniquePathLength(e, false)) >= minLength;
        private bool PlausiblePathLengthLowerBound(int e, int finderBound, int minLength)
            => Math.Max(PlausiblePathLength(e, true, finderBound), PlausiblePathLength(e, false, finderBound)) >= minLength;

        /// <summary><c>UniquenessPlausabilityCondition::Check</c>: in some direction the start vertex has a single incoming edge that is unique and an alternative outgoing edge that is plausible.</summary>
        private bool UniquenessPlausibility(int e, Func<int, bool, bool> unique, Func<int, bool> plausible)
        {
            foreach (bool forward in new[] { true, false })
            {
                var incoming = DirIn(DirStart(e, forward), forward);
                if (incoming.Count != 1 || !unique(incoming[0], !forward)) continue;
                foreach (int other in DirOut(DirStart(e, forward), forward))
                    if (other != e && plausible(other)) return true;
            }

            return false;
        }

        /// <summary><c>AdditionalMDAThornCondition::Check</c>.</summary>
        private bool MdaThornCondition(int e, int uniquenessLength)
        {
            bool CheckUnique(SpadesVertex v) => InCount(v) == 1 && Length(v.In!.First()) >= uniquenessLength;
            bool Alternatives(IEnumerable<int> edges)
            {
                foreach (int x in edges)
                    if (x != e && Length(x) < 400 && XMath.Gr(15.0, Cov(x) / Cov(e))) return false;
                return true;
            }

            SpadesVertex s = St(e), t = En(e);
            return CheckUnique(s) || CheckUnique(t.Conj)
                || (Alternatives(Outs(s).Concat(Ins(s))) && Alternatives(Outs(t).Concat(Ins(t))));
        }

        /// <summary><c>TopologicalThornCondition::Check</c> (<c>max_edge_cnt</c> unbounded): a path of at most <paramref name="span"/> from the start of the edge to the conjugate of its end.</summary>
        private bool ThornCondition(int e, int span)
        {
            SpadesVertex s = St(e), t = En(e);
            if (s == t || OutCount(s) != 2 || InCount(s) != 1 || OutCount(t) != 1 || InCount(t) != 2) return false;
            SpadesVertex target = t.Conj;
            if (target == s) return true;
            // PathProcessor: bounded Dijkstra from the start (3000 settled vertices); the reverse DFS then finds a path iff the target was reached within the bound
            var best = new Dictionary<SpadesVertex, int>();
            var settled = new Dictionary<SpadesVertex, int>();
            var heap = new PriorityQueue<SpadesVertex, (int, SpadesVertex)>(Comparer<(int Distance, SpadesVertex Vertex)>.Create(
                (a, b) => a.Distance != b.Distance ? a.Distance.CompareTo(b.Distance) : Comparer<string>.Default.Compare(a.Vertex.Name, b.Vertex.Name)));
            heap.Enqueue(s, (0, s));
            while (heap.TryDequeue(out SpadesVertex? v, out var pr))
            {
                if (settled.ContainsKey(v)) continue;
                if (settled.Count >= 3000) break;
                settled[v] = pr.Item1;
                foreach (int x in Outs(v))
                {
                    int nd = pr.Item1 + Length(x);
                    if (nd > span) continue;
                    SpadesVertex w = En(x);
                    if (!best.TryGetValue(w, out int old) || nd < old)
                    {
                        best[w] = nd;
                        heap.Enqueue(w, (nd, w));
                    }
                }
            }

            return settled.TryGetValue(target, out int d) && d <= span;
        }

        // ------------------------------------------------------------ algorithms
        /// <summary><c>EdgeRemovingAlgorithm::Run(comparator, proceed)</c>: every edge (both strands) in key order (the condition is evaluated lazily when the edge is reached), removal by <c>EdgeRemover::DeleteEdge</c>.</summary>
        private sealed class EdgeRemoving : PersistentAlgo
        {
            private readonly Func<int, bool> _cond;
            private readonly Func<int, double> _key;
            private readonly Func<int, bool> _proceed;

            public EdgeRemoving(SpadesGraph g, Func<int, bool> cond, Func<int, double> key, Func<int, bool> proceed) : base(g)
            {
                _cond = cond; _key = key; _proceed = proceed;
            }

            // conjugate_symmetry false: both strands are visited - the thorn condition (path from the start to the conjugate of the end) is not symmetric
            protected override bool CanonicalOnly => false;
            protected override bool Interesting(int e) => true;
            protected override double Key(int e) => _key(e);
            protected override bool Proceed(int e) => _proceed(e);

            protected override bool Process(int e)
            {
                if (!G.HasAlt(e) || !_cond(e)) return false;
                G.DeleteEdge(e);
                return true;
            }
        }

        /// <summary><c>ParallelEdgeRemovingAlgorithm</c> over a predicate in length order (<c>TipClipperInstance(condition)</c>, <c>DeadEndInstance</c>).</summary>
        private sealed class PredicateClipper : PersistentAlgo
        {
            private readonly Func<int, bool> _cond;
            private readonly bool _tracking;

            public PredicateClipper(SpadesGraph g, Func<int, bool> cond, bool tracking) : base(g) { _cond = cond; _tracking = tracking; }

            protected override bool Interesting(int e) => _cond(e);
            protected override double Key(int e) => G.Length(e);

            protected override bool Process(int e)
            {
                if (!_cond(e)) return false;
                G.DeleteEdge(e);
                return true;
            }

            public override int Run(bool primary = false, double progress = 1.0)
            {
                int triggered = base.Run(primary, progress);
                if (!_tracking) Detach();         // PersistentProcessingAlgorithm: without change tracking the iterator is detached after every run
                return triggered;
            }
        }

        private bool RunEdgeRemoving(Func<int, bool> cond, Func<int, double> key, Func<int, bool> proceed)
        {
            var algo = new EdgeRemoving(this, cond, key, proceed);
            int triggered = algo.Run(true);
            algo.Detach();
            return triggered > 0;
        }

        /// <summary><c>FinalRemoveErroneousEdges</c> (<c>simplification.cpp</c>): tec, trec, thorns, multiplicity counting (and the disabled max-flow remover); the result is the OR of all of them.</summary>
        public bool FinalRemoveErroneousEdges(SpadesTopologyOptions o)
        {
            bool changed = false;
            int PlausibleBound(int plausibility) => 2 * plausibility;

            // TopologyRemoveErroneousEdges (tec): length order, DefaultUniquenessPlausabilityCondition
            int tecMax = _k + o.TecMaxEcLengthCoefficient;
            changed |= RunEdgeRemoving(
                e => UniquenessPlausibility(e, (x, _) => UniquePathLengthLowerBound(x, o.TecUniquenessLength),
                    x => PlausiblePathLengthLowerBound(x, PlausibleBound(o.TecPlausibilityLength), o.TecPlausibilityLength)),
                e => Length(e), e => Length(e) <= tecMax);

            // TopologyReliabilityRemoveErroneousEdges (trec): coverage <= unreliable_coverage, unique, any plausibility
            int trecMax = _k + o.TrecMaxEcLengthCoefficient;
            changed |= RunEdgeRemoving(
                e => XMath.Le(Cov(e), o.TrecUnreliableCoverage)
                    && UniquenessPlausibility(e, (x, _) => UniquePathLengthLowerBound(x, o.TrecUniquenessLength), _ => true),
                e => Length(e), e => Length(e) <= trecMax);

            // RemoveThorns (isec): coverage order, unbounded
            int isecMax = _k + o.IsecMaxEcLengthCoefficient;
            changed |= RunEdgeRemoving(
                e => Length(e) <= isecMax && MdaThornCondition(e, o.IsecUniquenessLength) && ThornCondition(e, o.IsecSpanDistance),
                e => Cov(e), _ => true);

            // MultiplicityCountingRemoveErroneousEdges (tec parameters): uniqueness by multiplicity counting (depth 8), plausible path
            changed |= RunEdgeRemoving(
                e => UniquenessPlausibility(e,
                        (x, forward) => MultiplicityCount(x, forward ? En(x) : St(x), o.TecUniquenessLength) is long m && m <= 1,
                        x => PlausiblePathLengthLowerBound(x, PlausibleBound(o.TecPlausibilityLength), o.TecPlausibilityLength)),
                e => Length(e), e => Length(e) <= tecMax);

            // MaxFlowRemoveErroneousEdges (mfec): its Process() always returns false, so it never adds to the result
            if (o.MaxFlowEcRemover)
                MaxFlowRemoveErroneousEdges(_k + o.MfecMaxEcLengthCoefficient, o.MfecUniquenessLength, o.MfecPlausibilityLength);
            return changed;
        }

        /// <summary><c>TopologyTipClipperInstance</c>: tip clipper over <c>LengthUpperBound(MaxTipLength(RL, k, ttc.length_coeff)) &amp; DefaultUniquenessPlausabilityCondition</c> without change tracking.</summary>
        private PersistentAlgo NewTopologyTipClipper(SpadesTopologyOptions o, int readLength)
        {
            int bound = SpadesMaxTipLength(readLength, _k, o.TtcLengthCoefficient);
            return new PredicateClipper(this,
                e => TipCondition(e) && Length(e) <= bound
                    && UniquenessPlausibility(e, (x, _) => UniquePathLengthLowerBound(x, o.TtcUniquenessLength),
                        x => PlausiblePathLengthLowerBound(x, (int)Math.Min(2L * o.TtcPlausibilityLength, int.MaxValue), o.TtcPlausibilityLength)),
                false);
        }

        // ------------------------------------------------------------ red (relative_coverage_remover.hpp)
        /// <summary><c>HighCoverageComponentFinder::CumulativeEdgeLength</c> (<c>CoverageBoundedDFS::Fill</c>, edge limit 500): total length of the edges of coverage &gt;= bound reachable from <paramref name="v"/> through incident edges.</summary>
        private long HighCoverageNeighbourhoodLength(SpadesVertex v, double bound, long lengthLimit)
        {
            long total = 0;
            var processed = new HashSet<int>();

            void Fill(int edge)
            {
                if (total >= lengthLimit || processed.Count > 500) return;
                if (XMath.Gr(bound, Cov(edge))) return;
                if (processed.Contains(edge) || processed.Contains(Conj(edge))) return;
                total += Length(edge);
                processed.Add(edge);
                processed.Add(Conj(edge));
                SpadesVertex end = En(edge);
                foreach (int x in Ins(end).Concat(Outs(end))) Fill(x);
                SpadesVertex start = St(edge);
                foreach (int x in Ins(start).Concat(Outs(start))) Fill(x);
            }

            foreach (int x in Outs(v)) Fill(x);
            foreach (int x in Ins(v)) Fill(x);
            return total;
        }

        /// <summary><c>RelativeCovDisconnectionCondition::Check</c> with <c>RelativeAvgCovHelper::AnyHighlyCoveredOnBothSides</c>.</summary>
        private bool RelativeDisconnectionCondition(int e, double diffMultiplier, long minNeighbourhood)
        {
            SpadesVertex v = St(e);
            double bound = Cov(e) * diffMultiplier;
            double maxIn = Ins(v).Select(Cov).DefaultIfEmpty(0.0).Max();
            double maxOut = Outs(v).Select(Cov).DefaultIfEmpty(0.0).Max();
            return XMath.Gr(maxIn, bound) && XMath.Gr(maxOut, bound)
                && HighCoverageNeighbourhoodLength(v, bound, minNeighbourhood) >= minNeighbourhood;
        }

        /// <summary><c>DisconnectionAlgorithm</c>: persistent iterator over both strands in id order, <c>EdgeDisconnector</c> with <c>trim_len</c> 1.</summary>
        private sealed class RelativeDisconnector : PersistentAlgo
        {
            private readonly Func<int, bool> _cond;

            public RelativeDisconnector(SpadesGraph g, Func<int, bool> cond) : base(g) { _cond = cond; }

            protected override bool CanonicalOnly => false;
            protected override bool Interesting(int e) => _cond(e);

            protected override bool Process(int e)
            {
                if (!_cond(e)) return false;
                G.Disconnect(e, 1, true);
                return true;
            }
        }

        private PersistentAlgo NewRelativeDisconnector(SpadesSimplificationOptions o)
        {
            Func<int, bool> condition = e => RelativeDisconnectionCondition(e, o.RelativeEdgeDisconnectorDiffMultiplier, o.RelativeEdgeDisconnectorEdgeSum);
            if (o.RelativeEdgeDisconnectorUnconditionalMultiplier > 0)
            {
                var plain = condition;
                condition = e => RelativeDisconnectionCondition(e, o.RelativeEdgeDisconnectorUnconditionalMultiplier, 0) || plain(e);
            }

            return new RelativeDisconnector(this, condition);
        }

        // ------------------------------------------------------------ complex tip clipper (complex_tip_clipper.hpp, dominated_set_finder.hpp)
        private static bool VertexExists(SpadesVertex v) => OutCount(v) + InCount(v) > 0;

        /// <summary><c>ComplexTipFinder::operator()</c>: the edges of the complex tip that starts at the source vertex <paramref name="v"/>, empty when there is none.</summary>
        private List<int> FindComplexTip(SpadesVertex v, double relativeCoverage, int maxEdgeLength, long maxPathLength)
        {
            var none = new List<int>();
            if (InCount(v) != 0) return none;
            double relThreshold = XMath.Ge(relativeCoverage, 0.0) ? relativeCoverage : double.MaxValue;

            // DominatedSetFinder::FillDominated
            var dominated = new Dictionary<SpadesVertex, (long start, long end)>() { [v] = (0, 0) };
            var queue = new Queue<SpadesVertex>();
            bool CanBeProcessed(SpadesVertex w) => Ins(w).All(e => dominated.ContainsKey(St(e)));
            void Update(SpadesVertex w)
            {
                foreach (int e in Outs(w))
                    if (CanBeProcessed(En(e))) queue.Enqueue(En(e));
            }

            Update(v);
            while (queue.Count > 0)
            {
                SpadesVertex w = queue.Dequeue();
                long min = long.MaxValue, max = 0;
                foreach (int e in Ins(w))
                {
                    var r = dominated[St(e)];
                    min = Math.Min(min, r.start + Length(e));
                    max = Math.Max(max, r.end + Length(e));
                }

                if (min > maxPathLength) return none;
                if (Outs(w).Any(e => En(e) == v)) continue;
                dominated.TryAdd(w, (min, max));
                Update(w);
            }

            // induced component, exits, extension by the outgoing edges of the exits
            var edges = new SortedSet<int>();
            foreach (SpadesVertex w in dominated.Keys)
                foreach (int e in Outs(w))
                    if (dominated.ContainsKey(En(e))) edges.Add(e);
            foreach (SpadesVertex w in dominated.Keys.OrderBy(x => x.Name, StringComparer.Ordinal))
            {
                if (!Outs(w).Any(e => !edges.Contains(e))) continue;          // not an exit
                foreach (int e in Outs(w))
                {
                    if (dominated[w].end + Length(e) > maxPathLength) return none;
                    edges.Add(e);
                }
            }

            // ComponentCheck on FromEdges(edges)
            if (edges.Count == 0) return none;
            var vertices = new HashSet<SpadesVertex>();
            foreach (int e in edges) { vertices.Add(St(e)); vertices.Add(En(e)); }
            if (vertices.Count == 2) return none;
            if (edges.Any(e => Length(e) > maxEdgeLength)) return none;
            double tipCoverage = edges.Min(Cov);
            double outward = 0.0;
            foreach (SpadesVertex w in vertices)
                foreach (int e in Ins(w).Concat(Outs(w)))
                    if (!edges.Contains(e)) outward = Math.Max(outward, Cov(e));
            double ratio = tipCoverage / outward;
            if (double.IsNaN(ratio) || XMath.Ge(ratio, relThreshold)) return none;
            return edges.ToList();
        }

        /// <summary><c>ComplexTipClipper</c> (vertex-based persistent algorithm without change tracking: every run gathers the vertices with a complex tip, in vertex order, and re-checks each one when its turn comes) + <c>ComponentRemover::DeleteComponent</c>.</summary>
        private sealed class ComplexTipClipperAlgo
        {
            private readonly SpadesGraph _g;
            private readonly double _relativeCoverage;
            private readonly int _maxEdgeLength;
            private readonly long _maxPathLength;

            public ComplexTipClipperAlgo(SpadesGraph g, double relativeCoverage, int maxEdgeLength, long maxPathLength)
            {
                _g = g; _relativeCoverage = relativeCoverage; _maxEdgeLength = maxEdgeLength; _maxPathLength = maxPathLength;
            }

            public int Run(bool primary, double progress)
            {
                var candidates = InIdOrder(_g._withOut.Concat(_g._withIn).Distinct().Where(VertexExists)
                    .Where(v => _g.FindComplexTip(v, _relativeCoverage, _maxEdgeLength, _maxPathLength).Count > 0));
                int triggered = 0;
                foreach (SpadesVertex v in candidates)
                {
                    if (!VertexExists(v)) continue;
                    var component = _g.FindComplexTip(v, _relativeCoverage, _maxEdgeLength, _maxPathLength);
                    if (component.Count == 0) continue;
                    _g.DeleteComponent(component);
                    triggered++;
                }

                return triggered;
            }
        }

        /// <summary><c>ComponentRemover::DeleteComponent</c> (alter_vertices true): see the overload in <c>SequenceAssembler.SpadesComplex.cs</c>.</summary>
        private void DeleteComponent(List<int> componentEdges) => DeleteComponent(componentEdges, true);

        // ------------------------------------------------------------ ConditionParser (graph_simplification.hpp)
        /// <summary>
        /// <c>ConditionParser</c> for the tip-clipper style conditions (<c>{ tc_lb 3.5, cb auto } { ... }</c>, optional leading <c>loop N</c>): conjunctions of
        /// <c>tc_lb, rlmk, rl, to_ec_lb, ec_lb, lb, cb, icb, rctc, mmm, disabled</c> combined by OR. <c>nbr</c> and <c>rcec_cb</c> are not ported.
        /// </summary>
        public (Func<int, bool> condition, int iterations, long maxLengthBound) ParseCondition(string text, int readLength, double ecBound)
        {
            var tokens = text.Split(new[] { ' ', ',', ';', '\t', '\n' }, StringSplitOptions.RemoveEmptyEntries);
            int pos = 0;
            string Next() => pos < tokens.Length ? tokens[pos++] : "";
            double Num(string t) => double.Parse(t, CultureInfo.InvariantCulture);
            int iterations = 1;
            string token = Next();
            if (token == "loop")
            {
                iterations = int.Parse(Next(), CultureInfo.InvariantCulture);
                token = Next();
            }

            if (token != "{") throw new ArgumentException($"Expected \"{{\" but the next token was \"{token}\".", nameof(text));
            Func<int, bool> any = _ => false;
            long maxLengthBound = 0;
            while (token == "{")
            {
                Func<int, bool> all = _ => true;
                long minLengthBound = long.MaxValue;
                token = Next();
                while (token != "}")
                {
                    Func<int, bool> c;
                    int lengthBound = -1;
                    switch (token)
                    {
                        case "tc_lb":
                        {
                            int b = SpadesMaxTipLength(readLength, _k, Num(Next()));
                            lengthBound = b;
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "rlmk":
                        {
                            if (readLength <= _k) throw new ArgumentException("Read length was shorter than K.", nameof(text));
                            int b = SpadesRound(Num(Next()) * (readLength - _k));
                            lengthBound = b;
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "rl":
                        {
                            int b = SpadesRound(Num(Next()) * readLength);
                            lengthBound = b;
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "to_ec_lb":
                        {
                            int b = 2 * SpadesMaxTipLength(readLength, _k, Num(Next())) - 1;
                            lengthBound = b;
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "ec_lb":
                        {
                            int b = _k + int.Parse(Next(), CultureInfo.InvariantCulture);
                            lengthBound = b;
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "lb":
                        {
                            int b = int.Parse(Next(), CultureInfo.InvariantCulture);
                            lengthBound = b;
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "cb":
                        case "icb":
                        {
                            string v = Next();
                            double b = v == "auto" ? ecBound : Num(v);
                            c = e => XMath.Le(Cov(e), b);
                            break;
                        }
                        case "rctc":
                        {
                            double rel = Num(Next());
                            c = e => RelativeCoverageTip(e, rel);
                            break;
                        }
                        case "mmm":
                        {
                            double maxDiff = Num(Next());
                            if (maxDiff < 0) throw new ArgumentException("mmm can not be negative.", nameof(text));
                            c = e => MismatchTip(e, maxDiff);
                            break;
                        }
                        case "disabled":
                            c = _ => false;
                            break;
                        default:
                            throw new ArgumentException($"Condition token \"{token}\" is not supported (SPAdes ConditionParser tokens ported: tc_lb, rlmk, rl, to_ec_lb, ec_lb, lb, cb, icb, rctc, mmm, disabled).", nameof(text));
                    }

                    if (lengthBound >= 0) minLengthBound = Math.Min(minLengthBound, lengthBound);
                    var prev = all;
                    all = e => prev(e) && c(e);
                    token = Next();
                }

                maxLengthBound = Math.Max(maxLengthBound, minLengthBound);
                var prevAny = any;
                var conj = all;
                any = e => prevAny(e) || conj(e);
                token = Next();
            }

            return (any, iterations, maxLengthBound);
        }

        /// <summary><c>TipClipperInstance(tc_config)</c> for a condition string (<c>final_tc</c>).</summary>
        private Func<bool, double, int>? NewStringTipClipper(string condition, int readLength, double ecBound)
        {
            if (string.IsNullOrWhiteSpace(condition)) return null;
            var (cond, iterations, _) = ParseCondition(condition, readLength, ecBound);
            if (iterations == 0) throw new ArgumentException("To disable the tip clipper pass an empty string.", nameof(condition));
            var algo = new PredicateClipper(this, e => TipCondition(e) && cond(e), true);
            _algos.Add(algo);
            if (iterations == 1) return algo.Run;
            return (primary, progress) =>
            {
                // LoopedAlgorithm(g, algo, 1, iterations, force primary for all)
                int total = 0;
                for (int i = 0; i < iterations; i++)
                {
                    int n = algo.Run(true, progress);
                    total += n;
                    if (n == 0) break;
                }

                return total;
            };
        }

        /// <summary><c>DeadEndInstance</c>: <c>DeadEndCondition &amp; condition</c> in length order (no alternative-path check).</summary>
        private PersistentAlgo? NewDeadEndClipper(string condition, int readLength, double ecBound)
        {
            if (string.IsNullOrWhiteSpace(condition)) return null;
            var (cond, _, _) = ParseCondition(condition, readLength, ecBound);
            bool DeadEnd(SpadesVertex v) => InCount(v) * OutCount(v) == 0;
            var algo = new PredicateClipper(this,
                e => (DeadEnd(En(e)) || DeadEnd(St(e))) && OutCount(En(e)) + InCount(St(e)) >= 1 && cond(e), true);
            _algos.Add(algo);
            return algo;
        }
    }
}
