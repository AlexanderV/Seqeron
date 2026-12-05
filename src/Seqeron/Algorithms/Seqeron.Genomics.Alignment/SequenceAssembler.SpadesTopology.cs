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
}

public static partial class SequenceAssembler
{
    private sealed partial class SpadesGraph
    {
        // ------------------------------------------------------------ directions / path finders (directions.hpp, path_finders.hpp)
        private IReadOnlyList<int> DirOut(string v, bool forward) => forward ? Outs(v) : Ins(v);
        private IReadOnlyList<int> DirIn(string v, bool forward) => forward ? Ins(v) : Outs(v);
        private string DirStart(int e, bool forward) => forward ? St(e) : En(e);
        private string DirEnd(int e, bool forward) => forward ? En(e) : St(e);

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

        /// <summary>Length of the <c>PlausiblePathFinder</c> path: the longest path through unique-incoming junctions until the length bound is reached.</summary>
        private long PlausiblePathLength(int e, bool forward, int bound)
        {
            long Find(int edge, long length)
            {
                length += Length(edge);
                long best = length;
                string cross = DirEnd(edge, forward);
                if (length < bound && DirIn(cross, forward).Count == 1)
                    foreach (int next in DirOut(cross, forward))
                        best = Math.Max(best, Find(next, length));
                return best;
            }

            return Find(e, 0);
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
            bool CheckUnique(string v) => InCount(v) == 1 && Length(_in[v].First()) >= uniquenessLength;
            bool Alternatives(IEnumerable<int> edges)
            {
                foreach (int x in edges)
                    if (x != e && Length(x) < 400 && SpadesGr(15.0, Cov(x) / Cov(e))) return false;
                return true;
            }

            string s = St(e), t = En(e);
            return CheckUnique(s) || CheckUnique(ReverseComplement(t))
                || (Alternatives(Outs(s).Concat(Ins(s))) && Alternatives(Outs(t).Concat(Ins(t))));
        }

        /// <summary><c>TopologicalThornCondition::Check</c> (<c>max_edge_cnt</c> unbounded): a path of at most <paramref name="span"/> from the start of the edge to the conjugate of its end.</summary>
        private bool ThornCondition(int e, int span)
        {
            string s = St(e), t = En(e);
            if (s == t || OutCount(s) != 2 || InCount(s) != 1 || OutCount(t) != 1 || InCount(t) != 2) return false;
            string target = ReverseComplement(t);
            if (target == s) return true;
            // PathProcessor: bounded Dijkstra from the start (3000 settled vertices); the reverse DFS then finds a path iff the target was reached within the bound
            var best = new Dictionary<string, int>(StringComparer.Ordinal);
            var settled = new Dictionary<string, int>(StringComparer.Ordinal);
            var heap = new PriorityQueue<string, (int, string)>();
            heap.Enqueue(s, (0, s));
            while (heap.TryDequeue(out string? v, out var pr))
            {
                if (settled.ContainsKey(v)) continue;
                if (settled.Count >= 3000) break;
                settled[v] = pr.Item1;
                foreach (int x in Outs(v))
                {
                    int nd = pr.Item1 + Length(x);
                    if (nd > span) continue;
                    string w = En(x);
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
        /// <summary><c>EdgeRemovingAlgorithm::Run(comparator, proceed)</c>: every edge in key order (the condition is evaluated lazily when the edge is reached), removal by <c>EdgeRemover::DeleteEdge</c>.</summary>
        private sealed class EdgeRemoving : PersistentAlgo
        {
            private readonly Func<int, bool> _cond;
            private readonly Func<int, double> _key;
            private readonly Func<int, bool> _proceed;

            public EdgeRemoving(SpadesGraph g, Func<int, bool> cond, Func<int, double> key, Func<int, bool> proceed) : base(g)
            {
                _cond = cond; _key = key; _proceed = proceed;
            }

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
                e => SpadesLe(Cov(e), o.TrecUnreliableCoverage)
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
            return changed;
        }

        /// <summary><c>TopologyTipClipperInstance</c>: tip clipper over <c>LengthUpperBound(MaxTipLength(RL, k, ttc.length_coeff)) &amp; DefaultUniquenessPlausabilityCondition</c> without change tracking.</summary>
        private PersistentAlgo NewTopologyTipClipper(SpadesTopologyOptions o, int readLength)
        {
            int bound = SpadesMaxTipLength(readLength, _k, o.TtcLengthCoefficient);
            return new PredicateClipper(this,
                e => TipCondition(e) && Length(e) <= bound
                    && UniquenessPlausibility(e, (x, _) => UniquePathLengthLowerBound(x, o.TtcUniquenessLength),
                        x => PlausiblePathLengthLowerBound(x, 2 * o.TtcPlausibilityLength, o.TtcPlausibilityLength)),
                false);
        }

        // ------------------------------------------------------------ red (relative_coverage_remover.hpp)
        /// <summary><c>HighCoverageComponentFinder::CumulativeEdgeLength</c> (<c>CoverageBoundedDFS::Fill</c>, edge limit 500): total length of the edges of coverage &gt;= bound reachable from <paramref name="v"/> through incident edges.</summary>
        private long HighCoverageNeighbourhoodLength(string v, double bound, long lengthLimit)
        {
            long total = 0;
            var processed = new HashSet<int>();

            void Fill(int edge)
            {
                if (total >= lengthLimit || processed.Count > 500) return;
                if (SpadesGr(bound, Cov(edge))) return;
                if (processed.Contains(edge) || processed.Contains(Conj(edge))) return;
                total += Length(edge);
                processed.Add(edge);
                processed.Add(Conj(edge));
                string end = En(edge);
                foreach (int x in Ins(end).Concat(Outs(end))) Fill(x);
                string start = St(edge);
                foreach (int x in Ins(start).Concat(Outs(start))) Fill(x);
            }

            foreach (int x in Outs(v)) Fill(x);
            foreach (int x in Ins(v)) Fill(x);
            return total;
        }

        /// <summary><c>RelativeCovDisconnectionCondition::Check</c> with <c>RelativeAvgCovHelper::AnyHighlyCoveredOnBothSides</c>.</summary>
        private bool RelativeDisconnectionCondition(int e, double diffMultiplier, long minNeighbourhood)
        {
            string v = St(e);
            double bound = Cov(e) * diffMultiplier;
            double maxIn = Ins(v).Select(Cov).DefaultIfEmpty(0.0).Max();
            double maxOut = Outs(v).Select(Cov).DefaultIfEmpty(0.0).Max();
            return SpadesGr(maxIn, bound) && SpadesGr(maxOut, bound)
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

        // ------------------------------------------------------------ ConditionParser (graph_simplification.hpp)
        /// <summary>
        /// <c>ConditionParser</c> for the tip-clipper style conditions (<c>{ tc_lb 3.5, cb auto } { ... }</c>, optional leading <c>loop N</c>): conjunctions of
        /// <c>tc_lb, rlmk, rl, to_ec_lb, ec_lb, lb, cb, icb, rctc, disabled</c> combined by OR. <c>nbr</c>, <c>rcec_cb</c> and <c>mmm</c> are not ported.
        /// </summary>
        public (Func<int, bool> condition, int iterations) ParseCondition(string text, int readLength, double ecBound)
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
            while (token == "{")
            {
                Func<int, bool> all = _ => true;
                token = Next();
                while (token != "}")
                {
                    Func<int, bool> c;
                    switch (token)
                    {
                        case "tc_lb":
                        {
                            int b = SpadesMaxTipLength(readLength, _k, Num(Next()));
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "rlmk":
                        {
                            if (readLength <= _k) throw new ArgumentException("Read length was shorter than K.", nameof(text));
                            int b = SpadesRound(Num(Next()) * (readLength - _k));
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "rl":
                        {
                            int b = SpadesRound(Num(Next()) * readLength);
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "to_ec_lb":
                        {
                            int b = 2 * SpadesMaxTipLength(readLength, _k, Num(Next())) - 1;
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "ec_lb":
                        {
                            int b = _k + int.Parse(Next(), CultureInfo.InvariantCulture);
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "lb":
                        {
                            int b = int.Parse(Next(), CultureInfo.InvariantCulture);
                            c = e => Length(e) <= b;
                            break;
                        }
                        case "cb":
                        case "icb":
                        {
                            string v = Next();
                            double b = v == "auto" ? ecBound : Num(v);
                            c = e => SpadesLe(Cov(e), b);
                            break;
                        }
                        case "rctc":
                        {
                            double rel = Num(Next());
                            c = e => RelativeCoverageTip(e, rel);
                            break;
                        }
                        case "disabled":
                            c = _ => false;
                            break;
                        default:
                            throw new ArgumentException($"Condition token \"{token}\" is not supported (SPAdes ConditionParser tokens ported: tc_lb, rlmk, rl, to_ec_lb, ec_lb, lb, cb, icb, rctc, disabled).", nameof(text));
                    }

                    var prev = all;
                    all = e => prev(e) && c(e);
                    token = Next();
                }

                var prevAny = any;
                var conj = all;
                any = e => prevAny(e) || conj(e);
                token = Next();
            }

            return (any, iterations);
        }

        /// <summary><c>TipClipperInstance(tc_config)</c> for a condition string (<c>final_tc</c>).</summary>
        private Func<bool, double, int>? NewStringTipClipper(string condition, int readLength, double ecBound)
        {
            if (string.IsNullOrWhiteSpace(condition)) return null;
            var (cond, iterations) = ParseCondition(condition, readLength, ecBound);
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
            var (cond, _) = ParseCondition(condition, readLength, ecBound);
            bool DeadEnd(string v) => InCount(v) * OutCount(v) == 0;
            var algo = new PredicateClipper(this,
                e => (DeadEnd(En(e)) || DeadEnd(St(e))) && OutCount(En(e)) + InCount(St(e)) >= 1 && cond(e), true);
            _algos.Add(algo);
            return algo;
        }
    }
}
