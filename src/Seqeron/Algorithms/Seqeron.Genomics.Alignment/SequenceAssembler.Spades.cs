using System.Text;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region SPAdes k iteration + graph simplification

    /// <summary>
    /// Iterative multi-k de Bruijn graph assembly after SPAdes (Bankevich et al. 2012, J Comput Biol 19:455), as a port of the
    /// SPAdes graph-simplification stage (ablab/spades tag v3.15.5 <c>assembler/src</c>, text; the current <c>main</c> copies of the same
    /// files carry the same defaults): <c>common/stages/simplification.cpp</c> (<c>GraphSimplifier::InitialCleaning</c>, <c>SimplifyGraph</c>,
    /// <c>PostSimplification</c>), <c>simplification_pipeline/graph_simplification.hpp</c> (<c>ConditionParser</c>, <c>TipClipperInstance</c>,
    /// <c>ECRemoverInstance</c>, <c>BRInstance</c>, <c>IsolatedEdgeRemoverInstance</c>), <c>modules/simplification/{tip_clipper,bulge_remover}.hpp</c>,
    /// <c>assembly_graph/paths/path_processor.hpp</c>, <c>graph_support/{parallel_processing,graph_processing_algorithm,edge_removal}.hpp</c>,
    /// <c>configs/debruijn/simplification.info</c>, <c>common/stages/construction.cpp</c> and <c>spades_pipeline/stages/spades_iteration_stage.py</c>.
    /// <list type="number">
    /// <item><description><b>k iteration.</b> For every k the compressed de Bruijn graph of the (k+1)-mers of the reads and, from the second k on,
    /// of the previous iteration's <c>simplified_contigs</c> is built; the contigs are <i>trusted contigs</i>: their (k+1)-mers are vertices/edges
    /// of the graph but add <b>no coverage</b> (<c>construction.cpp</c>: "has to be separate stream for not counting it in coverage").
    /// Edge length is the number of (k+1)-mers, edge coverage = Σ (k+1)-mer counts / length, strands are conjugate edge pairs.</description></item>
    /// <item><description><b>Simplification cycle</b> (<c>SimplifyGraph</c>): <c>cycle_iter_count</c> = 10 iterations with iterative thresholds
    /// <c>(i+1)/10</c>, then a looped run (≤ 10 passes while anything triggers) of: tip clipper
    /// <c>{ tc_lb 3.5, cb 1000000, rctc 2.0 } { tc_lb 10, cb auto }</c> (tip length bound <c>max(round(min(k, RL/2)·coeff), RL)</c>, relative
    /// coverage <c>cov(tip) ≤ 2·(max competitor coverage + 1)</c>), bulge remover (<c>max_bulge_length_coefficient</c> 3, <c>max_additive_length_coefficient</c> 100,
    /// <c>max_coverage</c> 1000, <c>max_relative_coverage</c> 1.1, <c>max_delta</c> 3, <c>max_relative_delta</c> 0.1, <c>max_number_edges</c> 1000,
    /// <c>dijkstra_vertex_limit</c> 3000: alternative paths by the bounded-Dijkstra + reverse DFS <c>PathProcessor</c>, the most covered simple path wins,
    /// the bulge coverage is glued onto the path edges), erroneous-connection remover <c>{ to_ec_lb 5, icb auto }</c> (length ≤ 2·tip length(5) − 1,
    /// coverage ≤ detected bound · iteration progress, edge between two branching vertices). The algorithms keep SPAdes' persistent edge sets
    /// (primary gather, priority order, new edges inserted, <c>Proceed</c> break).</description></item>
    /// <item><description><b>Init cleaning</b> (<c>InitialCleaning</c>, only when the detected mean coverage ≥ <c>activation_cov</c> 10): self-conjugate edge remover
    /// <c>{ ec_lb 100, cb 1.0 }</c>, tip clipper <c>{ tc_lb 3.5, cb auto }</c>, ec remover <c>{ ec_lb 10, cb 2.0 }</c>, isolated edge remover; <b>post simplification</b>:
    /// isolated edge remover (<c>max_coverage</c> 2, <c>max_length_any_cov</c> max(RL, 150)).</description></item>
    /// </list>
    /// <para><b>Not modelled</b> (exact reference pieces): <c>GenomicInfoFiller</c>/<c>KMerCoverageModel</c> (the EM fit that detects the erroneous-connection
    /// coverage bound <c>cb auto</c> / mean coverage; here they are the parameters <paramref name="coverageBound"/> / <paramref name="meanCoverage"/>, default 0 = "model did not converge"),
    /// the parallel buffered bulge remover (<c>br.parallel true</c>; the sequential <c>BulgeRemover</c> is used — they differ only for interacting bulges), the
    /// bounded-Dijkstra vertex ordering ties, <c>GapClosing</c>, <c>MismatchCorrection</c> (needs read mapping; its k-mer-only part is not separable), paired-end
    /// <c>PairInfoCount</c>/<c>DistanceEstimation</c>/<c>RepeatResolution</c> (the result is the simplified graph's edges, SPAdes' <c>simplified_contigs</c>/<c>before_rr</c>),
    /// <c>SelfConjugateDisruptor</c>, relative-coverage component remover (<c>rcc</c>, off by default), topology/hidden-EC removers (off by default), the early tip clipper
    /// (only used when <c>gap_closer_enable</c> is false) and read filtering. Implementation-defined orders of the reference (<c>std::sort</c> ties, hash order) are fixed to (key, edge id).</para>
    /// </summary>
    /// <param name="reads">Reads (non-ACGT folded to A as in <c>AssembleDeBruijn</c>).</param>
    /// <param name="kSizes">Strictly increasing odd k sizes ≥ 3 (SPAdes <c>-k 21,33,55</c>; <c>main.cpp</c> <c>VERIFY(K % 2 != 0)</c>).</param>
    /// <param name="coverageBound">Detected erroneous-connection coverage bound (<c>cb auto</c>/<c>icb auto</c>); 0 = the model did not converge (default).</param>
    /// <param name="meanCoverage">Detected mean coverage; init cleaning runs only when ≥ 10 (<c>init_clean.activation_cov</c>).</param>
    /// <param name="careful"><c>--careful</c> config: bulge <c>max_relative_coverage</c> 0.5 and init cleaning only in the non-final iterations without mean-coverage gate (<c>careful_mode.info</c>; mismatch correction is not modelled).</param>
    /// <param name="minContigLength">Contigs shorter than this are dropped from the result (0 = keep all edges, SPAdes' simplified contigs).</param>
    /// <exception cref="ArgumentNullException"><paramref name="kSizes"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">No k, an even or &lt; 3 k, k sizes not strictly increasing, a negative bound or length.</exception>
    public static AssemblyResult AssembleDeBruijnSpades(
        IReadOnlyList<string> reads, IReadOnlyList<int> kSizes, double coverageBound = 0, double meanCoverage = 0,
        bool careful = false, int minContigLength = 0)
    {
        ArgumentNullException.ThrowIfNull(kSizes);
        if (kSizes.Count == 0)
            throw new ArgumentOutOfRangeException(nameof(kSizes), "At least one k size is required.");
        for (int i = 0; i < kSizes.Count; i++)
        {
            if (kSizes[i] < 3 || kSizes[i] % 2 == 0)
                throw new ArgumentOutOfRangeException(nameof(kSizes), kSizes[i], "SPAdes requires odd k >= 3.");
            if (i > 0 && kSizes[i] <= kSizes[i - 1])
                throw new ArgumentOutOfRangeException(nameof(kSizes), "k sizes must be strictly increasing.");
        }

        ArgumentOutOfRangeException.ThrowIfNegative(coverageBound);
        ArgumentOutOfRangeException.ThrowIfNegative(meanCoverage);
        ArgumentOutOfRangeException.ThrowIfNegative(minContigLength);
        if (reads == null || reads.Count == 0)
            return new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0);

        var folded = new List<string>(reads.Count);
        foreach (string? read in reads)
            folded.Add(read == null ? string.Empty : FoldToAcgt(read));

        var cfg = SpadesConfig.Create(careful);
        int readLength = folded.Max(r => r.Length);
        IReadOnlyList<string> contigs = Array.Empty<string>();
        for (int i = 0; i < kSizes.Count; i++)
        {
            var graph = SpadesGraph.Build(kSizes[i], CountCanonicalKPlusOneMers(folded, kSizes[i]), contigs);
            graph.Simplify(readLength, i == kSizes.Count - 1, coverageBound, meanCoverage, cfg);
            contigs = graph.CanonicalEdgeSequences();
        }

        var kept = contigs.Where(c => c.Length >= minContigLength)
            .Select(c => string.CompareOrdinal(c, ReverseComplement(c)) <= 0 ? c : ReverseComplement(c))
            .OrderBy(c => c, StringComparer.Ordinal).ToList();
        return CalculateStats(kept, reads.Count, CountReadsInContigs(folded, kept, kSizes[^1], true));
    }

    private static Dictionary<string, long> CountCanonicalKPlusOneMers(IReadOnlyList<string> reads, int k)
    {
        var counts = new Dictionary<string, long>(StringComparer.Ordinal);
        foreach (string read in reads)
        {
            for (int i = 0; i + k + 1 <= read.Length; i++)
            {
                string key = CanonicalKmer(read.AsSpan(i, k + 1));
                counts[key] = counts.GetValueOrDefault(key) + 1;
            }
        }

        return counts;
    }

    /// <summary><c>simplification.info</c> defaults (and the <c>careful_mode.info</c> overrides).</summary>
    private sealed record SpadesConfig(
        double BrLengthCoefficient, int BrAdditive, double BrMaxCoverage, double BrRelativeCoverage, int BrMaxDelta,
        double BrRelativeDelta, int BrMaxEdges, int BrDijkstraLimit, bool InitEarlyOnly, double InitActivation, bool InitIer)
    {
        public static SpadesConfig Create(bool careful) => careful
            ? new SpadesConfig(3.0, 100, 1000.0, 0.5, 3, 0.1, 1000, 3000, true, -1.0, false)
            : new SpadesConfig(3.0, 100, 1000.0, 1.1, 3, 0.1, 1000, 3000, false, 10.0, true);
    }

    private const double SpadesEps = 1e-10;
    private static int SpadesRound(double x) => (int)Math.Floor(x + 0.5 + SpadesEps);
    private static bool SpadesLe(double a, double b) => !(a - b > SpadesEps);
    private static bool SpadesGe(double a, double b) => !(b - a > SpadesEps);
    private static bool SpadesGr(double a, double b) => a - b > SpadesEps;

    /// <summary><c>LengthThresholdFinder::MaxTipLength</c>.</summary>
    private static int SpadesMaxTipLength(int readLength, int k, double coeff)
        => Math.Max(SpadesRound(Math.Min(k, readLength / 2) * coeff), readLength);

    private sealed class SpadesEdge
    {
        public int Id;
        public int Conj;
        public string Start = "";
        public string End = "";
        public string Seq = "";
        public long Raw;
    }

    /// <summary>Strand-symmetric compressed de Bruijn graph over k-mer vertices (SPAdes <c>Graph</c> with <c>CoverageIndex</c>).</summary>
    private sealed class SpadesGraph
    {
        private readonly int _k;
        private readonly Dictionary<int, SpadesEdge> _edges = new();
        private readonly Dictionary<string, SortedSet<int>> _out = new(StringComparer.Ordinal);
        private readonly Dictionary<string, SortedSet<int>> _in = new(StringComparer.Ordinal);
        private readonly List<PersistentAlgo> _algos = new();
        private int _nextId;

        private SpadesGraph(int k) { _k = k; }

        public int Length(int e) => _edges[e].Seq.Length - _k;
        public double Cov(int e) => (double)_edges[e].Raw / Length(e);
        public int Conj(int e) => _edges[e].Conj;
        public string St(int e) => _edges[e].Start;
        public string En(int e) => _edges[e].End;
        public IReadOnlyList<int> Outs(string v) => _out.TryGetValue(v, out var s) ? s.ToList() : new List<int>();
        public IReadOnlyList<int> Ins(string v) => _in.TryGetValue(v, out var s) ? s.ToList() : new List<int>();
        private int OutCount(string v) => _out.TryGetValue(v, out var s) ? s.Count : 0;
        private int InCount(string v) => _in.TryGetValue(v, out var s) ? s.Count : 0;
        private static bool Related(string a, string b) => a == b || a == ReverseComplement(b);
        public IEnumerable<int> EdgeIds => _edges.Keys.OrderBy(x => x);

        public List<string> CanonicalEdgeSequences()
            => _edges.Values.Where(e => e.Id <= e.Conj).OrderBy(e => e.Id).Select(e => e.Seq).ToList();

        // ------------------------------------------------------------ construction
        public static SpadesGraph Build(int k, Dictionary<string, long> counts, IReadOnlyList<string> trusted)
        {
            var cnt = new Dictionary<string, long>(counts, StringComparer.Ordinal);
            foreach (string c in trusted)
                for (int i = 0; i + k + 1 <= c.Length; i++)
                    cnt.TryAdd(CanonicalKmer(c.AsSpan(i, k + 1)), 0);

            var outs = new Dictionary<string, SortedSet<string>>(StringComparer.Ordinal);
            var ins = new Dictionary<string, SortedSet<string>>(StringComparer.Ordinal);
            foreach (string w0 in cnt.Keys)
            {
                foreach (string w in new[] { w0, ReverseComplement(w0) })
                {
                    string a = w[..k], b = w[1..];
                    if (!outs.TryGetValue(a, out var oa)) outs[a] = oa = new SortedSet<string>(StringComparer.Ordinal);
                    oa.Add(b);
                    if (!ins.TryGetValue(b, out var ib)) ins[b] = ib = new SortedSet<string>(StringComparer.Ordinal);
                    ib.Add(a);
                }
            }

            var verts = new SortedSet<string>(outs.Keys.Concat(ins.Keys), StringComparer.Ordinal);
            int Od(string v) => outs.TryGetValue(v, out var s) ? s.Count : 0;
            int Id(string v) => ins.TryGetValue(v, out var s) ? s.Count : 0;
            bool IsNode(string v) => Id(v) != 1 || Od(v) != 1;
            long C(string w) => cnt[CanonicalKmer(w)];

            var rawEdges = new Dictionary<string, (string vs, string ve, long raw)>(StringComparer.Ordinal);
            var visited = new HashSet<(string, string)>();
            foreach (string v in verts)
            {
                if (!IsNode(v)) continue;
                if (!outs.TryGetValue(v, out var nexts)) continue;
                foreach (string nxt in nexts)
                {
                    var seq = new StringBuilder(v).Append(nxt[^1]);
                    long raw = C(v + nxt[^1]);
                    visited.Add((v, nxt));
                    string cur = nxt;
                    while (!IsNode(cur))
                    {
                        string n2 = outs[cur].First();
                        visited.Add((cur, n2));
                        seq.Append(n2[^1]);
                        raw += C(cur + n2[^1]);
                        cur = n2;
                    }

                    rawEdges[seq.ToString()] = (v, cur, raw);
                }
            }

            foreach (string v in verts)
            {
                if (!outs.TryGetValue(v, out var nexts)) continue;
                foreach (string nxt in nexts)
                {
                    if (visited.Contains((v, nxt))) continue;
                    var ring = new List<string> { v };
                    var arcs = new List<(string, string)>();
                    string cur = v, nx = nxt;
                    while (true)
                    {
                        arcs.Add((cur, nx));
                        cur = nx;
                        if (cur == v) break;
                        ring.Add(cur);
                        nx = outs[cur].First();
                    }

                    var others = ring.Select(ReverseComplement).ToList();
                    if (others.Intersect(ring).Any())
                    {
                        foreach (var a in arcs) visited.Add(a);
                        continue;
                    }

                    string start = ring.Concat(others).Min(StringComparer.Ordinal)!;
                    string first = ring.Contains(start) ? start : ReverseComplement(start);
                    int idx = ring.IndexOf(first);
                    var rot = ring.Skip(idx).Concat(ring.Take(idx)).ToList();
                    var seq = new StringBuilder(rot[0]);
                    long raw = 0;
                    for (int i = 0; i < rot.Count; i++)
                    {
                        string nxk = rot[(i + 1) % rot.Count];
                        seq.Append(nxk[^1]);
                        raw += C(rot[i] + nxk[^1]);
                    }

                    string s = seq.ToString();
                    rawEdges[s] = (first, first, raw);
                    string rcFirst = ReverseComplement(first);
                    rawEdges[ReverseComplement(s)] = (rcFirst, rcFirst, raw);
                    for (int i = 0; i < rot.Count; i++)
                    {
                        visited.Add((rot[i], rot[(i + 1) % rot.Count]));
                        visited.Add((ReverseComplement(rot[(i + 1) % rot.Count]), ReverseComplement(rot[i])));
                    }

                    foreach (var a in arcs) visited.Add(a);
                }
            }

            var g = new SpadesGraph(k);
            var done = new HashSet<string>(StringComparer.Ordinal);
            foreach (string seq in rawEdges.Keys.OrderBy(x => x, StringComparer.Ordinal))
            {
                if (done.Contains(seq)) continue;
                string r = ReverseComplement(seq);
                done.Add(seq);
                done.Add(r);
                string a = string.CompareOrdinal(seq, r) <= 0 ? seq : r;
                var (vs, ve, raw) = rawEdges[a];
                g.AddPair(vs, ve, a, raw);
            }

            return g;
        }

        // ------------------------------------------------------------ graph edits
        private int AddPair(string vs, string ve, string seq, long raw)
        {
            int a = _nextId;
            string rcSeq = ReverseComplement(seq);
            if (seq == rcSeq)
            {
                _nextId++;
                _edges[a] = new SpadesEdge { Id = a, Conj = a, Start = vs, End = ve, Seq = seq, Raw = raw };
                Link(a);
            }
            else
            {
                int b = a + 1;
                _nextId += 2;
                _edges[a] = new SpadesEdge { Id = a, Conj = b, Start = vs, End = ve, Seq = seq, Raw = raw };
                _edges[b] = new SpadesEdge { Id = b, Conj = a, Start = ReverseComplement(ve), End = ReverseComplement(vs), Seq = rcSeq, Raw = raw };
                Link(a);
                Link(b);
            }

            return a;
        }

        private void Link(int e)
        {
            var d = _edges[e];
            if (!_out.TryGetValue(d.Start, out var o)) _out[d.Start] = o = new SortedSet<int>();
            o.Add(e);
            if (!_in.TryGetValue(d.End, out var i)) _in[d.End] = i = new SortedSet<int>();
            i.Add(e);
        }

        private void HiddenDelete(int e)
        {
            int c = Conj(e);
            foreach (var al in _algos) { al.Pending.Remove(e); al.Pending.Remove(c); }
            Unlink(e);
            if (c != e) Unlink(c);
        }

        private void Unlink(int e)
        {
            var d = _edges[e];
            _edges.Remove(e);
            _out[d.Start].Remove(e);
            _in[d.End].Remove(e);
        }

        private void FireAdd(int e)
        {
            foreach (var al in _algos)
                if (e <= Conj(e)) al.Pending.Add(e);
        }

        private bool CanCompress(string v)
        {
            if (OutCount(v) != 1 || InCount(v) != 1) return false;
            int o = _out[v].First(), i = _in[v].First();
            if (o == i) return false;
            string rv = ReverseComplement(v);
            return !(En(o) == rv && St(i) == rv);
        }

        public void Compress(string v)
        {
            if (!CanCompress(v)) return;
            int e1 = _in[v].First(), e2 = _out[v].First();
            if (Conj(e1) == e1 || Conj(e2) == e2 || Conj(e1) == e2) return;
            var d1 = _edges[e1];
            var d2 = _edges[e2];
            string seq = d1.Seq + d2.Seq[_k..];
            long raw = d1.Raw + d2.Raw;
            string vs = d1.Start, ve = d2.End;
            HiddenDelete(e1);
            HiddenDelete(e2);
            FireAdd(AddPair(vs, ve, seq, raw));
        }

        private void RemoveIsolatedOrCompress(string v)
        {
            if (OutCount(v) == 0 && InCount(v) == 0) return;
            Compress(v);
        }

        /// <summary><c>EdgeRemover::DeleteEdge</c>.</summary>
        public void DeleteEdge(int e)
        {
            string s = St(e), t = En(e);
            HiddenDelete(e);
            if (!Related(s, t)) RemoveIsolatedOrCompress(t);
            RemoveIsolatedOrCompress(s);
        }

        private bool HasAlt(int e) => OutCount(St(e)) > 1 && InCount(En(e)) > 1;
        private bool IsTipVertex(string v) => InCount(v) + OutCount(v) == 1;
        private bool IsIsolated(int e) => IsTipVertex(St(e)) && IsTipVertex(En(e));

        private bool TipCondition(int e)
        {
            string s = St(e), t = En(e);
            return (IsTipVertex(t) || IsTipVertex(s)) && OutCount(s) + InCount(t) > 2;
        }

        private bool RelativeCoverageTip(int e, double rel)
        {
            string s = St(e), t = En(e);
            double best = 0;
            foreach (int x in Outs(s).Concat(Ins(t)))
                if (x != e && St(x) != En(x)) best = Math.Max(best, Cov(x));
            return SpadesLe(Cov(e), rel * (best + 1));
        }

        // ------------------------------------------------------------ persistent algorithms
        private abstract class PersistentAlgo
        {
            protected readonly SpadesGraph G;
            public readonly HashSet<int> Pending = new();
            private bool _attached;

            protected PersistentAlgo(SpadesGraph g) { G = g; }

            protected abstract bool Interesting(int e);
            protected virtual void Prepare(double progress) { }
            protected virtual bool Proceed(int e) => true;
            protected abstract bool Process(int e);
            protected virtual double Key(int e) => e;

            public int Run(bool primary = false, double progress = 1.0)
            {
                if (!_attached)
                {
                    _attached = true;
                    G._algos.Add(this);
                    primary = true;
                }

                if (primary)
                {
                    Pending.Clear();
                    foreach (int e in G.EdgeIds)
                        if (e <= G.Conj(e) && Interesting(e)) Pending.Add(e);
                }

                Prepare(progress);
                int triggered = 0;
                (double, int)? last = null;
                while (true)
                {
                    (double, int)? best = null;
                    foreach (int e in Pending)
                    {
                        var kv = (Key(e), e);
                        if (last.HasValue && kv.CompareTo(last.Value) <= 0) continue;
                        if (!best.HasValue || kv.CompareTo(best.Value) < 0) best = kv;
                    }

                    if (!best.HasValue) break;
                    int cur = best.Value.Item2;
                    if (!Proceed(cur)) break;
                    Pending.Remove(cur);
                    last = best;
                    if (Process(cur)) triggered++;
                }

                return triggered;
            }

            public void Detach() { _attached = false; }
        }

        private sealed class TipClipper : PersistentAlgo
        {
            private readonly (int maxLen, double maxCov, double? rel)[] _conds;

            public TipClipper(SpadesGraph g, params (int, double, double?)[] conds) : base(g) { _conds = conds; }

            private bool Cond(int e)
            {
                if (!G.TipCondition(e)) return false;
                foreach (var (ml, mc, rel) in _conds)
                    if (G.Length(e) <= ml && SpadesLe(G.Cov(e), mc) && (rel is null || G.RelativeCoverageTip(e, rel.Value)))
                        return true;
                return false;
            }

            protected override bool Interesting(int e) => Cond(e);
            protected override double Key(int e) => G.Length(e);

            protected override bool Process(int e)
            {
                if (!Cond(e)) return false;
                G.DeleteEdge(e);
                return true;
            }
        }

        private sealed class EcRemover : PersistentAlgo
        {
            private readonly int _maxLen;
            private readonly double _bound;
            private readonly bool _iterative;
            private double _cur;

            public EcRemover(SpadesGraph g, int maxLen, double bound, bool iterative) : base(g)
            {
                _maxLen = maxLen; _bound = bound; _iterative = iterative; _cur = bound;
            }

            protected override void Prepare(double progress) => _cur = _iterative ? _bound * progress : _bound;
            private bool Cond(int e, double b) => G.HasAlt(e) && G.Length(e) <= _maxLen && SpadesLe(G.Cov(e), b);
            protected override bool Interesting(int e) => Cond(e, _bound);
            protected override double Key(int e) => G.Cov(e);
            protected override bool Proceed(int e) => SpadesLe(G.Cov(e), _cur);

            protected override bool Process(int e)
            {
                if (!Cond(e, _cur)) return false;
                G.DeleteEdge(e);
                return true;
            }
        }

        private sealed class OneShot : PersistentAlgo
        {
            private readonly Func<int, bool> _pred;
            public OneShot(SpadesGraph g, Func<int, bool> pred) : base(g) { _pred = pred; }
            protected override bool Interesting(int e) => _pred(e);

            protected override bool Process(int e)
            {
                if (!_pred(e)) return false;
                G.DeleteEdge(e);
                return true;
            }
        }

        private sealed class BulgeRemover : PersistentAlgo
        {
            private readonly SpadesConfig _c;
            private readonly int _maxLen;

            public BulgeRemover(SpadesGraph g, SpadesConfig c, int k) : base(g)
            {
                _c = c;
                _maxLen = Math.Max(SpadesRound(k * c.BrLengthCoefficient), k + c.BrAdditive);
            }

            protected override bool Interesting(int e) => G.HasAlt(e) && G.Length(e) <= _maxLen && SpadesLe(G.Cov(e), _c.BrMaxCoverage);
            protected override double Key(int e) => G.Cov(e);

            protected override bool Process(int e)
            {
                if (!G.HasAlt(e)) return false;
                var path = Analyze(e);
                if (path.Count == 0) return false;
                Glue(e, path);
                return true;
            }

            private Dictionary<string, int> BoundedDijkstra(string start, int bound)
            {
                var dist = new Dictionary<string, int>(StringComparer.Ordinal) { [start] = 0 };
                var settled = new HashSet<string>(StringComparer.Ordinal);
                var counted = new Dictionary<string, int>(StringComparer.Ordinal);
                var heap = new PriorityQueue<string, (int, string)>();
                heap.Enqueue(start, (0, start));
                while (heap.TryDequeue(out string? v, out var pr))
                {
                    if (settled.Contains(v)) continue;
                    if (settled.Count >= _c.BrDijkstraLimit) break;
                    settled.Add(v);
                    counted[v] = pr.Item1;
                    foreach (int e in G.Outs(v))
                    {
                        int nd = pr.Item1 + G.Length(e);
                        if (nd > bound) continue;
                        string w = G.En(e);
                        if (!dist.TryGetValue(w, out int old) || nd < old)
                        {
                            dist[w] = nd;
                            heap.Enqueue(w, (nd, w));
                        }
                    }
                }

                return counted;
            }

            private List<int> Analyze(int e)
            {
                if (G.Length(e) > _maxLen || SpadesGr(G.Cov(e), _c.BrMaxCoverage)) return new List<int>();
                var (pc, path) = FindBestPath(e);
                if (SpadesGr(pc, 0.0) && SpadesGe(pc * _c.BrRelativeCoverage, G.Cov(e))) return path;
                return new List<int>();
            }

            private bool SimplePath(int e, List<int> path)
            {
                if (e == G.Conj(e)) return false;
                foreach (int x in path)
                    if (x == e || e == G.Conj(x)) return false;
                for (int i = 0; i < path.Count; i++)
                {
                    if (path[i] == G.Conj(path[i])) return false;
                    for (int j = i + 1; j < path.Count; j++)
                        if (path[i] == path[j] || path[i] == G.Conj(path[j])) return false;
                }

                return true;
            }

            private (double, List<int>) FindBestPath(int e)
            {
                string start = G.St(e), end = G.En(e);
                int ln = G.Length(e);
                int delta = Math.Max(_c.BrMaxDelta, (int)Math.Floor(_c.BrRelativeDelta * ln + SpadesEps));
                int maxLen = ln + delta;
                int minLen = ln > delta ? ln - delta : 0;
                var dist = BoundedDijkstra(start, maxLen);
                double bestCov = -1.0;
                var bestPath = new List<int>();
                int calls = 0, curLen = 0, depth = 0;
                var usage = new Dictionary<string, int>(StringComparer.Ordinal) { [end] = 1 };
                var rev = new List<int>();
                const int MaxCalls = 3000, UsageThreshold = 500, MaxUsage = 5;

                bool Go(string v)
                {
                    if (++calls >= MaxCalls) return true;
                    if (v == start && curLen >= minLen)
                    {
                        var path = Enumerable.Reverse(rev).ToList();
                        long tot = path.Sum(G.Length);
                        double pc = (double)path.Sum(x => G._edges[x].Raw) / tot;
                        if (!path.Contains(e) && pc > bestCov && SimplePath(e, path))
                        {
                            bestCov = pc;
                            bestPath = path;
                        }
                    }

                    var inc = G.Ins(v).Where(x => dist.ContainsKey(G.St(x))).ToList();
                    inc.Sort((a, b) =>
                    {
                        int c = dist[G.St(a)].CompareTo(dist[G.St(b)]);
                        if (c != 0) return c;
                        c = G.Cov(b).CompareTo(G.Cov(a));
                        return c != 0 ? c : a.CompareTo(b);
                    });
                    foreach (int x in inc)
                    {
                        string sv = G.St(x);
                        if (dist[sv] + G.Length(x) + curLen > maxLen) continue;
                        if (depth >= _c.BrMaxEdges) continue;
                        if (calls >= UsageThreshold && usage.GetValueOrDefault(sv) >= MaxUsage) continue;
                        curLen += G.Length(x);
                        depth++;
                        rev.Add(x);
                        usage[sv] = usage.GetValueOrDefault(sv) + 1;
                        bool limit = Go(sv);
                        usage[sv]--;
                        rev.RemoveAt(rev.Count - 1);
                        depth--;
                        curLen -= G.Length(x);
                        if (limit) return true;
                    }

                    return false;
                }

                if (dist.TryGetValue(end, out int de) && de <= maxLen) Go(end);
                return (bestCov, bestPath);
            }

            /// <summary><c>BulgeGluer::InnerProcessBulge</c>: split the bulge by the aligned prefix lengths and glue the parts onto the path edges.</summary>
            private void Glue(int e, List<int> path)
            {
                string start = G.St(e), end = G.En(e);
                long up = path.Sum(G.Length);
                int low = G.Length(e);
                int Pos(long p) => low == 1 ? 1 : (int)((2 * p * low + up) / (2 * up));
                long prefix = 0;
                int prev = 0;
                long remRaw = G._edges[e].Raw;
                int remLen = low;
                var glues = new List<(int edge, long raw)>();
                foreach (int x in path)
                {
                    prefix += G.Length(x);
                    int p = Pos(prefix);
                    if (p > prev)
                    {
                        int part = p - prev;
                        if (part != remLen)
                        {
                            double avg = (double)remRaw / remLen;
                            long r1 = Math.Max(1, SpadesRound(avg * part));
                            long r2 = Math.Max(1, SpadesRound(avg * (remLen - part)));
                            glues.Add((x, r1));
                            remRaw = r2;
                            remLen -= part;
                        }
                        else
                        {
                            glues.Add((x, remRaw));
                            remRaw = 0;
                            remLen = 0;
                        }
                    }

                    prev = p;
                }

                G.HiddenDelete(e);
                foreach (var (x, r) in glues)
                {
                    var d = G._edges[x];
                    string vs = d.Start, ve = d.End, seq = d.Seq;
                    long raw = d.Raw;
                    G.HiddenDelete(x);
                    G.FireAdd(G.AddPair(vs, ve, seq, raw + r));
                }

                if (!Related(start, end)) G.Compress(start);
                G.Compress(end);
            }
        }

        // ------------------------------------------------------------ pipeline
        public void Simplify(int readLength, bool mainIteration, double ecBound, double meanCoverage, SpadesConfig cfg)
        {
            int k = _k, rl = readLength;
            bool initial = !(cfg.InitEarlyOnly && mainIteration) && (cfg.InitActivation < 0 || meanCoverage >= cfg.InitActivation);
            new OneShot(this, e => Conj(e) == e && Length(e) <= k + 100 && SpadesLe(Cov(e), 1.0)).Run(true);
            if (initial)
            {
                new TipClipper(this, (SpadesMaxTipLength(rl, k, 3.5), ecBound, null)).Run(true);
                new EcRemover(this, k + 10, 2.0, false).Run(true);
                if (cfg.InitIer)
                {
                    int ml = Math.Max(rl, 0);
                    new OneShot(this, e => IsIsolated(e) && (Length(e) <= ml || (Length(e) <= 0 && SpadesLe(Cov(e), 0)))).Run(true);
                }
            }

            var tc = new TipClipper(this, (SpadesMaxTipLength(rl, k, 3.5), 1000000.0, 2.0), (SpadesMaxTipLength(rl, k, 10.0), ecBound, null));
            var br = new BulgeRemover(this, cfg, k);
            var ec = new EcRemover(this, 2 * SpadesMaxTipLength(rl, k, 5.0) - 1, ecBound, true);
            int Composite(bool primary, double progress) => tc.Run(primary, progress) + br.Run(primary, progress) + ec.Run(primary, progress);

            for (int i = 0; i < 10; i++)
                Composite(i == 0, (i + 1) / 10.0);
            bool changed = true;
            for (int i = 0; i < 10 && (changed || i < 1); i++)
                changed = Composite(i == 0, 1.0) > 0;

            foreach (string v in _out.Keys.Concat(_in.Keys).Distinct().OrderBy(x => x, StringComparer.Ordinal).ToList())
                Compress(v);

            int maxIsolated = Math.Max(rl, 150);
            new OneShot(this, e => IsIsolated(e) && (Length(e) <= maxIsolated || (Length(e) <= 0 && SpadesLe(Cov(e), 2.0)))).Run();
            foreach (var al in _algos) al.Detach();
            _algos.Clear();
        }
    }

    #endregion
}
