namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region Read-pair repeat resolution (Velvet Pebble)

    /// <summary>
    /// Resolves repeats of the de Bruijn graph with paired reads after Velvet's <b>Pebble</b> (Zerbino 2009; Velvet 1.2.10
    /// <c>shortReadPairs.c</c> <c>exploitShortReadPairs</c>, <c>scaffold.c</c> <c>buildScaffold</c>, <c>readCoherentGraph.c</c>
    /// <c>isUniqueSolexa</c>, opened as text). Opt-in: <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?)"/> is unchanged.
    /// <list type="number">
    /// <item><description><b>Nodes</b>: the unitigs of the double-stranded k-mer graph (each with its twin = reverse complement); node length is the number of k-mers.</description></item>
    /// <item><description><b>Unique nodes</b> (<c>isUniqueSolexa</c>): length &gt; 50 and <c>ln2/2 + L/(2E)·(E² − d²/2) &gt; 5</c> with <c>d</c> = total k-mer coverage / L and <c>E</c> = <paramref name="expectedCoverage"/> (Velvet <c>-exp_cov</c>, k-mer coverage).</description></item>
    /// <item><description><b>Read to node mapping</b> (<c>readToNode</c>): every read is placed on every node it lies on (read start: position, offset 0; read entering a node: position −1, offset = read index where the node starts).</description></item>
    /// <item><description><b>Connections</b> (<c>projectFromReadPair</c>, <c>createConnection</c>, <c>readjustConnection</c>): each unique node is connected to the nodes carrying the mates of its reads with distance = insert + position terms and variance-weighted merging; unreliable connections are dropped (<c>testConnection</c>: ≥ <paramref name="minPairCount"/> pairs and ≥ <paramref name="pairedExpFraction"/> of the expected count).</description></item>
    /// <item><description><b>Pebble</b> (<c>expandLongNode</c>): from every unique node and its twin, mark the nodes within insert distance (<c>markInterestingNodes</c>), pick the closest marked unique node (<c>findOppositeNode</c>), follow the priority path of marked nodes (<c>pathIsClear</c>) and absorb the path (<c>pushNeighbours</c>) — repeat nodes are copied into the extended node, the final unique node is merged and destroyed; iterate to convergence; then 1-1 chains are concatenated (<c>concatenateGraph</c>).</description></item>
    /// </list>
    /// Mates are FR pairs (read 1 forward, read 2 on the opposite strand, as sequenced); <paramref name="insertLength"/> is the fragment length (Velvet <c>-ins_length</c>).
    /// <para><b>Not modelled</b>: <c>correctGraphLocally</c> (local tip/bubble correction), single-read connections across nodes (<c>projectFromSingleRead</c>, direct counts), gap "jumps" of <c>-scaffolding</c>, mate-pair (shadow) libraries and long reads (Rock Band is <see cref="ResolveRepeatsWithLongReads"/>) and the incremental recentering of the local scaffold (the scaffold is rebuilt from the read mappings after each merge); connection / arc iteration order is ascending signed node id (Velvet's depends on its splay tree).</para>
    /// </summary>
    /// <param name="reads">Reads (non-ACGT folded to A).</param>
    /// <param name="pairs">Index pairs into <paramref name="reads"/> (mate 1, mate 2).</param>
    /// <param name="k">k-mer size (≥ 2; odd recommended so no k-mer is its own reverse complement).</param>
    /// <param name="insertLength">Fragment length &gt; 0.</param>
    /// <param name="insertStdDev">Fragment length standard deviation &gt; 0.</param>
    /// <param name="expectedCoverage">Velvet <c>-exp_cov</c> (k-mer coverage of unique regions, &gt; 0).</param>
    /// <param name="minPairCount">Velvet <c>-min_pair_count</c> (default 5).</param>
    /// <param name="pairedExpFraction">Velvet <c>-paired_exp_fraction</c> (default 0.1).</param>
    /// <param name="minContigLength">Contigs shorter than this are dropped (default 0 = all nodes).</param>
    /// <returns>Contigs (strand-canonical, longest first).</returns>
    public static IReadOnlyList<string> ResolveRepeatsWithReadPairs(
        IReadOnlyList<string> reads, IReadOnlyList<(int Read1, int Read2)> pairs, int k, double insertLength,
        double insertStdDev, double expectedCoverage, int minPairCount = 5, double pairedExpFraction = 0.1,
        int minContigLength = 0)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(pairs);
        ValidateDeBruijnK(k);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(insertLength);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(insertStdDev);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(expectedCoverage);
        ArgumentOutOfRangeException.ThrowIfNegative(minPairCount);
        ArgumentOutOfRangeException.ThrowIfNegative(pairedExpFraction);
        ArgumentOutOfRangeException.ThrowIfNegative(minContigLength);
        foreach (var (a, b) in pairs)
            if (a < 0 || b < 0 || a >= reads.Count || b >= reads.Count || a == b)
                throw new ArgumentOutOfRangeException(nameof(pairs), "Pair indices must address two different reads.");

        var folded = reads.Select(r => r == null ? string.Empty : FoldToAcgt(r)).ToList();
        var state = new PebbleGraph(folded, pairs, k, insertLength, insertStdDev, expectedCoverage, minPairCount, pairedExpFraction);
        return state.Run(minContigLength);
    }

    /// <summary>Velvet Pebble working graph (see <see cref="ResolveRepeatsWithReadPairs"/>).</summary>
    private sealed class PebbleGraph
    {
        private const int Backtrack = 100; // BACKTRACK_CUTOFF
        private sealed class Conn { public float D; public float V; public int Direct; public int Paired; public Conn Copy() => (Conn)MemberwiseClone(); }

        private readonly List<string> _reads;
        private readonly int _k, _ins, _minPair;
        private readonly double _insVar, _sd, _frac;
        private readonly Dictionary<int, string> _nodes = new();
        private readonly Dictionary<int, long> _cov = new();
        private readonly Dictionary<int, bool> _uniq = new();
        private readonly Dictionary<int, int> _mate = new();

        public PebbleGraph(List<string> reads, IReadOnlyList<(int Read1, int Read2)> pairs, int k, double ins, double sd,
            double expCov, int minPair, double frac)
        {
            _reads = reads; _k = k; _ins = (int)ins; _sd = sd; _insVar = sd * sd;
            _minPair = minPair; _frac = frac;
            foreach (var (a, b) in pairs) { _mate[a] = b; _mate[b] = a; }

            var built = BuildUnitigNodes(reads, k, expCov);
            for (int i = 0; i < built.Count; i++)
            {
                int id = i + 1;
                _nodes[id] = built[i].Seq;
                _cov[id] = built[i].Cov;
                _uniq[id] = built[i].Unique;
            }
        }

        private string Seq(int i) => i > 0 ? _nodes[i] : ReverseComplement(_nodes[-i]);
        private int Len(int i) => Seq(i).Length - _k + 1;
        private bool U(int i) => _uniq.GetValueOrDefault(Math.Abs(i));
        private List<int> Ids() => _nodes.Keys.SelectMany(i => new[] { i, -i }).OrderBy(i => i).ToList();
        private List<int> Succs(int i)
        {
            string tail = Seq(i)[^(_k - 1)..];
            return Ids().Where(j => Seq(j).StartsWith(tail, StringComparison.Ordinal)).ToList();
        }

        private List<(int Read, int Pos, int Off)> Occurrences(int i)
        {
            string s = Seq(i);
            var o = new List<(int, int, int)>();
            for (int ri = 0; ri < _reads.Count; ri++)
            {
                string r = _reads[ri];
                if (r.Length < _k) continue;
                for (int p = 0; p + _k <= s.Length; p++)
                {
                    int m = Math.Min(r.Length, s.Length - p);
                    if (string.CompareOrdinal(s, p, r, 0, _k) == 0 && string.CompareOrdinal(s, p, r, 0, m) == 0) o.Add((ri, p, 0));
                }
                for (int j = 1; j + _k <= r.Length; j++)
                {
                    int m = Math.Min(r.Length - j, s.Length);
                    if (string.CompareOrdinal(s, 0, r, j, _k) == 0 && string.CompareOrdinal(s, 0, r, j, m) == 0) o.Add((ri, -1, j));
                }
            }
            return o;
        }

        private static float F32(double x) => (float)x;

        private Dictionary<(int, int), Conn> BuildScaffold()
        {
            var ids = Ids();
            var occ = ids.ToDictionary(i => i, Occurrences);
            var sc = new Dictionary<(int, int), Conn>();
            void Create(int a, int b, int direct, int paired, long dist, double var)
            {
                if (U(b) && b < a) return;
                if (!sc.TryGetValue((a, b), out var c))
                {
                    c = new Conn { D = F32(dist), V = F32(var), Direct = direct, Paired = paired };
                    sc[(a, b)] = c;
                    if (U(b)) sc[(b, a)] = c.Copy();
                }
                else
                {
                    c.Direct += direct; c.Paired += paired;
                    double nd = (var * c.D + dist * (double)c.V) / (var + c.V);
                    double nv = var * c.V / (var + c.V);
                    c.D = F32(nd); c.V = F32(nv);
                    if (U(b)) sc[(b, a)] = c.Copy();
                }
            }

            foreach (int a in ids)
            {
                if (!U(a)) continue;
                foreach (var (ridx, pos, off) in occ[a])
                {
                    if (!_mate.TryGetValue(ridx, out int mate)) continue;
                    foreach (int t in ids)
                        foreach (var (r2, tp, to) in occ[t])
                        {
                            if (r2 != mate || t == a || t == -a || (U(t) && t < a)) continue;
                            long distance = _ins; long variance = (long)_insVar;
                            if (pos < 0) variance += (long)Len(a) * Len(a) / 16; else distance += pos - off - Len(a) / 2;
                            if (tp < 0) variance += (long)Len(t) * Len(t) / 16; else distance += tp - to - Len(t) / 2;
                            if (distance - Len(a) / 2 - Len(t) / 2 < -6 * Math.Sqrt(_insVar)) continue;
                            if (distance < Len(a) / 2 + Len(t) / 2) distance = Len(a) / 2 + Len(t) / 2;
                            Create(a, t, 0, 1, distance, variance);
                        }
                }
            }

            var counts = new Dictionary<int, int>();
            foreach (int a in ids) if (U(a)) counts[a] = occ[a].Count(o => _mate.ContainsKey(o.Read));
            static double Norm(double x) => 0.4 * Math.Exp(-x * x / 2);
            static double NormInt(double x, double y) => (Seqeron.Genomics.Infrastructure.StatisticsHelper.ErfAccurate(0.7 * y) - Seqeron.Genomics.Infrastructure.StatisticsHelper.ErfAccurate(0.7 * x)) / 2;
            int Expected(int a, int b, Conn c)
            {
                int mu = _ins; double sigma = _sd;
                if (mu <= 0) return 0;
                long ll, sl, lc;
                if (Len(a) < Len(b)) { ll = Len(b); sl = Len(a); lc = counts[b]; } else { ll = Len(a); sl = Len(b); lc = counts[a]; }
                long D = (long)(c.D - (ll + sl) / 2);
                double M = (D - mu) / sigma, N = (D + sl - mu) / sigma, O = (D + ll - mu) / sigma, P = (D + sl + ll - mu) / sigma;
                double left = ((Norm(M) - Norm(N)) - M * NormInt(M, N)) * sigma;
                double middle = sl * NormInt(N, O);
                double right = ((Norm(O) - Norm(P)) - P * NormInt(O, P)) * (-sigma);
                double r = lc * (left + middle + right) / ll;
                return r > 0 ? (int)r : 0;
            }

            foreach (int a in ids)
                foreach (int b in sc.Keys.Where(x => x.Item1 == a).Select(x => x.Item2).OrderBy(x => x).ToList())
                {
                    if (!sc.TryGetValue((a, b), out var c) || !U(b)) continue;
                    if (!(c.Paired + c.Direct >= _minPair && c.Paired >= Expected(a, b, c) * _frac))
                    {
                        sc.Remove((a, b)); sc.Remove((b, a));
                    }
                }
            return sc;
        }

        private bool Expand(int node)
        {
            bool modified = false;
            while (true)
            {
                var sc = BuildScaffold();
                var status = new Dictionary<int, int>();
                var local = new Dictionary<int, (int D, float V)>();
                var marked = new List<int>();
                int St(int n) => status.GetValueOrDefault(n);
                IEnumerable<(int Dest, Conn C)> Conns(int a) => sc.Keys.Where(x => x.Item1 == a).Select(x => x.Item2).OrderBy(x => x).Select(b => (b, sc[(a, b)]));
                void Reset(int n, int d, double v, int st) { status[n] = st; local[n] = (d, F32(v)); marked.Add(n); }
                void Readjust(int n, int d, int mind, double v)
                {
                    var lc = local[n];
                    int nd = (int)((v * lc.D + d * (double)lc.V) / (v + lc.V));
                    float nv = F32(v * lc.V / (v + lc.V));
                    local[n] = (nd, nv);
                    status[n] = nd > mind ? 1 : -1;
                }
                void Integrate(int owner, int dest, Conn c, int mind, bool direction)
                {
                    if (!U(dest)) return;
                    int bd = (int)c.D; double bv = c.V;
                    foreach (var (d2, c2) in Conns(dest).ToList())
                    {
                        if (d2 == owner) continue;
                        int des = direction ? d2 : -d2;
                        int dist = direction ? (int)(bd - c2.D) : (int)(c2.D - bd);
                        double var = c2.V + bv;
                        if (dist < mind) continue;
                        if (St(des) != 0) Readjust(des, dist, mind, var); else Reset(des, dist, var, 1);
                    }
                }

                int min = Len(node) / 2 - Backtrack;
                status[node] = 1; local[node] = (0, 1.0f); marked.Add(node);
                foreach (var (dest, c) in Conns(node).ToList())
                {
                    int des = -dest;
                    if (St(des) != 0) Readjust(des, (int)c.D, min, c.V); else Reset(des, (int)c.D, c.V, 1);
                    Integrate(node, dest, c, min, true);
                }
                foreach (var (dest, c) in Conns(-node).ToList())
                {
                    if (St(dest) != 0) Readjust(dest, -(int)c.D, min, c.V); else Reset(dest, -(int)c.D, c.V, -1);
                    Integrate(-node, dest, c, min, false);
                }

                int opp = 0; bool hasOpp = false; int dist0 = 0;
                for (int mi = marked.Count - 1; mi >= 0; mi--)
                {
                    int n2 = marked[mi];
                    if (n2 == node || !U(n2) || local[n2].D < 0) continue;
                    if (!hasOpp || dist0 > local[n2].D) { opp = n2; hasOpp = true; dist0 = local[n2].D; }
                }

                // pathIsClear
                status[node] = 2;
                int maxRep = 1; int? entrance = null; int ext = 0; int current = node;
                var p = new List<int>(); List<int>? path = null;
                while (true)
                {
                    int? cand = null;
                    foreach (int d in Succs(current))
                    {
                        if (d == node || d == -node || St(d) <= 0) continue;
                        if (cand is null || St(cand.Value) > St(d) || (St(cand.Value) == St(d) && ext > local[d].D - Len(d) / 2))
                        { ext = local[d].D - Len(d) / 2; cand = d; }
                    }
                    if (cand is null)
                        foreach (int d in Succs(current))
                        {
                            if (St(d) == 0 || d == node || d == -node) continue;
                            if (cand is null || St(cand.Value) < St(d) || (St(cand.Value) == St(d) && ext < local[d].D - Len(d) / 2))
                            { ext = local[d].D - Len(d) / 2; cand = d; }
                        }
                    if (cand is null) break;
                    int c0 = cand.Value; int sa = Math.Abs(St(c0));
                    if (entrance == c0 && sa == maxRep + 1) break;
                    else if (sa > maxRep) { maxRep = sa; entrance = c0; }
                    else if (sa == 1) { maxRep = 1; entrance = null; }
                    status[c0] += status[c0] > 0 ? 1 : -1;
                    if (Math.Abs(status[c0]) > 100) break;
                    if (U(c0) && hasOpp && c0 != opp && ext > dist0) break;
                    p.Add(c0);
                    if (U(c0)) { path = p; break; }
                    current = c0;
                }
                if (path is null) return modified;
                var sb = new System.Text.StringBuilder(Seq(node));
                foreach (int c in path) sb.Append(Seq(c)[(_k - 1)..]);
                string s = sb.ToString();
                int last = path[^1];
                _cov[Math.Abs(node)] += _cov[Math.Abs(last)];
                _nodes.Remove(Math.Abs(last));
                _nodes[Math.Abs(node)] = node > 0 ? s : ReverseComplement(s);
                modified = true;
            }
        }

        public IReadOnlyList<string> Run(int minContigLength)
        {
            bool modified = true;
            while (modified)
            {
                modified = false;
                foreach (int i in _nodes.Keys.OrderBy(x => x).ToList())
                {
                    if (!_nodes.ContainsKey(i) || !_uniq[i]) continue;
                    modified |= Expand(i);
                    if (_nodes.ContainsKey(i)) modified |= Expand(-i);
                }
            }

            ConcatenateOneToOneChains(_nodes, _k);
            return CanonicalContigs(_nodes, minContigLength);
        }
    }

    /// <summary>
    /// Unitigs of the double-stranded k-mer graph of <paramref name="reads"/> (no cleaning, overlap arcs) as strand-canonical nodes in ascending
    /// sequence order, each with its total k-mer coverage (both strands) and Velvet's <c>isUniqueSolexa</c> flag (<c>readCoherentGraph.c</c>;
    /// shared by Pebble and Rock Band).
    /// </summary>
    internal static List<(string Seq, long Cov, bool Unique)> BuildUnitigNodes(IReadOnlyList<string> reads, int k, double expectedCoverage)
    {
        var unitigs = AssembleDeBruijn(reads.ToList(), new AssemblyParameters(KmerSize: k, MinContigLength: 0), true, false, 0, 0, false, false,
                arcsFromReadAdjacencyOnly: false)
            .Contigs.Select(c => CanonicalKmer(c))
            .Distinct(StringComparer.Ordinal).OrderBy(c => c, StringComparer.Ordinal).ToList();
        var counts = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string r in reads)
            foreach (string s in new[] { r, ReverseComplement(r) })
                foreach (var (kmer, n) in s.AsSpan().CountKmersSpan(k))
                    counts[kmer] = counts.GetValueOrDefault(kmer) + n;
        var countLookup = counts.GetAlternateLookup<ReadOnlySpan<char>>();
        var result = new List<(string, long, bool)>(unitigs.Count);
        foreach (string u in unitigs)
        {
            long c = 0;
            var windows = u.AsSpan().EnumerateKmers(k);
            while (windows.MoveNext()) c += countLookup[windows.Current];
            long n = u.Length - k + 1;
            bool unique = false;
            if (n > 50)
            {
                double d = c / (double)n;
                double p = 0.693147 / 2 + n / (2 * expectedCoverage) * (expectedCoverage * expectedCoverage - d * d / 2);
                unique = p > 5;
            }
            result.Add((u, c, unique));
        }
        return result;
    }

    /// <summary>Velvet <c>concatenateGraph</c> on the sequence-overlap graph: merges every node whose single successor has the node as its only predecessor.</summary>
    internal static void ConcatenateOneToOneChains(Dictionary<int, string> nodes, int k)
    {
        string Seq(int i) => i > 0 ? nodes[i] : ReverseComplement(nodes[-i]);
        List<int> Ids() => nodes.Keys.SelectMany(i => new[] { i, -i }).OrderBy(i => i).ToList();
        bool changed = true;
        while (changed)
        {
            changed = false;
            foreach (int a in Ids())
            {
                if (!nodes.ContainsKey(Math.Abs(a))) continue;
                string tail = Seq(a)[^(k - 1)..];
                var ss = Ids().Where(j => Seq(j).StartsWith(tail, StringComparison.Ordinal)).ToList();
                if (ss.Count != 1) continue;
                int b = ss[0];
                if (Math.Abs(b) == Math.Abs(a)) continue;
                string head = Seq(b)[..(k - 1)];
                if (Ids().Count(x => Seq(x).EndsWith(head, StringComparison.Ordinal)) != 1) continue;
                string s = Seq(a) + Seq(b)[(k - 1)..];
                nodes.Remove(Math.Abs(b));
                nodes[Math.Abs(a)] = a > 0 ? s : ReverseComplement(s);
                changed = true;
                break;
            }
        }
    }

    /// <summary>Strand-canonical node sequences of at least <paramref name="minContigLength"/> bases, longest first.</summary>
    internal static List<string> CanonicalContigs(Dictionary<int, string> nodes, int minContigLength) =>
        nodes.Values.Select(s => CanonicalKmer(s))
            .Where(s => s.Length >= minContigLength)
            .OrderByDescending(s => s.Length).ThenBy(s => s, StringComparer.Ordinal).ToList();

    #endregion
}
