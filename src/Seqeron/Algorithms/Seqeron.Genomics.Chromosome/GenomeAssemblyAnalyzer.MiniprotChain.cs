namespace Seqeron.Genomics.Chromosome;

// miniprot anchor chaining (Li 2023, Bioinformatics 39(1):btad014; github.com/lh3/miniprot chain.c `mp_chain`, `comput_sc`,
// `mp_chain_backtrack`, `mp_chain_bk_end`, `compact_a`; mppriv.h `mp_log2`; options.c defaults), transcribed operation by operation
// (single-precision float arithmetic of the gap penalties included). The k-mer index and sketch (`mp_idx_*`, `mp_sketch_prot`),
// `mp_reg_gen_from_block`, `mp_refine_reg` and `mp_extend` that feed and consume the chains are not part of this file.
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary>One miniprot anchor <c>a[i] = target &lt;&lt; 32 | query</c>: <paramref name="Target"/> is the nucleotide offset (or block id when <see cref="MiniprotChainOptions.BlockBits"/> &gt; 0), <paramref name="Query"/> the residue index of the k-mer end.</summary>
    public readonly record struct MiniprotAnchor(long Target, int Query);

    /// <summary>A chain returned by <see cref="ChainMiniprotAnchors"/>: score and anchors in increasing target order.</summary>
    public sealed record MiniprotChain(int Score, IReadOnlyList<MiniprotAnchor> Anchors);

    /// <summary>Parameters of <c>mp_chain</c>; defaults are those of <c>mp_mapopt_init</c> (<c>options.c</c>) for the second, nucleotide-level chaining.</summary>
    public sealed record MiniprotChainOptions
    {
        /// <summary><c>max_dist_x</c> (= <c>max_intron</c>, 200000): maximum distance on the target (nucleotides).</summary>
        public int MaxDistanceX { get; init; } = 200000;

        /// <summary><c>max_dist_y</c> (= <c>max_gap</c>, 1000): maximum distance on the query (residues; not applied when spliced and above the bandwidth).</summary>
        public int MaxDistanceY { get; init; } = 1000;

        /// <summary><c>bw</c> (= <c>max_intron</c>): diagonal bandwidth.</summary>
        public int Bandwidth { get; init; } = 200000;

        /// <summary><c>max_chn_max_skip</c> (25).</summary>
        public int MaxSkip { get; init; } = 25;

        /// <summary><c>max_chn_iter</c> (1000000).</summary>
        public int MaxIterations { get; init; } = 1000000;

        /// <summary><c>min_chn_cnt</c> (3): minimum anchors per chain.</summary>
        public int MinCount { get; init; } = 3;

        /// <summary><c>min_chn_sc</c> (0): minimum chain score.</summary>
        public int MinScore { get; init; }

        /// <summary><c>chn_coef_log</c> (0.75f).</summary>
        public float LogCoefficient { get; init; } = 0.75f;

        /// <summary>Spliced chaining (no <c>--no-splice</c>, default true).</summary>
        public bool Spliced { get; init; } = true;

        /// <summary><c>kmer</c> (6 index, 5 refinement default).</summary>
        public int Kmer { get; init; } = 5;

        /// <summary><c>bbit</c> block bits (0 for the nucleotide-level chaining, 8 for the index-level pre-chain).</summary>
        public int BlockBits { get; init; }

        internal void Validate()
        {
            if (Kmer < 1) throw new ArgumentException("Kmer: k-mer length must be >= 1.");
            if (BlockBits is < 0 or > 30) throw new ArgumentException("BlockBits: must be within [0, 30].");
            if (MaxDistanceX < 0 || MaxDistanceY < 0 || Bandwidth < 0) throw new ArgumentException("MaxDistanceX: distances must be >= 0.");
            if (MaxSkip < 0 || MaxIterations < 0 || MinCount < 0) throw new ArgumentException("MaxSkip: limits must be >= 0.");
            if (float.IsNaN(LogCoefficient)) throw new ArgumentException("LogCoefficient: must be a number.");
        }
    }

    /// <summary><c>mp_log2</c> (<c>mppriv.h</c>): bit-trick base-2 logarithm, valid for x &gt;= 2.</summary>
    internal static float MiniprotLog2(float x)
    {
        int i = BitConverter.SingleToInt32Bits(x);
        float log2 = ((i >> 23) & 255) - 128;
        i &= ~(255 << 23);
        i += 127 << 23;
        float z = BitConverter.Int32BitsToSingle(i);
        float t = -0.34484843f * z;
        t += 2.02466578f;
        t *= z;
        t -= 0.67487759f;
        return log2 + t;
    }

    private static int MiniprotScore(MiniprotAnchor ai, MiniprotAnchor aj, MiniprotChainOptions o, int maxDistX, int maxDistY)
    {
        int dq = ai.Query - aj.Query, dq3 = dq * 3, dr3, dd, sc, ddSigned;
        if (dq <= 0 || dq3 > maxDistX) return int.MinValue;
        if (dq > maxDistY) return int.MinValue;
        int bbit = o.BlockBits, kmer = o.Kmer;
        if (bbit > 0)
        {
            int bs = 1 << bbit;
            dr3 = (int)((ai.Target - aj.Target) << bbit);
            if (dq3 >= dr3 - bs && dq3 <= dr3 + bs) { dd = 0; ddSigned = 0; }
            else if (dq3 < dr3 - bs) { dd = dr3 - bs - dq3; ddSigned = -dd; }
            else { dd = dq3 - (dr3 + bs); ddSigned = dd; }
        }
        else
        {
            dr3 = (int)(ai.Target - aj.Target);
            if (dr3 == 0) return int.MinValue;
            dd = dr3 > dq3 ? dr3 - dq3 : dq3 - dr3;
            ddSigned = dq3 - dr3;
        }

        if (dd > o.Bandwidth) return int.MinValue;
        if (bbit > 0) sc = Math.Min(kmer, dq);
        else if (kmer <= dq && kmer * 3 <= dr3) sc = kmer;
        else
        {
            int dr = dr3 / 3, q = dr3 - dr * 3;
            int dg = Math.Min(dr, dq);
            sc = Math.Min(dg, kmer);
            if (q != 0) sc--;
        }

        if (dd > 0)
        {
            float linPen = dd * .33334f;
            float logPen;
            if (dd >= 2)
            {
                float lg = MiniprotLog2(dd + 1) - 1.0f;
                logPen = o.LogCoefficient * lg + 1.0f;
            }
            else logPen = dd;
            if (o.Spliced)
            {
                if (ddSigned < 0) sc -= (int)(linPen < logPen ? linPen : logPen);
                else sc -= (int)(linPen + logPen);
            }
            else sc -= (int)(linPen + logPen);
        }

        if (bbit > 0 && ai.Target == aj.Target && dd == 0) sc += 2; // MP_BLOCK_BONUS
        return sc;
    }

    /// <summary>
    /// miniprot <c>mp_chain</c>: chains the anchors (sorted by target, then query) with the miniprot score (k-mer score, frameshift
    /// penalty, linear + logarithmic gap penalty, asymmetric for introns when spliced), the <c>max_skip</c> / <c>max_iter</c> heuristics and the
    /// peak-score backtrack; the chains are returned in increasing order of their first target position (as <c>compact_a</c> leaves them).
    /// </summary>
    /// <param name="anchors">Anchors sorted ascending by (Target, Query).</param>
    /// <param name="options">Chaining parameters.</param>
    public static IReadOnlyList<MiniprotChain> ChainMiniprotAnchors(IReadOnlyList<MiniprotAnchor> anchors, MiniprotChainOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(anchors);
        var o = options ?? new MiniprotChainOptions();
        o.Validate();
        int n = anchors.Count;
        for (int i = 1; i < n; i++)
            if (anchors[i].Target < anchors[i - 1].Target || (anchors[i].Target == anchors[i - 1].Target && anchors[i].Query < anchors[i - 1].Query))
                throw new ArgumentException("anchors: must be sorted ascending by (Target, Query).", nameof(anchors));
        if (n == 0) return [];
        var a = anchors;
        int maxDistX = o.MaxDistanceX, maxDistY = o.MaxDistanceY, maxDrop = o.Bandwidth;
        if (maxDistX < o.Bandwidth) maxDistX = o.Bandwidth;
        if (maxDistY < o.Bandwidth && !o.Spliced) maxDistY = o.Bandwidth;
        if (o.Spliced) maxDrop = int.MaxValue;
        var p = new long[n];
        var f = new int[n];
        var v = new int[n];
        var t = new int[n];
        int kmer = o.Kmer, bbit = o.BlockBits;
        long st = 0, hi = -1;
        int hf = 0;
        for (int i = 0; i < n; i++)
        {
            long maxJ = -1;
            int maxF = kmer, nSkip = 0;
            while (st < i && ((a[i].Target - a[(int)st].Target) << bbit) > maxDistX) st++;
            if (hi >= 0 && hi >= st)
            {
                int sc = unchecked(hf + MiniprotScore(a[i], a[(int)hi], o, maxDistX, maxDistY));
                if (sc > maxF) { maxF = sc; maxJ = hi; }
            }
            else { hf = 0; hi = -1; }

            if (i - st > o.MaxIterations) st = i - o.MaxIterations;
            for (long j = i - 1; j >= st; j--)
            {
                int sc = MiniprotScore(a[i], a[(int)j], o, maxDistX, maxDistY);
                if (sc == int.MinValue) continue;
                sc += f[j];
                if (sc > maxF)
                {
                    maxF = sc; maxJ = j;
                    if (nSkip > 0) nSkip--;
                }
                else if (t[j] == i && ++nSkip > o.MaxSkip) break;

                if (p[j] >= 0) t[p[j]] = i;
            }

            f[i] = maxF; p[i] = maxJ;
            v[i] = maxJ >= 0 && v[maxJ] > maxF ? v[maxJ] : maxF;
            if (hf < maxF) { hf = maxF; hi = i; }
        }

        // backtrack
        var z = new List<(int X, int Y)>();
        for (int i = 0; i < n; i++)
            if (f[i] >= o.MinScore) z.Add((f[i], i));
        if (z.Count == 0) return [];
        z = z.OrderBy(e => e.X).ToList(); // stable (radix_sort_mp128x on x)
        Array.Clear(t);
        var u = new List<(int Sc, int Cnt)>();
        var vv = new List<int>();
        for (int k = z.Count - 1; k >= 0; k--)
        {
            if (t[z[k].Y] != 0) continue;
            int nv0 = vv.Count;
            long endI = BacktrackEnd(maxDrop, z, f, p, t, k);
            long ii = z[k].Y;
            while (ii != endI)
            {
                vv.Add((int)ii); t[ii] = 1; ii = p[ii];
            }

            int sc = ii < 0 ? z[k].X : z[k].X - f[ii];
            if (sc >= o.MinScore && vv.Count > nv0 && vv.Count - nv0 >= o.MinCount) u.Add((sc, vv.Count - nv0));
            else vv.RemoveRange(nv0, vv.Count - nv0);
        }

        if (u.Count == 0) return [];
        // compact_a
        var b = new List<MiniprotAnchor>();
        int kk = 0;
        foreach (var (_, ni) in u)
        {
            int k0 = kk;
            for (int j = 0; j < ni; j++) { b.Add(a[vv[k0 + (ni - j - 1)]]); kk++; }
        }

        var w = new List<(long X, int K, int I)>();
        kk = 0;
        for (int i = 0; i < u.Count; i++) { w.Add((b[kk].Target, kk, i)); kk += u[i].Cnt; }
        var result = new List<MiniprotChain>();
        foreach (var (_, k, j) in w.OrderBy(e => e.X))
            result.Add(new MiniprotChain(u[j].Sc, b.GetRange(k, u[j].Cnt)));
        return result;
    }

    private static long BacktrackEnd(int maxDrop, List<(int X, int Y)> z, int[] f, long[] p, int[] t, int k)
    {
        long i = z[k].Y, endI = -1, maxI = i;
        int maxS = 0;
        if (i < 0 || t[i] != 0) return i;
        do
        {
            t[i] = 2;
            endI = i = p[i];
            int s = i < 0 ? z[k].X : z[k].X - f[i];
            if (s > maxS) { maxS = s; maxI = i; }
            else if (maxS - s > maxDrop) break;
        }
        while (i >= 0 && t[i] == 0);
        for (i = z[k].Y; i >= 0 && i != endI; i = p[i]) t[i] = 0;
        return maxI;
    }
}
