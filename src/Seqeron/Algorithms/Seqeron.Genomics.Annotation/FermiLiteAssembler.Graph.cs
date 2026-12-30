#pragma warning disable S108, S1264, S3358, S3241, S4487, S1144, S1118 // literal port of C code: empty loop bodies, nested ternaries and C-shaped helpers are kept so that the code can be compared line by line with fermi-lite

using System.Runtime.InteropServices;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 (audit R3-A3.9) — fermi-lite, part 3: the unitig graph (mag.c), its cleaning, the closed-bubble popping (bubble.c mag_g_pop_simple with the local
// alignment score of ksw.c) and the public entry point (misc.c fml_assemble).
public static partial class FermiLiteAssembler
{
    internal struct Ku128
    {
        public ulong X, Y;
    }

    // mag_opt.min_ovlp (0) and the minimum overlap seen from the graph (0): the lower bound of an overlap kept by the edge removal
    private const int MinGraphOverlap = 0;

    private const ulong EdgeDeleted = unchecked((ulong)-2L);

    private static bool EdgeIsDel(Ku128 e) => e.X == EdgeDeleted || e.Y == 0;

    private static Ku128 DelMark() => new() { X = EdgeDeleted, Y = 0 };

    private sealed class MagV
    {
        public int Len, Nsr, Index;
        public ulong[] K = new ulong[2];
        public List<Ku128>[] Nei = [[], []];
        public byte[] Seq = [], Cov = [];
        public object? Ptr; // magv_t.ptr: scratch pointer of the bubble search
    }

    private sealed class Mag
    {
        public readonly List<MagV> V = [];
        public Dictionary<ulong, ulong> H = [];

        public void BuildHash()
        {
            H = [];
            for (int i = 0; i < V.Count; ++i)
            {
                V[i].Index = i;
                for (int j = 0; j < 2; ++j)
                {
                    if (H.ContainsKey(V[i].K[j]))
                        H[V[i].K[j]] = ulong.MaxValue;
                    else
                        H[V[i].K[j]] = (ulong)((i * 2) + j);
                }
            }
        }

        public ulong Tid2Idd(ulong tid) =>
            H.TryGetValue(tid, out ulong v) ? v : throw new InvalidOperationException("fermi-lite: terminal not in the graph (assertion k != kh_end).");

        public void Amend()
        {
            foreach (var p in V)
            {
                for (int j = 0; j < 2; ++j)
                {
                    var nei = p.Nei[j];
                    for (int l = 0; l < nei.Count; ++l)
                    {
                        ulong x = nei[l].X;
                        if (!H.TryGetValue(x, out ulong z))
                        {
                            nei[l] = DelMark();
                            continue;
                        }

                        var r = V[(int)(z >> 1)].Nei[(int)(z & 1)];
                        int ll;
                        for (ll = 0; ll < r.Count; ++ll)
                        {
                            if (r[ll].X == p.K[j])
                                break;
                        }

                        if (ll == r.Count)
                            nei[l] = DelMark();
                    }

                    RmDup(nei);
                }
            }
        }
    }

    #region vector operations

    private static void Clean(List<Ku128> r) => r.RemoveAll(EdgeIsDel);

    private static bool Ku128XLt(Ku128 a, Ku128 b) => a.X < b.X || (a.X == b.X && a.Y > b.Y);

    private static void RmDup(List<Ku128> r)
    {
        if (r.Count > 1)
            BwaKsort.IntroSort(CollectionsMarshal.AsSpan(r), r.Count, Ku128XLt);
        int l, cnt = 0;
        for (l = 0; l < r.Count; ++l)
        {
            if (EdgeIsDel(r[l]))
                ++cnt;
            else
                break;
        }

        if (l == r.Count)
        {
            r.Clear();
            return;
        }

        ulong x = r[l].X;
        for (++l; l < r.Count; ++l)
        {
            if (EdgeIsDel(r[l]) || r[l].X == x)
            {
                r[l] = DelMark();
                ++cnt;
            }
            else
            {
                x = r[l].X;
            }
        }

        if (cnt != 0)
            Clean(r);
    }

    #endregion

    #region mag.c

    private static void EhAdd(Mag g, ulong u, ulong v, int ovlp)
    {
        if ((long)u < 0)
            return;
        ulong idd = g.Tid2Idd(u);
        var r = g.V[(int)(idd >> 1)].Nei[(int)(idd & 1)];
        foreach (var e in r)
        {
            if (e.X == v)
                return;
        }

        r.Add(new Ku128 { X = v, Y = (ulong)ovlp });
    }

    private static void EhMarkDel(Mag g, ulong u, ulong v)
    {
        if ((long)u < 0)
            return;
        ulong idd = g.Tid2Idd(u);
        var r = g.V[(int)(idd >> 1)].Nei[(int)(idd & 1)];
        for (int i = 0; i < r.Count; ++i)
        {
            if (r[i].X == v)
                r[i] = DelMark();
        }
    }

    private static void VDestroy(MagV v)
    {
        v.Nei = [[], []];
        v.Seq = [];
        v.Cov = [];
        v.K = new ulong[2];
        v.Nsr = 0;
        v.Len = -1;
    }

    private static void VDel(Mag g, MagV p)
    {
        if (p.Len < 0)
            return;
        for (int i = 0; i < 2; ++i)
        {
            var r = p.Nei[i];
            for (int j = 0; j < r.Count; ++j)
            {
                if (!EdgeIsDel(r[j]) && r[j].X != p.K[0] && r[j].X != p.K[1])
                    EhMarkDel(g, r[j].X, p.K[i]);
            }
        }

        for (int i = 0; i < 2; ++i)
            g.H.Remove(p.K[i]);
        VDestroy(p);
    }

    private static void VTransDel(Mag g, MagV p, int minOvlp)
    {
        if (p.Nei[0].Count != 0 && p.Nei[1].Count != 0)
        {
            for (int i = 0; i < p.Nei[0].Count; ++i)
            {
                if (EdgeIsDel(p.Nei[0][i]) || p.Nei[0][i].X == p.K[0] || p.Nei[0][i].X == p.K[1])
                    continue;
                for (int j = 0; j < p.Nei[1].Count; ++j)
                {
                    if (EdgeIsDel(p.Nei[1][j]) || p.Nei[1][j].X == p.K[0] || p.Nei[1][j].X == p.K[1])
                        continue;
                    int ovlp = (int)(p.Nei[0][i].Y + p.Nei[1][j].Y) - p.Len;
                    if (ovlp >= minOvlp)
                    {
                        EhAdd(g, p.Nei[0][i].X, p.Nei[1][j].X, ovlp);
                        EhAdd(g, p.Nei[1][j].X, p.Nei[0][i].X, ovlp);
                    }
                }
            }
        }

        VDel(g, p);
    }

    private static void RevComp6(Span<byte> s)
    {
        s.Reverse();
        for (int i = 0; i < s.Length; ++i)
            s[i] = (byte)Comp(s[i]);
    }

    private static void VFlip(Mag g, MagV p)
    {
        RevComp6(p.Seq.AsSpan(0, p.Len));
        Array.Reverse(p.Cov, 0, p.Len);
        (p.K[0], p.K[1]) = (p.K[1], p.K[0]);
        (p.Nei[0], p.Nei[1]) = (p.Nei[1], p.Nei[0]);
        g.H[p.K[0]] ^= 1;
        g.H[p.K[1]] ^= 1;
    }

    private static int VhMergeTry(Mag g, MagV p, int minMergeLen)
    {
        if (p.Nei[1].Count != 1)
            return -1;
        if ((long)p.Nei[1][0].X < 0)
            return -2;
        if ((int)p.Nei[1][0].Y < minMergeLen)
            return -5;
        if (!g.H.TryGetValue(p.Nei[1][0].X, out ulong kv))
            throw new InvalidOperationException("fermi-lite: neighbour not in the graph (assertion kq != kh_end).");
        var q = g.V[(int)(kv >> 1)];
        if (p == q)
            return -3;
        if (q.Nei[(int)(kv & 1)].Count != 1)
            return -4;
        if ((kv & 1) != 0)
            VFlip(g, q);
        g.H.Remove(p.K[1]);
        g.H.Remove(p.Nei[1][0].X);
        if (p.K[1] != q.Nei[0][0].X || q.K[0] != p.Nei[1][0].X || p.Nei[1][0].Y != q.Nei[0][0].Y)
            throw new InvalidOperationException("fermi-lite: inconsistent topology (assertion in mag_vh_merge_try).");
        int ov = (int)p.Nei[1][0].Y;
        p.Nsr += q.Nsr;
        int newL = p.Len + q.Len - ov;
        var seq = new byte[newL + 1];
        var cov = new byte[newL + 1];
        Array.Copy(p.Seq, seq, p.Len);
        Array.Copy(p.Cov, cov, p.Len);
        for (int i = p.Len - ov, j = 0; j < q.Len; ++i, ++j)
        {
            seq[i] = q.Seq[j];
            if (i < p.Len)
            {
                if (cov[i] + (q.Cov[j] - 33) > 126)
                    cov[i] = 126;
                else
                    cov[i] = (byte)(cov[i] + q.Cov[j] - 33);
            }
            else
            {
                cov[i] = q.Cov[j];
            }
        }

        p.Seq = seq;
        p.Cov = cov;
        p.Len = newL;
        p.Nei[1] = q.Nei[1];
        p.K[1] = q.K[1];
        q.Nei[1] = [];
        g.H[p.K[1]] = ((ulong)p.Index << 1) | 1;
        VDestroy(q);
        return 0;
    }

    private static void GMerge(Mag g, bool rmdup, int minMergeLen)
    {
        foreach (var v in g.V)
        {
            if (rmdup)
            {
                RmDup(v.Nei[0]);
                RmDup(v.Nei[1]);
            }
            else
            {
                Clean(v.Nei[0]);
                Clean(v.Nei[1]);
            }
        }

        foreach (var p in g.V)
        {
            if (p.Len < 0)
                continue;
            while (VhMergeTry(g, p, minMergeLen) == 0)
            {
            }

            VFlip(g, p);
            while (VhMergeTry(g, p, minMergeLen) == 0)
            {
            }
        }
    }

    private static bool VLt1(MagV a, MagV b) => a.Nsr < b.Nsr || (a.Nsr == b.Nsr && a.Len < b.Len);

    private static void RmVext(Mag g, int minLen, int minNsr)
    {
        var a = new List<MagV>();
        foreach (var p in g.V)
        {
            if (p.Len < 0 || (p.Nei[0].Count > 0 && p.Nei[1].Count > 0))
                continue;
            if (p.Len >= minLen || p.Nsr >= minNsr)
                continue;
            a.Add(p);
        }

        BwaKsort.IntroSort(CollectionsMarshal.AsSpan(a), a.Count, VLt1);
        foreach (var p in a)
            VDel(g, p);
    }

    private static void RmVint(Mag g, int minLen, int minNsr, int minOvlp)
    {
        var a = new List<MagV>();
        foreach (var p in g.V)
        {
            if (p.Len >= 0 && p.Len < minLen && p.Nsr < minNsr)
                a.Add(p);
        }

        BwaKsort.IntroSort(CollectionsMarshal.AsSpan(a), a.Count, VLt1);
        foreach (var p in a)
            VTransDel(g, p, minOvlp);
    }

    private static void RmEdge(Mag g, int minOvlp, double minRatio, int minLen, int minNsr)
    {
        var a = new List<MagV>();
        foreach (var p in g.V)
        {
            if (p.Len < 0)
                continue;
            if ((p.Nei[0].Count == 0 || p.Nei[1].Count == 0) && p.Len < minLen && p.Nsr < minNsr)
                continue;
            a.Add(p);
        }

        BwaKsort.IntroSort(CollectionsMarshal.AsSpan(a), a.Count, VLt1);
        for (int i = a.Count - 1; i >= 0; --i)
        {
            var p = a[i];
            for (int j = 0; j < 2; ++j)
            {
                var r = p.Nei[j];
                int maxOvlp = minOvlp, maxK = -1;
                if (r.Count == 0)
                    continue;
                for (int k = 0; k < r.Count; ++k)
                {
                    if ((ulong)maxOvlp < r[k].Y)
                    {
                        maxOvlp = (int)r[k].Y;
                        maxK = k;
                    }
                }

                if (maxK >= 0)
                {
                    ulong x = g.Tid2Idd(r[maxK].X);
                    var q = g.V[(int)(x >> 1)];
                    if (q.Len >= 0 && (q.Nei[0].Count == 0 || q.Nei[1].Count == 0) && q.Len < minLen && q.Nsr < minNsr)
                        maxOvlp = minOvlp;
                }

                for (int k = 0; k < r.Count; ++k)
                {
                    if (EdgeIsDel(r[k]))
                        continue;
                    if (r[k].Y < (ulong)minOvlp || (double)r[k].Y / maxOvlp < minRatio)
                    {
                        EhMarkDel(g, r[k].X, p.K[j]);
                        r[k] = DelMark();
                    }
                }
            }
        }
    }

    #endregion

    #region bubble.c (closed bubbles) and ksw.c (local alignment score)

    // ksw_align(...).score for a DNA match 5 / mismatch -4 matrix, gap open 5, gap extension 2 (a gap of n bases costs 5 + 2n): the best local alignment score.
    private static int LocalScore(byte[] query, int ql, byte[] target, int tl)
    {
        const int gapo = 5, gape = 2, match = 5, mismatch = -4;
        var h = new int[tl + 1];
        var e = new int[tl + 1];
        int best = 0;
        for (int i = 1; i <= ql; ++i)
        {
            int diag = 0, f = 0, left = 0;
            for (int j = 1; j <= tl; ++j)
            {
                int up = h[j];
                int ev = Math.Max(up - gapo - gape, e[j] - gape);
                f = Math.Max(left - gapo - gape, f - gape);
                int hv = Math.Max(0, Math.Max(diag + (query[i - 1] == target[j - 1] ? match : mismatch), Math.Max(ev, f)));
                e[j] = Math.Max(ev, 0);
                diag = up;
                h[j] = hv;
                left = hv;
                if (hv > best)
                    best = hv;
            }
        }

        return best;
    }

    private static int VhPopSimple(Mag g, ulong idd, float maxCov, float maxFrac, int maxBdiff, bool aggressive)
    {
        const double maxNDiffBase = 2.01, maxRDiff = 0.1, lDiffCoef = 0.2;
        var p = g.V[(int)(idd >> 1)];
        var q = new MagV[2];
        var dir = new int[2];
        var l = new int[2];
        int ret = -1;
        float maxNDiff = (float)(aggressive ? maxNDiffBase * 2.0 : maxNDiffBase);
        if (p.Len < 0 || p.Nei[(int)(idd & 1)].Count != 2)
            return ret;
        var r = p.Nei[(int)(idd & 1)];
        for (int j = 0; j < 2; ++j)
        {
            if ((long)r[j].X < 0)
                return ret;
            ulong x = g.Tid2Idd(r[j].X);
            dir[j] = (int)(x & 1);
            q[j] = g.V[(int)(x >> 1)];
            if (q[j].Nei[0].Count != 1 || q[j].Nei[1].Count != 1)
                return ret;
            l[j] = q[j].Len - (int)(q[j].Nei[0][0].Y + q[j].Nei[1][0].Y);
        }

        if (q[0].Nei[dir[0] ^ 1][0].X != q[1].Nei[dir[1] ^ 1][0].X)
            return ret;
        if (l[0] - l[1] > maxBdiff || l[1] - l[0] > maxBdiff)
            return 1;
        var seq = new byte[2][];
        var avg = new float[2];
        for (int j = 0; j < 2; ++j)
        {
            if (l[j] > 0)
            {
                seq[j] = new byte[l[j]];
                var cov = new byte[l[j]];
                int y = (int)q[j].Nei[0][0].Y;
                for (int i = 0; i < l[j]; ++i)
                {
                    seq[j][i] = q[j].Seq[i + y];
                    cov[i] = q[j].Cov[i + y];
                }

                if (dir[j] != 0)
                {
                    RevComp6(seq[j].AsSpan(0, l[j]));
                    Array.Reverse(cov, 0, l[j]);
                }

                avg[j] = 0f;
                for (int i = 0; i < l[j]; ++i)
                {
                    --seq[j][i];
                    avg[j] += cov[i] - 33;
                }

                avg[j] /= l[j];
            }
            else
            {
                seq[j] = [];
                int beg = (int)q[j].Nei[0][0].Y, end = q[j].Len - (int)q[j].Nei[1][0].Y;
                if (beg > end)
                    (beg, end) = (end, beg);
                if (beg < end)
                {
                    avg[j] = 0f;
                    for (int i = beg; i < end; ++i)
                        avg[j] += q[j].Cov[i] - 33;
                    avg[j] /= end - beg;
                }
                else
                {
                    avg[j] = q[j].Cov[beg] - 33;
                }
            }
        }

        ret = 1;
        float nDiff, rDiff;
        if (l[0] > 0 && l[1] > 0)
        {
            int score = LocalScore(seq[0], l[0], seq[1], l[1]);
            nDiff = (float)(((Math.Min(l[0], l[1]) * 5.0) - score) / (5.0 + 4.0));
            rDiff = (float)(nDiff / ((l[0] + l[1]) / 2.0));
        }
        else
        {
            nDiff = (float)(Math.Abs(l[0] - l[1]) * lDiffCoef);
            rDiff = 1f;
        }

        if (nDiff < maxNDiff || rDiff < maxRDiff)
        {
            int j = avg[0] < avg[1] ? 0 : 1;
            if (aggressive || (avg[j] < maxCov && avg[j] / (avg[j ^ 1] + avg[j]) < maxFrac))
            {
                VDel(g, q[j]);
                ret = 2;
            }
        }

        return ret;
    }

    private static void GPopSimple(Mag g, float maxCov, float maxFrac, int minMergeLen, int maxBdiff, bool aggressive)
    {
        for (int i = 0; i < g.V.Count; ++i)
        {
            VhPopSimple(g, ((ulong)i << 1) | 0, maxCov, maxFrac, maxBdiff, aggressive);
            VhPopSimple(g, ((ulong)i << 1) | 1, maxCov, maxFrac, maxBdiff, aggressive);
        }

        GMerge(g, false, minMergeLen);
    }

    #endregion

    #region mag_g_clean and fml_assemble

    private static void GClean(Mag g, int minElen, int minEnsr, int minInsr, double minDratio1, float maxBcov, float maxBfrac, int maxBdiff, int minMergeLen, FermiLiteOptions opt)
    {
        bool popOpen = opt.AggressiveTipTrimming || opt.OpenBubblePopping;
        for (int j = 2; j <= minEnsr; ++j)
            RmVext(g, minElen, j);
        GMerge(g, false, minMergeLen);
        RmEdge(g, MinGraphOverlap, minDratio1, minElen, minEnsr);
        GMerge(g, true, minMergeLen);
        for (int j = 2; j <= minEnsr; ++j)
            RmVext(g, minElen, j);
        GMerge(g, false, minMergeLen);
        if (popOpen)
            GPopOpen(g, minElen);
        if (opt.SimplifyBubbles)
            GSimplifyBubble(g, opt.MaxBubbleVertices, opt.MaxBubbleDistance);
        GPopSimple(g, maxBcov, maxBfrac, minMergeLen, maxBdiff, opt.AggressiveTipTrimming);
        RmVint(g, minElen, minInsr, MinGraphOverlap);
        RmEdge(g, MinGraphOverlap, minDratio1, minElen, minEnsr);
        GMerge(g, true, minMergeLen);
        RmVext(g, minElen, minEnsr);
        GMerge(g, false, minMergeLen);
        if (popOpen)
            GPopOpen(g, minElen);
        RmVext(g, minElen, minEnsr);
        GMerge(g, false, minMergeLen);
        GTrimOpen(g, opt.TrimLength, opt.TrimDepth);
    }

    /// <summary>fml_assemble of fermi-lite r53 with the graph-cleaning flags MACS3 passes (<c>MAG_F_NO_SIMPL</c> only).</summary>
    /// <param name="reads">Read sequences (A, C, G, T, N; case ignored) and optional Phred+33 quality strings of the same length.</param>
    /// <param name="options">Assembly options (<c>null</c> = fermi-lite defaults with a minimal assembly overlap of 33).</param>
    /// <returns>The unitigs in graph order; a unitig with a negative length (removed) is not returned.</returns>
    /// <remarks>
    /// Single-threaded, exactly as MACS3 uses it (<c>n_threads = 1</c>): error correction (k-mer table, bounded best-first search), removal of reads whose longest
    /// stretch of k-mers shared with other reads covers at most 80 % of them, FMD-index of the reads and their reverse complements, unitig construction from the
    /// overlaps, and the graph cleaning (tip removal, edge removal, merging, closed-bubble popping). The passes that MACS3 switches off are optional:
    /// <see cref="FermiLiteOptions.AggressiveTipTrimming"/> (<c>MAG_F_AGGRESSIVE</c>), <see cref="FermiLiteOptions.OpenBubblePopping"/> (<c>MAG_F_POPOPEN</c>),
    /// <see cref="FermiLiteOptions.SimplifyBubbles"/> (no <c>MAG_F_NO_SIMPL</c>) and <see cref="FermiLiteOptions.TrimLength"/> (<c>mag_g_trim_open</c>); all are off by default.
    /// </remarks>
    public static IReadOnlyList<FermiLiteUnitig> Assemble(IReadOnlyList<(string Sequence, string? Quality)> reads, FermiLiteOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var opt = options ?? new FermiLiteOptions();
        if (reads.Count == 0)
            return [];
        var list = new List<Read>(reads.Count);
        foreach (var (sequence, quality) in reads)
        {
            ArgumentNullException.ThrowIfNull(sequence);
            if (quality != null && quality.Length != sequence.Length)
                throw new ArgumentException("A read and its quality string must have the same length.", nameof(reads));
            list.Add(new Read
            {
                Seq = System.Text.Encoding.Latin1.GetBytes(sequence),
                Qual = quality == null ? null : System.Text.Encoding.Latin1.GetBytes(quality),
                Length = sequence.Length,
            });
        }

        long totLen = 0;
        foreach (var r in list)
            totLen += r.Length;
        int logLen;
        for (logLen = 10; logLen < 32; ++logLen)
        {
            if (1UL << logLen > (ulong)totLen)
                break;
        }

        int ecK = opt.ErrorCorrectionK;
        if (ecK == 0)
            ecK = (logLen + 12) / 2;
        if (ecK % 2 == 0)
            ++ecK;
        int minElen = (int)(((double)totLen / list.Count * 2.5) + .499);
        var work = opt with { ErrorCorrectionK = ecK };
        if (work.ErrorCorrectionK >= 0)
            CorrectCore(work, false, list);
        float kcov = CorrectCore(work, true, list);
        var index = BuildIndex(list);
        var g = BuildGraph(index, work.MinAssemblyOverlap, work.MinMergeLength);
        int minEnsr = 4;
        minEnsr = minEnsr > kcov * 0.1 ? minEnsr : (int)((kcov * 0.1) + .499);
        minEnsr = minEnsr < opt.MaxCount ? minEnsr : opt.MaxCount;
        minEnsr = minEnsr > opt.MinCount ? minEnsr : opt.MinCount;
        int minInsr = minEnsr - 1;
        GMerge(g, true, work.MinMergeLength);
        GClean(g, minElen, minEnsr, minInsr, work.MinOverlapRatio, (float)work.MaxBubbleCoverage, (float)work.MaxBubbleFraction, work.MaxBubbleLengthDifference, work.MinMergeLength, work);
        return ToUnitigs(g);
    }

    private static List<FermiLiteUnitig> ToUnitigs(Mag g)
    {
        var map = new Dictionary<ulong, ulong>();
        long j = 0;
        foreach (var p in g.V)
        {
            if (p.Len < 0)
                continue;
            map[p.K[0]] = (ulong)(j << 1);
            map[p.K[1]] = (ulong)((j << 1) | 1);
            ++j;
        }

        var result = new List<FermiLiteUnitig>();
        foreach (var p in g.V)
        {
            if (p.Len < 0)
                continue;
            var seq = new char[p.Len];
            var cov = new char[p.Len];
            for (int a = 0; a < p.Len; ++a)
            {
                seq[a] = "$ACGTN"[p.Seq[a]];
                cov[a] = (char)p.Cov[a];
            }

            var overlaps = new List<FermiLiteOverlap>();
            for (int from = 0; from < 2; ++from)
            {
                foreach (var s in p.Nei[from])
                {
                    if (EdgeIsDel(s))
                        continue;
                    ulong v = map[s.X];
                    overlaps.Add(new FermiLiteOverlap(from, (int)(v >> 1), (int)(v & 1), (int)s.Y));
                }
            }

            result.Add(new FermiLiteUnitig(new string(seq), new string(cov), p.Nsr, overlaps));
        }

        return result;
    }

    #endregion
}

/// <summary>Options of <see cref="FermiLiteAssembler.Assemble"/>; the defaults are those of fermi-lite r53 (<c>fml_opt_init</c>, <c>mag_init_opt</c>).</summary>
public sealed record FermiLiteOptions
{
    /// <summary><c>ec_k</c>: k-mer length of the error correction; 0 chooses it from the total read length, -1 switches the correction off.</summary>
    public int ErrorCorrectionK { get; init; }

    /// <summary><c>min_cnt</c>: lower bound of the k-mer / read count thresholds (error correction, tip removal).</summary>
    public int MinCount { get; init; } = 4;

    /// <summary><c>max_cnt</c>: upper bound of the same thresholds.</summary>
    public int MaxCount { get; init; } = 8;

    /// <summary><c>min_asm_ovlp</c>: minimal overlap of two reads in the initial assembly (also the k-mer length of the unique-read filter); fermi-lite's default is 33, MACS3 passes <c>--fermi-overlap</c> (30).</summary>
    public int MinAssemblyOverlap { get; init; } = 33;

    /// <summary><c>min_merge_len</c>: an overlap shorter than this is not merged explicitly.</summary>
    public int MinMergeLength { get; init; }

    /// <summary><c>mag_opt.min_dratio1</c>: an overlap is dropped when it is shorter than this fraction of the longest overlap of its vertex.</summary>
    public double MinOverlapRatio { get; init; } = 0.7;

    /// <summary><c>mag_opt.max_bdiff</c>: a bubble whose sides differ by more bases is retained.</summary>
    public int MaxBubbleLengthDifference { get; init; } = 50;

    /// <summary><c>mag_opt.max_bcov</c> (single precision in C): a bubble side is removed only if its mean coverage is below this.</summary>
    public double MaxBubbleCoverage { get; init; } = 10.0;

    /// <summary><c>mag_opt.max_bfrac</c> (single precision in C): and its share of the two sides' coverage is below this.</summary>
    public double MaxBubbleFraction { get; init; } = 0.15;

    /// <summary><c>MAG_F_AGGRESSIVE</c> (0x20, fml-asm <c>-A</c>): "discard heterozygotes": open-bubble popping, and a closed bubble whose sides differ by fewer than 2 x 2.01 bases is popped regardless of coverage. Off by default (as in MACS3).</summary>
    public bool AggressiveTipTrimming { get; init; }

    /// <summary><c>MAG_F_POPOPEN</c> (0x40): pop open bubbles (a short unitig with one connection that aligns, with at most 2.01 differences or a difference rate below 0.1, onto the continuation of the vertex it hangs on). fermi-lite switches it on by default (<c>fml_opt_init</c>) and fml-asm <c>-O</c> clears it; MACS3 clears it, so it is off here.</summary>
    public bool OpenBubblePopping { get; init; }

    /// <summary>Not <c>MAG_F_NO_SIMPL</c> (0x80): run the bubble simplification (<c>mag_g_simplify_bubble</c>: keep the two best-supported paths of a bubble, remove the other vertices). fermi-lite and MACS3 skip it by default.</summary>
    public bool SimplifyBubbles { get; init; }

    /// <summary><c>mag_opt.max_bvtx</c>: the bubble simplification gives up on a bubble with more vertices than this.</summary>
    public int MaxBubbleVertices { get; init; } = 64;

    /// <summary><c>mag_opt.max_bdist</c>: the bubble simplification gives up on a bubble longer than this.</summary>
    public int MaxBubbleDistance { get; init; } = 512;

    /// <summary><c>mag_opt.trim_len</c>: trim at most this many low-coverage bases from open (unconnected) unitig ends; 0 (the default) disables the trimming (<c>mag_g_trim_open</c>).</summary>
    public int TrimLength { get; init; }

    /// <summary><c>mag_opt.trim_depth</c>: only bases whose coverage is below this are trimmed.</summary>
    public int TrimDepth { get; init; } = 6;
}

/// <summary>A unitig of the assembly graph (<c>fml_utg_t</c>): sequence, per-base coverage (character - 33), supporting read count and overlaps.</summary>
public sealed record FermiLiteUnitig(string Sequence, string Coverage, int ReadCount, IReadOnlyList<FermiLiteOverlap> Overlaps);

/// <summary>An overlap of a unitig: <c>From</c> 0 = at its 5'-end, 1 = at its 3'-end; <c>To</c> 0 = the 5'-end of the unitig <c>Id</c>, 1 = its 3'-end.</summary>
public sealed record FermiLiteOverlap(int From, int Id, int To, int Length);
