#pragma warning disable S108, S1264, S3358, S3241, S4487, S1144, S1118, S107 // literal port of C code: empty loop bodies, nested ternaries and C-shaped helpers are kept so that the code can be compared line by line with fermi-lite

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 (audit R4-A10) — fermi-lite, part 4: the passes of mag_g_clean that MACS3 never enables: open-bubble popping (bubble.c mag_g_pop_open,
// flag MAG_F_POPOPEN 0x40; also run by MAG_F_AGGRESSIVE 0x20), bubble simplification (bubble.c mag_g_simplify_bubble, run unless MAG_F_NO_SIMPL 0x80 is set) and the
// tip trimming of open ends (mag.c mag_g_trim_open, run when trim_len > 0).
public static partial class FermiLiteAssembler
{
    // trinfo_t of bubble.c: per-vertex state of the topological sorting; n = read support, d = distance, v = back pointer (best, second best) of each side
    private sealed class TraceInfo
    {
        public ulong Id;
        public readonly int[] Cnt = new int[2];
        public readonly int[] N = [int.MinValue, int.MinValue, int.MinValue, int.MinValue];
        public readonly int[] D = [int.MinValue, int.MinValue, int.MinValue, int.MinValue];
        public readonly ulong[] V = [ulong.MaxValue, ulong.MaxValue, ulong.MaxValue, ulong.MaxValue];
    }

    private static void Backtrace(Mag g, ulong end, ulong start, HashSet<ulong> h)
    {
        while (end >> 32 != start)
        {
            if (end == ulong.MaxValue)
                return; // C would read outside the vertex array here; a bubble always has two back pointers, so this does not occur
            h.Add(end >> 33);
            end = ((TraceInfo)g.V[(int)(end >> 33)].Ptr!).V[((int)((end >> 32) ^ 1) & 1) * 2 + (int)(end & 1)];
        }
    }

    private static void VhSimplifyBubble(Mag g, ulong idd, int maxVtx, int maxDist, List<TraceInfo> pool, List<ulong> stack, HashSet<ulong> h)
    {
        int nPending = 0;
        var p = g.V[(int)(idd >> 1)];
        if (p.Len < 0 || p.Nei[(int)(idd & 1)].Count < 2)
            return;
        stack.Clear();
        pool.Clear();
        h.Clear();
        int side = (int)(idd & 1) ^ 1;
        var first = new TraceInfo { Id = idd >> 1 };
        pool.Add(first);
        p.Ptr = first;
        first.D[side * 2] = -p.Len;
        first.N[side * 2] = -p.Nsr;
        stack.Add(idd ^ 1);
        while (stack.Count > 0)
        {
            if (stack.Count == 1 && stack[0] != (idd ^ 1) && nPending == 0)
                break;
            ulong x = stack[^1];
            stack.RemoveAt(stack.Count - 1);
            p = g.V[(int)(x >> 1)];
            var r = p.Nei[(int)((x & 1) ^ 1)];
            var tp = (TraceInfo)p.Ptr!;
            int xs = (int)(x & 1);
            if (pool.Count > maxVtx || tp.D[xs * 2] > maxDist || tp.D[xs * 2 + 1] > maxDist || r.Count == 0)
                break;
            for (int i = 0; i < r.Count; ++i)
            {
                int which = 0;
                if ((long)r[i].X < 0)
                    continue;
                ulong y = g.Tid2Idd(r[i].X);
                if (y == (idd ^ 1))
                {
                    stack.Clear();
                    break;
                }

                var q = g.V[(int)(y >> 1)];
                int ys = (int)(y & 1);
                if (q.Ptr == null)
                {
                    var t = new TraceInfo { Id = y >> 1 };
                    pool.Add(t);
                    q.Ptr = t;
                    ++nPending;
                    Clean(q.Nei[ys]);
                }

                var tq = (TraceInfo)q.Ptr;
                int nsr = tp.N[xs * 2] + p.Nsr;
                int dist = tp.D[xs * 2] + p.Len - (int)r[i].Y;
                if (nsr > tq.N[ys * 2])
                {
                    tq.N[ys * 2 + 1] = tq.N[ys * 2];
                    tq.N[ys * 2] = nsr;
                    tq.V[ys * 2 + 1] = tq.V[ys * 2];
                    tq.V[ys * 2] = ((x ^ 1) << 32) | ((ulong)i << 1) | (uint)which;
                    tq.D[ys * 2 + 1] = tq.D[ys * 2];
                    tq.D[ys * 2] = dist;
                    nsr = tp.N[xs * 2 + 1] + p.Nsr;
                    which = 1;
                    dist = tp.D[xs * 2 + 1] + p.Len - (int)r[i].Y;
                }

                if (nsr > tq.N[ys * 2 + 1])
                {
                    tq.N[ys * 2 + 1] = nsr;
                    tq.V[ys * 2 + 1] = ((x ^ 1) << 32) | ((ulong)i << 1) | (uint)which;
                    tq.D[ys * 2 + 1] = dist;
                }

                if (++tq.Cnt[ys] == q.Nei[ys].Count)
                {
                    stack.Add(y);
                    --nPending;
                }
            }
        }

        if (nPending == 0 && stack.Count == 1)
        {
            ulong x = stack[0];
            var tp = (TraceInfo)g.V[(int)(x >> 1)].Ptr!;
            int xs = (int)(x & 1);
            Backtrace(g, tp.V[xs * 2], idd, h);
            Backtrace(g, tp.V[xs * 2 + 1], idd, h);
        }

        foreach (var t in pool)
            g.V[(int)t.Id].Ptr = null;
        if (h.Count > 0)
        {
            for (int i = 1; i < pool.Count; ++i)
            {
                ulong id = pool[i].Id;
                if (id != stack[0] >> 1 && !h.Contains(id))
                    VDel(g, g.V[(int)id]);
            }
        }
    }

    private static void GSimplifyBubble(Mag g, int maxVtx, int maxDist)
    {
        var pool = new List<TraceInfo>();
        var stack = new List<ulong>();
        var h = new HashSet<ulong>();
        for (int i = 0; i < g.V.Count; ++i)
        {
            VhSimplifyBubble(g, (ulong)i << 1, maxVtx, maxDist, pool, stack, h);
            VhSimplifyBubble(g, ((ulong)i << 1) | 1, maxVtx, maxDist, pool, stack, h);
        }

        GMerge(g, false, 0);
    }

    private static void VPopOpen(Mag g, MagV p, int minElen)
    {
        const double maxNDiff = 2.01, maxRDiff = 0.1;
        if (p.Len < 0 || p.Len >= minElen)
            return;
        if (p.Nei[0].Count + p.Nei[1].Count != 1)
            return;
        int dir = p.Nei[0].Count != 0 ? 0 : 1;
        var s = p.Nei[dir];
        for (int l = 0; l < s.Count; ++l)
        {
            if ((long)s[l].X < 0)
                continue;
            ulong v = g.Tid2Idd(s[l].X);
            var q = g.V[(int)(v >> 1)];
            if (q == p || q.Nei[(int)(v & 1)].Count == 1)
                continue;
            int maxL = (p.Len - (int)s[l].Y) * 2;
            var qry = new byte[maxL + 1];
            int k = 0;
            if (dir == 0)
            {
                for (int j = (int)s[l].Y; j < p.Len; ++j)
                    qry[k++] = (byte)(p.Seq[j] - 1);
            }
            else
            {
                for (int j = p.Len - (int)s[l].Y - 1; j >= 0; --j)
                    qry[k++] = (byte)(4 - p.Seq[j]);
            }

            int lQry = k;
            var r = q.Nei[(int)(v & 1)];
            var tgt = new byte[maxL + 1];
            int i;
            for (i = 0; i < r.Count; ++i)
            {
                if (r[i].X == p.K[dir] || (long)r[i].X < 0)
                    continue;
                ulong w = g.Tid2Idd(r[i].X);
                var t = g.V[(int)(w >> 1)];
                k = 0;
                if ((w & 1) != 0)
                {
                    for (int j = t.Len - (int)r[i].Y - 1; j >= 0 && k < maxL; --j)
                        tgt[k++] = (byte)(4 - t.Seq[j]);
                }
                else
                {
                    for (int j = (int)r[i].Y; j < t.Len && k < maxL; ++j)
                        tgt[k++] = (byte)(t.Seq[j] - 1);
                }

                int score = LocalScore(qry, lQry, tgt, k);
                if (score >= lQry * 5 / 2)
                {
                    double nDiff = ((lQry * 5.0) - score) / (5.0 + 4.0);
                    double rDiff = nDiff / lQry;
                    if (nDiff < maxNDiff || rDiff < maxRDiff)
                        break;
                }
            }

            if (i != r.Count)
            {
                s[l] = DelMark();
                for (i = 0; i < r.Count; ++i)
                {
                    if (r[i].X == p.K[dir])
                        r[i] = DelMark();
                }
            }
        }

        int e;
        for (e = 0; e < s.Count; ++e)
        {
            if (!EdgeIsDel(s[e]))
                break;
        }

        if (e == s.Count)
            VDel(g, p);
    }

    private static void GPopOpen(Mag g, int minElen)
    {
        for (int i = 0; i < g.V.Count; ++i)
            VPopOpen(g, g.V[i], minElen);
        GMerge(g, false, 0);
    }

    private static void VTrimOpen(Mag g, MagV v, int trimLen, int trimDepth)
    {
        if (v.Nei[0].Count > 0 && v.Nei[1].Count > 0)
            return;
        if (v.Nei[0].Count == 0 && v.Nei[1].Count == 0 && v.Len < trimLen * 3)
        {
            VDel(g, v);
            return;
        }

        var tl = new int[2];
        for (int j = 0; j < 2; ++j)
        {
            var r = v.Nei[j ^ 1];
            int maxOvlp = 0;
            for (int i = 0; i < r.Count; ++i)
                maxOvlp = (ulong)maxOvlp > r[i].Y ? maxOvlp : (int)r[i].Y;
            tl[j] = v.Len - maxOvlp < trimLen ? v.Len - maxOvlp : trimLen;
        }

        if (v.Nei[0].Count == 0)
        {
            int i;
            for (i = 0; i < tl[0] && v.Cov[i] - 33 < trimDepth; ++i)
            {
            }

            tl[0] = i;
            v.Len -= i;
            Array.Copy(v.Seq, tl[0], v.Seq, 0, v.Len);
            Array.Copy(v.Cov, tl[0], v.Cov, 0, v.Len);
        }

        if (v.Nei[1].Count == 0)
        {
            int i;
            for (i = v.Len - 1; i >= v.Len - tl[1] && v.Cov[i] - 33 < trimDepth; --i)
            {
            }

            tl[1] = v.Len - 1 - i;
            v.Len -= tl[1];
        }
    }

    private static void GTrimOpen(Mag g, int trimLen, int trimDepth)
    {
        if (trimLen == 0)
            return;
        foreach (var v in g.V)
            VTrimOpen(g, v, trimLen, trimDepth);
    }
}
