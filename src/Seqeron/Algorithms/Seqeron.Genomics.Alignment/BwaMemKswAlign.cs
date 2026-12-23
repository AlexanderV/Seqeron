namespace Seqeron.Genomics.Alignment;

/// <summary>The <c>ksw.c</c> kernels of BWA 0.7.17 that SAM output needs: the global alignment with CIGAR (<c>ksw_global2</c>) and the striped local alignment with its second-best score and start (<c>ksw_align2</c>).</summary>
internal static class BwaMemKswAlign
{
    private const int MinusInf = -0x40000000;

    /// <summary><c>kswr_t</c>: score, end on target / query (inclusive), second-best score and its target end, start on target / query (-1 when not computed).</summary>
    internal readonly record struct KswResult(int Score, int TargetEnd, int QueryEnd, int SecondScore, int SecondTargetEnd, int TargetBegin, int QueryBegin);

    internal const int XByte = 0x10000, XStop = 0x20000, XSubo = 0x40000, XStart = 0x80000;

    /// <summary><c>ksw_global2</c> with back-tracking: CIGAR operations (0 = M, 1 = I, 2 = D) as (length, operation).</summary>
    internal static int Global(int qlen, ReadOnlySpan<byte> query, int tlen, ReadOnlySpan<byte> target, int m, sbyte[] mat,
        int oDel, int eDel, int oIns, int eIns, int w, List<(int Length, int Op)> cigar)
    {
        cigar.Clear();
        int oeDel = oDel + eDel, oeIns = oIns + eIns;
        int nCol = qlen < 2 * w + 1 ? qlen : 2 * w + 1;
        var z = new byte[(long)nCol * tlen];
        var h = new int[qlen + 1];
        var e = new int[qlen + 1];
        h[0] = 0;
        e[0] = MinusInf;
        int j;
        for (j = 1; j <= qlen && j <= w; ++j) { h[j] = -(oIns + eIns * j); e[j] = MinusInf; }
        for (; j <= qlen; ++j) h[j] = e[j] = MinusInf;
        for (int i = 0; i < tlen; ++i)
        {
            int f = MinusInf;
            int row = target[i] * m;
            int beg = i > w ? i - w : 0;
            int end = i + w + 1 < qlen ? i + w + 1 : qlen;
            int h1 = beg == 0 ? -(oDel + eDel * (i + 1)) : MinusInf;
            long zi = (long)i * nCol;
            for (j = beg; j < end; ++j)
            {
                int mv = h[j], ev = e[j];
                h[j] = h1;
                mv += mat[row + query[j]];
                int d = mv >= ev ? 0 : 1;
                int hv = mv >= ev ? mv : ev;
                d = hv >= f ? d : 2;
                hv = hv >= f ? hv : f;
                h1 = hv;
                int t = mv - oeDel;
                ev -= eDel;
                d |= ev > t ? 1 << 2 : 0;
                e[j] = ev > t ? ev : t;
                t = mv - oeIns;
                f -= eIns;
                d |= f > t ? 2 << 4 : 0;
                f = f > t ? f : t;
                z[zi + (j - beg)] = (byte)d;
            }

            h[end] = h1;
            e[end] = MinusInf;
        }

        int score = h[qlen];
        int which = 0, ti = tlen - 1;
        int k = (ti + w + 1 < qlen ? ti + w + 1 : qlen) - 1;
        while (ti >= 0 && k >= 0)
        {
            which = z[(long)ti * nCol + (k - (ti > w ? ti - w : 0))] >> (which << 1) & 3;
            if (which == 0) { Push(cigar, 0, 1); --ti; --k; }
            else if (which == 1) { Push(cigar, 2, 1); --ti; }
            else { Push(cigar, 1, 1); --k; }
        }

        if (ti >= 0) Push(cigar, 2, ti + 1);
        if (k >= 0) Push(cigar, 1, k + 1);
        cigar.Reverse();
        return score;

        static void Push(List<(int Length, int Op)> c, int op, int len)
        {
            if (c.Count == 0 || c[^1].Op != op) c.Add((len, op));
            else c[^1] = (c[^1].Length + len, op);
        }
    }

    /// <summary><c>ksw_align2</c> over the striped SSE2 kernels (<c>ksw_u8</c> with <see cref="XByte"/>, else <c>ksw_i16</c>), emulated lane by lane so that ties and the second-best score are those of <c>bwa</c>.</summary>
    internal static KswResult Align(ReadOnlySpan<byte> query, ReadOnlySpan<byte> target, int m, sbyte[] mat, int oDel, int eDel, int oIns, int eIns, int xtra)
    {
        bool isByte = (xtra & XByte) != 0;
        var r = Striped(isByte, query, target, m, mat, oDel, eDel, oIns, eIns, xtra);
        if ((xtra & XStart) == 0 || ((xtra & XSubo) != 0 && r.Score < (xtra & 0xffff))) return r;
        if (r.QueryEnd < 0 || r.TargetEnd < 0) return r;
        var rq = query[..(r.QueryEnd + 1)].ToArray();
        Array.Reverse(rq);
        var rt = target.ToArray();
        Array.Reverse(rt, 0, r.TargetEnd + 1);
        var rr = Striped(isByte, rq, rt, m, mat, oDel, eDel, oIns, eIns, XStop | r.Score);
        return r.Score == rr.Score ? r with { TargetBegin = r.TargetEnd - rr.TargetEnd, QueryBegin = r.QueryEnd - rr.QueryEnd } : r;
    }

    private static KswResult Striped(bool isByte, ReadOnlySpan<byte> query, ReadOnlySpan<byte> target, int m, sbyte[] mat, int oDel, int eDel, int oIns, int eIns, int xtra)
    {
        int p = isByte ? 16 : 8;
        int qlen = query.Length, tlen = target.Length;
        int slen = (qlen + p - 1) / p;
        int size = slen * p;
        int shift = 127, max = 0;
        for (int i = 0; i < m * m; ++i)
        {
            if (mat[i] < shift) shift = mat[i];
            if (mat[i] > max) max = mat[i];
        }

        shift = -shift;
        var qp = new int[m * size];
        for (int a = 0; a < m; ++a)
            for (int i = 0; i < slen; ++i)
                for (int l = 0; l < p; ++l)
                {
                    int k = i + l * slen;
                    qp[a * size + i * p + l] = k >= qlen ? 0 : mat[a * m + query[k]];
                }

        var h0 = new int[size];
        var h1 = new int[size];
        var e = new int[size];
        var hmax = new int[size];
        var h = new int[p];
        var f = new int[p];
        var rowMax = new int[p];
        var b = new List<(int Score, int End)>();
        int minsc = (xtra & XSubo) != 0 ? xtra & 0xffff : 0x10000;
        int endsc = (xtra & XStop) != 0 ? xtra & 0xffff : 0x10000;
        int oeDel = oDel + eDel, oeIns = oIns + eIns;
        int gmax = 0, te = -1;
        for (int i = 0; i < tlen && slen > 0; ++i)
        {
            Array.Clear(f);
            Array.Clear(rowMax);
            int s = target[i] * size;
            h[0] = 0;
            for (int l = 1; l < p; ++l) h[l] = h0[(slen - 1) * p + l - 1];
            for (int j = 0; j < slen; ++j)
            {
                for (int l = 0; l < p; ++l)
                {
                    int ix = j * p + l;
                    int v = h[l] + qp[s + ix];
                    if (isByte)
                    {
                        // adds_epu8 of the biased profile then subs_epu8 of the bias
                        v = Math.Min(v + shift, 255) - shift;
                        if (v < 0) v = 0;
                    }
                    else
                    {
                        v = Math.Clamp(v, short.MinValue, short.MaxValue);
                    }

                    int ev = e[ix];
                    if (ev > v) v = ev;
                    if (f[l] > v) v = f[l];
                    if (v > rowMax[l]) rowMax[l] = v;
                    h1[ix] = v;
                    ev = Math.Max(ev - eDel, 0);
                    int t = Math.Max(v - oeDel, 0);
                    e[ix] = Math.Max(ev, t);
                    int fv = Math.Max(f[l] - eIns, 0);
                    t = Math.Max(v - oeIns, 0);
                    f[l] = Math.Max(fv, t);
                    h[l] = h0[ix];
                }
            }

            bool done = false;
            for (int kk = 0; kk < 16 && !done; ++kk)
            {
                for (int l = p - 1; l > 0; --l) f[l] = f[l - 1];
                f[0] = 0;
                for (int j = 0; j < slen && !done; ++j)
                {
                    bool any = false;
                    for (int l = 0; l < p; ++l)
                    {
                        int ix = j * p + l;
                        int v = Math.Max(h1[ix], f[l]);
                        h1[ix] = v;
                        v = Math.Max(v - oeIns, 0);
                        f[l] = Math.Max(f[l] - eIns, 0);
                        if (f[l] > v) any = true;
                    }

                    if (!any) done = true;
                }
            }

            int imax = 0;
            for (int l = 0; l < p; ++l) if (rowMax[l] > imax) imax = rowMax[l];
            if (imax >= minsc)
            {
                if (b.Count == 0 || b[^1].End + 1 != i) b.Add((imax, i));
                else if (b[^1].Score < imax) b[^1] = (imax, i);
            }

            if (imax > gmax)
            {
                gmax = imax;
                te = i;
                Array.Copy(h1, hmax, size);
                if (isByte ? gmax + shift >= 255 || gmax >= endsc : gmax >= endsc) break;
            }

            (h0, h1) = (h1, h0);
        }

        int score = gmax;
        if (isByte && gmax + shift >= 255) score = 255;
        int qe = -1, score2 = -1, te2 = -1;
        if (!isByte || score != 255)
        {
            int best = -1;
            for (int i = 0; i < size; ++i)
            {
                int v = hmax[i];
                int pos = i / p + i % p * slen;
                if (v > best) { best = v; qe = pos; }
                else if (v == best && pos < qe) qe = pos;
            }

            if (b.Count > 0)
            {
                int d = (score + max - 1) / max;
                int low = te - d, high = te + d;
                foreach (var (sc, end) in b)
                    if ((end < low || end > high) && sc > score2) { score2 = sc; te2 = end; }
            }
        }

        return new KswResult(score, te, qe, score2, te2, -1, -1);
    }
}
