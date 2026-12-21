namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The dynamic-programming kernels of BWA 0.7.17 <c>ksw.c</c> that <c>bwa mem</c> single-end alignment (<c>mem_align1_core</c>) uses: the banded seed extension with Z-drop (<c>ksw_extend2</c>), the banded
/// global alignment score (<c>ksw_global2</c> without back-tracking, as <c>mem_patch_reg</c> calls it through <c>bwa_gen_cigar2</c>) and the local alignment score (<c>ksw_align2</c> / <c>ksw_u8</c> / <c>ksw_i16</c>; the
/// SSE2 striped implementation computes the exact Smith-Waterman maximum, so a scalar DP gives the same score).
/// Sources read as text: lh3/bwa tag v0.7.17 <c>ksw.c</c>, <c>ksw.h</c>.
/// </summary>
internal static class BwaMemKsw
{
    private const int MinusInf = -0x40000000;

    /// <summary>The 5x5 scoring matrix of <c>bwa_fill_scmat</c>: match <paramref name="a"/>, mismatch -<paramref name="b"/>, any pair with an ambiguous base -1.</summary>
    internal static sbyte[] FillScoreMatrix(int a, int b)
    {
        var mat = new sbyte[25];
        int k = 0;
        for (int i = 0; i < 4; i++)
        {
            for (int j = 0; j < 4; j++) mat[k++] = (sbyte)(i == j ? a : -b);
            mat[k++] = -1;
        }

        for (int j = 0; j < 5; j++) mat[k++] = -1;
        return mat;
    }

    /// <summary>Result of <see cref="Extend"/>.</summary>
    internal readonly record struct ExtendResult(int Score, int QueryEnd, int TargetEnd, int GlobalTargetEnd, int GlobalScore, int MaxOffset);

    /// <summary><c>ksw_extend2</c>: seed extension in one direction; <paramref name="h0"/> is the score of the seed (must be positive).</summary>
    internal static ExtendResult Extend(
        int qlen, ReadOnlySpan<byte> query, int tlen, ReadOnlySpan<byte> target, int m, sbyte[] mat,
        int oDel, int eDel, int oIns, int eIns, int w, int endBonus, int zdrop, int h0)
    {
        if (h0 <= 0) throw new ArgumentOutOfRangeException(nameof(h0), "assert(h0 > 0)");
        int oeDel = oDel + eDel, oeIns = oIns + eIns;
        var qp = new sbyte[qlen * m];
        var eh = new (int H, int E)[qlen + 1];
        int idx = 0;
        for (int k = 0; k < m; k++)
            for (int j = 0; j < qlen; j++) qp[idx++] = mat[k * m + query[j]];
        eh[0].H = h0;
        eh[1].H = h0 > oeIns ? h0 - oeIns : 0;
        for (int j = 2; j <= qlen && eh[j - 1].H > eIns; ++j) eh[j].H = eh[j - 1].H - eIns;
        int max = 0;
        for (int i = 0; i < m * m; i++) max = max > mat[i] ? max : mat[i];
        int maxIns = (int)((double)(qlen * max + endBonus - oIns) / eIns + 1.0);
        maxIns = maxIns > 1 ? maxIns : 1;
        w = w < maxIns ? w : maxIns;
        int maxDel = (int)((double)(qlen * max + endBonus - oDel) / eDel + 1.0);
        maxDel = maxDel > 1 ? maxDel : 1;
        w = w < maxDel ? w : maxDel;
        max = h0;
        int maxI = -1, maxJ = -1, maxIe = -1, gscore = -1, maxOff = 0;
        int beg = 0, end = qlen;
        for (int i = 0; i < tlen; ++i)
        {
            int t, f = 0, h1, mm = 0, mj = -1;
            int qOff = target[i] * qlen;
            if (beg < i - w) beg = i - w;
            if (end > i + w + 1) end = i + w + 1;
            if (end > qlen) end = qlen;
            if (beg == 0)
            {
                h1 = h0 - (oDel + eDel * (i + 1));
                if (h1 < 0) h1 = 0;
            }
            else
            {
                h1 = 0;
            }

            int j;
            for (j = beg; j < end; ++j)
            {
                int M = eh[j].H, e = eh[j].E;
                eh[j].H = h1;
                M = M != 0 ? M + qp[qOff + j] : 0;
                int h = M > e ? M : e;
                h = h > f ? h : f;
                h1 = h;
                mj = mm > h ? mj : j;
                mm = mm > h ? mm : h;
                t = M - oeDel;
                t = t > 0 ? t : 0;
                e -= eDel;
                e = e > t ? e : t;
                eh[j].E = e;
                t = M - oeIns;
                t = t > 0 ? t : 0;
                f -= eIns;
                f = f > t ? f : t;
            }

            eh[end].H = h1;
            eh[end].E = 0;
            if (j == qlen)
            {
                maxIe = gscore > h1 ? maxIe : i;
                gscore = gscore > h1 ? gscore : h1;
            }

            if (mm == 0) break;
            if (mm > max)
            {
                max = mm; maxI = i; maxJ = mj;
                maxOff = maxOff > Math.Abs(mj - i) ? maxOff : Math.Abs(mj - i);
            }
            else if (zdrop > 0)
            {
                if (i - maxI > mj - maxJ)
                {
                    if (max - mm - ((i - maxI) - (mj - maxJ)) * eDel > zdrop) break;
                }
                else
                {
                    if (max - mm - ((mj - maxJ) - (i - maxI)) * eIns > zdrop) break;
                }
            }

            j = beg;
            while (j < end && eh[j].H == 0 && eh[j].E == 0) ++j;
            beg = j;
            j = end;
            while (j >= beg && eh[j].H == 0 && eh[j].E == 0) --j;
            end = j + 2 < qlen ? j + 2 : qlen;
        }

        return new ExtendResult(max, maxJ + 1, maxI + 1, maxIe + 1, gscore, maxOff);
    }

    /// <summary><c>ksw_global2</c> without the CIGAR (<c>n_cigar_ == NULL</c>): the banded global alignment score of the whole query against the whole target.</summary>
    internal static int GlobalScore(int qlen, ReadOnlySpan<byte> query, int tlen, ReadOnlySpan<byte> target, int m, sbyte[] mat, int oDel, int eDel, int oIns, int eIns, int w)
    {
        int oeDel = oDel + eDel, oeIns = oIns + eIns;
        var qp = new sbyte[qlen * m];
        var eh = new (int H, int E)[qlen + 1];
        int idx = 0;
        for (int k = 0; k < m; k++)
            for (int j = 0; j < qlen; j++) qp[idx++] = mat[k * m + query[j]];
        eh[0].H = 0; eh[0].E = MinusInf;
        int jj;
        for (jj = 1; jj <= qlen && jj <= w; ++jj) { eh[jj].H = -(oIns + eIns * jj); eh[jj].E = MinusInf; }
        for (; jj <= qlen; ++jj) { eh[jj].H = MinusInf; eh[jj].E = MinusInf; }
        for (int i = 0; i < tlen; ++i)
        {
            int f = MinusInf, h1, t;
            int qOff = target[i] * qlen;
            int beg = i > w ? i - w : 0;
            int end = i + w + 1 < qlen ? i + w + 1 : qlen;
            h1 = beg == 0 ? -(oDel + eDel * (i + 1)) : MinusInf;
            for (int j = beg; j < end; ++j)
            {
                int mval = eh[j].H, e = eh[j].E;
                eh[j].H = h1;
                mval += qp[qOff + j];
                int h = mval >= e ? mval : e;
                h = h >= f ? h : f;
                h1 = h;
                t = mval - oeDel;
                e -= eDel;
                e = e > t ? e : t;
                eh[j].E = e;
                t = mval - oeIns;
                f -= eIns;
                f = f > t ? f : t;
            }

            eh[end].H = h1;
            eh[end].E = MinusInf;
        }

        return eh[qlen].H;
    }

    /// <summary><c>ksw_align2</c> score: the best local alignment score of the query against the target (affine gaps, separate deletion / insertion costs, no band).</summary>
    internal static int LocalScore(int qlen, ReadOnlySpan<byte> query, int tlen, ReadOnlySpan<byte> target, int m, sbyte[] mat, int oDel, int eDel, int oIns, int eIns)
    {
        int oeDel = oDel + eDel, oeIns = oIns + eIns;
        var h = new int[qlen + 1];
        var e = new int[qlen + 1];
        int best = 0;
        for (int i = 0; i < tlen; i++)
        {
            int diag = 0, f = 0, hLeft = 0;
            int row = target[i] * m;
            for (int j = 1; j <= qlen; j++)
            {
                int hUp = h[j];
                int ev = Math.Max(Math.Max(hUp - oeDel, e[j] - eDel), 0);
                int fv = Math.Max(Math.Max(hLeft - oeIns, f - eIns), 0);
                int hv = Math.Max(Math.Max(diag + mat[row + query[j - 1]], ev), Math.Max(fv, 0));
                diag = hUp;
                e[j] = ev;
                f = fv;
                h[j] = hv;
                hLeft = hv;
                if (hv > best) best = hv;
            }
        }

        return best;
    }
}
