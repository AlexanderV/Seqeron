// Port of parasail 2.6 scalar nw/sg/sw *_scan, *_stats_scan, *_trace_scan, nw_banded and sw_blocked (BSD-style licence, THIRD-PARTY-NOTICES.md).
#pragma warning disable S3358, S4143 // the control flow follows the C kernels of parasail
namespace Seqeron.Genomics.Alignment;

internal static partial class ParasailKernels
{
    /// <summary>
    /// The scalar prefix-scan programs (<c>parasail_nw_scan</c>, <c>nw_stats_scan</c>, <c>nw_trace_scan</c> and their sw / sg forms): the reference is the outer loop, and ties and traceback flags follow these
    /// functions, which differ from the row-wise ones of <see cref="ParasailAligner"/>.
    /// </summary>
    private static ParasailRaw ScalarScan(ParasailProblem p, bool statistics, bool traced)
    {
        int n1 = p.N1, n2 = p.N2, open = p.Open, gap = p.Gap;
        bool sw = p.Local, sg = p.SemiGlobal;
        var (s1Beg, s1End, s2Beg, s2End) = p.Ends;
        var r = ParasailRaw.Create(p, statistics);
        byte[]? trace = traced ? new byte[checked(n1 * n2)] : null;

        // h[i + 1] is query row i; h[0] the row above the query.
        var h = new int[n1 + 1];
        var ht = new int[n1 + 1];
        var e = new int[n1];
        var upper = new bool[n1];
        int[] hm = new int[n1 + 1], hs = new int[n1 + 1], hl = new int[n1 + 1];
        int[] htm = new int[n1 + 1], hts = new int[n1 + 1], htl = new int[n1 + 1];
        int[] em = new int[n1], es = new int[n1], el = new int[n1];
        for (int i = 0; i < n1; i++)
        {
            h[i + 1] = sw || (sg && s1Beg) ? 0 : unchecked(-open - i * gap);
            e[i] = NegInf32;
        }

        int score = NegInf32;
        r.EndQuery = n1;
        r.EndReference = n2;

        for (int j = 0; j < n2; j++)
        {
            int ft = NegInf32, ftm = 0, fts = 0, ftl = 0;
            for (int i = 0; i < n1; i++)
            {
                int eOpen = unchecked(h[i + 1] - open), eExt = unchecked(e[i] - gap);
                if (eOpen > eExt)
                {
                    e[i] = eOpen;
                    em[i] = hm[i + 1];
                    es[i] = hs[i + 1];
                    el[i] = hl[i + 1];
                }
                else
                {
                    e[i] = eExt;
                }

                el[i]++;
                if (traced)
                    trace![i * n2 + j] = (byte)(eOpen > eExt ? ParasailTraceBits.DiagE : ParasailTraceBits.InsE);
            }

            int boundary = sw || (sg && s2Beg) ? 0 : unchecked(-open - j * gap);
            int code = p.S2[j];
            for (int i = 0; i < n1; i++)
            {
                int value = p.Sub(i, code);
                int diagonal = unchecked(h[i] + value);
                upper[i] = e[i] > diagonal;
                if (!upper[i])
                {
                    ht[i + 1] = diagonal;
                    htm[i + 1] = hm[i] + (i < p.S1.Length && p.S1[i] == code ? 1 : 0);
                    hts[i + 1] = hs[i] + (value > 0 ? 1 : 0);
                    htl[i + 1] = hl[i] + 1;
                }
                else
                {
                    ht[i + 1] = e[i];
                    htm[i + 1] = em[i];
                    hts[i + 1] = es[i];
                    htl[i + 1] = el[i];
                }
            }

            ht[0] = boundary;
            for (int i = 0; i < n1; i++)
            {
                int fExt = unchecked(ft - gap);
                ft = ht[i] >= fExt ? ht[i] : fExt;
                int fOpen = unchecked(ft - open);
                bool opened = h[i] > fExt;
                if (opened)
                {
                    ftm = hm[i];
                    fts = hs[i];
                    ftl = hl[i];
                }

                ftl++;
                int bits = opened ? ParasailTraceBits.DiagF : ParasailTraceBits.DelF;

                // h[i] (the row above, this column) has been read: row i can now be written
                if (ht[i + 1] > fOpen)
                {
                    h[i + 1] = ht[i + 1];
                    hm[i + 1] = htm[i + 1];
                    hs[i + 1] = hts[i + 1];
                    hl[i + 1] = htl[i + 1];
                    bits |= upper[i] ? ParasailTraceBits.Ins : ParasailTraceBits.Diag;
                }
                else
                {
                    h[i + 1] = fOpen;
                    bool fromHt = ht[i + 1] == fOpen && !upper[i];
                    hm[i + 1] = fromHt ? htm[i + 1] : ftm;
                    hs[i + 1] = fromHt ? hts[i + 1] : fts;
                    hl[i + 1] = fromHt ? htl[i + 1] : ftl;
                    bits |= fromHt ? ParasailTraceBits.Diag : ParasailTraceBits.Del;
                }

                if (traced)
                    trace![i * n2 + j] |= (byte)bits;
                if (sw && h[i + 1] <= 0)
                {
                    h[i + 1] = 0;
                    hm[i + 1] = hs[i + 1] = hl[i + 1] = 0;
                    if (traced)
                        trace![i * n2 + j] &= (byte)ParasailTraceBits.ZeroMask;
                }

                if (r.ScoreTable is not null)
                {
                    r.ScoreTable[i * n2 + j] = h[i + 1];
                    if (statistics)
                    {
                        r.MatchTable![i * n2 + j] = hm[i + 1];
                        r.SimilarTable![i * n2 + j] = hs[i + 1];
                        r.LengthTable![i * n2 + j] = hl[i + 1];
                    }
                }

                if (sw && h[i + 1] > score)
                {
                    score = h[i + 1];
                    r.EndQuery = i;
                    r.EndReference = j;
                    r.Matches = hm[i + 1];
                    r.Similar = hs[i + 1];
                    r.Length = hl[i + 1];
                }
            }

            h[0] = boundary;
            if (r.ScoreRow is not null)
            {
                r.ScoreRow[j] = h[n1];
                if (statistics)
                {
                    r.MatchRow![j] = hm[n1];
                    r.SimilarRow![j] = hs[n1];
                    r.LengthRow![j] = hl[n1];
                }

                if (j == n2 - 1)
                {
                    Array.Copy(h, 1, r.ScoreColumn!, 0, n1);
                    if (statistics)
                    {
                        Array.Copy(hm, 1, r.MatchColumn!, 0, n1);
                        Array.Copy(hs, 1, r.SimilarColumn!, 0, n1);
                        Array.Copy(hl, 1, r.LengthColumn!, 0, n1);
                    }
                }
            }

            if (sg && s2End && h[n1] > score)
                Take(n1 - 1, j);
        }

        if (sg && s1End)
        {
            for (int i = 0; i < n1; i++)
            {
                if (h[i + 1] > score || (s2End && h[i + 1] == score && r.EndReference == n2 - 1 && i < r.EndQuery))
                    Take(i, n2 - 1);
            }
        }

        if (!sw && (!sg || (!s1End && !s2End)))
            Take(n1 - 1, n2 - 1);

        r.Score = score;
        r.Trace = trace;
        return r;

        void Take(int i, int j)
        {
            score = h[i + 1];
            r.EndQuery = i;
            r.EndReference = j;
            r.Matches = hm[i + 1];
            r.Similar = hs[i + 1];
            r.Length = hl[i + 1];
        }
    }

    /// <summary>
    /// <c>parasail_nw_banded</c>: the global score over the diagonals within <paramref name="width"/> of the band of the two lengths; the table is zero outside the band. parasail leaves the arrays of its
    /// <c>_rowcol</c> form unset; here they are the last row and column of that table.
    /// </summary>
    internal static ParasailRaw Banded(ParasailProblem p, int width)
    {
        int n1 = p.N1, n2 = p.N2, open = p.Open, gap = p.Gap;
        var r = ParasailRaw.Create(p, false);
        int low = n1 > n2 ? n2 - n1 - width : n1 - n2 - width;
        int columnLength = checked(width - low + 1);
        int columnOffset = n1 > n2 ? -width : low;
        var h = new int[columnLength + 2];
        var e = new int[columnLength + 2];

        // h[at + 1] is band slot at; slots -1 and columnLength are the sentinels.
        int[]? table = p.Table || p.RowCol ? r.ScoreTable ?? new int[checked(n1 * n2)] : null;
        for (int i = -columnOffset + 1, j = 0; i < columnLength; i++, j++)
        {
            h[i + 1] = unchecked(-open - j * gap);
            e[i + 1] = NegInf32;
        }

        h[-columnOffset] = -open;
        e[-columnOffset] = NegInf32;
        h[-columnOffset + 1] = 0;
        e[-columnOffset + 1] = NegInf32;
        h[0] = e[0] = NegInf32;
        h[columnLength + 1] = e[columnLength + 1] = NegInf32;

        for (int j = 0; j < n2; j++)
        {
            int f = NegInf32;
            if (columnOffset < 0)
                h[-columnOffset] = unchecked(-open - j * gap);
            int code = p.S2[j];
            for (int i = 0; i < columnLength; i++)
            {
                int position = columnOffset + i;
                if (position < 0 || position >= n1)
                    continue;
                int diagonal = unchecked(h[i + 1] + p.Sub(position, code));
                e[i + 1] = Math.Max(unchecked(h[i + 2] - open), unchecked(e[i + 2] - gap));
                f = Math.Max(unchecked(h[i] - open), unchecked(f - gap));
                h[i + 1] = Math.Max(Math.Max(e[i + 1], f), diagonal);
                if (table is not null)
                    table[position * n2 + j] = h[i + 1];
            }

            columnOffset++;
        }

        r.Score = n1 > n2 ? h[-low + 1] : h[width + 1];
        r.EndQuery = n1 - 1;
        r.EndReference = n2 - 1;
        if (p.RowCol)
        {
            for (int j = 0; j < n2; j++)
                r.ScoreRow![j] = table![(n1 - 1) * n2 + j];
            for (int i = 0; i < n1; i++)
                r.ScoreColumn![i] = table![i * n2 + n2 - 1];
        }

        return r;
    }

    /// <summary>
    /// <c>parasail_sw_blocked_sse41_128_16</c> / <c>_32</c> as written: its query profile reads only the first column of the matrix, so the reference letters do not change the result; end coordinates are not set.
    /// </summary>
    internal static ParasailRaw Blocked(ParasailProblem p, int bits)
    {
        int lanes = bits == 16 ? 8 : 4;
        int n1 = p.N1, n2 = p.N2;
        Lane type = Lane.Of(bits);
        long Wrap(long v) => type.Truncate(v);
        long open = Wrap(p.Open), gap = Wrap(p.Gap);
        int segments = (n1 + lanes - 1) / lanes, rows = segments * lanes;
        var r = ParasailRaw.Create(p, false);
        if (p.Table)
            r.ScoreTable = new int[checked(rows * n2)];
        if (p.RowCol)
            r.ScoreColumn = new int[rows];

        var profile = new long[rows];
        for (int i = 0; i < n1; i++)
            profile[i] = Wrap(p.Matrix.Values[p.Matrix.Size * p.S1[i]]);
        var h = new long[rows];
        var e = new long[rows];
        Array.Fill(e, Wrap(-p.Open));
        var max = new long[lanes];
        var vh = new long[lanes];
        var vf = new long[lanes];
        var shifted = new long[lanes];
        for (int j = 0; j < n2; j++)
        {
            long x = 0;
            Array.Fill(vf, type.Min / 2); // NEG_INF_16 / NEG_INF_32
            for (int i = 0; i < segments; i++)
            {
                int at = i * lanes;
                long carried = h[at + lanes - 1];
                for (int s = lanes - 1; s > 0; s--)
                    vh[s] = h[at + s - 1];
                vh[0] = x;
                x = carried;
                for (int s = 0; s < lanes; s++)
                {
                    vh[s] = Wrap(vh[s] + profile[at + s]);
                    vh[s] = Math.Max(Math.Max(vh[s], e[at + s]), 0);
                }

                long top = vf[lanes - 1];
                for (int s = lanes - 1; s > 0; s--)
                    vf[s] = Wrap(vh[s - 1] - open);
                vf[0] = Wrap(top - open);
                if (AnyPositive(vf))
                {
                    vf.CopyTo(shifted, 0);
                    while (AnyPositive(shifted))
                    {
                        for (int s = lanes - 1; s > 0; s--)
                            shifted[s] = Wrap(shifted[s - 1] - gap);
                        shifted[0] = Wrap(-gap);
                        for (int s = 0; s < lanes; s++)
                            vf[s] = Math.Max(vf[s], shifted[s]);
                    }

                    for (int s = 0; s < lanes; s++)
                    {
                        vh[s] = Math.Max(vh[s], vf[s]);
                        vf[s] = Math.Max(vh[s], Wrap(Wrap(vf[s] + open) - gap));
                    }
                }
                else
                {
                    vh.CopyTo(vf, 0);
                }

                for (int s = 0; s < lanes; s++)
                {
                    h[at + s] = vh[s];
                    if (r.ScoreTable is not null)
                        r.ScoreTable[(at + s) * n2 + j] = unchecked((int)vh[s]);
                    max[s] = Math.Max(max[s], vh[s]);
                    e[at + s] = Math.Max(Wrap(e[at + s] - gap), Wrap(vh[s] - open));
                }
            }

            if (r.ScoreRow is not null)
            {
                // parasail reads 16-bit units also from the 32-bit vectors: the row value is unit 7 - n1 % lanes of the last segment
                r.ScoreRow[j] = Unit((segments - 1) * lanes, 7 - n1 % lanes);
            }
        }

        if (r.ScoreColumn is not null)
        {
            // ... and the column holds the first `lanes` units of each segment (the two halves of lanes 0 and 1 of a 32-bit vector)
            for (int i = 0; i < rows; i++)
                r.ScoreColumn[i] = Unit(i / lanes * lanes, i % lanes);
        }

        long score = bits == 16 ? short.MinValue : int.MinValue;
        foreach (long v in max)
            score = Math.Max(score, v);
        r.Score = unchecked((int)score);
        return r;

        int Unit(int segment, int unit) => bits == 16 ? unchecked((int)h[segment + unit]) : unchecked((short)(h[segment + unit / 2] >> (16 * (unit % 2))));

        static bool AnyPositive(long[] v)
        {
            foreach (long x in v)
            {
                if (x > 0)
                    return true;
            }

            return false;
        }
    }
}
