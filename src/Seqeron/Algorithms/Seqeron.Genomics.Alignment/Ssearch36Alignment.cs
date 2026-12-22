namespace Seqeron.Genomics.Alignment;

// The local alignment of ssearch36 for the report (B09 WP114g, row R15-14f): the forward pass that finds the end of the best local alignment, the backward pass that finds its start, the linear-space global alignment of the
// region between the two (the Myers-Miller divide and conquer of Webb Miller's NW_ALIGN), the check of the score of the alignment, and the recursive search for further local alignments left and right of the best one (nsw_malign,
// merge_ares_chains). Ported from the Apache-2.0 sources of FASTA 36.3.8i (wm_align.c, compacc2.c, dropgsw2.c do_walign); see THIRD-PARTY-NOTICES.md.

/// <summary>One local alignment of a query and a library sequence (the program's <c>a_res_str</c>).</summary>
internal sealed class Ssearch36Alignment
{
    /// <summary>The encoding of the alignment: 0 = a pair of residues, k &gt; 0 = k residues of the library sequence against gaps, k &lt; 0 = -k residues of the query against gaps.</summary>
    public List<int> Res { get; set; } = [];

    /// <summary>The number of alignment columns (<c>nres</c>); 0 when there is no alignment.</summary>
    public int NRes { get; set; }

    /// <summary>First aligned query residue (0-based), and one past the last (<c>min0</c>, <c>max0</c>).</summary>
    public int Min0 { get; set; }

    /// <summary>One past the last aligned query residue.</summary>
    public int Max0 { get; set; }

    /// <summary>First aligned library residue (0-based).</summary>
    public int Min1 { get; set; }

    /// <summary>One past the last aligned library residue.</summary>
    public int Max1 { get; set; }

    /// <summary>The Smith-Waterman score of the local alignment (<c>sw_score</c>).</summary>
    public int SwScore { get; set; }

    /// <summary>The score of the best local run of the alignment re-computed with the scoring table of the scan (<c>rst.score[0]</c> of the alignment).</summary>
    public int Score { get; set; }

    /// <summary>The next (lower scoring) alignment of the same library sequence.</summary>
    public Ssearch36Alignment? Next { get; set; }

    /// <summary>The index of the alignment in the chain (<c>index</c>).</summary>
    public int Index { get; set; }

    // ---- the statistics of the alignment display (the program's a_struct) ----
    public int NIdent { get; set; }
    public int NMismatch { get; set; }
    public int NPos { get; set; }
    public int NSim { get; set; }
    public int NGapQ { get; set; }
    public int NGapL { get; set; }

    /// <summary>The number of alignment columns the display counted (<c>lc</c>).</summary>
    public int Lc { get; set; }

    /// <summary>The encoded alignment of -m 9c / 9C / 9B and the BTAB formats (<c>aln_code</c>).</summary>
    public string Code { get; set; } = string.Empty;
}

internal static class Ssearch36Aligner
{
    private const int MinLocalLength = 33;   // defs.h MIN_LOCAL_LEN

    /// <summary>The scoring of one comparison: the query, the tables and the gap costs (positive: a gap of k residues costs <c>Open + k * Extend</c>).</summary>
    internal sealed class Scoring
    {
        public required int[] Query { get; init; }
        public required int[,] Table { get; init; }
        public required int[,] CheckTable { get; init; }
        public required int Open { get; init; }
        public required int Extend { get; init; }
    }

    /// <summary>do_walign: the best local alignment and, when its score exceeds the threshold, the further local alignments left and right of it (<c>nsw_malign</c>).</summary>
    public static Ssearch36Alignment Align(Scoring s, int[] library, int repeatThreshold, bool repeats) => Align(s, library, library.Length, repeatThreshold, repeats);

    /// <summary>
    /// do_walign of a sequence in the chain buffer: <paramref name="buffer"/> holds the bytes from the start of the sequence on; the alignment reads them up to the first NUL (<c>sw_walign</c> loops <c>while (*aa1p)</c>), and the length
    /// <paramref name="n1"/> of the sequence is used for the parts left and right of the best alignment. A sequence that the next one has overwritten is longer or shorter than its length.
    /// </summary>
    public static Ssearch36Alignment Align(Scoring s, int[] buffer, int n1, int repeatThreshold, bool repeats)
    {
        var chain = Malign(s, buffer, n1, repeatThreshold, new Ssearch36Alignment(), repeats);
        int index = 0;
        for (var a = chain; a is not null; a = a.Next)
            a.Index = index++;
        return chain;
    }

    // sw_walign: forward pass (end), backward pass (start), then the global alignment of the region
    private static int SwWalign(Scoring s, int[] aa1, Ssearch36Alignment res)
    {
        int n0 = s.Query.Length, n1 = StringLength(aa1);
        int q = s.Open, r = s.Extend, qr = q + r;
        var ssH = new int[n0 + 1];
        var ssE = new int[n0 + 1];
        for (int j = 0; j < n0; j++)
        {
            ssH[j] = 0;
            ssE[j] = -q;
        }

        int score = 0, bi = 0, bj = 0;
        for (int i = 0; i < n1; i++)
        {
            int c = aa1[i];
            int h = 0, p = 0, f = -q, e;
            for (int j = 0; j < n0; j++)
            {
                h -= qr;
                f -= r;
                if (h > f)
                    f = h;
                h = ssH[j] - qr;
                e = ssE[j] - r;
                if (h > e)
                    e = h;
                h = p + s.Table[s.Query[j], c];
                if (h < 0)
                    h = 0;
                if (h < f)
                    h = f;
                if (h < e)
                    h = e;
                p = ssH[j];
                ssH[j] = h;
                ssE[j] = e;
                if (h > score)
                {
                    score = h;
                    bi = i;
                    bj = j;
                }
            }
        }

        if (score <= 0)
            return 0;

        int cost = 0, bk = 0, bl = 0;
        for (int j = bj; j >= 0; j--)
        {
            ssH[j] = -1;
            ssE[j] = -1;
        }

        bool found = false;
        for (int i = bi; i >= 0 && !found; i--)
        {
            int h = -1, f = -1;
            int p = i == bi ? 0 : -1;
            for (int j = bj; j >= 0; j--)
            {
                f = Math.Max(f, h - q) - r;
                ssE[j] = Math.Max(ssE[j], ssH[j] - q) - r;
                h = Math.Max(Math.Max(ssE[j], f), p + s.Table[s.Query[j], aa1[i]]);
                p = ssH[j];
                ssH[j] = h;
                if (h > cost)
                {
                    cost = h;
                    bk = i;
                    bl = j;
                    if (cost >= score)
                    {
                        found = true;
                        break;
                    }
                }
            }
        }

        res.Max0 = bj + 1;
        res.Min0 = bl;
        res.Max1 = bi + 1;
        res.Min1 = bk;
        var ops = new List<int>();
        int nc = NwAlign(s, bl, aa1, bk - 1, bj - bl + 1, bi - bk + 1, ops);
        res.Res = ops;
        res.NRes = nc;
        return score;
    }

    // nsw_malign
    // the length of the NUL terminated string the alignment reads
    private static int StringLength(int[] aa1)
    {
        for (int i = 0; i < aa1.Length; i++)
        {
            if (aa1[i] < 0)
                return i;
        }

        return aa1.Length;
    }

    private static Ssearch36Alignment Malign(Scoring s, int[] aa1, int n1, int threshold, Ssearch36Alignment cur, bool repeats)
    {
        int n0 = s.Query.Length;
        int minAlen = Math.Min(MinLocalLength, n0);
        int maxSub = -1;
        cur.Next = null;
        cur.SwScore = SwWalign(s, aa1, cur);
        CheckScore(s.CheckTable, s.Query, cur.Min0, aa1, cur.Min1 - 1, cur.Max0 - cur.Min0, cur.Max1 - cur.Min1, cur.Res, s.Open, s.Extend, out _, out int rstScore);
        cur.Score = rstScore;
        if (!repeats || cur.Score <= threshold)
            return cur;

        Ssearch36Alignment? left = null, right = null;
        if (cur.Min1 >= minAlen)
        {
            var part = aa1[..cur.Min1];
            left = Malign(s, part, part.Length, threshold, new Ssearch36Alignment(), repeats);
            if (left.Score > threshold)
                maxSub = left.Score;
            else
                left = null;
        }

        if (n1 - cur.Max1 >= minAlen)
        {
            var part = aa1[cur.Max1..n1];
            right = Malign(s, part, part.Length, threshold, new Ssearch36Alignment(), repeats);
            if (right.Score > threshold)
            {
                for (var a = right; a is not null; a = a.Next)
                {
                    a.Min1 += cur.Max1;
                    a.Max1 += cur.Max1;
                }

                if (right.Score >= maxSub)
                    maxSub = right.Score;
            }
            else
            {
                right = null;
            }
        }

        if (maxSub <= threshold)
            return cur;

        cur = Merge(cur, left);
        cur = Merge(cur, right);
        return cur;
    }

    // merge_ares_chains: merges two chains sorted by score (descending), keeping the order of the program
    private static Ssearch36Alignment Merge(Ssearch36Alignment cur, Ssearch36Alignment? tmp)
    {
        if (tmp is null)
            return cur;
        Ssearch36Alignment max, maxNext, prevNext, alt;
        if (cur.Score >= tmp.Score)
        {
            max = maxNext = prevNext = cur;
            alt = tmp;
        }
        else
        {
            max = maxNext = prevNext = tmp;
            alt = cur;
        }

        Ssearch36Alignment? mn = maxNext;
        Ssearch36Alignment? al = alt;
        while (mn is not null && al is not null)
        {
            while (mn is not null && mn.Score >= al.Score)
            {
                prevNext = mn;
                mn = mn.Next;
            }

            if (mn is null)
                break;
            prevNext.Next = al;
            al = mn;
            mn = prevNext.Next;
        }

        if (mn is null)
            prevNext.Next = al;
        return max;
    }

    // ---- the global alignment of the region (Myers and Miller, linear space) ----

    private sealed class NwState(Scoring s, int[] b)
    {
        public int[] fH = [], fE = [], rH = [], rE = [];
        public List<int> S = null!;
        public int Last;
        public int Q = s.Open, R = s.Extend;
        public int[] B = b;
        public Scoring Sc = s;
    }

    private static int NwAlign(Scoring s, int iw, int[] aa1, int bOff, int m, int n, List<int> ops)
    {
        var st = new NwState(s, aa1)
        {
            S = ops,
            fH = new int[n + 2],
            fE = new int[n + 2],
            rH = new int[n + 2],
            rE = new int[n + 2],
        };
        int c = Nw(st, iw, bOff, m, n, -s.Open, -s.Open);
        int ck = CheckScore(s.Table, s.Query, iw, aa1, bOff, m, n, ops, s.Open, s.Extend, out int nc, out _);
        _ = c;
        _ = ck;
        return nc;
    }

    private static int Gap(NwState st, int k) => k <= 0 ? 0 : st.Q + st.R * k;

    private static void Del(NwState st, int k)
    {
        if (st.Last < 0)
        {
            st.S[^1] -= k;
            st.Last = st.S[^1];
        }
        else
        {
            st.Last = -k;
            st.S.Add(-k);
        }
    }

    private static void Ins(NwState st, int k)
    {
        if (st.Last > 0)
        {
            st.S[^1] += k;
            st.Last = st.S[^1];
        }
        else
        {
            st.Last = k;
            st.S.Add(k);
        }
    }

    // nw_align; the arrays are indexed from 0 (the program's f_ss[0] .. f_ss[N]); B[j] of the program is aa1[bOff + j]
    private static int Nw(NwState st, int iw, int bOff, int m, int n, int tb, int te)
    {
        var table = st.Sc.Table;
        var query = st.Sc.Query;
        var aa1 = st.B;
        int q = st.Q, r = st.R, qr = q + r;
        int c, e, d, sv, t;

        if (n <= 0)
        {
            if (m > 0)
                Del(st, m);
            return -Gap(st, m);
        }

        if (m <= 1)
        {
            if (m <= 0)
            {
                Ins(st, n);
                return -Gap(st, n);
            }

            if (tb < te)
                tb = te;
            int midc1 = (tb - r) - Gap(st, n);
            int midj1 = 0;
            for (int j = 1; j <= n; j++)
            {
                c = -Gap(st, j - 1) + table[query[iw], aa1[bOff + j]] - Gap(st, n - j);
                if (c > midc1)
                {
                    midc1 = c;
                    midj1 = j;
                }
            }

            if (midj1 == 0)
            {
                Del(st, 1);
                Ins(st, n);
            }
            else
            {
                if (midj1 > 1)
                    Ins(st, midj1 - 1);
                st.Last = 0;
                st.S.Add(0);
                if (midj1 < n)
                    Ins(st, n - midj1);
            }

            return midc1;
        }

        int midi = m / 2;
        var fH = st.fH;
        var fE = st.fE;
        var rH = st.rH;
        var rE = st.rE;
        fH[0] = 0;
        fE[0] = t = -q;
        for (int j = 1; j <= n; j++)
        {
            fH[j] = t = t - r;
            fE[j] = t - q;
        }

        t = tb;
        for (int i = 1; i <= midi; i++)
        {
            sv = fH[0];
            fH[0] = c = t = t - r;
            e = t - q;
            int wa = query[iw + i - 1];
            for (int j = 1; j <= n; j++)
            {
                if ((c = c - qr) > (e = e - r))
                    e = c;
                if ((c = fH[j] - qr) > (d = fE[j] - r))
                    d = c;
                c = sv + table[wa, aa1[bOff + j]];
                if (e > c)
                    c = e;
                if (d > c)
                    c = d;
                sv = fH[j];
                fH[j] = c;
                fE[j] = d;
            }
        }

        fE[0] = fH[0];
        rH[n] = 0;
        t = -q;
        for (int j = n - 1; j >= 0; j--)
        {
            rH[j] = t = t - r;
            rE[j] = t - q;
        }

        t = te;
        for (int i = m - 1; i >= midi; i--)
        {
            sv = rH[n];
            rH[n] = c = t = t - r;
            e = t - q;
            int wa = query[iw + i];
            for (int j = n - 1; j >= 0; j--)
            {
                if ((c = c - qr) > (e = e - r))
                    e = c;
                if ((c = rH[j] - qr) > (d = rE[j] - r))
                    d = c;
                c = sv + table[wa, aa1[bOff + j + 1]];
                if (e > c)
                    c = e;
                if (d > c)
                    c = d;
                sv = rH[j];
                rH[j] = c;
                rE[j] = d;
            }
        }

        rE[n] = rH[n];
        int midc = fH[0] + rH[0];
        int midj = 0;
        int type = 1;
        for (int j = 0; j <= n; j++)
        {
            if ((c = fH[j] + rH[j]) >= midc && (c > midc || (fH[j] != fE[j] && rH[j] == rE[j])))
            {
                midc = c;
                midj = j;
            }
        }

        for (int j = n; j >= 0; j--)
        {
            if ((c = fE[j] + rE[j] + q) > midc)
            {
                midc = c;
                midj = j;
                type = 2;
            }
        }

        if (type == 1)
        {
            Nw(st, iw, bOff, midi, midj, tb, -q);
            Nw(st, iw + midi, bOff + midj, m - midi, n - midj, -q, te);
        }
        else
        {
            Nw(st, iw, bOff, midi - 1, midj, tb, 0);
            Del(st, 2);
            Nw(st, iw + midi + 1, bOff + midj, m - midi - 1, n - midj, 0, te);
        }

        return midc;
    }

    // CHECK_SCORE: the score of an alignment encoding, the number of columns and the best local run (the score the program reports as the local score)
    private static int CheckScore(int[,] w, int[] query, int iw, int[] aa1, int bOff, int m, int n, List<int> ops, int g, int h, out int nc, out int swScore)
    {
        int i = 0, j = 0, score = 0, lScore = 0, mxLScore = 0, k = 0;
        nc = 0;
        while (i < m || j < n)
        {
            int op = k < ops.Count ? ops[k] : 0;
            k++;
            if (op == 0)
            {
                int itmp = w[query[iw + i], aa1[bOff + ++j]];
                score += itmp;
                i++;
                nc++;
                lScore += itmp;
                if (lScore < 0)
                    lScore = 0;
                if (lScore > mxLScore)
                    mxLScore = lScore;
            }
            else if (op > 0)
            {
                score -= g + op * h;
                j += op;
                nc += op;
                lScore -= g + op * h;
                if (lScore < 0)
                    lScore = 0;
            }
            else
            {
                score -= g - op * h;
                i -= op;
                nc -= op;
                lScore -= g - op * h;
                if (lScore < 0)
                    lScore = 0;
            }
        }

        swScore = mxLScore;
        return score;
    }
}
