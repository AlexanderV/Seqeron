using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Result of <see cref="SequenceAssembler.SgaStdAlnGlobal"/>: the alignment SGA's <c>aln_stdaln(seq1, seq2, &amp;aln_param_blast, 1, 1)</c> returns, reduced to what
/// <c>SGSmoothingVisitor::visit</c> reads from it (<c>outm</c>, the CIGAR).
/// </summary>
/// <param name="Score">Alignment score (<c>aa-&gt;score</c>).</param>
/// <param name="Cigar">CIGAR as SGA writes it: run length + <c>M</c>/<c>I</c>/<c>D</c> (<c>"MID"[op]</c>; <c>I</c> = gap in the first sequence, <c>D</c> = gap in the second).</param>
/// <param name="Columns">Alignment columns (<c>strlen(outm)</c> = <c>matchLen</c> in SGA).</param>
/// <param name="Differences">Columns whose <c>outm</c> is a blank: mismatches and gap columns (<c>totalDiff</c>).</param>
/// <param name="GapLength">Sum of all I and D run lengths (<c>gapLength</c>).</param>
/// <param name="MaxGapLength"><c>maxGapLength</c> as SGA computes it: the running cumulative gap length is compared with the maximum after every I/D run, so it equals the total.</param>
/// <param name="AlignedFirst">First sequence with <c>-</c> for insertions (<c>out1</c>).</param>
/// <param name="AlignedSecond">Second sequence with <c>-</c> for deletions (<c>out2</c>).</param>
public sealed record SgaStdAlnResult(int Score, string Cigar, int Columns, int Differences, int GapLength, int MaxGapLength, string AlignedFirst, string AlignedSecond);

public static partial class SequenceAssembler
{
    #region SGA aln_stdaln (Heng Li's stdaln.c): banded global alignment with the BLAST DNA parameters

    // stdaln.c aln_param_blast = { gap_open 5, gap_ext 2, gap_end 2, aln_sm_blast, row 5, band_width 50 }; aln_nt4_table folds A,G,C,T (either case) to 0..3 and every other byte to 4.
    private const int StdAlnGapOpen = 5, StdAlnGapExt = 2, StdAlnGapEnd = 2, StdAlnRow = 5, StdAlnBand = 50, StdAlnMinorInf = -1073741823;
    private const byte FromM = 0, FromI = 1, FromD = 2;

    private static readonly int[] StdAlnBlastMatrix =
    {
        1, -3, -3, -3, -2,
        -3, 1, -3, -3, -2,
        -3, -3, 1, -3, -2,
        -3, -3, -3, 1, -2,
        -2, -2, -2, -2, -2,
    };

    private static int StdAlnNt4(char c) => c switch { 'A' or 'a' => 0, 'G' or 'g' => 1, 'C' or 'c' => 2, 'T' or 't' => 3, _ => 4 };

    /// <summary>
    /// <c>aln_stdaln(seq1, seq2, &amp;aln_param_blast, ALN_TYPE_GLOBAL, 1)</c> of SGA's bundled <c>Thirdparty/stdaln.c</c> (Heng Li, MIT; <c>aln_global_core</c>: banded affine-gap global alignment, band 50 around the
    /// diagonal widened by the length difference, gap open 5 / extension 2 / end 2, match +1, mismatch -3, N -2; ties broken exactly as the <c>set_M</c>/<c>set_I</c>/<c>set_D</c> macros do: M before I before D,
    /// opening a gap only when strictly better; backtrace from the end cell preferring M, then I, then D). This is the alignment <c>SGSmoothingVisitor</c> aligns the interior strings of two bubble walks with, so
    /// the alignment columns and the CIGAR it logs in <c>-variants.fa</c> are the ones SGA prints. Both sequences must be non-empty (SGA handles an empty interior before calling it).
    /// </summary>
    public static SgaStdAlnResult SgaStdAlnGlobal(string seq1, string seq2)
    {
        ArgumentNullException.ThrowIfNull(seq1);
        ArgumentNullException.ThrowIfNull(seq2);
        if (seq1.Length == 0 || seq2.Length == 0)
            throw new ArgumentException("aln_stdaln needs two non-empty sequences (SGSmoothingVisitor treats an empty interior separately).");

        int len1 = seq1.Length, len2 = seq2.Length;
        var s1 = new int[len1 + 1];
        var s2 = new int[len2 + 1];
        for (int i = 1; i <= len1; i++) s1[i] = StdAlnNt4(seq1[i - 1]);
        for (int j = 1; j <= len2; j++) s2[j] = StdAlnNt4(seq2[j - 1]);

        int b = StdAlnBand, gapOpen = StdAlnGapOpen, gapExt = StdAlnGapExt, gapEnd = StdAlnGapEnd;
        int b1, b2;
        if (len1 > len2) { b1 = len1 - len2 + b; b2 = b; }
        else { b1 = b; b2 = len2 - len1 + b; }
        if (b1 > len1) b1 = len1;
        if (b2 > len2) b2 = len2;

        int width = b1 + b2 <= len1 ? b1 + b2 + 1 : len1 + 1;
        // dpcell[j][i - rowBase(j)] — stdaln shifts the row pointer by j - b2 for j > b2 (only the band is stored)
        var mt = new byte[len2 + 1][];
        var it = new byte[len2 + 1][];
        var dt = new byte[len2 + 1][];
        for (int j = 0; j <= len2; j++)
        {
            mt[j] = new byte[width];
            it[j] = new byte[width];
            dt[j] = new byte[width];
        }

        int Base(int j) => j > b2 ? j - b2 : 0;

        var curM = new int[len1 + 1]; var curI = new int[len1 + 1]; var curD = new int[len1 + 1];
        var lastM = new int[len1 + 1]; var lastI = new int[len1 + 1]; var lastD = new int[len1 + 1];

        void SetInf(int[] m, int[] ii, int[] d, int idx) { m[idx] = ii[idx] = d[idx] = StdAlnMinorInf; }

        // set_M(s->M, q, last + p, sc)
        void SetM(int j, int i, int p, int sc)
        {
            int pm = lastM[p], pi = lastI[p], pd = lastD[p];
            byte t; int v;
            if (pm >= pi)
            {
                if (pm >= pd) { v = pm + sc; t = FromM; } else { v = pd + sc; t = FromD; }
            }
            else
            {
                if (pi > pd) { v = pi + sc; t = FromI; } else { v = pd + sc; t = FromD; }
            }

            curM[i] = v;
            mt[j][i - Base(j)] = t;
        }

        // set_I / set_end_I against the previous row's cell p (same column)
        void SetI(int j, int i, int p, bool end)
        {
            int ext = end && gapEnd >= 0 ? gapEnd : gapExt;
            if (lastM[p] - gapOpen > lastI[p]) { it[j][i - Base(j)] = FromM; curI[i] = lastM[p] - gapOpen - ext; }
            else { it[j][i - Base(j)] = FromI; curI[i] = lastI[p] - ext; }
        }

        // set_D / set_end_D against the current row's left cell p = i - 1
        void SetD(int j, int i, bool end)
        {
            int ext = end && gapEnd >= 0 ? gapEnd : gapExt;
            int p = i - 1;
            if (curM[p] - gapOpen > curD[p]) { dt[j][i - Base(j)] = FromM; curD[i] = curM[p] - gapOpen - ext; }
            else { dt[j][i - Base(j)] = FromD; curD[i] = curD[p] - ext; }
        }

        void Swap()
        {
            (curM, lastM) = (lastM, curM);
            (curI, lastI) = (lastI, curI);
            (curD, lastD) = (lastD, curD);
        }

        int Mat(int j, int i) => StdAlnBlastMatrix[s2[j] * StdAlnRow + s1[i]];

        // first row
        SetInf(curM, curI, curD, 0); curM[0] = 0;
        for (int i = 1; i < b1; i++)
        {
            SetInf(curM, curI, curD, i);
            SetD(0, i, true);
        }

        Swap();

        int jj;
        // part 1
        int tmpEnd = b2 < len2 ? b2 : len2 - 1;
        for (jj = 1; jj <= tmpEnd; jj++)
        {
            SetInf(curM, curI, curD, 0);
            SetI(jj, 0, 0, true);
            int end = jj + b1 <= len1 + 1 ? jj + b1 - 1 : len1;
            int i;
            for (i = 1; i != end; i++)
            {
                SetM(jj, i, i - 1, Mat(jj, i));
                SetI(jj, i, i, false);
                SetD(jj, i, false);
            }

            SetM(jj, i, i - 1, Mat(jj, i));
            SetD(jj, i, false);
            if (jj + b1 - 1 > len1) SetI(jj, i, i, true); else curI[i] = StdAlnMinorInf;
            Swap();
        }

        // last row of part 1 (uses set_end_D)
        if (jj == len2 && b2 != len2 - 1)
        {
            SetInf(curM, curI, curD, 0);
            SetI(jj, 0, 0, true);
            int end = jj + b1 <= len1 + 1 ? jj + b1 - 1 : len1;
            int i;
            for (i = 1; i != end; i++)
            {
                SetM(jj, i, i - 1, Mat(jj, i));
                SetI(jj, i, i, false);
                SetD(jj, i, true);
            }

            SetM(jj, i, i - 1, Mat(jj, i));
            SetD(jj, i, true);
            if (jj + b1 - 1 > len1) SetI(jj, i, i, true); else curI[i] = StdAlnMinorInf;
            Swap();
            jj++;
        }

        // part 2
        for (; jj <= len2 - b2 + 1; jj++)
        {
            SetInf(curM, curI, curD, jj - b2);
            int end = jj + b1 - 1;
            int i;
            for (i = jj - b2 + 1; i != end; i++)
            {
                SetM(jj, i, i - 1, Mat(jj, i));
                SetI(jj, i, i, false);
                SetD(jj, i, false);
            }

            SetM(jj, i, i - 1, Mat(jj, i));
            SetD(jj, i, false);
            curI[i] = StdAlnMinorInf;
            Swap();
        }

        // part 3
        for (; jj < len2; jj++)
        {
            SetInf(curM, curI, curD, jj - b2);
            int i;
            for (i = jj - b2 + 1; i < len1; i++)
            {
                SetM(jj, i, i - 1, Mat(jj, i));
                SetI(jj, i, i, false);
                SetD(jj, i, false);
            }

            SetM(jj, i, len1 - 1, Mat(jj, i));
            SetI(jj, i, i, true);
            SetD(jj, i, false);
            Swap();
        }

        // last row
        if (jj == len2)
        {
            SetInf(curM, curI, curD, jj - b2);
            int i;
            for (i = jj - b2 + 1; i < len1; i++)
            {
                SetM(jj, i, i - 1, Mat(jj, i));
                SetI(jj, i, i, false);
                SetD(jj, i, true);
            }

            SetM(jj, i, len1 - 1, Mat(jj, i));
            SetI(jj, i, i, true);
            SetD(jj, i, true);
            Swap();
        }

        // backtrace from (len1, len2); the final Swap left the last computed row in last*
        int pi2 = len1, pj = len2;
        int max = lastM[len1];
        byte type = mt[pj][pi2 - Base(pj)], ctype = FromM;
        if (lastI[len1] > max) { max = lastI[len1]; type = it[pj][pi2 - Base(pj)]; ctype = FromI; }
        if (lastD[len1] > max) { max = lastD[len1]; type = dt[pj][pi2 - Base(pj)]; ctype = FromD; }

        var pathType = new List<byte> { ctype };
        var pathI = new List<int> { pi2 };
        var pathJ = new List<int> { pj };
        do
        {
            switch (ctype)
            {
                case FromM: pi2--; pj--; break;
                case FromI: pj--; break;
                case FromD: pi2--; break;
            }

            ctype = type;
            switch (type)
            {
                case FromM: type = mt[pj][pi2 - Base(pj)]; break;
                case FromI: type = it[pj][pi2 - Base(pj)]; break;
                case FromD: type = dt[pj][pi2 - Base(pj)]; break;
            }

            pathType.Add(ctype); pathI.Add(pi2); pathJ.Add(pj);
        }
        while (pi2 != 0 || pj != 0);
        int pathLen = pathType.Count - 1; // the entry at (0, 0) is not part of the path

        var out1 = new StringBuilder(pathLen);
        var out2 = new StringBuilder(pathLen);
        int diff = 0;
        for (int p = pathLen - 1; p >= 0; p--)
        {
            switch (pathType[p])
            {
                case FromM:
                    out1.Append(seq1[pathI[p] - 1]); out2.Append(seq2[pathJ[p] - 1]);
                    if (!(s1[pathI[p]] == s2[pathJ[p]] && s1[pathI[p]] != StdAlnRow)) diff++;
                    break;
                case FromI: out1.Append('-'); out2.Append(seq2[pathJ[p] - 1]); diff++; break;
                case FromD: out1.Append(seq1[pathI[p] - 1]); out2.Append('-'); diff++; break;
            }
        }

        // aln_path2cigar32: runs of the path read from its last entry to its first
        var cigar = new StringBuilder();
        int gapLength = 0, maxGapLength = 0;
        byte last = pathType[pathLen - 1];
        int run = 1;
        for (int p = pathLen - 2; p >= -1; p--)
        {
            if (p >= 0 && pathType[p] == last) { run++; continue; }
            if (last != FromM)
            {
                gapLength += run;
                if (gapLength > maxGapLength) maxGapLength = gapLength;
            }

            cigar.Append(run.ToString(CultureInfo.InvariantCulture)).Append("MID"[last]);
            if (p >= 0) { last = pathType[p]; run = 1; }
        }

        return new SgaStdAlnResult(max, cigar.ToString(), pathLen, diff, gapLength, maxGapLength, out1.ToString(), out2.ToString());
    }

    #endregion
}
