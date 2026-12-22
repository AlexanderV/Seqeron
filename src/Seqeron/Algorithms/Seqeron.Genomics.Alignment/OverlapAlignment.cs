using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Gapped end-to-end <b>overlap</b> alignment (ends-free / "dovetail" alignment) of two nucleotide
/// sequences with affine gap costs (Gotoh 1982 three-state recurrence).
/// </summary>
/// <remarks>
/// <para>Two modes:</para>
/// <list type="bullet">
/// <item><see cref="OverlapMode.SuffixPrefix"/> — a suffix of sequence A is aligned to a prefix of sequence B:
/// the alignment starts in the first column of B at any row of A (free leading overhang of A) and ends in the
/// last row of A at any column of B (free trailing overhang of B). This is ABySS <c>alignOverlap</c>
/// (<c>Align/smith_waterman.cpp</c>, "alignment that is pinned at the end of seq_a and beginning of seq_b").</item>
/// <item><see cref="OverlapMode.AllEndsFree"/> — end gaps are free on all four sides: the alignment starts in the
/// first row or first column and ends in the last row or last column (EMBOSS <c>embAlignPathCalc</c> +
/// <c>embAlignWalkNWMatrix</c>, the alignment step of EMBOSS <c>merger</c>; Biopython
/// <c>PairwiseAligner(mode='global')</c> with all end-gap scores 0). It covers suffix/prefix, prefix/suffix and
/// containment overlaps.</item>
/// </list>
/// <para>A gap of length n costs <c>GapOpen + (n − 1)·GapExtend</c> (EMBOSS, ABySS and Biopython's
/// <c>open_gap_score</c>/<c>extend_gap_score</c> convention; both are negative scores here). The first aligned column is always a
/// residue/residue column (a leading gap is just a shorter overhang); the last row/column may be reached by a gap move
/// (ABySS and EMBOSS both allow it; see <c>requireTerminalPair</c> of <see cref="Align"/>).
/// Ties: a diagonal predecessor is preferred to a gap and a gap consuming B to one consuming A (EMBOSS compass order), and the longest overlap wins among equal scores.
/// Memory and time are O(|A|·|B|).</para>
/// </remarks>
public static class OverlapAlignment
{
    /// <summary>Kind of free end gaps.</summary>
    public enum OverlapMode
    {
        /// <summary>Suffix of A against prefix of B (ABySS <c>alignOverlap</c>).</summary>
        SuffixPrefix,

        /// <summary>Free end gaps on all four sides (EMBOSS <c>merger</c> alignment step).</summary>
        AllEndsFree,
    }

    /// <summary>Substitution score (case-insensitive residues) plus affine gap scores (negative numbers).</summary>
    /// <param name="Substitution">Score of aligning two residues.</param>
    /// <param name="GapOpen">Score of the first gap column of a gap (negative).</param>
    /// <param name="GapExtend">Score of every further gap column (negative).</param>
    public sealed record Scoring(Func<char, char, double> Substitution, double GapOpen, double GapExtend)
    {
        /// <summary>
        /// ABySS defaults (<c>Align/smith_waterman.cpp</c>: match 5, mismatch −4, gap open −12, gap extend −4);
        /// a pair "matches" when the bases are equal ignoring case, either is <c>N</c>, or one IUPAC code's base
        /// set contains the other's (<c>isMatch</c>).
        /// </summary>
        public static Scoring Abyss { get; } = new((a, b) => AreCompatible(a, b) ? 5 : -4, -12, -4);

        /// <summary>
        /// EMBOSS <c>EDNAFULL</c> (= NCBI NUC.4.4) substitution scores with the given gap scores
        /// (EMBOSS <c>merger</c> defaults are penalties 50 / 5, i.e. scores −50 / −5).
        /// </summary>
        public static Scoring EdnaFull(double gapOpen = -50, double gapExtend = -5)
            => new(EdnaFullScore, gapOpen, gapExtend);
    }

    /// <summary>Result of an overlap alignment.</summary>
    /// <param name="Score">Optimal alignment score.</param>
    /// <param name="AlignedA">Aligned region of A, gapped with <c>-</c>.</param>
    /// <param name="AlignedB">Aligned region of B, gapped with <c>-</c>.</param>
    /// <param name="StartA">0-based start of the aligned region in A.</param>
    /// <param name="EndA">0-based exclusive end of the aligned region in A.</param>
    /// <param name="StartB">0-based start of the aligned region in B.</param>
    /// <param name="EndB">0-based exclusive end of the aligned region in B.</param>
    /// <param name="Matches">Columns with two compatible bases (<see cref="AreCompatible"/>).</param>
    public sealed record Result(
        double Score, string AlignedA, string AlignedB,
        int StartA, int EndA, int StartB, int EndB, int Matches)
    {
        /// <summary>Number of alignment columns (the length of the aligned region incl. gap columns).</summary>
        public int Columns => AlignedA.Length;

        /// <summary>Fraction of columns that are matches (ABySS: <c>overlap_match / overlap_str.size()</c>).</summary>
        public double Identity => Columns == 0 ? 0 : (double)Matches / Columns;
    }

    private const double NegInf = double.NegativeInfinity;

    /// <summary>
    /// Aligns <paramref name="a"/> and <paramref name="b"/> end to end with free end gaps.
    /// Returns <c>null</c> when either sequence is empty.
    /// </summary>
    /// <param name="requireTerminalPair">Only for <see cref="OverlapMode.SuffixPrefix"/>: the last column must pair a base
    /// of A with a base of B (Biopython <c>PairwiseAligner</c> with the right end of A not free). Default false =
    /// ABySS <c>alignOverlap</c>, whose last row may be reached by a gap move.</param>
    /// <exception cref="ArgumentNullException">A sequence is null.</exception>
    /// <exception cref="ArgumentException">The DP matrix would exceed 2^31 cells.</exception>
    public static Result? Align(
        string a, string b, OverlapMode mode = OverlapMode.SuffixPrefix, Scoring? scoring = null,
        bool requireTerminalPair = false)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        scoring ??= Scoring.Abyss;
        int n = a.Length, m = b.Length;
        if (n == 0 || m == 0) return null;
        if ((long)(n + 1) * (m + 1) > int.MaxValue)
            throw new ArgumentException("Sequences too long for a full dynamic-programming matrix.");

        double open = scoring.GapOpen, ext = scoring.GapExtend;
        int w = m + 1;
        var M = new double[(n + 1) * w];
        var X = new double[(n + 1) * w]; // A[i-1] against a gap
        var Y = new double[(n + 1) * w]; // gap against B[j-1]
        Array.Fill(M, NegInf);
        Array.Fill(X, NegInf);
        Array.Fill(Y, NegInf);
        bool all = mode == OverlapMode.AllEndsFree;

        for (int i = 1; i <= n; i++)
        {
            for (int j = 1; j <= m; j++)
            {
                int c = i * w + j, d = (i - 1) * w + (j - 1);
                double best = Math.Max(M[d], Math.Max(X[d], Y[d]));
                bool free = j - 1 == 0 || (all && i - 1 == 0);
                if (free) best = 0;
                if (best > NegInf) M[c] = best + scoring.Substitution(a[i - 1], b[j - 1]);

                int u = (i - 1) * w + j; // above: consumes A
                X[c] = Math.Max(Math.Max(M[u], Y[u]) + open, X[u] + ext);
                int l = i * w + (j - 1); // left: consumes B
                Y[c] = Math.Max(Math.Max(M[l], X[l]) + open, Y[l] + ext);
            }
        }

        // End cell: last row (larger j wins ties, so the longest overlap), then — all-ends-free only —
        // the last column (strictly better only), as embAlignWalkNWMatrix.
        double bestScore = NegInf;
        int ei = n, ej = -1;
        for (int j = 1; j <= m; j++)
        {
            double s = all || !requireTerminalPair
                ? Math.Max(M[n * w + j], Math.Max(X[n * w + j], Y[n * w + j]))
                : M[n * w + j];
            if (s >= bestScore && s > NegInf) { bestScore = s; ej = j; }
        }

        if (all)
        {
            for (int i = 1; i <= n; i++)
            {
                double s = Math.Max(M[i * w + m], Math.Max(X[i * w + m], Y[i * w + m]));
                if (s > bestScore) { bestScore = s; ei = i; ej = m; }
            }
        }

        if (ej < 0) return null;

        // Traceback.
        int ci = ei, cj = ej;
        int state; // 0 M, 1 X, 2 Y
        {
            int c = ci * w + cj;
            if ((!all && requireTerminalPair) || (M[c] >= X[c] && M[c] >= Y[c])) state = 0;
            else state = Y[c] >= X[c] ? 2 : 1;
        }

        var ra = new StringBuilder();
        var rb = new StringBuilder();
        const double Eps = 1e-9;
        while (true)
        {
            int c = ci * w + cj;
            if (state == 0)
            {
                ra.Append(a[ci - 1]);
                rb.Append(b[cj - 1]);
                double prev = M[c] - scoring.Substitution(a[ci - 1], b[cj - 1]);
                int d = (ci - 1) * w + (cj - 1);
                ci--; cj--;
                if (ci == 0 || cj == 0) break; // border: the alignment starts here
                if (Math.Abs(M[d] - prev) < Eps) state = 0;
                else if (Math.Abs(Y[d] - prev) < Eps) state = 2;
                else if (Math.Abs(X[d] - prev) < Eps) state = 1;
                else break; // unreachable: only border cells start an alignment
            }
            else if (state == 1)
            {
                ra.Append(a[ci - 1]);
                rb.Append('-');
                int u = (ci - 1) * w + cj;
                double v = X[c];
                if (Math.Abs(v - (M[u] + open)) < Eps) state = 0;
                else if (Math.Abs(v - (Y[u] + open)) < Eps) state = 2;
                else state = 1;
                ci--;
            }
            else
            {
                ra.Append('-');
                rb.Append(b[cj - 1]);
                int l = ci * w + (cj - 1);
                double v = Y[c];
                if (Math.Abs(v - (M[l] + open)) < Eps) state = 0;
                else if (Math.Abs(v - (X[l] + open)) < Eps) state = 1;
                else state = 2;
                cj--;
            }
        }

        var ga = Reverse(ra);
        var gb = Reverse(rb);
        int matches = 0;
        for (int k = 0; k < ga.Length; k++)
            if (ga[k] != '-' && gb[k] != '-' && AreCompatible(ga[k], gb[k])) matches++;
        return new Result(bestScore, ga, gb, ci, ei, cj, ej, matches);
    }

    private static string Reverse(StringBuilder sb)
    {
        var arr = sb.ToString().ToCharArray();
        Array.Reverse(arr);
        return new string(arr);
    }

    /// <summary>IUPAC base set of a symbol as a bit mask A=1 C=2 G=4 T=8 (U = T); 0 for a non-IUPAC symbol. ASCII case folding only (U+017F, U+212A are not S/K).</summary>
    public static int IupacMask(char c) => SequenceCase.ToUpperAscii(c) switch
    {
        'A' => 1, 'C' => 2, 'G' => 4, 'T' or 'U' => 8,
        'R' => 5, 'Y' => 10, 'S' => 6, 'W' => 9, 'K' => 12, 'M' => 3,
        'B' => 14, 'D' => 13, 'H' => 11, 'V' => 7, 'N' => 15,
        _ => 0,
    };

    /// <summary>
    /// ABySS <c>isMatch</c>: equal ignoring case, or either is <c>N</c>, or one base's IUPAC set is a subset of
    /// the other's (<c>ambiguityIsSubset</c>).
    /// </summary>
    public static bool AreCompatible(char x, char y)
    {
        if (SequenceCase.ToUpperAscii(x) == SequenceCase.ToUpperAscii(y)) return true;
        int mx = IupacMask(x), my = IupacMask(y);
        if (mx == 0 || my == 0) return false;
        return (mx & my) == mx || (mx & my) == my;
    }

    // EMBOSS 6.6.0 data file EDNAFULL (Todd Lowe 12/10/92; = NCBI NUC.4.4).
    private const string EdnaFullLabels = "ATGCSWRYKMBVHDNU";

    private static readonly sbyte[,] EdnaFullTable =
    {
        {  5, -4, -4, -4, -4,  1,  1, -4, -4,  1, -4, -1, -1, -1, -2, -4 },
        { -4,  5, -4, -4, -4,  1, -4,  1,  1, -4, -1, -4, -1, -1, -2,  5 },
        { -4, -4,  5, -4,  1, -4,  1, -4,  1, -4, -1, -1, -4, -1, -2, -4 },
        { -4, -4, -4,  5,  1, -4, -4,  1, -4,  1, -1, -1, -1, -4, -2, -4 },
        { -4, -4,  1,  1, -1, -4, -2, -2, -2, -2, -1, -1, -3, -3, -1, -4 },
        {  1,  1, -4, -4, -4, -1, -2, -2, -2, -2, -3, -3, -1, -1, -1,  1 },
        {  1, -4,  1, -4, -2, -2, -1, -4, -2, -2, -3, -1, -3, -1, -1, -4 },
        { -4,  1, -4,  1, -2, -2, -4, -1, -2, -2, -1, -3, -1, -3, -1,  1 },
        { -4,  1,  1, -4, -2, -2, -2, -2, -1, -4, -1, -3, -3, -1, -1,  1 },
        {  1, -4, -4,  1, -2, -2, -2, -2, -4, -1, -3, -1, -1, -3, -1, -4 },
        { -4, -1, -1, -1, -1, -3, -3, -1, -1, -3, -1, -2, -2, -2, -1, -1 },
        { -1, -4, -1, -1, -1, -3, -1, -3, -3, -1, -2, -1, -2, -2, -1, -4 },
        { -1, -1, -4, -1, -3, -1, -3, -1, -3, -1, -2, -2, -1, -2, -1, -1 },
        { -1, -1, -1, -4, -3, -1, -1, -3, -1, -3, -2, -2, -2, -1, -1, -1 },
        { -2, -2, -2, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2 },
        { -4,  5, -4, -4, -4,  1, -4,  1,  1, -4, -1, -4, -1, -1, -2,  5 },
    };

    /// <summary>EDNAFULL score of two residues (case-insensitive; a symbol outside the matrix scores −4, the matrix minimum).</summary>
    internal static double EdnaFullScore(char x, char y)
    {
        int i = EdnaFullLabels.IndexOf(SequenceCase.ToUpperAscii(x));
        int j = EdnaFullLabels.IndexOf(SequenceCase.ToUpperAscii(y));
        return i < 0 || j < 0 ? -4 : EdnaFullTable[i, j];
    }

    /// <summary>
    /// Row/column labels of the EMBOSS 6.6.0 <c>EDNAFULL</c> data file in file order (<c>ATGCSWRYKMBVHDNU</c>,
    /// upper case). A residue outside this set is not a matrix symbol (EMBOSS <c>ajSeqcvtNewStr</c> code 0).
    /// </summary>
    public static string EdnaFullAlphabet => EdnaFullLabels;

    /// <summary>
    /// EMBOSS <c>EDNAFULL</c> (= NCBI NUC.4.4) integer score of two residues, case-insensitive (ASCII folding);
    /// a symbol outside <see cref="EdnaFullAlphabet"/> scores −4, the matrix minimum. Same values as the
    /// substitution of <see cref="Scoring.EdnaFull"/>.
    /// </summary>
    public static int EdnaFullMatrixScore(char x, char y) => (int)EdnaFullScore(x, y);
}
