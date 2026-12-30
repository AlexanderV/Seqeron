namespace Seqeron.Genomics.Alignment;

/// <summary>Local protein alignment (Smith-Waterman-Gotoh) under BLOSUM62 with BLAST-style affine gap costs.</summary>
/// <param name="Score">Raw alignment score.</param>
/// <param name="QueryStart">0-based inclusive start in the query (-1 when no positive-scoring region exists).</param>
/// <param name="QueryEnd">0-based inclusive end in the query.</param>
/// <param name="SubjectStart">0-based inclusive start in the subject.</param>
/// <param name="SubjectEnd">0-based inclusive end in the subject.</param>
/// <param name="Identities">Identical aligned residue pairs.</param>
/// <param name="Positives">Aligned residue pairs with a positive BLOSUM62 score.</param>
/// <param name="Columns">Alignment columns including gap columns.</param>
public readonly record struct ProteinAlignment(
    int Score, int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd,
    int Identities, int Positives, int Columns)
{
    /// <summary>Identical columns / alignment columns (BLAST "Identities").</summary>
    public double Identity => Columns == 0 ? 0 : Identities / (double)Columns;
}

/// <summary>
/// Local protein aligner with the NCBI BLOSUM62 matrix (the matrix of <c>blast_stat.c</c>/<c>BLOSUM62</c> data,
/// residue order <c>ARNDCQEGHILKMFPSTWYVBZX*</c>) and BLAST's affine gap model: a gap of length k costs
/// <c>gapOpen + k·gapExtend</c> (BLAST "existence 11, extension 1" = 12 for one residue). Used by
/// the translated protein marker search; statistics are in <see cref="BlastStatistics"/>.
/// </summary>
public static class ProteinAligner
{
    /// <summary>BLAST+ default gap existence cost for BLOSUM62 (blastp/tblastn).</summary>
    public const int DefaultGapOpen = 11;

    /// <summary>BLAST+ default gap extension cost for BLOSUM62.</summary>
    public const int DefaultGapExtend = 1;

    /// <summary>Residue order of the matrix (NCBI): the first 20 are the standard amino acids.</summary>
    public const string Labels = "ARNDCQEGHILKMFPSTWYVBZX*";

    private static readonly sbyte[,] Blosum62 =
    {
        {  4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0, -2, -1,  0, -4 },
        { -1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1,  0, -1, -4 },
        { -2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3,  3,  0, -1, -4 },
        { -2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3,  4,  1, -1, -4 },
        {  0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2, -4 },
        { -1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2,  0,  3, -1, -4 },
        { -1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4 },
        {  0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1, -2, -1, -4 },
        { -2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3,  0,  0, -1, -4 },
        { -1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -3, -3, -1, -4 },
        { -1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -4, -3, -1, -4 },
        { -1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2,  0,  1, -1, -4 },
        { -1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -3, -1, -1, -4 },
        { -2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -3, -3, -1, -4 },
        { -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -2, -1, -2, -4 },
        {  1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2,  0,  0,  0, -4 },
        {  0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0, -1, -1,  0, -4 },
        { -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -4, -3, -2, -4 },
        { -2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -3, -2, -1, -4 },
        {  0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -3, -2, -1, -4 },
        { -2, -1,  3,  4, -3,  0,  1, -1,  0, -3, -4,  0, -3, -3, -2,  0, -1, -4, -3, -3,  4,  1, -1, -4 },
        { -1,  0,  0,  1, -3,  3,  4, -2,  0, -3, -3,  1, -1, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4 },
        {  0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2,  0,  0, -2, -1, -1, -1, -1, -1, -4 },
        { -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,  1 },
    };

    private static readonly int[] Index = BuildIndex();

    private static int[] BuildIndex()
    {
        var idx = new int[128];
        Array.Fill(idx, 22); // anything else reads as X
        for (int i = 0; i < Labels.Length; i++)
        {
            idx[Labels[i]] = i;
            idx[SequenceCase.ToLowerAscii(Labels[i])] = i;
        }
        return idx;
    }

    private static int Code(char c) => c < 128 ? Index[c] : 22;

    /// <summary>BLOSUM62 score of two residues (unknown letters read as X, stop = '*').</summary>
    public static int Score(char a, char b) => Blosum62[Code(a), Code(b)];

    /// <summary>
    /// Best local alignment of <paramref name="query"/> and <paramref name="subject"/> (BLOSUM62, gap of length k
    /// costs <paramref name="gapOpen"/> + k·<paramref name="gapExtend"/>).
    /// </summary>
    /// <exception cref="ArgumentNullException">A sequence is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A gap cost is negative.</exception>
    public static ProteinAlignment LocalAlignAffine(
        string query, string subject, int gapOpen = DefaultGapOpen, int gapExtend = DefaultGapExtend)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(subject);
        var q = new byte[query.Length];
        var s = new byte[subject.Length];
        for (int i = 0; i < q.Length; i++) q[i] = (byte)Code(query[i]);
        for (int j = 0; j < s.Length; j++) s[j] = (byte)Code(subject[j]);
        return LocalAlignAffine(query, subject, q, s, Matrix, gapOpen, gapExtend);
    }

    private static readonly int[,] Matrix = Widen(Blosum62);

    private static int[,] Widen(sbyte[,] table)
    {
        var r = new int[table.GetLength(0), table.GetLength(1)];
        for (int i = 0; i < r.GetLength(0); i++)
            for (int j = 0; j < r.GetLength(1); j++)
                r[i, j] = table[i, j];
        return r;
    }

    // The aligner over residue codes q / s of the given substitution matrix (also used with the BLAST+ table).
    internal static ProteinAlignment LocalAlignAffine(string query, string subject, byte[] q, byte[] s, int[,] matrix,
        int gapOpen = DefaultGapOpen, int gapExtend = DefaultGapExtend, Func<byte, byte, bool>? isPositive = null)
    {
        if (gapOpen < 0) throw new ArgumentOutOfRangeException(nameof(gapOpen), gapOpen, "Gap costs are non-negative.");
        if (gapExtend < 0) throw new ArgumentOutOfRangeException(nameof(gapExtend), gapExtend, "Gap costs are non-negative.");

        int m = query.Length, n = subject.Length;
        if (m == 0 || n == 0)
            return new ProteinAlignment(0, -1, -1, -1, -1, 0, 0, 0);

        const int NegInf = int.MinValue / 4;
        int w = n + 1;
        var h = new int[(m + 1) * w];
        var e = new int[(m + 1) * w]; // gap in the query (consumes subject)
        var f = new int[(m + 1) * w]; // gap in the subject (consumes query)
        Array.Fill(e, NegInf);
        Array.Fill(f, NegInf);
        int best = 0, bi = -1, bj = -1;
        for (int i = 1; i <= m; i++)
        {
            for (int j = 1; j <= n; j++)
            {
                int ij = i * w + j;
                e[ij] = Math.Max(h[ij - 1] - gapOpen - gapExtend, e[ij - 1] - gapExtend);
                f[ij] = Math.Max(h[ij - w] - gapOpen - gapExtend, f[ij - w] - gapExtend);
                int v = Math.Max(0, h[ij - w - 1] + matrix[q[i - 1], s[j - 1]]);
                v = Math.Max(v, Math.Max(e[ij], f[ij]));
                h[ij] = v;
                if (v > best) { best = v; bi = i; bj = j; }
            }
        }
        if (best == 0)
            return new ProteinAlignment(0, -1, -1, -1, -1, 0, 0, 0);

        // Traceback from the (first) maximum cell to the first cell with score 0.
        int ci = bi, cj = bj, state = 0; // 0 = H, 1 = E, 2 = F
        int identities = 0, positives = 0, columns = 0;
        int qEnd = bi - 1, sEnd = bj - 1, qStart = bi - 1, sStart = bj - 1;
        while (ci > 0 && cj > 0)
        {
            int ij = ci * w + cj;
            if (state == 0)
            {
                int v = h[ij];
                if (v == 0) break;
                int diag = h[ij - w - 1] + matrix[q[ci - 1], s[cj - 1]];
                if (v == diag)
                {
                    columns++;
                    if (SequenceCase.ToUpperAscii(query[ci - 1]) == SequenceCase.ToUpperAscii(subject[cj - 1])) identities++;
                    if (isPositive?.Invoke(q[ci - 1], s[cj - 1]) ?? matrix[q[ci - 1], s[cj - 1]] > 0) positives++;
                    qStart = ci - 1; sStart = cj - 1;
                    ci--; cj--;
                }
                else if (v == e[ij]) state = 1;
                else state = 2;
            }
            else if (state == 1)
            {
                columns++;
                bool opened = e[ij] == h[ij - 1] - gapOpen - gapExtend;
                cj--;
                if (opened) state = 0;
            }
            else
            {
                columns++;
                bool opened = f[ij] == h[ij - w] - gapOpen - gapExtend;
                ci--;
                if (opened) state = 0;
            }
        }
        return new ProteinAlignment(best, qStart, qEnd, sStart, sEnd, identities, positives, columns);
    }
}
