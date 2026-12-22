using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The nucleotide scoring of <c>ssearch36 -n</c> (FASTA 36.3.8i, Apache-2.0; B09 WP114e2, row R15-14d2): the residue codes of the program (<c>nascii</c>: A C G T U R Y M W S K D H V B N X, with the reader rules), the
/// default <c>+5/-4</c> matrix, the matrices of <c>-r MATCH/MISMATCH</c> (<c>mk_n_pam</c>), of a matrix file (<c>initpam</c>) and of a protein matrix name read as a nucleotide matrix (<c>init_pam2</c> reads the first 16 rows), the
/// extension by <c>init_pamx</c> (code 17, the program's <c>X</c>, scores <c>pam_xm</c> against everything; the asymmetric RNA matrix of <c>-U</c>) and the reverse complement. The default table is MEASURED, not copied:
/// <c>scripts/alignment/extract_fasta_nt_matrix.py</c> runs the installed program for every pair of residues inside a flank of matching residues (own generated inputs).
/// </summary>
internal static class FastaNucleotideScoring
{
    /// <summary>The residue symbols in the order of the program's codes 1 .. 17 (<c>npam_sq</c> without the leading NUL).</summary>
    internal const string Symbols = "ACGTURYMWSKDHVBNX";

    /// <summary>The internal code of <c>X</c> / the slot that <c>init_pamx</c> fills with <c>pam_xm</c> (<c>nsq</c> = <c>nnt</c> = 17).</summary>
    internal const int XCode = 17;

    // the 17 x 17 table of the default (+5/-4) matrix as the program answers (rows / columns in Symbols order); the first 16 rows are the 1-D matrix npam
    private const string DefaultTable = """
           A  C  G  T  U  R  Y  M  W  S  K  D  H  V  B  N  X
        A   5  -4  -4  -4  -4   2  -1   2   2  -1  -1   1   1   1  -2  -1  -1
        C  -4   5  -4  -4  -4  -1   2   2  -1   2  -1  -2   1   1   1  -1  -1
        G  -4  -4   5  -4  -4   2  -1  -1  -1   2   2   1  -2   1   1  -1  -1
        T  -4  -4  -4   5   5  -1   2  -1   2  -1   2   1   1  -2   1  -1  -1
        U  -4  -4  -4   5   5  -1   2  -1   2  -1   2   1   1  -2   1  -1  -1
        R   2  -1   2  -1  -1   2  -2  -1   1   1   1   1  -1   1  -1  -1  -1
        Y  -1   2  -1   2   2  -2   2  -1   1   1   1  -1   1  -1   1  -1  -1
        M   2   2  -1  -1  -1  -1  -1   2   1   1  -1  -1   1   1  -1  -1  -1
        W   2  -1  -1   2   2   1   1   1   2  -1   1   1   1  -1  -1  -1  -1
        S  -1   2   2  -1  -1   1   1   1  -1   2   1  -1  -1   1   1  -1  -1
        K  -1  -1   2   2   2   1   1  -1   1   1   2   1  -1  -1   1  -1  -1
        D   1  -2   1   1   1   1  -1  -1   1  -1   1   1  -1  -1  -1  -1  -1
        H   1   1  -2   1   1  -1   1   1   1  -1  -1  -1   1  -1  -1  -1  -1
        V   1   1   1  -2  -2   1  -1   1  -1   1  -1  -1  -1   1  -1  -1  -1
        B  -2   1   1   1   1  -1   1  -1  -1   1   1  -1  -1  -1   1  -1  -1
        N  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1
        X  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1  -1
        """;

    // the code of an input character (the program's nascii and the reader of sequences); 0 = skipped, -1 = ends the sequence
    internal static int CodeOf(char c)
    {
        switch (c)
        {
            case '*':
            case ';':
            case '>':
                return -1;
            case '-':
                return 16;
            case 'P':
            case 'p':
                return 6;
            case 'Q':
            case 'q':
                return 7;
        }

        int ix = Symbols.IndexOf(char.ToUpperInvariant(c), StringComparison.Ordinal);
        return ix < 0 || c > 127 ? 0 : ix + 1;
    }

    /// <summary>The residue codes of a sequence text as the program reads it: characters that are no residue are skipped, <c>*</c>, <c>;</c> and <c>&gt;</c> end the sequence.</summary>
    internal static int[] Encode(string text)
    {
        var codes = new List<int>(text.Length);
        foreach (char c in text)
        {
            int code = CodeOf(c);
            if (code < 0)
                break;
            if (code > 0)
                codes.Add(code);
        }

        return [.. codes];
    }

    // gc_nt: the complement of every code; the program's table (c_nt) is filled for the codes 1 .. 16 only, so the complement of X (code 17) is 0
    private static readonly int[] Complement = [0, 4, 3, 2, 1, 1, 7, 6, 11, 9, 10, 8, 13, 12, 15, 14, 16, 0];

    // c_nt of the extended alphabet (-S): the lower-case code i + 17 complements to gc_nt[i] + 17; the complements of X and x are 0
    private static readonly int[] ComplementExtended = [.. Complement.Take(17), 0, .. Complement.Skip(1).Take(16).Select(c => c + 17), 0];

    /// <summary>The reverse complement of a query coded with the extended alphabet (<c>-S</c>).</summary>
    internal static int[] ReverseComplementExtended(int[] codes)
    {
        var rc = new int[codes.Length];
        for (int i = 0; i < codes.Length; i++)
            rc[rc.Length - 1 - i] = ComplementExtended[codes[i]];
        return rc;
    }

    /// <summary>The reverse complement of a coded sequence (<c>revcomp</c> with <c>c_nt</c>).</summary>
    internal static int[] ReverseComplement(int[] codes)
    {
        var rc = new int[codes.Length];
        for (int i = 0; i < codes.Length; i++)
            rc[rc.Length - 1 - i] = Complement[codes[i]];
        return rc;
    }

    /// <summary>The scoring the program has after option processing.</summary>
    /// <param name="Table">Scores indexed [query code, library code] over codes 0 .. 17 (the first index is the query residue).</param>
    /// <param name="High">pam_h.</param>
    /// <param name="Low">pam_l.</param>
    /// <param name="Name">pam_name (the label of the parameters line).</param>
    /// <param name="DefaultGapOpen">gdelval of the matrix (positive).</param>
    /// <param name="DefaultGapExtend">ggapval of the matrix (positive).</param>
    internal sealed record Scoring(int[,] Table, int High, int Low, string Name, int DefaultGapOpen, int DefaultGapExtend);

    private static readonly Lazy<int[]> DefaultOneDimensional = new(() =>
    {
        var rows = new List<int[]>();
        foreach (string line in DefaultTable.Split('\n', StringSplitOptions.RemoveEmptyEntries).Skip(1))
        {
            string[] t = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            rows.Add([.. t.Skip(1).Select(x => int.Parse(x, CultureInfo.InvariantCulture))]);
        }

        // npam: lower triangle of the first 16 rows (A .. N), row by row
        var one = new List<int>();
        for (int i = 0; i < 16; i++)
        {
            for (int j = 0; j <= i; j++)
                one.Add(rows[i][j]);
        }

        return one.ToArray();
    });

    /// <summary>The default matrix (<c>npam</c>, name <c>+5/-4</c>).</summary>
    internal static Scoring Default(bool rna) => FromOneDimensional([.. DefaultOneDimensional.Value], "+5/-4", 12, 4, rna, applyRnaAsymmetry: true);

    /// <summary><c>-r MATCH/MISMATCH</c>: <c>mk_n_pam</c> rescales the default matrix (name <c>DNA</c>).</summary>
    internal static Scoring FromMatchMismatch(int match, int mismatch, bool rna)
    {
        int[] arr = [.. DefaultOneDimensional.Value];
        const int maxMat = 5, minMis = -4;
        float scale = (float)(match - mismatch) / (float)(maxMat - minMis);
        for (int k = 0; k < arr.Length; k++)
        {
            if (arr[k] == maxMat)
            {
                arr[k] = match;
            }
            else if (arr[k] == minMis)
            {
                arr[k] = mismatch;
            }
            else if (arr[k] != -1)
            {
                float f = (float)((arr[k] - minMis) * scale + 0.5);
                arr[k] = (int)(f + mismatch);
            }
        }

        return FromOneDimensional(arr, "DNA", 12, 4, rna, applyRnaAsymmetry: true);
    }

    /// <summary>A protein matrix name given with <c>-n -s NAME</c>: <c>init_pam2</c> reads the first 16 rows of the 1-D matrix as nucleotide rows.</summary>
    internal static Scoring FromProteinMatrix(string abbreviation, string programName, int gapOpen, int gapExtend)
    {
        var m = FastaBuiltInMatrices.Get(abbreviation);
        var one = new List<int>();
        for (int i = 0; i < 16; i++)
        {
            for (int j = 0; j <= i; j++)
                one.Add(m.GetScore(m.Alphabet[i], m.Alphabet[j]));
        }

        return FromOneDimensional([.. one], programName, gapOpen, gapExtend, rna: false, applyRnaAsymmetry: false);
    }

    private static Scoring FromOneDimensional(int[] pam, string name, int gapOpen, int gapExtend, bool rna, bool applyRnaAsymmetry)
    {
        var t = new int[XCode + 1, XCode + 1];
        int high = -1, low = 1, k = 0;
        for (int i = 1; i <= 16; i++)
        {
            for (int j = 1; j <= i; j++)
            {
                int v = pam[k++];
                t[i, j] = t[j, i] = v;
                low = Math.Min(low, v);
                high = Math.Max(high, v);
            }
        }

        Extend(t, rna && applyRnaAsymmetry);
        return new Scoring(t, high, low, name, gapOpen, gapExtend);
    }

    // init_pamx
    private static void Extend(int[,] t, bool asymmetricRna)
    {
        if (asymmetricRna)
        {
            int tmp = t[3, 3] - 3;   // G:G - 3
            t[1, 3] = t[2, 4] = t[2, 5] = tmp;   // A:G, C:T, C:U
        }

        int xm = t[1, 16];
        for (int i = 1; i < XCode; i++)
            t[XCode, i] = t[i, XCode] = xm;
        t[XCode, XCode] = xm;
    }

    /// <summary>
    /// A scoring-matrix file (<c>initpam</c>): the first non-comment line holds the residue letters (letters and <c>*</c>; fewer than 20 of them make it a nucleotide matrix), then one line per letter whose numbers
    /// (<c>atoi</c> of the whitespace separated tokens after the letter) are the scores; pairs the file does not list score 0; <c>pam_h</c> / <c>pam_l</c> are the extremes of the listed numbers (starting from -1 and 1).
    /// </summary>
    /// <exception cref="NotSupportedException">A protein-alphabet matrix, a truncated file or a letter outside the nucleotide alphabet (the program crashes or maps it to protein codes).</exception>
    internal static Scoring FromFile(string text, string name, int gapOpen, int gapExtend)
    {
        string[] lines = text.Replace("\r", string.Empty, StringComparison.Ordinal).Split('\n');
        int ix = 0;
        while (ix < lines.Length && lines[ix].StartsWith('#'))
            ix++;
        if (ix >= lines.Length)
            throw new NotSupportedException("The matrix file has no residue line.");
        var letters = new List<char>();
        foreach (char c in lines[ix])
        {
            if (char.IsAsciiLetter(c) || c == '*')
                letters.Add(c);
        }

        if (letters.Count >= 19)
            throw new NotSupportedException("A matrix file with a protein alphabet (20 or more letters) read as a nucleotide matrix is not ported: the sequence codes of the program change meaning.");
        var t = new int[XCode + 1, XCode + 1];
        int[] codes = [.. letters.Select(c => c == '*' ? 0 : CodeOf(c))];
        if (codes.Any(c => c <= 0))
            throw new NotSupportedException("A matrix file letter outside the nucleotide alphabet: the program maps it to a code that is not a nucleotide code (not ported).");
        int max = -1, min = 1;
        for (int r = 0; r < codes.Length; r++)
        {
            if (ix + 1 + r >= lines.Length)
                throw new NotSupportedException("The matrix file is truncated: the program stops with an error.");
            string[] tokens = lines[ix + 1 + r].Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
            for (int c = 0; c < codes.Length; c++)
            {
                if (c + 1 >= tokens.Length)
                    throw new NotSupportedException("A matrix file row with too few numbers: the program dereferences a null pointer (crash).");
                int v = CAtoi(tokens[c + 1]);
                t[codes[r], codes[c]] = v;
                max = Math.Max(max, v);
                min = Math.Min(min, v);
            }
        }

        Extend(t, asymmetricRna: false);
        return new Scoring(t, max, min, name, gapOpen, gapExtend);
    }

    // C atoi: optional blanks, sign, digits; stops at the first other character
    private static int CAtoi(string s)
    {
        int i = 0, sign = 1;
        if (i < s.Length && (s[i] == '+' || s[i] == '-'))
            sign = s[i++] == '-' ? -1 : 1;
        long v = 0;
        while (i < s.Length && s[i] is >= '0' and <= '9')
        {
            v = v * 10 + (s[i++] - '0');
            if (v > int.MaxValue)
                break;
        }

        return (int)(sign * v);
    }
}
