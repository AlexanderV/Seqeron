namespace Seqeron.Genomics.Alignment;

// The extended alphabet of ssearch36 (-S, B09 WP114o, row R15-14l): lower-case residues are letters of their own (the codes nsq + code of the upper-case letter), the display and the alignment use the matrix replicated over the four
// quadrants (pam2[0]) and the scan, the shuffles and the statistics score every pair with a lower-case residue as the unknown residue (pam2[1]). Ported from the Apache-2.0 sources of FASTA 36.3.8i (initfa.c init_pamx,
// last_params and validate_novel_aa, apam.c init_ascii and build_xascii, comp_lib9.c count_not_seg and upper_seq, compacc2e.c); see THIRD-PARTY-NOTICES.md.
internal static class Ssearch36Extended
{
    internal const int BigNum = 500000000;

    /// <summary>The letters of the extended protein codes 0 .. 55 (<c>NCBIstdaa_ext</c>): the 28 codes of NCBIstdaa, then the same 28 in lower case.</summary>
    internal const string ProteinSqx = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ-abcdefghiklmnpqrstvwxyzu*oj";

    private const string ProteinSq = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";

    /// <summary>The letters of the extended nucleotide codes (<c>ntx</c>, index 0 is the NUL).</summary>
    internal const string NucleotideSqx = "\0ACGTURYMWSKDHVBNXacgturymwskdhvbnx";

    internal const int ProteinNsq = 28;
    internal const int NucleotideNsq = 17;
    private const int ProteinX = 21;     // pascii['X']
    private const int NucleotideN = 16;  // nascii['N']

    internal static char[] ProteinLetters => [.. ProteinSqx];

    internal static char[] NucleotideLetters => [.. NucleotideSqx];

    /// <summary>The class of every extended protein code for the composition counts (<c>h_NCBIstdaa_ext</c>): the lower-case codes are not mapped (33).</summary>
    internal static int[] ExtendProteinHash(int[] hash) => [.. hash, .. Enumerable.Repeat(33, 2 * ProteinNsq - hash.Length)];

    /// <summary>The class of every extended nucleotide code (<c>hntx</c>): the lower-case codes are not mapped (33).</summary>
    internal static int[] ExtendNucleotideHash(int[] hash) => [.. hash, .. Enumerable.Repeat(33, 2 * NucleotideNsq + 1 - hash.Length)];

    /// <summary>
    /// init_pamx for the extended alphabet: the matrix <paramref name="baseTable"/> (indexed 0 .. nsq, the slot nsq scored with <c>pam_xm</c>) replicated over the quadrants for the alignment (pam2[0]), and the table of the scan
    /// (pam2[1]) in which a pair with a lower-case residue scores as the unknown residue <paramref name="unknown"/> against the residue of the library.
    /// </summary>
    internal static (int[,] Align, int[,] Scan) BuildTables(int[,] baseTable, int nsq, int unknown)
    {
        int n = 2 * nsq + 1;
        var a0 = new int[n, n];
        var a1 = new int[n, n];
        for (int i = 0; i <= nsq; i++)
        {
            for (int j = 0; j <= nsq; j++)
                a0[i, j] = baseTable[i, j];
        }

        for (int i = 0; i <= nsq; i++)
            a0[0, i] = a0[i, 0] = -BigNum;
        a1[0, 0] = -BigNum;
        int xm = baseTable[nsq, 1];   // pam_xm: the slot nsq holds it for every residue
        for (int i = 0; i < nsq; i++)
        {
            a0[0, i + nsq] = a0[i + nsq, 0] = a1[0, i + nsq] = a1[i + nsq, 0] = a0[0, i] = a0[i, 0] = a1[0, i] = a1[i, 0] = -BigNum;
            for (int j = 0; j < nsq; j++)
            {
                a0[i + nsq, j] = a0[i, j + nsq] = a0[i + nsq, j + nsq] = a1[i, j] = a0[i, j];
                a1[i + nsq, j] = a1[i, j + nsq] = a1[i + nsq, j + nsq] = a0[unknown, j];
            }
        }

        for (int i = 1; i < nsq; i++)
            a0[nsq, i] = a0[i, nsq] = a0[nsq, i + nsq] = a0[i + nsq, nsq] = a1[nsq, i] = a1[i, nsq] = a1[nsq, i + nsq] = a1[i + nsq, nsq] = xm;
        a0[nsq, nsq] = a1[nsq, nsq] = xm;
        return (a0, a1);
    }

    internal static (int[,] Align, int[,] Scan) BuildProteinTables(int[,] ncbi) => BuildTables(ncbi, ProteinNsq, ProteinX);

    internal static (int[,] Align, int[,] Scan) BuildNucleotideTables(int[,] table) => BuildTables(table, NucleotideNsq, NucleotideN);

    // the code of an upper-case protein letter after validate_novel_aa: with the extended alphabet the lower-case codes of O, U and J lie beyond nsq, so the program reads O as K, U as C and J as L
    private static int ProteinUpperCode(char upper)
    {
        char mapped = upper switch { 'O' => 'K', 'U' => 'C', 'J' => 'L', _ => upper };
        return ProteinSq.IndexOf(mapped, StringComparison.Ordinal);
    }

    /// <summary>
    /// The residue codes of a protein sequence under -S: letters (the lower-case ones are the codes nsq + the upper-case code), the stop symbol (code 25), and the hyphen (a query keeps the value 45 of the character, which is the lower-case
    /// <c>s</c> of the extended alphabet; a library maps it to the internal slot 28); every other character is skipped.
    /// </summary>
    internal static int[] EncodeProtein(string residues, bool query)
    {
        var codes = new List<int>(residues.Length);
        foreach (char c in residues)
        {
            if (c == '*')
            {
                codes.Add(ProteinSq.IndexOf('*', StringComparison.Ordinal));
            }
            else if (c == '-')
            {
                codes.Add(query ? 45 : ProteinNsq);
            }
            else if (char.IsAsciiLetterUpper(c))
            {
                codes.Add(ProteinUpperCode(c));
            }
            else if (char.IsAsciiLetterLower(c))
            {
                codes.Add(ProteinNsq + ProteinUpperCode(char.ToUpperInvariant(c)));
            }
        }

        return [.. codes];
    }

    /// <summary>
    /// The residue codes of a nucleotide query under -S (<c>ntx</c>: the lower-case letters of the alphabet are the codes 18 .. 34; <c>p</c> and <c>q</c> keep the codes of their upper-case letters, as in <c>nascii</c>); the stop symbol
    /// ends the sequence. A library is read with the plain table of the program (lower case = upper case, as without -S).
    /// </summary>
    internal static int[] EncodeNucleotideQuery(string residues)
    {
        var codes = new List<int>(residues.Length);
        foreach (char c in residues)
        {
            int code = FastaNucleotideScoring.CodeOf(c);
            if (code < 0)
                break;
            if (code == 0)
                continue;
            if (char.IsAsciiLetterLower(c))
            {
                int lower = NucleotideSqx.IndexOf(c, StringComparison.Ordinal);
                if (lower > 0)
                    code = lower;
            }

            codes.Add(code);
        }

        return [.. codes];
    }

    // count_not_seg: the residues of the query with a code below nsq (the upper-case letters)
    internal static int CountNotSeg(int[] codes, int nsq) => codes.Count(c => c < nsq);

    // upper_seq: every lower-case letter of the query becomes the code of its upper-case letter (qascii)
    internal static int[] UpperSeq(int[] codes, string sqx, Func<char, int> upperCode)
    {
        var result = new int[codes.Length];
        for (int i = 0; i < codes.Length; i++)
        {
            char s = codes[i] < sqx.Length ? sqx[codes[i]] : '\0';
            result[i] = s is >= 'a' and <= 'z' ? upperCode(char.ToUpperInvariant(s)) : codes[i];
        }

        return result;
    }

    internal static int ProteinCodeOfUpper(char upper) => upper == '*' ? ProteinSq.IndexOf('*', StringComparison.Ordinal) : ProteinUpperCode(upper);
}
