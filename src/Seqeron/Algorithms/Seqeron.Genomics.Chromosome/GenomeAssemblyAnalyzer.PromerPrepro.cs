using System.Text;

namespace Seqeron.Genomics.Chromosome;

// promer (MUMmer 4) stage 1: prepro. Sources opened (raw.githubusercontent.com, read only, nothing built or run): mummer4/mummer
// scripts/promer.pl (driver: prepro -> mummer -> mgaps -> postpro -> show-coords), src/tigr/prepro.cc (main), src/tigr/translate.cc
// (Translate_DNA), include/mummer/translate.hh (transdna, compdna, universal tables), src/tigr/tigrinc.cc (Read_String).
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary><c>translate.hh</c> <c>universal[]</c>: amino acid (or <c>X</c> / <c>*</c> / <c>B</c> / <c>Z</c> for ambiguous codons) of the codon (IUPAC index of base 1) &lt;&lt; 8 + (index of base 2) &lt;&lt; 4 + index of base 3, symbol order A C G T M R W S Y K V H D B N .</summary>
    private static readonly string PromerUniversal = string.Concat(
        "KNKNXKXXNXXXXXXXTTTTTTTTTTTTTTTXRSRSXRXXSXXXXXXXIIMIIXIXIXXIXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "QHQHXQXXHXXXXXXXPPPPPPPPPPPPPPPXRRRRRRRRRRRRRRRXLLLLLLLLLLLLLLLX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "EDEDXEXXDXXXXXXXAAAAAAAAAAAAAAAXGGGGGGGGGGGGGGGXVVVVVVVVVVVVVVVX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "*Y*YX*XXYXXXXXXXSSSSSSSSSSSSSSSX*CWCXXXXCXXXXXXXLFLFXLXXFXXXXXXX",
        "XXXXXXXXXXXXXXXX*XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXRXRXXRXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XBXBXXXXBXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "ZXZXXZXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXLXLXXLXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX",
        "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX");

    /// <summary><c>compdna[]</c> of translate.hh.</summary>
    private static readonly int[] PromerComplement = [3, 2, 1, 0, 9, 8, 6, 7, 5, 4, 13, 12, 11, 10, 14, 15];

    /// <summary><c>transdna[]</c> of translate.hh for a lower-case letter; a letter without an IUPAC meaning (the <c>BAD_PEP_CHAR</c> entries) is forced to N as <c>Translate_DNA</c> does.</summary>
    private static int PromerSymbol(char c)
    {
        int i = "acgtmrwsykvhdbn".IndexOf(SequenceCase.ToLowerAscii(c));
        if (i >= 0) return i;
        return SequenceCase.ToLowerAscii(c) == 'u' ? 3 : 14;
    }

    /// <summary>
    /// <c>Read_String</c> normalisation of <c>tigrinc.cc</c>: white space is dropped, letters are lower-cased and every other character except
    /// <c>*</c> becomes <c>x</c>.
    /// </summary>
    private static string PromerReadString(string? raw)
    {
        var sb = new StringBuilder();
        foreach (char ch in raw ?? string.Empty)
        {
            if (ch is ' ' or '\t' or '\n' or '\v' or '\f' or '\r') continue; // C isspace
            if (ch is >= 'A' and <= 'Z') sb.Append((char)(ch | 0x20));
            else if (ch is >= 'a' and <= 'z' or '*') sb.Append(ch);
            else sb.Append('x');
        }

        return sb.ToString();
    }

    /// <summary>
    /// <c>Translate_DNA</c> (translate.cc, esttrans algorithm): frames 1-3 translate forward from offset frame − 1, frames 4-6 the reverse complement
    /// from the end (frame 4 starts at the last base, 5 one before, 6 two before); codons are read from the IUPAC table <c>universal[]</c>
    /// (ambiguous codons give <c>X</c> unless every resolution agrees, a stop is <c>*</c>); trailing bases that do not make a codon are dropped.
    /// </summary>
    /// <param name="sequence">DNA as <c>Read_String</c> delivers it (lower case; any other symbol is treated as N).</param>
    /// <param name="frame">1..6.</param>
    /// <returns>The amino-acid string.</returns>
    public static string PromerTranslate(string sequence, int frame)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentOutOfRangeException.ThrowIfLessThan(frame, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(frame, 6);
        int n = sequence.Length;
        var sb = new StringBuilder(n / 3 + 1);
        if (frame <= 3)
        {
            for (int p = frame - 1; p + 2 <= n - 1; p += 3)
                sb.Append(PromerUniversal[(PromerSymbol(sequence[p]) << 8) + (PromerSymbol(sequence[p + 1]) << 4) + PromerSymbol(sequence[p + 2])]);
        }
        else
        {
            for (int p = n - (frame - 3); p >= 2; p -= 3)
            {
                int a = PromerComplement[PromerSymbol(sequence[p])];
                int b = PromerComplement[PromerSymbol(sequence[p - 1])];
                int c = PromerComplement[PromerSymbol(sequence[p - 2])];
                sb.Append(PromerUniversal[(a << 8) + (b << 4) + c]);
            }
        }

        return sb.ToString();
    }

    /// <summary>
    /// The masking step of <c>prepro</c>: a terminator (<c>X</c> for the reference, <c>O</c> for a query) is appended, in a query every <c>X</c>
    /// becomes <c>O</c>, every stop <c>*</c> becomes <c>J</c>, and a stretch between two stops (the sequence start and the terminator count as stops)
    /// of at most <paramref name="maskLength"/> residues is overwritten by the mask character.
    /// </summary>
    /// <param name="aminoAcids">One translated frame.</param>
    /// <param name="isReference">Reference (mask <c>X</c>) or query (mask <c>O</c>).</param>
    /// <param name="maskLength">Maximum bookend masking length (promer <c>-m</c>, default 8; prepro alone 10).</param>
    /// <returns>The masked frame including the terminator.</returns>
    public static string PromerMaskFrame(string aminoAcids, bool isReference, int maskLength)
    {
        ArgumentNullException.ThrowIfNull(aminoAcids);
        ArgumentOutOfRangeException.ThrowIfNegative(maskLength);
        char maskChar = isReference ? 'X' : 'O';
        var t = (aminoAcids + maskChar).ToCharArray(); // 0-based; prepro indexes from 1
        int lent = t.Length;
        int last = 0;
        for (int i = 1; i <= lent; i++)
        {
            if (maskChar != 'X' && t[i - 1] == 'X') t[i - 1] = maskChar;
            else if (t[i - 1] == '*')
            {
                t[i - 1] = 'J';
                if (i - last - 1 <= maskLength)
                    for (int k = last + 1; k < i; k++) t[k - 1] = maskChar;
                last = i;
            }
        }

        if (lent - last - 1 <= maskLength)
            for (int k = last + 1; k <= lent; k++) t[k - 1] = maskChar;
        return new string(t);
    }

    /// <summary>
    /// The output of <c>prepro -r/-q</c>, stage 1 of <c>promer</c> (MUMmer 4 <c>promer.pl</c>): every record translated in all six frames and
    /// masked. A reference gets one header <c>&gt;allcontigs &lt;file&gt;</c> and all frames of all records concatenated; a query gets a header
    /// <c>&gt;id.frame</c> per frame; sequence lines hold 60 characters (the reference's 60-column counter runs across frames and records).
    /// </summary>
    /// <remarks>
    /// This is stage 1 (<c>prepro</c>) of <c>promer</c>. The later stages are separate entry points (F630-F635): the protein <c>mummer</c> match finder
    /// (<see cref="FindPromerAnchors"/>), the <c>mgaps</c> run (<see cref="FindPromerClusters"/>), <c>postpro</c> and the delta (<see cref="PromerAlign"/>, <see cref="FormatPromerDelta"/>)
    /// and the <c>PROMER</c> delta type of the show-* tools.
    /// </remarks>
    /// <param name="records">Records (id, DNA sequence).</param>
    /// <param name="isReference"><c>-r</c> (true) or <c>-q</c>.</param>
    /// <param name="maskLength">Maximum bookend masking length (promer <c>-m</c>; default 8).</param>
    /// <param name="fileName">Reference file name written in the header.</param>
    /// <returns>The prepro text.</returns>
    public static string FormatPromerPrepro(IEnumerable<(string Id, string Sequence)> records, bool isReference, int maskLength = 8, string fileName = "reference")
    {
        ArgumentNullException.ThrowIfNull(records);
        ArgumentNullException.ThrowIfNull(fileName);
        ArgumentOutOfRangeException.ThrowIfNegative(maskLength);
        var sb = new StringBuilder();
        int ct = 0;
        if (isReference) sb.Append(">allcontigs ").Append(fileName).Append('\n');
        foreach (var (id, sequence) in records)
        {
            string seq = PromerReadString(sequence);
            for (int frame = 1; frame <= 6; frame++)
            {
                if (!isReference) sb.Append('>').Append(id).Append('.').Append(frame.ToString(System.Globalization.CultureInfo.InvariantCulture)).Append('\n');
                foreach (char ch in PromerMaskFrame(PromerTranslate(seq, frame), isReference, maskLength))
                {
                    sb.Append(ch);
                    if (++ct == 60)
                    {
                        ct = 0;
                        sb.Append('\n');
                    }
                }

                if (!isReference)
                {
                    if (ct != 0) sb.Append('\n');
                    ct = 0;
                }
            }
        }

        if (ct != 0) sb.Append('\n');
        return sb.ToString();
    }
}
