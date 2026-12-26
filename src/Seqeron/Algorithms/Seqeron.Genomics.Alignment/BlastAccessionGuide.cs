using System.Globalization;
using System.Reflection;

namespace Seqeron.Genomics.Alignment;

/// <summary>What the FASTA reader of <c>blastp</c> learns about the molecule of a sequence from its identifiers (<c>CFastaReader::xSetSeqMol</c>).</summary>
public enum BlastMolecule
{
    /// <summary>No identifier decides: the sequence is read as protein (<c>blastp</c>).</summary>
    Unknown = 0,

    /// <summary>The identifier is a nucleotide accession: the letters that are no nucleotide code are dropped from the sequence.</summary>
    Nucleotide = 1,

    /// <summary>The identifier is a protein accession: the sequence is read as protein.</summary>
    Protein = 2,
}

/// <summary>
/// The accession table of <c>CSeq_id::IdentifyAccession</c> (NCBI C++ toolkit 2.12.0) as <c>blastp 2.12.0</c> applies it to a defline word without a FASTA tag (<c>AB123456.1</c>, <c>NP_000001.1</c>,
/// <c>P12345</c>, <c>1ABC_A</c>): the syntactic forms are ported from <c>Seq_id.cpp</c> (<c>x_IdentifyAccession</c>); the table behind them (which prefix of how many letters and digits is GenBank,
/// EMBL, DDBJ, TPA, RefSeq, ... and which marks a nucleotide) is NOT copied from the toolkit's table text: it is MEASURED from the program on our own inputs by
/// <c>scripts/alignment/generate_blast_accession_table.py</c> (<c>BlastAccessionGuide.Generated.cs</c> + the embedded <c>BlastAccessionSpecials.bin</c>).
/// </summary>
internal static partial class BlastAccessionGuide
{
    /// <summary>The identifier type (<c>gb</c>, <c>emb</c>, <c>dbj</c>, <c>tpg</c>, <c>tpe</c>, <c>tpd</c>, <c>sp</c>, <c>ref</c>, <c>nat</c>, <c>pdb</c>, <c>prf</c>) and what it says about the molecule.</summary>
    /// <param name="Tag">The FASTA tag of the identifier type; <c>lcl</c> when the table gives the accession no type of its own (a bare word is then a local identifier) but a molecule flag, which a typed identifier (<c>gb|...</c>) takes.</param>
    /// <param name="Molecule">The molecule flag of the accession (<see cref="BlastMolecule.Unknown"/> when the table gives none).</param>
    /// <param name="MoleculeAsTpe">For an EMBL accession: the flag it gives when it is the accession of a <c>tpe</c> identifier.</param>
    internal readonly record struct Info(string Tag, BlastMolecule Molecule, BlastMolecule MoleculeAsTpe);

    private sealed record Format(int Letters, int Digits, bool HeadOnly, string StartList, byte[] Codes)
    {
        private string[]? _starts;

        public string[] Starts => _starts ??= StartList.Split(',');
    }

    // the generated table: the nucleotide databases of general identifiers (gnl|SRA|...) and the formats
    private static readonly Lazy<(Dictionary<(string Prefix, int Digits), (long[] Starts, byte[] Codes)> Records, (string Low, string High, int Digits, byte Code)[] Ranges)> SpecialFile = new(LoadSpecials);

    private static Dictionary<(string Prefix, int Digits), (long[] Starts, byte[] Codes)> Specials => SpecialFile.Value.Records;

    // the second section of the file: the ranges of prefixes (first prefix, last prefix, digit count, entry byte) of the formats whose special numbers do not stop at a prefix (the 6 letters + 9 digits of a WGS master)
    private static (string Low, string High, int Digits, byte Code)[] PrefixRanges => SpecialFile.Value.Ranges;

    private static (Dictionary<(string Prefix, int Digits), (long[] Starts, byte[] Codes)> Records, (string Low, string High, int Digits, byte Code)[] Ranges) LoadSpecials()
    {
        var result = new Dictionary<(string, int), (long[], byte[])>();
        using var stream = typeof(BlastAccessionGuide).Assembly.GetManifestResourceStream("Seqeron.Genomics.Alignment.BlastAccessionSpecials.bin");
        if (stream is null)
            return (result, []);
        using var reader = new BinaryReader(stream);
        int count = (int)reader.ReadUInt32();
        for (int i = 0; i < count; i++)
        {
            int length = reader.ReadByte();
            string prefix = System.Text.Encoding.ASCII.GetString(reader.ReadBytes(length));
            int digits = reader.ReadByte();
            int segments = (int)reader.ReadUInt32();
            var starts = new long[segments];
            var codes = new byte[segments];
            long previous = 0;
            for (int s = 0; s < segments; s++)
            {
                long delta = 0;
                int shift = 0;
                while (true)
                {
                    byte b = reader.ReadByte();
                    delta |= (long)(b & 0x7F) << shift;
                    if ((b & 0x80) == 0)
                        break;
                    shift += 7;
                }

                previous += delta;
                starts[s] = previous;
                codes[s] = reader.ReadByte();
            }

            result[(prefix, digits)] = (starts, codes);
        }

        var ranges = new (string, string, int, byte)[stream.Position < stream.Length ? (int)reader.ReadUInt32() : 0];
        for (int i = 0; i < ranges.Length; i++)
        {
            int length = reader.ReadByte();
            string low = System.Text.Encoding.ASCII.GetString(reader.ReadBytes(length));
            string high = System.Text.Encoding.ASCII.GetString(reader.ReadBytes(length));
            int digits = reader.ReadByte();
            ranges[i] = (low, high, digits, reader.ReadByte());
        }

        return (result, ranges);
    }

    private static Info? Decode(byte code)
    {
        int type = code & 0x0F;
        if (code == 0 || type >= TypeCodes.Length)
            return null;
        return new Info(TypeCodes[type], (BlastMolecule)((code >> 4) & 3), (BlastMolecule)((code >> 6) & 3));
    }

    /// <summary>The table lookup of <c>SAccGuide::Find</c>: the type of the accession with <paramref name="prefix"/> (the letters before the first digit, upper case) and <paramref name="digits"/> digits.</summary>
    internal static Info? Find(string prefix, string digitText)
    {
        int digits = digitText.Length;
        if (prefix.Length > 3 && prefix.StartsWith("NZ_", StringComparison.Ordinal) && prefix[3..].All(char.IsAsciiLetter))
        {
            foreach (var (letters, nzDigits, code) in NzFormats)
            {
                if (letters == prefix.Length - 3 && nzDigits == digits)
                    return Decode(code);
            }

            return null;
        }

        foreach (var format in Formats)
        {
            if (format.Letters != prefix.Length || format.Digits != digits)
                continue;
            string key = format.HeadOnly ? prefix[..2] : prefix;
            int index = Array.BinarySearch(format.Starts, key, StringComparer.Ordinal);
            if (index < 0)
            {
                // SAccGuide::Find: an underscore matches only a rule that spells it (a '?' of a wildcard rule stands for a letter or digit), so there is no range to fall back to
                if (prefix.Contains('_', StringComparison.Ordinal))
                    return null;
                index = ~index - 1;
            }
            else if (format.HeadOnly && prefix.Contains('_', StringComparison.Ordinal))
            {
                return null;
            }

            if (index < 0)
                return null;
            byte code = format.Codes[index];
            foreach (var (low, high, rangeDigits, rangeCode) in PrefixRanges)
            {
                if (rangeDigits == digits && string.CompareOrdinal(prefix, low) >= 0 && string.CompareOrdinal(prefix, high) <= 0 && prefix.Length == low.Length)
                {
                    code = rangeCode;
                    break;
                }
            }

            if (Specials.TryGetValue((prefix, digits), out var special) && long.TryParse(digitText, NumberStyles.None, CultureInfo.InvariantCulture, out long number))
            {
                int s = Array.BinarySearch(special.Starts, number);
                if (s < 0)
                    s = ~s - 1;
                if (s >= 0)
                    code = special.Codes[s];
            }

            return Decode(code);
        }

        return null;
    }

    private static bool IsAlnum(char c) => char.IsAsciiLetterOrDigit(c);

    /// <summary>
    /// <c>CSeq_id::IdentifyAccession(const CTempString&amp;, flags)</c> of a bare accession, with the flag <c>fParse_RawText</c> (the FASTA reader sets it) and without <c>fParse_RawGI</c>:
    /// a version after the first dot must consist of digits; the main accession is upper-cased and given to <c>x_IdentifyAccession</c>.
    /// </summary>
    internal static Info? Identify(string accession, bool rawText = true, bool rawGi = false)
    {
        int dot = accession.IndexOf('.', StringComparison.Ordinal);
        bool hasVersion = dot >= 0;
        int mainSize = hasVersion ? dot : accession.Length;
        if (hasVersion && (mainSize >= accession.Length - 1 || !accession[(mainSize + 1)..].All(char.IsAsciiDigit)))
            return null;
        return IdentifyMain(accession[..mainSize].ToUpperInvariant(), hasVersion, rawText, rawGi);
    }

    // CSeq_id::x_IdentifyAccession
    private static Info? IdentifyMain(string main, bool hasVersion, bool rawText, bool rawGi)
    {
        int digitPos = -1;
        for (int i = 0; i < main.Length; i++)
        {
            if (char.IsAsciiDigit(main[i]))
            {
                digitPos = i;
                break;
            }
        }

        if (digitPos < 0)
            return null;
        int size = main.Length;
        char flagChar = '\0';
        int nonDigPos = -1;
        for (int i = digitPos; i < size; i++)
        {
            if (!char.IsAsciiDigit(main[i]))
            {
                nonDigPos = i;
                break;
            }
        }

        if (nonDigPos >= 0 && rawText)
        {
            if (!hasVersion && digitPos == 0 && size >= 4 && nonDigPos < 5 && IsAlnum(main[1]) && IsAlnum(main[2]) && IsAlnum(main[3]))
            {
                // possible PDB (always unversioned)
                if (size > 4 && size <= 17 && "|-_".Contains(main[4], StringComparison.Ordinal) && (size <= 6 || IsAlnum(main[5])))
                    return new Info("pdb", BlastMolecule.Unknown, BlastMolecule.Unknown);
                if (size == 4)
                    return new Info("pdb", BlastMolecule.Unknown, BlastMolecule.Unknown);
            }

            if (digitPos == 1 && size == 6 && (main[0] is 'O' or 'P' or 'Q' || char.IsAsciiLetter(main[2])) && char.IsAsciiDigit(main[1]) && IsAlnum(main[2]) && IsAlnum(main[3]) && IsAlnum(main[4])
                && char.IsAsciiDigit(main[5]))
                return new Info("sp", BlastMolecule.Protein, BlastMolecule.Unknown);
            if (digitPos == 1 && size == 10 && main[0] is not ('O' or 'P' or 'Q') && char.IsAsciiLetter(main[2]) && IsAlnum(main[3]) && IsAlnum(main[4]) && char.IsAsciiDigit(main[5])
                && char.IsAsciiLetter(main[6]) && IsAlnum(main[7]) && IsAlnum(main[8]) && char.IsAsciiDigit(main[9]))
                return new Info("sp", BlastMolecule.Protein, BlastMolecule.Unknown);
            if (!hasVersion && digitPos == 0 && (nonDigPos == 6 || nonDigPos == 7)
                && (size == nonDigPos + 1 || main[nonDigPos + 1] == ':' || (char.IsAsciiLetter(main[nonDigPos + 1]) && (size == nonDigPos + 2 || main[nonDigPos + 2] == ':'))))
                return new Info("prf", BlastMolecule.Protein, BlastMolecule.Unknown);
            if (digitPos >= 4 && nonDigPos == digitPos + 2 && size - nonDigPos >= 6 && main[3] != '_' && main[nonDigPos] is 'S' or 'P' && main[(nonDigPos + 1)..].All(char.IsAsciiDigit))
                flagChar = main[nonDigPos];
            else
                return null;
        }

        if (digitPos == 0)
            return null; // RawGI (all digits, not starting with 0) would be a gi; the FASTA reader does not set it
        if (!rawText)
            return null;
        int flagLength = flagChar == '\0' ? 0 : 1;
        int digitCount = size - digitPos - flagLength;
        var found = Find(main[..digitPos], main.Substring(digitPos, digitCount));
        if (found is null)
            return null;
        // the flag characters of the WGS / TSA protein forms (P) mark a protein
        return flagChar == 'P' ? found.Value with { Molecule = BlastMolecule.Protein } : found;
    }
}
