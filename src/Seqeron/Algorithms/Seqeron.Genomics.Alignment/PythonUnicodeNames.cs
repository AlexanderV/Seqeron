using System.Globalization;
using System.IO.Compression;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// CPython 3.12 <c>unicodedata.lookup</c> (Unicode 15.0.0) as <c>re</c> uses it for <c>\N{name}</c>: character names and name aliases
/// (case-insensitive, ASCII), and the algorithmic names <c>HANGUL SYLLABLE …</c> and <c>CJK UNIFIED IDEOGRAPH-XXXX</c> (prefix and hexadecimal
/// digits in upper case). Named sequences are not found: <c>re</c> refuses them. The table is <c>Data/unicode15_names.txt.gz</c>, generated from the
/// Unicode Character Database by <c>tools/review/oracles/B10/generate_unicode_names.py</c> (Unicode licence, notice in the file).
/// </summary>
internal static class PythonUnicodeNames
{
    private const string Resource = "Seqeron.Genomics.Alignment.Data.unicode15_names.txt.gz";
    private const string HangulPrefix = "HANGUL SYLLABLE ";
    private const string IdeographPrefix = "CJK UNIFIED IDEOGRAPH-";

    // Jamo short names (Jamo.txt), in the order of the syllable composition (UAX #15).
    private static readonly string[] Leading = { "G", "GG", "N", "D", "DD", "R", "M", "B", "BB", "S", "SS", "", "J", "JJ", "C", "K", "T", "P", "H" };

    private static readonly string[] Vowels =
    {
        "A", "AE", "YA", "YAE", "EO", "E", "YEO", "YE", "O", "WA", "WAE", "OE", "YO", "U", "WEO", "WE", "WI", "YU", "EU", "YI", "I",
    };

    private static readonly string[] Trailing =
    {
        "", "G", "GG", "GS", "N", "NJ", "NH", "D", "L", "LG", "LM", "LB", "LS", "LT", "LP", "LH", "M", "B", "BS", "S", "SS", "NG", "J", "C", "K", "T", "P", "H",
    };

    // unicodedata.c is_unified_ideograph of CPython 3.12.
    private static readonly (int First, int Last)[] Ideographs =
    {
        (0x3400, 0x4DBF), (0x4E00, 0x9FFF), (0x20000, 0x2A6DF), (0x2A700, 0x2B739), (0x2B740, 0x2B81D), (0x2B820, 0x2CEA1), (0x2CEB0, 0x2EBE0),
        (0x30000, 0x3134A), (0x31350, 0x323AF),
    };

    private static readonly Lazy<Dictionary<string, int>> Table = new(Load);

    /// <summary>The names and aliases of the table with their code points.</summary>
    internal static IReadOnlyDictionary<string, int> Listed => Table.Value;

    /// <summary>The code point of <paramref name="name"/>, or -1 when <c>unicodedata</c> knows no character of that name.</summary>
    internal static int Lookup(string name)
    {
        if (name.StartsWith(HangulPrefix, StringComparison.Ordinal)) return Syllable(name.AsSpan(HangulPrefix.Length));
        if (name.StartsWith(IdeographPrefix, StringComparison.Ordinal)) return Ideograph(name.AsSpan(IdeographPrefix.Length));
        if (!System.Text.Ascii.IsValid(name)) return -1;
        return Table.Value.TryGetValue(name.ToUpperInvariant(), out int code) ? code : -1;
    }

    private static int Syllable(ReadOnlySpan<char> rest)
    {
        int leading = Longest(ref rest, Leading);
        int vowel = Longest(ref rest, Vowels);
        int trailing = Longest(ref rest, Trailing);
        return leading < 0 || vowel < 0 || trailing < 0 || !rest.IsEmpty ? -1 : 0xAC00 + (leading * Vowels.Length + vowel) * Trailing.Length + trailing;
    }

    // find_syllable: the longest jamo name that starts the text (no backtracking).
    private static int Longest(ref ReadOnlySpan<char> text, string[] names)
    {
        int found = -1, length = -1;
        for (int i = 0; i < names.Length; i++)
            if (names[i].Length > length && text.StartsWith(names[i], StringComparison.Ordinal))
                (found, length) = (i, names[i].Length);
        if (found >= 0) text = text[length..];
        return found;
    }

    private static int Ideograph(ReadOnlySpan<char> hex)
    {
        if (hex.Length is not (4 or 5)) return -1;
        int code = 0;
        foreach (char c in hex)
        {
            if (!char.IsAsciiDigit(c) && c is not (>= 'A' and <= 'F')) return -1;
            code = code * 16 + (char.IsAsciiDigit(c) ? c - '0' : c - 'A' + 10);
        }

        foreach (var (first, last) in Ideographs)
            if (code >= first && code <= last)
                return code;
        return -1;
    }

    private static Dictionary<string, int> Load()
    {
        using var stream = typeof(PythonUnicodeNames).Assembly.GetManifestResourceStream(Resource)
            ?? throw new InvalidOperationException($"Missing resource {Resource}.");
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        var table = new Dictionary<string, int>(StringComparer.Ordinal);
        while (reader.ReadLine() is { } line)
        {
            if (line.Length == 0 || line[0] == '#') continue;
            int semicolon = line.IndexOf(';');
            table.Add(line[..semicolon], int.Parse(line.AsSpan(semicolon + 1), NumberStyles.HexNumber, CultureInfo.InvariantCulture));
        }

        return table;
    }
}
