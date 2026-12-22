using SuffixTree;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>The strand of a hit.</summary>
public enum OracleStrand
{
    /// <summary>The text as it is.</summary>
    Forward = 0,

    /// <summary>The reverse complement of the text.</summary>
    Reverse = 1,
}

/// <summary>The strands that a search covers.</summary>
public enum OracleStrandMode
{
    /// <summary>The pattern as it is.</summary>
    Forward = 0,

    /// <summary>The reverse complement of the pattern.</summary>
    Reverse = 1,

    /// <summary>Both, a palindrome counted twice.</summary>
    Both = 2,
}

/// <summary>A hit of a pattern: its strand, the interval on the forward text, and the start on the strand that was searched (<c>n - (p + m)</c> for the reverse strand).</summary>
public readonly record struct OracleHit(OracleStrand Strand, long TextStart, int Length, long StrandStart);

/// <summary>A match of a query on a strand: the text start, the start on the strand searched (the reverse complement of the query for <c>Reverse</c>), the length and the forward query coordinate.</summary>
public readonly record struct StrandMatch(OracleStrand Strand, int TextStart, int QueryStart, int Length, int ForwardQueryStart);

/// <summary>
/// The complement table of an alphabet (DEFINITIONS.md section 3). <see cref="Dna"/>: A-T, C-G, R-Y, K-M, B-V, D-H and the self-complementary S, W, N; <see cref="Rna"/>: the same with U for T.
/// Upper case only (nothing is case-folded); every other letter, <c>T</c> in Rna, <c>U</c> in Dna and the separator <c>#</c> included, has no complement and is refused by name.
/// N and the IUPAC letters are ordinary letters here: the table makes a reverse complement total over the alphabet, it does not make them wildcards.
/// </summary>
public sealed class OracleAlphabet
{
    private readonly Dictionary<char, char> _map = [];

    private OracleAlphabet(string name, string pairs)
    {
        Name = name;
        foreach (string pair in pairs.Split(' '))
        {
            _map[pair[0]] = pair[1];
            _map[pair[1]] = pair[0];
        }
    }

    /// <summary>The DNA alphabet.</summary>
    public static OracleAlphabet Dna { get; } = new("Dna", "AT CG RY KM BV DH SS WW NN");

    /// <summary>The RNA alphabet.</summary>
    public static OracleAlphabet Rna { get; } = new("Rna", "AU CG RY KM BV DH SS WW NN");

    /// <summary>The name of the alphabet (<c>Dna</c> or <c>Rna</c>).</summary>
    public string Name { get; }

    /// <summary>The letters that have a complement, sorted ordinal.</summary>
    public IReadOnlyList<char> Letters => [.. _map.Keys.Order()];

    /// <summary>Whether <paramref name="letter"/> has a complement, and which.</summary>
    public bool TryComplement(char letter, out char complement) => _map.TryGetValue(letter, out complement);

    /// <summary>The complement of <paramref name="letter"/>; a letter without one is refused by name.</summary>
    public char Complement(char letter)
        => _map.TryGetValue(letter, out char c) ? c : throw new ArgumentException($"The letter '{letter}' (U+{(int)letter:X4}) has no complement in the {Name} alphabet.", nameof(letter));
}

/// <summary>
/// S3.1 definition D3 (DEFINITIONS.md section 3): both strands by brute force. <b>Reverse complement</b>: the letters in reverse order, each complemented; the first letter without a complement
/// (by index, scanning from 0) is refused by name. <b>Hits of a pattern P (length m) in T (length n):</b> Forward: one hit (p, m) per occurrence p of P, strand start p; Reverse: one hit per occurrence p of
/// rc(P), text interval [p, p + m), strand start n - (p + m); Both: the forward hits, then the reverse hits, each ascending by text start. count(Both) = count(P) + count(rc P), so a pattern that is its own
/// reverse complement is counted twice. The empty pattern has n hits per strand (the library convention); the complement is needed only for Reverse and Both.
/// <b>Matches of a query Q (length L):</b> the forward matches are the MEMs (or MUMs) of (T, Q) by the existing definition-level code, the reverse matches those of (T, rc(Q)) with the query start q' on
/// the strand searched and the forward query coordinate L - (q' + len); order per strand: query start, then text start; Both = forward then reverse; MUM uniqueness in the query is that of the strand searched.
/// </summary>
public static class StrandsByDefinition
{
    /// <summary>The ascending start positions of the (overlapping) occurrences of <paramref name="pattern"/> in <paramref name="text"/>; the empty pattern occurs at <c>0 .. n - 1</c>.</summary>
    public static IReadOnlyList<int> Occurrences(string text, string pattern)
    {
        ArgumentNullException.ThrowIfNull(text);
        ArgumentNullException.ThrowIfNull(pattern);
        var result = new List<int>();
        if (pattern.Length == 0)
        {
            for (int i = 0; i < text.Length; i++) result.Add(i);
            return result;
        }

        for (int i = 0; i + pattern.Length <= text.Length; i++)
        {
            if (string.CompareOrdinal(text, i, pattern, 0, pattern.Length) == 0) result.Add(i);
        }

        return result;
    }

    /// <summary>The reverse complement; false when some letter has no complement.</summary>
    public static bool TryReverseComplement(string s, OracleAlphabet alphabet, out string? reverseComplement)
    {
        ArgumentNullException.ThrowIfNull(s);
        ArgumentNullException.ThrowIfNull(alphabet);
        var letters = new char[s.Length];
        for (int i = 0; i < s.Length; i++)
        {
            if (!alphabet.TryComplement(s[s.Length - 1 - i], out letters[i]))
            {
                reverseComplement = null;
                return false;
            }
        }

        reverseComplement = new string(letters);
        return true;
    }

    /// <summary>The reverse complement; the first letter (by index) without a complement is refused by name, with its index.</summary>
    public static string ReverseComplement(string s, OracleAlphabet alphabet)
    {
        ArgumentNullException.ThrowIfNull(s);
        ArgumentNullException.ThrowIfNull(alphabet);
        for (int i = 0; i < s.Length; i++)
        {
            if (!alphabet.TryComplement(s[i], out _))
                throw new ArgumentException($"The letter '{s[i]}' (U+{(int)s[i]:X4}) at index {i} has no complement in the {alphabet.Name} alphabet.", nameof(s));
        }

        return TryReverseComplement(s, alphabet, out string? rc) ? rc! : throw new InvalidOperationException("unreachable");
    }

    /// <summary>The hits of <paramref name="pattern"/> on the strands of <paramref name="mode"/>: forward hits first, then reverse hits, each ascending by text start.</summary>
    public static IReadOnlyList<OracleHit> Locate(string text, string pattern, OracleStrandMode mode, OracleAlphabet alphabet)
    {
        ArgumentNullException.ThrowIfNull(text);
        ArgumentNullException.ThrowIfNull(pattern);
        string? rc = mode == OracleStrandMode.Forward ? null : ReverseComplement(pattern, alphabet);
        var hits = new List<OracleHit>();
        if (mode != OracleStrandMode.Reverse)
        {
            foreach (int p in Occurrences(text, pattern))
                hits.Add(new OracleHit(OracleStrand.Forward, p, pattern.Length, p));
        }

        if (rc is not null)
        {
            foreach (int p in Occurrences(text, rc))
                hits.Add(new OracleHit(OracleStrand.Reverse, p, pattern.Length, ReverseStrandPosition(text.Length, p, pattern.Length)));
        }

        return hits;
    }

    /// <summary>The number of hits on the strands of <paramref name="mode"/>.</summary>
    public static long Count(string text, string pattern, OracleStrandMode mode, OracleAlphabet alphabet) => Locate(text, pattern, mode, alphabet).Count;

    /// <summary>The position on the reverse strand of a hit at text start <paramref name="textStart"/>: <c>n - (p + m)</c>.</summary>
    public static long ReverseStrandPosition(long textLength, long textStart, long length) => textLength - (textStart + length);

    /// <summary>The forward query coordinate of a match found on the reverse complement of the query: <c>L - (q' + len)</c>.</summary>
    public static long ForwardQueryStart(long queryLength, long strandQueryStart, long length) => queryLength - (strandQueryStart + length);

    /// <summary>The MEMs of the query on the strands of <paramref name="mode"/>.</summary>
    public static IReadOnlyList<StrandMatch> Mems(string text, string query, int minLength, OracleStrandMode mode, OracleAlphabet alphabet)
        => Matches(text, query, mode, alphabet, strandQuery => SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(new StringTextSource(text), strandQuery, minLength));

    /// <summary>The MUMs of the query on the strands of <paramref name="mode"/>; the uniqueness in the query is that of the strand searched.</summary>
    public static IReadOnlyList<StrandMatch> Mums(string text, string query, int minLength, MumUniqueness uniqueness, OracleStrandMode mode, OracleAlphabet alphabet)
        => Matches(text, query, mode, alphabet, strandQuery => SuffixTreeAlgorithms.FindMaximalUniqueMatchesByDefinition(new StringTextSource(text), strandQuery, minLength, uniqueness));

    private static List<StrandMatch> Matches(string text, string query, OracleStrandMode mode, OracleAlphabet alphabet,
        Func<string, IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)>> find)
    {
        ArgumentNullException.ThrowIfNull(text);
        ArgumentNullException.ThrowIfNull(query);
        string? rc = mode == OracleStrandMode.Forward ? null : ReverseComplement(query, alphabet);
        var result = new List<StrandMatch>();
        if (mode != OracleStrandMode.Reverse)
        {
            foreach ((int r, int q, int len) in find(query))
                result.Add(new StrandMatch(OracleStrand.Forward, r, q, len, q));
        }

        if (rc is not null)
        {
            foreach ((int r, int q, int len) in find(rc))
                result.Add(new StrandMatch(OracleStrand.Reverse, r, q, len, (int)ForwardQueryStart(query.Length, q, len)));
        }

        return result;
    }
}
