namespace SuffixTree.Esa;

public static partial class StrandSearch
{
    /// <summary>
    /// The maximal exact matches (MEMs) of <paramref name="query"/> against the text on the strands of <paramref name="mode"/>: the forward matches are those of the existing walk over the query, the reverse matches those of the
    /// same walk over the reverse complement of the query, with the query coordinate on the strand searched and the forward coordinate <c>L - (q' + len)</c> (ADR-006 section 2.3). The result is the forward list, then the reverse
    /// list, each in the order of the walk (query position, then text position). The walk is the existing 32-bit one (a text above 2^31 symbols is refused by name as it is there; the 64-bit copy is S3.3's, behind this signature).
    /// </summary>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="query">The query.</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <returns>The matches.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/>, <paramref name="query"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> is not a defined value, or <paramref name="minLength"/> is below 1.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none (refused by name, before any matching).</exception>
    public static IReadOnlyList<StrandMatch> FindMaximalExactMatches(this ISuffixTreeAnalysis tree, string query, int minLength, StrandMode mode, StrandAlphabet alphabet)
        => Matches(tree, query, minLength, mode, alphabet, null);

    /// <summary>
    /// The maximal unique matches (MUMs) of <paramref name="query"/> on the strands of <paramref name="mode"/>, as <see cref="FindMaximalExactMatches(ISuffixTreeAnalysis, string, int, StrandMode, StrandAlphabet)"/>. The uniqueness
    /// of a reverse match in the query is that of the <b>reverse complement of the query</b> (the query of the strand searched), as in the 200 recorded <c>mummer -b</c> rows.
    /// </summary>
    /// <param name="tree">The tree (in memory or over a container).</param>
    /// <param name="query">The query.</param>
    /// <param name="minLength">The minimum match length, at least 1.</param>
    /// <param name="mode">The strands.</param>
    /// <param name="alphabet">The alphabet of the complement.</param>
    /// <param name="uniqueness"><see cref="MumUniqueness.Both"/> (once in the text and once in the query of the strand), or <see cref="MumUniqueness.Reference"/> (once in the text).</param>
    /// <returns>The matches.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="tree"/>, <paramref name="query"/> or <paramref name="alphabet"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="mode"/> or <paramref name="uniqueness"/> is not a defined value, or <paramref name="minLength"/> is below 1.</exception>
    /// <exception cref="ArgumentException">The mode needs the complement and a letter of <paramref name="query"/> has none (refused by name, before any matching).</exception>
    public static IReadOnlyList<StrandMatch> FindMaximalUniqueMatches(this ISuffixTreeAnalysis tree, string query, int minLength, StrandMode mode, StrandAlphabet alphabet, MumUniqueness uniqueness = MumUniqueness.Both)
        => Matches(tree, query, minLength, mode, alphabet, uniqueness);

    private static IReadOnlyList<StrandMatch> Matches(ISuffixTreeAnalysis tree, string query, int minLength, StrandMode mode, StrandAlphabet alphabet, MumUniqueness? uniqueness)
    {
        ArgumentNullException.ThrowIfNull(tree);
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(alphabet);
        ValidateMode(mode);
        string? reverseQuery = mode == StrandMode.Forward ? null : alphabet.ReverseComplement(query);
        IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> forward = mode == StrandMode.Reverse ? [] : Walk(tree, query, minLength, uniqueness);
        IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> reverse = reverseQuery is null ? [] : Walk(tree, reverseQuery, minLength, uniqueness);
        if (forward.Count + reverse.Count == 0) return [];
        var matches = new List<StrandMatch>(forward.Count + reverse.Count);
        foreach ((int r, int q, int len) in forward) matches.Add(new StrandMatch(Strand.Forward, r, q, len, q));
        foreach ((int r, int q, int len) in reverse) matches.Add(new StrandMatch(Strand.Reverse, r, q, len, query.Length - ((long)q + len)));
        return matches;
    }

    private static IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> Walk(ISuffixTreeAnalysis tree, string query, int minLength, MumUniqueness? uniqueness)
        => uniqueness is { } u ? tree.FindMaximalUniqueMatches(query, minLength, u) : tree.FindMaximalExactMatches(query, minLength);
}
