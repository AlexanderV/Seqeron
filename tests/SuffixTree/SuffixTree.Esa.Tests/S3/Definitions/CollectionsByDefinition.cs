namespace SuffixTree.Esa.Tests.S3;

/// <summary>A hit of a pattern in a document: the document, the offset in it, the strand and the offset on the strand searched (<c>length - (offset + m)</c> on the reverse strand).</summary>
public readonly record struct DocHit(int Document, long Offset, OracleStrand Strand, long StrandOffset);

/// <summary>An occurrence of the legacy (separator-free) text that lies inside one document: the position in the concatenation, the document and the offset.</summary>
public readonly record struct BorderHit(long Position, int Document, long Offset);

/// <summary>A collection of documents laid out in one text, with the starts and lengths of the documents (the oracle's document map).</summary>
public sealed class CollectionLayout
{
    /// <summary>Creates a layout (use <see cref="CollectionsByDefinition.Build"/>).</summary>
    public CollectionLayout(IReadOnlyList<string> documents, char? separator, string text, long[] starts, int[] lengths)
    {
        Documents = documents;
        Separator = separator;
        Text = text;
        Starts = starts;
        Lengths = lengths;
    }

    /// <summary>The documents, in order (empty ones included).</summary>
    public IReadOnlyList<string> Documents { get; }

    /// <summary>The separator letter between the documents, or null for the separator-free (legacy) form.</summary>
    public char? Separator { get; }

    /// <summary>The documents joined in one text.</summary>
    public string Text { get; }

    /// <summary>The position of the first letter of each document.</summary>
    public long[] Starts { get; }

    /// <summary>The length of each document.</summary>
    public int[] Lengths { get; }

    /// <summary>The number of documents.</summary>
    public int Count => Documents.Count;
}

/// <summary>The k-common substrings of k documents: for q = 1 .. k the length l(q) of the longest substring that occurs in at least q documents and the set of all such substrings (sorted ordinal).</summary>
public sealed class KCommonResult
{
    /// <summary>Creates a result; <paramref name="lengths"/> and <paramref name="substrings"/> have k + 1 entries (index 0 is unused).</summary>
    public KCommonResult(int[] lengths, string[][] substrings)
    {
        Lengths = lengths;
        Substrings = substrings;
    }

    /// <summary>k, the number of documents.</summary>
    public int K => Lengths.Length - 1;

    /// <summary><c>l(q)</c> at index q (1 .. k); index 0 repeats <c>l(1)</c>.</summary>
    public int[] Lengths { get; }

    /// <summary>The substrings of length <c>l(q)</c> with support at least q, sorted ordinal, at index q; index 0 is empty.</summary>
    public string[][] Substrings { get; }

    /// <summary>The first difference with <paramref name="other"/>, or null.</summary>
    public string? FirstDifference(KCommonResult other)
    {
        if (K != other.K) return $"k = {K} against {other.K}";
        for (int q = 1; q <= K; q++)
        {
            if (Lengths[q] != other.Lengths[q]) return $"l({q}) = {Lengths[q]} against {other.Lengths[q]}";
            if (!Substrings[q].AsSpan().SequenceEqual(other.Substrings[q])) return $"S({q}) = {{{string.Join(',', Substrings[q])}}} against {{{string.Join(',', other.Substrings[q])}}}";
        }

        return null;
    }
}

/// <summary>
/// S3.1 definition D4 (DEFINITIONS.md section 4): collections. <b>Layout:</b> documents d_0 .. d_(r-1) (r &gt;= 0, empty documents allowed) joined by ONE separator letter (default <c>#</c>) BETWEEN them
/// (r - 1 separators), or concatenated with none (the legacy form); <c>Starts[k]</c> = the position of the first letter of d_k; a document that holds the separator is refused by name (document, offset).
/// <b>DocumentOf(p)</b> (0 &lt;= p &lt; |Text|): the unique k with Starts[k] &lt;= p &lt; Starts[k] + Lengths[k] and offset p - Starts[k]; <b>a separator position has none</b>; outside the text is refused.
/// <b>PositionOf(k, o)</b> = Starts[k] + o for 0 &lt;= o &lt; Lengths[k] (the offset equal to the length is the separator or the end and is refused). <b>Hits per document</b> of a non-empty pattern (an empty one
/// is refused): the occurrences in each document separately (forward), of rc(P) (reverse, strand offset length - (offset + m)); both: forward group then reverse group, each by (document, offset); a pattern
/// that holds the separator is refused by name before the complement is looked at. <b>Listing</b> = the distinct documents of the hits, ascending; <b>counting</b> = their number.
/// <b>Border filter</b> (legacy form): the occurrences of P in the concatenation that lie inside one document (o + m &lt;= Lengths[d]). <b>k-common</b>: for q = 1 .. k, l(q) = the largest length of a non-empty
/// substring of at least q distinct documents (0 if none) and S(q) = all such substrings of that length, sorted ordinal.
/// </summary>
public static class CollectionsByDefinition
{
    /// <summary>The default separator letter.</summary>
    public const char DefaultSeparator = '#';

    /// <summary>Lays the documents out; <paramref name="separator"/> null is the separator-free (legacy) form.</summary>
    public static CollectionLayout Build(IReadOnlyList<string> documents, char? separator = DefaultSeparator)
    {
        ArgumentNullException.ThrowIfNull(documents);
        var text = new System.Text.StringBuilder();
        var starts = new long[documents.Count];
        var lengths = new int[documents.Count];
        long position = 0;
        for (int k = 0; k < documents.Count; k++)
        {
            string d = documents[k] ?? throw new ArgumentException($"The document {k} is null.", nameof(documents));
            if (separator is { } s)
            {
                int at = d.IndexOf(s);
                if (at >= 0) throw new ArgumentException($"The document {k} holds the separator letter '{s}' at offset {at}.", nameof(documents));
            }

            starts[k] = position;
            lengths[k] = d.Length;
            text.Append(d);
            position += d.Length;
            if (separator is { } sep && k < documents.Count - 1)
            {
                text.Append(sep);
                position++;
            }
        }

        return new CollectionLayout([.. documents], separator, text.ToString(), starts, lengths);
    }

    /// <summary>The document and offset of a text position by a linear scan of the documents; false for a separator position.</summary>
    public static bool TryDocumentOf(CollectionLayout layout, long position, out int document, out long offset)
    {
        ArgumentNullException.ThrowIfNull(layout);
        if (position < 0 || position >= layout.Text.Length) throw new ArgumentOutOfRangeException(nameof(position), position, "The position is outside the text.");
        for (int k = 0; k < layout.Count; k++)
        {
            if (layout.Starts[k] <= position && position < layout.Starts[k] + layout.Lengths[k])
            {
                document = k;
                offset = position - layout.Starts[k];
                return true;
            }
        }

        document = -1;
        offset = -1;
        return false;
    }

    /// <summary>The text position of the letter at <paramref name="offset"/> of document <paramref name="document"/>.</summary>
    public static long PositionOf(CollectionLayout layout, int document, long offset)
    {
        ArgumentNullException.ThrowIfNull(layout);
        if (document < 0 || document >= layout.Count) throw new ArgumentOutOfRangeException(nameof(document), document, "There is no such document.");
        if (offset < 0 || offset >= layout.Lengths[document]) throw new ArgumentOutOfRangeException(nameof(offset), offset, "The offset is not a letter of the document.");
        return layout.Starts[document] + offset;
    }

    private static void CheckedPattern(CollectionLayout layout, string pattern)
    {
        ArgumentNullException.ThrowIfNull(pattern);
        if (pattern.Length == 0) throw new ArgumentException("The pattern is empty.", nameof(pattern));
        if (layout.Separator is { } s && pattern.Contains(s))
            throw new ArgumentException($"The pattern holds the separator letter '{s}' at index {pattern.IndexOf(s)}.", nameof(pattern));
    }

    /// <summary>The hits of <paramref name="pattern"/> per document on the strands of <paramref name="mode"/> (the alphabet is needed for Reverse and Both).</summary>
    public static IReadOnlyList<DocHit> Hits(CollectionLayout layout, string pattern, OracleStrandMode mode, OracleAlphabet? alphabet)
    {
        ArgumentNullException.ThrowIfNull(layout);
        CheckedPattern(layout, pattern);
        string? rc = null;
        if (mode != OracleStrandMode.Forward)
        {
            ArgumentNullException.ThrowIfNull(alphabet);
            rc = StrandsByDefinition.ReverseComplement(pattern, alphabet);
        }

        var hits = new List<DocHit>();
        if (mode != OracleStrandMode.Reverse)
        {
            for (int k = 0; k < layout.Count; k++)
            {
                foreach (int o in StrandsByDefinition.Occurrences(layout.Documents[k], pattern))
                    hits.Add(new DocHit(k, o, OracleStrand.Forward, o));
            }
        }

        if (rc is not null)
        {
            for (int k = 0; k < layout.Count; k++)
            {
                foreach (int o in StrandsByDefinition.Occurrences(layout.Documents[k], rc))
                    hits.Add(new DocHit(k, o, OracleStrand.Reverse, layout.Lengths[k] - (o + pattern.Length)));
            }
        }

        return hits;
    }

    /// <summary>The distinct documents that hold the pattern on the strands of <paramref name="mode"/>, ascending (collected in a set).</summary>
    public static IReadOnlyList<int> ListDocuments(CollectionLayout layout, string pattern, OracleStrandMode mode, OracleAlphabet? alphabet)
    {
        var set = new HashSet<int>();
        foreach (DocHit h in Hits(layout, pattern, mode, alphabet)) set.Add(h.Document);
        return [.. set.Order()];
    }

    /// <summary>The number of distinct documents that hold the pattern.</summary>
    public static int CountDocuments(CollectionLayout layout, string pattern, OracleStrandMode mode, OracleAlphabet? alphabet)
        => ListDocuments(layout, pattern, mode, alphabet).Count;

    /// <summary>All occurrences of the pattern in the concatenation of a separator-free layout (a hit may cross a border).</summary>
    public static IReadOnlyList<long> UnfilteredOccurrences(CollectionLayout legacy, string pattern)
    {
        ArgumentNullException.ThrowIfNull(legacy);
        CheckedPattern(legacy, pattern);
        return [.. StrandsByDefinition.Occurrences(legacy.Text, pattern).Select(p => (long)p)];
    }

    /// <summary>The occurrences that lie inside one document: <c>offset + m &lt;= length</c> of the document of the start position.</summary>
    public static IReadOnlyList<BorderHit> BorderFilteredLocate(CollectionLayout legacy, string pattern)
    {
        ArgumentNullException.ThrowIfNull(legacy);
        if (legacy.Separator is not null) throw new ArgumentException("The border filter is for the separator-free form.", nameof(legacy));
        CheckedPattern(legacy, pattern);
        var kept = new List<BorderHit>();
        foreach (long p in UnfilteredOccurrences(legacy, pattern))
        {
            if (TryDocumentOf(legacy, p, out int d, out long o) && o + pattern.Length <= legacy.Lengths[d])
                kept.Add(new BorderHit(p, d, o));
        }

        return kept;
    }

    /// <summary>The number of occurrences that lie inside one document.</summary>
    public static long BorderFilteredCount(CollectionLayout legacy, string pattern) => BorderFilteredLocate(legacy, pattern).Count;

    /// <summary>The k-common substrings of the documents, by brute force over every substring of every document.</summary>
    public static KCommonResult KCommon(IReadOnlyList<string> documents)
    {
        ArgumentNullException.ThrowIfNull(documents);
        if (documents.Count == 0) throw new ArgumentException("At least one document is required.", nameof(documents));
        int k = documents.Count;
        var support = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string d in documents)
        {
            ArgumentNullException.ThrowIfNull(d);
            var seen = new HashSet<string>(StringComparer.Ordinal);
            for (int i = 0; i < d.Length; i++)
            {
                for (int j = i + 1; j <= d.Length; j++) seen.Add(d.Substring(i, j - i));
            }

            foreach (string s in seen) support[s] = support.GetValueOrDefault(s) + 1;
        }

        var lengths = new int[k + 1];
        var sets = new string[k + 1][];
        sets[0] = [];
        for (int q = 1; q <= k; q++)
        {
            int best = 0;
            foreach (KeyValuePair<string, int> e in support)
            {
                if (e.Value >= q && e.Key.Length > best) best = e.Key.Length;
            }

            lengths[q] = best;
            sets[q] = best == 0 ? [] : [.. support.Where(e => e.Value >= q && e.Key.Length == best).Select(e => e.Key).Order(StringComparer.Ordinal)];
        }

        lengths[0] = lengths[1];
        return new KCommonResult(lengths, sets);
    }
}
