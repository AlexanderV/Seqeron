namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// The twins of D4. The starts by a running offset (and the text by <c>string.Join</c>, split back at the separator); <c>DocumentOf</c> by a binary search over the starts (the last document that starts at or before the
/// position, then a check against its length); the hits per document by a scan of the whole separated text mapped through that search; the listing and the count by a stamp array; the border filter by the scan of
/// each document with the offsets mapped to positions; the k-common substrings by a traversal by LENGTH (for each length, the number of documents that hold each substring of that length). No code is shared with
/// <see cref="CollectionsByDefinition"/>, with the ESA or with the Ukkonen tree.
/// </summary>
public static class CollectionsTwin
{
    /// <summary>The starts of the documents by a running offset.</summary>
    public static long[] Starts(IReadOnlyList<string> documents, char? separator)
    {
        var starts = new long[documents.Count];
        long offset = 0;
        for (int k = 0; k < documents.Count; k++)
        {
            starts[k] = offset;
            offset += documents[k].Length + (separator is null ? 0 : 1);
        }

        return starts;
    }

    /// <summary>The text split back into its documents at the separator (null for no documents).</summary>
    public static string[] SplitAtSeparator(string text, char separator, int count) => count == 0 ? [] : text.Split(separator);

    /// <summary><c>DocumentOf</c> by a binary search over the starts.</summary>
    public static bool TryDocumentOfByBinarySearch(long[] starts, int[] lengths, long position, out int document, out long offset)
    {
        int low = 0, high = starts.Length - 1, last = -1;
        while (low <= high)
        {
            int mid = low + ((high - low) / 2);
            if (starts[mid] <= position)
            {
                last = mid;
                low = mid + 1;
            }
            else
            {
                high = mid - 1;
            }
        }

        if (last >= 0 && position < starts[last] + lengths[last])
        {
            document = last;
            offset = position - starts[last];
            return true;
        }

        document = -1;
        offset = -1;
        return false;
    }

    /// <summary>The twin of the validity of <c>PositionOf</c>: an offset is a letter of the document exactly when the binary search over the starts maps <c>start + offset</c> back to (document, offset).</summary>
    public static bool IsLetterOfDocument(long[] starts, int[] lengths, int document, long offset)
        => document >= 0 && document < starts.Length && offset >= 0 && TryDocumentOfByBinarySearch(starts, lengths, starts[document] + offset, out int d, out long o) && d == document && o == offset;

    /// <summary>The hits by a scan of the separated text, each position mapped by the binary search; an empty pattern and a pattern that holds the separator are refused.</summary>
    public static IReadOnlyList<DocHit> HitsByTheSeparatedText(CollectionLayout layout, string pattern, OracleStrandMode mode, OracleAlphabet alphabet)
    {
        if (pattern.Length == 0) throw new ArgumentException("The pattern is empty.", nameof(pattern));
        if (layout.Separator is { } separator && pattern.Contains(separator)) throw new ArgumentException($"The pattern holds the separator letter '{separator}'.", nameof(pattern));
        bool rna = alphabet.Name == "Rna";
        string text = string.Join(layout.Separator is { } s ? s.ToString() : string.Empty, layout.Documents);
        long[] starts = Starts(layout.Documents, layout.Separator);
        var hits = new List<DocHit>();
        void Scan(string word, OracleStrand strand)
        {
            for (int p = 0; p + word.Length <= text.Length; p++)
            {
                if (string.CompareOrdinal(text, p, word, 0, word.Length) != 0) continue;
                if (!TryDocumentOfByBinarySearch(starts, layout.Lengths, p, out int d, out long o)) continue;
                hits.Add(new DocHit(d, o, strand, strand == OracleStrand.Forward ? o : layout.Lengths[d] - (o + pattern.Length)));
            }
        }

        if (mode != OracleStrandMode.Reverse) Scan(pattern, OracleStrand.Forward);
        if (mode != OracleStrandMode.Forward) Scan(IupacTwin.ReverseComplement(pattern, rna), OracleStrand.Reverse);
        return hits;
    }

    /// <summary>The distinct documents of the hits, ascending, by a stamp array (one entry per document, set to the current version).</summary>
    public static IReadOnlyList<int> ListDocumentsByStampArray(CollectionLayout layout, IReadOnlyList<DocHit> hits)
    {
        var stamp = new int[layout.Count];
        const int version = 1;
        foreach (DocHit h in hits) stamp[h.Document] = version;
        var result = new List<int>();
        for (int k = 0; k < stamp.Length; k++)
        {
            if (stamp[k] == version) result.Add(k);
        }

        return result;
    }

    /// <summary>The number of distinct documents of the hits by a stamp array (a counter that counts a document the first time it is stamped).</summary>
    public static int CountDocumentsByStampArray(CollectionLayout layout, IReadOnlyList<DocHit> hits)
    {
        var stamp = new int[layout.Count];
        const int version = 7;
        int count = 0;
        foreach (DocHit h in hits)
        {
            if (stamp[h.Document] == version) continue;
            stamp[h.Document] = version;
            count++;
        }

        return count;
    }

    /// <summary>The occurrences that lie inside one document, by the scan of each document.</summary>
    public static IReadOnlyList<BorderHit> BorderFilteredByDocumentScan(CollectionLayout legacy, string pattern)
    {
        long[] starts = Starts(legacy.Documents, null);
        var kept = new List<BorderHit>();
        for (int k = 0; k < legacy.Count; k++)
        {
            string d = legacy.Documents[k];
            for (int o = 0; o + pattern.Length <= d.Length; o++)
            {
                if (string.CompareOrdinal(d, o, pattern, 0, pattern.Length) == 0) kept.Add(new BorderHit(starts[k] + o, k, o));
            }
        }

        return kept;
    }

    /// <summary>The k-common substrings by a traversal by length: for each length from the longest document down, the number of documents that hold each substring of that length.</summary>
    public static KCommonResult KCommonByLength(IReadOnlyList<string> documents)
    {
        int k = documents.Count;
        int longest = documents.Max(d => d.Length);
        var lengths = new int[k + 1];
        var sets = new string[k + 1][];
        sets[0] = [];
        var resolved = new bool[k + 1];
        for (int q = 1; q <= k; q++) sets[q] = [];
        for (int len = longest; len >= 1 && resolved.Skip(1).Any(r => !r); len--)
        {
            var holders = new Dictionary<string, int>(StringComparer.Ordinal);
            foreach (string d in documents)
            {
                var here = new HashSet<string>(StringComparer.Ordinal);
                for (int i = 0; i + len <= d.Length; i++) here.Add(d.Substring(i, len));
                foreach (string s in here) holders[s] = holders.GetValueOrDefault(s) + 1;
            }

            int top = holders.Count == 0 ? 0 : holders.Values.Max();
            for (int q = 1; q <= Math.Min(top, k); q++)
            {
                if (resolved[q]) continue;
                resolved[q] = true;
                lengths[q] = len;
                sets[q] = [.. holders.Where(e => e.Value >= q).Select(e => e.Key).Order(StringComparer.Ordinal)];
            }
        }

        lengths[0] = lengths[1];
        return new KCommonResult(lengths, sets);
    }
}
