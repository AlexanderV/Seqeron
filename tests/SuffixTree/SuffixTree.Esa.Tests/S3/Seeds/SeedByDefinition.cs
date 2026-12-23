namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>A seed of the brute force: the query interval, its number of occurrences in the text, the ascending text positions and whether it comes from re-seeding.</summary>
internal sealed record OracleSeed(int QueryStart, int Length, int Count, int[] Positions, bool IsReseed);

/// <summary>
/// The seeds of a query by definition (work package S3.5), written from the substring relation alone: no matching statistics, no suffix structure. The occurrences of every query interval are counted by scanning the text, and the
/// supermaximal intervals are those of a family that no other member of the family contains (Li's definition, the same method as <c>SmemByDefinition.ByLiDefinition</c>).
/// <list type="bullet">
/// <item><b>First pass:</b> the family is the query intervals that occur at least <c>minOccurrences</c> times; the seeds are its inclusion-maximal members of length at least <c>minLength</c>.</item>
/// <item><b>Re-seeding</b> is the second pass of bwa-mem and bwa-mem2 (public sources: <c>lh3/bwa</c>, <c>bwamem.c</c>, <c>mem_collect_intv</c>, and <c>bwa-mem2/bwa-mem2</c>, <c>src/bwamem.cpp</c>, <c>mem_collect_smem</c>; the
/// parameters of <c>mem_opt_init</c> are <c>split_factor</c> 1.5 and <c>split_width</c> 10): with <c>split_len = (int)(min_seed_len * split_factor + .499)</c>, every first-pass seed of length at least <c>split_len</c> and of at most
/// <c>split_width</c> occurrences is re-seeded from its middle <c>x = (start + end) / 2</c> with <c>min_intv = occurrences + 1</c> (<c>bwt_smem1</c>: the supermaximal matches that cover <c>x</c> and occur at least <c>min_intv</c>
/// times); those of length at least <c>min_seed_len</c> are added; only the seeds of the first pass are re-seeded, and duplicates are kept. In words of the definition: the members of the family of intervals that contain <c>x</c> and
/// occur at least <c>count + 1</c> times that no other such member contains. <b>One difference from the program, stated:</b> <c>bwt_smem1a</c> applies <c>min_intv</c> only where the interval size changes, so when the single letter at <c>x</c>
/// occurs fewer than <c>min_intv</c> times it can still return a match; the definition (and the product) returns no such match.</item>
/// </list>
/// <b>The order</b> is the order of the product: the first-pass seeds by ascending start; the re-seeds of a seed with middle <c>x</c> (by ascending start) after the first-pass seed that starts at <c>x</c>, if any, and before any
/// seed that starts after <c>x</c>.
/// </summary>
internal static class SeedByDefinition
{
    /// <summary>The occurrences above which a long seed is not re-seeded (<c>split_width</c>).</summary>
    internal const int SplitWidth = 10;

    internal static List<OracleSeed> Find(string text, string query, int minLength, int minOccurrences = 1, double reseedFactor = 0)
    {
        int length = query.Length;
        int[,] count = Occurrences(text, query);
        var first = new SortedDictionary<int, int>(); // start -> end of the seeds of the first pass (two of them never share a start)
        foreach ((int s, int e) in Maximal(length, (s, e) => count[s, e] >= minOccurrences))
        {
            if (e - s >= minLength) first.Add(s, e);
        }

        long splitLength = (long)((minLength * reseedFactor) + 0.499);
        var pending = new List<(int Middle, List<OracleSeed> Seeds)>();
        var result = new List<OracleSeed>();
        for (int i = 0; i < length; i++)
        {
            if (first.TryGetValue(i, out int end))
            {
                result.Add(Seed(text, query, count, i, end, false));
                if (reseedFactor > 0 && end - i >= splitLength && count[i, end] <= SplitWidth)
                {
                    int x = (i + end) / 2;
                    int k = count[i, end] + 1;
                    List<OracleSeed> again = [.. Maximal(length, (s, e) => s <= x && x < e && count[s, e] >= k).Where(v => v.End - v.Start >= minLength).Select(v => Seed(text, query, count, v.Start, v.End, true))];
                    pending.Add((x, again));
                }
            }

            foreach ((int Middle, List<OracleSeed> Seeds) p in pending.Where(p => p.Middle == i).ToList()) result.AddRange(p.Seeds);
        }

        return result;
    }

    /// <summary><c>count[s, e]</c>: the number of occurrences of <c>query[s..e)</c> in the text (overlapping ones included), for <c>0 &lt;= s &lt; e &lt;= query.Length</c>.</summary>
    private static int[,] Occurrences(string text, string query)
    {
        int length = query.Length;
        var count = new int[length + 1, length + 1];
        var positions = new List<int>();
        for (int s = 0; s < length; s++)
        {
            positions.Clear();
            for (int p = 0; p < text.Length; p++)
            {
                if (text[p] == query[s]) positions.Add(p);
            }

            for (int e = s + 1; e <= length && positions.Count > 0; e++)
            {
                int offset = e - s - 1;
                if (offset > 0) positions.RemoveAll(p => p + offset >= text.Length || text[p + offset] != query[e - 1]);
                count[s, e] = positions.Count;
            }
        }

        return count;
    }

    /// <summary>The members of the family <c>{(s, e): member(s, e)}</c> that no other member contains, by ascending start (each member is tested against the union of all members that start at or before it and end at or after it).</summary>
    private static List<(int Start, int End)> Maximal(int length, Func<int, int, bool> member)
    {
        var above = new bool[length + 2, length + 2];
        var result = new List<(int Start, int End)>();
        for (int s = 0; s < length; s++)
        {
            for (int e = length; e > s; e--)
            {
                bool contained = (s > 0 && above[s - 1, e]) || (e < length && above[s, e + 1]);
                bool isMember = member(s, e);
                above[s, e] = isMember || contained;
                if (isMember && !contained) result.Add((s, e));
            }
        }

        return result;
    }

    private static OracleSeed Seed(string text, string query, int[,] count, int start, int end, bool reseed)
    {
        var positions = new List<int>();
        string word = query[start..end];
        for (int p = 0; p + word.Length <= text.Length; p++)
        {
            if (string.CompareOrdinal(text, p, word, 0, word.Length) == 0) positions.Add(p);
        }

        Assert.That(positions, Has.Count.EqualTo(count[start, end]), "the oracle counts and lists the same occurrences");
        return new OracleSeed(start, end - start, positions.Count, [.. positions], reseed);
    }
}
