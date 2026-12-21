using SuffixTree;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>A query interval <c>[Start, Start + Length)</c>.</summary>
public readonly record struct QueryInterval(int Start, int Length);

/// <summary>A supermaximal exact match with its occurrences in the text (the seed output of S3.5).</summary>
public sealed class SmemHit
{
    /// <summary>Creates a hit.</summary>
    public SmemHit(int queryStart, int length, int[] positions)
    {
        QueryStart = queryStart;
        Length = length;
        Positions = positions;
    }

    /// <summary>The start of the interval in the query.</summary>
    public int QueryStart { get; }

    /// <summary>The length of the interval.</summary>
    public int Length { get; }

    /// <summary>The number of occurrences of the interval's string in the text.</summary>
    public int Count => Positions.Length;

    /// <summary>The ascending start positions of those occurrences.</summary>
    public int[] Positions { get; }
}

/// <summary>
/// S3.1 definition D2 (DEFINITIONS.md section 2): the supermaximal exact matches (SMEM) of a query against a text, with a minimum length, in three separate implementations.
/// Input: T, Q and <c>minLength &gt;= 1</c> (a smaller value is refused). Output: query intervals (start, length) sorted by start (two SMEMs never share a start); <see cref="Hits"/> adds
/// the count and the ascending positions of each interval's string in T.
/// (i) <see cref="ByLiDefinition"/>: F = all query intervals (i, j) whose string occurs in T; an element is supermaximal when no other element contains it; SMEM = the supermaximal elements of length &gt;= minLength.
/// (ii) <see cref="ByRuleOnMs"/>: (i, i + ms[i]) when ms[i] &gt;= max(1, minLength) and i + ms[i] exceeds (i - 1) + ms[i - 1] (the right end of "-1" is 0).
/// (iii) <see cref="ByMemContainment"/>: the query intervals of <c>FindMaximalExactMatchesByDefinition(T, Q, 1)</c> that no other such interval strictly contains, of length &gt;= minLength.
/// The three give the same set (ADR-006 section 4, M6), and a minimum length commutes with each. Edge cases: the empty query and an empty text give the empty list.
/// </summary>
public static class SmemByDefinition
{
    /// <summary>(i) Li's definition over all occurring query intervals.</summary>
    public static IReadOnlyList<QueryInterval> ByLiDefinition(string text, string query, int minLength)
    {
        ArgumentNullException.ThrowIfNull(text);
        ArgumentNullException.ThrowIfNull(query);
        ArgumentOutOfRangeException.ThrowIfLessThan(minLength, 1);
        int length = query.Length;
        // member[i, j]: Q[i..j) occurs in T. above[i, j]: some member (i', j') has i' <= i and j' >= j (the interval itself included).
        // (i, j) is strictly contained in another member exactly when above[i - 1, j] or above[i, j + 1] holds, because above is the union over the members that start at or before i and end at or after j.
        var member = new bool[length + 2, length + 2];
        for (int i = 0; i < length; i++)
        {
            for (int j = i + 1; j <= length; j++)
                member[i, j] = text.AsSpan().IndexOf(query.AsSpan(i, j - i), StringComparison.Ordinal) >= 0;
        }

        var above = new bool[length + 2, length + 2];
        for (int i = 0; i < length; i++)
        {
            for (int j = length; j > i; j--)
                above[i, j] = member[i, j] || (i > 0 && above[i - 1, j]) || above[i, j + 1];
        }

        var result = new List<QueryInterval>();
        for (int i = 0; i < length; i++)
        {
            for (int j = i + 1; j <= length; j++)
            {
                if (!member[i, j] || j - i < minLength) continue;
                bool contained = (i > 0 && above[i - 1, j]) || above[i, j + 1];
                if (!contained) result.Add(new QueryInterval(i, j - i));
            }
        }

        return result;
    }

    /// <summary>(ii) The rule on ms[]: the interval of start i is an SMEM when its right end exceeds the right end of the interval of start i - 1.</summary>
    public static IReadOnlyList<QueryInterval> ByRuleOnMs(int[] lengths, int minLength)
    {
        ArgumentNullException.ThrowIfNull(lengths);
        ArgumentOutOfRangeException.ThrowIfLessThan(minLength, 1);
        var result = new List<QueryInterval>();
        int previousEnd = 0;
        for (int i = 0; i < lengths.Length; i++)
        {
            int end = i + lengths[i];
            if (lengths[i] >= minLength && end > previousEnd) result.Add(new QueryInterval(i, lengths[i]));
            previousEnd = end;
        }

        return result;
    }

    /// <summary>(iii) The MEM intervals that no other MEM interval strictly contains.</summary>
    public static IReadOnlyList<QueryInterval> ByMemContainment(string text, string query, int minLength)
    {
        ArgumentNullException.ThrowIfNull(text);
        ArgumentNullException.ThrowIfNull(query);
        ArgumentOutOfRangeException.ThrowIfLessThan(minLength, 1);
        IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> mems = SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(new StringTextSource(text), query, 1);
        // distinct intervals by start ascending, end descending: an interval is strictly contained in another exactly when an earlier one reaches at least its end
        (int Start, int End)[] intervals = [.. mems.Select(m => (m.PositionInQuery, m.PositionInQuery + m.Length)).Distinct().OrderBy(x => x.Item1).ThenByDescending(x => x.Item2)];
        var result = new List<QueryInterval>();
        int reach = int.MinValue;
        foreach ((int start, int end) in intervals)
        {
            if (reach < end && end - start >= minLength) result.Add(new QueryInterval(start, end - start));
            reach = Math.Max(reach, end);
        }

        return result;
    }

    /// <summary>The SMEMs of Li's definition with the count and the positions of each string in the text.</summary>
    public static IReadOnlyList<SmemHit> Hits(string text, string query, int minLength)
    {
        var hits = new List<SmemHit>();
        foreach (QueryInterval iv in ByLiDefinition(text, query, minLength))
        {
            var positions = new List<int>();
            for (int r = 0; r + iv.Length <= text.Length; r++)
            {
                if (string.CompareOrdinal(text, r, query, iv.Start, iv.Length) == 0) positions.Add(r);
            }

            hits.Add(new SmemHit(iv.Start, iv.Length, [.. positions]));
        }

        return hits;
    }
}
