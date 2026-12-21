namespace SuffixTree.Esa.Tests.S3;

/// <summary>The result of the matching statistics of a query: for every start <c>i</c> the length, the number of occurrences and the occurrences of the longest prefix of <c>Q[i..]</c> that occurs in the text.</summary>
public sealed class MsResult
{
    /// <summary>Creates a result; <paramref name="positions"/> is null when the positions were not asked for.</summary>
    public MsResult(int[] lengths, int[] counts, int[][]? positions)
    {
        Lengths = lengths;
        Counts = counts;
        HasPositions = positions is not null;
        Positions = positions ?? [];
    }

    /// <summary><c>ms[i]</c>: the length of the longest prefix of <c>Q[i..]</c> that occurs in the text (0 when the letter does not occur).</summary>
    public int[] Lengths { get; }

    /// <summary>The number of occurrences of that prefix in the text; 0 when the length is 0.</summary>
    public int[] Counts { get; }

    /// <summary>The ascending start positions of the occurrences (empty when the length is 0); empty array when <see cref="HasPositions"/> is false.</summary>
    public int[][] Positions { get; }

    /// <summary>Whether the positions were computed.</summary>
    public bool HasPositions { get; }

    /// <summary>The total number of positions held.</summary>
    public long PositionTotal => Positions.Sum(p => (long)p.Length);

    /// <summary>The first difference with <paramref name="other"/> as text, or null when equal (positions are compared when both have them).</summary>
    public string? FirstDifference(MsResult other)
    {
        if (Lengths.Length != other.Lengths.Length) return $"{Lengths.Length} values against {other.Lengths.Length}";
        for (int i = 0; i < Lengths.Length; i++)
        {
            if (Lengths[i] != other.Lengths[i]) return $"ms[{i}] = {Lengths[i]} against {other.Lengths[i]}";
            if (Counts[i] != other.Counts[i]) return $"count[{i}] = {Counts[i]} against {other.Counts[i]}";
            if (HasPositions && other.HasPositions && !Positions[i].AsSpan().SequenceEqual(other.Positions[i]))
                return $"positions[{i}] = [{string.Join(',', Positions[i])}] against [{string.Join(',', other.Positions[i])}]";
        }

        return null;
    }
}

/// <summary>
/// S3.1 definition D1 (DEFINITIONS.md section 1): matching statistics by brute force.
/// Input: a text T (n &gt;= 0) and a query Q (L &gt;= 0), arbitrary strings, letters compared by ordinal value.
/// Output: for i = 0 .. L - 1, <c>ms[i]</c> = the largest l (0 &lt;= l &lt;= L - i) such that Q[i..i+l) occurs in T (l = 0 always qualifies, also for an empty T),
/// <c>count[i]</c> = the number of occurrences of Q[i..i+ms[i]) in T (overlapping ones included), and <c>positions[i]</c> = those start positions, ascending.
/// <b>count[i] = 0 and positions[i] empty when ms[i] = 0</b> (the oracle does not say "n + 1 occurrences of the empty string"; S3.4 maps its interval of the empty match to this).
/// Order: ascending positions. Ties: none (a maximum and a full list). Edge cases: the empty query gives empty arrays; a query longer than the text is allowed (ms[i] &lt;= n);
/// an empty text gives zeros; N and the IUPAC letters are ordinary letters; nothing is case-folded.
/// The brute force: for each i, for each r, the length of the common prefix of Q[i..] and T[r..]; ms[i] is the largest, count[i] the number of r that reach it.
/// </summary>
public static class MatchingStatisticsByDefinition
{
    /// <summary>The matching statistics of <paramref name="query"/> against <paramref name="text"/>; with <paramref name="positions"/> false the positions are not kept (counts only).</summary>
    public static MsResult Compute(string text, string query, bool positions = true)
    {
        ArgumentNullException.ThrowIfNull(text);
        ArgumentNullException.ThrowIfNull(query);
        int n = text.Length, length = query.Length;
        var lengths = new int[length];
        var counts = new int[length];
        var all = new int[length][];
        for (int i = 0; i < length; i++)
        {
            int best = 0;
            for (int r = 0; r < n; r++)
                best = Math.Max(best, CommonPrefix(text, r, query, i));
            lengths[i] = best;
            if (best == 0)
            {
                all[i] = [];
                continue;
            }

            var found = new List<int>();
            int count = 0;
            for (int r = 0; r < n; r++)
            {
                if (CommonPrefix(text, r, query, i) < best) continue;
                count++;
                if (positions) found.Add(r);
            }

            counts[i] = count;
            all[i] = [.. found];
        }

        return new MsResult(lengths, counts, positions ? all : null);
    }

    private static int CommonPrefix(string a, int ia, string b, int ib)
    {
        int k = 0;
        while (ia + k < a.Length && ib + k < b.Length && a[ia + k] == b[ib + k]) k++;
        return k;
    }
}
