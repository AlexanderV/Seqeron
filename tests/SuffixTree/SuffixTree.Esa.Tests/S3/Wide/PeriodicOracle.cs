namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>
/// The text of the three families of the <c>Large</c> category as a pure function (work package S3.3): <c>a^n</c> (period 1, <c>K = -1</c>), <c>(ab)^m</c> (period 2, <c>K = 1</c>) and <c>(a^k b)*</c> truncated to n (period k + 1, <c>K = k</c>):
/// the symbol at <c>i</c> is <c>b</c> when <c>i mod P = K</c>, else <c>a</c>.
/// </summary>
internal sealed record PeriodicText(long N, long P, long K)
{
    internal static PeriodicText APower(long n) => new(n, 1, -1);

    internal static PeriodicText Ab(long n) => new(n, 2, 1);

    internal static PeriodicText AkB(long n, long k) => new(n, k + 1, k);

    /// <summary>The symbol of the infinite word at <paramref name="i"/> (<c>i &gt;= 0</c>).</summary>
    internal char Inf(long i) => K >= 0 && i % P == K ? 'b' : 'a';

    /// <summary>A prefix-aligned substring of the infinite word.</summary>
    internal string Word(long start, long length)
    {
        var c = new char[length];
        for (long i = 0; i < length; i++) c[i] = Inf(start + i);
        return new string(c);
    }

    /// <summary>Writes the infinite word from <paramref name="start"/> into <paramref name="into"/> (a chunk of a long query: no allocation).</summary>
    internal void Fill(long start, Span<char> into)
    {
        for (int i = 0; i < into.Length; i++) into[i] = Inf(start + i);
    }

    internal string Materialize() => Word(0, N);

    public override string ToString() => K < 0 ? $"a^{N}" : K == 1 && P == 2 ? $"(ab)^{N / 2}" : $"(a^{K} b)* n={N}";
}

/// <summary>A class of matches of one query start: the text starts <c>phase + t * P</c> for <c>t = 0 .. TMax</c>, each of length <c>min(N - r, Lce)</c>.</summary>
internal readonly record struct MemGroup(long Query, long Phase, long TMax, long Lce, long N, long P)
{
    internal long Count => TMax + 1;

    internal long R(long t) => Phase + (t * P);

    internal long Len(long t) => Math.Min(N - R(t), Lce);
}

/// <summary>The summary that matches at 2^31 symbols are compared by.</summary>
internal sealed record MemSummary(long Count, Int128 SumText, Int128 SumQuery, Int128 SumLength, List<WideMatch> First, List<WideMatch> Last);

/// <summary>One end of a longest common substring in the query: its start, and the count, the sum, the least and the greatest of the text positions of the substring.</summary>
internal readonly record struct LcsGroup(long Query, long Count, Int128 SumText, long MinText, long MaxText);

/// <summary>
/// The closed forms of the matches of a query against a periodic text, written from the definitions (work package S3.3, registered row R3): the longest common extension of the infinite word from a phase with a suffix of the
/// query, the maximal matches as arithmetic progressions of text starts per (query start, phase), the longest common substring from the same extensions. They are checked against the by-definition code at n up to a few hundred
/// (<see cref="WideLargeSelfTests"/>) and then used at n = 2^31 + 10 and 2^32 + 10, where no by-definition code can run.
/// </summary>
internal static class PeriodicOracle
{
    internal static long LceInf(PeriodicText t, long phase, string q, long from)
    {
        long i = 0;
        while (from + i < q.Length && t.Inf(phase + i) == q[(int)(from + i)]) i++;
        return i;
    }

    /// <summary>The groups of the maximal exact matches of at least <paramref name="min"/> symbols (left- and right-maximal, every text occurrence).</summary>
    internal static List<MemGroup> MemGroups(PeriodicText t, string q, long min)
    {
        var groups = new List<MemGroup>();
        long phases = Math.Min(t.P, t.N);
        for (int s = 0; s < q.Length; s++)
        {
            for (long phase = 0; phase < phases; phase++)
            {
                long lce = LceInf(t, phase, q, s);
                if (lce < min || t.N - phase < min) continue;
                long tMax = (t.N - min - phase) / t.P;
                bool leftOk = s == 0 || t.Inf(phase + t.P - 1) != q[s - 1];
                if (leftOk) groups.Add(new MemGroup(s, phase, tMax, lce, t.N, t.P));
                else if (phase == 0) groups.Add(new MemGroup(s, 0, 0, lce, t.N, t.P));
            }
        }

        return groups;
    }

    /// <summary>Every match, ascending by query start and then by text start (only for a text of a few thousand symbols).</summary>
    internal static List<WideMatch> Explicit(PeriodicText t, string q, long min)
    {
        var all = new List<WideMatch>();
        foreach (MemGroup g in MemGroups(t, q, min))
        {
            for (long x = 0; x <= g.TMax; x++) all.Add(new WideMatch(g.R(x), g.Query, g.Len(x)));
        }

        all.Sort(static (a, b) => a.PositionInQuery != b.PositionInQuery ? a.PositionInQuery.CompareTo(b.PositionInQuery) : a.PositionInText.CompareTo(b.PositionInText));
        return all;
    }

    private static Int128 SumOfT(long from, long to) => from > to ? 0 : ((Int128)(from + to)) * (to - from + 1) / 2;

    internal static MemSummary Summary(List<MemGroup> groups)
    {
        long count = 0;
        Int128 sumText = 0, sumQuery = 0, sumLength = 0;
        foreach (MemGroup g in groups)
        {
            long c = g.Count;
            count += c;
            sumText += ((Int128)g.Phase * c) + ((Int128)g.P * SumOfT(0, g.TMax));
            sumQuery += (Int128)g.Query * c;
            long full = (g.N - g.Phase - g.Lce) >= 0 ? Math.Min(g.TMax, (g.N - g.Phase - g.Lce) / g.P) + 1 : 0;
            sumLength += (Int128)g.Lce * full;
            long tail = c - full;
            sumLength += ((Int128)tail * (g.N - g.Phase)) - ((Int128)g.P * SumOfT(full, g.TMax));
        }

        return new MemSummary(count, sumText, sumQuery, sumLength, Extreme(groups, first: true), Extreme(groups, first: false));
    }

    /// <summary>The first (or last) 16 matches in the order of the query start and then of the text start.</summary>
    private static List<WideMatch> Extreme(List<MemGroup> groups, bool first)
    {
        var picked = new List<WideMatch>();
        foreach (IGrouping<long, MemGroup> byQuery in (first ? groups.GroupBy(g => g.Query).OrderBy(x => x.Key) : groups.GroupBy(g => g.Query).OrderByDescending(x => x.Key)))
        {
            var candidates = new List<WideMatch>();
            foreach (MemGroup g in byQuery)
            {
                for (long x = 0; x < Math.Min(16, g.Count); x++)
                {
                    long t = first ? x : g.TMax - x;
                    candidates.Add(new WideMatch(g.R(t), g.Query, g.Len(t)));
                }
            }

            candidates.Sort(static (a, b) => a.PositionInText.CompareTo(b.PositionInText));
            if (!first) candidates.Reverse();
            picked.AddRange(candidates.Take(16 - picked.Count));
            if (picked.Count >= 16) break;
        }

        if (!first) picked.Reverse();
        return picked;
    }

    /// <summary>The length of the longest common substring and its ends in the query, with the summary of the text positions of each.</summary>
    internal static (long Length, List<LcsGroup> Ends) Lcs(PeriodicText t, string q)
    {
        long phases = Math.Min(t.P, t.N);
        long best = 0;
        var lce = new long[q.Length][];
        for (int s = 0; s < q.Length; s++)
        {
            lce[s] = new long[phases];
            for (long phase = 0; phase < phases; phase++)
            {
                lce[s][phase] = LceInf(t, phase, q, s);
                best = Math.Max(best, Math.Min(t.N - phase, lce[s][phase]));
            }
        }

        var ends = new List<LcsGroup>();
        if (best == 0) return (0, ends);
        for (int s = 0; s < q.Length; s++)
        {
            long count = 0, min = long.MaxValue, max = 0;
            Int128 sum = 0;
            for (long phase = 0; phase < phases; phase++)
            {
                if (lce[s][phase] < best || t.N - phase < best) continue;
                long tMax = (t.N - best - phase) / t.P;
                count += tMax + 1;
                sum += ((Int128)phase * (tMax + 1)) + ((Int128)t.P * SumOfT(0, tMax));
                min = Math.Min(min, phase);
                max = Math.Max(max, phase + (tMax * t.P));
            }

            if (count > 0) ends.Add(new LcsGroup(s, count, sum, min, max));
        }

        return (best, ends);
    }
    /// <summary>Whether <c>q[start .. start + len)</c> occurs in the text at the text position <paramref name="at"/> (every symbol compared).</summary>
    internal static bool OccursAt(PeriodicText t, long at, string q, long start, long len)
    {
        if (at < 0 || at + len > t.N) return false;
        for (long j = 0; j < len; j++)
        {
            if (t.Inf(at + j) != q[(int)(start + j)]) return false;
        }

        return true;
    }

    /// <summary>Whether <c>q[start .. start + len)</c> occurs in the text at all: its first <c>b</c> fixes the phase (the period of every family is K + 1 or the text is <c>a^n</c>), a word without <c>b</c> can only start at 0; the word must end inside the text.</summary>
    internal static bool Occurs(PeriodicText t, string q, long start, long len)
    {
        if (len == 0) return true;
        int first = q.IndexOf('b', (int)start, (int)len);
        long phase = first < 0 || t.K < 0 ? 0 : (((t.K - (first - start)) % t.P) + t.P) % t.P;
        return OccursAt(t, phase, q, start, len);
    }

    /// <summary>The anchors of a query, from the definition in the documentation of <c>FindExactMatchAnchors</c>: with ms(i) the length of the longest suffix of <c>q[0 .. i]</c> that occurs in the text, one anchor per maximal run of indexes with ms(i) at least the minimum, at the first peak of ms in the run (query start, length).</summary>
    internal static List<(long Query, long Length)> Anchors(PeriodicText t, string q, long min)
    {
        var anchors = new List<(long, long)>();
        long ms = 0, peak = 0, peakEnd = -1;
        for (int i = 0; i < q.Length; i++)
        {
            ms = Math.Min(ms + 1, i + 1);
            while (ms > 0 && !Occurs(t, q, i - ms + 1, ms)) ms--;
            if (ms >= min)
            {
                if (ms > peak)
                {
                    peak = ms;
                    peakEnd = i;
                }
            }
            else if (peak >= min)
            {
                anchors.Add((peakEnd - peak + 1, peak));
                peak = 0;
                peakEnd = -1;
            }
        }

        if (peak >= min) anchors.Add((peakEnd - peak + 1, peak));
        return anchors;
    }
}
