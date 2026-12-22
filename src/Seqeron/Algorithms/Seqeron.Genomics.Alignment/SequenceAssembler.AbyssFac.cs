using System.Globalization;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R16-WP7 (A23-4): ABySS 2.3.7 abyss-fac (bin/abyss-fac, Common/Histogram.h printContiguityStats),
// verified against the real binary (apt abyss 2.3.7) on random FASTA sets (see tools/review/oracles/B10/abyss_fac_real_oracle.py).

/// <summary>A sequence as read by <c>abyss-fac</c>: the residues and the FASTA comment (text after the first blank of the header).</summary>
/// <param name="Sequence">The residues.</param>
/// <param name="Comment">The header comment; <c>1:Y:…</c>-style (Illumina filtered, chastity) records are dropped by default.</param>
public sealed record AbyssFacSequence(string Sequence, string? Comment = null);

/// <summary>One row of <c>abyss-fac</c> output.</summary>
/// <param name="Count"><c>n</c>: sequences read (after the chastity filter).</param>
/// <param name="CountAtLeastMin"><c>n:500</c>: sequences with at least the minimum length.</param>
/// <param name="L50"><c>L50</c>: the number of sequences with length ≥ N50.</param>
/// <param name="Min"><c>min</c>: shortest counted sequence.</param>
/// <param name="N75"><c>N75</c>: weighted 25th percentile.</param>
/// <param name="N50"><c>N50</c>: weighted median (smallest length whose ascending cumulative length reaches ⌈50% of the total⌉).</param>
/// <param name="N25"><c>N25</c>: weighted 75th percentile.</param>
/// <param name="ESize"><c>E-size</c>: expected contig size, ⌊Σ l²/Σ l⌋.</param>
/// <param name="Max"><c>max</c>: longest sequence.</param>
/// <param name="Sum"><c>sum</c>: total length.</param>
/// <param name="LG50"><c>LG50</c> (genome size given): sequences with length ≥ NG50.</param>
/// <param name="NG50"><c>NG50</c> (genome size given).</param>
public sealed record AbyssContiguity(
    int Count, int CountAtLeastMin, int L50, int Min, int N75, int N50, int N25, int ESize, int Max, long Sum, int? LG50, int? NG50);

public static partial class SequenceAssembler
{
    /// <summary>
    /// ABySS 2.3.7 <c>abyss-fac</c> contiguity statistics. Differences from <see cref="CalculateStats(IReadOnlyList{string}, int)"/> (the QUAST
    /// definition): the length of a sequence counts only <c>ACGT</c> (either case) unless <paramref name="countAmbiguous"/>; sequences shorter
    /// than <paramref name="minLength"/> are ignored for every statistic but <c>n</c>; <c>N50</c> is the <i>smallest</i> length whose
    /// <i>ascending</i> cumulative length reaches ⌈0.5·sum⌉ (computed in single precision as the original does), which differs from QUAST's
    /// descending rule when the cumulative length hits exactly half; <c>L50</c> counts the sequences with length ≥ N50 (ties included).
    /// </summary>
    /// <param name="sequences">Records (sequence and FASTA comment).</param>
    /// <param name="minLength"><c>-s</c>: ignore sequences shorter than this (default 500).</param>
    /// <param name="genomeSize"><c>-G</c>: expected genome size for NG50/LG50 (0 = disabled).</param>
    /// <param name="countAmbiguous"><c>--count-ambig</c>: count every residue, not only ACGT.</param>
    /// <param name="trimMasked"><c>--trim-masked</c>: trim lower-case (masked) residues from both ends before measuring.</param>
    /// <param name="chastity"><c>--chastity</c> (default): discard records whose comment is <c>N:Y:…</c> (Illumina filtered).</param>
    public static AbyssContiguity CalculateAbyssContiguity(
        IEnumerable<AbyssFacSequence> sequences, int minLength = 500, long genomeSize = 0,
        bool countAmbiguous = false, bool trimMasked = false, bool chastity = true)
    {
        ArgumentNullException.ThrowIfNull(sequences);
        ArgumentOutOfRangeException.ThrowIfNegative(minLength);
        ArgumentOutOfRangeException.ThrowIfNegative(genomeSize);

        var all = new List<int>();
        foreach (var rec in sequences)
        {
            ArgumentNullException.ThrowIfNull(rec);
            ArgumentNullException.ThrowIfNull(rec.Sequence);
            if (chastity && IsUnchaste(rec.Comment)) continue;
            all.Add(AbyssFacLength(rec.Sequence, countAmbiguous, trimMasked));
        }

        return AbyssContiguityOf(all, minLength, genomeSize);
    }

    /// <summary>The <c>abyss-fac</c> / <c>printContiguityStats</c> statistics of a histogram of lengths (<c>Histogram</c> of <c>Common/Histogram.h</c>), as used by <c>MergePaths</c> and <c>PathConsensus</c> for their report.</summary>
    internal static AbyssContiguity CalculateAbyssContiguityFromLengths(IEnumerable<int> lengths, int minLength = 500, long genomeSize = 0)
    {
        ArgumentNullException.ThrowIfNull(lengths);
        return AbyssContiguityOf(lengths.ToList(), minLength, genomeSize);
    }

    private static AbyssContiguity AbyssContiguityOf(List<int> all, int minLength, long genomeSize)
    {
        var kept = all.Where(l => l >= minLength).ToList();
        kept.Sort();
        ulong sum = 0;
        foreach (int l in kept) sum += (ulong)l;

        int N50Of(float p) => AbyssArgMin(kept, (ulong)MathF.Ceiling(p * (float)sum));
        int n50 = N50Of(0.5f);
        int min = kept.Count == 0 ? 0 : kept[0];
        int max = kept.Count == 0 ? 0 : kept[^1];
        double e = 0;
        foreach (var g in kept.GroupBy(l => l)) e += (double)g.Key * g.Key * g.Count() / (double)sum;
        int Ge(int x) => kept.Count(l => l >= x);

        int? lg50 = null, ng50 = null;
        if (genomeSize > 0)
        {
            ulong half = (ulong)genomeSize / 2;
            int ng = sum < half ? min : AbyssArgMin(kept, sum - half);
            ng50 = ng;
            lg50 = Ge(ng);
        }

        return new AbyssContiguity(all.Count, kept.Count, Ge(n50), min, N50Of(1 - 0.75f), n50, N50Of(1 - 0.25f),
            sum == 0 ? 0 : (int)(uint)e, max, (long)sum, lg50, ng50);
    }

    /// <summary>The records of <see cref="CalculateAbyssContiguity(IEnumerable{AbyssFacSequence}, int, long, bool, bool, bool)"/> from plain sequences (no comments).</summary>
    public static AbyssContiguity CalculateAbyssContiguity(IEnumerable<string> sequences, int minLength = 500, long genomeSize = 0,
        bool countAmbiguous = false, bool trimMasked = false)
    {
        ArgumentNullException.ThrowIfNull(sequences);
        return CalculateAbyssContiguity(sequences.Select(s => new AbyssFacSequence(s)), minLength, genomeSize, countAmbiguous, trimMasked);
    }

    /// <summary>Chastity filter of the ABySS FASTA reader: a comment of the form <c>&lt;read&gt;:Y:…</c> marks a filtered record.</summary>
    private static bool IsUnchaste(string? comment)
        => comment is { Length: >= 3 } && char.IsAsciiDigit(comment[0]) && comment[1] == ':' && comment[2] == 'Y';

    private static int AbyssFacLength(string seq, bool countAmbiguous, bool trimMasked)
    {
        int start = 0, end = seq.Length;
        if (trimMasked)
        {
            while (start < end && char.IsAsciiLetterLower(seq[start])) start++;
            while (end > start && char.IsAsciiLetterLower(seq[end - 1])) end--;
        }
        if (countAmbiguous) return end - start;
        int n = 0;
        for (int i = start; i < end; i++)
        {
            if ("ACGTacgt".Contains(seq[i])) n++;
        }
        return n;
    }

    /// <summary><c>Histogram::argMin</c>: the length at which the ascending cumulative length first reaches <paramref name="x"/> (the maximum if never).</summary>
    private static int AbyssArgMin(List<int> ascending, ulong x)
    {
        ulong total = 0;
        foreach (int l in ascending)
        {
            total += (ulong)l;
            if (total >= x) return l;
        }
        return ascending.Count == 0 ? 0 : ascending[^1];
    }

    /// <summary><c>toEng</c> of ABySS <c>Common/StringUtil.h</c>: integers below 10^7 as they are, larger values in engineering notation with four significant digits (<c>12.7e6</c>).</summary>
    private static string AbyssToEng(long n)
    {
        if (n < 10_000_000) return n.ToString(CultureInfo.InvariantCulture);
        if (n < 1_000_000_000) return (n / 1e6).ToString("G4", CultureInfo.InvariantCulture) + "e6";
        if (n < 1_000_000_000_000) return (n / 1e9).ToString("G4", CultureInfo.InvariantCulture) + "e9";
        return (n / 1e12).ToString("G4", CultureInfo.InvariantCulture) + "e12";
    }

    /// <summary>Formats a row as <c>abyss-fac</c> prints it (tab-separated, header optional).</summary>
    public static string FormatAbyssContiguity(AbyssContiguity c, int minLength = 500, string name = "-", bool header = true, string sep = "\t")
    {
        ArgumentNullException.ThrowIfNull(c);
        string I(long v) => AbyssToEng(v);
        var h = new List<string> { "n", "n:" + I(minLength), "L50" };
        var v = new List<string> { I(c.Count), I(c.CountAtLeastMin), I(c.L50) };
        if (c.LG50.HasValue)
        {
            h.AddRange(new[] { "LG50", "NG50" });
            v.AddRange(new[] { I(c.LG50.Value), I(c.NG50!.Value) });
        }
        h.AddRange(new[] { "min", "N75", "N50", "N25", "E-size", "max", "sum", "name" });
        v.AddRange(new[] { I(c.Min), I(c.N75), I(c.N50), I(c.N25), I(c.ESize), I(c.Max), I(c.Sum), name });
        return (header ? string.Join(sep, h) + "\n" : "") + string.Join(sep, v) + "\n";
    }
}
