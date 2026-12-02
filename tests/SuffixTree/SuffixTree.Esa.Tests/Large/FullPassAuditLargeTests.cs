using System.Diagnostics;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.Large;

/// <summary>
/// Work package S2.8, carried item (a): the whole-tree operations of the long surface (<c>CountDistinctSubstrings</c>, <c>CountDistinctSubstringsByLength</c>, the statistics and the longest repeat by the pass over the LCP array) audited above 2^31 symbols against
/// the closed forms. <b>This class (category <c>Large</c>)</b> opens a <b>sparse shell</b> of <c>a^n</c> through the public long entry (<c>SuffixIndexFactory.OpenIndex</c>): the container has real data at the 4,096 first and last ranks and holes between (zero LCP), so
/// the pass reads a real file at 2^31 + 10, 2^32 + 10 and 2^33 ranks, in 128-bit sums, and the answer is the closed form of <i>the shell</i> (n (n + 1) / 2 minus the sum of the LCP entries that are real), not that of <c>a^n</c>. What a shell proves: the
/// operation reads a mapped LCP array of 4 or 8 bytes per entry across 2^31 and 2^32 with no narrowing, sums in 128 bits where n (n + 1) / 2 is above 2^63, and says <see cref="NotSupportedException"/> by name where the count does not fit 64 bits (n = 2^33). What it
/// cannot prove: the value of the real <c>a^n</c> (its middle is a hole; that is <see cref="FullPassAuditStagesLargeTests"/>, over generated LCP arrays), and any operation that reads the child table, the suffix array or the text in the middle.
/// </summary>
[TestFixture]
[Category("Large")]
[Explicit(ExplicitReason)]
public class FullPassShellLargeTests : LargeFixtureBase
{
    private const long TwoTo31 = 1L << 31;
    private const long TwoTo32 = 1L << 32;
    private const long PerEnd = 4096;

    /// <summary>The sum of the LCP entries of the ranks that a shell has real (the first and the last <see cref="PerEnd"/> ranks; the rest are holes, i.e. zero).</summary>
    internal static Int128 ShellLcpSum(ClosedFormText f)
    {
        long rows = f.Length + 1;
        long head = Math.Min(PerEnd, rows);
        long tailFrom = Math.Max(head, rows - PerEnd);
        Int128 sum = 0;
        for (long r = 1; r < head; r++) sum += f.Lcp(r);
        for (long r = tailFrom; r < rows; r++) sum += f.Lcp(r);
        return sum;
    }

    /// <summary>The ranks of the shell whose LCP is at least <paramref name="i"/> (the holes are zero and never count).</summary>
    internal static long ShellRanksWithLcpAtLeast(ClosedFormText f, long i)
    {
        long rows = f.Length + 1;
        long head = Math.Min(PerEnd, rows);
        long tailFrom = Math.Max(head, rows - PerEnd);
        long count = 0;
        for (long r = 1; r < head; r++) if (f.Lcp(r) >= i) count++;
        for (long r = tailFrom; r < rows; r++) if (f.Lcp(r) >= i) count++;
        return count;
    }

    private string Shell(ClosedFormText f)
    {
        SparseSpec spec = SparseSpec.For(f);
        return WriteContainer("audit", spec, SparseContainer.EndPatches(f, SparseContainer.Plan(spec), PerEnd));
    }

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void CountDistinctSubstrings_OverAShell_IsTheClosedFormOfTheShell_SummedIn128Bits(long n)
    {
        var f = new PowerOfA(n);
        Int128 expected = ((Int128)n * (n + 1) / 2) - ShellLcpSum(f);
        Assert.That(expected, Is.LessThanOrEqualTo((Int128)long.MaxValue), "the count of this shell fits 64 bits (at 2^32 + 10 only just: n (n + 1) / 2 is above 2^63)");
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(Shell(f), new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        var clock = Stopwatch.StartNew();
        Assert.That(tree.CountDistinctSubstrings(), Is.EqualTo((long)expected));
        TestContext.Out.WriteLine($"AUDIT CountDistinctSubstrings shell n={n} seconds={clock.Elapsed.TotalSeconds:F1}");
    }

    [Test]
    public void CountDistinctSubstrings_OverAShellOf2To33_SaysTheCountDoesNotFit64Bits()
    {
        var f = new PowerOfA(1L << 33);
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(Shell(f), new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        Assert.That(() => tree.CountDistinctSubstrings(), Throws.TypeOf<NotSupportedException>().With.Message.Contain("64 bits"));
    }

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void CountDistinctSubstringsByLength_OverAShell_IsTheHistogramOfTheShell(long n)
    {
        var f = new PowerOfA(n);
        const int max = 6;
        var expected = new long[max + 1];
        expected[0] = 1;
        for (int i = 1; i <= max; i++) expected[i] = n - i + 1 - ShellRanksWithLcpAtLeast(f, i);
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(Shell(f), new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        var clock = Stopwatch.StartNew();
        Assert.That(tree.CountDistinctSubstringsByLength(max), Is.EqualTo(expected));
        TestContext.Out.WriteLine($"AUDIT CountDistinctSubstringsByLength shell n={n} seconds={clock.Elapsed.TotalSeconds:F1}");
    }

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void TheHeaderStatistics_OfAShell_AreThoseOfThePowerOfA_AndTheLongestRepeatIsAddressedAt64Bits(long n)
    {
        var f = new PowerOfA(n);
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(Shell(f), new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        Assert.That(tree.NodeCountLong, Is.EqualTo(f.NodeCount));
        Assert.That(tree.NodeCountLong, Is.EqualTo((2 * n) + 1), "a^n: n internal nodes, n leaves, the root");
        Assert.That(tree.SuffixAt(f.LrsRank), Is.EqualTo(f.LrsPosition), "the longest repeat of a^n is the prefix of length n - 1; its rank is the first of the deepest interval");
        Assert.That(f.LrsDepth, Is.EqualTo(n - 1));
    }
}

/// <summary>
/// Work package S2.8, carried item (a), the generated half (category <c>LargeAudit</c>, explicit, NOT part of <c>Category=Large</c>: each test is a pass over 2.1 - 4.3 x 10^9 generated LCP entries at about 60 - 100 ns an entry, a few minutes each): the
/// whole-tree passes over the LCP array of the closed forms of S2.1 above 2^31 symbols against the closed forms (<see cref="ClosedFormText.LcpSum"/>, the statistics, the longest repeat). <c>a^n</c> at 2^32 + 10 (the count of distinct substrings, n (n + 1) / 2 above
/// 2^63) and at 2^31 + 10 (the histogram) were audited by S2.4 (<see cref="WideEngineLargeTests"/>); added here: <c>(ab)^m</c> and <c>(a^k b)*</c> for the two counts, and the statistics by the lcp-interval scan for <c>(a^k b)*</c> whose stack stays at a few million
/// levels. <b>Not runnable:</b> the scan of <c>a^n</c> and of <c>(ab)^m</c> (their trees are chains of n and n / 2 nested intervals: the arrays of the scan would take 34 GB at 2^31 symbols) and <c>Traverse</c> (refused above <c>Array.MaxLength</c> symbols by the
/// table of the leftmost occurrences, a limit that the tests of S2.6 pin over shells).
/// </summary>
[TestFixture]
[Category("LargeAudit")]
[Explicit("Heavy: minutes per test over 4.3 x 10^9 generated entries; run with --filter Category=LargeAudit (see tests/SuffixTree/SuffixTree.Esa.Tests/Large/README.md)")]
public class FullPassAuditStagesLargeTests : LargeFixtureBase
{
    private const long TwoTo31 = 1L << 31;
    private const long TwoTo32 = 1L << 32;

    /// <summary>The three families of the audit at the two sizes that cross the 32-bit borders: a^n, (ab)^m and (a^k b)* (the count is a pass over the LCP array, it keeps no stack, so a^n, whose tree is n levels deep, is as cheap as the others).</summary>
    private static IEnumerable<(string Name, ClosedFormText Form)> Cases()
    {
        foreach (long n in new[] { TwoTo31 + 10, TwoTo32 + 10 })
        {
            string at = n == TwoTo31 + 10 ? "2^31 + 10" : "2^32 + 10";
            yield return ($"a^n at {at}", new PowerOfA(n));
            yield return ($"(ab)^m at {at}", new PeriodicAkB(n, 1));
            yield return ($"(a^1000 b)* at {at}", new PeriodicAkB(n, 1000));
        }
    }

    public static IEnumerable<TestCaseData> DistinctCases() => Cases().Select(c => new TestCaseData(c.Form).SetName($"CountDistinctSubstrings_{c.Name}"));

    [TestCaseSource(nameof(DistinctCases))]
    public void CountDistinctSubstrings_OverTheGeneratedLcp_IsNTimesNPlus1Over2MinusTheLcpSum(ClosedFormText f)
    {
        var clock = Stopwatch.StartNew();
        long actual = EsaIndex.CountDistinctSubstrings(GenDescent.Lcp64(f), f.Length);
        TestContext.Out.WriteLine($"AUDIT CountDistinctSubstrings {f} seconds={clock.Elapsed.TotalSeconds:F1}");
        Assert.That((Int128)actual, Is.EqualTo(((Int128)f.Length * (f.Length + 1) / 2) - f.LcpSum), f.ToString());
    }

    [Test]
    public void CountDistinctSubstringsByLength_OverTheGeneratedLcp_OfAPeriodicText_IsTheHistogramOfTheClosedForm()
    {
        var f = new PeriodicAkB(TwoTo31 + 10, 1);
        long[] actual = EsaIndex.CountDistinctSubstringsByLength(GenDescent.Lcp64(f), f.Length, 6);
        // (ab)^m has two distinct substrings of every length up to n - 1 (one per parity of the start) and then one of length n - 1 .. n: the closed form of the distinct counts by length
        Assert.That(actual[0], Is.EqualTo(1));
        for (int i = 1; i <= 6; i++) Assert.That(actual[i], Is.EqualTo(2), $"length {i}");
    }

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void CountDistinctSubstringsByLength_OverTheGeneratedLcp_OfAPowerOfA_IsOnePerLength(long n)
    {
        var f = new PowerOfA(n);
        long[] actual = EsaIndex.CountDistinctSubstringsByLength(GenDescent.Lcp64(f), f.Length, 6);
        // a^n has exactly one distinct substring of every length 1 .. n (a^i)
        Assert.That(actual[0], Is.EqualTo(1));
        for (int i = 1; i <= 6; i++) Assert.That(actual[i], Is.EqualTo(1), $"length {i}");
    }

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void TheStatistics_OfAPeriodicText_ByTheLcpIntervalScan_AreTheClosedForm(long n)
    {
        var f = new PeriodicAkB(n, 1000);
        var clock = Stopwatch.StartNew();
        EsaStatistics st = LcpIntervalScan.StatisticsOf(GenDescent.Lcp64(f));
        TestContext.Out.WriteLine($"AUDIT StatisticsOf {f} seconds={clock.Elapsed.TotalSeconds:F1} stack_peak={st.StackPeak}");
        Assert.That((st.Length, st.NodeCount, st.InternalCount, st.LeafCount, st.MaxDepth, st.LrsDepth, st.LrsRank), Is.EqualTo((f.Length, f.NodeCount, f.InternalCount, f.Length, f.Length, f.LrsDepth, f.LrsRank)));
        Assert.That(new PosGen<W5>(f, GenSection.Sa).Get(st.LrsRank), Is.EqualTo((ulong)f.LrsPosition), "the position of the longest repeat, read from the suffix array above 2^31");
    }
}
