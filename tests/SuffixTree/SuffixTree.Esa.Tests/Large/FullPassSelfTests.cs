namespace SuffixTree.Esa.Tests.Large;

/// <summary>
/// Work package S2.8, carried item (a), the default-set part: the 128-bit arithmetic of the whole-tree passes at the border of 64 bits, and the expectations of the shell audit (<see cref="FullPassShellLargeTests"/>) checked on texts small enough that a shell
/// has no hole (every rank real: the sum of the shell is the sum of the form).
/// </summary>
[TestFixture]
public class FullPassSelfTests
{
    [Test]
    public void TheCountOfDistinctSubstrings_IsAnErrorExactlyWhereItDoesNotFit64Bits()
    {
        Assert.That(EsaIndex.ToCount(0), Is.Zero);
        Assert.That(EsaIndex.ToCount(long.MaxValue), Is.EqualTo(long.MaxValue), "the largest count that 64 bits hold");
        Assert.That(() => EsaIndex.ToCount((Int128)long.MaxValue + 1), Throws.TypeOf<NotSupportedException>().With.Message.Contain("64 bits"), "one more does not");
        Assert.That(() => EsaIndex.ToCount(Int128.MaxValue), Throws.TypeOf<NotSupportedException>());
    }

    [Test]
    public void TheSumInTheCount_IsTakenIn128Bits_NTimesNPlus1IsAbove2To63AtN2To32()
    {
        // the product that the count is made of wraps in 64 bits from n = 2^32 on: the pass takes it in 128 bits (S2.4), and the audit of the shells stands on it
        long n = (1L << 32) + 10;
        Assert.That(unchecked(n * (n + 1)) / 2, Is.Not.EqualTo((long)((Int128)n * (n + 1) / 2)), "in 64 bits the product wraps (it is above 2^64)");
        Assert.That((Int128)n * (n + 1) / 2, Is.GreaterThan((Int128)long.MaxValue), "and the half of it is above 2^63: the count of a text with few repeats of this length is no 64-bit number");
    }

    [TestCase(1L)]
    [TestCase(10L)]
    [TestCase(4096L)]
    [TestCase(5000L)]
    [TestCase(8191L)]
    public void TheShellAudit_OfATextThatIsAllReal_IsTheClosedFormOfTheText(long n)
    {
        var f = new PowerOfA(n);
        Assert.That(FullPassShellLargeTests.ShellLcpSum(f), Is.EqualTo(f.LcpSum));
        for (long i = 1; i <= 6; i++)
        {
            long brute = 0;
            for (long r = 1; r <= n; r++) if (f.Lcp(r) >= i) brute++;
            Assert.That(FullPassShellLargeTests.ShellRanksWithLcpAtLeast(f, i), Is.EqualTo(brute), $"i = {i}");
        }
    }

    [Test]
    public void TheShellAudit_OfATextWithAHole_LeavesOutTheMiddle()
    {
        var f = new PowerOfA(20_000);
        Int128 real = 0;
        for (long r = 1; r < 4096; r++) real += f.Lcp(r);
        for (long r = 20_001 - 4096; r <= 20_000; r++) real += f.Lcp(r);
        Assert.That(FullPassShellLargeTests.ShellLcpSum(f), Is.EqualTo(real));
        Assert.That(FullPassShellLargeTests.ShellLcpSum(f), Is.LessThan(f.LcpSum), "the hole is zero");
    }
}
