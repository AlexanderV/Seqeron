using SuffixTree.Esa.Tests.S3.Collections;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>
/// Work package S3.7, rows R3 and R4 (a): the cost of the listing and of the colour-counting pass of a collection of <c>S37_N</c> letters in <c>S37_R</c> records of the benchmark inputs. The registered figure is the median over 3 fresh processes
/// (<c>analysis/s3/s37/run_cost.sh</c>); these tests print and assert the figure of one process.
/// </summary>
[TestFixture]
[Explicit("Measurement of rows R3 and R4 of S3.7 (listing per occurrence, the colour-counting pass per symbol): the benchmark inputs and minutes of build; run with SEQERON_BENCH_DIR=<dir> S37_N=<letters> S37_R=<records> --filter FullyQualifiedName~CollectionCostTests")]
public class CollectionCostTests
{
    [Test]
    public void Listing_AtMost120nsPerOccurrence_AtR100000()
    {
        long n = ProbeEnv.Number("S37_N", 10_000_000), r = ProbeEnv.Number("S37_R", 100_000);
        foreach ((long target, double ns) in ListingProbe.Run(n, r, TestContext.Out.WriteLine))
        {
            Assert.That(ns, Is.LessThanOrEqualTo(120.0), $"n = {n}, r = {r}, intervals of about {target} occurrences: ns per occurrence");
        }
    }

    [Test]
    public void ColourCounting_AtMost40nsPerSymbol_At1e8()
    {
        long n = ProbeEnv.Number("S37_N", 100_000_000), r = ProbeEnv.Number("S37_R", 1_000);
        (double ns, _) = CountingProbe.Run(n, r, TestContext.Out.WriteLine, alsoKCommon: false);
        Assert.That(ns, Is.LessThanOrEqualTo(40.0), $"n = {n}, r = {r}: ns per symbol of the colour-counting pass");
    }
}

/// <summary>Work package S3.7, row R4 (b): the peak of RssAnon above the open index of the colour-counting pass, by the peak sampler (a plain process gives the registered figure, <c>analysis/s3/s37/probe</c>; the figure of the test host is printed beside).</summary>
[TestFixture]
[Explicit("Measurement of row R4 of S3.7 (RssAnon of the colour-counting pass beyond the open index, by the peak sampler): the benchmark inputs; run with SEQERON_BENCH_DIR=<dir> S37_N=<letters> S37_R=<records> --filter FullyQualifiedName~CollectionMemoryTests")]
public class CollectionMemoryTests
{
    [Test]
    public void ColourCounting_RssAnon_AtMost320MB_PeakSampler()
    {
        long n = ProbeEnv.Number("S37_N", 100_000_000), r = ProbeEnv.Number("S37_R", 1_000);
        (_, double above) = CountingProbe.Run(n, r, TestContext.Out.WriteLine, alsoKCommon: false);
        Assert.That(above, Is.LessThanOrEqualTo(320.0), $"n = {n}, r = {r}: the peak RssAnon of the pass above the RssAnon after the open");
    }

    [Test]
    public void KCommon_PeakRssAnon_IsReported()
    {
        long n = ProbeEnv.Number("S37_N", 100_000_000), r = ProbeEnv.Number("S37_R", 1_000);
        (double ns, double above) = CountingProbe.RunKCommon(n, r, TestContext.Out.WriteLine);
        Assert.That(ns, Is.GreaterThan(0.0), $"n = {n}, r = {r}: the k-common pass is timed (reported, no number); the peak above the open index is {above:F1} MB");
    }
}
