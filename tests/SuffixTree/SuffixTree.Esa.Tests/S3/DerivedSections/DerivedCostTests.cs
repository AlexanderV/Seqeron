using SuffixTree.Esa.Tests.S3.Collections;

namespace SuffixTree.Esa.Tests.S3.DerivedSections;

/// <summary>
/// Work package S3.8, rows R3 and R4 (a): the cost of the document array of a collection of <c>S38_N</c> letters in <c>S38_R</c> records of the benchmark inputs, and the listing through it. The registered figure is the median over 3 fresh processes
/// (<c>analysis/s3/s38/run_cost.sh</c>, the plain probe); these tests print and assert the figure of one process.
/// </summary>
[TestFixture]
[Explicit("Measurement of rows R3 and R4 of S3.8 (the build of DOCARRAY per symbol, the listing through it per occurrence): the benchmark inputs and minutes of build; run with SEQERON_BENCH_DIR=<dir> S38_N=<letters> S38_R=<records> --filter FullyQualifiedName~DocArrayCostTests")]
public class DocArrayCostTests
{
    [Test]
    public void Build_AtMost100ns_AtR1000_And200ns_AtR100000()
    {
        long n = ProbeEnv.Number("S38_N", 10_000_000);
        foreach (long r in new long[] { 1_000, 100_000 })
        {
            double ns = DerivedProbes.BuildCost(n, r, TestContext.Out.WriteLine).DocArrayNsPerSymbol;
            Assert.That(ns, Is.LessThanOrEqualTo(r <= 1_000 ? 100.0 : 200.0), $"n = {n}, r = {r}: ns per symbol of the document array build");
        }
    }

    [Test]
    public void Listing_AtMost25nsPerOccurrence()
    {
        long n = ProbeEnv.Number("S38_N", 10_000_000), r = ProbeEnv.Number("S38_R", 100_000);
        foreach ((long target, double ns, _) in DerivedProbes.Listing(n, r, TestContext.Out.WriteLine))
        {
            if (target < 1_000) continue; // the cell of about 10 occurrences is reported whole and with the descent taken out; the row is judged at the cells of 10^3 occurrences and more
            Assert.That(ns, Is.LessThanOrEqualTo(25.0), $"n = {n}, r = {r}, intervals of about {target} occurrences: ns per occurrence through DOCARRAY");
        }
    }
}

/// <summary>Work package S3.8, row R4 (b): <c>DocumentOf</c> through the rank bit vector against the binary search of the same map, alternating in one process.</summary>
[TestFixture]
[Explicit("Measurement of row R4 of S3.8 (DocumentOf through DOCBITS at 10^8 letters and 10^5 records): the benchmark inputs and minutes of build; run with SEQERON_BENCH_DIR=<dir> S38_N=<letters> S38_R=<records> --filter FullyQualifiedName~DocBitsCostTests")]
public class DocBitsCostTests
{
    [Test]
    public void DocumentOf_AtMost25ns_At1e8()
    {
        long n = ProbeEnv.Number("S38_N", 100_000_000), r = ProbeEnv.Number("S38_R", 100_000);
        (double bits, double search, double nullRatio) = DerivedProbes.DocumentOfCost(n, r, TestContext.Out.WriteLine);
        TestContext.Out.WriteLine($"binary search {search:F1} ns, null ratio {nullRatio:F3}");
        Assert.That(bits, Is.LessThanOrEqualTo(25.0), $"n = {n}, r = {r}: ns per DocumentOf through the rank bit vector");
    }
}

/// <summary>Work package S3.8, row R4 (c): a stored count read with the pages cold (the page cache dropped before the process starts, <c>analysis/s3/s38/run_cost.sh</c>).</summary>
[TestFixture]
[Explicit("Measurement of row R4 of S3.8 (a stored count read, cold): the benchmark inputs, the page cache dropped by the script; run with SEQERON_BENCH_DIR=<dir> S38_N=<letters> S38_R=<records> --filter FullyQualifiedName~DocCountCostTests")]
public class DocCountCostTests
{
    [Test]
    public void StoredCountRead_AtMost1usCold()
    {
        long n = ProbeEnv.Number("S38_N", 100_000_000), r = ProbeEnv.Number("S38_R", 100_000);
        (double cold, double warm) = DerivedProbes.StoredCountCost(n, r, TestContext.Out.WriteLine);
        TestContext.Out.WriteLine($"cold {cold:F0} ns, warm {warm:F0} ns");
        Assert.That(cold / 1000.0, Is.LessThanOrEqualTo(1.0), $"n = {n}, r = {r}: microseconds per stored count read, pages cold");
    }
}

/// <summary>Work package S3.8, row R6 (b): the peak of RssAnon of each build and of each read above the open index, by the peak sampler.</summary>
[TestFixture]
[Explicit("Measurement of row R6 of S3.8 (RssAnon of the builds and the reads beyond the open index, by the peak sampler): the benchmark inputs; run with SEQERON_BENCH_DIR=<dir> S38_N=<letters> S38_R=<records> --filter FullyQualifiedName~DocArrayMemoryTests")]
public class DocArrayMemoryTests
{
    [Test]
    public void RssAnon_PeakSampler_AtMost320MB()
    {
        long n = ProbeEnv.Number("S38_N", 100_000_000), r = ProbeEnv.Number("S38_R", 1_000);
        foreach ((string what, double above) in DerivedProbes.Memory(n, r, TestContext.Out.WriteLine))
        {
            Assert.That(above, Is.LessThanOrEqualTo(320.0), $"n = {n}, r = {r}, {what}: the peak RssAnon above the RssAnon after the open");
        }
    }
}
