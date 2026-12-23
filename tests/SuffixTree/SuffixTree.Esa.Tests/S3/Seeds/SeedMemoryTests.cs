using System.Globalization;
using SuffixTree.Esa.Tests.S3.Ms;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>
/// S3.5, row R7 (measurement; [Explicit], listed in <c>skips.tsv</c>): the peak of <c>RssAnon</c> (<see cref="MsPeakSampler"/>: one open handle of <c>/proc/self/status</c> and one buffer, every 10 ms, nothing allocated while it samples) during
/// the seeding of 10^6 reads of 150 symbols with 1 % substitutions over an opened container, at most 320 MB. The reads are made one at a time into one buffer from the mapped text. One process per figure (<c>analysis/s3/s35/run_memory.sh</c>).
/// Needs <c>S35_CONTAINER</c>.
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Measurement of row R7 (work package S3.5): a container of 10^8 symbols; run with S35_CONTAINER=<file> --filter FullyQualifiedName~SeedMemoryTests")]
public class SeedMemoryTests
{
    private const int Reads = 1_000_000;
    private const double LimitMb = 320.0;

    [Test]
    public void RssAnon_AtMost320MB_For1e6Reads() => Run(0);

    [Test]
    public void RssAnon_AtMost320MB_For1e6Reads_WithReseeding() => Run(1.5);

    private static void Run(double reseed)
    {
        string? path = Environment.GetEnvironmentVariable("S35_CONTAINER");
        Assert.That(path, Is.Not.Null.And.Not.Empty, "S35_CONTAINER must name the container (a missing input is a failure, never a skip)");
        Assert.That(File.Exists(path), Is.True, path);
        using var sampler = new MsPeakSampler();
        double baseline = sampler.ReadMb();
        Assert.That(baseline, Is.GreaterThanOrEqualTo(0), "RssAnon is readable");
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path!);
        long n = tree.TextLength;
        double afterOpen = sampler.ReadMb();
        EsaText text = tree.Index.TextView;
        SeedReads.CopyFrom copy = (position, destination) => text.CopyTo(position, destination);
        var rng = new SplitMix64(SeedReads.Seed);
        var finder = new SeedFinder(tree, new SeedOptions(19) { ReseedFactor = reseed });
        Span<char> read = stackalloc char[SeedReads.Length];
        var sink = new SeedSumSink();
        sampler.Start();
        for (int i = 0; i < Reads; i++)
        {
            SeedReads.Next(rng, n, read, copy);
            finder.Find(read, ref sink);
        }

        (double peak, long samples) = sampler.Stop();
        TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
            $"S35-MEM n={n} reseed={reseed} reads={Reads} baselineMb={baseline:F1} afterOpenMb={afterOpen:F1} peakMb={peak:F1} samples={samples} seeds={sink.Seeds} sumLength={sink.SumLength} sumCount={sink.SumCount} limitMb={LimitMb}"));
        Assert.That(sink.Seeds, Is.GreaterThan(Reads), "the reads have seeds");
        Assert.That(peak, Is.LessThanOrEqualTo(LimitMb), $"n={n}: the peak of RssAnon (MB)");
    }
}
