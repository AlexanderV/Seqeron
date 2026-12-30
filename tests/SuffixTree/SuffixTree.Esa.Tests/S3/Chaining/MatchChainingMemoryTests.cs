using System.Globalization;
using SuffixTree.Esa.Tests.S3.Strands;

namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// S3.9, row R12 (a) (measurement; [Explicit], listed in <c>skips.tsv</c>): the peak of <c>RssAnon</c> (<see cref="PeakSampler"/>) of the streaming call beyond the state before it, at 10^7 anchors of the clustered shape, at most 320 MB. The anchors are built, the options created and a collection done
/// before the baseline is read; the sink keeps nothing but counts. One process per figure (<c>analysis/s3/s39/run_memory.sh</c>); the cell is named by <c>S39_CELL</c>: <c>i</c> two groups of 5 x 10^6 (one document, both strands), <c>ii</c> sixteen groups of 625,000 (eight documents, both strands),
/// <c>iii</c> the pooled model with two groups, <c>iv</c> the largest single group that the default budget allows (7,777,777 anchors).
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Measurement of row R12 (work package S3.9): 10^7 anchors; run with S39_CELL=<i|ii|iii|iv> --filter FullyQualifiedName~MatchChainingMemoryTests")]
public class MatchChainingMemoryTests
{
    private const double LimitMb = 320.0;

    [Test]
    public void RssAnon_PeakSampler_AtMost320MB_At1e7Anchors()
    {
        string? cell = Environment.GetEnvironmentVariable("S39_CELL");
        Assert.That(cell, Is.AnyOf("i", "ii", "iii", "iv"), "S39_CELL must name the cell (a missing input is a failure, never a skip)");
        (int documents, int anchorsPerGroup, bool pooled) = cell switch
        {
            "i" => (1, 5_000_000, false),
            "ii" => (8, 625_000, false),
            "iii" => (1, 5_000_000, true),
            _ => (1, (int)MatchChaining.MaxGroupAnchors(7_777_777, MatchChaining.DefaultStateBudgetBytes), false),
        };
        int strands = cell == "iv" ? 1 : 2;
        int groups = documents * strands;
        int total = checked(groups * anchorsPerGroup);
        Anchor[] anchors;
        using (var sampler = new PeakSampler())
        {
            anchors = new Anchor[total];
            int g = 0;
            for (int d = 0; d < documents; d++)
            {
                for (int s = 0; s < strands; s++, g++)
                    ChainShapes.Fill("S1", 0x5339, d, (Strand)s, anchors, groups, g, anchorsPerGroup);
            }

            ChainOptions options = new();
            long[] lengths = [3_000_000_000L];
            var sink = new CountingSink();
            GC.Collect();
            GC.WaitForPendingFinalizers();
            GC.Collect();
            double baseline = sampler.ReadMb();
            Assert.That(baseline, Is.GreaterThanOrEqualTo(0), "RssAnon is readable");
            sampler.Start();
            if (pooled) MatchChaining.ClusterPooled(anchors, lengths, options, ref sink);
            else MatchChaining.Cluster(anchors, options, ref sink);
            (double peak, long samples) = sampler.Stop();
            double delta = peak - baseline;
            TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
                $"S39-MEM cell={cell} anchors={total} groups={groups} pooled={pooled} baselineMb={baseline:F1} peakMb={peak:F1} deltaMb={delta:F1} samples={samples} clusters={sink.Clusters} matches={sink.Matches} checksum={sink.Checksum} limitMb={LimitMb}"));
            Assert.That(sink.Clusters, Is.GreaterThan(total / 100), "the anchors form clusters");
            Assert.That(delta, Is.LessThanOrEqualTo(LimitMb), $"cell {cell}: the peak of RssAnon above the baseline (MB)");
        }

        GC.KeepAlive(anchors);
    }
}
