namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// S3.9, row R12 (a) (measurement; [Explicit], listed in <c>skips.tsv</c>): the peak of <c>RssAnon</c> (<c>PeakSampler</c>) of the streaming call beyond the state before it, at 10^7 anchors of the clustered shape, at most 320 MB. The anchors are built, the options created and a collection done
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
        ChainMemoryProbe.Result result = ChainMemoryProbe.Run(cell!, LimitMb, "testhost");
        TestContext.Out.WriteLine(result.Line);
        Assert.That(result.Clusters, Is.GreaterThan(result.Anchors / 100), "the anchors form clusters");
        Assert.That(result.DeltaMb, Is.LessThanOrEqualTo(LimitMb), $"cell {cell}: the peak of RssAnon above the baseline (MB)");
    }
}
