using System.Globalization;
using SuffixTree.Esa.Tests.S3.Strands;

namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// The cell of the row R12 (a) as code that does not depend on the test framework: the test <see cref="MatchChainingMemoryTests"/> runs it in the test host and the plain console program of the package (<c>analysis/s3/s39/probe</c>) runs the same code
/// in a process of its own, so that the two figures can be set side by side. The anchors are built, the options created and a collection done before the baseline of <c>RssAnon</c> is read; the sink keeps nothing but counts.
/// </summary>
internal static class ChainMemoryProbe
{
    /// <summary>The result of a cell: the peak of RssAnon above the baseline (MB) and the counts of the sink.</summary>
    internal readonly record struct Result(string Line, double DeltaMb, long Clusters, long Anchors);

    /// <summary>Runs the cell <paramref name="cell"/> (<c>i</c>, <c>ii</c>, <c>iii</c> or <c>iv</c>) and returns its line and figures.</summary>
    internal static Result Run(string cell, double limitMb, string host)
    {
        (int documents, int anchorsPerGroup, bool pooled) = cell switch
        {
            "i" => (1, 5_000_000, false),
            "ii" => (8, 625_000, false),
            "iii" => (1, 5_000_000, true),
            "iv" => (1, (int)MatchChaining.MaxGroupAnchors(7_777_777, MatchChaining.DefaultStateBudgetBytes), false),
            _ => throw new ArgumentException("the cell is i, ii, iii or iv", nameof(cell)),
        };
        int strands = cell == "iv" ? 1 : 2;
        int groups = documents * strands;
        int total = checked(groups * anchorsPerGroup);
        Anchor[] anchors;
        using var sampler = new PeakSampler();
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
        sampler.Start();
        if (pooled) MatchChaining.ClusterPooled(anchors, lengths, options, ref sink);
        else MatchChaining.Cluster(anchors, options, ref sink);
        (double peak, long samples) = sampler.Stop();
        double delta = peak - baseline;
        GC.KeepAlive(anchors);
        string line = string.Create(CultureInfo.InvariantCulture,
            $"S39-MEM cell={cell} host={host} anchors={total} groups={groups} pooled={pooled} baselineMb={baseline:F1} peakMb={peak:F1} deltaMb={delta:F1} samples={samples} clusters={sink.Clusters} matches={sink.Matches} checksum={sink.Checksum} limitMb={limitMb}");
        return new Result(line, delta, sink.Clusters, total);
    }
}
