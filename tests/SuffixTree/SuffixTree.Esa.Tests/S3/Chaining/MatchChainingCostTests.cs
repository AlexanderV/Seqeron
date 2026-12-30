using System.Diagnostics;
using System.Globalization;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// S3.9, row R7 (measurement; [Explicit], listed in <c>skips.tsv</c>): the time of <c>MatchChaining.Cluster</c> (materialised, over an <c>Anchor[]</c>) against the Genomics <c>MgapsClusterer.Cluster</c> (over a prepared list; the MUM search and the conversions are not in
/// its time) on 10^6 anchors in one group, on three shapes (S1 clustered, S2 sparse, S3 long chains), the nucmer defaults: 2 warm-up rounds, 7 timed rounds with A and B alternating, the ratio of the medians, a calibration (a fixed sort of 2^20 <c>ulong</c>, median of 5) before and after.
/// One process per figure (<c>analysis/s3/s39/run_cost.sh</c>); the environment names the shape (<c>S39_SHAPE</c>, default: the three in turn) and the number of rounds (<c>S39_ROUNDS</c>, default 7).
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Measurement of row R7 (work package S3.9): 10^6 anchors on three shapes against the Genomics clusterer; run with --filter FullyQualifiedName~MatchChainingCostTests")]
public class MatchChainingCostTests
{
    private const double Limit = 2.0;

    private static double Ms(long ticks) => ticks * 1000.0 / Stopwatch.Frequency;

    /// <summary>The calibration: the median of 5 sorts of the same 2^20 <c>ulong</c> (ms).</summary>
    private static double Calibrate()
    {
        var rng = new SplitMix64(0xCA11B2A7E);
        var source = new ulong[1 << 20];
        for (int i = 0; i < source.Length; i++) source[i] = rng.Next();
        var times = new double[5];
        var work = new ulong[source.Length];
        for (int i = 0; i < times.Length; i++)
        {
            Array.Copy(source, work, source.Length);
            long t = Stopwatch.GetTimestamp();
            Array.Sort(work);
            times[i] = Ms(Stopwatch.GetTimestamp() - t);
        }

        Array.Sort(times);
        return times[2];
    }

    private static double Median(List<double> values)
    {
        double[] sorted = [.. values.Order()];
        return sorted[sorted.Length / 2];
    }

    [Test]
    public void Time_AtMost2xGenomics_On1e6Anchors()
    {
        string? only = Environment.GetEnvironmentVariable("S39_SHAPE");
        int rounds = int.TryParse(Environment.GetEnvironmentVariable("S39_ROUNDS"), CultureInfo.InvariantCulture, out int r) && r > 0 ? r : 7;
        string[] shapes = string.IsNullOrEmpty(only) ? ChainShapes.Names : [only];
        ChainOptions options = new();
        var genomics = GenomicsOracle.Clusterer(options);
        double calibrationBefore = Calibrate();
        var failures = new List<string>();
        foreach (string shape in shapes)
        {
            Assert.That(ChainShapes.Names, Does.Contain(shape), "S39_SHAPE is S1, S2 or S3");
            var anchors = new Anchor[ChainShapes.Count];
            ChainShapes.Fill(shape, 0x5339, 0, Strand.Forward, anchors);
            List<(int Ref, int Query, int Length)> prepared = ChainShapes.ForGenomics(anchors);
            Anchor[] copy = [.. anchors];
            var product = new List<double>();
            var reference = new List<double>();
            int clusters = 0;
            long matches = 0;
            for (int round = -2; round < rounds; round++)
            {
                bool productFirst = (round & 1) == 0;
                double productMs = 0, genomicsMs = 0;
                IReadOnlyList<ChainCluster>? got = null;
                List<List<(int Start1, int Start2, int Len)>>? want = null;
                for (int side = 0; side < 2; side++)
                {
                    bool runProduct = (side == 0) == productFirst;
                    if (runProduct)
                    {
                        GC.Collect();
                        GC.WaitForPendingFinalizers();
                        long t = Stopwatch.GetTimestamp();
                        got = MatchChaining.Cluster(anchors, options);
                        productMs = Ms(Stopwatch.GetTimestamp() - t);
                    }
                    else
                    {
                        List<(int, int, int)> input = [.. prepared];
                        GC.Collect();
                        GC.WaitForPendingFinalizers();
                        long t = Stopwatch.GetTimestamp();
                        want = genomics(input);
                        genomicsMs = Ms(Stopwatch.GetTimestamp() - t);
                    }
                }

                Assert.That(got, Has.Count.EqualTo(want!.Count), $"{shape} round {round}: the number of clusters");
                for (int i = 0; i < want.Count; i++)
                {
                    Assert.That(got![i].Matches.Select(m => (m.ReferenceOffset, m.QueryOffset, m.Length)),
                        Is.EqualTo(want[i].Select(m => ((long)m.Start1, (long)m.Start2, (long)m.Len))), $"{shape} round {round}: cluster {i}");
                }

                if (round == 0) Assert.That(anchors, Is.EqualTo(copy), "the input array is not changed");
                clusters = want.Count;
                matches = want.Sum(c => (long)c.Count);
                if (round < 0) continue;
                product.Add(productMs);
                reference.Add(genomicsMs);
                TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S39-COST round shape={shape} round={round} productMs={productMs:F1} genomicsMs={genomicsMs:F1} ratio={productMs / genomicsMs:F3}"));
            }

            double mp = Median(product), mg = Median(reference);
            double ratio = mp / mg;
            var ratios = product.Zip(reference, (p, g) => p / g).Order().ToArray();
            TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
                $"S39-COST shape={shape} anchors={ChainShapes.Count} clusters={clusters} matches={matches} rounds={rounds} productMedianMs={mp:F1} genomicsMedianMs={mg:F1} ratio={ratio:F3} ratioMin={ratios[0]:F3} ratioMax={ratios[^1]:F3} productNsPerAnchor={mp * 1e6 / ChainShapes.Count:F1} genomicsNsPerAnchor={mg * 1e6 / ChainShapes.Count:F1} limit={Limit:F2}"));
            if (ratio > Limit) failures.Add($"{shape}: ratio {ratio:F3}");
        }

        double calibrationAfter = Calibrate();
        TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S39-COST calibration sort2^20ulongMs before={calibrationBefore:F1} after={calibrationAfter:F1}"));
        Assert.That(failures, Is.Empty, "the ratio of the product to the Genomics clusterer, at most 2.00");
    }
}
