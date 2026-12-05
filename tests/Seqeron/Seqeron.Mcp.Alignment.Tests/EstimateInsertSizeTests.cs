using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// Tests for <c>estimate_insert_size</c> (BESST 2.2.8 libmetrics). Oracle: tools/review/oracles/B10/besst_estimators_oracle.py
/// (literal transcription of get_metrics / getdistr / MaxObsDistr).
/// </summary>
[TestFixture]
public class EstimateInsertSizeTests
{
    [Test]
    public void EstimateInsertSize_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateInsertSize(null!));
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateInsertSize(new[] { 300, 310, 320 }));          // BESST: > 1000 observations
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateInsertSize(new[] { 300, -1, 320 }, null, 3));
    }

    [Test]
    public void EstimateInsertSize_Binding_TrimsTheTailAndMatchesTheOracle()
    {
        // 200 inserts alternating 490/510 and two at 5000; contigs 3 x 100000. Oracle (besst_estimators_oracle.py): retained 200,
        // unadjusted 500 / 10.0250941, adjusted mean 500.001005015 sd 9.99999994949724 skew -0.000201003, median 511, mode 513, normal.
        var ins = new List<int>();
        for (int i = 0; i < 200; i++) ins.Add(i % 2 == 0 ? 490 : 510);
        ins.Add(5000); ins.Add(5000);

        var r = AlignmentTools.EstimateInsertSize(ins.ToArray(), new[] { 100000, 100000, 100000 }, minObservations: 30);

        Assert.Multiple(() =>
        {
            Assert.That(r.Observations, Is.EqualTo(202));
            Assert.That(r.Retained, Is.EqualTo(200));
            Assert.That(r.UnadjustedMean, Is.EqualTo(500.0).Within(1e-9));
            Assert.That(r.UnadjustedStdDev, Is.EqualTo(10.025094142341711).Within(1e-9));
            Assert.That(r.Mean, Is.EqualTo(500.001005015025).Within(1e-7));
            Assert.That(r.StdDev, Is.EqualTo(9.99999994949724).Within(1e-7));
            Assert.That(r.Skewness, Is.EqualTo(-0.0002010030060124368).Within(1e-7));
            Assert.That(r.Median, Is.EqualTo(511));
            Assert.That(r.Mode, Is.EqualTo(513));
            Assert.That(r.LogNormal, Is.False);
        });
    }
}
