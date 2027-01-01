using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

// B10 P27 (F5601): fit_spades_coverage_model / systemNloptStopRule default = the NLopt 2.7.1 of the apt spades 3.15.5 binary.
[TestFixture]
public class SpadesCoverageStopRuleToolsTests
{
    // k = 55 histogram of the reads of row repro_f2 of spades_f5600_real.jsonl.gz; spades.log: EC coverage threshold 3
    private static readonly long[] Histogram = [3392, 1086, 1362, 996, 610, 246, 170, 66, 40, 48, 32, 14, 8];

    [Test]
    public void FitSpadesCoverageModel_DefaultIsTheNloptOfTheBinary()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.FitSpadesCoverageModel(Histogram).EcBound, Is.EqualTo(3));
            Assert.That(AlignmentTools.FitSpadesCoverageModel(Histogram, systemNloptStopRule: false).EcBound, Is.EqualTo(4));
        });
    }
}
