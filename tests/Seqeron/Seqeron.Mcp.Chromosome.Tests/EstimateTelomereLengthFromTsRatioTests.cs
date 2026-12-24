using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// Tests for <c>estimate_telomere_length_from_ts_ratio</c>.
/// ChromosomeAnalyzer.EstimateTelomereLengthFromTSRatio = referenceLength * tsRatio / referenceRatio.
/// </summary>
[TestFixture]
public class EstimateTelomereLengthFromTsRatioTests
{
    [Test]
    public void EstimateTelomereLengthFromTsRatio_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => ChromosomeTools.EstimateTelomereLengthFromTsRatio(1.5, referenceLength: 7000));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EstimateTelomereLengthFromTsRatio(1.5), "no universal reference length");
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EstimateTelomereLengthFromTsRatio(1.0, referenceRatio: 0, referenceLength: 7000));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EstimateTelomereLengthFromTsRatio(1.0, referenceRatio: -1, referenceLength: 7000));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EstimateTelomereLengthFromTsRatio(1.0, referenceLength: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EstimateTelomereLengthFromTsRatio(-1.0, referenceLength: 7000));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EstimateTelomereLengthFromTsRatio(double.NaN, referenceLength: 7000));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EstimateTelomereLengthFromTsRatio(1.0, slope: 2413));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EstimateTelomereLengthFromTsRatio(1.0, intercept: 3274));
    }

    [Test]
    public void EstimateTelomereLengthFromTsRatio_Binding_InvokesSuccessfully()
    {
        // 7000 * 2 / 1 = 14000
        Assert.That(ChromosomeTools.EstimateTelomereLengthFromTsRatio(2.0, referenceLength: 7000).TelomereLength, Is.EqualTo(14000.0).Within(1e-6));
        // 7000 * 1 / 1 = 7000 (reference)
        Assert.That(ChromosomeTools.EstimateTelomereLengthFromTsRatio(1.0, referenceLength: 7000).TelomereLength, Is.EqualTo(7000.0).Within(1e-6));
        // 10000 * 0.5 / 2 = 2500
        Assert.That(ChromosomeTools.EstimateTelomereLengthFromTsRatio(0.5, referenceRatio: 2.0, referenceLength: 10000).TelomereLength,
            Is.EqualTo(2500.0).Within(1e-6));
        // NHANES 1999-2002: 3274 + 2413 * T/S
        Assert.That(ChromosomeTools.EstimateTelomereLengthFromTsRatio(1.0, slope: 2413, intercept: 3274).TelomereLength,
            Is.EqualTo(5687.0).Within(1e-6));
    }
}
