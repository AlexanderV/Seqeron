using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.MannWhitneyU. Values: scipy.stats.mannwhitneyu (SciPy 1.18.1).
[TestFixture]
public class MannWhitneyUTests
{
    private static readonly double[] X = { 19, 22, 16, 29, 24 };
    private static readonly double[] Y = { 20, 11, 17, 12 };

    [Test]
    public void MannWhitneyU_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.MannWhitneyU(Array.Empty<double>(), Y));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.MannWhitneyU(X, Y, alternative: "x"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.MannWhitneyU(X, Y, method: "x"));
    }

    [Test]
    public void MannWhitneyU_Binding_InvokesSuccessfully()
    {
        var two = MetagenomicsTools.MannWhitneyU(X, Y);
        var greater = MetagenomicsTools.MannWhitneyU(X, Y, "greater", "asymptotic");

        Assert.Multiple(() =>
        {
            Assert.That(two.U1, Is.EqualTo(17));
            Assert.That(two.U2, Is.EqualTo(3));
            Assert.That(two.PValue, Is.EqualTo(0.1111111111111111).Within(1e-12));
            Assert.That(greater.PValue, Is.EqualTo(0.055673443266570206).Within(1e-12));
        });
    }
}
