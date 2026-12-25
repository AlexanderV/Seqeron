using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.FindSignificantTaxa. Values: scipy.stats.mannwhitneyu (SciPy 1.18.1).
[TestFixture]
public class FindSignificantTaxaTests
{
    private static readonly int[] Groups = { 1, 1, 1, 1, 1, 2, 2, 2, 2 };

    private static AbundanceSample[] Samples() => new double[] { 19, 22, 16, 29, 24, 20, 11, 17, 12 }
        .Select(v => new AbundanceSample(new[] { new AbundanceItem("T", v) })).ToArray();

    [Test]
    public void FindSignificantTaxa_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MetagenomicsTools.FindSignificantTaxa(Array.Empty<AbundanceSample>(), Array.Empty<int>()));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindSignificantTaxa(Samples(), new[] { 1, 2 }));
    }

    [Test]
    public void FindSignificantTaxa_Binding_InvokesSuccessfully()
    {
        var two = MetagenomicsTools.FindSignificantTaxa(Samples(), Groups).Items.Single();
        var greater = MetagenomicsTools.FindSignificantTaxa(Samples(), Groups, pThreshold: 0.06, alternative: "greater").Items.Single();

        Assert.Multiple(() =>
        {
            Assert.That(two.U, Is.EqualTo(17));
            Assert.That(two.PValue, Is.EqualTo(0.1111111111111111).Within(1e-12));
            Assert.That(two.Significant, Is.False);
            Assert.That(greater.PValue, Is.EqualTo(0.05555555555555555).Within(1e-12));
            Assert.That(greater.Significant, Is.True);
        });
    }
}
