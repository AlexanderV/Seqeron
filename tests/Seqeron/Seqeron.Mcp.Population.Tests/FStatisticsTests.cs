using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

[TestFixture]
public class FStatisticsTests
{
    [Test]
    public void FStatistics_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => PopulationTools.FStatistics(
            "Pop1", "Pop2",
            new[] { new VariantDataItem(20, 50, 24, 50, 0.4, 0.5) }));

        // Empty variant data is valid input; statistics are undefined (null).
        Assert.DoesNotThrow(() => PopulationTools.FStatistics(
            "Pop1", "Pop2", Array.Empty<VariantDataItem>()));
    }

    [Test]
    public void FStatistics_Binding_InvokesSuccessfully()
    {
        // Two-locus hand calculation (POP-FST-001):
        //   H_I = 0.44, H_S = 0.475, H_T = 0.4875
        //   Fis = 7/95, Fit = 19/195, Fst = 1/39
        var stats = PopulationTools.FStatistics(
            "Pop1", "Pop2",
            new[]
            {
                new VariantDataItem(20, 50, 24, 50, 0.4, 0.5),
                new VariantDataItem(30, 50, 14, 50, 0.5, 0.3),
            });

        Assert.Multiple(() =>
        {
            Assert.That(stats.Population1, Is.EqualTo("Pop1"));
            Assert.That(stats.Population2, Is.EqualTo("Pop2"));
            Assert.That(stats.Fis, Is.EqualTo(7.0 / 95.0).Within(1e-10));
            Assert.That(stats.Fit, Is.EqualTo(19.0 / 195.0).Within(1e-10));
            Assert.That(stats.Fst, Is.EqualTo(1.0 / 39.0).Within(1e-10));

            // Wright partition identity holds exactly.
            Assert.That(1 - stats.Fit!.Value,
                Is.EqualTo((1 - stats.Fis!.Value) * (1 - stats.Fst!.Value)).Within(1e-10));
        });
    }

    [Test]
    public void FStatistics_Binding_ExcessHeterozygosity_NegativeFis()
    {
        // Single locus, HetObs 60/100 and 60/100, p=0.3 and 0.7.
        //   Fis = -3/7, Fit = -1/5, Fst = 4/25.
        var stats = PopulationTools.FStatistics(
            "Pop1", "Pop2",
            new[] { new VariantDataItem(60, 100, 60, 100, 0.3, 0.7) });

        Assert.Multiple(() =>
        {
            Assert.That(stats.Fis, Is.EqualTo(-3.0 / 7.0).Within(1e-10));
            Assert.That(stats.Fit, Is.EqualTo(-1.0 / 5.0).Within(1e-10));
            Assert.That(stats.Fst, Is.EqualTo(4.0 / 25.0).Within(1e-10));
        });
    }

    [Test]
    public void FStatistics_WeirCockerham_AndUndefined()
    {
        // scikit-allel / hierfstat reference values (see POP-FST-001 evidence).
        var wc = PopulationTools.FStatistics("a", "b", new[]
        {
            new VariantDataItem(20, 50, 24, 50, 0.4, 0.5),
            new VariantDataItem(30, 50, 14, 50, 0.5, 0.3),
        }, "weir_cockerham");
        var empty = PopulationTools.FStatistics("a", "b", Array.Empty<VariantDataItem>());

        Assert.Multiple(() =>
        {
            Assert.That(wc.Fst, Is.EqualTo(0.039591836734693873).Within(1e-12));
            Assert.That(wc.Fis, Is.EqualTo(0.08372290692732665).Within(1e-12));
            Assert.That(wc.Fit, Is.EqualTo(0.12).Within(1e-12));
            Assert.That(empty.Fst, Is.Null);
            Assert.That(empty.Fis, Is.Null);
            Assert.That(empty.Fit, Is.Null);
            Assert.Throws<ArgumentException>(() => PopulationTools.FStatistics(
                "a", "b", Array.Empty<VariantDataItem>(), "nei"));
        });
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase(" Wright ")]
    [TestCase("WEIR_COCKERHAM")]
    [TestCase(" Weir-Cockerham")]
    public void EstimatorParsing_IgnoresCaseBlanksAndNull(string? estimator)
    {
        Assert.DoesNotThrow(() => PopulationTools.FStatistics(
            "a", "b", new[] { new VariantDataItem(20, 50, 24, 50, 0.4, 0.5) }, estimator));
        if (estimator is null || !estimator.ToUpperInvariant().Contains("WEIR"))
        {
            var p = new[] { new AlleleItem(0.4, 50) };
            Assert.DoesNotThrow(() => PopulationTools.Fst(p, p, estimator));
            Assert.DoesNotThrow(() => PopulationTools.Fst(p, p, " HUDSON "));
            Assert.DoesNotThrow(() => PopulationTools.PairwiseFst(
                new[] { new PopulationItem("x", p), new PopulationItem("y", p) }, estimator));
        }
    }
}
