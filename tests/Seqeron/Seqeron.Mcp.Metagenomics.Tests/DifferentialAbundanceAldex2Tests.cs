using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2 and the transform option of differential_abundance.
[TestFixture]
public class DifferentialAbundanceAldex2Tests
{
    private static readonly double[][] Counts =
    {
        new double[] { 10, 0, 5, 85 }, new double[] { 20, 3, 7, 70 }, new double[] { 15, 1, 9, 75 },
        new double[] { 40, 2, 1, 57 }, new double[] { 55, 6, 2, 37 }, new double[] { 48, 0, 3, 49 }
    };

    private static AbundanceSample[] Samples(int skip) => Counts.Skip(skip).Take(3)
        .Select(s => new AbundanceSample(s.Select((v, f) => new AbundanceItem($"f{f + 1}", v)).ToArray()))
        .ToArray();

    private static Dictionary<string, double>[] Dictionaries(int skip) => Counts.Skip(skip).Take(3)
        .Select(s => s.Select((v, f) => (v, f)).ToDictionary(p => $"f{p.f + 1}", p => p.v))
        .ToArray();

    [Test]
    public void DifferentialAbundanceAldex2_Binding_DelegatesToTheAnalyzer()
    {
        var result = MetagenomicsTools.DifferentialAbundanceAldex2(
            Samples(0), Samples(3), monteCarloSamples: 32, denominator: "median", paired: true, seed: 7);

        var expected = MetagenomicsAnalyzer.AnalyzeDifferentialAbundanceAldex2(Dictionaries(0), Dictionaries(3),
            new MetagenomicsAnalyzer.Aldex2Options
            {
                MonteCarloSamples = 32,
                Denominator = MetagenomicsAnalyzer.Aldex2Denominator.Median,
                Paired = true,
                Seed = 7
            });
        Assert.Multiple(() =>
        {
            Assert.That(result.Items.Select(i => i.Taxon), Is.EqualTo(new[] { "f1", "f2", "f3", "f4" }));
            Assert.That(result.Items.Select(i => (i.Effect, i.WelchPValue, i.WilcoxonAdjustedPValue)),
                Is.EqualTo(expected.Select(t => (t.Effect, t.WelchPValue, t.WilcoxonAdjustedPValue))));
        });
    }

    [Test]
    public void DifferentialAbundanceAldex2_UnknownDenominator_Throws()
    {
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.DifferentialAbundanceAldex2(
            Samples(0), Samples(3), denominator: "clr"));
    }

    [Test]
    public void DifferentialAbundance_ClrTransform_GivesTheDifferenceOfMeanClr()
    {
        var result = MetagenomicsTools.DifferentialAbundance(Samples(0), Samples(3), transform: "clr");

        // scikit-bio clr(x + 0.5)/ln 2 and SciPy ttest_ind(equal_var=False).
        var first = result.Items.Single(i => i.Taxon == "f1");
        Assert.Multiple(() =>
        {
            Assert.That(first.FoldChange, Is.EqualTo(1.70436967).Within(1e-7));
            Assert.That(first.PValue, Is.EqualTo(0.00858781).Within(1e-8));
            Assert.Throws<ArgumentException>(() =>
                MetagenomicsTools.DifferentialAbundance(Samples(0), Samples(3), transform: "log"));
        });
    }
}
