namespace Seqeron.Genomics.Tests.Mutation;

/// <summary>
/// Targeted mutation-killing tests for MetagenomicsAnalyzer.cs (checklist 04 rows 53-57,
/// 194-197). They pin DifferentialAbundance (Welch two-sample t-test, p-value of R t.test / scipy
/// ttest_ind(equal_var=False), and the log2 fold-change / significance rule) to sourced values.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzerMutationTests
{
    private static IReadOnlyDictionary<string, double>[] Samples(string taxon, params double[] values) =>
        values.Select(v => (IReadOnlyDictionary<string, double>)
            new Dictionary<string, double> { [taxon] = v }).ToArray();

    [Test]
    public void DifferentialAbundance_WelchTTest_PValueAndFoldChangeAreExact()
    {
        // taxon "T": condition1 = {1,2,3} (mean 2), condition2 = {4,5,6} (mean 5).
        var c1 = Samples("T", 1, 2, 3);
        var c2 = Samples("T", 4, 5, 6);

        var result = MetagenomicsAnalyzer.DifferentialAbundance(c1, c2).Single();

        result.Taxon.Should().Be("T");
        result.FoldChange.Should().BeApproximately(Math.Log2(5.0 / 2.0), 1e-9, "log2(mean2/mean1)");
        result.PValue.Should().BeApproximately(0.021311641128756713, 1e-12,
            "scipy ttest_ind([1,2,3],[4,5,6], equal_var=False) = R t.test");
        result.Significant.Should().BeTrue("p < 0.05 and |log2FC| > 1");
    }

    [Test]
    public void DifferentialAbundance_EqualMeans_NotSignificant_PValueOne()
    {
        // Equal means → t = 0 → p = 1.0; fold change 1 → log2FC 0 → not significant.
        var c1 = Samples("T", 2, 4, 6); // mean 4
        var c2 = Samples("T", 3, 4, 5); // mean 4
        var result = MetagenomicsAnalyzer.DifferentialAbundance(c1, c2).Single();

        result.PValue.Should().BeApproximately(1.0, 1e-12);
        result.FoldChange.Should().BeApproximately(0.0, 1e-9);
        result.Significant.Should().BeFalse();
    }

    [Test]
    public void DifferentialAbundance_IdenticalConstantGroups_PValueOne()
    {
        // var1 == var2 == 0 and mean1 == mean2 → p = 1.0 (degenerate-variance guard).
        var c1 = Samples("T", 5, 5, 5);
        var c2 = Samples("T", 5, 5, 5);
        MetagenomicsAnalyzer.DifferentialAbundance(c1, c2).Single().PValue.Should().Be(1.0);
    }

    [Test]
    public void DifferentialAbundance_ConstantGroupsDifferentMeans_PValueZero()
    {
        // var1 == var2 == 0 but mean1 != mean2 → p = 0.0 (separable, zero-variance branch).
        var c1 = Samples("T", 2, 2, 2);
        var c2 = Samples("T", 9, 9, 9);
        MetagenomicsAnalyzer.DifferentialAbundance(c1, c2).Single().PValue.Should().Be(0.0);
    }

    [Test]
    public void DifferentialAbundance_FewerThanTwoSamples_PValueOne()
    {
        // group with <2 observations → t-test returns 1.0.
        var c1 = Samples("T", 5);        // single sample
        var c2 = Samples("T", 1, 9);
        MetagenomicsAnalyzer.DifferentialAbundance(c1, c2).Single().PValue.Should().Be(1.0);
    }

    [Test]
    public void DifferentialAbundance_ZeroBaselineMean_FoldChangeIsPositiveInfinityDirection()
    {
        // mean1 == 0, mean2 > 0 → log2(mean2/mean1) = +∞.
        var c1 = Samples("T", 0, 0, 0);
        var c2 = Samples("T", 4, 5, 6);
        var result = MetagenomicsAnalyzer.DifferentialAbundance(c1, c2).Single();

        result.FoldChange.Should().Be(double.PositiveInfinity);
    }

    [Test]
    public void DifferentialAbundance_EmptyCondition_YieldsNothing()
    {
        var c2 = Samples("T", 1, 2, 3);
        MetagenomicsAnalyzer.DifferentialAbundance(System.Array.Empty<IReadOnlyDictionary<string, double>>(), c2)
            .Should().BeEmpty();
    }
}
