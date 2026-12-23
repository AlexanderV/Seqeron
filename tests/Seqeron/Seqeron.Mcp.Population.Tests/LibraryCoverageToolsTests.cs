using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

/// <summary>
/// multiallelic_allele_frequencies, multiallelic_minor_allele_frequency, observed_heterozygosity, ehh,
/// standardize_ihs and scan_ihs_windows. Expected values are hand counts from the definitions
/// (scikit-allel to_frequencies / heterozygosity_observed, Sabeti et al. 2002, Voight et al. 2006).
/// </summary>
[TestFixture]
public class LibraryCoverageToolsTests
{
    private static readonly int[][] Calls = [[0, 1], [2, 2], [-1, 0]];

    [Test]
    public void Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => PopulationTools.MultiallelicAlleleFrequencies([]));
        Assert.DoesNotThrow(() => PopulationTools.MultiallelicMinorAlleleFrequency([]));
        Assert.DoesNotThrow(() => PopulationTools.ObservedHeterozygosity([]));
        Assert.DoesNotThrow(() => PopulationTools.Ehh([]));
        Assert.DoesNotThrow(() => PopulationTools.StandardizeIhs([]));
        Assert.DoesNotThrow(() => PopulationTools.ScanIhsWindows([]));
        Assert.Throws<ArgumentException>(() => PopulationTools.MultiallelicAlleleFrequencies([[0, 100_001]]));
        Assert.Throws<ArgumentException>(() => PopulationTools.MultiallelicMinorAlleleFrequency(Calls, "major"));
        Assert.Throws<ArgumentException>(() => PopulationTools.ObservedHeterozygosity([null!]));
        Assert.Throws<ArgumentException>(() => PopulationTools.Ehh(["01", "0"]));
        Assert.Throws<ArgumentException>(() => PopulationTools.StandardizeIhs([null!]));
        Assert.Throws<ArgumentOutOfRangeException>(() => PopulationTools.StandardizeIhs([], binCount: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => PopulationTools.ScanIhsWindows([], windowSize: 0));
    }

    [Test]
    public void MultiallelicFrequenciesAndMaf_Binding()
    {
        Assert.Multiple(() =>
        {
            Assert.That(PopulationTools.MultiallelicAlleleFrequencies(Calls).Frequencies, Is.EqualTo(new[] { 0.4, 0.2, 0.4 }));
            Assert.That(PopulationTools.MultiallelicMinorAlleleFrequency(Calls).Maf, Is.EqualTo(0.4));
            Assert.That(PopulationTools.MultiallelicMinorAlleleFrequency(Calls, "non_major").Maf, Is.EqualTo(0.6).Within(1e-15));
            Assert.That(PopulationTools.MultiallelicMinorAlleleFrequency([[-1, -1]]).Maf, Is.Null);
        });
    }

    [Test]
    public void ObservedHeterozygosity_Binding()
    {
        Assert.Multiple(() =>
        {
            Assert.That(PopulationTools.ObservedHeterozygosity([[0, 1], [1, 1], [0, 2], [-1, 0]]).HeterozygosityObserved,
                Is.EqualTo(2.0 / 3).Within(1e-15));
            Assert.That(PopulationTools.ObservedHeterozygosity([[-1, 0]]).HeterozygosityObserved, Is.Null);
        });
    }

    [Test]
    public void Ehh_Binding()
    {
        Assert.Multiple(() =>
        {
            Assert.That(PopulationTools.Ehh(["0110", "0110", "0111", "1110"]).Ehh, Is.EqualTo(1.0 / 6).Within(1e-15));
            // assume_shared: the pair stays identical across the missing allele; exclude_chromosome: one chromosome left.
            Assert.That(PopulationTools.Ehh(["0.1", "001"]).Ehh, Is.EqualTo(1.0));
            Assert.That(PopulationTools.Ehh(["0.1", "001"], "exclude_chromosome").Ehh, Is.Null);
        });
    }

    [Test]
    public void StandardizeIhsAndWindowScan_Binding()
    {
        var z = PopulationTools.StandardizeIhs(
            [new(0.5, 0.52), new(1.5, 0.52), new(2.5, 0.52), new(1.0, 0.9), new(null, 0.52)]).Standardized;
        var windows = PopulationTools.ScanIhsWindows([2.5, null, 0.1, -3.0, 1.0, 2.0], windowSize: 2).Windows;

        Assert.Multiple(() =>
        {
            Assert.That(z, Is.EqualTo(new double?[] { -1.0, 0.0, 1.0, null, null }));
            Assert.That(windows.Select(w => (w.SnpCount, w.ExtremeCount)), Is.EqualTo(new[] { (2, 1), (2, 1), (1, 0) }));
            Assert.That(windows.Select(w => w.ProportionExtreme), Is.EqualTo(new[] { 0.5, 0.5, 0.0 }));
        });
    }
}
