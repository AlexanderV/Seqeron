using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

/// <summary>
/// ihs_from_haplotypes and ehh_decay with missing alleles. assume_shared: scikit-allel 1.3.13 <c>ihs</c> (sign flipped to
/// Voight's ln(iHH_A/iHH_D)); exclude_chromosome: rehh 3.2.3 <c>calc_ehh</c> curves integrated with the same trapezoid rule.
/// </summary>
[TestFixture]
public class HaplotypeIhsTests
{
    private static readonly int[] Positions = new[] { 5000, 9000, 9500, 13500, 14000, 16000, 16500, 18500, 19000, 19500, 23500, 25500, 26000, 27000 };
    private static readonly string[] Haplotypes = new[] { "00101010100111", "10000110001110", "111101.1100101", "01110011011111", "1.1110.0000010", "1011.10011.11.", "00100001111001", "10.00011101101" };
    private static readonly double[] AlleleEdges = new[] { 0.2803019651541585, 0.3044891907681621, double.NaN, 0.15942773692810217, 0.08883121370661583, 0.3085887572710947, 0.6931471805599453, 0.02702867238791942, 0.32208349916911355, 0.35097692282409465, -0.2595111954850844, 1.1755733298042381, 0.6601073264817453, -0.1743533871447778 };
    private static readonly double[] RehhEdges = new[] { 0.30748469974796006, -0.5643143087169767, double.NaN, -0.0763729787845741, 0.42308670945798443, 0.11630045569616083, -0.6931471805599453, -0.3471961999841886, -0.4478858239921178, -0.2663722858650298, 0.2595111954850846, -1.000631880307906, -0.26236426446749156, 0.17435338714477774 };

    [Test]
    public void IhsFromHaplotypes_AssumeShared_MatchesScikitAllel()
    {
        for (int m = 0; m < Positions.Length; m++)
        {
            double? expected = double.IsNaN(AlleleEdges[m]) ? null : -AlleleEdges[m];
            double? actual;
            try { actual = PopulationTools.IhsFromHaplotypes(Haplotypes, Positions, m, minMaf: 0, includeEdges: true).UnstandardizedIhs; }
            catch (ArgumentException) { actual = null; }
            if (expected is null) Assert.That(actual, Is.Null, $"marker {m}");
            else Assert.That(actual, Is.EqualTo(expected.Value).Within(1e-12), $"marker {m}");
        }
    }

    [Test]
    public void IhsFromHaplotypes_ExcludeChromosome_MatchesRehh()
    {
        for (int m = 0; m < Positions.Length; m++)
        {
            double? expected = double.IsNaN(RehhEdges[m]) ? null : RehhEdges[m];
            double? actual;
            try { actual = PopulationTools.IhsFromHaplotypes(Haplotypes, Positions, m, minMaf: 0, includeEdges: true, missingAlleleHandling: "exclude_chromosome").UnstandardizedIhs; }
            catch (ArgumentException) { actual = null; }
            if (expected is null) Assert.That(actual, Is.Null, $"marker {m}");
            else Assert.That(actual, Is.EqualTo(expected.Value).Within(1e-12), $"marker {m}");
        }
    }

    [Test]
    public void IhsFromHaplotypes_DefaultsAreVoight_EdgeNotDecayedIsNull()
    {
        var r = PopulationTools.IhsFromHaplotypes(Haplotypes, Positions, 0, minMaf: 0);
        Assert.That(r.UnstandardizedIhs, Is.Null, "EHH has not decayed before the chromosome end (Voight 2006: no value)");
    }

    [Test]
    public void EhhDecay_HandExample_BothTreatments()
    {
        var window = new[] { "1.1", "111", "101", "111" };
        var shared = PopulationTools.EhhDecay(window, 0, "1");
        var excluded = PopulationTools.EhhDecay(window, 0, "1", "exclude_chromosome");
        Assert.Multiple(() =>
        {
            Assert.That(shared.Carriers, Is.EqualTo(4));
            Assert.That(shared.Ehh, Is.EqualTo(new double?[] { 1, 4.0 / 6, 4.0 / 6 }).Within(1e-15));
            Assert.That(excluded.Ehh, Is.EqualTo(new double?[] { 1, 1.0 / 3, 1.0 / 3 }).Within(1e-15)); // rehh calc_ehh: 1, 0.3333333, 0.3333333
        });
    }

    [Test]
    public void EhhDecay_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => PopulationTools.EhhDecay(new[] { "11" }, 0, "10"));
        Assert.Throws<ArgumentException>(() => PopulationTools.EhhDecay(new[] { "11" }, 0, "1", "drop"));
        Assert.Throws<ArgumentException>(() => PopulationTools.IhsFromHaplotypes(Haplotypes, Positions, 6, missingAlleleHandling: "drop"));
    }
}
