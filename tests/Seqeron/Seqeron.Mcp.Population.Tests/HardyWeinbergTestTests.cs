using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

[TestFixture]
public class HardyWeinbergTestTests
{
    [Test]
    public void HardyWeinbergTest_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => PopulationTools.HardyWeinbergTest("rs1", 25, 50, 25));
        // Zero samples is valid input; returns in-equilibrium with p-value 1.
        Assert.DoesNotThrow(() => PopulationTools.HardyWeinbergTest("rs0", 0, 0, 0));
    }

    [Test]
    public void HardyWeinbergTest_Binding_FordsMothData_InEquilibrium()
    {
        // Ford's scarlet tiger moth (Wikipedia): AA=1469, Aa=138, aa=5.
        //   E = (1467.40, 141.21, 3.40); χ² ≈ 0.8309; in equilibrium.
        var r = PopulationTools.HardyWeinbergTest("FORD_MOTH", 1469, 138, 5);

        Assert.Multiple(() =>
        {
            Assert.That(r.VariantId, Is.EqualTo("FORD_MOTH"));
            Assert.That(r.ExpectedHomozygousMajor, Is.EqualTo(1467.40).Within(0.1));
            Assert.That(r.ExpectedHeterozygous, Is.EqualTo(141.21).Within(0.1));
            Assert.That(r.ExpectedHomozygousMinor, Is.EqualTo(3.40).Within(0.1));
            Assert.That(r.ChiSquare, Is.EqualTo(0.8309).Within(0.01));
            Assert.That(r.PValue, Is.GreaterThan(0.05));
            Assert.That(r.InEquilibrium, Is.True);
        });
    }

    [Test]
    public void HardyWeinbergTest_Binding_ExcessHeterozygotes_DeviatesFromHwe()
    {
        // AA=10, Aa=80, aa=10 → E=(25,50,25); χ² = 9+18+9 = 36; not in equilibrium.
        var r = PopulationTools.HardyWeinbergTest("EXCESS_HET", 10, 80, 10);

        Assert.Multiple(() =>
        {
            Assert.That(r.ExpectedHomozygousMajor, Is.EqualTo(25.0).Within(1e-2));
            Assert.That(r.ExpectedHeterozygous, Is.EqualTo(50.0).Within(1e-2));
            Assert.That(r.ExpectedHomozygousMinor, Is.EqualTo(25.0).Within(1e-2));
            Assert.That(r.ChiSquare, Is.EqualTo(36.0).Within(1e-2));
            Assert.That(r.PValue, Is.LessThan(0.05));
            Assert.That(r.InEquilibrium, Is.False);
        });
    }

    [Test]
    public void HardyWeinbergTest_Method_SelectsExactAndMidP()
    {
        // PLINK 1.9 --hardy [midp] for 46/49/5: 0.09571 / 0.07388; scipy chi2.sf: 0.07503.
        var chi = PopulationTools.HardyWeinbergTest("v", 46, 49, 5);
        var exact = PopulationTools.HardyWeinbergTest("v", 46, 49, 5, method: "Exact");
        var midp = PopulationTools.HardyWeinbergTest("v", 46, 49, 5, method: "midp");

        Assert.Multiple(() =>
        {
            Assert.That(chi.PValue, Is.EqualTo(0.07503308464166027).Within(1e-12));
            Assert.That(exact.PValue, Is.EqualTo(0.09570899752040483).Within(1e-12));
            Assert.That(midp.PValue, Is.EqualTo(0.07387909984970976).Within(1e-12));
            Assert.That(exact.ChiSquare, Is.EqualTo(chi.ChiSquare));
            Assert.That(() => PopulationTools.HardyWeinbergTest("v", 1, 1, 1, method: "fisher"), Throws.ArgumentException);
        });
    }
}
