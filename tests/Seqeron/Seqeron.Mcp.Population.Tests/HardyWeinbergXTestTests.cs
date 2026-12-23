using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

[TestFixture]
public class HardyWeinbergXTestTests
{
    [Test]
    public void HardyWeinbergXTest_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => PopulationTools.HardyWeinbergXTest("v", 0, 0, 0, 0, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => PopulationTools.HardyWeinbergXTest("v", -1, 0, 0, 0, 0));
        Assert.Throws<ArgumentException>(() => PopulationTools.HardyWeinbergXTest("v", 1, 1, 1, 1, 1, method: "fisher"));
    }

    [Test]
    public void HardyWeinbergXTest_Binding_MatchesRHardyWeinberg()
    {
        // CRAN HardyWeinberg 1.7.9: HWExact(c(A=399,B=205,AA=230,AB=314,BB=97), x.linked=TRUE).
        var exact = PopulationTools.HardyWeinbergXTest("v", 399, 205, 230, 314, 97);
        var midp = PopulationTools.HardyWeinbergXTest("v", 399, 205, 230, 314, 97, method: "midp");
        var chi = PopulationTools.HardyWeinbergXTest("v", 399, 205, 230, 314, 97, method: "chisquare");

        Assert.Multiple(() =>
        {
            Assert.That(exact.PValue, Is.EqualTo(0.04912510254933879).Within(1e-11));
            Assert.That(exact.InEquilibrium, Is.False);
            Assert.That(midp.PValue, Is.EqualTo(0.04905842852647893).Within(1e-11));
            Assert.That(chi.PValue, Is.EqualTo(0.05036270505584301).Within(1e-11));
            Assert.That(chi.ChiSquare, Is.EqualTo(5.97700871375037).Within(1e-10));
            Assert.That(exact.MaleAlleleFrequency, Is.EqualTo(399.0 / 604).Within(1e-15));
        });
    }
}
