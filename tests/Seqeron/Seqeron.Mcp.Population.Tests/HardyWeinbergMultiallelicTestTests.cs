using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

[TestFixture]
public class HardyWeinbergMultiallelicTestTests
{
    private static readonly int[][] TriAllelic = [[20], [31, 15], [26, 28, 12]];

    [Test]
    public void HardyWeinbergMultiallelicTest_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => PopulationTools.HardyWeinbergMultiallelicTest("v", [[0], [0, 0]]));
        Assert.Throws<ArgumentException>(() => PopulationTools.HardyWeinbergMultiallelicTest("v", [[1], [1]]));
        Assert.Throws<ArgumentException>(() => PopulationTools.HardyWeinbergMultiallelicTest("v", TriAllelic, method: "chi"));
        Assert.Throws<ArgumentException>(() => PopulationTools.HardyWeinbergMultiallelicTest("v", TriAllelic, maxTables: 10));
        Assert.Throws<ArgumentException>(() => PopulationTools.HardyWeinbergMultiallelicTest("v", TriAllelic, maxTables: 300_000_000));
        Assert.Throws<ArgumentException>(() => PopulationTools.HardyWeinbergMultiallelicTest("v", TriAllelic, permutations: 20_000_000));
    }

    [Test]
    public void HardyWeinbergMultiallelicTest_Binding_MatchesRHWTriExact()
    {
        // CRAN HardyWeinberg 1.7.9 HWTriExact: autosomal and with male allele counts.
        var autosomal = PopulationTools.HardyWeinbergMultiallelicTest("v", TriAllelic);
        var xLinked = PopulationTools.HardyWeinbergMultiallelicTest("x", [[5], [6, 3], [2, 4, 2]], [7, 5, 3]);
        var monteCarlo = PopulationTools.HardyWeinbergMultiallelicTest("v", TriAllelic, method: "Monte-Carlo", permutations: 20_000);

        Assert.Multiple(() =>
        {
            Assert.That(autosomal.PValue, Is.EqualTo(0.84308106730425214).Within(1e-12));
            Assert.That(autosomal.Method, Is.EqualTo("exact"));
            Assert.That(xLinked.PValue, Is.EqualTo(0.72066854996404583).Within(1e-12));
            Assert.That(monteCarlo.Method, Is.EqualTo("montecarlo"));
            Assert.That(monteCarlo.PValue, Is.EqualTo(0.8430810673).Within(4 * monteCarlo.StandardError));
        });
    }
}
