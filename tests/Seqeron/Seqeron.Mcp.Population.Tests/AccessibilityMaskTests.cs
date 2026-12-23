using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

/// <summary>
/// isAccessible of ihs_from_haplotypes and xpehh_scan: scikit-allel 1.3.13 <c>ihs</c> / <c>xpehh</c> with <c>is_accessible</c>
/// (iHS sign reversed to Voight's ln(iHH_A/iHH_D)), on the data of the library tests with five inaccessible stretches.
/// </summary>
[TestFixture]
public class AccessibilityMaskTests
{
    private static readonly int[] Positions = new[] { 10000, 11862, 13967, 15352, 17632, 18202, 21103, 51103, 53410, 54529, 56570, 58034, 59554, 61754, 62852, 65299, 66855, 68128 };
    private static readonly string[] Pop1 = new[] { "111111000001100111", "111110000001110111", "110110100000101010", "111110100000101010", "111111000001110111", "100011000000011010", "111100000001110101", "111100110000111010", "100011000000011010", "111110100000001010", "111111000001110111", "100011100000011010" };
    private static readonly string[] Pop2 = new[] { "111111100011110111", "100011000000011010", "111110100000101010", "111111000011111101", "111111000101110111", "110111000001110111", "111010100010101010", "111100100000100110", "111111000001110111", "111111000000010111" };
    private static readonly double?[] Ihs = new double?[] { null, 0.853186013853698, 0.03308030275192558, 0.6188004532516458, -0.5374325347104352, -0.5310546089261581, 0.29250799429790164, null, null, null, null, -0.5400064937812146, 0.5409983325121756, -0.24590369299519332, 0.7753139999773884, -0.7753139999773885, null, -0.2002455392852455 };
    private static readonly double[] XpEhh = new[] { -0.2651956257676331, -0.28813604604139453, -0.27548024158832946, -0.36683302444355426, -0.3953130602741275, -0.40887554670813087, 0.010953284277924127, -0.0651278356323498, -0.019759944544079797, 0.20379677718757633, 0.7591823514699814, 0.6844109515393211, 0.6161334595202553, 0.1635281682982198, 0.78811406695058, 0.7522129107723805, 0.48981030362317707, 0.6940799134285283 };

    private static bool[] Mask()
    {
        var mask = Enumerable.Repeat(true, 68200).ToArray();
        foreach (var (first, last) in new[] { (11000, 11999), (15000, 15500), (20000, 29999), (52000, 52500), (60000, 60800) })
            for (int p = first; p <= last; p++)
                mask[p - 1] = false;
        return mask;
    }

    [Test]
    public void IhsFromHaplotypes_IsAccessible_MatchesScikitAllel()
    {
        var mask = Mask();
        for (int m = 0; m < Positions.Length; m++)
        {
            double? actual;
            try { actual = PopulationTools.IhsFromHaplotypes(Pop1, Positions, m, minMaf: 0, includeEdges: true, isAccessible: mask).UnstandardizedIhs; }
            catch (ArgumentException) { actual = null; }
            if (Ihs[m] is null) Assert.That(actual, Is.Null, $"marker {m}");
            else Assert.That(actual, Is.EqualTo(Ihs[m]!.Value).Within(1e-12), $"marker {m}");
        }
    }

    [Test]
    public void XpehhScan_IsAccessible_MatchesScikitAllel()
    {
        var scores = PopulationTools.XpehhScan(Pop1, Pop2, Positions, includeEdges: true, isAccessible: Mask()).Scores;
        Assert.That(scores.Select(s => s!.Value), Is.EqualTo(XpEhh).Within(1e-12));
    }

    [Test]
    public void IsAccessible_Validation()
    {
        Assert.Throws<ArgumentException>(() => PopulationTools.IhsFromHaplotypes(Pop1, Positions, 2, isAccessible: new bool[100]));
        Assert.Throws<ArgumentException>(() => PopulationTools.XpehhScan(Pop1, Pop2, Positions, method: "selscan", isAccessible: Mask()));
    }
}
