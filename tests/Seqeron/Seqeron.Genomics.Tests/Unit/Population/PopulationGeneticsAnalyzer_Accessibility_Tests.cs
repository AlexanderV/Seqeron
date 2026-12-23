using Seqeron.Genomics.Population;
using static Seqeron.Genomics.Population.PopulationGeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Population;

/// <summary>
/// Accessibility-based marker distances (scikit-allel 1.3.13 <c>compute_ihh_gaps</c> with <c>is_accessible</c>; test unit POP-SELECT-001).
/// With a mask the step between neighbouring markers is the accessible fraction of the gap and gap_scale is not applied (max_gap still
/// tests the physical gap). Reference values: scikit-allel <c>ihs</c> (min_maf 0, include_edges, sign reversed to the Voight convention)
/// and <c>xpehh</c> on the data of <see cref="PopulationGeneticsAnalyzer_SelectionScans_Tests"/> with the mask below
/// (5 inaccessible stretches). Separately, 4 x 60 random data sets with random masks, gap_scale and max_gap agreed with scikit-allel
/// to 1e-9 (relative; 3,432 iHS and 7,650 XP-EHH values).
/// </summary>
[TestFixture]
public class PopulationGeneticsAnalyzer_Accessibility_Tests
{
    private static readonly int[] Positions = new[] { 10000, 11862, 13967, 15352, 17632, 18202, 21103, 51103, 53410, 54529, 56570, 58034, 59554, 61754, 62852, 65299, 66855, 68128 };
    private static readonly string[] Pop1 = new[] { "111111000001100111", "111110000001110111", "110110100000101010", "111110100000101010", "111111000001110111", "100011000000011010", "111100000001110101", "111100110000111010", "100011000000011010", "111110100000001010", "111111000001110111", "100011100000011010" };
    private static readonly string[] Pop2 = new[] { "111111100011110111", "100011000000011010", "111110100000101010", "111111000011111101", "111111000101110111", "110111000001110111", "111010100010101010", "111100100000100110", "111111000001110111", "111111000000010111" };

    // 1-based positions 11000-11999, 15000-15500, 20000-29999, 52000-52500 and 60000-60800 are inaccessible.
    private static bool[] Mask()
    {
        var mask = Enumerable.Repeat(true, 68200).ToArray();
        foreach (var (first, last) in new[] { (11000, 11999), (15000, 15500), (20000, 29999), (52000, 52500), (60000, 60800) })
            for (int p = first; p <= last; p++)
                mask[p - 1] = false;
        return mask;
    }

    private static readonly double[] AllelIhsAccessible = new[] { double.NaN, 0.853186013853698, 0.03308030275192558, 0.6188004532516458, -0.5374325347104352, -0.5310546089261581, 0.29250799429790164, double.NaN, double.NaN, double.NaN, double.NaN, -0.5400064937812146, 0.5409983325121756, -0.24590369299519332, 0.7753139999773884, -0.7753139999773885, double.NaN, -0.2002455392852455 };
    private static readonly double[] AllelIhsPlain = new[] { double.NaN, 0.8008493829633311, -0.0025126856164022137, 0.6038764419082915, -0.3718895855976179, -0.5096283497627536, 0.29358199918765304, double.NaN, double.NaN, double.NaN, double.NaN, -0.547842729587774, 0.5211017515570623, -0.23126640502757861, 0.7750737900384493, -0.7750737900384495, double.NaN, -0.20211043996877373 };
    private static readonly double[] AllelXpEhhAccessible = new[] { -0.2651956257676331, -0.28813604604139453, -0.27548024158832946, -0.36683302444355426, -0.3953130602741275, -0.40887554670813087, 0.010953284277924127, -0.0651278356323498, -0.019759944544079797, 0.20379677718757633, 0.7591823514699814, 0.6844109515393211, 0.6161334595202553, 0.1635281682982198, 0.78811406695058, 0.7522129107723805, 0.48981030362317707, 0.6940799134285283 };

    private static double[] Ihs(IhsOptions options) =>
        Enumerable.Range(0, Positions.Length).Select(c =>
        {
            try { return CalculateIHS(Pop1, Positions, c, options).UnstandardizedIHS; }
            catch (ArgumentException) { return double.NaN; } // monomorphic core
        }).ToArray();

    [Test]
    public void CalculateIHS_WithAccessibilityMask_MatchesScikitAllel()
    {
        var scores = Ihs(new IhsOptions { MinMaf = 0, IncludeEdges = true, IsAccessible = Mask() });
        Assert.That(scores, Is.EqualTo(AllelIhsAccessible).Within(1e-12).Or.NaN);
    }

    [Test]
    public void CalculateIHS_WithoutMask_StillMatchesScikitAllelGapScaling()
    {
        var scores = Ihs(new IhsOptions { MinMaf = 0, IncludeEdges = true });
        Assert.That(scores, Is.EqualTo(AllelIhsPlain).Within(1e-12).Or.NaN);
    }

    [Test]
    public void CalculateIHS_FullyAccessibleMask_DoesNotRescaleWideGaps()
    {
        // Every base accessible: step = map distance (no gap_scale), unlike the default 20 kb rescaling.
        var all = Enumerable.Repeat(true, 68200).ToArray();
        var masked = Ihs(new IhsOptions { MinMaf = 0, IncludeEdges = true, IsAccessible = all });
        var unscaled = Ihs(new IhsOptions { MinMaf = 0, IncludeEdges = true, GapScale = null });
        Assert.That(masked, Is.EqualTo(unscaled).Within(1e-12).Or.NaN);
    }

    [Test]
    public void ScanXpEhh_WithAccessibilityMask_MatchesScikitAllel()
    {
        var scores = ScanXpEhh(Pop1, Pop2, Positions, new XpEhhOptions { IncludeEdges = true, IsAccessible = Mask() });
        Assert.That(scores, Is.EqualTo(AllelXpEhhAccessible).Within(1e-12));
    }

    [Test]
    public void MaxGap_StillUsesPhysicalGap_WhenMaskGiven()
    {
        // The 30 kb physical gap before marker 6 exceeds MaxGap = 25 kb although only a tenth of its bases are accessible.
        var sparse = new bool[68200];
        for (int p = 0; p < sparse.Length; p += 10)
            sparse[p] = true;
        var options = new IhsOptions { MinMaf = 0, IncludeEdges = true, IsAccessible = sparse, MaxGap = 25000 };
        Assert.That(CalculateIHS(Pop1, Positions, 6, options).UnstandardizedIHS, Is.NaN);
    }

    [Test]
    public void Mask_Validation()
    {
        Assert.Throws<ArgumentException>(() => CalculateIHS(Pop1, Positions, 2, new IhsOptions { IsAccessible = new bool[68128] }), "mask not longer than the last position");
        Assert.Throws<ArgumentException>(() => ScanXpEhh(Pop1, Pop2, Positions, new XpEhhOptions { IsAccessible = new bool[100] }));
        Assert.Throws<ArgumentException>(() => ScanXpEhh(Pop1, Pop2, Positions, new XpEhhOptions { Method = XpEhhMethod.Selscan, IsAccessible = Mask() }));
        Assert.Throws<ArgumentException>(() => CalculateIhh12(Pop1, Positions, 2, new IhsOptions { IsAccessible = Mask() }));
    }

    [Test]
    public void IsAccessible_IsCopiedWhenTheOptionsAreBuilt_SoAReusedArrayIsReadAfresh()
    {
        var mask = Mask().ToArray();
        var before = Ihs(new IhsOptions { MinMaf = 0, IncludeEdges = true, IsAccessible = mask });
        var options = new IhsOptions { MinMaf = 0, IncludeEdges = true, IsAccessible = mask };
        Array.Fill(mask, true);
        var after = Ihs(new IhsOptions { MinMaf = 0, IncludeEdges = true, IsAccessible = mask });
        var full = Ihs(new IhsOptions { MinMaf = 0, IncludeEdges = true, GapScale = null });

        Assert.That(Ihs(options), Is.EqualTo(before).Within(1e-12).Or.NaN);
        Assert.That(after, Is.EqualTo(full).Within(1e-12).Or.NaN);
    }
}
