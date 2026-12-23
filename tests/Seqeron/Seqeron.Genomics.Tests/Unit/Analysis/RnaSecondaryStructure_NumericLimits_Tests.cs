using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// Numeric limits of the RNA secondary-structure API: scaling of the accessibility partition function and
/// integer-overflow / argument guards. ViennaRNA 2.7.2 references: NNDB parameter file, d2 dangles, hard constraint
/// <c>hc_add_up</c> on the region, ΔG_open = G_constrained − G (kcal/mol).
/// </summary>
[TestFixture]
public class RnaSecondaryStructure_NumericLimits_Tests
{
    private static readonly string LongTail = "GGGAAACCC" + new string('A', 3000);
    private const double Rt37 = 1.98717e-3 * 310.15;

    [Test]
    public void RegionAccessibility_LongUnpairableTail_IsOne()
    {
        // A has no partner (no U): the region in the tail is unpaired in every structure.
        Assert.That(CalculateRegionUnpairedProbability(LongTail, 2000, 14), Is.EqualTo(1.0).Within(1e-9));
        Assert.That(CalculateRegionOpeningEnergy(LongTail, 2000, 14), Is.EqualTo(0.0).Within(1e-6));
    }

    [Test]
    public void RegionAccessibility_LongTail_HairpinArm_MatchesViennaRNA()
        => Assert.That(CalculateRegionOpeningEnergy(LongTail, 2, 3), Is.EqualTo(2.8917).Within(0.01));

    // 600 nt of G/C: ln Z leaves the double range at ViennaRNA's default (unknown-MFE) scale. ViennaRNA's G differs here
    // by its missing NNDB bulge terms (B12.md), so the references are the independent outside algorithm (u = 1) and
    // exact ensemble inequalities.
    [Test]
    public void RegionAccessibility_StableGc600_AgreesWithPartitionFunction()
    {
        string gc = string.Concat(Enumerable.Repeat("GGGCGCCGGCCGCGGCCCGC", 30));
        double one = CalculateRegionUnpairedProbability(gc, 300, 1);
        Assert.That(one, Is.EqualTo(CalculatePartitionFunction(gc).UnpairedProbabilities[300]).Within(1e-6).Percent.Or
            .EqualTo(CalculatePartitionFunction(gc).UnpairedProbabilities[300]).Within(1e-9));
        Assert.That(one, Is.GreaterThan(0).And.LessThan(1));
        double wide = CalculateRegionOpeningEnergy(gc, 599, 200);
        Assert.That(double.IsFinite(wide), Is.True);
        Assert.That(wide, Is.GreaterThan(CalculateRegionOpeningEnergy(gc, 599, 100)));
    }

    // RNAplfold with W = n is the whole-sequence ensemble; the unpairable tail must not underflow the window partition function.
    [Test]
    public void WindowedAccessibility_WindowOverLongTail_DoesNotUnderflow()
    {
        string s = LongTail;
        var r = CalculateWindowedPartition(s, s.Length, 40, 14);
        Assert.That(r.UnpairedProbabilities[2000][13], Is.EqualTo(1.0).Within(1e-9));
    }

    // T → 0: P is the ground-state indicator, ΔG_open = MFE(region unpaired) − MFE. At 4.15 K the MFE of
    // GGGAAACCC is −25.26 kcal/mol (ViennaRNA, −269 °C) and every structure avoiding positions 0-1 is the open chain or worse.
    [Test]
    public void RegionAccessibility_NearZeroTemperature_GroundState()
    {
        const double t = 4.15;
        Assert.That(CalculateRegionUnpairedProbability("GGGAAACCC", 5, 3, temperature: t), Is.EqualTo(1.0).Within(1e-9));
        double mfe = CalculateMinimumFreeEnergy("GGGAAACCC", temperature: t);
        Assert.That(mfe, Is.EqualTo(-25.26).Within(0.05));
        Assert.That(CalculateRegionOpeningEnergy("GGGAAACCC", 2, 3, temperature: t), Is.EqualTo(-mfe).Within(1e-6));
        Assert.That(CalculateRegionUnpairedProbability("GGGAAACCC", 2, 3, temperature: t), Is.EqualTo(0.0).Within(1e-9));
    }

    [TestCase(int.MaxValue)]
    [TestCase(int.MaxValue - 1)]
    [TestCase(int.MaxValue - 8)]
    public void HugeMinLoopSize_IsTheOpenChain(int minLoop)
    {
        const string s = "GGGAAACCC";
        Assert.That(CalculateMinimumFreeEnergy(s, minLoop), Is.EqualTo(0.0));
        Assert.That(CalculateMfeStructure(s, minLoop).DotBracket, Is.EqualTo("........."));
        Assert.That(PredictStructureMfe(s, minLoop).BasePairs, Is.Empty);
        Assert.That(PredictStructurePseudoknot(s, minLoop).DotBracket, Is.EqualTo("........."));
        Assert.That(PredictStructurePseudoknotRecursive(s, minLoop).BasePairs, Is.Empty);
        Assert.That(CalculatePartitionFunction(s, minLoop).PartitionFunction, Is.EqualTo(1.0));
        Assert.That(CalculateRegionUnpairedProbability(s, 2, 3, minLoop), Is.EqualTo(1.0));
        Assert.That(CalculateWindowedPartition(s, 9, 9, 2, minLoop).BasePairProbabilities, Is.Empty);
        Assert.That(CalculateWindowMfe(s, 5, 9, 1, minLoop).Select(w => w.FreeEnergy), Is.All.EqualTo(0.0));
        Assert.That(FindStemLoops(s, 3, minLoop, int.MaxValue), Is.Empty);
        Assert.That(FindStemLoops(s, 3, minLoop, int.MaxValue, maxInternalLoopSize: 2), Is.Empty);
        Assert.That(PredictStructure(s, 3, minLoop, int.MaxValue).BasePairs, Is.Empty);
    }

    [TestCase(0)]
    [TestCase(-1)]
    [TestCase(int.MinValue)]
    public void NonPositiveMinStemLength_ThrowsAtEntry(int minStem)
    {
        var a = Assert.Throws<ArgumentOutOfRangeException>(() => FindStemLoops("GGGAAACCC", minStem));
        var b = Assert.Throws<ArgumentOutOfRangeException>(() => PredictStructure("GGGAAACCC", minStem));
        var c = Assert.Throws<ArgumentOutOfRangeException>(() => PredictStructure("", minStem));
        Assert.That(new[] { a!.ParamName, b!.ParamName, c!.ParamName }, Is.All.EqualTo("minStemLength"));
    }

    [TestCase(int.MaxValue)]
    [TestCase(int.MaxValue / 2 + 1)]
    public void HugeMinStemLength_FindsNothing(int minStem)
    {
        Assert.That(FindStemLoops("GGGAAACCC", minStem), Is.Empty);
        Assert.That(PredictStructure("GGGAAACCC", minStem).BasePairs, Is.Empty);
    }

    [TestCase(int.MinValue, int.MaxValue)]
    [TestCase(int.MinValue, 1)]
    [TestCase(-1, int.MaxValue)]
    [TestCase(8, int.MaxValue)]
    [TestCase(int.MaxValue, int.MaxValue)]
    public void RegionAccessibility_OutOfRangeWindow_Throws(int end, int length)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateRegionUnpairedProbability("GGGAAACCC", end, length));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateRegionOpeningEnergy("GGGAAACCC", end, length));
    }

    // NNDB logarithmic extrapolation: ΔG(n) = ΔG(6) + lxc·ln(n/6); lxc = 1.08 (interior), 1.75·R·T₃₇ (bulge).
    [TestCase(int.MaxValue, int.MaxValue)]
    [TestCase(int.MaxValue, 1)]
    [TestCase(1, int.MaxValue)]
    [TestCase(int.MaxValue, 0)]
    public void InternalLoop_HugeSizes_DoNotOverflow(int n1, int n2)
    {
        double Loop(int a, int b) => CalculateInternalLoopEnergy(a, b, 'G', 'C', 'G', 'C', 'A', 'A', 'A', 'A');
        double total = (double)n1 + n2;
        double small = Loop(Math.Min(n1, 1000), Math.Min(n2, 1000));
        double smallTotal = (double)Math.Min(n1, 1000) + Math.Min(n2, 1000);
        // Same class of loop, asymmetry saturated (or unchanged), so only the initiation extrapolation differs.
        Assert.That(Loop(n1, n2) - small, Is.EqualTo((n2 == 0 ? 1.75 * Rt37 : 1.08) * Math.Log(total / smallTotal)).Within(0.02));
    }

    [TestCase(0)]
    [TestCase(-1)]
    [TestCase(int.MinValue)]
    public void Bulge_NonPositiveStates_Throws(int states)
    {
        foreach (int size in new[] { 1, 3 })
        {
            var ex = Assert.Throws<ArgumentOutOfRangeException>(
                () => CalculateBulgeLoopEnergy(size, 'A', 'G', 'C', 'G', 'C', states));
            Assert.That(ex!.ParamName, Is.EqualTo("numStates"));
        }
    }

    // efn2: a + b·min(2, mean asymmetry) + c·h = 9.3(9.25) + 0.91·2 − 0.63·3; the int sum of these counts wraps to a value < 2.
    [Test]
    public void Efn2Multibranch_HugeCounts_NoWrappedStrain()
        => Assert.That(CalculateMultibranchLoopEnergy(new[] { int.MaxValue, int.MaxValue, 2 }, 0.0),
            Is.EqualTo(9.25 + 0.91 * 2 - 0.63 * 3).Within(0.006));

    private static BasePair Pair(int i, int j) => new(i, j, 'G', 'C', BasePairType.WatsonCrick);

    [Test]
    public void PseudoknotApis_HugePositions_AreHandled()
    {
        // H-type knot placed at the top of the int range.
        int m = int.MaxValue;
        var pairs = new[] { Pair(m - 9, m - 3), Pair(m - 5, m) };
        Assert.That(AssignPseudoknotOrders(pairs), Is.EqualTo(new[] { 0, 1 }));
        Assert.That(AssignMinimumPseudoknotLayers(pairs).Distinct().Count(), Is.EqualTo(2));
        Assert.That(MinimumPseudoknotLayers(pairs), Is.EqualTo(2));
        Assert.Throws<ArgumentException>(() => AssignPseudoknotOrders(new[] { Pair(0, m), Pair(m, 3) }));
        Assert.Throws<ArgumentException>(() => MinimumPseudoknotLayers(new[] { Pair(m, m) }));
        Assert.Throws<ArgumentException>(() => MinimumPseudoknotLayers(new[] { Pair(int.MinValue, m) }));
        Assert.Throws<ArgumentException>(() => ToDotBracketByPseudoknotOrder(10, pairs));
    }

    // 46341² exceeds the largest .NET array; the n×n engines must say so instead of wrapping.
    private static readonly string TooLong = "G" + new string('A', 46339) + "C";

    [Test]
    public void QuadraticEngines_TooLongSequence_ThrowArgumentException()
    {
        Assert.That(TooLong.Length, Is.EqualTo(46341));
        var calls = new (string Name, TestDelegate Call)[]
        {
            ("mfe", () => CalculateMinimumFreeEnergy(TooLong)),
            ("structure", () => CalculateMfeStructure(TooLong)),
            ("pf", () => CalculatePartitionFunction(TooLong)),
            ("access", () => CalculateRegionUnpairedProbability(TooLong, 20, 14)),
            ("windowed", () => CalculateWindowedPartition(TooLong, TooLong.Length, TooLong.Length, 0)),
            ("window mfe", () => CalculateWindowMfe(TooLong, 10, TooLong.Length).First()),
            ("knot", () => PredictStructurePseudoknot(TooLong)),
            ("knot recursive", () => PredictStructurePseudoknotRecursive(TooLong)),
            ("stems", () => FindStemLoops(TooLong, maxInternalLoopSize: 2)),
            ("orders", () => AssignPseudoknotOrders(Enumerable.Range(0, 23171).Select(k => Pair(2 * k, 2 * k + 1)).ToArray())),
        };
        Assert.Multiple(() =>
        {
            foreach (var (name, call) in calls)
            {
                var ex = Assert.Catch(call, name);
                Assert.That(ex?.GetType(), Is.EqualTo(typeof(ArgumentException)), name);
                Assert.That(ex?.Message, Does.Contain("too long"), name);
            }
        });
    }
}
