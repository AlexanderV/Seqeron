// COMPGEN-REVERSAL-001 — Reversal Distance
// Evidence: docs/Evidence/COMPGEN-REVERSAL-001-Evidence.md
// TestSpec: tests/TestSpecs/COMPGEN-REVERSAL-001.md
// Sources: Hannenhalli & Pevzner (1999), J. ACM 46:1-27 (signed distance); Bergeron, Mixtacki & Stoye,
//          "The inversion distance problem" (Theorems 10.24-10.25 and worked permutations);
//          Hannenhalli & Pevzner (1996), "To cut ... or not to cut" (unsigned); Caprara (1997) (NP-hard).
// Reference values: GRIMM 2.01 (Tesler) and exhaustive breadth-first search over all reversals.

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class ComparativeGenomics_CalculateReversalDistance_Tests
{
    private static int[] Identity(int n) => Enumerable.Range(1, n).ToArray();

    private static int Unsigned(int[] p) => ComparativeGenomics.CalculateReversalDistance(p, Identity(p.Length));

    private static int Signed(int[] p) => ComparativeGenomics.CalculateSignedReversalDistance(p, Identity(p.Length));

    #region Unsigned distance

    [Test]
    public void CalculateReversalDistance_IdenticalOrders_ReturnsZero()
        => Assert.That(Unsigned([1, 2, 3, 4, 5]), Is.EqualTo(0));

    // The breakpoint bound ⌈b/2⌉ is 2 here (b = 4) but no two reversals sort the order: d = 3.
    [Test]
    public void CalculateReversalDistance_HunterPermutationUnsigned_IsThreeAboveTheBreakpointBound()
    {
        int[] p = [2, 3, 1, 6, 5, 4];

        Assert.Multiple(() =>
        {
            Assert.That(Unsigned(p), Is.EqualTo(3));
            Assert.That(ComparativeGenomics.CalculateReversalDistanceLowerBound(p, Identity(6)), Is.EqualTo(2));
        });
    }

    [TestCase(new[] { 4, 3, 2, 1 }, 1)]
    [TestCase(new[] { 1, 2, 4, 3 }, 1)]
    [TestCase(new[] { 1, 3, 2 }, 1)]
    [TestCase(new[] { 3, 1, 2 }, 2)]
    public void CalculateReversalDistance_SmallOrders(int[] p, int expected)
        => Assert.That(Unsigned(p), Is.EqualTo(expected));

    // Gollan's permutation attains the unsigned reversal diameter n − 1 (Bafna & Pevzner 1996);
    // GRIMM data/gollan12.txt (-L -u): 11.
    [Test]
    public void CalculateReversalDistance_Gollan12_IsElevenReversals()
        => Assert.That(Unsigned([3, 1, 5, 2, 7, 4, 9, 6, 11, 8, 12, 10]), Is.EqualTo(11));

    [Test]
    public void CalculateReversalDistance_ArbitraryLabels_UsesRelativeOrder()
        => Assert.That(ComparativeGenomics.CalculateReversalDistance([30, -10, 20], [-10, 20, 30]), Is.EqualTo(2));

    [Test]
    public void CalculateReversalDistance_EmptyAndSingle_ReturnZero()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ComparativeGenomics.CalculateReversalDistance([], []), Is.EqualTo(0));
            Assert.That(ComparativeGenomics.CalculateReversalDistance([7], [7]), Is.EqualTo(0));
        });
    }

    // Ground truth: breadth-first search over every reversal from the identity (all n! orders, n ≤ 7).
    [Test]
    public void CalculateReversalDistance_AllOrdersUpToSeven_EqualBreadthFirstSearch()
    {
        for (int n = 1; n <= 7; n++)
            AssertEqualsBreadthFirstSearch(n, signed: false);
    }

    #endregion

    #region Signed distance

    // Hunter College Lecture 16 permutation; GRIMM: 4.
    [Test]
    public void CalculateSignedReversalDistance_HunterPermutation_IsFour()
        => Assert.That(Signed([-2, -3, 1, 6, -5, -4]), Is.EqualTo(4));

    // Bergeron et al.: d(P1) = 5 (§10.2, four cycles, no unoriented component).
    [Test]
    public void CalculateSignedReversalDistance_ChapterP1_IsFive()
        => Assert.That(Signed([-2, -1, 4, 3, 5, -8, 6, 7]), Is.EqualTo(5));

    // Bergeron et al.: d(P2) = n − c + t = 16 − 6 + 3 = 13 (three unoriented components).
    [Test]
    public void CalculateSignedReversalDistance_ChapterP2WithUnorientedComponents_IsThirteen()
        => Assert.That(Signed([-3, 1, 2, 4, 6, 5, 7, -15, -13, -14, -12, -10, -11, -9, 8]), Is.EqualTo(13));

    // Two reversed-order genes: one component, one hurdle (GRIMM: 3).
    [Test]
    public void CalculateSignedReversalDistance_UnorientedSwap_CostsOneExtraReversal()
        => Assert.That(Signed([2, 1]), Is.EqualTo(3));

    // A fortress: n + 1 = 22 points, c = 10 cycles, three hurdles that are all super-hurdles, hence
    // d = 22 − 10 + 3 + 1 = 16 (Hannenhalli & Pevzner). GRIMM 2.01 reports 15 here (it does not flag the
    // fortress) and then fails to produce a 15-reversal scenario.
    [Test]
    public void CalculateSignedReversalDistance_Fortress_CountsTheExtraReversal()
        => Assert.That(
            Signed([17, 19, 18, 20, 21, 1, 3, 5, 4, 6, 2, 7, 8, 9, 11, 13, 12, 14, 10, 15, 16]),
            Is.EqualTo(16));

    [Test]
    public void CalculateSignedReversalDistance_UsesTheStrandsOfBothGenomes()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ComparativeGenomics.CalculateSignedReversalDistance([5, -6, 7], [5, -6, 7]), Is.EqualTo(0));
            Assert.That(ComparativeGenomics.CalculateSignedReversalDistance([-7, 6, -5], [5, -6, 7]), Is.EqualTo(1));
            Assert.That(ComparativeGenomics.CalculateSignedReversalDistance([5, 6, 7], [5, -6, 7]), Is.EqualTo(1));
        });
    }

    [Test]
    public void CalculateSignedReversalDistance_AllSignedOrdersUpToFive_EqualBreadthFirstSearch()
    {
        for (int n = 1; n <= 5; n++)
            AssertEqualsBreadthFirstSearch(n, signed: true);
    }

    #endregion

    #region Bounds and argument checks

    [Test]
    public void CalculateReversalDistanceBounds_NoSearchBudget_ReturnsBracketingBounds()
    {
        int[] gollan = [3, 1, 5, 2, 7, 4, 9, 6, 11, 8, 12, 10];

        var bounds = ComparativeGenomics.CalculateReversalDistanceBounds(gollan, Identity(12), maxSearchNodes: 0);

        Assert.Multiple(() =>
        {
            Assert.That(bounds.IsExact, Is.False);
            Assert.That(bounds.LowerBound, Is.LessThan(11));
            Assert.That(bounds.UpperBound, Is.GreaterThanOrEqualTo(11));
        });
    }

    // Sorting unsigned orders is NP-hard: a large random order exceeds the budget and is reported,
    // never answered with a bound presented as the distance.
    [Test]
    public void CalculateReversalDistance_LargeRandomOrder_ThrowsInsteadOfGuessing()
    {
        var rng = new Random(1);
        var p = Identity(100).OrderBy(_ => rng.Next()).ToArray();

        Assert.Throws<InvalidOperationException>(() => Unsigned(p));
    }

    [Test]
    public void CalculateReversalDistance_UnequalLengths_Throws()
        => Assert.Throws<ArgumentException>(() => ComparativeGenomics.CalculateReversalDistance([1, 2], [1]));

    [Test]
    public void CalculateReversalDistance_RepeatedOrForeignMarker_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => ComparativeGenomics.CalculateReversalDistance([1, 1], [1, 2]));
            Assert.Throws<ArgumentException>(() => ComparativeGenomics.CalculateReversalDistance([1, 2], [1, 1]));
            Assert.Throws<ArgumentException>(() => ComparativeGenomics.CalculateReversalDistance([1, 3], [1, 2]));
            Assert.Throws<ArgumentException>(() => ComparativeGenomics.CalculateSignedReversalDistance([1, -1], [1, 2]));
            Assert.Throws<ArgumentException>(() => ComparativeGenomics.CalculateSignedReversalDistance([0, 1], [0, 1]));
            Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.CalculateReversalDistance(null!, [1]));
        });
    }

    #endregion

    private static void AssertEqualsBreadthFirstSearch(int n, bool signed)
    {
        var identity = Identity(n);
        var distance = new Dictionary<string, int> { [string.Join(',', identity)] = 0 };
        var queue = new Queue<int[]>();
        queue.Enqueue(identity);
        var mismatches = new List<string>();

        while (queue.Count > 0)
        {
            var order = queue.Dequeue();
            int d = distance[string.Join(',', order)];
            int actual = signed ? Signed(order) : Unsigned(order);
            if (actual != d)
                mismatches.Add($"[{string.Join(',', order)}] expected {d}, got {actual}");

            for (int i = 0; i < n; i++)
            {
                for (int j = signed ? i : i + 1; j < n; j++)
                {
                    var next = (int[])order.Clone();
                    Array.Reverse(next, i, j - i + 1);
                    for (int k = i; signed && k <= j; k++)
                        next[k] = -next[k];
                    if (distance.TryAdd(string.Join(',', next), d + 1))
                        queue.Enqueue(next);
                }
            }
        }

        Assert.That(mismatches, Is.Empty, $"n = {n}");
    }
}
