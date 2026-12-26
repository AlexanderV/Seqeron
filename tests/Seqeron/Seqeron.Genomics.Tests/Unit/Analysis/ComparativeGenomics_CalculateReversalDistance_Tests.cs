// COMPGEN-REVERSAL-001 — Reversal Distance
// Evidence: docs/Evidence/COMPGEN-REVERSAL-001-Evidence.md
// TestSpec: tests/TestSpecs/COMPGEN-REVERSAL-001.md
// Sources: Hannenhalli & Pevzner (1999), J. ACM 46:1-27 (signed distance); Bergeron, Mixtacki & Stoye,
//          "The inversion distance problem" (Theorems 10.24-10.25 and worked permutations);
//          Hannenhalli & Pevzner (1996), "To cut ... or not to cut" (unsigned); Caprara (1997) (NP-hard).
// Circular genomes: Meidanis, Walter & Dias (2000) (reduction to a linear instance).
// Scenarios: Bergeron (2001) and the chapter's Propositions 10.18-10.19, Theorems 10.21 and 10.25.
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

    #region Circular genomes

    // One circle read from another gene or in the other direction is the same genome.
    [TestCase(new[] { 3, 4, 5, 1, 2 })]
    [TestCase(new[] { 2, 1, 5, 4, 3 })]
    public void CalculateReversalDistance_Circular_RotationsAndReflectionsAreTheSameGenome(int[] p)
        => Assert.That(ComparativeGenomics.CalculateReversalDistance(p, Identity(5), circular: true), Is.EqualTo(0));

    [Test]
    public void CalculateSignedReversalDistance_Circular_RotationsAndReflectionsAreTheSameGenome()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ComparativeGenomics.CalculateSignedReversalDistance([3, 4, 1, 2], Identity(4), true), Is.EqualTo(0));
            Assert.That(ComparativeGenomics.CalculateSignedReversalDistance([-2, -1, -4, -3], Identity(4), true), Is.EqualTo(0));
            // [2, 1] as signed circle is the identity; linearly it takes three reversals.
            Assert.That(ComparativeGenomics.CalculateSignedReversalDistance([2, 1], Identity(2), true), Is.EqualTo(0));
            Assert.That(ComparativeGenomics.CalculateSignedReversalDistance([-1], [1], true), Is.EqualTo(0));
            Assert.That(ComparativeGenomics.CalculateSignedReversalDistance([1, -2], [1, 2], true), Is.EqualTo(1));
            Assert.That(ComparativeGenomics.CalculateReversalDistance([], [], true), Is.EqualTo(0));
        });
    }

    [Test]
    public void CalculateReversalDistanceLowerBound_Circular_CountsTheAdjacenciesOfTheCircle()
    {
        int[] p = [2, 3, 1];

        Assert.Multiple(() =>
        {
            // The same circle as the identity, read from the other side: no breakpoint (BFS distance 0). A count over
            // one linear reading from gene 1 gave 1, above the distance.
            Assert.That(ComparativeGenomics.CalculateReversalDistanceLowerBound([1, 4, 3, 2], Identity(4), true), Is.EqualTo(0));
            Assert.That(ComparativeGenomics.CalculateReversalDistanceLowerBound([3, 2, 1, 5, 4], Identity(5), true), Is.EqualTo(0));
            // Circle 1 3 2 4: the adjacencies 1-3 and 2-4 are breakpoints.
            Assert.That(ComparativeGenomics.CalculateReversalDistanceLowerBound([1, 3, 2, 4], Identity(4), true), Is.EqualTo(1));
            Assert.That(ComparativeGenomics.CalculateReversalDistanceLowerBound(p, Identity(3)), Is.EqualTo(2));
            Assert.That(ComparativeGenomics.CalculateReversalDistanceLowerBound(p, Identity(3), true), Is.EqualTo(0));
        });
    }

    // Ground truth: breadth-first search over circles modulo rotation and reflection.
    [Test]
    public void CalculateReversalDistance_AllCircularOrdersUpToSeven_EqualBreadthFirstSearch()
    {
        for (int n = 1; n <= 7; n++)
            AssertEqualsBreadthFirstSearch(n, signed: false, circular: true);
    }

    [Test]
    public void CalculateSignedReversalDistance_AllCircularOrdersUpToSix_EqualBreadthFirstSearch()
    {
        for (int n = 1; n <= 6; n++)
            AssertEqualsBreadthFirstSearch(n, signed: true, circular: true);
    }

    #endregion

    #region Sorting scenarios

    // Every signed order is also sorted: AssertEqualsBreadthFirstSearch checks each scenario of the signed
    // searches (linear n <= 5 above, circular n <= 6).

    [TestCase(new[] { -2, -3, 1, 6, -5, -4 }, 4)]
    [TestCase(new[] { -2, -1, 4, 3, 5, -8, 6, 7 }, 5)]
    [TestCase(new[] { -3, 1, 2, 4, 6, 5, 7, -15, -13, -14, -12, -10, -11, -9, 8 }, 13)]
    [TestCase(new[] { 2, 1 }, 3)]
    [TestCase(new[] { 17, 19, 18, 20, 21, 1, 3, 5, 4, 6, 2, 7, 8, 9, 11, 13, 12, 14, 10, 15, 16 }, 16)] // fortress
    public void SortBySignedReversals_ReturnsAScenarioOfOptimalLength(int[] p, int distance)
    {
        var steps = ComparativeGenomics.SortBySignedReversals(p, Identity(p.Length)).ToList();

        Assert.That(steps, Has.Count.EqualTo(distance));
        Assert.That(ScenarioError(p, Identity(p.Length), circular: false, distance), Is.Null);
    }

    // Unoriented components only (all genes forward): every cover case of Theorem 10.25 (cut, merge, fortress).
    [Test]
    public void SortBySignedReversals_AllForwardOrdersUpToEight_AreOptimal()
    {
        var errors = new List<string>();
        for (int n = 2; n <= 8; n++)
        {
            foreach (var p in Permutations(Identity(n)))
            {
                foreach (bool circular in new[] { false, true })
                {
                    int d = ComparativeGenomics.CalculateSignedReversalDistance(p, Identity(n), circular);
                    if (ScenarioError(p, Identity(n), circular, d) is { } error)
                        errors.Add(error);
                }
            }
        }

        Assert.That(errors, Is.Empty);
    }

    [Test]
    public void SortBySignedReversals_SortsToTheGenesAndStrandsOfTheSecondGenome()
    {
        var rng = new Random(7);
        var errors = new List<string>();
        for (int round = 0; round < 200; round++)
        {
            int n = rng.Next(1, 60);
            var ids = Identity(n).Select(i => (10 * i + 3) * (rng.Next(2) == 0 ? 1 : -1)).ToArray();
            var p = ids.OrderBy(_ => rng.Next()).Select(g => rng.Next(2) == 0 ? g : -g).ToArray();
            foreach (bool circular in new[] { false, true })
            {
                int d = ComparativeGenomics.CalculateSignedReversalDistance(p, ids, circular);
                if (ScenarioError(p, ids, circular, d) is { } error)
                    errors.Add(error);
            }
        }

        Assert.That(errors, Is.Empty);
    }

    // On a circle a reversal may run over the last position: 1 2 3 4 5 with genes 5, 1 inverted.
    [Test]
    public void SortBySignedReversals_Circular_SegmentMayWrapAround()
    {
        int[] p = [-5, 2, 3, 4, -1];

        var steps = ComparativeGenomics.SortBySignedReversals(p, Identity(5), circular: true).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(steps, Has.Count.EqualTo(1));
            Assert.That(ScenarioError(p, Identity(5), circular: true, 1), Is.Null);
        });
    }

    [Test]
    public void SortBySignedReversals_IdenticalGenomes_NoStep()
        => Assert.That(ComparativeGenomics.SortBySignedReversals([1, -2], [1, -2]), Is.Empty);

    [Test]
    public void SortBySignedReversals_InvalidInput_ThrowsBeforeEnumeration()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.SortBySignedReversals(null!, [1]));
            Assert.Throws<ArgumentException>(() => ComparativeGenomics.SortBySignedReversals([1], [1, 2]));
            Assert.Throws<ArgumentException>(() => ComparativeGenomics.SortBySignedReversals([0], [0]));
        });
    }

    // Unsigned scenarios of every order are replayed by AssertEqualsBreadthFirstSearch (linear and circular n <= 7).
    [TestCase(new[] { 2, 3, 1, 6, 5, 4 }, 3)]
    [TestCase(new[] { 3, 1, 5, 2, 7, 4, 9, 6, 11, 8, 12, 10 }, 11)] // Gollan
    [TestCase(new[] { 18, 15, 12, 9, 6, 3, 1, 2, 4, 5, 7, 8, 10, 11, 13, 14, 16, 17 }, 12)]
    public void SortByReversals_ReturnsAScenarioOfExactLength(int[] p, int distance)
    {
        var steps = ComparativeGenomics.SortByReversals(p, Identity(p.Length));

        Assert.Multiple(() =>
        {
            Assert.That(steps, Has.Count.EqualTo(distance));
            Assert.That(Unsigned(p), Is.EqualTo(distance));
            Assert.That(UnsignedScenarioError(p, Identity(p.Length), circular: false, distance), Is.Null);
        });
    }

    [Test]
    public void SortByReversals_ArbitraryIdsAndCircles_EndAtTheSecondGenome()
    {
        var rng = new Random(11);
        var errors = new List<string>();
        for (int round = 0; round < 100; round++)
        {
            int n = rng.Next(1, 30);
            var ids = Identity(n).Select(i => 7 * i - 40).ToArray(); // includes 0 and negative ids
            var p = ids.OrderBy(_ => rng.Next()).ToArray();
            foreach (bool circular in new[] { false, true })
            {
                int d = ComparativeGenomics.CalculateReversalDistance(p, ids, circular);
                if (UnsignedScenarioError(p, ids, circular, d) is { } error)
                    errors.Add(error);
            }
        }

        Assert.That(errors, Is.Empty);
    }

    [Test]
    public void SortByReversals_IdenticalAndEmptyGenomes_NoStep()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ComparativeGenomics.SortByReversals([1, 2, 3], [1, 2, 3]), Is.Empty);
            Assert.That(ComparativeGenomics.SortByReversals([], [], circular: true), Is.Empty);
        });
    }

    [Test]
    public void SortByReversals_InvalidInputOrUnprovenDistance_Throws()
    {
        // Gene order whose root bounds are [10, 12]: not proven without a search.
        int[] p = [18, 15, 12, 9, 6, 3, 1, 2, 4, 5, 7, 8, 10, 11, 13, 14, 16, 17];

        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidOperationException>(
                () => ComparativeGenomics.SortByReversals(p, Identity(18), maxSearchNodes: 0));
            Assert.Throws<ArgumentNullException>(() => ComparativeGenomics.SortByReversals(null!, [1]));
            Assert.Throws<ArgumentException>(() => ComparativeGenomics.SortByReversals([1, 1], [1, 2]));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => ComparativeGenomics.SortByReversals([1], [1], maxSearchNodes: -1));
        });
    }

    #endregion

    #region Caprara's cycle bound

    // Caprara, Lancia & Ng 2001, proof of Theorem 7: for π = (3m, 3m−3, …, 3, 1, 2, 4, 5, …, 3m−2, 3m−1) there are
    // b = 2m+1 breakpoints and the surrogate-cycle program has value m/2, so its bound is 2m+1 − ⌊m/2⌋ (the
    // breakpoint bound is only ⌈b/2⌉ = m+1). With no search budget the lower bound is the root program's.
    [TestCase(2, 4)]
    [TestCase(3, 6)]
    [TestCase(4, 7)]
    [TestCase(5, 9)]
    [TestCase(6, 10)]
    public void CalculateReversalDistanceBounds_CapraraFamily_RootBoundIsTheCycleProgram(int m, int bound)
    {
        var p = Enumerable.Range(1, m).Reverse().Select(i => 3 * i)
            .Concat(Enumerable.Range(1, m).SelectMany(i => new[] { 3 * i - 2, 3 * i - 1 }))
            .ToArray();

        var bounds = ComparativeGenomics.CalculateReversalDistanceBounds(p, Identity(3 * m), maxSearchNodes: 0);

        Assert.That(bounds.LowerBound, Is.EqualTo(bound));
    }

    // Random orders of 60 genes are beyond the breakpoint bound (about 15 reversals short) but close with the
    // cycle program; the scenario certifies the upper bound and the program the lower one.
    [Test]
    public void CalculateReversalDistanceBounds_RandomSixtyGenes_IsExact()
    {
        var rng = new Random(60);
        var p = Identity(60).OrderBy(_ => rng.Next()).ToArray();

        var bounds = ComparativeGenomics.CalculateReversalDistanceBounds(p, Identity(60));

        Assert.Multiple(() =>
        {
            Assert.That(bounds.IsExact, Is.True);
            Assert.That(bounds.LowerBound,
                Is.GreaterThan(ComparativeGenomics.CalculateReversalDistanceLowerBound(p, Identity(60)) + 8));
            Assert.That(UnsignedScenarioError(p, Identity(60), circular: false, bounds.UpperBound), Is.Null);
        });
    }

    // Gollan γ12: b = 13 and the surrogate-cycle program has value 2 (scipy linprog over all surrogate cycles),
    // so the root bound 11 already equals the distance.
    [Test]
    public void CalculateReversalDistanceBounds_Gollan12_IsProvenByTheRootBound()
    {
        int[] gollan = [3, 1, 5, 2, 7, 4, 9, 6, 11, 8, 12, 10];

        var bounds = ComparativeGenomics.CalculateReversalDistanceBounds(gollan, Identity(12), maxSearchNodes: 0);

        Assert.That(bounds, Is.EqualTo(new ComparativeGenomics.ReversalDistanceBounds(11, 11)));
    }

    #endregion

    #region Bounds and argument checks

    // Caprara family with m = 6 (d = 12, see below): without a search the program's bound 10 is below d.
    [Test]
    public void CalculateReversalDistanceBounds_NoSearchBudget_ReturnsBracketingBounds()
    {
        int[] p = [18, 15, 12, 9, 6, 3, 1, 2, 4, 5, 7, 8, 10, 11, 13, 14, 16, 17];

        var bounds = ComparativeGenomics.CalculateReversalDistanceBounds(p, Identity(18), maxSearchNodes: 0);

        Assert.Multiple(() =>
        {
            Assert.That(bounds.IsExact, Is.False);
            Assert.That(bounds.LowerBound, Is.EqualTo(10));
            Assert.That(bounds.UpperBound, Is.GreaterThanOrEqualTo(12));
        });
    }

    // Sorting unsigned orders is NP-hard: a large random order exceeds the budget and is reported,
    // never answered with a bound presented as the distance.
    [Test]
    public void CalculateReversalDistance_LargeRandomOrder_ThrowsInsteadOfGuessing()
    {
        var rng = new Random(1);
        var p = Identity(300).OrderBy(_ => rng.Next()).ToArray();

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

    /// <summary>
    /// Replays a scenario: each step must invert the stated segment, lower the distance by exactly one, and the
    /// last genome must be the second one (the same circle when circular). Null when all holds.
    /// </summary>
    private static string? ScenarioError(int[] p, int[] target, bool circular, int distance)
    {
        int n = p.Length, steps = 0;
        var genome = (int[])p.Clone();
        string Fail(string what) => $"[{string.Join(',', p)}] circular={circular}: {what}";

        foreach (var reversal in ComparativeGenomics.SortBySignedReversals(p, target, circular))
        {
            steps++;
            if (reversal.Start < 0 || reversal.Start >= n || reversal.End < 0 || reversal.End >= n
                || (!circular && reversal.End < reversal.Start))
                return Fail($"segment {reversal.Start}..{reversal.End}");

            int length = (reversal.End - reversal.Start + n) % n + 1;
            var segment = Enumerable.Range(0, length).Select(i => genome[(reversal.Start + i) % n]).ToArray();
            for (int i = 0; i < length; i++)
                genome[(reversal.Start + i) % n] = -segment[length - 1 - i];

            if (!genome.SequenceEqual(reversal.Genome))
                return Fail($"step {steps} genome");
            if (ComparativeGenomics.CalculateSignedReversalDistance(genome, target, circular) != distance - steps)
                return Fail($"step {steps} does not approach the target");
        }

        if (steps != distance)
            return Fail($"{steps} steps, distance {distance}");
        return Key(genome, circular, signed: true) == Key(target, circular, signed: true) ? null : Fail("end");
    }

    /// <summary>
    /// Replays an unsigned scenario: each step must invert the stated segment, and after exactly
    /// <paramref name="distance"/> steps the genome is the second one (the same circle when circular).
    /// </summary>
    private static string? UnsignedScenarioError(int[] p, int[] target, bool circular, int distance)
    {
        int n = p.Length, steps = 0;
        var genome = (int[])p.Clone();
        string Fail(string what) => $"[{string.Join(',', p)}] circular={circular}: {what}";

        foreach (var reversal in ComparativeGenomics.SortByReversals(p, target, circular))
        {
            steps++;
            if (reversal.Start < 0 || reversal.Start >= n || reversal.End < 0 || reversal.End >= n
                || (!circular && reversal.End < reversal.Start))
                return Fail($"segment {reversal.Start}..{reversal.End}");

            int length = (reversal.End - reversal.Start + n) % n + 1;
            var segment = Enumerable.Range(0, length).Select(i => genome[(reversal.Start + i) % n]).ToArray();
            for (int i = 0; i < length; i++)
                genome[(reversal.Start + i) % n] = segment[length - 1 - i];

            if (!genome.SequenceEqual(reversal.Genome))
                return Fail($"step {steps} genome");
        }

        if (steps != distance)
            return Fail($"{steps} steps, distance {distance}");
        return Key(genome, circular, signed: false) == Key(target, circular, signed: false) ? null : Fail("end");
    }

    /// <summary>Canonical text of a genome: for a circle the least over all starting genes and both directions.</summary>
    private static string Key(int[] order, bool circular, bool signed)
    {
        if (!circular)
            return string.Join(',', order);

        int n = order.Length;
        return Enumerable.Range(0, n)
            .SelectMany(start => new[] { 1, -1 }.Select(step => string.Join(',', Enumerable.Range(0, n)
                .Select(i => (signed ? step : 1) * order[((start + step * i) % n + n) % n]))))
            .Min(StringComparer.Ordinal)!;
    }

    private static IEnumerable<int[]> Permutations(int[] items)
    {
        if (items.Length <= 1)
        {
            yield return items;
            yield break;
        }

        foreach (int first in items)
        {
            foreach (var rest in Permutations(items.Where(i => i != first).ToArray()))
                yield return [first, .. rest];
        }
    }

    private static void AssertEqualsBreadthFirstSearch(int n, bool signed, bool circular = false)
    {
        var identity = Identity(n);
        var distance = new Dictionary<string, int> { [Key(identity, circular, signed)] = 0 };
        var queue = new Queue<int[]>();
        queue.Enqueue(identity);
        var mismatches = new List<string>();

        while (queue.Count > 0)
        {
            var order = queue.Dequeue();
            int d = distance[Key(order, circular, signed)];
            int actual = signed
                ? ComparativeGenomics.CalculateSignedReversalDistance(order, identity, circular)
                : ComparativeGenomics.CalculateReversalDistance(order, identity, circular);
            if (actual != d)
                mismatches.Add($"[{string.Join(',', order)}] expected {d}, got {actual}");
            string? error = signed
                ? ScenarioError(order, identity, circular, d)
                : UnsignedScenarioError(order, identity, circular, d);
            if (error is not null)
                mismatches.Add(error);

            for (int i = 0; i < n; i++)
            {
                for (int j = signed ? i : i + 1; j < n; j++)
                {
                    var next = (int[])order.Clone();
                    Array.Reverse(next, i, j - i + 1);
                    for (int k = i; signed && k <= j; k++)
                        next[k] = -next[k];
                    if (distance.TryAdd(Key(next, circular, signed), d + 1))
                        queue.Enqueue(next);
                }
            }
        }

        Assert.That(mismatches, Is.Empty, $"n = {n}");
    }
}
