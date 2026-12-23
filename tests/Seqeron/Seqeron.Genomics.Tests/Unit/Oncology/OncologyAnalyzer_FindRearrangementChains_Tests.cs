// ONCO-SV-001 — rearrangement chains (ChainFinder).
// Evidence: docs/Evidence/ONCO-SV-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-SV-001.md
// Source: Baca et al. (2013) Cell 153:666-677, Extended Experimental Procedures, "Detection of Chained Rearrangements and Deletions".
// Numbers: P = 1 - (1 - 2μ)^L evaluated with mpmath (40 digits); graph results checked with
// tools/review/oracles/B25/sv_chainfinder_oracle.py (independent transcription, exhaustive enumeration).

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_FindRearrangementChains_Tests
{
    private static readonly Dictionary<string, long> SmallGenome = new() { ["1"] = 10_000_000, ["2"] = 10_000_000, ["3"] = 10_000_000 };

    private static ChainFinderOptions Options(int minRearrangements = 3) => new()
    {
        ChromosomeLengths = SmallGenome, BoundaryToleranceBp = 5_000, MinRearrangements = minRearrangements
    };

    private static SomaticRearrangement Sv(string c1, long p1, char s1, string c2, long p2, char s2) => new(c1, p1, s1, c2, p2, s2);

    /// <summary>The cycle of Baca et al. Figure S2E: fusions a-d, b-e, c-f; neighbours a|b, c|d, e|f at the given distance.</summary>
    private static List<SomaticRearrangement> FigureS2ECycle(long distance) => new()
    {
        Sv("1", 5_200_000, '+', "2", 5_200_000 + distance, '-'),
        Sv("1", 5_200_000 + distance, '-', "3", 5_200_000, '+'),
        Sv("2", 5_200_000, '+', "3", 5_200_000 + distance, '-')
    };

    private static CopyNumberLevelSegment[] Profile(string chromosome, long[] boundaries, double[] levels)
        => levels.Select((level, i) => new CopyNumberLevelSegment(
            chromosome, i == 0 ? 1 : boundaries[i - 1] + 1, i == boundaries.Length ? SmallGenome[chromosome] : boundaries[i], level)).ToArray();

    #region Neighbour pairs

    [TestCase(1, 4.0e-7)]
    [TestCase(1_000, 0.00039992009063362781)]
    [TestCase(100_000, 0.039210568533994323)]
    [TestCase(200_000, 0.07688366838322958)]
    public void FindRearrangementChains_AdjacencyPValue_MatchesFormula(long distance, double expected)
    {
        // μ = 6 breakpoints / 3·10^7 bp = 2·10^-7.
        var pairs = FindRearrangementChains(FigureS2ECycle(distance), options: Options()).NeighborPairs;
        Assert.Multiple(() =>
        {
            Assert.That(pairs, Has.Count.EqualTo(3));
            Assert.That(pairs.Select(p => p.PValue), Is.All.EqualTo(expected).Within(1e-13 * expected));
            Assert.That(pairs.Select(p => p.DistanceBp), Is.All.EqualTo(distance));
        });
    }

    [Test]
    public void FindRearrangementChains_CohortDensity_ScalesTheLocalRate()
    {
        // Windows (1, 6th Mb): 2 tumours; (1, 10th Mb), (2, 6th), (3, 6th): 1. Mean density 5·10^6 / 3·10^7 = 1/6, so μ_local = 12·μ or 6·μ.
        IReadOnlyList<SomaticRearrangement>[] others = { new[] { Sv("1", 5_500_000, '+', "1", 9_500_000, '-') } };
        var pairs = FindRearrangementChains(FigureS2ECycle(1_000), otherTumors: others, options: Options()).NeighborPairs;
        Assert.Multiple(() =>
        {
            Assert.That(pairs[0].PValue, Is.EqualTo(0.0047885098747759366).Within(1e-15), "12·μ");
            Assert.That(pairs[1].PValue, Is.EqualTo(0.0023971251757191439).Within(1e-15), "6·μ");
            Assert.That(pairs[2].PValue, Is.EqualTo(0.0023971251757191439).Within(1e-15), "6·μ");
        });
    }

    [Test]
    public void FindRearrangementChains_RejectedNeighbours_LinkWithoutACycle()
    {
        // 0|1 on chromosome 1 and 1|2 on chromosome 2 at 1 kb (P = 0.0004); no closed path.
        var svs = new[]
        {
            Sv("1", 2_000_000, '+', "3", 1_000_000, '+'), Sv("1", 2_001_000, '-', "2", 7_000_000, '+'), Sv("2", 7_001_000, '-', "3", 9_000_000, '-')
        };
        var result = FindRearrangementChains(svs, options: Options());
        Assert.Multiple(() =>
        {
            Assert.That(result.NeighborPairs.Select(p => p.IsLinked), Is.EqualTo(new[] { true, true }));
            Assert.That(result.Chains.Single().Rearrangements, Is.EqualTo(new[] { 0, 1, 2 }));
            Assert.That(result.Chains.Single().ChromosomeCount, Is.EqualTo(3));
            Assert.That(result.Chains.Single().IsChromoplectic, Is.False, "fewer than five rearrangements");
        });
    }

    [Test]
    public void FindRearrangementChains_NeighborsOfOneFusionOrFartherThanOneMegabase_AreNotTested()
    {
        var svs = new[] { Sv("1", 1_000_000, '+', "1", 1_000_500, '-'), Sv("1", 2_000_500, '+', "2", 500, '-'), Sv("1", 3_000_501, '-', "2", 9_000_000, '-') };
        var pair = FindRearrangementChains(svs, options: Options()).NeighborPairs.Single();
        Assert.That((pair.First, pair.Second, pair.DistanceBp),
            Is.EqualTo((new BreakpointReference(0, 2), new BreakpointReference(1, 1), 1_000_000L)), "the limit of 1 Mb is included, 1,000,001 is not");
    }

    #endregion

    #region Cycles

    // 100 kb: P = 0.0392, not rejected at FDR 1 %; the three products are 0.00154 < 0.01/3, so Holm rejects all scenarios.
    // 200 kb: products 0.00591 are below 0.01 but above 0.01/3: the family-wise correction keeps the independent model.
    [TestCase(100_000, true)]
    [TestCase(200_000, false)]
    public void FindRearrangementChains_CycleOfThree_UsesFamilyWiseErrorRate(long distance, bool chained)
    {
        var result = FindRearrangementChains(FigureS2ECycle(distance), options: Options());
        Assert.Multiple(() =>
        {
            Assert.That(result.NeighborPairs.Select(p => p.QValue), Is.All.GreaterThan(0.01));
            Assert.That(result.NeighborPairs.Select(p => p.IsLinked), Is.All.EqualTo(chained));
            Assert.That(result.Chains, Has.Count.EqualTo(chained ? 1 : 0));
            Assert.That(result.IsSearchComplete, Is.True);
        });
    }

    [Test]
    public void FindRearrangementChains_OpenPathWithModerateDistances_IsNotAChain()
    {
        var svs = FigureS2ECycle(100_000);
        svs[2] = Sv("2", 5_200_000, '+', "3", 9_000_000, '-'); // f moved away: no closed path
        Assert.That(FindRearrangementChains(svs, options: Options()).Chains, Is.Empty);
    }

    [Test]
    public void FindRearrangementChains_StepLimit_IsReported()
    {
        // The path through the smallest P values fails; the exact search would need more than one step.
        var result = FindRearrangementChains(FigureS2ECycle(200_000), options: Options() with { MaxSearchSteps = 1 });
        Assert.That((result.IsSearchComplete, result.Chains.Count), Is.EqualTo((false, 0)));
    }

    [Test]
    public void FindRearrangementChains_RandomInput_DoesNotDependOnOrder()
    {
        var random = new Random(20261223);
        for (int round = 0; round < 40; round++)
        {
            var svs = Enumerable.Range(0, 12).Select(_ => Sv(
                random.Next(1, 4).ToString(), random.Next(4_000_000, 7_000_000), random.Next(2) == 0 ? '+' : '-',
                "chr" + random.Next(1, 4), random.Next(4_000_000, 7_000_000), random.Next(2) == 0 ? '+' : '-')).ToArray();
            int[] order = Enumerable.Range(0, svs.Length).OrderBy(_ => random.Next()).ToArray();
            string[] Chains(ChainFinderResult r, Func<int, int> id)
                => r.Chains.Select(c => string.Join(",", c.Rearrangements.Select(id).Order())).Order().ToArray();

            var shuffled = order.Select(i => Sv(svs[i].Chromosome2, svs[i].Position2, svs[i].Strand2, svs[i].Chromosome1, svs[i].Position1, svs[i].Strand1));
            Assert.That(Chains(FindRearrangementChains(shuffled.ToArray(), options: Options()), i => order[i]),
                Is.EqualTo(Chains(FindRearrangementChains(svs, options: Options()), i => i)));
        }
    }

    #endregion

    #region Deletion bridges

    // Fusions 0 and 1 leave chromosome 1 at the two ends of a deletion (2-4 Mb) and meet 300 kb apart on chromosome 2 (P = 0.077).
    private static List<SomaticRearrangement> BridgedPair() => new()
    {
        Sv("1", 2_000_000, '+', "2", 5_200_000, '+'), Sv("1", 4_000_000, '-', "2", 5_500_000, '-')
    };

    private static CopyNumberLevelSegment[] SingleDeletion() => Profile("1", new long[] { 2_001_000, 3_999_000 }, new[] { 0.0, -1.0, 0.0 });

    [Test]
    public void FindRearrangementChains_DeletionBridge_ClosesACycle()
    {
        var result = FindRearrangementChains(BridgedPair(), SingleDeletion(), options: Options(minRearrangements: 2));
        var bridge = result.DeletionBridges.Single();
        Assert.Multiple(() =>
        {
            Assert.That((bridge.Left, bridge.Right, bridge.Chromosome, bridge.Start, bridge.End),
                Is.EqualTo((new BreakpointReference(0, 1), new BreakpointReference(1, 1), "1", 2_000_000L, 4_000_000L)));
            Assert.That((bridge.IsUnique, bridge.IsSelected, bridge.IsRetained), Is.EqualTo((true, true, true)));
            Assert.That(result.NeighborPairs.Single().QValue, Is.GreaterThan(0.01));
            Assert.That(result.Chains.Single().DeletionBridges, Is.EqualTo(new[] { bridge }));
            Assert.That(FindRearrangementChains(BridgedPair(), options: Options(minRearrangements: 2)).Chains, Is.Empty, "without the copy-number evidence");
        });
    }

    [Test]
    public void FindRearrangementChains_BridgeCandidates_NeedOrientationDistanceAndTwoFusions()
    {
        int Candidates(IReadOnlyList<SomaticRearrangement> svs, ChainFinderOptions? options = null)
            => FindRearrangementChains(svs, SingleDeletion(), options: options ?? Options()).DeletionBridges.Count;

        var wrongStrand = BridgedPair();
        wrongStrand[0] = wrongStrand[0] with { Strand1 = '-' };
        var tooFar = BridgedPair();
        tooFar[1] = tooFar[1] with { Position1 = 4_004_002 };
        var atLimit = BridgedPair();
        atLimit[1] = atLimit[1] with { Position1 = 4_004_001 };
        Assert.Multiple(() =>
        {
            Assert.That(Candidates(wrongStrand), Is.Zero, "the reads must point towards the deletion");
            Assert.That(Candidates(atLimit), Is.EqualTo(1), "5,000 bp from the first base of the next segment");
            Assert.That(Candidates(tooFar), Is.Zero);
            Assert.That(Candidates(new[] { Sv("1", 2_000_000, '+', "1", 4_000_000, '-') }), Is.Zero, "a simple deletion is no bridge");
            Assert.That(Candidates(BridgedPair(), Options() with { MaxDeletedLevel = -1.5 }), Is.Zero);
        });
    }

    // The right boundary lies between the probes at 3,999,000 and 3,999,001; the breakpoint at 4,000,000 has n probes in between.
    [TestCase(8, 1)]
    [TestCase(9, 0)]
    public void FindRearrangementChains_BoundaryRule_CountsProbes(int probesBetween, int bridges)
    {
        var probes = new List<long> { 1, 2_001_000, 3_999_000, 9_000_000 };
        probes.AddRange(Enumerable.Range(1, probesBetween).Select(i => 3_999_000L + i));
        var options = Options() with { BoundaryToleranceBp = null, ProbePositions = new Dictionary<string, IReadOnlyList<long>> { ["chr1"] = probes } };
        Assert.That(FindRearrangementChains(BridgedPair(), SingleDeletion(), options: options).DeletionBridges, Has.Count.EqualTo(bridges));
    }

    [Test]
    public void FindRearrangementChains_ShortBridge_DoesNotVouchForItself()
    {
        // The two boundary breakpoints are also neighbours (300 kb apart); nothing else links the two fusions.
        var svs = new[] { Sv("1", 2_000_000, '+', "2", 1_000_000, '+'), Sv("1", 2_300_000, '-', "3", 8_000_000, '-') };
        var result = FindRearrangementChains(
            svs, Profile("1", new long[] { 2_000_000, 2_300_000 }, new[] { 0.0, -1.0, 0.0 }), options: Options(minRearrangements: 2));
        Assert.Multiple(() =>
        {
            Assert.That(result.DeletionBridges.Single().IsSelected, Is.True);
            Assert.That(result.DeletionBridges.Single().IsRetained, Is.False);
            Assert.That(result.Chains, Is.Empty);
        });
    }

    private static SomaticRearrangement[] FourBoundaries(string strands) => strands
        .Select((s, i) => Sv("1", 2_000_000 + (1_000_000 * i), s, "2", 1_000_000 + (2_000_000L * i), '+')).ToArray();

    private static readonly long[] FourEdges = { 2_000_000, 3_000_000, 4_000_000, 5_000_000 };

    [Test]
    public void FindRearrangementChains_CompetingBridges_BestCombinationIsSelected()
    {
        // Two deletions inside a partly deleted stretch: {1-2, 3-4} uses four breakpoints, {1-4} only two.
        var result = FindRearrangementChains(FourBoundaries("+-+-"), Profile("1", FourEdges, new[] { 0.0, -1.0, -0.5, -1.0, 0.0 }), options: Options());
        Assert.That(result.DeletionBridges.Select(b => (b.Left.Rearrangement, b.Right.Rearrangement, b.IsUnique, b.IsSelected)),
            Is.EqualTo(new[] { (0, 1, false, true), (0, 3, false, false), (2, 3, false, true) }));
    }

    [Test]
    public void FindRearrangementChains_OverlappingDeletions_WithTwoSolutions_SelectNone()
    {
        // Levels 0, -0.5, -1, -0.5, 0: nested {1-4, 2-3} and staggered {1-3, 2-4} deletions explain the profile equally well.
        var result = FindRearrangementChains(FourBoundaries("++--"), Profile("1", FourEdges, new[] { 0.0, -0.5, -1.0, -0.5, 0.0 }), options: Options());
        Assert.That(result.DeletionBridges.Select(b => (b.Left.Rearrangement, b.Right.Rearrangement, b.IsSelected)),
            Is.EqualTo(new[] { (0, 2, false), (0, 3, false), (1, 2, false), (1, 3, false) }));
    }

    // Two chains (0-2 and 3-5) of neighbours 1 kb apart; a deletion on chromosome 1 joins an end of each.
    private static List<SomaticRearrangement> TwoChains() => new()
    {
        Sv("1", 3_000_000, '+', "2", 1_000_000, '+'), Sv("2", 1_001_000, '-', "3", 1_000_000, '+'), Sv("3", 1_001_000, '-', "2", 9_500_000, '+'),
        Sv("1", 7_000_000, '-', "2", 5_000_000, '+'), Sv("2", 5_001_000, '-', "3", 5_000_000, '+'), Sv("3", 5_001_000, '-', "3", 9_500_000, '+')
    };

    [Test]
    public void FindRearrangementChains_BridgeBetweenTwoChains_CombinesThem()
    {
        var deletion = Profile("1", new long[] { 3_000_000, 7_000_000 }, new[] { 0.0, -1.0, 0.0 });
        var separate = FindRearrangementChains(TwoChains(), options: Options());
        var combined = FindRearrangementChains(TwoChains(), deletion, options: Options());
        var single = FindRearrangementChains(TwoChains().Take(4).ToArray(), deletion, options: Options());
        Assert.Multiple(() =>
        {
            Assert.That(separate.Chains.Select(c => c.Rearrangements), Is.EqualTo(new[] { new[] { 0, 1, 2 }, new[] { 3, 4, 5 } }));
            Assert.That(combined.Chains.Single().Rearrangements, Is.EqualTo(new[] { 0, 1, 2, 3, 4, 5 }));
            Assert.That(combined.Chains.Single().IsChromoplectic, Is.True);
            Assert.That(single.DeletionBridges.Single().IsRetained, Is.False, "rearrangement 3 alone is no chain");
            Assert.That(single.Chains.Single().Rearrangements, Is.EqualTo(new[] { 0, 1, 2 }));
        });
    }

    #endregion

    #region Genes and contract

    [Test]
    public void GetGenesDisruptedByChain_UsesBridgesAndTenKilobaseMargin()
    {
        var svs = TwoChains();
        var chain = FindRearrangementChains(svs, Profile("1", new long[] { 3_000_000, 7_000_000 }, new[] { 0.0, -1.0, 0.0 }), options: Options()).Chains.Single();
        var genes = new GeneLocus[]
        {
            new("IN_BRIDGE", "chr1", 4_000_000, 4_010_000), new("NEXT_TO_BRIDGE_END", "1", 2_990_500, 2_999_999),
            new("WITHIN_10KB", "2", 1_011_000, 1_020_000), new("OUTSIDE_10KB", "2", 1_011_001, 1_020_000), new("OTHER_CHROMOSOME", "3", 4_000_000, 4_010_000)
        };
        Assert.That(GetGenesDisruptedByChain(chain, svs, genes).Select(g => g.Symbol), Is.EqualTo(new[] { "IN_BRIDGE", "WITHIN_10KB" }));
    }

    [Test]
    public void FindRearrangementChains_Contract()
    {
        var svs = BridgedPair();
        var empty = FindRearrangementChains(Array.Empty<SomaticRearrangement>());
        Assert.Multiple(() =>
        {
            Assert.That((empty.Chains.Count, empty.NeighborPairs.Count, empty.IsSearchComplete), Is.EqualTo((0, 0, true)));
            Assert.That(FindRearrangementChains(new[] { Sv("1", 1, '+', "hs37d5", 1, '+') }).NeighborPairs, Is.Empty, "contig without a length is ignored");
            Assert.Throws<ArgumentNullException>(() => FindRearrangementChains(null!));
            Assert.Throws<ArgumentNullException>(() => FindRearrangementChains(svs, otherTumors: new IReadOnlyList<SomaticRearrangement>[] { null! }));
            Assert.Throws<ArgumentException>(() => FindRearrangementChains(svs, SingleDeletion()), "no boundary rule");
            Assert.Throws<ArgumentException>(() => FindRearrangementChains(new[] { Sv("1", 1, '+', "1", 10_000_001, '-') }, options: Options()));
            Assert.Throws<ArgumentException>(() => FindRearrangementChains(new[] { Sv("1", 1, '*', "1", 2, '-') }));
            Assert.Throws<ArgumentException>(() => FindRearrangementChains(svs, new CopyNumberLevelSegment[] { new("1", 1, 100, 0), new("1", 50, 200, 1) }, options: Options()));
            Assert.Throws<ArgumentException>(() => FindRearrangementChains(svs, new CopyNumberLevelSegment[] { new("1", 1, 100, double.NaN) }, options: Options()));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindRearrangementChains(svs, options: Options() with { FalseDiscoveryRate = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindRearrangementChains(svs, options: Options() with { MinRearrangements = 1 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindRearrangementChains(svs, options: Options() with { ChromosomeLengths = new Dictionary<string, long>() }));
        });
    }

    #endregion
}
