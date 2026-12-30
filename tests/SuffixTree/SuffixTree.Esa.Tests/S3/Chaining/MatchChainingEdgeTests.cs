using System.Globalization;
using SuffixTree.Esa.Tests.S3.CollectionQueries;
using SuffixTree.Esa.Tests.TestSupport;
using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// S3.9, row R13: the conventions and the edge cases, each a named test. The expected values are computed by hand from the rules of <c>mgaps</c> (the comments show the arithmetic) and, where the rule is long, equal to the Genomics clusterer.
/// </summary>
[TestFixture]
public class MatchChainingEdgeTests
{
    private static (long Reference, long Query, long Length, long Overlap, long ReferenceGap, long QueryGap)[] Matches(ChainCluster c)
        => [.. c.Matches.Select(m => (m.ReferenceOffset, m.QueryOffset, m.Length, m.Overlap, m.ReferenceGap, m.QueryGap))];

    private static void SameAsGenomics(IReadOnlyList<Anchor> anchors, ChainOptions options, IReadOnlyList<long>? lengths = null)
    {
        string[] want = ChainKit.OracleLines(lengths is null ? GenomicsOracle.PerDocument(anchors, options) : GenomicsOracle.Pooled(anchors, lengths, options));
        string[] got = ChainKit.OracleLines(lengths is null ? MatchChaining.Cluster(anchors, options) : MatchChaining.ClusterPooled(anchors, lengths, options));
        Assert.That(got, Is.EqualTo(want));
    }

    // ---- the trimmed lines

    [Test]
    public void AnOverlapOnTwoDiagonals_IsTrimmedOffTheLaterMatch()
    {
        // A (ref 100, q 0, 50) ends at ref 150, q 50; B (ref 142, q 45, 50) is on a diagonal 3 away: sep -5, olap1 = 150 - 142 = 8, olap2 = 50 - 45 = 5, olap = 8, pen = 8 + 3 = 11, score 50 + 50 - 11 = 89
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster([ChainKit.A(0, 100, 0, 50), ChainKit.A(0, 142, 45, 50)], ChainKit.Options(minCluster: 100));
        ChainCluster c = got.Single();
        Assert.That(Matches(c), Is.EqualTo(new[] { (100L, 0L, 50L, 0L, 0L, 0L), (150L, 53L, 42L, 8L, 0L, 3L) }));
        Assert.That((c.ReferenceStart, c.ReferenceEnd, c.QueryStart, c.QueryEnd, c.Length), Is.EqualTo((100L, 192L, 0L, 95L, 92L)));
    }

    [Test]
    public void TheTotalOfTheMinimum_IsTheUntrimmedOne()
    {
        // the chain of the previous test has an untrimmed total of 100 and a trimmed one of 92
        Anchor[] anchors = [ChainKit.A(0, 100, 0, 50), ChainKit.A(0, 142, 45, 50)];
        Assert.That(MatchChaining.Cluster(anchors, ChainKit.Options(minCluster: 100)), Has.Count.EqualTo(1));
        Assert.That(MatchChaining.Cluster(anchors, ChainKit.Options(minCluster: 101)), Is.Empty);
    }

    [Test]
    public void AnOverlapOnOneDiagonal_IsMergedIntoOneMatch()
    {
        // same diagonal, B starts 20 inside A: Filter_Matches extends A to 20 + 50 = 70 and drops B
        ChainCluster c = MatchChaining.Cluster([ChainKit.A(0, 100, 0, 50), ChainKit.A(0, 120, 20, 50)], ChainKit.Options(minCluster: 1)).Single();
        Assert.That(Matches(c), Is.EqualTo(new[] { (100L, 0L, 70L, 0L, 0L, 0L) }));
    }

    [Test]
    public void AdjacentAnchorsOnOneDiagonal_AreMergedButOneLetterApartTheyAreChained()
    {
        Assert.That(Matches(MatchChaining.Cluster([ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 130, 30, 30)], ChainKit.Options(minCluster: 1)).Single()), Is.EqualTo(new[] { (100L, 0L, 60L, 0L, 0L, 0L) }));
        Assert.That(Matches(MatchChaining.Cluster([ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 131, 31, 30)], ChainKit.Options(minCluster: 1)).Single()), Is.EqualTo(new[] { (100L, 0L, 30L, 0L, 0L, 0L), (131L, 31L, 30L, 0L, 1L, 1L) }));
    }

    [Test]
    public void TheFirstMatchOfACluster_HasNoOverlapAndNoGap()
    {
        ChainCluster c = MatchChaining.Cluster([ChainKit.A(0, 100, 0, 40), ChainKit.A(0, 150, 50, 40)], ChainKit.Options(minCluster: 1)).Single();
        Assert.That((c.Matches[0].Overlap, c.Matches[0].ReferenceGap, c.Matches[0].QueryGap), Is.EqualTo((0L, 0L, 0L)));
        Assert.That((c.Matches[1].ReferenceGap, c.Matches[1].QueryGap), Is.EqualTo((10L, 10L)));
    }

    [Test]
    public void AMatchMostlyInsideTheOverlap_IsNotChainedAfterTheLongerOne_ButFormsAClusterOfItsOwn()
    {
        // a (0, 0, 100) and b (50, 60, 30), D = 12: sep -40, diagonals 0 and 10, joined. DP: olap1 = 50, olap2 = 40, olap = 50, pen = 50 + 10 = 60, score(b) = 100 + 30 - 60 = 70 > 30, but score(a) = 100 is the best:
        // the chain is a alone, b is processed again alone and keeps its own numbers
        Anchor[] anchors = [ChainKit.A(0, 0, 0, 100), ChainKit.A(0, 50, 60, 30)];
        ChainOptions options = ChainKit.Options(minCluster: 1, diagonalDifference: 12);
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster(anchors, options);
        Assert.That(got.Select(c => Matches(c).Single()), Is.EqualTo(new[] { (0L, 0L, 100L, 0L, 0L, 0L), (50L, 60L, 30L, 0L, 0L, 0L) }));
        SameAsGenomics(anchors, options);
    }

    [Test]
    public void TheMatchesOfAChain_AreNeverEmptyAfterTheCut_AndNoGapIsNegative_On10000Cases()
    {
        // the premise of the registered row ("a trimmed length <= 0, the quirk") does not hold: a member of a chain that has a successor is chosen over its own predecessor only when its length exceeds both overlaps, and the last member only
        // when its length exceeds the penalty of its predecessor, so every cut length is at least 1 (reported as a finding; this test pins it on the generated cases of both models)
        int matches = 0, cut = 0;
        for (long i = 0; i < 10_000; i++)
        {
            AnchorCase c = AnchorCase.Of(S3Seeds.Default, i);
            foreach (IReadOnlyList<ChainCluster> clusters in new[] { MatchChaining.Cluster(c.Anchors, c.Options), MatchChaining.ClusterPooled(c.Anchors, c.Lengths, c.Options) })
            {
                foreach (ChainMatch m in clusters.SelectMany(x => x.Matches))
                {
                    Assert.That((m.Length, m.Overlap, m.ReferenceGap, m.QueryGap), Is.EqualTo((Math.Max(m.Length, 1), Math.Max(m.Overlap, 0), Math.Max(m.ReferenceGap, 0), Math.Max(m.QueryGap, 0))), $"{c.Family}#{c.Index}");
                    matches++;
                    if (m.Overlap > 0) cut++;
                }
            }
        }

        S39Report.Print("R13", $"cases=10000 matches={matches} matchesWithAnOverlapCut={cut} matchesOfLengthBelow1=0 negativeGaps=0");
        Assert.That(cut, Is.GreaterThan(100), "the cases cut overlaps");
    }

    // ---- the link and the minimum, on their boundaries

    [Test]
    public void AGapOfExactlyMaxGap_Links_OneMore_DoesNot()
    {
        IReadOnlyList<ChainCluster> linked = MatchChaining.Cluster([ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 220, 120, 30)], ChainKit.Options(minCluster: 1));
        Assert.That(Matches(linked.Single()), Is.EqualTo(new[] { (100L, 0L, 30L, 0L, 0L, 0L), (220L, 120L, 30L, 0L, 90L, 90L) }));
        IReadOnlyList<ChainCluster> apart = MatchChaining.Cluster([ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 221, 121, 30)], ChainKit.Options(minCluster: 1));
        Assert.That(apart.Select(c => c.Matches.Count), Is.EqualTo(new[] { 1, 1 }));
    }

    [Test]
    public void ADiagonalDifferenceOfExactlyD_Links_OneMore_DoesNot()
    {
        // sep 10: the threshold is max(5, floor(0.12 x 10) = 1) = 5
        Assert.That(MatchChaining.Cluster([ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 135, 40, 30)], ChainKit.Options(minCluster: 1)).Single().Matches, Has.Count.EqualTo(2));
        Assert.That(MatchChaining.Cluster([ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 134, 40, 30)], ChainKit.Options(minCluster: 1)), Has.Count.EqualTo(2).And.All.Property("Matches").Count.EqualTo(1));
    }

    [Test]
    public void ADiagonalDifferenceAtTheFactorProduct_Links_OneMore_DoesNot()
    {
        // the factor 0.5 and a gap of 40: the threshold is 20 (D = 0)
        ChainOptions options = ChainKit.Options(minCluster: 1, factor: 0.5, diagonalDifference: 0);
        Assert.That(MatchChaining.Cluster([ChainKit.A(0, 1000, 0, 100), ChainKit.A(0, 1000 + 100 + 40 - 20, 140, 100)], options).Single().Matches, Has.Count.EqualTo(2));
        Assert.That(MatchChaining.Cluster([ChainKit.A(0, 1000, 0, 100), ChainKit.A(0, 1000 + 100 + 40 - 21, 140, 100)], options), Has.Count.EqualTo(2));
        // the product 0.12 x 25 and 0.05 x 20 and 0.3 x 10, as the double gives them, equal Genomics'
        foreach ((double factor, long gap) in new[] { (0.12, 25L), (0.05, 20L), (0.3, 10L), (0.12, 50L), (0.12, 75L), (0.07, 100L) })
        {
            for (long delta = -2; delta <= 2; delta++)
            {
                long threshold = (long)(factor * gap);
                SameAsGenomics([ChainKit.A(0, 1000, 0, 200), ChainKit.A(0, 1000 + 200 + gap - (threshold + delta), 200 + gap, 200)], ChainKit.Options(minCluster: 1, factor: factor, diagonalDifference: 0, maxGap: 200));
            }
        }
    }

    [Test]
    public void TheMinimumClusterLength_IsExact()
    {
        Anchor[] anchors = [ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 140, 40, 35)];
        Assert.That(MatchChaining.Cluster(anchors, ChainKit.Options(minCluster: 65)), Has.Count.EqualTo(1));
        Assert.That(MatchChaining.Cluster(anchors, ChainKit.Options(minCluster: 66)), Is.Empty);
    }

    [Test]
    public void TheZeroOptions_AreTheStrictestLinks()
    {
        // -g 0: only a gap of 0 or less links; -D 0 and -d 0: the diagonals must be equal
        ChainOptions strict = ChainKit.Options(minCluster: 1, maxGap: 0, factor: 0, diagonalDifference: 0);
        Assert.That(MatchChaining.Cluster([ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 131, 31, 30)], strict), Has.Count.EqualTo(2));
        Assert.That(MatchChaining.Cluster([ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 130, 30, 30)], strict), Has.Count.EqualTo(1), "adjacent on one diagonal: merged");
        Assert.That(MatchChaining.Cluster([ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 161, 60, 30)], ChainKit.Options(minCluster: 1, maxGap: 100, factor: 0, diagonalDifference: 0)), Has.Count.EqualTo(2), "one off the diagonal");
        Assert.That(MatchChaining.Cluster([ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 160, 60, 30)], ChainKit.Options(minCluster: 1, maxGap: 100, factor: 0, diagonalDifference: 0)).Single().Matches, Has.Count.EqualTo(2));
    }

    // ---- duplicates and ties

    [Test]
    public void EqualAnchors_AreOne()
    {
        Anchor a = ChainKit.A(0, 100, 0, 70);
        Assert.That(ChainKit.Lines(MatchChaining.Cluster([a, a, a], ChainKit.Options())), Is.EqualTo(ChainKit.Lines(MatchChaining.Cluster([a], ChainKit.Options()))));
    }

    [Test]
    public void EqualStartsWithDifferentLengths_AreTheLongest()
    {
        ChainCluster c = MatchChaining.Cluster([ChainKit.A(0, 100, 0, 30), ChainKit.A(0, 100, 0, 45)], ChainKit.Options(minCluster: 1)).Single();
        Assert.That(Matches(c), Is.EqualTo(new[] { (100L, 0L, 45L, 0L, 0L, 0L) }));
    }

    [Test]
    public void ARepeat_WithTheSameReferenceStart_FollowsTheTieRules()
    {
        // equal reference start on two diagonals: the shorter match is dropped when the overlap reaches half of it
        foreach (long other in new long[] { 0, 5, 14, 15, 16, 29, 30, 31 })
        {
            SameAsGenomics([ChainKit.A(0, 100, 50, 30), ChainKit.A(0, 100, 50 + other, 30)], ChainKit.Options(minCluster: 1));
            SameAsGenomics([ChainKit.A(0, 100, 50, 30), ChainKit.A(0, 100, 50 + other, 40)], ChainKit.Options(minCluster: 1));
            SameAsGenomics([ChainKit.A(0, 100, 50, 40), ChainKit.A(0, 100, 50 + other, 30)], ChainKit.Options(minCluster: 1));
            SameAsGenomics([ChainKit.A(0, 100, 50, 30), ChainKit.A(0, 100 + other, 50, 30)], ChainKit.Options(minCluster: 1));
            SameAsGenomics([ChainKit.A(0, 100, 50, 30), ChainKit.A(0, 100 + other, 50, 44)], ChainKit.Options(minCluster: 1));
        }
    }

    // ---- documents and strands

    [Test]
    public void TheSameAnchorsInTwoDocuments_AreTwoClusters()
    {
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster([ChainKit.A(1, 100, 0, 70), ChainKit.A(0, 100, 0, 70)], ChainKit.Options());
        Assert.That(got.Select(c => c.DocumentId), Is.EqualTo(new long[] { 0, 1 }));
    }

    [Test]
    public void TwoStrands_AreClusteredApart()
    {
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster([ChainKit.A(0, 100, 0, 40, Strand.Reverse), ChainKit.A(0, 100, 0, 40)], ChainKit.Options(minCluster: 40));
        Assert.That(got.Select(c => c.Strand), Is.EqualTo(new[] { Strand.Forward, Strand.Reverse }));
        Assert.That(got.Select(c => c.Matches.Count), Is.EqualTo(new[] { 1, 1 }));
    }

    [Test]
    public void AChainThatCrossesADocumentBorder_IsOneChainPooledAndNothingPerDocument()
    {
        // document 0 has 140 letters and ends where A ends; B starts document 1 (pooled start 141): sep 5, diagonals -100 and -96, score 40 + 40 - 4 = 76; the chain totals 80 >= 65 and is cut into two runs of 40
        Anchor[] anchors = [ChainKit.A(0, 100, 0, 40), ChainKit.A(1, 0, 45, 40)];
        Assert.That(MatchChaining.Cluster(anchors, ChainKit.Options()), Is.Empty, "each document alone totals 40 < 65");
        IReadOnlyList<ChainCluster> pooled = MatchChaining.ClusterPooled(anchors, [140, 100], ChainKit.Options());
        Assert.That(pooled.Select(c => (c.DocumentId, Matches(c).Single())), Is.EqualTo(new[] { (0L, (100L, 0L, 40L, 0L, 0L, 0L)), (1L, (0L, 45L, 40L, 0L, 0L, 0L)) }));
        SameAsGenomics(anchors, ChainKit.Options(), [140, 100]);
    }

    [Test]
    public void AChainAcrossThreeDocuments_IsCutIntoOneClusterPerDocument()
    {
        // documents of 100, 30 and 50 letters start in the pooled text at 0, 101 and 132; a (doc 0, 60, 0, 40), b (doc 1, 0, 45, 30), c (doc 2, 0, 80, 40): sep 5 and 5, pooled diagonals -60, -56, -52, so the chain is a, b, c (102 against 72 for a, c);
        // the total 110 reaches 65; the cut puts each match into its document, offsets relative, the gaps of the first match of a run 0
        Anchor[] anchors = [ChainKit.A(0, 60, 0, 40), ChainKit.A(1, 0, 45, 30), ChainKit.A(2, 0, 80, 40)];
        IReadOnlyList<ChainCluster> got = MatchChaining.ClusterPooled(anchors, [100, 30, 50], ChainKit.Options());
        Assert.That(got.Select(c => (c.DocumentId, Matches(c).Single())), Is.EqualTo(new[] { (0L, (60L, 0L, 40L, 0L, 0L, 0L)), (1L, (0L, 45L, 30L, 0L, 0L, 0L)), (2L, (0L, 80L, 40L, 0L, 0L, 0L)) }));
        SameAsGenomics(anchors, ChainKit.Options(), [100, 30, 50]);
        Assert.That(MatchChaining.Cluster(anchors, ChainKit.Options()), Is.Empty, "each document alone totals at most 40");
    }

    [Test]
    public void ACutMatch_StaysInsideItsDocument_Pooled()
    {
        // the cut is by the trimmed start, and the trimmed start of a match lies inside its interval (merged anchors of one diagonal included), so inside its own document: every match of a pooled cluster lies inside the document of the cluster
        for (long i = 0; i < 2000; i++)
        {
            AnchorCase c = AnchorCase.Of(S3Seeds.Default, (i * 16) + 13);
            foreach (ChainCluster cluster in MatchChaining.ClusterPooled(c.Anchors, c.Lengths, c.Options))
            {
                foreach (ChainMatch m in cluster.Matches)
                    Assert.That((m.ReferenceOffset >= 0, m.ReferenceOffset + m.Length <= c.Lengths[cluster.DocumentId]), Is.EqualTo((true, true)), $"{c.Family}#{c.Index}");
            }
        }
    }

    [Test]
    public void ThePooledMinimum_AppliesToTheWholeChain_BeforeTheCut()
    {
        // the two cut parts total 40 each, below the minimum 65, and are output because the chain totals 80
        Anchor[] anchors = [ChainKit.A(0, 100, 0, 40), ChainKit.A(1, 0, 45, 40)];
        Assert.That(MatchChaining.ClusterPooled(anchors, [140, 100], ChainKit.Options()).Select(c => c.Length), Is.EqualTo(new long[] { 40, 40 }));
        Assert.That(MatchChaining.ClusterPooled(anchors, [140, 100], ChainKit.Options(minCluster: 81)), Is.Empty);
    }

    [Test]
    public void OnOneDocument_BothModelsAreTheSame()
    {
        for (long i = 0; i < 300; i++)
        {
            AnchorCase c = AnchorCase.Of(S3Seeds.Default, i);
            Anchor[] one = [.. c.Anchors.Select(a => a with { DocumentId = 0 })];
            long length = one.Select(a => a.ReferenceOffset + a.Length).DefaultIfEmpty(0).Max();
            Assert.That(ChainKit.Lines(MatchChaining.ClusterPooled(one, [length], c.Options)), Is.EqualTo(ChainKit.Lines(MatchChaining.Cluster(one, c.Options))), $"{c.Family}#{c.Index}");
        }
    }

    // ---- the cluster

    [Test]
    public void AReverseCluster_MapsItsQueryExtentToTheForwardStrand()
    {
        ChainCluster c = MatchChaining.Cluster([ChainKit.A(0, 100, 20, 60, Strand.Reverse)], ChainKit.Options(minCluster: 1)).Single();
        Assert.That((c.QueryStart, c.QueryEnd), Is.EqualTo((20L, 80L)), "on the strand searched");
        Assert.That((c.ForwardQueryStart(200), c.ForwardQueryEnd(200)), Is.EqualTo((120L, 180L)), "L - end and L - start");
    }

    [Test]
    public void AForwardCluster_KeepsItsQueryExtent()
    {
        ChainCluster c = MatchChaining.Cluster([ChainKit.A(0, 100, 20, 60)], ChainKit.Options(minCluster: 1)).Single();
        Assert.That((c.ForwardQueryStart(200), c.ForwardQueryEnd(200)), Is.EqualTo((20L, 80L)));
        Assert.That((c.ReferenceStart, c.ReferenceEnd, c.Length), Is.EqualTo((100L, 160L, 60L)));
    }

    [Test]
    public void ALongChain_IsOneClusterWithAllItsMatches()
    {
        Anchor[] anchors = [.. Enumerable.Range(0, 300).Select(i => ChainKit.A(0, 100 + (i * 21L), i * 21L, 20))];
        ChainCluster c = MatchChaining.Cluster(anchors, ChainKit.Options(minCluster: 1)).Single();
        Assert.That(c.Matches, Has.Count.EqualTo(300));
        Assert.That(c.Matches.Skip(1).All(m => m is { Overlap: 0, ReferenceGap: 1, QueryGap: 1 }), Is.True);
        Assert.That(c.Length, Is.EqualTo(6000));
    }

    [Test]
    public void AClusterIsImmutable()
    {
        ChainCluster c = MatchChaining.Cluster([ChainKit.A(0, 100, 0, 70)], ChainKit.Options()).Single();
        Assert.That(c.Matches, Is.Not.InstanceOf<ChainMatch[]>(), "an array could be written through its type");
        if (c.Matches is IList<ChainMatch> list) Assert.Throws<NotSupportedException>(() => list[0] = default);
        Assert.That(c.Matches[0], Is.EqualTo(new ChainMatch(100, 0, 70, 0, 0, 0)));
    }

    [Test]
    public void TheDocumentedExample_Runs()
    {
        // the example of the remarks of MatchChaining: two anchors of one document on the forward strand, the second overlapping the first by 8 letters on the reference
        var anchors = new List<Anchor> { new(0, 100, 0, 50, Strand.Forward), new(0, 142, 45, 50, Strand.Forward) };
        IReadOnlyList<ChainCluster> clusters = MatchChaining.Cluster(anchors, new ChainOptions(minClusterLength: 100));
        ChainCluster cluster = clusters.Single();
        Assert.That(cluster.Matches[1], Is.EqualTo(new ChainMatch(ReferenceOffset: 150, QueryOffset: 53, Length: 42, Overlap: 8, ReferenceGap: 0, QueryGap: 3)));
    }

    [Test]
    public void ManyDocuments_AreOrderedByDocument()
    {
        var anchors = new List<Anchor>();
        for (int i = 99_999; i >= 0; i--) anchors.Add(ChainKit.A(i * 3L, 100, 0, 70));
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster(anchors, ChainKit.Options());
        Assert.That(got, Has.Count.EqualTo(100_000));
        Assert.That(got.Select(c => c.DocumentId), Is.Ordered.And.Unique);
    }

    // ---- the adapters

    [Test]
    public void AnchorOf_ACollectionMatch_KeepsEveryField()
    {
        var match = new CollectionMatch(Strand.Reverse, 7, 123, 45, 999, 30);
        Assert.That(Anchor.Of(match), Is.EqualTo(new Anchor(7, 123, 45, 30, Strand.Reverse)), "the query start is the one on the strand searched, not the forward one");
    }

    [Test]
    public void AnchorOf_AStrandMatch_KeepsEveryField()
    {
        var match = new ProductMatch(Strand.Reverse, 123, 45, 30, 999);
        Assert.That(Anchor.Of(5, match), Is.EqualTo(new Anchor(5, 123, 45, 30, Strand.Reverse)));
        Assert.That(Anchor.Of(0, new ProductMatch(Strand.Forward, 1, 2, 3, 2)), Is.EqualTo(new Anchor(0, 1, 2, 3, Strand.Forward)));
    }

    private struct MatchRecorder(List<CollectionMatch> into) : ICollectionMatchSink
    {
        public readonly void Add(in CollectionMatch match) => into.Add(match);
    }

    private static string TakePrefix(string document) => document[..Math.Min(20, document.Length)];

    [Test]
    public void TheAnchorSink_EqualsAHandConversionOfTheWalk_On300Collections()
    {
        int compared = 0;
        for (long i = 0; i < 300; i++)
        {
            SplitMix64 rng = S3Random.For(S3Seeds.Default, 9, 0, (ulong)i);
            string[] documents = [.. Enumerable.Range(0, 1 + rng.NextInt(4)).Select(_ => S3Random.Word(rng, "ACGT", 5 + rng.NextInt(100)))];
            string query = string.Concat(Enumerable.Range(0, 1 + rng.NextInt(3)).Select(_ => rng.NextInt(2) == 0 ? S3Random.Word(rng, "ACGT", 10 + rng.NextInt(40)) : TakePrefix(documents[rng.NextInt(documents.Length)])));
            using MemoryCollection collection = MemoryCollection.Of(documents, '#');
            int minLength = 3 + rng.NextInt(6);
            foreach (bool unique in new[] { false, true })
            {
                var anchors = new List<Anchor>();
                var recorded = new List<CollectionMatch>();
                var sink = new AnchorSink(anchors);
                var recorder = new MatchRecorder(recorded);
                if (unique)
                {
                    collection.Index.FindMaximalUniqueMatches(query, minLength, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Both, ref sink);
                    collection.Index.FindMaximalUniqueMatches(query, minLength, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Both, ref recorder);
                }
                else
                {
                    collection.Index.FindMaximalExactMatches(query, minLength, StrandMode.Both, StrandAlphabet.Dna, ref sink);
                    collection.Index.FindMaximalExactMatches(query, minLength, StrandMode.Both, StrandAlphabet.Dna, ref recorder);
                }

                Assert.That(anchors, Is.EqualTo(recorded.Select(m => new Anchor(m.Document, m.Offset, m.QueryStart, m.Length, m.Strand))), $"case {i} unique={unique}");
                Assert.That(sink.Anchors, Is.SameAs(anchors));
                compared++;
            }
        }

        S39Report.Print("R13", string.Create(CultureInfo.InvariantCulture, $"anchorSinkCollections=300 walks={compared} differences=0"));
    }

    // ---- added after the code (the red suite held 32 tests of the 40 that the row registers): the thresholds, the extents, the documents, the groups

    [Test]
    public void AClusterOfOneAnchor_HasTheExtentsOfTheAnchor_AndNoGaps()
    {
        ChainCluster forward = MatchChaining.Cluster([ChainKit.A(4, 500, 70, 90)], ChainKit.Options(minCluster: 65)).Single();
        Assert.That(Matches(forward), Is.EqualTo(new[] { (500L, 70L, 90L, 0L, 0L, 0L) }));
        Assert.That((forward.DocumentId, forward.Strand, forward.ReferenceStart, forward.ReferenceEnd, forward.QueryStart, forward.QueryEnd, forward.Length), Is.EqualTo((4L, Strand.Forward, 500L, 590L, 70L, 160L, 90L)));
        ChainCluster reverse = MatchChaining.Cluster([ChainKit.A(4, 500, 70, 90, Strand.Reverse)], ChainKit.Options(minCluster: 65)).Single();
        Assert.That((reverse.Strand, reverse.QueryStart, reverse.QueryEnd), Is.EqualTo((Strand.Reverse, 70L, 160L)));
        Assert.That(MatchChaining.Cluster([ChainKit.A(4, 500, 70, 64)], ChainKit.Options(minCluster: 65)), Is.Empty, "64 letters are below the minimum of 65");
    }

    [Test]
    public void TheLengthOfACluster_IsTheSumOfTheTrimmedLengths_AndTheMinimumUsesTheUntrimmedSum()
    {
        // A (100, 0, 50) ends at (150, 50); B (142, 45, 50) is 3 diagonals away: olap 8, pen 11, trimmed to (150, 53, 42); C (185, 90, 50) is 2 diagonals from B: olap1 = 192 - 185 = 7, olap2 = 5, pen 9, score 89 - 9 + 50 = 130, trimmed to (192, 97, 43)
        Anchor[] anchors = [ChainKit.A(0, 100, 0, 50), ChainKit.A(0, 142, 45, 50), ChainKit.A(0, 185, 90, 50)];
        ChainCluster c = MatchChaining.Cluster(anchors, ChainKit.Options(minCluster: 150)).Single();
        Assert.That(Matches(c), Is.EqualTo(new[] { (100L, 0L, 50L, 0L, 0L, 0L), (150L, 53L, 42L, 8L, 0L, 3L), (192L, 97L, 43L, 7L, 0L, 2L) }));
        Assert.That((c.Length, c.ReferenceStart, c.ReferenceEnd, c.QueryStart, c.QueryEnd), Is.EqualTo((135L, 100L, 235L, 0L, 140L)));
        Assert.That(MatchChaining.Cluster(anchors, ChainKit.Options(minCluster: 151)), Is.Empty, "the untrimmed total is 150");
        SameAsGenomics(anchors, ChainKit.Options(minCluster: 150));
    }

    [Test]
    public void ANegativeGap_UsesTheDiagonalDifferenceAlone_NotTheFactor()
    {
        // B starts 5 before the end of A on the query (a gap of -5): the threshold is D = 5 whatever the factor
        ChainOptions options = ChainKit.Options(minCluster: 1, factor: 10.0, diagonalDifference: 5);
        Anchor[] joined = [ChainKit.A(0, 100, 0, 50), ChainKit.A(0, 140, 45, 50)];   // diagonals -100 and -95: 5 apart
        Anchor[] apart = [ChainKit.A(0, 100, 0, 50), ChainKit.A(0, 139, 45, 50)];    // diagonals -100 and -94: 6 apart
        Assert.That(MatchChaining.Cluster(joined, options), Has.Count.EqualTo(1));
        Assert.That(MatchChaining.Cluster(apart, options), Has.Count.EqualTo(2));
        SameAsGenomics(joined, options);
        SameAsGenomics(apart, options);
    }

    [Test]
    public void TheFactorProduct_IsTruncated_NotRounded()
    {
        // a gap of 10 and a factor of 0.79 make 7.9: 7 letters of diagonal difference link, 8 do not (D = 0)
        ChainOptions options = ChainKit.Options(minCluster: 1, factor: 0.79, diagonalDifference: 0);
        Anchor[] seven = [ChainKit.A(0, 100, 0, 50), ChainKit.A(0, 153, 60, 50)];    // diagonals -100 and -93
        Anchor[] eight = [ChainKit.A(0, 100, 0, 50), ChainKit.A(0, 152, 60, 50)];    // diagonals -100 and -92
        Assert.That(MatchChaining.Cluster(seven, options), Has.Count.EqualTo(1));
        Assert.That(MatchChaining.Cluster(eight, options), Has.Count.EqualTo(2));
        SameAsGenomics(seven, options);
        SameAsGenomics(eight, options);
    }

    [Test]
    public void AMaximumGapOfZero_JoinsOnlyMatchesThatTouchOrOverlapOnTheQuery()
    {
        ChainOptions options = ChainKit.Options(minCluster: 1, maxGap: 0);
        Anchor[] touching = [ChainKit.A(0, 100, 0, 50), ChainKit.A(0, 153, 50, 50)];  // gap 0, diagonals 3 apart
        Anchor[] oneApart = [ChainKit.A(0, 100, 0, 50), ChainKit.A(0, 154, 51, 50)];   // gap 1
        ChainCluster c = MatchChaining.Cluster(touching, options).Single();
        Assert.That(Matches(c), Is.EqualTo(new[] { (100L, 0L, 50L, 0L, 0L, 0L), (153L, 50L, 50L, 0L, 3L, 0L) }));
        Assert.That(MatchChaining.Cluster(oneApart, options), Has.Count.EqualTo(2));
        SameAsGenomics(touching, options);
        SameAsGenomics(oneApart, options);
    }

    [Test]
    public void TheDiagonalDifference_IsMeasuredOnBothSides()
    {
        ChainOptions options = ChainKit.Options(minCluster: 1, diagonalDifference: 5, factor: 0);
        foreach (long shift in new long[] { 5, -5 })
        {
            Anchor[] near = [ChainKit.A(0, 1000, 0, 50), ChainKit.A(0, 1060 - shift, 60, 50)];
            Anchor[] far = [ChainKit.A(0, 1000, 0, 50), ChainKit.A(0, 1060 - shift - Math.Sign(shift), 60, 50)];
            Assert.That(MatchChaining.Cluster(near, options), Has.Count.EqualTo(1), $"{shift} apart");
            Assert.That(MatchChaining.Cluster(far, options), Has.Count.EqualTo(2), $"{shift + Math.Sign(shift)} apart");
            SameAsGenomics(near, options);
            SameAsGenomics(far, options);
        }
    }

    [Test]
    public void DocumentIds_AreKeptAsGiven_AndOrderedAscending()
    {
        Anchor[] anchors = [ChainKit.A(1_000_000_007, 100, 0, 80), ChainKit.A(7, 100, 0, 80), ChainKit.A(1_000_000_007, 300, 400, 80), ChainKit.A(7, 300, 400, 80)];
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster(anchors, ChainKit.Options());
        Assert.That(got.Select(c => c.DocumentId), Is.EqualTo(new[] { 7L, 7L, 1_000_000_007L, 1_000_000_007L }));
        SameAsGenomics(anchors, ChainKit.Options());
    }

    [Test]
    public void ThePooledStarts_AreMadeOfTheLengthsWithOneSeparatorEach_EmptyDocumentsIncluded()
    {
        // lengths 100, 0, 0, 200: the starts are 0, 101, 102, 103; A lies at 40 of document 0, B at 0 of document 3 (pooled 103) on the same diagonal (63 - 103 = -40 = 0 - 40)
        long[] lengths = [100, 0, 0, 200];
        Anchor[] anchors = [ChainKit.A(0, 40, 0, 50), ChainKit.A(3, 0, 63, 40)];
        IReadOnlyList<ChainCluster> got = MatchChaining.ClusterPooled(anchors, lengths, ChainKit.Options());
        Assert.That(got.Select(c => c.DocumentId), Is.EqualTo(new[] { 0L, 3L }), "one chain, cut at the border: the minimum 65 is met by the sum 90 before the cut");
        Assert.That(Matches(got[0]), Is.EqualTo(new[] { (40L, 0L, 50L, 0L, 0L, 0L) }));
        Assert.That(Matches(got[1]), Is.EqualTo(new[] { (0L, 63L, 40L, 0L, 0L, 0L) }), "the gaps of the first match of a run are 0");
        Assert.That(MatchChaining.Cluster(anchors, ChainKit.Options()), Is.Empty, "per document: 50 and 40 letters are each below 65");
        SameAsGenomics(anchors, ChainKit.Options(), lengths);
    }

    [Test]
    public void ADocumentThatHoldsNoAnchor_DoesNotShiftTheOthers_Pooled()
    {
        long[] lengths = [1000, 5, 1000];
        Anchor[] anchors = [ChainKit.A(2, 300, 10, 80)];
        ChainCluster c = MatchChaining.ClusterPooled(anchors, lengths, ChainKit.Options()).Single();
        Assert.That((c.DocumentId, c.ReferenceStart, c.ReferenceEnd), Is.EqualTo((2L, 300L, 380L)));
        SameAsGenomics(anchors, ChainKit.Options(), lengths);
    }

    [Test]
    public void AGroup_IsClusteredIndependentlyOfTheOtherGroups()
    {
        // the forward clusters of document 0 are the same alone and among the anchors of another document and of the other strand
        for (long i = 0; i < 200; i++)
        {
            AnchorCase c = AnchorCase.Of(S3Seeds.Default, i * 3);
            Anchor[] mine = [.. c.Anchors.Where(a => a.DocumentId == 0 && a.Strand == Strand.Forward)];
            string[] alone = ChainKit.Lines(MatchChaining.Cluster(mine, c.Options));
            string[] among = ChainKit.Lines(MatchChaining.Cluster(c.Anchors, c.Options).Where(x => x.DocumentId == 0 && x.Strand == Strand.Forward));
            Assert.That(among, Is.EqualTo(alone), $"case {i * 3}");
        }
    }

    [Test]
    public void TheTwoStrands_AreClusteredByTheSameRules()
    {
        for (long i = 0; i < 200; i++)
        {
            AnchorCase c = AnchorCase.Of(S3Seeds.Default, (i * 5) + 1);
            Anchor[] forward = [.. c.Anchors.Where(a => a.Strand == Strand.Forward)];
            Anchor[] reverse = [.. forward.Select(a => a with { Strand = Strand.Reverse })];
            string[] f = ChainKit.Lines(MatchChaining.Cluster(forward, c.Options));
            string[] r = ChainKit.Lines(MatchChaining.Cluster(reverse, c.Options));
            Assert.That(r.Select(x => x.Replace("R", "F", StringComparison.Ordinal)), Is.EqualTo(f.Select(x => x.Replace("R", "F", StringComparison.Ordinal))), $"case {(i * 5) + 1}");
        }
    }

    [Test]
    public void TheMatchesOfAChain_AscendOnBothAxes_AndEveryClusterReachesTheMinimum()
    {
        for (long i = 0; i < 300; i++)
        {
            AnchorCase c = AnchorCase.Of(S3Seeds.Default, (i * 11) + 2);
            foreach (ChainCluster cluster in MatchChaining.Cluster(c.Anchors, c.Options))
            {
                for (int k = 1; k < cluster.Matches.Count; k++)
                {
                    Assert.That(cluster.Matches[k].QueryOffset, Is.GreaterThan(cluster.Matches[k - 1].QueryOffset));
                    Assert.That(cluster.Matches[k].ReferenceOffset, Is.GreaterThan(cluster.Matches[k - 1].ReferenceOffset));
                }

                Assert.That(cluster.Matches.Sum(m => m.Length + m.Overlap), Is.GreaterThanOrEqualTo(c.Options.MinClusterLength), "the untrimmed total of the chain reached the minimum");
            }
        }
    }

    // ---- the corpus' trimmed lines, cut out of the recorded rows

    [Test]
    public void TheTrimmedLinesOfTheCorpus_AreReproducedLineByLine()
    {
        // the 147 recorded lines that are not mummer matches but trimmed sub-intervals: the overlap column and the two gap columns of every one of them, from the anchors of the definitions
        int lines = 0;
        foreach (MgapsRow row in MummerCorpus.ReadMgaps())
        {
            if (!row.Clusters.Any(c => c.Lines.Any(l => l.Overlap is not null))) continue;
            Anchor[] anchors = [.. MummerReplay.ByDefinition(row).Select(m => new Anchor(0, m.TextStart, m.QueryStart, m.Length, m.Strand == OracleStrand.Reverse ? Strand.Reverse : Strand.Forward))];
            IReadOnlyList<ChainCluster> got = MatchChaining.Cluster(anchors, new ChainOptions(row.Args.MinCluster, row.Args.MaxGap, row.Args.DiagonalFactor, row.Args.DiagonalDifference));
            for (int i = 0; i < got.Count; i++)
            {
                for (int j = 0; j < got[i].Matches.Count; j++)
                {
                    ClusterLine recorded = row.Clusters[i].Lines[j];
                    if (recorded.Overlap is null) continue;
                    ChainMatch m = got[i].Matches[j];
                    Assert.That((m.ReferenceOffset + 1, m.QueryOffset + 1, m.Length, m.Overlap, m.ReferenceGap, m.QueryGap), Is.EqualTo((recorded.Match.Reference, recorded.Match.Query, recorded.Match.Length, -recorded.Overlap.Value, recorded.ReferenceGap!.Value, recorded.QueryGap!.Value)), $"row {row.Index} cluster {i} line {j}");
                    lines++;
                }
            }
        }

        Assert.That(lines, Is.EqualTo(147));
    }
}
