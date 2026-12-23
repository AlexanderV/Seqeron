// ONCO-SV-001 — chromothripsis (ShatterSeek) and chromoplexy (gGnome) from SV + copy-number calls.
// Evidence: docs/Evidence/ONCO-SV-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-SV-001.md
// Sources: Cortés-Ciriano et al. (2020) Nat Genet 52:331-341, Supplementary Note 1; parklab/ShatterSeek @3b3f4cd;
//          Hadi et al. (2020) Cell 183:197-210, mskilab-org/gGnome.
// Reference numbers: tools/review/oracles/B25/sv_shatterseek_oracle.R and sv_gGnome_chromoplexy_oracle.R (R 4.3.3).

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_DetectChromothripsis_Tests
{
    private static SomaticRearrangement Sv(string c1, long p1, char s1, string c2, long p2, char s2) => new(c1, p1, s1, c2, p2, s2);

    // Chromosome 1: 8 interleaved SVs (0-7), a nested one (8) and a distant one (9). Chromosome 2: 3 interleaved SVs (10-12).
    // Four translocations (13-16) join the two clusters; 17-19 are background.
    private static List<SomaticRearrangement> TwoChromosomeEvent() => new()
    {
        Sv("1", 10_000_000, '+', "1", 10_900_000, '-'), Sv("1", 10_350_000, '-', "1", 11_400_000, '+'),
        Sv("1", 10_870_000, '+', "1", 12_750_000, '+'), Sv("1", 11_310_000, '-', "1", 12_900_000, '-'),
        Sv("1", 12_700_000, '+', "1", 14_100_000, '-'), Sv("1", 12_850_000, '-', "1", 15_600_000, '+'),
        Sv("1", 14_020_000, '+', "1", 15_650_000, '+'), Sv("1", 15_590_000, '-', "1", 18_000_000, '-'),
        Sv("1", 11_000_000, '+', "1", 11_050_000, '-'), Sv("1", 90_000_000, '+', "1", 90_020_000, '-'),
        Sv("2", 50_000_000, '+', "2", 50_600_000, '+'), Sv("2", 50_400_000, '-', "2", 51_900_000, '-'),
        Sv("2", 51_700_000, '+', "2", 53_000_000, '-'),
        Sv("1", 10_100_000, '-', "2", 50_100_000, '+'), Sv("1", 12_800_000, '+', "2", 50_550_000, '+'),
        Sv("1", 15_000_000, '-', "2", 51_800_000, '-'), Sv("1", 17_900_000, '+', "2", 52_900_000, '-'),
        Sv("3", 7_000_000, '+', "3", 7_100_000, '-'), Sv("5", 1_000_000, '-', "5", 1_200_000, '+'),
        Sv("7", 30_000_000, '+', "9", 40_000_000, '-')
    };

    private static IEnumerable<TotalCopyNumberSegment> Profile(string chromosome, long[] edges, int[] copyNumbers, int?[]? minor = null)
        => copyNumbers.Select((cn, i) => new TotalCopyNumberSegment(chromosome, edges[i] + (i > 0 ? 1 : 0), edges[i + 1], cn, minor?[i]));

    private static readonly long[] Chr1Edges =
        { 1, 10_000_000, 10_350_000, 10_870_000, 11_310_000, 12_700_000, 12_850_000, 14_020_000, 15_600_000, 18_000_000, 249_000_000 };

    private static readonly long[] Chr2Edges =
        { 1, 50_000_000, 50_400_000, 50_600_000, 51_700_000, 51_900_000, 53_000_000, 60_000_000, 243_000_000 };

    private static List<TotalCopyNumberSegment> TwoChromosomeProfile(int[]? chr1 = null)
        => Profile("1", Chr1Edges, chr1 ?? new[] { 2, 1, 2, 1, 2, 1, 2, 1, 2, 3 })
            .Concat(Profile("2", Chr2Edges, new[] { 2, 1, 2, 1, 2, 1, 2, 2 })).ToList();

    private static void AssertRelative(double actual, double expected, string message, double tolerance = 1e-10)
        => Assert.That(actual, Is.EqualTo(expected).Within(tolerance * expected), message);

    #region ShatterSeek statistics

    // Every number is the output of the original ShatterSeek functions / R tests on the same input (oracle script).
    [Test]
    public void DetectChromothripsis_TwoChromosomeEvent_MatchesShatterSeek()
    {
        var regions = DetectChromothripsis(TwoChromosomeEvent(), TwoChromosomeProfile());

        Assert.That(regions.Select(r => r.Chromosome), Is.EqualTo(new[] { "1", "2", "3", "5" }), "one candidate per chromosome with an intrachromosomal SV");
        var (one, two) = (regions[0], regions[1]);
        Assert.Multiple(() =>
        {
            Assert.That((one.Start, one.End), Is.EqualTo((10_000_000L, 18_000_000L)));
            Assert.That(one.InterleavedSvs, Is.EqualTo(new[] { 0, 1, 2, 3, 4, 5, 6, 7 }), "the nested SV 8 is not part of the cluster");
            Assert.That(one.InterchromosomalSvs, Is.EqualTo(new[] { 13, 14, 15, 16 }));
            Assert.That(one.FragmentJoins, Is.EqualTo(new FragmentJoinCounts(3, 3, 3, 3)));
            Assert.That((one.CopyNumberSegmentCount, one.LongestTwoStateOscillation, one.LongestThreeStateOscillation), Is.EqualTo((9, 9, 9)));
            Assert.That(one.FragmentJoinsPValue, Is.EqualTo(1.0));
            AssertRelative(one.ChromosomalEnrichmentPValue, 8.40490715262032e-12, "binom.test(14, 20, mappable share of chr1)");
            AssertRelative(one.ExponentialPValue, 0.0117932639287267, "ks.test of the 19 distances in the region (exact)");
            AssertRelative(one.ChromosomeExponentialPValue, 2.8618749814413e-08, "ks.test of all chr1 distances", 1e-8);

            Assert.That((two.Start, two.End, two.InterleavedSvs.Count, two.InterchromosomalSvs.Count), Is.EqualTo((50_000_000L, 53_000_000L, 3, 4)));
            Assert.That(two.FragmentJoins, Is.EqualTo(new FragmentJoinCounts(2, 1, 2, 2)));
            Assert.That((two.CopyNumberSegmentCount, two.LongestTwoStateOscillation), Is.EqualTo((6, 6)));
            AssertRelative(two.FragmentJoinsPValue, 0.934279075624251, "chisq.test(c(2, 2, 2, 1))");
            AssertRelative(two.ChromosomalEnrichmentPValue, 0.000854547783163235, "binom.test(7, 20, mappable share of chr2)");
            // Tied distances: R switches to the limit distribution, whose series it stops at 1e-6 (R prints 0.375192886783944).
            AssertRelative(two.ExponentialPValue, 0.37518839601503606, "Kolmogorov limit (scipy.special.kolmogorov)");

            Assert.That(regions[2].FragmentJoinsPValue, Is.EqualTo(0.391625176271089).Within(1e-13));
            Assert.That(regions[2].ExponentialPValue, Is.NaN, "fewer than 6 breakpoints");
            Assert.That(regions[2].FragmentJoinsQValue, Is.NaN, "single SVs are not tested hypotheses");
        });
    }

    [Test]
    public void DetectChromothripsis_TwoChromosomeEvent_QValuesAreBenjaminiHochbergOverEligibleRegions()
    {
        var regions = DetectChromothripsis(TwoChromosomeEvent(), TwoChromosomeProfile());

        // Two eligible regions (≥ 3 interleaved SVs): the smaller p is doubled, the larger one kept.
        Assert.Multiple(() =>
        {
            AssertRelative(regions[0].ChromosomalEnrichmentQValue, 2 * 8.40490715262032e-12, "2p");
            AssertRelative(regions[1].ChromosomalEnrichmentQValue, 0.000854547783163235, "p");
            AssertRelative(regions[0].ExponentialQValue, 2 * 0.0117932639287267, "2p");
            Assert.That(regions[0].FragmentJoinsQValue, Is.EqualTo(1.0));
        });
    }

    // ShatterSeek pools clusters that share the largest size of a chromosome (the published call of chr3 in DO17373 needs it).
    [Test]
    public void DetectChromothripsis_ClustersOfEqualSize_ArePooled()
    {
        var svs = new[]
        {
            Sv("4", 100, '+', "4", 200, '-'), Sv("4", 150, '-', "4", 250, '+'),
            Sv("4", 9_000, '+', "4", 9_500, '+'), Sv("4", 9_100, '-', "4", 9_900, '-'), Sv("4", 5_000, '+', "4", 5_100, '-')
        };

        var region = DetectChromothripsis(svs, Array.Empty<TotalCopyNumberSegment>()).Single();

        Assert.That((region.Start, region.End), Is.EqualTo((100L, 9_900L)));
        Assert.That(region.InterleavedSvs, Is.EqualTo(new[] { 0, 1, 2, 3 }));
        Assert.That(region.CopyNumberSegmentCount, Is.Zero);
    }

    // Interleaved = overlapping but not nested (Supplementary Note Fig. 1); a shared end is nested.
    [TestCase(100, 200, 150, 250, 2)]
    [TestCase(100, 200, 120, 180, 1)]
    [TestCase(100, 200, 100, 250, 1)]
    [TestCase(100, 200, 150, 200, 1)]
    [TestCase(100, 200, 202, 300, 2)] // ShatterSeek pads both spans by 1 bp
    [TestCase(100, 200, 203, 300, 1)]
    public void DetectChromothripsis_InterleavingRule(long a1, long a2, long b1, long b2, int largestCluster)
    {
        // The third SV gives the pair a second cluster of size 1 only when the pair is not joined.
        var svs = new[] { Sv("1", a1, '+', "1", a2, '-'), Sv("1", b1, '+', "1", b2, '-'), Sv("1", 5_000, '+', "1", 6_000, '-') };
        var region = DetectChromothripsis(svs, Array.Empty<TotalCopyNumberSegment>()).Single();
        Assert.That(region.InterleavedSvs.Contains(2), Is.EqualTo(largestCluster == 1), "singletons are pooled only when nothing is interleaved");
    }

    #endregion

    #region Published confidence criteria (Supplementary Note 1.2)

    [Test]
    public void DetectChromothripsis_CriterionI_SevenSegments_IsHighConfidence()
    {
        var regions = DetectChromothripsis(TwoChromosomeEvent(), TwoChromosomeProfile());
        Assert.That(regions.Select(r => r.Confidence), Is.EqualTo(new[]
        {
            ChromothripsisConfidence.High, // 8 interleaved SVs, 9 segments, all tests
            ChromothripsisConfidence.None, // 3 interleaved + 4 translocations but only 6 segments: neither (i) nor (ii)
            ChromothripsisConfidence.None, ChromothripsisConfidence.None
        }));
    }

    // Run lengths: max_number_oscillating_CN_segments_2_states of the original ShatterSeek on the same input.
    [TestCase(new[] { 2, 1, 2, 1, 2, 1, 2, 5, 9, 3 }, 7, ChromothripsisConfidence.High)]
    [TestCase(new[] { 2, 1, 2, 1, 2, 1, 7, 5, 9, 3 }, 6, ChromothripsisConfidence.Low)]
    [TestCase(new[] { 2, 1, 2, 1, 2, 7, 4, 5, 9, 3 }, 5, ChromothripsisConfidence.Low)]
    [TestCase(new[] { 2, 1, 2, 1, 6, 7, 4, 5, 9, 3 }, 4, ChromothripsisConfidence.Low)]
    [TestCase(new[] { 2, 1, 2, 6, 5, 7, 4, 8, 9, 3 }, 3, ChromothripsisConfidence.None)]
    public void DetectChromothripsis_ConfidenceFollowsOscillatingSegments(int[] chr1, int segments, ChromothripsisConfidence expected)
    {
        var region = DetectChromothripsis(TwoChromosomeEvent(), TwoChromosomeProfile(chr1))[0];
        Assert.That((region.LongestTwoStateOscillation, region.Confidence), Is.EqualTo((segments, expected)));
    }

    [Test]
    public void DetectChromothripsis_CriterionII_ThreeInterleavedAndFourTranslocations_IsHighConfidenceAndLinked()
    {
        long[] edges = { 1, 50_000_000, 50_400_000, 50_600_000, 51_700_000, 51_900_000, 52_300_000, 53_000_000, 243_000_000 };
        var segments = TwoChromosomeProfile().Where(s => s.Chromosome == "1")
            .Concat(Profile("2", edges, new[] { 2, 1, 2, 1, 2, 1, 2, 1 })).ToList();

        var regions = DetectChromothripsis(TwoChromosomeEvent(), segments);

        Assert.Multiple(() =>
        {
            Assert.That(regions[1].LongestTwoStateOscillation, Is.EqualTo(7), "original ShatterSeek: 7");
            Assert.That(regions[1].Confidence, Is.EqualTo(ChromothripsisConfidence.High));
            Assert.That(regions[0].LinkedRegions, Is.EqualTo(new[] { 1 }), "four translocations join the regions (≥ 2 needed)");
            Assert.That((regions[0].EventId, regions[1].EventId, regions[2].EventId), Is.EqualTo(((int?)0, (int?)0, (int?)null)));
        });
    }

    [Test]
    public void DetectChromothripsis_OneTranslocation_DoesNotLinkRegions()
    {
        var svs = TwoChromosomeEvent().Where((_, i) => i is not (14 or 15 or 16)).ToList();
        Assert.That(DetectChromothripsis(svs, TwoChromosomeProfile())[0].LinkedRegions, Is.Empty);
    }

    // Tandem duplications also give an oscillating profile; the fragment joins test rejects them (Supplementary Note 1.1).
    [Test]
    public void DetectChromothripsis_OnlyDuplications_FailsFragmentJoinsTest()
    {
        var svs = TwoChromosomeEvent().Take(8).Select(s => s with { Strand1 = '-', Strand2 = '+' }).ToList();
        var region = DetectChromothripsis(svs, TwoChromosomeProfile()).Single();
        Assert.Multiple(() =>
        {
            // X² = 24 with 3 degrees of freedom: R pchisq(24, 3, lower.tail = FALSE)
            AssertRelative(region.FragmentJoinsPValue, 2.4979977724652009e-05, "chisq.test(c(0, 8, 0, 0))", 1e-9);
            Assert.That(region.LongestTwoStateOscillation, Is.EqualTo(9));
            Assert.That(region.Confidence, Is.EqualTo(ChromothripsisConfidence.None));
        });
    }

    // The enrichment test is a test for more SVs than expected; a chromosome with significantly fewer does not pass it.
    [Test]
    public void DetectChromothripsis_DepletedChromosome_DoesNotPassEnrichment()
    {
        // Six interleaved SVs at equal distances (exponential test not significant enough) among 300 SVs elsewhere.
        var svs = new List<SomaticRearrangement>();
        string strands = "+-+-";
        for (int i = 0; i < 6; i++)
        {
            svs.Add(Sv("1", 1_000_000 + (i * 1_000), strands[i % 4], "1", 1_005_500 + (i * 1_000) , i % 4 < 2 ? '+' : '-'));
        }

        for (int i = 0; i < 300; i++)
        {
            svs.Add(Sv("21", 20_000_000 + (i * 100_000L), '+', "21", 20_010_000 + (i * 100_000L), '-'));
        }

        var region = DetectChromothripsis(svs, Array.Empty<TotalCopyNumberSegment>())[0];
        Assert.That(region.ChromosomalEnrichmentQValue, Is.LessThan(0.2), "significant, but in the wrong direction");
        Assert.That(region.HasMoreSvsThanExpected, Is.False);
    }

    [Test]
    public void DetectChromothripsis_AmplificationProneSarcoma_FortySvsAndJoinsTestSuffice()
    {
        const string Strands1 = "+-+-", Strands2 = "-++-";
        var svs = Enumerable.Range(0, 40).Select(i => Sv("12", 60_000_000 + (i * 10_000), Strands1[i % 4], "12", 60_500_000 + (i * 10_000), Strands2[i % 4])).ToList();
        var sarcoma = new ChromothripsisOptions { IsAmplificationProneSarcoma = true };

        Assert.Multiple(() =>
        {
            Assert.That(DetectChromothripsis(svs, Array.Empty<TotalCopyNumberSegment>()).Single().Confidence, Is.EqualTo(ChromothripsisConfidence.None));
            Assert.That(DetectChromothripsis(svs, Array.Empty<TotalCopyNumberSegment>(), sarcoma).Single().Confidence, Is.EqualTo(ChromothripsisConfidence.High));
            Assert.That(DetectChromothripsis(svs.Take(39).ToList(), Array.Empty<TotalCopyNumberSegment>(), sarcoma).Single().Confidence,
                Is.EqualTo(ChromothripsisConfidence.None));
        });
    }

    #endregion

    #region Canonical events, timing, LOH (Supplementary Note 1.7)

    [TestCase(1, 2, null, ChromothripsisTiming.WithoutPolyploidization)]
    [TestCase(3, 4, null, ChromothripsisTiming.AfterPolyploidization)]
    [TestCase(3, 4, 3.8, ChromothripsisTiming.AfterPolyploidization)]
    [TestCase(2, 4, 3.8, ChromothripsisTiming.BeforePolyploidization)]
    [TestCase(2, 4, 2.0, ChromothripsisTiming.NotDetermined)]
    [TestCase(4, 6, 3.8, ChromothripsisTiming.NotDetermined)] // even and ≥ 3: the two published rules disagree
    public void DetectChromothripsis_Timing(int low, int high, double? ploidy, ChromothripsisTiming expected)
    {
        int[] chr1 = Enumerable.Range(0, 10).Select(i => i % 2 == 0 ? high : low).ToArray();
        var region = DetectChromothripsis(TwoChromosomeEvent(), TwoChromosomeProfile(chr1), new ChromothripsisOptions { TumorPloidy = ploidy })[0];
        Assert.That((region.IsCanonical, region.Timing), Is.EqualTo((true, expected)));
    }

    [Test]
    public void DetectChromothripsis_FewerThanSixtyPercentOscillating_IsNotCanonical()
    {
        // 9 segments of the region, 5 oscillate (55.6 %).
        var region = DetectChromothripsis(TwoChromosomeEvent(), TwoChromosomeProfile(new[] { 2, 1, 2, 1, 2, 7, 5, 8, 9, 3 }))[0];
        Assert.That((region.LongestTwoStateOscillation, region.CopyNumberSegmentCount), Is.EqualTo((5, 9)));
        Assert.That((region.Confidence, region.IsCanonical), Is.EqualTo((ChromothripsisConfidence.Low, false)));
    }

    [Test]
    public void DetectChromothripsis_LohBlocks_AreCountedOnlyWithMinorCopyNumbers()
    {
        int[] cn = { 2, 1, 2, 1, 2, 1, 2, 1, 2, 3 };
        int?[] minor = { 1, 0, 1, 0, 1, 0, 1, 0, 1, 1 };
        var withMinor = Profile("1", Chr1Edges, cn, minor).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(DetectChromothripsis(TwoChromosomeEvent(), withMinor)[0].AlternatingLohBlocks, Is.EqualTo(9));
            Assert.That(DetectChromothripsis(TwoChromosomeEvent(), TwoChromosomeProfile())[0].AlternatingLohBlocks, Is.Null);
        });
    }

    // ShatterSeek README: adjacent segments of equal copy number must be merged. Splitting a segment must change nothing.
    [Test]
    public void DetectChromothripsis_SplitSegments_GiveTheSameResult()
    {
        var split = TwoChromosomeProfile().SelectMany(s => new[]
        {
            s with { End = s.Start + 1_000 }, s with { Start = s.Start + 1_001 }
        }).Reverse().ToList();
        var region = DetectChromothripsis(TwoChromosomeEvent(), split)[0];
        Assert.That((region.CopyNumberSegmentCount, region.LongestTwoStateOscillation), Is.EqualTo((9, 9)));
    }

    #endregion

    #region Invariants on random tumours

    // Region geometry against a brute-force transitive closure, and invariance to input order and to the order of the breakends.
    [Test]
    public void DetectChromothripsis_RandomTumours_MatchBruteForceClustersAndAreOrderInvariant()
    {
        var random = new Random(20130314);
        for (int round = 0; round < 60; round++)
        {
            string[] chromosomes = { "3", "8", "X" };
            char Strand() => random.Next(2) == 0 ? '+' : '-';
            var svs = Enumerable.Range(0, random.Next(2, 40)).Select(_ =>
            {
                string c = chromosomes[random.Next(3)];
                return Sv(c, random.Next(1, 3_000), Strand(), random.Next(4) == 0 ? chromosomes[random.Next(3)] : c, random.Next(1, 3_000), Strand());
            }).ToList();
            var segments = chromosomes.SelectMany(c => Enumerable.Range(0, 30)
                .Select(i => new TotalCopyNumberSegment(c, (i * 100) + 1, (i + 1) * 100, random.Next(1, 4)))).ToList();

            var regions = DetectChromothripsis(svs, segments);
            foreach (var region in regions)
            {
                Assert.That(region.InterleavedSvs, Is.EquivalentTo(BruteForceLargestClusters(svs, region.Chromosome)));
            }

            int[] order = Enumerable.Range(0, svs.Count).OrderBy(_ => random.Next()).ToArray();
            var shuffled = order.Select(i => svs[i]).Select(s => Sv(s.Chromosome2, s.Position2, s.Strand2, s.Chromosome1, s.Position1, s.Strand1)).ToList();
            var again = DetectChromothripsis(shuffled, Enumerable.Reverse(segments).ToList());
            Assert.That(again.Select(Summary), Is.EqualTo(regions.Select(Summary)));
            Assert.That(again.Select(r => r.InterleavedSvs.Select(i => order[i]).Order().ToArray()), Is.EqualTo(regions.Select(r => r.InterleavedSvs)));
        }

        static object Summary(ChromothripsisRegion r) => (r.Chromosome, r.Start, r.End, r.FragmentJoins, r.CopyNumberSegmentCount,
            r.LongestTwoStateOscillation, (r.FragmentJoinsPValue, r.ChromosomalEnrichmentPValue, r.ExponentialPValue, r.Confidence, r.Timing));
    }

    private static List<int> BruteForceLargestClusters(List<SomaticRearrangement> svs, string chromosome)
    {
        var spans = svs.Select((s, i) => (Low: Math.Min(s.Position1, s.Position2), High: Math.Max(s.Position1, s.Position2), Index: i))
            .Where(x => svs[x.Index].Chromosome1 == chromosome && svs[x.Index].Chromosome2 == chromosome).ToArray();
        int n = spans.Length;
        var linked = new bool[n, n];
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
            {
                var (a, b) = (spans[i], spans[j]);
                bool nested = (a.Low <= b.Low && a.High >= b.High) || (b.Low <= a.Low && b.High >= a.High);
                linked[i, j] = i == j || (!nested && Math.Max(a.Low, b.Low) - 1 <= Math.Min(a.High, b.High) + 1);
            }
        }

        for (int k = 0; k < n; k++)
        {
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                {
                    linked[i, j] |= linked[i, k] && linked[k, j];
                }
            }
        }

        int[] sizes = Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Count(j => linked[i, j])).ToArray();
        return Enumerable.Range(0, n).Where(i => sizes[i] == sizes.Max()).Select(i => spans[i].Index).ToList();
    }

    #endregion

    #region Input handling

    [Test]
    public void DetectChromothripsis_ChrPrefixAndReversedBreakends_GiveTheSameResult()
    {
        var reversed = TwoChromosomeEvent()
            .Select(s => Sv("chr" + s.Chromosome2, s.Position2, s.Strand2, "chr" + s.Chromosome1, s.Position1, s.Strand1)).ToList();
        var expected = DetectChromothripsis(TwoChromosomeEvent(), TwoChromosomeProfile());
        var actual = DetectChromothripsis(reversed, TwoChromosomeProfile());
        Assert.That(actual.Select(r => (r.Chromosome, r.Start, r.End, r.FragmentJoins, r.FragmentJoinsPValue, r.ExponentialPValue, r.Confidence)),
            Is.EqualTo(expected.Select(r => (r.Chromosome, r.Start, r.End, r.FragmentJoins, r.FragmentJoinsPValue, r.ExponentialPValue, r.Confidence))));
    }

    [TestCase('+', '-', FragmentJoinType.DeletionLike)]
    [TestCase('-', '+', FragmentJoinType.DuplicationLike)]
    [TestCase('+', '+', FragmentJoinType.HeadToHeadInversion)]
    [TestCase('-', '-', FragmentJoinType.TailToTailInversion)]
    public void ClassifyFragmentJoin_StrandTable(char s1, char s2, FragmentJoinType expected)
    {
        Assert.That(ClassifyFragmentJoin(Sv("8", 100, s1, "8", 900, s2)), Is.EqualTo(expected));
        Assert.That(ClassifyFragmentJoin(Sv("8", 900, s2, "8", 100, s1)), Is.EqualTo(expected), "the ends are ordered with their strands");
    }

    [Test]
    public void ClassifyFragmentJoin_BothBreakendsAtOneBase_IsDuplicationWhateverTheOrder()
    {
        Assert.That(ClassifyFragmentJoin(Sv("8", 100, '+', "8", 100, '-')), Is.EqualTo(FragmentJoinType.DuplicationLike));
        Assert.That(ClassifyFragmentJoin(Sv("8", 100, '-', "8", 100, '+')), Is.EqualTo(FragmentJoinType.DuplicationLike));
    }

    [Test]
    public void DetectChromothripsis_ChromosomeYAndEmptyInput()
    {
        var y = new[] { Sv("Y", 100, '+', "Y", 200, '-'), Sv("1", 100, '+', "Y", 200, '-') };
        Assert.That(DetectChromothripsis(y, Array.Empty<TotalCopyNumberSegment>()), Is.Empty, "chromosome Y is not analysed");
        Assert.That(DetectChromothripsis(Array.Empty<SomaticRearrangement>(), Array.Empty<TotalCopyNumberSegment>()), Is.Empty);
    }

    [Test]
    public void DetectChromothripsis_InvalidInput_Throws()
    {
        var none = Array.Empty<TotalCopyNumberSegment>();
        var noSv = Array.Empty<SomaticRearrangement>();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => DetectChromothripsis(null!, none));
            Assert.Throws<ArgumentNullException>(() => DetectChromothripsis(noSv, null!));
            Assert.Throws<ArgumentException>(() => DetectChromothripsis(new[] { Sv("1", 1, '*', "1", 5, '-') }, none));
            Assert.Throws<ArgumentException>(() => DetectChromothripsis(new[] { Sv(" ", 1, '+', "1", 5, '-') }, none));
            Assert.Throws<ArgumentException>(() => DetectChromothripsis(new[] { Sv("1", -1, '+', "1", 5, '-') }, none));
            Assert.Throws<ArgumentException>(() => DetectChromothripsis(noSv, new[] { new TotalCopyNumberSegment("1", 1, 100, 2), new TotalCopyNumberSegment("1", 50, 200, 3) }));
            Assert.Throws<ArgumentException>(() => DetectChromothripsis(noSv, new[] { new TotalCopyNumberSegment("1", 1, 100, -1) }));
            Assert.Throws<ArgumentException>(() => DetectChromothripsis(noSv, new[] { new TotalCopyNumberSegment("1", 1, 100, 2, 2) }));
            Assert.Throws<ArgumentOutOfRangeException>(() => DetectChromothripsis(noSv, none, new ChromothripsisOptions { FalseDiscoveryRate = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => DetectChromothripsis(noSv, none, new ChromothripsisOptions { TumorPloidy = double.NaN }));
        });
    }

    #endregion

    #region Chromoplexy (gGnome)

    // Closed chain 1-2-3-1 with breakends ~1 bp apart plus a 300 kb junction 100 kb away: gGnome chromoplexy() reports
    // 3 junctions, 3 major and 3 minor footprints, 1 other junction, frac.cp 0.75.
    private static List<SomaticRearrangement> ClosedChain() => new()
    {
        Sv("1", 50_000_000, '-', "2", 60_000_001, '+'), Sv("2", 60_000_000, '-', "3", 70_000_001, '+'),
        Sv("1", 50_000_001, '+', "3", 70_000_000, '-'), Sv("1", 50_100_000, '-', "1", 50_400_000, '+')
    };

    [Test]
    public void DetectChromoplexy_ClosedChain_MatchesGGnome()
    {
        var chain = DetectChromoplexy(ClosedChain()).Single();
        Assert.Multiple(() =>
        {
            Assert.That(chain.Junctions, Is.EqualTo(new[] { 0, 1, 2 }));
            Assert.That((chain.MajorFootprintCount, chain.MinorFootprintCount, chain.OtherJunctionCount, chain.ChromosomeCount), Is.EqualTo((3, 3, 1, 3)));
            Assert.That(chain.ChainFraction, Is.EqualTo(0.75));
        });
    }

    [Test]
    public void DetectChromoplexy_SameStrandBreakends_AreNotReciprocal()
    {
        var svs = ClosedChain().Select(s => s with { Strand1 = '+', Strand2 = '+' }).ToList();
        Assert.That(DetectChromoplexy(svs), Is.Empty);
    }

    [TestCase(9_999, 1)]
    [TestCase(10_000, 0)] // gGnome compares distance + 1e-9 with the threshold, so 10 kb itself is out
    public void DetectChromoplexy_BreakendDistanceThreshold(long distance, int chains)
    {
        var svs = new[]
        {
            Sv("1", 50_000_000, '-', "2", 60_000_000, '+'), Sv("2", 60_000_000 + distance, '-', "3", 70_000_000, '+'),
            Sv("3", 70_000_100, '-', "4", 80_000_000, '+')
        };
        Assert.That(DetectChromoplexy(svs), Has.Count.EqualTo(chains));
    }

    [Test]
    public void DetectChromoplexy_AmplifiedJunction_BreaksTheChain()
    {
        var svs = ClosedChain();
        svs[1] = svs[1] with { JunctionCopyNumber = 4 };
        Assert.That(DetectChromoplexy(svs), Is.Empty);
    }

    [Test]
    public void DetectChromoplexy_MinimumChromosomes()
    {
        var svs = new[]
        {
            Sv("1", 20_000_000, '-', "1", 60_000_000, '+'), Sv("1", 60_000_100, '-', "1", 120_000_000, '+'), Sv("1", 20_000_100, '+', "1", 120_000_100, '-')
        };
        Assert.That(DetectChromoplexy(svs), Has.Count.EqualTo(1));
        Assert.That(DetectChromoplexy(svs, new ChromoplexyOptions { MinChromosomes = 3 }), Is.Empty, "rule of Cortés-Ciriano et al. (2020)");
        Assert.Throws<ArgumentNullException>(() => DetectChromoplexy(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => DetectChromoplexy(svs, new ChromoplexyOptions { MinJunctions = 0 }));
    }

    #endregion
}
