// ONCO-SV-001 — simple deletions and rigma, simple duplications and pyrgo (gGnome del, dup).
// Evidence: docs/Evidence/ONCO-SV-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-SV-001.md
// Sources: Hadi et al. (2020) Cell 183:197-210 (methods: bioRxiv 836296v2); mskilab-org/gGnome @dc85a56; mskilab-org/fishHook @c9c8587.
// Every expected value is the output of the original del() / dup() on the same table, except where a test says otherwise.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture(false)]
[TestFixture(true)]
public class OncologyAnalyzer_ClassifyJunctionClusters_Tests(bool duplications)
{
    private const int Mb = 1_000_000;

    private static TotalCopyNumberSegment[] Genome(int first = 2, int others = 2)
        => [new("1", 1, 60 * Mb, first), new("2", 1, 60 * Mb, others), new("3", 1, 60 * Mb, others)];

    private static SomaticRearrangement Join(bool duplication, string chromosome, long start, long end, double copies)
        => new(chromosome, start, duplication ? '-' : '+', chromosome, end, duplication ? '+' : '-', copies);

    private SomaticRearrangement Same(int chromosome, long start, long end, double copies = 1) => Join(duplications, $"{chromosome}", start, end, copies);

    private SomaticRearrangement Opposite(int chromosome, long start, long end) => Join(!duplications, $"{chromosome}", start, end, 1);

    private static SomaticRearrangement Inversion(long start, long end) => new("1", start, '+', "1", end, '+', 1);

    private SomaticRearrangement[] Tower(double copies = 1) =>
    [
        Same(1, 20 * Mb, 20_500_000, copies), Same(1, 20_100_000, 20_600_000, copies),
        Same(1, 20_200_000, 20_300_000, copies), Same(1, 20_250_000, 20_900_000, copies)
    ];

    private JunctionClusterCalls Classify(params SomaticRearrangement[] svs) => ClassifyOn(Genome(), null, svs);

    private JunctionClusterCalls ClassifyOn(TotalCopyNumberSegment[] genome, JunctionClusterOptions? options, params SomaticRearrangement[] svs)
        => duplications ? ClassifyDuplications(genome, svs, options) : ClassifyDeletions(genome, svs, options);

    private static string Describe(JunctionClusterCalls calls)
        => $"simple {string.Join(' ', calls.SimpleEvents)}; clusters " + string.Join(" | ", calls.Clusters.Select(c => string.Join(' ', c.Junctions)));

    [Test]
    public void Classify_OverlappingJunctions_ClusterAndIsolatedEvents()
    {
        var calls = Classify([.. Tower(), Same(2, 30 * Mb, 30_200_000), Same(3, 40 * Mb, 40_000_500)]);
        var cluster = calls.Clusters.Single();
        Assert.Multiple(() =>
        {
            Assert.That(calls.SimpleEvents, Is.EqualTo(new[] { 4, 5 }));
            Assert.That(cluster.Junctions, Is.EqualTo(new[] { 0, 1, 2, 3 }));
            Assert.That((cluster.Chromosome, cluster.Start, cluster.End), Is.EqualTo(("1", 20_000_000L, 20_900_000L)));
            Assert.That((cluster.Depth, cluster.MinCopyNumber, cluster.MaxCopyNumber), Is.EqualTo((4, 2, 2)));
        });
    }

    [Test]
    public void Classify_EnrichedWindows_EqualFishHook()
    {
        var windows = Classify([.. Tower(), Same(2, 30 * Mb, 30_200_000), Same(3, 40 * Mb, 40_000_500)]).EnrichedWindows;
        Assert.Multiple(() =>
        {
            Assert.That(windows.Select(w => (w.Chromosome, w.Start, w.End, w.Count)), Is.EqualTo(new[]
            {
                ("1", 20_000_001L, 21_000_000L, 4), ("1", 19_500_001L, 20_500_000L, 4), ("1", 20_500_001L, 21_500_000L, 2)
            }));
            Assert.That(windows.Select(w => w.ExpectedCount), Is.All.EqualTo(14.0 / 360).Within(1e-9), "no covariate: 14 counts in 360 windows");
            Assert.That(windows.Select(w => w.PValue), Is.EqualTo(new[] { 8.4e-8, 6.8e-8, 6.5e-4 }).Within(1e-12));
            Assert.That(windows.Select(w => w.FalseDiscoveryRate), Is.EqualTo(new[] { 1.5e-5, 1.5e-5, 0.078 }).Within(1e-12));
        });
    }

    [Test]
    public void Classify_JunctionCopyNumberAbovePloidy_NotCalled()
        => Assert.That(Describe(Classify([.. Tower(3), Same(2, 30 * Mb, 30_200_000, 2), Same(3, 40 * Mb, 40_000_500, 3)])),
            Is.EqualTo("simple 4; clusters "));

    [Test]
    public void Classify_JunctionsUnderAnInversion_LeaveTheCluster()
        => Assert.That(Describe(Classify([.. Tower(), Same(2, 30 * Mb, 30_200_000), Inversion(20_550_000, 20_560_000)])),
            Is.EqualTo("simple 4; clusters 0 2"));

    [TestCase(10_000, "simple ; clusters 0 1 2 3", Description = "the inner junction of the opposite kind is ignored")]
    [TestCase(10_001, "simple ; clusters ", Description = "all four overlap it")]
    public void Classify_OppositeKind_CountsAbove10Kb(int span, string expected)
        => Assert.That(Describe(Classify([.. Tower(), Opposite(1, 20_260_000, 20_260_000 + span)])), Is.EqualTo(expected));

    [TestCase(20_100_000, "simple 2; clusters 0 1")]
    [TestCase(20_100_001, "simple 2; clusters ", Description = "side by side: an enriched window, but no base with two junctions")]
    public void Classify_Cluster_NeedsTwoJunctionsOverOneBase(long secondStart, string expected)
        => Assert.That(Describe(Classify(Same(1, 20 * Mb, 20_100_000), Same(1, secondStart, 20_200_000), Same(2, 30 * Mb, 30_200_000))),
            Is.EqualTo(expected));

    [TestCase(2_000_001, "simple ; clusters 0 1 2 3")]
    [TestCase(2_000_002, "simple ; clusters 0 1 | 2 3")]
    public void Classify_Clusters_MergeWhenTheirWindowsTouch(long gap, string expected)
        => Assert.That(Describe(Classify(
                Same(1, 20 * Mb, 20_100_000), Same(1, 20_050_000, 20_200_000),
                Same(1, 20_200_000 + gap, 20_300_000 + gap), Same(1, 20_250_000 + gap, 20_400_000 + gap))),
            Is.EqualTo(expected));

    [TestCase(9_999, "simple 0 1 2; clusters ")]
    [TestCase(10_000, "simple 2; clusters 0 1")]
    [TestCase(10_000_000, "simple 2; clusters 0 1")]
    [TestCase(10_000_001, "simple 0 1 2; clusters ")]
    public void Classify_Cluster_SpanFrom10KbTo10Mb(long span, string expected)
        => Assert.That(Describe(Classify(Same(1, 20 * Mb, (20 * Mb) + span), Same(1, 20_000_005, 20_020_005), Same(2, 30 * Mb, 30_200_000))),
            Is.EqualTo(expected));

    [TestCase(1_000_000, "simple 3; clusters ")]
    [TestCase(1_000_001, "simple 0 2 3; clusters ")]
    public void Classify_SimpleEvent_1MbFromOtherJunctions(long distance, string expected)
        => Assert.That(Describe(Classify(
                Same(1, 20 * Mb, 20_100_000), Inversion(20_100_000 + distance, 30 * Mb), Same(2, 20 * Mb, 20_020_000), Same(3, 3 * Mb, 3_000_100),
                new SomaticRearrangement("2", 20_020_000 + distance, '+', "3", 50 * Mb, '+', 1))),
            Is.EqualTo(expected));

    [Test]
    public void Classify_SegmentCopyLimit_OnlyForDeletions()
    {
        // Mean copy number 14/3 and 13/3, ploidy 5 in both: 10 copies are the limit for a deletion, 11 are too many.
        SomaticRearrangement[] svs = [Same(1, 20 * Mb, 20_100_000), Same(2, 30 * Mb, 30_200_000)];
        Assert.Multiple(() =>
        {
            Assert.That(ClassifyOn(Genome(10, 2), null, svs).SimpleEvents, Is.EqualTo(new[] { 0, 1 }));
            Assert.That(ClassifyOn(Genome(11, 1), null, svs).SimpleEvents, Is.EqualTo(duplications ? [0, 1] : new[] { 1 }));
        });
    }

    [Test]
    public void Classify_OnlyShortEvent_IsSimple()
        // The program stops before this step when no junction has 10 kb to 10 Mb; the paper calls every remaining isolated one simple.
        => Assert.That(Describe(Classify(Same(3, 40 * Mb, 40_000_500))), Is.EqualTo("simple 0; clusters "));

    [Test]
    public void Classify_Options_ChangeTheRules()
    {
        SomaticRearrangement[] svs = [.. Tower(), Same(2, 30 * Mb, 30_200_000)];
        Assert.Multiple(() =>
        {
            Assert.That(ClassifyOn(Genome(), new() { MinDepth = 5 }, svs).Clusters, Is.Empty);
            Assert.That(ClassifyOn(Genome(), new() { MaxFalseDiscoveryRate = 0 }, svs).Clusters, Is.Empty);
            Assert.That(ClassifyOn(Genome(), new() { MaxJunctionCopyRatio = 0.4 }, svs).SimpleEvents, Is.Empty);
            Assert.That(ClassifyOn(Genome(), new() { ChromosomeLengths = new Dictionary<string, long> { ["chr4"] = 60 * Mb } }, svs).EnrichedWindows[0].ExpectedCount,
                Is.EqualTo(ClassifyOn(Genome(), null, svs).EnrichedWindows[0].ExpectedCount * 3 / 4).Within(1e-9), "a fourth chromosome of the same length");
        });
    }

    [Test]
    public void Classify_NoJunctionsOrSegments_Empty()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Describe(Classify()), Is.EqualTo("simple ; clusters "));
            Assert.That(Describe(ClassifyOn([], null, Same(1, 5, 500))), Is.EqualTo("simple ; clusters "));
        });
    }

    [Test]
    public void Classify_InvalidInput_Throws()
    {
        var noCopies = new SomaticRearrangement("1", 5, '+', "1", 500, '-');
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => ClassifyOn(null!, null));
            Assert.Throws<ArgumentNullException>(() => ClassifyOn(Genome(), null, null!));
            Assert.Throws<ArgumentException>(() => Classify(noCopies));
            Assert.Throws<ArgumentException>(() => ClassifyOn([.. Genome(), new("1", 5, 10, 2)], null));
            foreach (var options in new JunctionClusterOptions[]
                     {
                         new() { MaxFalseDiscoveryRate = double.NaN }, new() { WindowBp = 1 }, new() { MinDepth = 0 }, new() { MinSpanBp = -1 },
                         new() { MaxSpanBp = 5 }, new() { MaxSegmentCopyRatio = -1 }, new() { MaxJunctionCopyRatio = double.NaN },
                         new() { MaxIgnoredOtherSpanBp = -1 }, new() { ChromosomeLengths = new Dictionary<string, long> { ["1"] = 0 } }
                     })
            {
                Assert.Throws<ArgumentOutOfRangeException>(() => ClassifyOn(Genome(), options));
            }
        });
    }
}
