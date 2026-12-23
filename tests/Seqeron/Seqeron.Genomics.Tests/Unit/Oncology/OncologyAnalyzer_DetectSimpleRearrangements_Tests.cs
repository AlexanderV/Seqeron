// ONCO-SV-001 — simple inversions, inverted duplications and translocations (gGnome simple).
// Evidence: docs/Evidence/ONCO-SV-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-SV-001.md
// Sources: Hadi et al. (2020) Cell 183:197-210 (methods: bioRxiv 836296v2); mskilab-org/gGnome @dc85a56 simple().
// The original program gives the same calls on these tables, except for reciprocal translocations, which follow the text.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_DetectSimpleRearrangements_Tests
{
    private static readonly TotalCopyNumberSegment[] Genome =
    {
        new("1", 1, 100_000_000, 2), new("2", 1, 100_000_000, 2), new("3", 1, 50_000_000, 2), new("3", 50_000_001, 100_000_000, 3)
    };

    private static SomaticRearrangement Sv(string c1, long p1, char s1, string c2, long p2, char s2, double cn = 1) => new(c1, p1, s1, c2, p2, s2, cn);

    private static SomaticRearrangement HeadToHead(long a, long b, double cn = 1) => Sv("1", a, '+', "1", b, '+', cn);

    private static SomaticRearrangement TailToTail(long a, long b, double cn = 1) => Sv("1", a, '-', "1", b, '-', cn);

    private static IReadOnlyList<SimpleRearrangement> Detect(params SomaticRearrangement[] svs) => DetectSimpleRearrangements(Genome, svs);

    [Test]
    public void DetectSimpleRearrangements_HeadToHeadFirst_IsInversion()
    {
        var inversion = Detect(TailToTail(20_000_001, 30_000_001, 2), HeadToHead(20_000_000, 30_000_000, 2)).Single();
        Assert.Multiple(() =>
        {
            Assert.That(inversion.Type, Is.EqualTo(SimpleRearrangementType.Inversion));
            Assert.That(inversion.Junctions, Is.EqualTo(new[] { 0, 1 }));
            Assert.That(inversion.JunctionCopyNumber, Is.EqualTo(2));
            Assert.That(inversion.FlankCopyNumber, Is.EqualTo(2));
        });
    }

    [Test]
    public void DetectSimpleRearrangements_TailToTailFirst_IsInvertedDuplication()
        => Assert.That(Detect(HeadToHead(25_000_000, 35_000_000), TailToTail(20_000_000, 30_000_000)).Single().Type,
            Is.EqualTo(SimpleRearrangementType.InvertedDuplication));

    [TestCase(30_000_000, 1, Description = "spans share one base")]
    [TestCase(30_000_001, 0, Description = "spans are only adjacent")]
    public void DetectSimpleRearrangements_InversionPair_MustOverlap(long secondStart, int expected)
        => Assert.That(Detect(HeadToHead(20_000_000, 30_000_000), TailToTail(secondStart, 40_000_000)), Has.Count.EqualTo(expected));

    [Test]
    public void DetectSimpleRearrangements_InversionPair_NeedsOppositeOrientationAndEqualCopyNumbers()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Detect(HeadToHead(20_000_000, 30_000_000), HeadToHead(20_000_100, 30_000_100)), Is.Empty, "same orientation");
            Assert.That(Detect(HeadToHead(20_000_000, 30_000_000, 1), TailToTail(20_000_001, 30_000_001, 2)), Is.Empty, "junction copy number");
            Assert.That(Detect(Sv("3", 45_000_000, '+', "3", 50_000_000, '+'), Sv("3", 45_000_001, '-', "3", 50_000_001, '-')), Is.Empty,
                "the second junction joins segments of 2 and 3 copies");
        });
    }

    [Test]
    public void DetectSimpleRearrangements_ThirdJunctionInTheRegion_NoInversion()
    {
        var pair = new[] { HeadToHead(20_000_000, 30_000_000), TailToTail(20_000_001, 30_000_001) };
        int InversionsWith(SomaticRearrangement sv) => Detect(pair[0], pair[1], sv).Count(e => e.Type == SimpleRearrangementType.Inversion);
        Assert.Multiple(() =>
        {
            Assert.That(InversionsWith(Sv("1", 25_000_000, '+', "1", 25_001_000, '-')), Is.Zero, "small deletion inside");
            Assert.That(InversionsWith(Sv("1", 10_000_000, '+', "1", 40_000_000, '-')), Is.Zero, "deletion around");
            Assert.That(InversionsWith(Sv("1", 30_000_001, '+', "2", 5, '-')), Is.Zero, "translocation at the last base");
            Assert.That(InversionsWith(Sv("1", 30_000_002, '+', "2", 5, '-')), Is.EqualTo(1), "translocation behind the last base");
        });
    }

    [Test]
    public void DetectSimpleRearrangements_BreakendOutsideTheProfile_NoInversion()
        => Assert.That(Detect(HeadToHead(20_000_000, 100_000_010), TailToTail(20_000_001, 100_000_011)), Is.Empty);

    [Test]
    public void DetectSimpleRearrangements_SingleTranslocation_IsReported()
    {
        var translocation = Detect(Sv("chr2", 30_000_000, '-', "chr1", 20_000_000, '+', 3)).Single();
        Assert.Multiple(() =>
        {
            Assert.That(translocation.Type, Is.EqualTo(SimpleRearrangementType.Translocation));
            Assert.That(translocation.Junctions, Is.EqualTo(new[] { 0 }));
            Assert.That(translocation.JunctionCopyNumber, Is.EqualTo(3));
            Assert.That(translocation.FlankCopyNumber, Is.Null);
        });
    }

    // Two breakends padded by 10 kb on both sides touch up to a distance of 20,001 bp.
    [TestCase(1, 1)]
    [TestCase(20_001, 1)]
    [TestCase(20_002, 0)]
    public void DetectSimpleRearrangements_ReciprocalTranslocation_IsOneEvent(long gap, int expected)
    {
        var events = Detect(Sv("1", 20_000_000, '+', "2", 30_000_000, '-', 1), Sv("1", 20_000_000 + gap, '-', "2", 30_000_000 - gap, '+', 2));
        Assert.That(events, Has.Count.EqualTo(expected));
        if (expected == 1)
        {
            Assert.That(events[0].Junctions, Is.EqualTo(new[] { 0, 1 }));
            Assert.That(events[0].JunctionCopyNumber, Is.EqualTo(2));
        }
    }

    [Test]
    public void DetectSimpleRearrangements_ChromosomesWithOtherTranslocations_NoTranslocation()
    {
        var first = Sv("1", 20_000_000, '+', "2", 30_000_000, '-');
        Assert.Multiple(() =>
        {
            Assert.That(Detect(first, Sv("1", 20_000_001, '+', "2", 29_999_999, '+')), Is.Empty, "not reciprocal: same side on chromosome 1");
            Assert.That(Detect(first, Sv("1", 20_000_001, '-', "3", 30_000_000, '+')), Is.Empty, "chain over three chromosomes");
            Assert.That(Detect(first, Sv("2", 90_000_000, '+', "3", 10_000_000, '-')), Is.Empty, "second translocation far away on chromosome 2");
        });
    }

    [TestCase(1_000_000, 0)]
    [TestCase(1_000_001, 1)]
    public void DetectSimpleRearrangements_OtherJunctionNearTranslocation_NoTranslocation(long distance, int expected)
    {
        var deletion = Sv("1", 10_000_000, '+', "1", 20_000_000 - distance, '-');
        Assert.That(Detect(Sv("1", 20_000_000, '+', "2", 30_000_000, '-'), deletion), Has.Count.EqualTo(expected));
    }

    [Test]
    public void DetectSimpleRearrangements_OtherJunctionNearOnePartner_DropsTheReciprocalPair()
    {
        // 990,010 bp and 1,000,010 bp from the two breakends on chromosome 1: only the second junction is within 1 Mb.
        var events = Detect(
            Sv("1", 20_010_000, '+', "2", 30_000_000, '-'), Sv("1", 20_000_000, '-', "2", 30_000_001, '+'), Sv("1", 10_000_000, '+', "1", 19_009_990, '-'));
        Assert.That(events, Is.Empty);
    }

    [Test]
    public void DetectSimpleRearrangements_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => DetectSimpleRearrangements(null!, Array.Empty<SomaticRearrangement>()));
            Assert.Throws<ArgumentNullException>(() => DetectSimpleRearrangements(Genome, null!));
            Assert.Throws<ArgumentException>(() => Detect(new SomaticRearrangement("1", 1, '+', "1", 5, '-')), "no junction copy number");
            Assert.Throws<ArgumentOutOfRangeException>(() => DetectSimpleRearrangements(
                Genome, Array.Empty<SomaticRearrangement>(), new SimpleRearrangementOptions { TranslocationPaddingBp = -1 }));
            Assert.That(DetectSimpleRearrangements(Genome, Array.Empty<SomaticRearrangement>()), Is.Empty);
        });
    }
}
