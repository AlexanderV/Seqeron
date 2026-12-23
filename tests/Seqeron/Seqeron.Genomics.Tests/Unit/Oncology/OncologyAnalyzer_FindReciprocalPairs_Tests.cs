// ONCO-SV-001 — reciprocal pairs rDup, rDel, rDelDup (gGnome qrp).
// Evidence: docs/Evidence/ONCO-SV-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-SV-001.md
// Sources: Setton et al. (2023) Nature 621:129-137 (Methods, "Analysis of gap segment topology"); mskilab-org/gGnome @dc85a56 qrp().
// Every expected class is the output of the original qrp() on the same table, except where a test says otherwise.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_FindReciprocalPairs_Tests
{
    private const int S = 20_000_000, T = 30_000_000;

    private static SomaticRearrangement Sv(string c1, long p1, char s1, string c2, long p2, char s2) => new(c1, p1, s1, c2, p2, s2);

    private static SomaticRearrangement Intra(long p1, char s1, long p2, char s2) => Sv("1", p1, s1, "1", p2, s2);

    /// <summary>A reciprocal translocation; an offset ≥ 0 gives a gained gap segment, a negative one a lost gap segment.</summary>
    private static SomaticRearrangement[] Translocation(int offset1, int offset2) =>
    [
        Sv("1", offset1 >= 0 ? S + offset1 : S, '+', "2", offset2 >= 0 ? T : T - offset2, '-'),
        Sv("1", offset1 >= 0 ? S : S - offset1, '-', "2", offset2 >= 0 ? T + offset2 : T, '+')
    ];

    /// <summary>An unrelated pair elsewhere, called in every mode.</summary>
    private static readonly SomaticRearrangement[] Other = [Sv("3", 10_000_000, '+', "1", 50_000_000, '-'), Sv("3", 10_000_001, '-', "1", 50_000_001, '+')];

    private static string Find(BreakendPairing pairing, params SomaticRearrangement[] svs)
        => string.Join("; ", FindReciprocalPairs(svs, new ReciprocalPairOptions { Pairing = pairing })
            .Select(p => $"{p.Type.ToString().Replace("Reciprocal", "r")} {string.Join(' ', p.Junctions)}"));

    private static void AssertAllModes(string expected, params SomaticRearrangement[] svs)
        => Assert.Multiple(() =>
        {
            foreach (var pairing in Enum.GetValues<BreakendPairing>())
            {
                Assert.That(Find(pairing, svs), Is.EqualTo(expected), $"{pairing}");
            }
        });

    [TestCase(9_999, 4_999, "rDuplication 0 1")]
    [TestCase(-10_000, -1, "rDeletion 0 1")]
    [TestCase(9_999, -101, "rDeletionDuplication 0 1")]
    [TestCase(-1, -1, "rDeletion 0 1", Description = "exact: both breakends at one breakpoint")]
    [TestCase(0, 0, "rDuplication 0 1", Description = "one shared base")]
    [TestCase(1_000_000, 50, "rDuplication 0 1")]
    [TestCase(1_000_001, 50, "")]
    [TestCase(-1_000_000, -50, "rDeletion 0 1")]
    [TestCase(-1_000_001, -50, "")]
    public void FindReciprocalPairs_Translocation_ClassAndGapLimit(int offset1, int offset2, string expected)
        => AssertAllModes(expected, Translocation(offset1, offset2));

    [Test]
    public void FindReciprocalPairs_GapSegments_PositionsPolarityAndLength()
    {
        var pair = FindReciprocalPairs(Translocation(9_999, -101)).Single();
        Assert.Multiple(() =>
        {
            Assert.That(pair.Gaps, Is.EqualTo(new[] { new GapSegment("1", S, S + 9_999, true), new GapSegment("2", T, T + 101, false) }));
            Assert.That(pair.Gaps.Select(g => g.Length), Is.EqualTo(new[] { 10_000, 100 }), "gained: both ends included; lost: bases between");
            Assert.That(FindReciprocalPairs(Translocation(-1, -1)).Single().Gaps.Select(g => g.Length), Is.All.Zero);
        });
    }

    [Test]
    public void FindReciprocalPairs_LargeInversion_IsReciprocalDeletion()
        => AssertAllModes("rDeletion 0 1", Intra(S, '+', T, '+'), Intra(S + 1, '-', T + 1, '-'));

    [Test]
    public void FindReciprocalPairs_LinkedThirdJunctionOrChain_NotAPair()
    {
        AssertAllModes("rDeletionDuplication 3 4", [.. Translocation(9_999, 4_999), Sv("1", S + 9_000, '-', "3", 40_000_000, '+'), .. Other]);
        AssertAllModes("", Sv("1", S + 5_000, '+', "2", T, '-'), Sv("2", T + 5_000, '+', "3", 40_000_000, '-'), Sv("3", 40_005_000, '+', "1", S, '-'));
    }

    [Test]
    public void FindReciprocalPairs_UnrelatedBreakendFurtherAway_OnlyLooseLinksIt()
    {
        SomaticRearrangement[] svs = [.. Translocation(9_999, 4_999), Sv("1", S - 20_000, '+', "3", 40_000_000, '+'), .. Other];
        Assert.Multiple(() =>
        {
            Assert.That(Find(BreakendPairing.Strict, svs), Is.EqualTo("rDuplication 0 1; rDeletionDuplication 3 4"));
            Assert.That(Find(BreakendPairing.OneToOne, svs), Is.EqualTo("rDuplication 0 1; rDeletionDuplication 3 4"));
            Assert.That(Find(BreakendPairing.Loose, svs), Is.EqualTo("rDeletionDuplication 3 4"));
        });
    }

    [Test]
    public void FindReciprocalPairs_NearerBreakendOfSameOrientation_ExcludesInStrictMode()
    {
        SomaticRearrangement[] svs = [.. Translocation(9_999, 4_999), Sv("1", S - 400, '-', "3", 40_000_000, '+'), .. Other];
        Assert.Multiple(() =>
        {
            Assert.That(Find(BreakendPairing.Strict, svs), Is.EqualTo("rDeletionDuplication 3 4"));
            Assert.That(Find(BreakendPairing.OneToOne, svs), Is.EqualTo("rDuplication 0 1; rDeletionDuplication 3 4"));
        });
    }

    [Test]
    public void FindReciprocalPairs_StrictMode_DoesNotDependOnOtherPairs()
    {
        SomaticRearrangement[] svs = [Intra(S, '-', S + 400_000, '+'), Intra(S + 100_000, '-', S + 500_000, '+')];
        Assert.Multiple(() =>
        {
            Assert.That(Find(BreakendPairing.OneToOne, svs), Is.EqualTo("rDuplication 0 1"));
            // Declared difference: without any strict link in the genome the program uses all links and reports this pair.
            Assert.That(Find(BreakendPairing.Strict, svs), Is.Empty);
            // With another pair the program gives the same as here.
            Assert.That(Find(BreakendPairing.Strict, [.. svs, .. Other]), Is.EqualTo("rDeletionDuplication 2 3"));
        });
    }

    [TestCase(100_000, "")]
    [TestCase(100_001, "rDeletionDuplication 0 1")]
    public void FindReciprocalPairs_DeletionUpTo100Kb_Ignored(int span, string expected)
        => AssertAllModes(expected, Intra(S, '+', S + span, '-'), Intra(S + 10, '-', S + span + 1_000, '+'));

    [TestCase(99_999, "")]
    [TestCase(100_000, "rDeletionDuplication 0 1")]
    public void FindReciprocalPairs_LoneInversionBelow100Kb_Ignored(int width, string expected)
        => AssertAllModes(expected, Intra(S, '+', S + width - 1, '+'), Intra(S - 10, '-', S + width + 9, '-'));

    [Test]
    public void FindReciprocalPairs_DuplicationAroundADuplication_Ignored()
        => AssertAllModes("", Intra(S, '-', S + 500_000, '+'), Intra(S + 100_000, '-', S + 400_000, '+'));

    [Test]
    public void FindReciprocalPairs_DuplicationAroundADeletion_IsAPair()
        // Declared difference: the program means to drop duplications around duplications, but drops this one too.
        // By the paper it is an rDup: two gap segments with + polarity.
        => AssertAllModes("rDuplication 0 1", Intra(S, '+', S + 300_000, '-'), Intra(S - 1_000, '-', S + 301_000, '+'));

    [Test]
    public void FindReciprocalPairs_LooseMode_ThreeGapSegments()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Find(BreakendPairing.Loose, Intra(S, '-', S + 350_000, '-'), Intra(S + 300_000, '+', S + 900_000, '+')),
                Is.EqualTo("rDeletionDuplication 0 1"), "one of three is lost");
            Assert.That(Find(BreakendPairing.Loose, Intra(S, '+', S + 350_000, '+'), Intra(S + 300_000, '-', S + 900_000, '-')), Is.Empty, "two of three are lost");
            Assert.That(Find(BreakendPairing.OneToOne, Intra(S, '-', S + 350_000, '-'), Intra(S + 300_000, '+', S + 900_000, '+')), Is.Empty);
        });
    }

    [Test]
    public void FindReciprocalPairs_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(FindReciprocalPairs([]), Is.Empty);
            Assert.Throws<ArgumentNullException>(() => FindReciprocalPairs(null!));
            Assert.Throws<ArgumentException>(() => FindReciprocalPairs([Sv("1", 5, 'x', "2", 5, '-')]));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindReciprocalPairs([], new() { MaxGapBp = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindReciprocalPairs([], new() { MaxIgnoredSpanBp = -1 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindReciprocalPairs([], new() { Pairing = (BreakendPairing)9 }));
        });
    }
}
