using System.Reflection;
using static Seqeron.Genomics.Annotation.SpliceSitePredictor;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// SPLICE-PREDICT-001 / SPLICE-DONOR-001 / SPLICE-ACCEPTOR-001 (B11 F63, A9): U12-vs-U2 log-likelihood-ratio typing
/// trained from the IAOD human intron collection (Moyer et al. 2020, NAR 48:7066, CC-BY). Expected bits are locked
/// to the independent numpy oracle (docs/Evidence/SPLICE-PREDICT-001/u12_oracle.py, max |bits diff| 7e-15 on 700 cases).
/// </summary>
[TestFixture]
public class SpliceSitePredictor_U12Typing_Tests
{
    private const double Tol = 1e-9;

    private static string C(int n) => new('C', n);
    private static string G(int n) => new('G', n);

    // Planted introns: 30 nt exon, 12-nt donor window, filler, UUCCUUAAC branch site, 12 nt, terminus, 30 nt exon.
    private static readonly string AtAc = C(30) + "AUAUCCUUUUGA" + G(20) + "UUCCUUAAC" + G(12) + "AC" + C(30);
    private static readonly string GtAg = C(30) + "GUAUCCUUUUGA" + G(20) + "UUCCUUAAC" + G(12) + "AG" + C(30);

    private static IntronType? TypeOf(IEnumerable<Intron> introns, int start, int end)
    {
        var hit = introns.Where(i => i.Start == start && i.End == end).ToList();
        return hit.Count == 0 ? null : hit.Single().Type;
    }

    private static IntronType? TypeAt(string seq, int start, double minScore = 0.5) =>
        TypeOf(PredictIntrons(seq, 30, 100000, minScore), start, seq.Length - 31);

    private static IntronType? TypeAt(string seq, int start, U12TypingThresholds th) =>
        TypeOf(PredictIntrons(seq, 30, 100000, 0.5, th), start, seq.Length - 31);

    #region Exact log-odds (oracle-locked)

    [TestCase("GTATCCTTTTGA", 15.084069960696798)]
    [TestCase("ATATCCTTTTGA", 21.598580603723185)]
    [TestCase("ATATCGTTTTGA", 10.87116583280065)]   // +6 C->G
    [TestCase("GTATCCATTTGA", 8.774096725329906)]   // +7 T->A
    [TestCase("GTATGGTTTTGA", -9.780570571772573)]  // two consensus positions broken
    [TestCase("gtatccttttga", 15.084069960696798)]  // case-insensitive
    [TestCase("GUAUCCUUUUGA", 15.084069960696798)]  // RNA alphabet
    public void U12DonorLogOdds_MatchesOracle(string window, double expectedBits) =>
        Assert.That(U12DonorLogOdds(window), Is.EqualTo(expectedBits).Within(Tol));

    [TestCase("TTCCTTAACGGGGGGG", 12.91965171387989)]                       // 16 nt: shortest window, placement d = 8
    [TestCase("CCCCCCCCCCTTCCTTAACGGGGGGGGGGGGAG", 12.91965171387989)]      // consensus, d = 15
    [TestCase("CCCCCCCCCCTTCCATAACGGGGGGGGGGGGAG", 7.158884739188345)]      // UUCCAUAAC: one mismatch
    public void U12BranchLogOdds_MatchesOracle(string window, double expectedBits) =>
        Assert.That(U12BranchLogOdds(window), Is.EqualTo(expectedBits).Within(Tol));

    [Test]
    public void U12LogOdds_InvalidWindows_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => U12DonorLogOdds(null!));
            Assert.Throws<ArgumentException>(() => U12DonorLogOdds("GTATCCTTTTG"));
            Assert.Throws<ArgumentException>(() => U12DonorLogOdds("GTATCCTTTTGAA"));
            Assert.Throws<ArgumentException>(() => U12DonorLogOdds("GTATCCTTTNGA"));
            Assert.Throws<ArgumentNullException>(() => U12BranchLogOdds(null!));
            Assert.Throws<ArgumentException>(() => U12BranchLogOdds("TTCCTTAACGGGGGG"));
            Assert.Throws<ArgumentException>(() => U12BranchLogOdds("TTCCTTAACGGGGGGN"));
        });
    }

    [Test]
    public void U12BranchLogOdds_OnlyLast29NucleotidesAreExamined()
    {
        string tail = "CCCCCCCCCCTTCCTTAACGGGGGGGGGGGGAG"; // 33 nt
        Assert.That(U12BranchLogOdds("NNNNNNNNNN" + tail), Is.EqualTo(U12BranchLogOdds(tail)),
            "placements start at most 28 nt before the last nucleotide; a leading N is never read");
    }

    [Test]
    public void U12SiteScore_IsLogisticOfBits()
    {
        Assert.Multiple(() =>
        {
            Assert.That(U12SiteScore(0), Is.EqualTo(0.5));
            Assert.That(U12SiteScore(1), Is.EqualTo(2.0 / 3.0).Within(1e-15));
            Assert.That(U12SiteScore(-1), Is.EqualTo(1.0 / 3.0).Within(1e-15));
            Assert.That(U12SiteScore(double.PositiveInfinity), Is.EqualTo(1.0));
            Assert.That(U12SiteScore(double.NegativeInfinity), Is.EqualTo(0.0));
        });
    }

    #endregion

    #region Thresholds

    [Test]
    public void Default_ThresholdsAreTheCrossValidationOperatingPoint()
    {
        var d = U12TypingThresholds.Default;
        Assert.Multiple(() =>
        {
            Assert.That(d.DonorBits, Is.EqualTo(7.0), "max sensitivity at <= 3 U2 false positives of 30,000 (5-fold CV)");
            Assert.That(d.BranchBits, Is.EqualTo(0.75));
            Assert.That(d.RequireCompatibleTermini, Is.True);
        });
    }

    [Test]
    public void FromSiteScore_MapsPosteriorToBits()
    {
        Assert.Multiple(() =>
        {
            Assert.That(U12TypingThresholds.FromSiteScore(0.5).DonorBits, Is.EqualTo(0.0).Within(1e-15));
            Assert.That(U12TypingThresholds.FromSiteScore(0.75).BranchBits, Is.EqualTo(Math.Log2(3.0)).Within(1e-15));
            Assert.That(U12TypingThresholds.FromSiteScore(0.0).DonorBits, Is.EqualTo(double.NegativeInfinity));
            Assert.That(U12TypingThresholds.FromSiteScore(1.0).DonorBits, Is.EqualTo(double.PositiveInfinity));
            Assert.Throws<ArgumentOutOfRangeException>(() => U12TypingThresholds.FromSiteScore(double.NaN));
        });
    }

    #endregion

    #region Typing

    [Test]
    public void PredictIntrons_PlantedAtAcIntron_IsU12()
    {
        Assert.That(TypeAt(AtAc, 30), Is.EqualTo(IntronType.U12));
        var i = PredictIntrons(AtAc, 30, 100000, 0.5).Single(x => x.Type == IntronType.U12);
        Assert.Multiple(() =>
        {
            Assert.That(i.DonorSite.Type, Is.EqualTo(SpliceSiteType.U12Donor));
            Assert.That(i.AcceptorSite.Type, Is.EqualTo(SpliceSiteType.U12Acceptor));
            Assert.That(i.DonorSite.Score, Is.EqualTo(U12SiteScore(21.598580603723185)).Within(Tol));
            Assert.That(i.AcceptorSite.Score, Is.EqualTo(U12SiteScore(12.91965171387989)).Within(Tol));
            Assert.That(i.Score, Is.EqualTo((i.DonorSite.Score + i.AcceptorSite.Score) / 2).Within(1e-15));
        });
    }

    [Test]
    public void PredictIntrons_PlantedGtAgIntron_IsU12_AndTakesPrecedenceOverU2()
    {
        Assert.That(TypeAt(GtAg, 30), Is.EqualTo(IntronType.U12));
        Assert.That(PredictIntrons(GtAg, 30, 100000, 0.5).Count(x => x.Start == 30 && x.End == GtAg.Length - 31), Is.EqualTo(1),
            "one intron per (Start, End)");
    }

    [Test]
    public void PredictIntrons_U2LikeGtAgIntron_IsNotU12()
    {
        string u2 = C(30) + "GUAAGUAUGC" + new string('A', 50) + "UUUUUUUUUUUUCUCCCAG" + C(30);
        Assert.That(PredictIntrons(u2, 30, 100000, 0.3).Any(i => i.Type == IntronType.U12), Is.False);
    }

    [Test]
    public void PredictIntrons_HbbAnnotatedU2Introns_AreNotTypedU12()
    {
        // The two annotated HBB introns (ENST00000335295) are U2: their (Start, End) pairs are never typed U12.
        // (Other donor/acceptor pairs inside IVS2 can be U12-like candidates: a raw sequence scan has a
        // decoy false-positive rate, measured in docs/Evidence/SPLICE-PREDICT-001-Evidence.md.)
        string hbb = (string)typeof(SpliceSitePredictor_PredictionReview_Tests)
            .GetField("Hbb", BindingFlags.NonPublic | BindingFlags.Static)!.GetRawConstantValue()!;
        var introns = PredictIntrons(hbb, 30, 100000, 0.5).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(introns.Single(i => i.Start == 142 && i.End == 271).Type, Is.EqualTo(IntronType.U2));
            Assert.That(introns.Single(i => i.Start == 495 && i.End == 1344).Type, Is.EqualTo(IntronType.U2));
        });
    }

    [Test]
    public void Thresholds_EqualToTheBits_AreNotU12_AndJustBelowAre()
    {
        string donorWindow = "GTATCCTTTTGA";
        double donorBits = U12DonorLogOdds(donorWindow);
        double branchBits = U12BranchLogOdds("TTCCTTAAC" + G(12) + "AG");
        Assert.Multiple(() =>
        {
            Assert.That(TypeAt(GtAg, 30, new U12TypingThresholds(donorBits, branchBits - 1)), Is.EqualTo(IntronType.U2),
                "donor bits == DonorBits is not U12 (strict >)");
            Assert.That(TypeAt(GtAg, 30, new U12TypingThresholds(donorBits - 1, branchBits)), Is.EqualTo(IntronType.U2),
                "branch bits == BranchBits is not U12 (strict >)");
            Assert.That(TypeAt(GtAg, 30, new U12TypingThresholds(Math.BitDecrement(donorBits), Math.BitDecrement(branchBits))),
                Is.EqualTo(IntronType.U12), "just below both thresholds is U12");
        });
    }

    [Test]
    public void Thresholds_AuAcIntron_NoU2Reading_VanishesAboveItsBits()
    {
        double donorBits = U12DonorLogOdds("ATATCCTTTTGA");
        Assert.Multiple(() =>
        {
            Assert.That(TypeAt(AtAc, 30, new U12TypingThresholds(donorBits, 0)), Is.Null, "AU-AC cannot be typed U2: no call at equality");
            Assert.That(TypeAt(AtAc, 30, new U12TypingThresholds(donorBits - 0.001, 0)), Is.EqualTo(IntronType.U12));
        });
    }

    [Test]
    public void RequireCompatibleTermini_OffAcceptsAuAgPair()
    {
        // AU donor with an AG terminus (Dietrich et al. 1997 allow only AU-AC / GU-AG): typed U12 only when the rule is off.
        string auAg = C(30) + "AUAUCCUUUUGA" + G(20) + "UUCCUUAAC" + G(12) + "AG" + C(30);
        var def = U12TypingThresholds.Default;
        Assert.Multiple(() =>
        {
            Assert.That(TypeAt(auAg, 30, def), Is.Null);
            Assert.That(TypeAt(auAg, 30, def with { RequireCompatibleTermini = false }), Is.EqualTo(IntronType.U12));
        });
    }

    [Test]
    public void LegacyOverload_ZeroAcceptsAnyU12Reading_OneAcceptsNone()
    {
        Assert.Multiple(() =>
        {
            Assert.That(PredictIntrons(AtAc, 30, 100000, 0.5, 0.0).Any(i => i.Type == IntronType.U12), Is.True);
            Assert.That(PredictIntrons(AtAc, 30, 100000, 0.5, 1.0), Is.Empty);
            Assert.That(PredictIntrons(AtAc, 30, 100000, 0.5).Select(i => (i.Start, i.End, i.Type)),
                Is.EqualTo(PredictIntrons(AtAc, 30, 100000, 0.5, U12TypingThresholds.Default).Select(i => (i.Start, i.End, i.Type))));
        });
    }

    [Test]
    public void GeneStructureAndAlternativeSplicing_UseTheDefaultRule()
    {
        // 40-nt extra exon context around the planted U12 intron: the greedy selection takes the U12 intron.
        string seq = C(40) + AtAc + C(40);
        var gs = PredictGeneStructure(seq, minExonLength: 30, minIntronLength: 40, minScore: 0.5);
        Assert.That(gs.Introns.Any(i => i.Type == IntronType.U12), Is.True);
    }

    #endregion

    #region Presets and explicit thresholds in all intron-based predictors (B11 F65)

    // GU-AG intron whose donor window has 8.77 bits: above the balanced donor threshold (7.0), below the strict one (9.0).
    private static readonly string WeakDonorGtAg = C(30) + "GUAUCCAUUUGA" + G(20) + "UUCCUUAAC" + G(12) + "AG" + C(30);

    [Test]
    public void FromPreset_BalancedIsDefault_StrictIsTheMeasuredStricterPoint_UndefinedThrows()
    {
        Assert.Multiple(() =>
        {
            Assert.That(U12TypingThresholds.FromPreset(U12TypingPreset.Balanced), Is.EqualTo(U12TypingThresholds.Default));
            var strict = U12TypingThresholds.FromPreset(U12TypingPreset.Strict);
            Assert.That(strict.DonorBits, Is.EqualTo(9.0));
            Assert.That(strict.BranchBits, Is.EqualTo(6.0));
            Assert.That(strict.RequireCompatibleTermini, Is.True);
            Assert.Throws<ArgumentOutOfRangeException>(() => U12TypingThresholds.FromPreset((U12TypingPreset)99));
        });
    }

    [Test]
    public void Resolve_Preset_IsOverriddenBySiteScoreAndExplicitBits()
    {
        Assert.Multiple(() =>
        {
            Assert.That(U12TypingThresholds.Resolve(), Is.EqualTo(U12TypingThresholds.Default));
            Assert.That(U12TypingThresholds.Resolve(preset: U12TypingPreset.Strict), Is.EqualTo(new U12TypingThresholds(9.0, 6.0)));
            Assert.That(U12TypingThresholds.Resolve(donorBits: 8, preset: U12TypingPreset.Strict), Is.EqualTo(new U12TypingThresholds(8.0, 6.0)));
            Assert.That(U12TypingThresholds.Resolve(minSiteScore: 0.5, preset: U12TypingPreset.Strict), Is.EqualTo(U12TypingThresholds.FromSiteScore(0.5)));
        });
    }

    [Test]
    public void Preset_Strict_DropsAWeakDonorU12Call_BalancedKeeps()
    {
        var balanced = U12TypingThresholds.FromPreset(U12TypingPreset.Balanced);
        var strict = U12TypingThresholds.FromPreset(U12TypingPreset.Strict);
        Assert.Multiple(() =>
        {
            Assert.That(U12DonorLogOdds("GTATCCATTTGA"), Is.EqualTo(8.774096725329906).Within(Tol));
            Assert.That(TypeAt(WeakDonorGtAg, 30, balanced), Is.EqualTo(IntronType.U12));
            Assert.That(TypeAt(WeakDonorGtAg, 30, strict), Is.Not.EqualTo(IntronType.U12));
            Assert.That(TypeAt(AtAc, 30, strict), Is.EqualTo(IntronType.U12), "a strong U12 intron survives the strict preset");
        });
    }

    [Test]
    public void GeneStructure_WithThresholds_DefaultEqualsLegacy_StrictAndNoneChangeTyping()
    {
        string seq = C(40) + WeakDonorGtAg + C(40);
        var legacy = PredictGeneStructure(seq, 30, 40, 0.5);
        var viaDefault = PredictGeneStructure(seq, 30, 40, 0.5, U12TypingThresholds.Default);
        var strict = PredictGeneStructure(seq, 30, 40, 0.5, U12TypingThresholds.FromPreset(U12TypingPreset.Strict));
        var none = PredictGeneStructure(seq, 30, 40, 0.5, U12TypingThresholds.FromSiteScore(1));
        Assert.Multiple(() =>
        {
            Assert.That(viaDefault.Introns.Select(i => (i.Start, i.End, i.Type)), Is.EqualTo(legacy.Introns.Select(i => (i.Start, i.End, i.Type))));
            Assert.That(legacy.Introns.Any(i => i.Type == IntronType.U12), Is.True);
            Assert.That(strict.Introns.Any(i => i.Type == IntronType.U12), Is.False);
            Assert.That(none.Introns.Any(i => i.Type == IntronType.U12), Is.False);
        });
    }

    [Test]
    public void AlternativeSplicing_WithThresholds_DefaultEqualsLegacy()
    {
        string seq = C(40) + AtAc + C(40) + AtAc + C(40);
        var legacy = DetectAlternativeSplicing(seq, 0.4, 40, 100000, 30).ToList();
        var viaDefault = DetectAlternativeSplicing(seq, 0.4, 40, 100000, 30, U12TypingThresholds.Default).ToList();
        var none = DetectAlternativeSplicing(seq, 0.4, 40, 100000, 30, U12TypingThresholds.FromSiteScore(1)).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(viaDefault, Is.EqualTo(legacy));
            Assert.That(none.Count, Is.LessThanOrEqualTo(legacy.Count));
        });
    }

    #endregion
}
