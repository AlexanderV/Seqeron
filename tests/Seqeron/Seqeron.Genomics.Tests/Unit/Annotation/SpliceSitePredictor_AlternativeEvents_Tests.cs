using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// SPLICE-PREDICT-001 (B11 R5-4): hand-built GU..AG layouts for <see cref="SpliceSitePredictor.DetectAlternativeSplicing(string,double,int,int,int)"/>
/// and the U12 site threshold of <see cref="SpliceSitePredictor.PredictIntrons(string,int,int,double,double)"/>.
/// <para>
/// Event definitions: SUPPA2 (Alamancos et al. 2015, RNA 21:1521: SE, A5SS, A3SS, MXE) and rMATS (Shen et al. 2014,
/// PNAS 111:E5593), the classes of Wang et al. 2008 (Nature 456:470). Every layout uses only strong donors
/// (<c>CAG|GUAAGA</c>, intron start = the G of GU, offset 3) and strong acceptors (poly-U + <c>CAG</c>, intron end = the
/// G of AG, offset 17); with <c>minScore</c> 0.75 every strong donor x strong acceptor pair inside the length bounds is a
/// candidate intron (score 0.8216), so the candidate set, the greedy reference (descending score, ties by Start/End) and
/// therefore the events follow from the definitions. Expected event lists were re-derived by hand and cross-checked with
/// an independent Python re-implementation of the definitions (0 mismatches on all layouts here).
/// </para>
/// </summary>
[TestFixture]
public class SpliceSitePredictor_AlternativeEvents_Tests
{
    private const string Donor = "CAGGUAAGA";                    // intron start = offset 3
    private const string Acceptor = "UUUUUUUUUUUUUUUCAGG";        // intron end = offset 17
    private const string WeakAcceptor = "CCCCCCCCCCCCCCCCAGG";    // AG without pyrimidine tract: lower score (0.7821)

    private static string C(int n) => new('C', n);
    private static string A(int n) => new('A', n);

    private static List<(string Type, int Position)> Events(string seq, int minIntron = 60, int maxIntron = 100000, int minExon = 30) =>
        SpliceSitePredictor.DetectAlternativeSplicing(seq, 0.75, minIntron, maxIntron, minExon)
            .Select(e => (e.Type, e.Position)).ToList();

    private static List<(int Start, int End)> Reference(string seq, int minIntron = 60, int minExon = 30) =>
        SpliceSitePredictor.PredictGeneStructure(seq, minExon, minIntron, 0.75).Introns.Select(i => (i.Start, i.End)).ToList();

    // ---- SE (exon skipping), both directions -------------------------------------------------------------

    // Exons [0..42] [127..180] [265..305]; introns 43..126 and 181..264 (d1,a2),(d2,a3); candidates also (43,264).
    private static readonly string SkipLayout = C(40) + Donor + A(60) + Acceptor + C(50) + Donor + A(60) + Acceptor + C(40);

    [Test]
    public void DetectAlternativeSplicing_SE_ReferenceHasTheExon_SkippingIntronIsInCandidates()
    {
        // R = {43..126, 181..264} (equal scores: Start order); candidate 43..264 skips exon [127..180] (SE).
        Assert.That(Reference(SkipLayout), Is.EqualTo(new[] { (43, 126), (181, 264) }));
        var events = SpliceSitePredictor.DetectAlternativeSplicing(SkipLayout, 0.75, 60, 100000, 30).ToList();
        Assert.That(events.Select(e => (e.Type, e.Position)), Is.EqualTo(new[]
        {
            ("Alt3SS", 43),          // donor 43 pairs with acceptors 126 and 264
            ("Alt5SS", 43),          // acceptor 264 pairs with donors 43 and 181
            ("ExonSkipping", 43),
        }));
        Assert.That(events.Single(e => e.Type == "ExonSkipping").Description,
            Does.Contain("[127..180]").And.Contain("43..264"));
    }

    [Test]
    public void DetectAlternativeSplicing_SE_ReferenceSkipsTheExon_InclusionPairIsInCandidates()
    {
        // A weaker first acceptor makes the spanning intron 43..264 (0.8216) outscore 43..126 (0.7821):
        // R = {43..264}; candidates 43..126 + 181..264 include exon [127..180] (>= 30 nt): SE in the other direction.
        string seq = C(40) + Donor + A(60) + WeakAcceptor + C(50) + Donor + A(60) + Acceptor + C(40);
        Assert.That(Reference(seq), Is.EqualTo(new[] { (43, 264) }));
        var events = SpliceSitePredictor.DetectAlternativeSplicing(seq, 0.75, 60, 100000, 30).ToList();
        Assert.That(events.Select(e => (e.Type, e.Position)), Is.EqualTo(new[]
        {
            ("Alt3SS", 43), ("Alt5SS", 43), ("ExonSkipping", 43),
        }));
        Assert.That(events.Single(e => e.Type == "ExonSkipping").Description,
            Does.Contain("[127..180]").And.Contain("43..126").And.Contain("181..264"));
    }

    [Test]
    public void DetectAlternativeSplicing_SingleIntron_NoEvents()
    {
        Assert.That(Events(C(40) + Donor + A(60) + Acceptor + C(40)), Is.Empty);
    }

    // ---- A5SS / A3SS ------------------------------------------------------------------------------------

    [Test]
    public void DetectAlternativeSplicing_A5SS_TwoDonorsSharingOneAcceptor()
    {
        // Donors 43 and 82, one acceptor 165: R = {43..165}; (82,165) is the alternative 5' splice site.
        string seq = C(40) + Donor + A(30) + Donor + A(60) + Acceptor + C(40);
        Assert.That(Events(seq), Is.EqualTo(new[] { ("Alt5SS", 43) }));
    }

    [Test]
    public void DetectAlternativeSplicing_A3SS_OneDonorTwoAcceptors()
    {
        // Donor 43, acceptors 126 and 175: R = {43..126}; (43,175) is the alternative 3' splice site.
        string seq = C(40) + Donor + A(60) + Acceptor + A(30) + Acceptor + C(40);
        Assert.That(Events(seq), Is.EqualTo(new[] { ("Alt3SS", 43) }));
    }

    // ---- MXE ---------------------------------------------------------------------------------------------

    [Test]
    public void DetectAlternativeSplicing_MXE_AlternativeExonDownstreamOfReferenceExon()
    {
        // Sites d1=43, a2=156 | ref exon [157..210] | d2=211, a3=294 | alt exon [295..348] | d3=349, a4=462.
        // minIntron 100 removes the short (211,294); R = {43..156, 211..462}; candidates (43,294) and (349,462)
        // skip-include the alternative exon: either [157..210] or [295..348], never both.
        string seq = C(40) + Donor + A(90) + Acceptor + C(50) + Donor + A(60) + Acceptor + C(50) + Donor + A(90) + Acceptor + C(40);
        Assert.That(Reference(seq, minIntron: 100), Is.EqualTo(new[] { (43, 156), (211, 462) }));
        var events = SpliceSitePredictor.DetectAlternativeSplicing(seq, 0.75, 100, 100000, 30).ToList();
        Assert.That(events.Select(e => (e.Type, e.Position)), Is.EqualTo(new[]
        {
            ("Alt3SS", 43), ("Alt5SS", 43), ("ExonSkipping", 43), ("MutuallyExclusiveExons", 43),
        }));
        Assert.That(events.Single(e => e.Type == "MutuallyExclusiveExons").Description,
            Does.Contain("[157..210] and [295..348]").And.Contain("donor 43 and acceptor 462"));
    }

    [Test]
    public void DetectAlternativeSplicing_MXE_AlternativeExonUpstreamOfReferenceExon()
    {
        // Alt exon [157..210] (d1=43,a=156 weak | d=211), ref exon [325..378]; R = {43..324, 379..492}.
        string seq = C(40) + Donor + A(90) + WeakAcceptor + C(50) + Donor + A(90) + Acceptor + C(50) + Donor + A(90) + Acceptor + C(40);
        Assert.That(Reference(seq, minIntron: 100), Is.EqualTo(new[] { (43, 324), (379, 492) }));
        var events = SpliceSitePredictor.DetectAlternativeSplicing(seq, 0.75, 100, 100000, 30).ToList();
        Assert.That(events.Select(e => (e.Type, e.Position)), Is.EqualTo(new[]
        {
            ("Alt3SS", 43), ("Alt5SS", 43), ("Alt5SS", 43),
            ("ExonSkipping", 43), ("ExonSkipping", 43),     // [157..210] included/skipped and [325..378] skipped by 43..492
            ("MutuallyExclusiveExons", 43),
        }));
        Assert.That(events.Single(e => e.Type == "MutuallyExclusiveExons").Description,
            Does.Contain("[325..378] and [157..210]").And.Contain("donor 43 and acceptor 492"));
    }

    [Test]
    public void DetectAlternativeSplicing_MXE_NeedsTheAlternativeExonCandidates()
    {
        // maxIntron 250 drops (43,294) (252 nt): the alternative exon [295..348] is no longer reachable from d1,
        // so no MXE (and no SE either: 43..462 is also too long).
        string seq = C(40) + Donor + A(90) + Acceptor + C(50) + Donor + A(60) + Acceptor + C(50) + Donor + A(90) + Acceptor + C(40);
        var types = Events(seq, minIntron: 100, maxIntron: 250).Select(e => e.Type).ToList();
        Assert.That(types, Does.Not.Contain("MutuallyExclusiveExons"));
        Assert.That(types, Does.Not.Contain("ExonSkipping"));
    }

    // ---- 5-argument overload: each bound changes the event set exactly --------------------------------------

    private static readonly string BoundLayout = C(60) + Donor + A(60) + Acceptor + C(50) + Donor + A(60) + Acceptor + C(60);
    // introns 63..146 (84 nt), 201..284 (84 nt), spanning 63..284 (222 nt); skipped exon [147..200] = 54 nt.

    private static readonly (string, int)[] AllThree = { ("Alt3SS", 63), ("Alt5SS", 63), ("ExonSkipping", 63) };

    [Test]
    public void DetectAlternativeSplicing_MaxIntronLength_IsInclusive()
    {
        Assert.That(Events(BoundLayout, maxIntron: 222), Is.EqualTo(AllThree));   // spanning intron length 222 kept
        Assert.That(Events(BoundLayout, maxIntron: 221), Is.Empty);               // spanning intron dropped: no SE/A5SS/A3SS
    }

    [Test]
    public void DetectAlternativeSplicing_MinIntronLength_IsInclusive()
    {
        Assert.That(Events(BoundLayout, minIntron: 84), Is.EqualTo(AllThree));    // 84-nt introns kept
        Assert.That(Events(BoundLayout, minIntron: 85), Is.Empty);                // only the spanning intron remains
    }

    [Test]
    public void DetectAlternativeSplicing_MinExonLength_IsInclusive()
    {
        Assert.That(Events(BoundLayout, minExon: 54), Is.EqualTo(AllThree));      // exon [147..200] is 54 nt
        // 55: the second reference intron would leave a 54-nt exon, so R = {63..146}; only A3SS remains.
        Assert.That(Reference(BoundLayout, minExon: 55), Is.EqualTo(new[] { (63, 146) }));
        Assert.That(Events(BoundLayout, minExon: 55), Is.EqualTo(new[] { ("Alt3SS", 63) }));
    }

    [Test]
    public void DetectAlternativeSplicing_ThreeArgumentOverload_UsesDefaultBounds()
    {
        Assert.That(SpliceSitePredictor.DetectAlternativeSplicing(BoundLayout, 0.75).Select(e => (e.Type, e.Position)),
            Is.EqualTo(AllThree));
    }

    // ---- PredictIntrons(u12MinSiteScore) ---------------------------------------------------------------------

    // U12-like GU..AG intron: /GUAUGGUU donor (6 of 8 positions of /RTATCCTY), UUCCUUAAC branch site 12 nt upstream of AG.
    private static readonly string U12LikeGuAg =
        C(30) + "GUAUGGUU" + new string('G', 20) + "UUCCUUAAC" + "GGGGGGGGGGGG" + "AG" + C(30);

    [Test]
    public void PredictIntrons_U12MinSiteScore_FlipsGuAgIntronBetweenU12AndU2()
    {
        var u12 = SpliceSitePredictor.PredictIntrons(U12LikeGuAg, 30, 100000, 0.3, 0.7).Single(i => i.Start == 30);
        Assert.That(u12.Type, Is.EqualTo(SpliceSitePredictor.IntronType.U12));
        double weakest = Math.Min(u12.DonorSite.Score, u12.AcceptorSite.Score);
        Assert.That(weakest, Is.GreaterThanOrEqualTo(0.7));

        // Threshold at the weakest U12 site score: still U12; just above it: the same Start/End is typed U2.
        var atThreshold = SpliceSitePredictor.PredictIntrons(U12LikeGuAg, 30, 100000, 0.3, weakest).Single(i => i.Start == 30 && i.End == u12.End);
        Assert.That(atThreshold.Type, Is.EqualTo(SpliceSitePredictor.IntronType.U12));
        var above = SpliceSitePredictor.PredictIntrons(U12LikeGuAg, 30, 100000, 0.3, Math.BitIncrement(weakest))
            .Single(i => i.Start == 30 && i.End == u12.End);
        Assert.That(above.Type, Is.EqualTo(SpliceSitePredictor.IntronType.U2));
        Assert.That(above.Type, Is.Not.EqualTo(SpliceSitePredictor.IntronType.U12));
        Assert.That(above.Score, Is.Not.EqualTo(u12.Score));
    }

    [Test]
    public void PredictIntrons_U12MinSiteScore_DefaultOverloadUses075()
    {
        var viaDefault = SpliceSitePredictor.PredictIntrons(U12LikeGuAg, 30, 100000, 0.3).Select(i => (i.Start, i.End, i.Type)).ToList();
        var viaExplicit = SpliceSitePredictor.PredictIntrons(U12LikeGuAg, 30, 100000, 0.3, 0.75).Select(i => (i.Start, i.End, i.Type)).ToList();
        Assert.That(viaDefault, Is.EqualTo(viaExplicit));
    }

    [Test]
    public void PredictIntrons_U12MinSiteScore_AuAcIntronVanishesWhenThresholdAboveItsSites()
    {
        // AU-AC has no U2 reading (donor must be GU/GC), so raising the threshold removes the intron.
        string seq = C(30) + "AUAUCCUU" + new string('G', 20) + "UUCCUUAAC" + "GGGGGGGGGGGG" + "AC" + C(30);
        var u12 = SpliceSitePredictor.PredictIntrons(seq, 30, 100000, 0.5, 0.75).Single(i => i.Type == SpliceSitePredictor.IntronType.U12);
        double weakest = Math.Min(u12.DonorSite.Score, u12.AcceptorSite.Score);
        Assert.That(SpliceSitePredictor.PredictIntrons(seq, 30, 100000, 0.5, weakest)
            .Any(i => i.Type == SpliceSitePredictor.IntronType.U12), Is.True);
        Assert.That(SpliceSitePredictor.PredictIntrons(seq, 30, 100000, 0.5, Math.BitIncrement(weakest)), Is.Empty);
    }
}
