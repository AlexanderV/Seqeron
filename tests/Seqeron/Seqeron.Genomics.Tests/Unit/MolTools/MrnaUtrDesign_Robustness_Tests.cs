// MRNA-UTR-001 - independent checker (phase U8) boundary and break tests (research-grade, alpha, not for clinical or diagnostic use)
// Every expectation below is hand-derived from the published rules (Kozak 1987 numbering: A of AUG = +1; Johnstone 2016 uORF;
// Calvo 2009 out-of-frame overlap), never read off the implementation.

using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaUtrDesign_Robustness_Tests
{
    // Kozak 1987: AUG at index 0 has no upstream positions; -3 does not exist.
    [Test]
    public void Kozak_AugAtIndexZero_HasNoMinusThree()
    {
        KozakContext k = MrnaUtrDesign.ScoreKozak("AUGGCU", 0);

        Assert.That(k.MinusThree, Is.Null);
        Assert.That(k.PlusFour, Is.EqualTo('G'));
        Assert.That(k.Context, Is.EqualTo("------AUGGC"));
        Assert.That(k.Strength, Is.EqualTo(KozakStrength.Adequate), "only +4 G holds");
    }

    // AUG at the very end: +4 and +5 do not exist; GCCACC upstream gives 6 consensus matches (no +4 G).
    [Test]
    public void Kozak_AugAtEnd_HasNoPlusFour()
    {
        KozakContext k = MrnaUtrDesign.ScoreKozak("GCCACCAUG", 6);

        Assert.That(k.PlusFour, Is.Null);
        Assert.That(k.Context, Is.EqualTo("GCCACCAUG--"));
        Assert.That(k.ConsensusMatches, Is.EqualTo(6), "GCCRCC fully matched, +4 absent");
        Assert.That(k.Strength, Is.EqualTo(KozakStrength.Adequate), "-3 A holds, +4 absent");
    }

    // Kozak 1987: -3 is three bases before the A of AUG: in "G-C-C-A-C-C-AUG" it is the A (index 3), not the C at -2/-1.
    [Test]
    public void Kozak_MinusThree_IsThirdBaseBeforeAug()
    {
        KozakContext k = MrnaUtrDesign.ScoreKozak("UUUAGGAUGC", 6);

        Assert.That(k.MinusThree, Is.EqualTo('A'), "indices 3,4,5 are -3,-2,-1: A,G,G");
    }

    [Test]
    public void Kozak_AmbiguityCharacterN_Throws()
    {
        Assert.That(() => MrnaUtrDesign.ScoreKozak("GCCNCCAUGG", 6), Throws.InstanceOf<ArgumentException>());
        Assert.That(() => MrnaUtrDesign.ScoreKozak("GCCACC", "AUGNCC"), Throws.InstanceOf<ArgumentException>());
    }

    [Test]
    public void UpstreamAugs_NoAug_IsEmpty()
    {
        Assert.That(MrnaUtrDesign.FindUpstreamAugs("GCCACC", "AUGGCC"), Is.Empty);
        Assert.That(MrnaUtrDesign.FindUpstreamAugs("", "AUGGCC"), Is.Empty);
    }

    // 6-nt UTR AUGAUG: both AUGs in frame with the CDS (distances 6 and 3), no stop anywhere -> InFrameExtension.
    [Test]
    public void UpstreamAugs_TwoInFrameAugs()
    {
        var r = MrnaUtrDesign.FindUpstreamAugs("AUGAUG", "AUGGCC");

        Assert.That(r.Select(a => (a.Start, a.Frame, a.Kind)), Is.EqualTo(new[]
        {
            (0, 0, UpstreamAugKind.InFrameExtension), (3, 0, UpstreamAugKind.InFrameExtension)
        }));
    }

    // Overlapping uORFs: AUGAUGUAGCC (11 nt). Both AUGs are out of frame (11 % 3 = 2, 8 % 3 = 2) and share the stop UAG at 6..9.
    [Test]
    public void UpstreamAugs_OverlappingUorfs_ShareStop()
    {
        var r = MrnaUtrDesign.FindUpstreamAugs("AUGAUGUAGCC", "AUGGCC");

        Assert.That(r.Select(a => (a.Start, a.Frame, a.StopEnd, a.Kind)), Is.EqualTo(new (int, int, int?, UpstreamAugKind)[]
        {
            (0, 2, 9, UpstreamAugKind.UpstreamOrf), (3, 2, 9, UpstreamAugKind.UpstreamOrf)
        }));
    }

    // Closed in-frame uORF AUGUAAGCC: stop UAA ends at 6.
    [Test]
    public void UpstreamAugs_ClosedUorf_InFrame()
    {
        var a = MrnaUtrDesign.FindUpstreamAugs("AUGUAAGCC", "AUGGCC").Single();

        Assert.That((a.Start, a.Frame, a.StopEnd, a.Kind), Is.EqualTo((0, 0, (int?)6, UpstreamAugKind.UpstreamOrf)));
    }

    // Calvo 2009 oORF: AUGCC (5 nt) + AUGGCC: frame 2, codons AUG CCA UGG CC - no stop -> overlapping.
    [Test]
    public void UpstreamAugs_OutOfFrame_NoStop_IsOverlapping()
    {
        var a = MrnaUtrDesign.FindUpstreamAugs("AUGCC", "AUGGCC").Single();

        Assert.That((a.Frame, a.StopEnd, a.Kind), Is.EqualTo((2, (int?)null, UpstreamAugKind.OverlappingOrf)));
    }

    [Test]
    public void UpstreamAugs_DnaLowercase_EqualsRna()
    {
        Assert.That(MrnaUtrDesign.FindUpstreamAugs("augcc", "atggcc").Select(a => a.Start), Is.EqualTo(new[] { 0 }));
    }

    [Test]
    public void FivePrime_EmptyUtr_AllUracil_AllGc_AreValid()
    {
        FivePrimeUtrReport e = MrnaUtrDesign.AnalyzeFivePrimeUtr("", "AUGGCC");
        Assert.That(e.UpstreamAugs, Is.Empty);
        Assert.That(e.Structure.MfeUtr, Is.EqualTo(0.0), "no nucleotide, no pair");

        FivePrimeUtrReport u = MrnaUtrDesign.AnalyzeFivePrimeUtr(new string('U', 200), "AUGGCC");
        Assert.That(u.Structure.MfeUtr, Is.EqualTo(0.0), "poly-U cannot pair with itself");
        Assert.That(u.Structure.Risk, Is.EqualTo(StructureRisk.Low).Or.EqualTo(StructureRisk.TransitionBand));

        FivePrimeUtrReport gc = MrnaUtrDesign.AnalyzeFivePrimeUtr(string.Concat(Enumerable.Repeat("GGGGGCCCCC", 6)), "AUGGCC");
        Assert.That(gc.Structure.MfeUtr, Is.LessThan(0.0));
    }

    // The head length is a parameter of the analysis itself (the MCP tool must not re-fold).
    [Test]
    public void AnalyzeFivePrimeUtr_HeadLength_IsHonoured()
    {
        FivePrimeUtrReport r = MrnaUtrDesign.AnalyzeFivePrimeUtr("GGGAAAUCCC", "AUGGCCUUUAAA", 6);

        Assert.That(r.Structure.CdsHeadLength, Is.EqualTo(6));
        Assert.That(r.Structure.DotBracketWithCdsHead.Length, Is.EqualTo(10 + 6));
    }

    [Test]
    public void Structure_HeadZero_And_Clipped()
    {
        var z = MrnaUtrDesign.CheckFivePrimeStructure("GGGAAAUCCC", "AUGGCC", 0);
        Assert.That(z.CdsHeadLength, Is.EqualTo(0));
        Assert.That(z.MfeWithCdsHead, Is.EqualTo(z.MfeUtr));
        Assert.That(MrnaUtrDesign.CheckFivePrimeStructure("GGGAAAUCCC", "AUGGCC", 100).CdsHeadLength, Is.EqualTo(6));
    }

    [Test]
    public void Mirna_ScreenEdgeCases()
    {
        Assert.That(MrnaUtrDesign.ScreenMiRnaSites("", new List<MiRnaAnalyzer.MiRna>()), Is.Empty);
        Assert.That(() => MrnaUtrDesign.ScreenMiRnaSites("AAA", null!), Throws.InstanceOf<ArgumentNullException>());
        Assert.That(() => MrnaUtrDesign.ScreenMiRnaSites(null!, new List<MiRnaAnalyzer.MiRna>()), Throws.InstanceOf<ArgumentNullException>());
        var mir = MiRnaAnalyzer.CreateMiRna("hsa-miR-122-5p", "UGGAGUGUGACAAUGGUGUUUG");
        Assert.That(MrnaUtrDesign.ScreenMiRnaSites("", new[] { mir }).Single().Sites, Is.Empty);
    }

    // miRBase mature.fa hsa-miR-122-5p UGGAGUGUGACAAUGGUGUUUG; reverse complement CAAACACCAUUGUCACACUCCA (hand derived).
    [Test]
    public void DesignTargetSites_Copies_Spacer_DnaInput()
    {
        var mir = MiRnaAnalyzer.CreateMiRna("hsa-miR-122-5p", "TGGAGTGTGACAATGGTGTTTG");

        Assert.That(MrnaUtrDesign.DesignTargetSites(mir, 2, "aa"), Is.EqualTo("CAAACACCAUUGUCACACUCCAAACAAACACCAUUGUCACACUCCA"));
        Assert.That(() => MrnaUtrDesign.DesignTargetSites(mir, 0), Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(() => MrnaUtrDesign.DesignTargetSites(mir, 1, "AXA"), Throws.InstanceOf<ArgumentException>());
    }

    [Test]
    public void Library_Find_NullThrows_UnknownIsNull()
    {
        Assert.That(() => MrnaUtrDesign.Find(null!), Throws.InstanceOf<ArgumentNullException>());
        Assert.That(MrnaUtrDesign.Find("nope"), Is.Null);
        Assert.That(MrnaUtrDesign.Find("bnt162b2_5utr")!.Sequence.Length, Is.EqualTo(52));
    }
}
