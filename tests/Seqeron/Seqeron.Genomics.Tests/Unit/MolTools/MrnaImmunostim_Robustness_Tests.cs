// MRNA-IMMUNOSTIM-001 - independent checker (phase U8) boundary and break tests (research-grade, alpha, not for clinical or diagnostic use)
// Expectations are hand-derived (motif coordinates, CG counts) or follow Hornung 2006 / Schlee 2009 (5'ppp RIG-I ligand).

using Throws = NUnit.Framework.Throws;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaImmunostim_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaImmunostim_Robustness_Tests
{
    // tgtgtgt (DNA, lower case) = UGUGUGU: UGUGU at 0 and 2, UGU at 0, 2, 4; order: start ascending, length descending.
    [Test]
    public void Motifs_DnaLowercase_OverlappingOrder()
    {
        var hits = MrnaImmunostim.FindStimulatoryMotifs("tgtgtgt");

        Assert.That(hits.Select(h => (h.Start, h.Length)), Is.EqualTo(new[] { (0, 5), (0, 3), (2, 5), (2, 3), (4, 3) }));
    }

    [Test]
    public void Motifs_EmptyAndN()
    {
        Assert.That(MrnaImmunostim.FindStimulatoryMotifs(""), Is.Empty);
        Assert.That(() => MrnaImmunostim.FindStimulatoryMotifs("UGUNUGU"), Throws.InstanceOf<ArgumentException>());
        Assert.That(() => MrnaImmunostim.FindStimulatoryMotifs(null!), Throws.InstanceOf<ArgumentNullException>());
    }

    [Test]
    public void Uridines_AllUracil_AndBadFraction()
    {
        UridineProfile p = MrnaImmunostim.ProfileUridines(new string('U', 30), 0.5);

        Assert.That((p.Uridines, p.UridineFraction, p.UnmodifiedUridines, p.GuFraction, p.Tlr78SsRnaChannelActive), Is.EqualTo((30, 1.0, 15.0, 1.0, true)));
        Assert.That(() => MrnaImmunostim.ProfileUridines("U", double.NaN), Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(() => MrnaImmunostim.ProfileUridines("U", -0.01), Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(() => MrnaImmunostim.ProfileUridines("U", 1.01), Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(MrnaImmunostim.ProfileUridines("GGCC", 1.0).Tlr78SsRnaChannelActive, Is.False, "no uridine, no channel");
    }

    // Gardiner-Garden & Frommer: CG x L / (C x G). CG: 1*2/(1*1) = 2; CGCG: 2*4/(2*2) = 2; AACGUU = RRCGYY at 0, o/e 6.
    [TestCase("CG", 1, 2.0)]
    [TestCase("cgcg", 2, 2.0)]
    [TestCase("AACGUU", 1, 6.0)]
    public void Cpg_HandValues(string s, int cg, double oe)
    {
        CpgProfile p = MrnaImmunostim.AnalyzeCpg(s);

        Assert.That(p.CgCount, Is.EqualTo(cg));
        Assert.That(p.ObservedExpected, Is.EqualTo(oe).Within(1e-12));
        Assert.That(p.Tlr9RelevantToRna, Is.False);
    }

    [Test]
    public void Cpg_NoCOrNoG_IsNull_AndHexamerAtBoundaries()
    {
        Assert.That(MrnaImmunostim.AnalyzeCpg("AAAA").ObservedExpected, Is.Null);
        Assert.That(MrnaImmunostim.AnalyzeCpg("GGGG").ObservedExpected, Is.Null);
        Assert.That(MrnaImmunostim.AnalyzeCpg("").CgCount, Is.EqualTo(0));
        Assert.That(MrnaImmunostim.AnalyzeCpg("AACGTT").KriegHexamerStarts, Is.EqualTo(new[] { 0 }));
        Assert.That(MrnaImmunostim.AnalyzeCpg("CCCGTT").KriegHexamerStarts, Is.Empty, "pyrimidine at 5' side");
        Assert.That(MrnaImmunostim.AnalyzeCpg("GGGAACGTTGG").KriegHexamerStarts, Is.EqualTo(new[] { 4 }));
    }

    [Test]
    public void DsRna_NoPair_HasMinusOneStart_AndSingleNucleotide()
    {
        DsRnaProfile p = MrnaImmunostim.AnalyzeDsRna(new string('A', 40));
        Assert.That((p.LongestUninterruptedHelix, p.LongestHelixStart, p.FivePrimePartner, p.PairedFraction), Is.EqualTo((0, -1, -1, 0.0)));
        Assert.That(MrnaImmunostim.AnalyzeDsRna("G").LongestUninterruptedHelix, Is.EqualTo(0));
        Assert.That(MrnaImmunostim.AnalyzeDsRna(new string('U', 60)).PairedFraction, Is.EqualTo(0.0));
    }

    [Test]
    public void DsRna_AllGc_PairsAndIsDeterministic()
    {
        string gc = string.Concat(Enumerable.Repeat("GGGCCC", 8));
        DsRnaProfile a = MrnaImmunostim.AnalyzeDsRna(gc), b = MrnaImmunostim.AnalyzeDsRna(gc.ToLowerInvariant().Replace('c', 'c'));

        Assert.That(a.LongestUninterruptedHelix, Is.GreaterThanOrEqualTo(3));
        Assert.That(b, Is.EqualTo(a), "case does not matter");
    }

    // Hornung 2006: the 5'ppp ligand is abrogated by nucleoside modification (f = 1); Schlee 2009: blunt paired uncapped end.
    [Test]
    public void RigI_PanhandleBlunt_Uncapped_DependsOnFullModification()
    {
        string rna = Rows.Rna("panhandle-blunt");

        Assert.That(MrnaImmunostim.Analyze(rna, new ImmunostimOptions(0.0, false)).RigI5pppRisk, Is.True);
        Assert.That(MrnaImmunostim.Analyze(rna, new ImmunostimOptions(1.0, false)).RigI5pppRisk, Is.False, "Hornung 2006: modification abrogates");
        Assert.That(MrnaImmunostim.Analyze(rna, new ImmunostimOptions(0.0, true)).RigI5pppRisk, Is.False, "capped");
    }
}
