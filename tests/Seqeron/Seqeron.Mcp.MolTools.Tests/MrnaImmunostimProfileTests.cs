using NUnit.Framework;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

// MRNA-IMMUNOSTIM-001 MCP wrapper (research-grade, alpha, not for clinical or diagnostic use).
// Expected values: designed cases of Evidence D2-D6 confirmed by tools/review/oracles/B32/mrna_immunostim_oracle.py (ViennaRNA 2.8.0).
[TestFixture]
public class MrnaImmunostimProfileTests
{
    [Test]
    public void MrnaImmunostimProfile_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_immunostim_profile("GCCCAAAGGGC"));
        Assert.DoesNotThrow(() => MolToolsTools.mrna_immunostim_profile("GCCCAAAGGGC", 1.0, true));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_immunostim_profile(""));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_immunostim_profile(null!));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_immunostim_profile("GCCXGC"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_immunostim_profile("GCCGC", -0.1));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_immunostim_profile("GCCGC", 1.1));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_immunostim_profile("GCCGC", double.NaN));
    }

    [Test]
    public void MrnaImmunostimProfile_Binding_Hornung9mer_D2()
    {
        // D2: A x10 + GUCCUUCAA + A x10 -> one 9-mer hit at 10; no pairing; Elevated at f = 0, Low at f = 1 (decision table A7).
        string rna = new string('A', 10) + "GUCCUUCAA" + new string('A', 10);
        var open = MolToolsTools.mrna_immunostim_profile(rna);
        Assert.That(open.Motifs.Select(m => (m.Motif, m.Start, m.Length)), Is.EqualTo(new[] { ("GUCCUUCAA", 10, 9) }));
        Assert.That(open.Uridines.Uridines, Is.EqualTo(3), "G-U-C-C-U-U-C-A-A has U at 2, 5, 6 (hand count)");
        Assert.That(open.Uridines.Tlr78SsRnaChannelActive, Is.True);
        Assert.That(open.Risk, Is.EqualTo("Elevated"));
        Assert.That(open.Notes, Is.Not.Empty);
        Assert.That(MolToolsTools.mrna_immunostim_profile(rna, 1.0).Risk, Is.EqualTo("Low"));
        Assert.That(MolToolsTools.mrna_immunostim_profile(rna, 0.25).Uridines.UnmodifiedUridines, Is.EqualTo(2.25).Within(1e-12), "3 U x (1 - 0.25)");
    }

    [Test]
    public void MrnaImmunostimProfile_Binding_PerfectStem_D4()
    {
        // D4-style designed stem: 8 bp GC stem, GAAA loop, blunt: helix 8, 5' partner 19, uncapped -> RIG-I risk -> High; capped -> Elevated? (helix < 40, 3' helix >= 2 -> hazard)
        const string arm = "GCGCCGGC";
        string rc = new string(arm.Reverse().Select(c => c switch { 'G' => 'C', 'C' => 'G', _ => c }).ToArray());
        string rna = arm + "GAAA" + rc;
        var open = MolToolsTools.mrna_immunostim_profile(rna);
        Assert.That(open.DsRna.LongestUninterruptedHelix, Is.EqualTo(8));
        Assert.That(open.DsRna.FivePrimePartner, Is.EqualTo(19));
        Assert.That(open.DsRna.FivePrimeThreePrimeOverhang, Is.EqualTo(0));
        Assert.That(open.RigI5pppRisk, Is.True);
        Assert.That(open.Risk, Is.EqualTo("High"));
        var capped = MolToolsTools.mrna_immunostim_profile(rna, 0.0, true);
        Assert.That(capped.RigI5pppRisk, Is.False);
        Assert.That(capped.ThreePrimeExtensionHazard, Is.True, "the stem ends at the last nucleotide (>= 2 bp)");
        Assert.That(capped.Risk, Is.EqualTo("Elevated"));
    }

    [Test]
    public void MrnaImmunostimProfile_Binding_Cpg_Krieg_D7()
    {
        // D7: AACGUUGACGUCAACGCC: CG at 2, 8, 14; RRCGYY at 0, 6, 12; o/e = 3 x 18 / (6 x 4) = 2.25.
        var r = MolToolsTools.mrna_immunostim_profile("AACGUUGACGUCAACGCC");
        Assert.That(r.Cpg.CgCount, Is.EqualTo(3));
        Assert.That(r.Cpg.KriegHexamerStarts, Is.EqualTo(new[] { 0, 6, 12 }));
        Assert.That(r.Cpg.ObservedExpected, Is.EqualTo(2.25).Within(1e-12));
        Assert.That(r.Cpg.Tlr9RelevantToRna, Is.False);
    }
}
