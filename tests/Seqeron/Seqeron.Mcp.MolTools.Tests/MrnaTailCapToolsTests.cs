using NUnit.Framework;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

// MRNA-TAIL-CAP-001 MCP wrappers (research-grade, alpha, not for clinical or diagnostic use).
[TestFixture]
public class MrnaTailCapToolsTests
{
    private const string P = "TAATACGACTCACTATA";

    [Test]
    public void MrnaCapStartCheck_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_cap_start_check(P + "AGGCCACC", "cleancap_ag"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_cap_start_check("", "arca"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_cap_start_check(null!, "arca"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_cap_start_check(P + "AGG", "bogus"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_cap_start_check(P + "AGG", "trinucleotide"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_cap_start_check(P + "AGG", "trinucleotide", "X"));
    }

    [Test]
    public void MrnaCapStartCheck_Binding_MatchesOracleRows()
    {
        // Oracle rows s1/s2/s8/s9 (mrna_tail_cap_oracle.py).
        var ok = MolToolsTools.mrna_cap_start_check(P + "AGGCCACC", "CleanCap_AG");
        Assert.That((ok.PromoterIndex, ok.Initiator, ok.CapType, ok.IsCompatible, ok.Issues.Count), Is.EqualTo((0, "AG", "Cap1", true, 0)));

        var bad = MolToolsTools.mrna_cap_start_check(P + "GGGCCACC", "cleancap_ag");
        Assert.That(bad.IsCompatible, Is.False);
        Assert.That(bad.Issues.Select(i => i.Code).Order(), Is.EqualTo(new[] { "INITIATOR_MISMATCH", "START_GGG_SLIPPAGE" }));
        Assert.That(bad.Issues.Single(i => i.Code == "INITIATOR_MISMATCH").Severity, Is.EqualTo("Error"));

        var ug = MolToolsTools.mrna_cap_start_check(P + "TGGCCACC", "trinucleotide", "U", true);
        Assert.That(ug.Issues.Select(i => i.Code), Is.EqualTo(new[] { "LOW_CAPPING_PYRIMIDINE_FIRST" }));

        var none = MolToolsTools.mrna_cap_start_check("GGGAGACCCAAGCTGGCTAGC");
        Assert.That((none.PromoterIndex, none.CapType), Is.EqualTo((-1, "None")));
    }

    [Test]
    public void MrnaPolyaBuild_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_polya_build(length: 120));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_polya_build());
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_polya_build(length: 10, preset: "bnt162b2"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_polya_build(preset: "other"));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_polya_build(length: 0));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_polya_build(segment_lengths: new[] { 40, 40, 40 }, spacers: new[] { "G", "C", "U" }));
    }

    [Test]
    public void MrnaPolyaBuild_Binding_MatchesOracleRows()
    {
        // Oracle rows bnt162b2-A30L70 and trepotec-2x60_6; hand computation T70 AGTCATATGC T30.
        var b = MolToolsTools.mrna_polya_build(preset: "BNT162b2");
        Assert.That(b.TailRna, Is.EqualTo(new string('A', 30) + "GCAUAUGACU" + new string('A', 70)));
        Assert.That(b.Length, Is.EqualTo(110));
        Assert.That(b.TemplateStrandDna, Is.EqualTo(new string('T', 70) + "AGTCATATGC" + new string('T', 30)));
        Assert.That(b.CodingStrandDna, Is.EqualTo(new string('A', 30) + "GCATATGACT" + new string('A', 70)));

        var s = MolToolsTools.mrna_polya_build(segment_lengths: new[] { 60, 60 }, spacers: new[] { "AUGCAU" });
        Assert.That(s.Length, Is.EqualTo(126));
    }

    [Test]
    public void MrnaPolyaAnalyze_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_polya_analyze("AAAA"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_polya_analyze(null!));
    }

    [Test]
    public void MrnaPolyaAnalyze_Binding_MatchesOracleRows()
    {
        // Oracle t1 (A30L70) and t5 (masked end).
        var t1 = MolToolsTools.mrna_polya_analyze(new string('A', 30) + "GCAUAUGACU" + new string('A', 70));
        Assert.That((t1.Length, t1.LongestARun, t1.HasOpenThreePrimeEnd), Is.EqualTo((110, 70, true)));
        Assert.That(t1.NonAElements.Single().Start, Is.EqualTo(31));
        Assert.That(t1.Issues.Select(i => i.Code), Is.EqualTo(new[] { "LENGTH_BELOW_120" }));
        Assert.That(t1.Issues.Single().Severity, Is.EqualTo("Info"));

        var t5 = MolToolsTools.mrna_polya_analyze(new string('A', 30) + "GCAUAUGACU" + new string('A', 70) + "GCUAGC");
        Assert.That(t5.Issues.Select(i => i.Code), Does.Contain("MASKED_3_PRIME_END"));
        Assert.That(t5.HasOpenThreePrimeEnd, Is.False);
    }
}
