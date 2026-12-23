// MRNA-IMMUNOSTIM-001 - aggregate innate-immune risk profile (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-IMMUNOSTIM-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-IMMUNOSTIM-001.md
// Oracle:   tools/review/oracles/B32/mrna_immunostim_oracle.py (TestData/MrnaImmunostim/mrna_immunostim_oracle.jsonl.gz; ViennaRNA 2.8.0, Python regex)
// Source: Hornung V et al. (2006) Science 314:994. https://doi.org/10.1126/science.1132505
//         Schlee M et al. (2009) Immunity 31:25. https://doi.org/10.1016/j.immuni.2009.05.008
//         Kariko K et al. (2005) Immunity 23:165. https://doi.org/10.1016/j.immuni.2005.06.008
//         Mu X et al. (2018) NAR 46:5239. https://doi.org/10.1093/nar/gky177
// The aggregate Low / Elevated / High rule (INV-13) is ASSUMPTION A7 of the TestSpec (a transparent decision table, not a validated score):
// its tests are labelled Category("Assumption") and are never MUST statements about biology.

using Throws = NUnit.Framework.Throws;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaImmunostim_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaImmunostim_Analyze_Tests
{
    private static ImmunostimReport Run(string rna, double f = 0.0, bool capped = false) =>
        MrnaImmunostim.Analyze(rna, new ImmunostimOptions(ModifiedUridineFraction: f, IsCapped: capped));

    #region Decision table (A7)

    // M14 / A7 (ASSUMPTION) - the documented decision table INV-13.
    [Test]
    [Category("Assumption")]
    public void Assumption_A7_DecisionTable()
    {
        string stem40 = Rows.Rna("hairpin-stem40-loopGAAA");
        string hornung = Rows.Rna("hornung9-in-context");

        Assert.That(Run(Rows.Rna("panhandle-blunt")).Risk, Is.EqualTo(ImmunostimRisk.High), "A7: uncapped blunt panhandle (RIG-I 5'ppp)");
        Assert.That(Run(hornung).Risk, Is.EqualTo(ImmunostimRisk.Elevated), "A7: Hornung 9-mer, f = 0");
        Assert.That(Run(hornung, f: 1.0).Risk, Is.EqualTo(ImmunostimRisk.Low), "A7: Hornung 9-mer, f = 1 (channel suppressed, Kariko 2005/2008)");
        Assert.That(Run(stem40).Risk, Is.EqualTo(ImmunostimRisk.High), "A7: stem-40, uncapped, 5' end pairs the last nt, blunt");
        Assert.That(Run(stem40, capped: true).Risk, Is.EqualTo(ImmunostimRisk.Elevated), "A7: stem-40 capped: helix 40, no 5'ppp risk");
        Assert.That(Run(Rows.Rna("poly-A-100")).Risk, Is.EqualTo(ImmunostimRisk.Low), "A7: poly(A)");
        Assert.That(Run("").Risk, Is.EqualTo(ImmunostimRisk.Low), "A7 / INV-14: empty");
    }

    // S5 / A7 - GU content is not the criterion: poly-U (channel active, no motif, no helix) is Low (Ev-Hornung#3).
    [Test]
    [Category("Assumption")]
    public void Assumption_A7_PolyU_IsLow_DespiteGuContent()
    {
        ImmunostimReport r = Run(Rows.Rna("poly-U-30"));

        Assert.That(r.Uridines.Tlr78SsRnaChannelActive, Is.True, "all U unmodified");
        Assert.That(r.Uridines.GuFraction, Is.EqualTo(1.0).Within(1e-12));
        Assert.That(r.Motifs, Is.Empty, "no motif");
        Assert.That(r.Risk, Is.EqualTo(ImmunostimRisk.Low), "A7: GU fraction alone does not raise the class");
    }

    #endregion

    #region Flags and modification

    // M7 - f = 1 removes the ssRNA-channel contribution; the dsRNA metrics and flags do not move.
    [Test]
    public void FullModification_RemovesOnlyTheSsRnaChannel()
    {
        string rna = Rows.Rna("hornung9-in-context");
        ImmunostimReport open = Run(rna, 0.0), modified = Run(rna, 1.0);

        Assert.That(open.Uridines.Tlr78SsRnaChannelActive, Is.True, "f = 0");
        Assert.That(modified.Uridines.Tlr78SsRnaChannelActive, Is.False, "f = 1 (D8, A8)");
        Assert.That(modified.Motifs.Select(m => m.Start), Is.EqualTo(open.Motifs.Select(m => m.Start)), "motif hits are sequence facts, unchanged by f");
        Assert.That(modified.DsRna, Is.EqualTo(open.DsRna), "Mu 2018#3: dsRNA channel not scaled by f");
        Assert.That(modified.RigI5pppRisk, Is.EqualTo(open.RigI5pppRisk), "INV-9: f does not change RigI5pppRisk");
    }

    // INV-11 - helix flags are thresholds on the helix length and monotone.
    [TestCase("hairpin-stem40-loopGAAA")]
    [TestCase("panhandle-blunt")]
    [TestCase("poly-A-100")]
    public void HelixFlags_AreThresholdsOfTheHelix(string id)
    {
        ImmunostimReport r = Run(Rows.Rna(id));
        int h = r.DsRna.LongestUninterruptedHelix;

        Assert.That(r.HelixAtLeast30, Is.EqualTo(h >= 30), $"{id}: INV-11");
        Assert.That(r.HelixAtLeast40, Is.EqualTo(h >= 40), $"{id}: INV-11");
        Assert.That(r.HelixAtLeast500, Is.EqualTo(h >= 500), $"{id}: INV-11");
        Assert.That(!r.HelixAtLeast500 || r.HelixAtLeast40, Is.True, "INV-11: >=500 implies >=40");
        Assert.That(!r.HelixAtLeast40 || r.HelixAtLeast30, Is.True, "INV-11: >=40 implies >=30");
    }

    // INV-9 / INV-10 - flag definitions on the report.
    [TestCase("panhandle-blunt", false)]
    [TestCase("panhandle-blunt", true)]
    [TestCase("panhandle-3p-overhang2", false)]
    [TestCase("poly-A-100", false)]
    public void Flags_FollowTheirDefinitions(string id, bool capped)
    {
        ImmunostimReport r = Run(Rows.Rna(id), capped: capped);

        Assert.That(r.RigI5pppRisk, Is.EqualTo(!capped && r.DsRna.FivePrimePartner >= 0 && r.DsRna.FivePrimeThreePrimeOverhang == 0), $"{id}: INV-9");
        Assert.That(r.ThreePrimeExtensionHazard, Is.EqualTo(r.DsRna.ThreePrimeTerminalHelix >= 2), $"{id}: INV-10 (A10)");
    }

    // S6 / default options - an unspecified option set is f = 0, uncapped (a raw T7 transcript has 5'ppp).
    [Test]
    public void DefaultOptions_AreUnmodifiedUncapped()
    {
        string rna = Rows.Rna("panhandle-blunt");

        Assert.That(MrnaImmunostim.Analyze(rna).Risk, Is.EqualTo(Run(rna).Risk), "defaults: f = 0, IsCapped = false");
        Assert.That(MrnaImmunostim.Analyze(rna).RigI5pppRisk, Is.True, "uncapped raw transcript");
        Assert.That(new ImmunostimOptions().ModifiedUridineFraction, Is.EqualTo(0.0));
        Assert.That(new ImmunostimOptions().IsCapped, Is.False);
    }

    #endregion

    #region Composition

    // S4 - Analyze is the composition of the four profiles.
    [TestCase("hornung9-in-context")]
    [TestCase("hairpin-stem40-loopGAAA")]
    [TestCase("cpg-krieg")]
    public void Analyze_IsTheComposition(string id)
    {
        string rna = Rows.Rna(id);
        ImmunostimReport r = Run(rna, 0.25);
        CpgProfile cpg = MrnaImmunostim.AnalyzeCpg(rna);

        Assert.That(r.Motifs, Is.EqualTo(MrnaImmunostim.FindStimulatoryMotifs(rna)), $"{id}: motifs");
        Assert.That(r.Uridines, Is.EqualTo(MrnaImmunostim.ProfileUridines(rna, 0.25)), $"{id}: uridines at f = 0.25");
        Assert.That(r.DsRna, Is.EqualTo(MrnaImmunostim.AnalyzeDsRna(rna)), $"{id}: dsRNA");
        Assert.That(r.Cpg.CgCount, Is.EqualTo(cpg.CgCount), $"{id}: CpG count");
        Assert.That(r.Cpg.ObservedExpected, Is.EqualTo(cpg.ObservedExpected), $"{id}: CpG o/e");
        Assert.That(r.Cpg.KriegHexamerStarts, Is.EqualTo(cpg.KriegHexamerStarts), $"{id}: Krieg hexamers");
    }

    // Notes - the research-grade statement and the declared out-of-scope antisense by-product are always present.
    [Test]
    public void Notes_CarryResearchGradeStatement_AndAntisenseCaveat()
    {
        ImmunostimReport r = Run(Rows.Rna("poly-A-100"));

        Assert.That(r.Notes.Any(n => n.Contains("research-grade, alpha, not for clinical or diagnostic use", StringComparison.OrdinalIgnoreCase)), Is.True,
            "project rule: every result states research-grade, alpha, not for clinical or diagnostic use");
        Assert.That(r.Notes.Any(n => n.Contains("antisense", StringComparison.OrdinalIgnoreCase)), Is.True,
            "Evidence 1.3: antisense by-product is not modelled (template property, MRNA-IVT-001)");
    }

    // S7 / INV-14 - determinism and the empty profile.
    [Test]
    public void Deterministic_AndEmptyIsZero()
    {
        string rna = Rows.Rna("panhandle-3p-overhang2");

        ImmunostimReport first = Run(rna), second = Run(rna);
        Assert.That(second.Risk, Is.EqualTo(first.Risk), "INV-14");
        Assert.That(second.DsRna, Is.EqualTo(first.DsRna), "INV-14");
        ImmunostimReport e = Run("");
        Assert.That((e.Motifs.Count, e.Uridines.Uridines, e.DsRna.LongestUninterruptedHelix, e.Cpg.CgCount, e.RigI5pppRisk, e.ThreePrimeExtensionHazard),
            Is.EqualTo((0, 0, 0, 0, false, false)), "INV-14: empty input gives the all-zero profile");
    }

    #endregion

    #region Contract (M15)

    [Test]
    public void InputContract()
    {
        Assert.That(() => MrnaImmunostim.Analyze(null!), Throws.InstanceOf<ArgumentNullException>(), "null transcript");
        Assert.That(() => MrnaImmunostim.Analyze("GCCXGC"), Throws.InstanceOf<ArgumentException>(), "character X");
        Assert.That(() => MrnaImmunostim.Analyze("GC1GC"), Throws.InstanceOf<ArgumentException>(), "digit");
        Assert.That(() => Run("GCCGC", f: -0.01), Throws.InstanceOf<ArgumentOutOfRangeException>(), "f < 0");
        Assert.That(() => Run("GCCGC", f: 1.01), Throws.InstanceOf<ArgumentOutOfRangeException>(), "f > 1");
        Assert.That(() => Run("GCCGC", f: double.NaN), Throws.InstanceOf<ArgumentOutOfRangeException>(), "f NaN");
    }

    #endregion
}
