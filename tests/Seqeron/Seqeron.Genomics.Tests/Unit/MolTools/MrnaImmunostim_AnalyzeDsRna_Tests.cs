// MRNA-IMMUNOSTIM-001 - dsRNA risk from the folded sequence (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-IMMUNOSTIM-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-IMMUNOSTIM-001.md
// Oracle:   tools/review/oracles/B32/mrna_immunostim_oracle.py (TestData/MrnaImmunostim/mrna_immunostim_oracle.jsonl.gz; ViennaRNA 2.8.0, Python regex)
// Source: Mu X, Greenwald E, Ahmad S, Hur S (2018) NAR 46:5239. https://doi.org/10.1093/nar/gky177
//         Gholamalipour Y et al. (2018) NAR 46:9253. https://doi.org/10.1093/nar/gky896
//         Hornung V et al. (2006) Science 314:994. https://doi.org/10.1126/science.1132505
//         Schlee M et al. (2009) Immunity 31:25. https://doi.org/10.1016/j.immuni.2009.05.008
//         Lorenz R et al. (2011) ViennaRNA Package 2.0. https://doi.org/10.1186/1748-7188-6-26

using Throws = NUnit.Framework.Throws;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaImmunostim_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaImmunostim_AnalyzeDsRna_Tests
{
    // Designed cases: the exact designed structure (D4-D6), confirmed by ViennaRNA 2.8.0 (oracle fold rows).
    private static string[] DesignedIds =>
    [
        "hairpin-stem40-loopGAAA", "poly-A-100", "poly-U-30", "three-prime-hairpin-GCCC-AAAA-GGGC",
        "panhandle-blunt", "panhandle-3p-overhang2", "hornung9-in-context", "ugugu-overlap"
    ];

    #region Designed cases vs oracle

    // M8 / M9 / M10 / M11 - fold-derived metrics of designed sequences equal the ViennaRNA oracle rows.
    [TestCaseSource(nameof(DesignedIds))]
    public void DesignedCases_EqualViennaRnaRows(string id)
    {
        var row = Rows.Row("fold", id);
        DsRnaProfile p = MrnaImmunostim.AnalyzeDsRna(Rows.Rna(id));

        Assert.That(p.Structure, Is.EqualTo(row.GetProperty("structure").GetString()), $"{id}: designed structure (D4-D6; ViennaRNA 2.8.0)");
        Assert.That(p.LongestUninterruptedHelix, Is.EqualTo(Rows.Int(row, "longestHelix")), $"{id}: longest stacked helix (oracle)");
        Assert.That(p.LongestHelixStart, Is.EqualTo(Rows.Int(row, "longestHelixStart")), $"{id}: helix start (oracle)");
        Assert.That(p.ThreePrimeTerminalHelix, Is.EqualTo(Rows.Int(row, "threePrimeHelix")), $"{id}: 3'-terminal helix (oracle)");
        Assert.That(p.FivePrimePartner, Is.EqualTo(Rows.Int(row, "fivePrimePartner")), $"{id}: 5' partner (oracle)");
        Assert.That(p.FivePrimeThreePrimeOverhang, Is.EqualTo(Rows.Int(row, "fivePrimeOverhang3")), $"{id}: INV-8 overhang (oracle)");
        Assert.That(p.PairedFraction, Is.EqualTo(row.GetProperty("pairedFraction").GetDouble()).Within(1e-6), $"{id}: paired fraction (oracle, 6 decimals)");
    }

    // M8 - designed 40-bp stem + GAAA loop: helix 40, 3' helix 40, partner 83, overhang 0, 40 '(' first; flags via Analyze.
    [Test]
    public void Stem40_Metrics_AndFlags()
    {
        string rna = Rows.Rna("hairpin-stem40-loopGAAA");
        DsRnaProfile p = MrnaImmunostim.AnalyzeDsRna(rna);
        ImmunostimReport r = MrnaImmunostim.Analyze(rna);

        Assert.That(p.LongestUninterruptedHelix, Is.EqualTo(40), "D4: 40-bp perfect stem");
        Assert.That(p.ThreePrimeTerminalHelix, Is.EqualTo(40), "D4: the stem ends at the last nucleotide");
        Assert.That(p.FivePrimePartner, Is.EqualTo(83), "D4: nt 0 pairs nt 83");
        Assert.That(p.FivePrimeThreePrimeOverhang, Is.EqualTo(0), "INV-8: blunt");
        Assert.That(p.Structure, Does.StartWith(new string('(', 40)), "D4: structure starts with 40 '('");
        Assert.That((r.HelixAtLeast30, r.HelixAtLeast40, r.HelixAtLeast500), Is.EqualTo((true, true, false)), "INV-11 / A3");
    }

    // M9 - no pairing possible (A-A, U-U): all zero / -1.
    [TestCase("poly-A-100")]
    [TestCase("poly-U-30")]
    [TestCase("hornung9-in-context")]
    [TestCase("ugugu-overlap")]
    public void NoPairing_ZeroProfile(string id)
    {
        DsRnaProfile p = MrnaImmunostim.AnalyzeDsRna(Rows.Rna(id));

        Assert.That((p.LongestUninterruptedHelix, p.ThreePrimeTerminalHelix, p.FivePrimePartner, p.FivePrimeThreePrimeOverhang),
            Is.EqualTo((0, 0, -1, -1)), $"{id}: no pair (oracle fold; INV-6, INV-7, INV-8)");
        Assert.That(p.PairedFraction, Is.EqualTo(0.0), $"{id}: paired fraction 0");
    }

    // M10 - 3'-terminal self-priming hairpin GCCC-AAAA-GGGC: 3' helix 4, hazard true; poly(A) false.
    [Test]
    public void ThreePrimeHairpin_ExtensionHazard()
    {
        ImmunostimReport hairpin = MrnaImmunostim.Analyze(Rows.Rna("three-prime-hairpin-GCCC-AAAA-GGGC"));
        ImmunostimReport polyA = MrnaImmunostim.Analyze(Rows.Rna("poly-A-100"));

        Assert.That(hairpin.DsRna.ThreePrimeTerminalHelix, Is.EqualTo(4), "D5: GCCC/GGGC stem ends at the last nt");
        Assert.That(hairpin.ThreePrimeExtensionHazard, Is.True, "INV-10 (Gholamalipour 2018: 2-3 bp stem, 4-nt loop; A10)");
        Assert.That(polyA.ThreePrimeExtensionHazard, Is.False, "no 3' pairing");
    }

    // M11 - RIG-I 5'ppp rule: blunt uncapped panhandle true (partner 35, overhang 0); capped false; 3' overhang 2 false; unpaired 5' end false.
    [Test]
    public void RigI_FivePrimeTriphosphateRule()
    {
        string blunt = Rows.Rna("panhandle-blunt");
        ImmunostimReport open = MrnaImmunostim.Analyze(blunt, new ImmunostimOptions(IsCapped: false));
        ImmunostimReport capped = MrnaImmunostim.Analyze(blunt, new ImmunostimOptions(IsCapped: true));

        Assert.That(open.RigI5pppRisk, Is.True, "D6 / Ev-Hornung2006: uncapped, paired, blunt 5' end");
        Assert.That((open.DsRna.FivePrimePartner, open.DsRna.FivePrimeThreePrimeOverhang), Is.EqualTo((35, 0)), "D6: partner 35, overhang 0");
        Assert.That(capped.RigI5pppRisk, Is.False, "Ev-Hornung2006 / Schlee 2009: capping abrogates 5'ppp detection");
        Assert.That(MrnaImmunostim.Analyze(Rows.Rna("panhandle-3p-overhang2")).RigI5pppRisk, Is.False, "Ev-Schlee2009: a 3' overhang impairs recognition");
        Assert.That(MrnaImmunostim.Analyze(Rows.Rna("poly-A-100")).RigI5pppRisk, Is.False, "single-stranded 5' end does not activate RIG-I");
    }

    #endregion

    #region Long and differential

    // M12 - T7 Tphi window: helix >= 15 equal to the stack run of its own structure; the structure is the reused canonical MFE fold; MFE -22.8 within 3 kcal/mol.
    [Test]
    public void T7Terminator_Helix_AndMfeWithinTolerance()
    {
        string rna = Rows.Rna("t7-tphi-50nt");
        DsRnaProfile p = MrnaImmunostim.AnalyzeDsRna(rna);
        var fold = RnaSecondaryStructure.CalculateMfeStructure(rna);

        Assert.That(p.LongestUninterruptedHelix, Is.GreaterThanOrEqualTo(15), "oracle fold: Tphi stem 15 bp");
        Assert.That(p.LongestUninterruptedHelix, Is.EqualTo(Rows.LongestStack(p.Structure)), "INV-6 / A4: equals the longest stacked run of the reported structure");
        Assert.That(p.Structure, Is.EqualTo(fold.DotBracket), "the unit reuses RnaSecondaryStructure (no second folder)");
        Assert.That(fold.FreeEnergy, Is.EqualTo(Rows.Row("fold", "t7-tphi-50nt").GetProperty("mfe").GetDouble()).Within(3.0),
            "A9: -22.8 kcal/mol (ViennaRNA 2.8.0), two Turner implementations, tolerance as MRNA-IVT-001 M5");
    }

    // S1 / A9 - BNT162b2 transcript: helix within +-10 bp of the oracle's 14 (tolerance fixed before the first run); A32 tail unpaired.
    [Test]
    public void Bnt162b2Transcript_HelixWithinTolerance_TailUnpaired()
    {
        string rna = Rows.Rna("bnt162b2-transcript");
        DsRnaProfile p = MrnaImmunostim.AnalyzeDsRna(rna);

        Assert.That(p.LongestUninterruptedHelix, Is.EqualTo(Rows.Int(Rows.Row("fold", "bnt162b2-transcript"), "longestHelix")).Within(10),
            "A9: ViennaRNA longest helix 14, tolerance +-10 bp");
        Assert.That(p.ThreePrimeTerminalHelix, Is.EqualTo(0), "S1: the A32 tail is unpaired");
        Assert.That(p.Structure, Has.Length.EqualTo(rna.Length), "structure covers the transcript (4190 nt)");
    }

    // S2 / C2 - stem sweep 5, 10, 20, 30, 40 with a GAAA loop: helix = stem; flags from 30 / 40; extending a stem never decreases the helix.
    [Test]
    public void StemSweep_HelixEqualsStem_AndFlags()
    {
        int previous = 0;
        foreach (int n in new[] { 5, 10, 20, 30, 40 })
        {
            string rna = Rows.StemHairpin(n);
            ImmunostimReport r = MrnaImmunostim.Analyze(rna);

            Assert.That(r.DsRna.LongestUninterruptedHelix, Is.EqualTo(n), $"stem {n}: D4 construction (ViennaRNA 2.8.0 confirms the designed fold)");
            Assert.That(r.HelixAtLeast30, Is.EqualTo(n >= 30), $"stem {n}: >= 30 (A3)");
            Assert.That(r.HelixAtLeast40, Is.EqualTo(n >= 40), $"stem {n}: >= 40 (A3)");
            Assert.That(r.DsRna.LongestUninterruptedHelix, Is.GreaterThanOrEqualTo(previous), "C2: non-decreasing");
            previous = r.DsRna.LongestUninterruptedHelix;
        }
    }

    // S3 - a central mismatch ends the run: helix <= 39 and equals the longest stacked run of the reported structure (A4).
    [Test]
    public void CentralMismatch_BreaksTheRun()
    {
        string rna = Rows.Rna("hairpin-stem40-loopGAAA");
        char[] m = rna.ToCharArray();
        m[64] = rna[83 - 64];                          // 3' arm base set equal to its partner (G-G / C-C / A-A / U-U cannot pair)
        DsRnaProfile p = MrnaImmunostim.AnalyzeDsRna(new string(m));

        Assert.That(p.LongestUninterruptedHelix, Is.LessThanOrEqualTo(39), "A4: the mismatch ends the stacked run");
        Assert.That(p.LongestUninterruptedHelix, Is.EqualTo(Rows.LongestStack(p.Structure)), "INV-6: longest stacked run of the reported structure");
        Assert.That(p.LongestUninterruptedHelix, Is.GreaterThanOrEqualTo(19), "the remaining arm is at least 19 bp (64 -> 19 / 20 split)");
    }

    // C3 / INV-8 - appending poly(A) tails keeps the stem and the 5' partner; the overhang is n - 1 - partner; the 3' helix is gone.
    [TestCase(30)]
    [TestCase(110)]
    public void PolyATail_KeepsStem_AndGrowsOverhang(int tail)
    {
        string rna = Rows.Rna("hairpin-stem40-loopGAAA") + new string('A', tail);
        DsRnaProfile p = MrnaImmunostim.AnalyzeDsRna(rna);

        Assert.That(p.LongestUninterruptedHelix, Is.EqualTo(40), "stem unchanged");
        Assert.That(p.FivePrimePartner, Is.EqualTo(83), "5' partner unchanged");
        Assert.That(p.FivePrimeThreePrimeOverhang, Is.EqualTo(rna.Length - 1 - 83), "INV-8: n - 1 - partner");
        Assert.That(p.FivePrimeThreePrimeOverhang, Is.EqualTo(tail), "overhang = tail length");
        Assert.That(p.ThreePrimeTerminalHelix, Is.EqualTo(0), "last nucleotide (A) is unpaired");
    }

    #endregion

    #region Contract

    // M7 / INV-5 - AnalyzeDsRna takes no modification fraction: the dsRNA channel is identical for every f in Analyze.
    [Test]
    public void DsRnaMetrics_DoNotDependOnModification()
    {
        string rna = Rows.Rna("bnt162b2-transcript");
        DsRnaProfile reference = MrnaImmunostim.Analyze(rna, new ImmunostimOptions(ModifiedUridineFraction: 0.0)).DsRna;

        foreach (double f in new[] { 0.25, 1.0 })
            Assert.That(MrnaImmunostim.Analyze(rna, new ImmunostimOptions(ModifiedUridineFraction: f)).DsRna, Is.EqualTo(reference),
                $"f = {f}: Mu 2018#3 modification does not change existing dsRNA");
    }

    // INV-2 - alphabet and case.
    [Test]
    public void AlphabetAndCase_Invariant()
    {
        string rna = Rows.Rna("three-prime-hairpin-GCCC-AAAA-GGGC");

        Assert.That(MrnaImmunostim.AnalyzeDsRna(rna.Replace('U', 'T').ToLowerInvariant()), Is.EqualTo(MrnaImmunostim.AnalyzeDsRna(rna)), "INV-2");
    }

    // M15 / INV-14 - contract and empty input.
    [Test]
    public void InputContract()
    {
        Assert.That(() => MrnaImmunostim.AnalyzeDsRna(null!), Throws.InstanceOf<ArgumentNullException>(), "null");
        Assert.That(() => MrnaImmunostim.AnalyzeDsRna("GCCXGC"), Throws.InstanceOf<ArgumentException>(), "character X");
        DsRnaProfile e = MrnaImmunostim.AnalyzeDsRna("");
        Assert.That((e.LongestUninterruptedHelix, e.ThreePrimeTerminalHelix, e.PairedFraction), Is.EqualTo((0, 0, 0.0)), "INV-14: empty = zero profile");
    }

    // INV-6 / INV-7 / INV-8 - structural identities on every designed row.
    [TestCaseSource(nameof(DesignedIds))]
    public void Invariants_HoldOnDesignedRows(string id)
    {
        string rna = Rows.Rna(id);
        DsRnaProfile p = MrnaImmunostim.AnalyzeDsRna(rna);

        Assert.That(p.LongestUninterruptedHelix, Is.InRange(0, rna.Length / 2), $"{id}: INV-6 bounds");
        Assert.That(p.LongestUninterruptedHelix, Is.EqualTo(Rows.LongestStack(p.Structure)), $"{id}: INV-6 definition");
        Assert.That(p.ThreePrimeTerminalHelix > 0, Is.EqualTo(p.Structure[^1] == ')'), $"{id}: INV-7");
        Assert.That(p.FivePrimeThreePrimeOverhang, Is.EqualTo(p.FivePrimePartner >= 0 ? rna.Length - 1 - p.FivePrimePartner : -1), $"{id}: INV-8");
    }

    #endregion
}
