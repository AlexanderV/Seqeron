// MRNA-IMMUNOSTIM-001 - CpG content (informational; TLR9 is a DNA sensor) (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-IMMUNOSTIM-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-IMMUNOSTIM-001.md
// Oracle:   tools/review/oracles/B32/mrna_immunostim_oracle.py (TestData/MrnaImmunostim/mrna_immunostim_oracle.jsonl.gz; Python string search)
// Source: Krieg AM et al. (1995) Nature 374:546. https://doi.org/10.1038/374546a0
//         Hemmi H et al. (2000) Nature 408:740. https://doi.org/10.1038/35047123

using Throws = NUnit.Framework.Throws;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaImmunostim_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaImmunostim_AnalyzeCpg_Tests
{
    private static string[] AllIds =>
    [
        "bnt162b2-transcript", "t7-tphi-50nt", "hairpin-stem40-loopGAAA", "poly-A-100", "poly-U-30", "three-prime-hairpin-GCCC-AAAA-GGGC",
        "panhandle-blunt", "panhandle-3p-overhang2", "rna40-ref", "hornung9-in-context", "ugugu-overlap", "cpg-krieg"
    ];

    // M13 - every oracle row: CG count, o/e (CG x L / (C x G); null when C or G is 0), RRCGYY hexamer starts; TLR9 flag false.
    [TestCaseSource(nameof(AllIds))]
    public void OracleRows_CpgEqualsReference(string id)
    {
        var row = Rows.Row("cpg", id);
        CpgProfile p = MrnaImmunostim.AnalyzeCpg(Rows.Rna(id));

        Assert.That(p.CgCount, Is.EqualTo(Rows.Int(row, "cg")), $"{id}: CG count (oracle)");
        Assert.That(p.KriegHexamerStarts, Is.EqualTo(row.GetProperty("krieg").EnumerateArray().Select(e => e.GetInt32()).ToArray()), $"{id}: RRCGYY starts (Krieg 1995, oracle)");
        if (row.GetProperty("oe").ValueKind == System.Text.Json.JsonValueKind.Null)
            Assert.That(p.ObservedExpected, Is.Null, $"{id}: o/e undefined when C or G is 0");
        else
            Assert.That(p.ObservedExpected, Is.EqualTo(row.GetProperty("oe").GetDouble()).Within(1e-9), $"{id}: CG x L / (C x G) (oracle)");
        Assert.That(p.Tlr9RelevantToRna, Is.False, $"{id}: TLR9 / CpG is a DNA-sensing finding (Krieg 1995, Hemmi 2000; A6)");
    }

    // M13 - the designed Krieg case: 3 CG at 2, 8, 14; RRCGYY at 0, 6, 12; o/e 2.25 (D7 hand computation).
    [Test]
    public void KriegDesign_HandComputed()
    {
        CpgProfile p = MrnaImmunostim.AnalyzeCpg("AACGUUGACGUCAACGCC");

        Assert.That(p.CgCount, Is.EqualTo(3), "D7: CG at 2, 8, 14");
        Assert.That(p.KriegHexamerStarts, Is.EqualTo(new[] { 0, 6, 12 }), "D7: AACGTT@0, GACGTC@6, AACGCC@12 (two 5' purines, CG, two 3' pyrimidines)");
        Assert.That(p.ObservedExpected, Is.EqualTo(2.25).Within(1e-12), "D7: 3 x 18 / (6 C x 4 G) = 2.25");
    }

    // M13 - BNT162b2 transcript: CG 226, o/e 0.688, RRCGYY x15.
    [Test]
    public void Bnt162b2Transcript_Values()
    {
        CpgProfile p = MrnaImmunostim.AnalyzeCpg(Rows.Rna("bnt162b2-transcript"));

        Assert.That(p.CgCount, Is.EqualTo(226), "oracle: 226 CG");
        Assert.That(p.ObservedExpected, Is.EqualTo(0.688).Within(0.0005), "oracle: o/e 0.688");
        Assert.That(p.KriegHexamerStarts, Has.Count.EqualTo(15), "oracle: RRCGYY x15");
    }

    // M13 - poly(A): no CG, o/e null.
    [Test]
    public void PolyA_HasNoCg_AndNullObservedExpected()
    {
        CpgProfile p = MrnaImmunostim.AnalyzeCpg(new string('A', 100));

        Assert.That((p.CgCount, p.ObservedExpected, p.KriegHexamerStarts.Count), Is.EqualTo((0, (double?)null, 0)), "oracle: 0 CG, o/e null");
    }

    // INV-12 / A6 (ASSUMPTION) - CpG content never changes the aggregate risk class.
    [Test]
    [Category("Assumption")]
    public void Assumption_A6_CpgDoesNotChangeRisk()
    {
        string rich = string.Concat(Enumerable.Repeat("AACGCC", 7)) + "AA";           // 7 RRCGYY hexamers (AACGCC), CG-rich, no U
        string poor = new string('A', rich.Length);                                    // same length, no CG

        Assert.That(MrnaImmunostim.Analyze(rich).Cpg.KriegHexamerStarts, Is.Not.Empty, "the CG-rich fixture has RRCGYY hexamers");
        Assert.That(MrnaImmunostim.Analyze(poor).Cpg.CgCount, Is.EqualTo(0));
        Assert.That(MrnaImmunostim.Analyze(rich).Risk, Is.EqualTo(MrnaImmunostim.Analyze(poor).Risk), "ASSUMPTION A6 / INV-12: CpG is informational and DNA-only");
        Assert.That(MrnaImmunostim.Analyze(rich).Cpg.Tlr9RelevantToRna, Is.False);
    }

    // INV-2 - alphabet / case.
    [Test]
    public void AlphabetAndCase_Invariant()
    {
        string rna = Rows.Rna("cpg-krieg");

        CpgProfile expected = MrnaImmunostim.AnalyzeCpg(rna);
        CpgProfile actual = MrnaImmunostim.AnalyzeCpg(rna.Replace('U', 't').ToLowerInvariant());

        Assert.That(actual.CgCount, Is.EqualTo(expected.CgCount), "INV-2");
        Assert.That(actual.ObservedExpected, Is.EqualTo(expected.ObservedExpected), "INV-2");
        Assert.That(actual.KriegHexamerStarts, Is.EqualTo(expected.KriegHexamerStarts), "INV-2");
    }

    // M15 / INV-14 - contract and empty input.
    [Test]
    public void InputContract()
    {
        Assert.That(() => MrnaImmunostim.AnalyzeCpg(null!), Throws.InstanceOf<ArgumentNullException>(), "null");
        Assert.That(() => MrnaImmunostim.AnalyzeCpg("CGXCG"), Throws.InstanceOf<ArgumentException>(), "character X");
        CpgProfile e = MrnaImmunostim.AnalyzeCpg("");
        Assert.That((e.CgCount, e.ObservedExpected, e.KriegHexamerStarts.Count, e.Tlr9RelevantToRna), Is.EqualTo((0, (double?)null, 0, false)), "INV-14");
    }
}
