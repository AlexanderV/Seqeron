// MRNA-UTR-001 - miRNA target-site screen / detargeting design (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-UTR-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-UTR-001.md
// Oracle:   tools/review/oracles/B32/mrna_utr_oracle.py (TestData/MrnaUtr/mrna_utr_oracle.jsonl.gz; miRBase mature.fa sequences, plain string search for TargetScan site classes)
// Source: miRBase mature.fa https://mirbase.org/download/mature.fa
//         Brown BD et al. (2006) Nat Med 12:585. https://doi.org/10.1038/nm1398
//         Jain R et al. (2018) Nucleic Acid Ther 28:285. https://doi.org/10.1089/nat.2018.0734
//         Bartel DP (2009) Cell 136:215 (site classes). https://doi.org/10.1016/j.cell.2009.01.002

using System.Text.Json;
using Throws = NUnit.Framework.Throws;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaUtrDesign_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaUtrDesign_MiRnaScreen_Tests
{
    private static string[] DesignNames =>
        ["hsa-miR-122-5p", "hsa-miR-142-3p", "hsa-miR-142-5p", "hsa-miR-21-5p", "hsa-miR-34a-5p"];

    private static string Designed(string name) =>
        "GCGCGC" + MrnaUtrDesign.DesignTargetSites(Rows.MiRna(name), 1) + "CGCGCG";

    #region DesignTargetSites / ScreenMiRnaSites round trip

    // M12 - the perfect-site design equals the oracle UTR (flanks GCGCGC / CGCGCG added by the test).
    [TestCaseSource(nameof(DesignNames))]
    public void DesignTargetSites_EqualsOracleUtr(string name)
    {
        JsonElement row = Rows.OfKind("mirna_design").Single(r => Rows.Str(r, "mirna") == name);

        Assert.That(Designed(name), Is.EqualTo(Rows.ToRna(Rows.Str(row, "utr"))),
            $"{name}: reverse complement of the mature miRNA (Jain 2018, E15), RNA alphabet");
    }

    // M12 - the screen finds the oracle site type and coordinates (8mer when nt 1 = U; 7mer-m8 for miR-142-5p, nt 1 = C).
    [TestCaseSource(nameof(DesignNames))]
    public void ScreenOfDesignedUtr_FindsOracleSite(string name)
    {
        JsonElement row = Rows.OfKind("mirna_design").Single(r => Rows.Str(r, "mirna") == name);
        JsonElement[] exp = row.GetProperty("sites").EnumerateArray().ToArray();
        var screen = MrnaUtrDesign.ScreenMiRnaSites(Rows.ToRna(Rows.Str(row, "utr")), [Rows.MiRna(name)]);

        Assert.That(screen, Has.Count.EqualTo(1));
        Assert.That(screen[0].MiRnaName, Is.EqualTo(name));
        Assert.That(screen[0].Sites, Has.Count.EqualTo(exp.Length), $"{name}: oracle site count");
        for (int i = 0; i < exp.Length; i++)
        {
            Assert.That(screen[0].Sites[i].Type, Is.EqualTo(Rows.SiteType(Rows.Str(exp[i], "type"))), $"{name}: site class (Bartel 2009, E15)");
            Assert.That(screen[0].Sites[i].Start, Is.EqualTo(exp[i].GetProperty("start").GetInt32()), $"{name}: start (oracle)");
            Assert.That(screen[0].Sites[i].End, Is.EqualTo(exp[i].GetProperty("end").GetInt32()), $"{name}: end, inclusive (oracle)");
        }
    }

    // INV-9 / S7 - 3 copies with spacer AAAA: length n*len + (n-1)*len(spacer), reverse complement present n times, screen finds 3 sites.
    [Test]
    public void DesignTargetSites_CopiesAndSpacer()
    {
        var m = Rows.MiRna("hsa-miR-122-5p");
        string site = MrnaUtrDesign.DesignTargetSites(m, 1);
        string design = MrnaUtrDesign.DesignTargetSites(m, 3, "AAAA");

        Assert.That(design, Has.Length.EqualTo(3 * m.Sequence.Length + 2 * 4), "INV-9");
        Assert.That(design, Is.EqualTo(site + "AAAA" + site + "AAAA" + site), "E15: copies joined by the spacer");
        Assert.That(site, Has.Length.EqualTo(m.Sequence.Length), "INV-9 with n = 1");
        Assert.That(design, Does.Match("^[ACGU]+$"), "RNA alphabet");
        var sites = MrnaUtrDesign.ScreenMiRnaSites("GCGCGC" + design + "CGCGCG", [m])[0].Sites;
        Assert.That(sites.Count(s => s.Type == MiRnaAnalyzer.TargetSiteType.Seed8mer), Is.EqualTo(3), "S7: three 8mer sites found");
    }

    #endregion

    #region Library 3'UTR screen

    // M13 - library 3'UTRs: no site of miR-122-5p / 142-3p / 142-5p; one 7mer-A1 of miR-21-5p at 237..243 in BNT162b2_3UTR.
    [Test]
    public void LibraryThreePrimeUtrs_ScreenEqualsOracle()
    {
        var mirnas = Rows.MiRnas;
        foreach (string id in Rows.ThreePrimeIds)
        {
            var screen = MrnaUtrDesign.ScreenMiRnaSites(Rows.ToRna(Rows.ElementSeq(id)), mirnas);
            Assert.That(screen.Select(s => s.MiRnaName), Is.EqualTo(mirnas.Select(m => m.Name)), $"{id}: one entry per miRNA, input order");
            foreach (var entry in screen)
            {
                JsonElement exp = Rows.OfKind("mirna_sites").Single(r => Rows.Str(r, "id") == id && Rows.Str(r, "mirna") == entry.MiRnaName);
                JsonElement[] sites = exp.GetProperty("sites").EnumerateArray().ToArray();
                var found = entry.Sites.Where(s => s.Type != MiRnaAnalyzer.TargetSiteType.Offset6mer).ToList();
                Assert.That(found.Select(s => (s.Start, s.End, s.Type)).ToArray(),
                    Is.EqualTo(sites.Select(s => (s.GetProperty("start").GetInt32(), s.GetProperty("end").GetInt32(), Rows.SiteType(Rows.Str(s, "type")))).ToArray()),
                    $"{id} x {entry.MiRnaName}: sites 6mer and above (oracle mirna_sites; offset 6mers are not an oracle class)");
            }
        }
    }

    // M13 - the sourced statement: miR-21-5p 7mer-A1 at 237..243 in the BNT162b2 3'UTR, none for the detargeting miRNAs.
    [Test]
    public void Bnt162b2ThreePrimeUtr_PublishedStatement()
    {
        var screen = MrnaUtrDesign.ScreenMiRnaSites(Rows.ToRna(Rows.ElementSeq("BNT162b2_3UTR")), Rows.MiRnas);
        var strong = screen.ToDictionary(s => s.MiRnaName,
            s => s.Sites.Where(x => x.Type is MiRnaAnalyzer.TargetSiteType.Seed8mer or MiRnaAnalyzer.TargetSiteType.Seed7merM8 or MiRnaAnalyzer.TargetSiteType.Seed7merA1).ToList());

        Assert.That(strong["hsa-miR-122-5p"], Is.Empty, "E15/D5: no miR-122 site");
        Assert.That(strong["hsa-miR-142-3p"], Is.Empty, "E15/D5: no miR-142-3p site");
        Assert.That(strong["hsa-miR-142-5p"], Is.Empty, "E15/D5: no miR-142-5p site");
        Assert.That(strong["hsa-miR-21-5p"].Select(s => (s.Type, s.Start, s.End)).ToArray(),
            Is.EqualTo(new[] { (MiRnaAnalyzer.TargetSiteType.Seed7merA1, 237, 243) }), "D5: one 7mer-A1 at 237..243");
    }

    #endregion

    #region Delegation

    // M14 / INV-8 - the screen is MiRnaAnalyzer.FindTargetSites, per miRNA, in input order.
    [Test]
    public void ScreenMiRnaSites_DelegatesToMiRnaAnalyzer()
    {
        var m = Rows.MiRna("hsa-miR-21-5p");
        // 7mer-A1 (library 3'UTR, oracle 237..243) + designed 8mer + a 6mer: rc(nt 2-7) = UAAGCU between C flanks
        // (no m8 base A before, no A1 base after), hand-derived from miR-21-5p UAGCUUAUCAG... (nt 2-7 AGCUUA).
        string utr = Rows.ToRna(Rows.ElementSeq("BNT162b2_3UTR")) + Designed("hsa-miR-21-5p") + "GGGCUAAGCUCGGG";
        var expected = MiRnaAnalyzer.FindTargetSites(utr, m, 0).ToList();
        var actual = MrnaUtrDesign.ScreenMiRnaSites(utr, [m])[0].Sites;

        Assert.That(expected, Is.Not.Empty, "the fixture contains at least one site");
        Assert.That(actual, Is.EqualTo(expected), "INV-8: sequence-equal to the canonical site finder");
        Assert.That(actual.Select(x => x.Type), Is.SupersetOf(new[]
        {
            MiRnaAnalyzer.TargetSiteType.Seed8mer, MiRnaAnalyzer.TargetSiteType.Seed7merA1, MiRnaAnalyzer.TargetSiteType.Seed6mer
        }), "fixture contains an 8mer, a 7mer-A1 and a 6mer (Bartel 2009 classes)");
    }

    // M14 / INV-8 - several miRNAs: order and per-miRNA equality.
    [Test]
    public void ScreenMiRnaSites_MultipleMiRnas_PerMiRnaEqualAndOrdered()
    {
        var mirnas = Rows.MiRnas;
        string utr = Rows.ToRna(Rows.ElementSeq("HBB_3UTR")) + Designed("hsa-miR-142-3p");
        var screen = MrnaUtrDesign.ScreenMiRnaSites(utr, mirnas);

        Assert.That(screen, Has.Count.EqualTo(mirnas.Count));
        for (int i = 0; i < mirnas.Count; i++)
        {
            Assert.That(screen[i].MiRnaName, Is.EqualTo(mirnas[i].Name), "input order");
            Assert.That(screen[i].Sites, Is.EqualTo(MiRnaAnalyzer.FindTargetSites(utr, mirnas[i], 0).ToList()), $"INV-8: {mirnas[i].Name}");
        }
    }

    #endregion

    #region Input validation (M17)

    [Test]
    public void InvalidInput_Throws()
    {
        var m = Rows.MiRna("hsa-miR-122-5p");

        Assert.That(() => MrnaUtrDesign.ScreenMiRnaSites(null!, [m]), Throws.InstanceOf<ArgumentNullException>(), "null 3'UTR");
        Assert.That(() => MrnaUtrDesign.ScreenMiRnaSites("GCGC", null!), Throws.InstanceOf<ArgumentNullException>(), "null miRNA list");
        Assert.That(() => MrnaUtrDesign.DesignTargetSites(m, 0), Throws.InstanceOf<ArgumentOutOfRangeException>(), "copies < 1");
        Assert.That(() => MrnaUtrDesign.DesignTargetSites(m, -2), Throws.InstanceOf<ArgumentOutOfRangeException>(), "copies < 1");
        Assert.That(() => MrnaUtrDesign.DesignTargetSites(m, 1, "AXA"), Throws.InstanceOf<ArgumentException>(), "spacer outside ACGTU");
    }

    #endregion
}
