// MRNA-UTR-001 - 5'UTR structure check and report composition (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-UTR-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-UTR-001.md
// Oracle:   tools/review/oracles/B32/mrna_utr_oracle.py (TestData/MrnaUtr/mrna_utr_oracle.jsonl.gz; ViennaRNA 2.8.0 RNA.fold)
// Source: Kozak M (1986) PNAS 83:2850. https://doi.org/10.1073/pnas.83.9.2850
//         Babendure JR et al. (2006) RNA 12:851. https://doi.org/10.1261/rna.2309906
//         Lorenz R et al. (2011) ViennaRNA Package 2.0, Algorithms Mol Biol 6:26. https://doi.org/10.1186/1748-7188-6-26

using System.Text.Json;
using Throws = NUnit.Framework.Throws;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaUtrDesign_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaUtrDesign_Structure_Tests
{
    // Two Turner implementations (ViennaRNA 2.8.0 vs the repository fold): same tolerance as MRNA-IVT-001 M5.
    private const double MfeTolerance = 3.0;

    private static string[] CheckedIds => ["BNT162b2_5UTR", "mRNA-1273_5UTR", "HBA1_5UTR", "HBB_5UTR"];

    private static double OracleMfe(string id, string window) =>
        Rows.OfKind("structure").Single(r => Rows.Str(r, "id") == id && Rows.Str(r, "window") == window).GetProperty("mfe").GetDouble();

    private static bool IsBalanced(string db)
    {
        int depth = 0;
        foreach (char c in db)
        {
            if (c == '(') depth++;
            else if (c == ')' && --depth < 0) return false;
            else if (c != '.' && c != ')') return false;
        }
        return depth == 0;
    }

    private static (string Utr, string Cds) Real(string id)
    {
        JsonElement row = Rows.ById("utr5_scan", id);
        return (Rows.ToRna(Rows.ElementSeq(id)), Rows.ToRna(Rows.Str(row, "cds_head")));
    }

    #region CheckFivePrimeStructure

    // M15 - MFE of both windows within 3.0 kcal/mol of ViennaRNA 2.8.0 (-9.2/-17.4, -2.8/-13.5, -10.2/-19.1, -10.1/-19.5); risk Low.
    [TestCaseSource(nameof(CheckedIds))]
    public void LibraryLeaders_MfeMatchesViennaRna_AndRiskIsLow(string id)
    {
        (string utr, string cds) = Real(id);
        FivePrimeStructureCheck r = MrnaUtrDesign.CheckFivePrimeStructure(utr, cds, 30);

        Assert.That(r.MfeUtr, Is.EqualTo(OracleMfe(id, "5UTR")).Within(MfeTolerance), $"{id}: 5'UTR window MFE (ViennaRNA 2.8.0, E17)");
        Assert.That(r.MfeWithCdsHead, Is.EqualTo(OracleMfe(id, "5UTR+30nt")).Within(MfeTolerance), $"{id}: 5'UTR + 30 nt window MFE (ViennaRNA 2.8.0, E17)");
        Assert.That(r.CdsHeadLength, Is.EqualTo(30), "A6: 30 nt of CDS");
        Assert.That(r.DotBracketUtr, Has.Length.EqualTo(utr.Length), $"{id}: dot-bracket length of the UTR window");
        Assert.That(r.DotBracketWithCdsHead, Has.Length.EqualTo(utr.Length + 30), $"{id}: dot-bracket length of the UTR + CDS head window");
        Assert.That(IsBalanced(r.DotBracketUtr), Is.True, $"{id}: valid dot-bracket (UTR window)");
        Assert.That(IsBalanced(r.DotBracketWithCdsHead), Is.True, $"{id}: valid dot-bracket (UTR + CDS head window)");
        Assert.That(r.Risk, Is.EqualTo(StructureRisk.Low), $"{id}: well above the -25 kcal/mol band (E7, E8)");
    }

    // M15 - the oracle values themselves (documents the tolerance reference).
    [Test]
    public void OracleValues_AreThePublishedTestSpecNumbers()
    {
        Assert.That(OracleMfe("BNT162b2_5UTR", "5UTR"), Is.EqualTo(-9.2));
        Assert.That(OracleMfe("BNT162b2_5UTR", "5UTR+30nt"), Is.EqualTo(-17.4));
        Assert.That(OracleMfe("mRNA-1273_5UTR", "5UTR"), Is.EqualTo(-2.8));
        Assert.That(OracleMfe("mRNA-1273_5UTR", "5UTR+30nt"), Is.EqualTo(-13.5));
        Assert.That(OracleMfe("HBA1_5UTR", "5UTR"), Is.EqualTo(-10.2));
        Assert.That(OracleMfe("HBB_5UTR", "5UTR+30nt"), Is.EqualTo(-19.5));
    }

    // S6 - the report is the composition of ScoreKozak, FindUpstreamAugs and CheckFivePrimeStructure.
    [TestCaseSource(nameof(CheckedIds))]
    public void AnalyzeFivePrimeUtr_IsTheComposition(string id)
    {
        (string utr, string cds) = Real(id);
        FivePrimeUtrReport rep = MrnaUtrDesign.AnalyzeFivePrimeUtr(utr, cds);

        Assert.That(rep.Utr, Is.EqualTo(utr), "report carries the UTR (RNA alphabet)");
        Assert.That(rep.Kozak, Is.EqualTo(MrnaUtrDesign.ScoreKozak(utr, cds)), "Kozak part");
        Assert.That(rep.UpstreamAugs, Is.EqualTo(MrnaUtrDesign.FindUpstreamAugs(utr, cds)), "upstream AUG part");
        Assert.That(rep.Structure, Is.EqualTo(MrnaUtrDesign.CheckFivePrimeStructure(utr, cds)), "structure part (default CDS head 30)");
    }

    // S6 - a UTR with an upstream AUG shows it in the report.
    [Test]
    public void AnalyzeFivePrimeUtr_ReportsUpstreamAug()
    {
        FivePrimeUtrReport rep = MrnaUtrDesign.AnalyzeFivePrimeUtr("AAAUGGCCUAACC", "AUGGCUGAAGCUGCCGAAGGCUAA");

        Assert.That(rep.UpstreamAugs, Has.Count.EqualTo(1), "D2 S2: one upstream AUG");
        Assert.That(rep.UpstreamAugs[0].Kind, Is.EqualTo(UpstreamAugKind.UpstreamOrf), "D2 S2: closed uORF");
    }

    // The window with the CDS head is never shorter than the UTR and the head is clipped to the CDS length.
    [Test]
    public void CdsHeadLonger_ThanCds_IsClipped()
    {
        FivePrimeStructureCheck r = MrnaUtrDesign.CheckFivePrimeStructure("GCCGCCACC", "AUGGCUGAA", 30);

        Assert.That(r.CdsHeadLength, Is.EqualTo(9), "head clipped to the 9 nt CDS (A6: up to 30 nt)");
        Assert.That(r.DotBracketWithCdsHead, Has.Length.EqualTo(18), "UTR 9 + CDS 9");
    }

    // S1 / INV-7 - alphabet and case.
    [Test]
    public void DnaLowerCase_GivesIdenticalResults()
    {
        (string utr, string cds) = Real("HBA1_5UTR");
        FivePrimeStructureCheck rna = MrnaUtrDesign.CheckFivePrimeStructure(utr, cds);
        FivePrimeStructureCheck dna = MrnaUtrDesign.CheckFivePrimeStructure(utr.Replace('U', 'T').ToLowerInvariant(), cds.Replace('U', 'T').ToLowerInvariant());

        Assert.That(dna, Is.EqualTo(rna), "INV-7");
    }

    // M17 - invalid input.
    [Test]
    public void InvalidInput_Throws()
    {
        Assert.That(() => MrnaUtrDesign.CheckFivePrimeStructure(null!, "AUGGCU"), Throws.InstanceOf<ArgumentNullException>(), "null 5'UTR");
        Assert.That(() => MrnaUtrDesign.CheckFivePrimeStructure("GCC", null!), Throws.InstanceOf<ArgumentNullException>(), "null CDS");
        Assert.That(() => MrnaUtrDesign.CheckFivePrimeStructure("GCC", "GCCGCC"), Throws.InstanceOf<ArgumentException>(), "CDS must start with AUG");
        Assert.That(() => MrnaUtrDesign.CheckFivePrimeStructure("GCC", "AUGGCU", -1), Throws.InstanceOf<ArgumentOutOfRangeException>(), "negative CDS head");
        Assert.That(() => MrnaUtrDesign.AnalyzeFivePrimeUtr("GCX", "AUGGCU"), Throws.InstanceOf<ArgumentException>(), "character outside ACGTU");
    }

    #endregion

    #region ClassifyStructureEnergy

    // M16 (sourced anchors only) - Kozak 1986 / Babendure 2006: about -50 kcal/mol blocks scanning, -30 at the AUG does not.
    [Test]
    public void Classify_SourcedAnchors()
    {
        Assert.That(MrnaUtrDesign.ClassifyStructureEnergy(-60.0), Is.EqualTo(StructureRisk.Blocking), "E7 pt 1: a hairpin of about -50 kcal/mol or more stable blocks scanning");
        Assert.That(MrnaUtrDesign.ClassifyStructureEnergy(-30.0), Is.Not.EqualTo(StructureRisk.Blocking), "E7: -30 kcal/mol at the AUG does not block");
        Assert.That(MrnaUtrDesign.ClassifyStructureEnergy(0.0), Is.EqualTo(StructureRisk.Low), "no structure");
        Assert.That(MrnaUtrDesign.ClassifyStructureEnergy(-10.0), Is.EqualTo(StructureRisk.Low), "E8: well above the -25 to -35 transition");
    }

    // M16 / A7 - ASSUMPTION test: the exact boundaries (-25, -35, -50 belong to the more severe class) are the TestSpec's
    // inclusive-on-the-severe-side convention (A5, A7); the sources give ranges, not these cut points.
    [Test]
    [Category("Assumption")]
    public void Assumption_A7_ThresholdBoundaries()
    {
        (double Mfe, StructureRisk Risk)[] grid =
        [
            (0.0, StructureRisk.Low), (-24.9, StructureRisk.Low), (-25.0, StructureRisk.TransitionBand), (-34.9, StructureRisk.TransitionBand),
            (-35.0, StructureRisk.High), (-49.9, StructureRisk.High), (-50.0, StructureRisk.Blocking), (-50.1, StructureRisk.Blocking)
        ];
        foreach ((double mfe, StructureRisk risk) in grid)
            Assert.That(MrnaUtrDesign.ClassifyStructureEnergy(mfe), Is.EqualTo(risk), $"ASSUMPTION A7: MFE {mfe} (E7 -50, E8 -25..-35)");
    }

    // C3 / INV-10 - a lower MFE never gives a lower risk class (grid sweep).
    [Test]
    public void Classify_IsMonotone()
    {
        StructureRisk previous = StructureRisk.Low;
        for (double mfe = 5.0; mfe >= -80.0; mfe -= 0.5)
        {
            StructureRisk risk = MrnaUtrDesign.ClassifyStructureEnergy(mfe);
            Assert.That((int)risk, Is.GreaterThanOrEqualTo((int)previous), $"INV-10: MFE {mfe}");
            previous = risk;
        }
    }

    #endregion
}
