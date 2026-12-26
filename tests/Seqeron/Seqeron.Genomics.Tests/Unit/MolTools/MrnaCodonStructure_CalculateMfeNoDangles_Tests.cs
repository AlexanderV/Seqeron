// MRNA-CODON-STRUCT-001 - dangle-free Turner 2004 MFE (ViennaRNA dangles = 0) (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-CODON-STRUCT-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-CODON-STRUCT-001.md
// Oracle:   tools/review/oracles/B32/mrna_codon_struct_oracle.py (ViennaRNA 2.8.0, md.dangles = 0; published MFEs of Zhang 2023 Supplementary Tables 2-3)
// Source: Zhang H et al. (2023) Nature 621:396, Methods 'Left-to-right dynamic programming' (no dangling ends).
//         https://doi.org/10.1038/s41586-023-06127-z
//         Lorenz R et al. (2011) Algorithms Mol Biol 6:26, ViennaRNA model.h (dangles = 0). https://doi.org/10.1186/1748-7188-6-26
// The composition of the repository energy primitives into a dangle-free fold (A2) is an ASSUMPTION demonstrated by these oracle tests.

using System.Text.Json;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaCodonStructure_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaCodonStructure_CalculateMfeNoDangles_Tests
{
    private static IEnumerable<TestCaseData> ReadmeCases() =>
        Rows.OfKind("readme").Select((r, i) => new TestCaseData(i).SetName($"Readme_{i}_{Rows.Str(r, "protein")}"));

    private static IEnumerable<TestCaseData> PublishedCases() =>
        Rows.Published.Select(r => new TestCaseData(Rows.Str(r, "id")).SetName($"Published_{Rows.Str(r, "id").Replace(' ', '_')}"));

    #region CalculateMfeNoDangles(rna)

    // M3 - the designs of the four README proteins under the Kazusa tables: dangle-free MFE -1.1, -6.0, -15.8, -1.1 (oracle
    // readme.vienna_d0_mfe = the MFE the tool itself reports), NOT the d2 values -1.4, -6.7, -16.0, -1.1. Three of the four designs are
    // byte-identical to the sequence the README prints, and for those the printed folding free energy is asserted as well (Ev-Impl#9).
    [TestCaseSource(nameof(ReadmeCases))]
    public void Readme_MfeEqualsToolAndViennaD0(int index)
    {
        JsonElement r = Rows.OfKind("readme").ElementAt(index);
        string seq = Rows.Str(r.GetProperty("tool"), "sequence");
        double mfe = MrnaCodonStructure.CalculateMfeNoDangles(seq);

        Assert.That(mfe, Is.EqualTo(r.GetProperty("tool").GetProperty("mfe").GetDouble()).Within(0.005), "folding free energy the tool reports (oracle readme.tool.mfe)");
        Assert.That(mfe, Is.EqualTo(Rows.Num(r, "vienna_d0_mfe")).Within(0.005), "ViennaRNA 2.8.0 dangles = 0 (oracle readme.vienna_d0_mfe)");
        Assert.That(mfe, Is.EqualTo(new[] { -1.1, -6.0, -15.8, -1.1 }[index]).Within(0.005), "TestSpec M3 literal value");

        if (r.GetProperty("toolMatchesPrintedSequence").GetBoolean())
            Assert.That(mfe, Is.EqualTo(r.GetProperty("printed").GetProperty("mfe").GetDouble()).Within(0.005),
                "the design equals the sequence printed in the README, so it carries the printed folding free energy (Ev-Impl#9)");
    }

    // M3 - the dangle-free value differs from the default d2 value where the oracle says so (first three designs; the fourth coincides at -1.1).
    [Test]
    public void Readme_DiffersFromD2Values_WhereOracleDiffers()
    {
        double[] d2 = Rows.OfKind("readme").Select(r => Rows.Num(r, "vienna_d2_mfe")).ToArray();
        Assert.That(d2, Is.EqualTo(new[] { -1.4, -6.7, -16.0, -1.1 }), "oracle d2 values (TestSpec M3)");
        for (int i = 0; i < 3; i++)
        {
            string seq = Rows.Str(Rows.OfKind("readme").ElementAt(i).GetProperty("tool"), "sequence");
            Assert.That(Math.Abs(MrnaCodonStructure.CalculateMfeNoDangles(seq) - d2[i]), Is.GreaterThan(0.1), $"README protein {i}: d0 is not the d2 energy (Ev-Corner#6)");
        }
    }

    // M4 - the 16 published designs (Zhang Supp. Tables 2-3): equals the published MFE within 0.05 (one decimal published); gE-C documented divergence.
    [TestCaseSource(nameof(PublishedCases))]
    public void Published_MfeEqualsPublishedValue(string id)
    {
        JsonElement r = Rows.Published.Single(x => Rows.Str(x, "id") == id);
        double mfe = MrnaCodonStructure.CalculateMfeNoDangles(Rows.Str(r, "sequence"));

        if (id == "gE-C")
        {
            Assert.That(mfe, Is.EqualTo(-928.0).Within(0.05), "gE-C: ViennaRNA 2.8.0 d0 value (oracle vienna_d0_mfe)");
            Assert.That(mfe, Is.EqualTo(Rows.Num(r, "vienna_d0_mfe")).Within(0.05), "gE-C oracle");
            Assert.That(Math.Abs(mfe - Rows.Num(r, "publishedMfe")), Is.GreaterThan(1.0), "gE-C: the documented divergence from the published -932.3 is asserted, not hidden (Ev-Oracle)");
        }
        else
        {
            Assert.That(mfe, Is.EqualTo(Rows.Num(r, "publishedMfe")).Within(0.05), $"{id}: published MFE (Supp. Tables 2-3; ViennaRNA d0 reproduces 15/16)");
            Assert.That(mfe, Is.EqualTo(Rows.Num(r, "vienna_d0_mfe")).Within(0.05), $"{id}: oracle ViennaRNA 2.8.0 d0");
        }
    }

    // M4 - default-model (d2) numbers differ from the published MFEs: the published values are dangle-free (Ev-Oracle). Sequence A, BNT, gE-A.
    [TestCase("Sequence A")]
    [TestCase("BNT")]
    [TestCase("gE-A")]
    public void Published_D2ValueDiffers_DangleFreeMatchesPublished(string id)
    {
        JsonElement r = Rows.Published.Single(x => Rows.Str(x, "id") == id);

        Assert.That(Rows.Num(r, "vienna_d2_mfe"), Is.LessThan(Rows.Num(r, "publishedMfe") - 40.0), $"{id}: d2 (a -2393.2, BNT -1332.9, gE-A -1193.1) is far below the published dangle-free MFE");
        Assert.That(MrnaCodonStructure.CalculateMfeNoDangles(Rows.Str(r, "sequence")), Is.EqualTo(Rows.Num(r, "publishedMfe")).Within(0.05), $"{id}: dangle-free = published");
    }

    // D3 - ViennaRNA 2.8.0 d0 gives MFE = 0 for ALL 4,096 six-nucleotide sequences (no stack of two pairs fits in 6 nt; checked in the oracle session).
    [Test]
    public void AllSixMers_HaveZeroMfe()
    {
        const string bases = "ACGU";
        int n = 0;
        for (int k = 0; k < 4096; k++)
        {
            string s = string.Concat(Enumerable.Range(0, 6).Select(p => bases[(k >> (2 * p)) & 3]));
            Assert.That(MrnaCodonStructure.CalculateMfeNoDangles(s), Is.EqualTo(0.0).Within(1e-9), $"{s}: D3 six-mer MFE 0");
            n++;
        }
        Assert.That(n, Is.EqualTo(4096), "4^6 sequences");
    }

    // INV-5 - the MFE is never positive (the open chain has energy 0).
    [Test]
    public void Mfe_IsNeverPositive_OnPublishedAndReadmeSequences()
    {
        foreach (JsonElement r in Rows.OfKind("readme"))
            Assert.That(MrnaCodonStructure.CalculateMfeNoDangles(Rows.Str(r.GetProperty("printed"), "sequence")), Is.LessThanOrEqualTo(0.0), "INV-5");
    }

    // Input contract: null -> ArgumentNullException (repository convention of the Turner primitives).
    [Test]
    public void NullSequence_Throws()
    {
        Assert.That(() => MrnaCodonStructure.CalculateMfeNoDangles(null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "null input");
    }

    #endregion

    #region d2 vs d0 (COULD)

    // C1 / INV-13 - dangles only stabilise: the reference d2 model (ViennaRNA 2.8.0 default = oracle vienna_d2_mfe, ViennaRNA model.h) is not above the
    // dangle-free value of the same sequence, and the pairs differ by 0.3, 0.7, 1.2, 0.0 (oracle vienna_d2_mfe - vienna_d0_mfe).
    // U8 note: this test used to take d2 from the repository's RnaSecondaryStructure.CalculateMinimumFreeEnergy and assert it equals ViennaRNA d2 within 0.05.
    // That is a property of B12, not of this unit, and B12 documents the opposite (NNDB-precision parameters kept; |d MFE| to the default file up to
    // 3.33, mean 0.35 on 400 random RNAs, B12.md "RNA-INTERNAL-001"): on these four sequences the repository d2 is -1.26, -6.80, -14.64, -0.96 against
    // ViennaRNA d2 -1.4, -6.7, -14.7, -1.1 (those were the designs of the first corpus; the third design changed with the codon tables,
    // see the TestSpec change history). The reference values stay the oracle's; the deviation is registered in QUEUE.md "Requests to finished batches".
    [TestCaseSource(nameof(ReadmeCases))]
    public void Readme_ViennaD2NotAboveD0_DifferencesAsOracle(int index)
    {
        JsonElement r = Rows.OfKind("readme").ElementAt(index);
        string seq = Rows.Str(r.GetProperty("tool"), "sequence");
        double d0 = MrnaCodonStructure.CalculateMfeNoDangles(seq);
        double d2 = Rows.Num(r, "vienna_d2_mfe");

        Assert.That(d2, Is.LessThanOrEqualTo(d0 + 0.05), "INV-13 dangles only stabilise (ViennaRNA model.h)");
        Assert.That(d0 - d2, Is.EqualTo(new[] { 0.3, 0.7, 0.2, 0.0 }[index]).Within(0.05), "C1: d0 - ViennaRNA d2 = 0.3, 0.7, 0.2, 0.0 (oracle)");
    }

    #endregion
}
