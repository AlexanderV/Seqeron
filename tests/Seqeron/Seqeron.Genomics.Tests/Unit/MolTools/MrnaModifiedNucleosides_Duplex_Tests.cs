// MRNA-MODNUC-001 - Psi-A nearest-neighbour parameters and the duplex free-energy prediction
// (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-MODNUC-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-MODNUC-001.md
// Oracle:   tools/review/oracles/B32/mrna_modnuc_oracle.py -> TestData/MrnaModNuc/mrna_modnuc_oracle.jsonl.gz
// Source: Hudson GA, Bloomingdale RJ, Znosko BM (2013). RNA 19:1474 (Tables 1 and 3, Methods). https://doi.org/10.1261/rna.039610.113
//         Hopfinger MC, Kirkpatrick CC, Znosko BM (2020). NAR 48:8901 (Table 1, Watson-Crick column from Xia 1998). https://doi.org/10.1093/nar/gkaa654

using System.Text.Json;
using Seqeron.Genomics.MolTools;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaModifiedNucleosides_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaModifiedNucleosides_Duplex_Tests
{
    private const double BodyKelvin = 310.15;

    /// <summary>A Table 1 top strand with Psi written as 'P' -> (strand with U, Psi modification at every P).</summary>
    private static (string Top, List<NucleosideModification> Mods) Parse(string topWithP)
    {
        var mods = new List<NucleosideModification>();
        for (int i = 0; i < topWithP.Length; i++)
            if (topWithP[i] == 'P') mods.Add(new NucleosideModification(i, ModifiedNucleoside.Pseudouridine));
        return (topWithP.Replace('P', 'U'), mods);
    }

    public static IEnumerable<TestCaseData> DuplexRows()
    {
        foreach (var r in Rows.OfKind("duplex_pred"))
            yield return new TestCaseData(Rows.Str(r, "top")).SetName($"PredictDuplexFreeEnergy_Table1_{Rows.Str(r, "top")}");
    }

    private static JsonElement DuplexRow(string top) => Rows.OfKind("duplex_pred").Single(r => Rows.Str(r, "top") == top);

    #region Table 3 data (M1, M2)

    // M1 - the 8 stacks + terminal equal Table 3 dG37 exactly (the oracle rows are the transcription of the paper's table image)
    [Test]
    public void Table3_StackEnergies_EqualPublishedValues()
    {
        var stacks = MrnaModifiedNucleosideParameters.PseudouridineStackEnergies;
        var rows = Rows.OfKind("table3").Where(r => Rows.Str(r, "key") != "terminal").ToList();

        Assert.That(rows, Has.Count.EqualTo(8), "Hudson 2013 Table 3 has eight Psi-A doublets");
        Assert.That(stacks, Has.Count.EqualTo(8), "exactly the eight doublets");
        foreach (var r in rows)
        {
            string key = Rows.Str(r, "key");
            Assert.That(stacks.ContainsKey(key), Is.True, $"key {key} (5'-XY-3'/3'-X'Y'-5', P = Psi)");
            Assert.That(stacks[key], Is.EqualTo(Rows.Num(r, "dG37")).Within(1e-12), $"Hudson 2013 Table 3 dG37 of {key}");
        }
    }

    // M1 - literal values of Table 3 (kcal/mol), independent of the corpus
    [TestCase("AP/UA", -2.80)]
    [TestCase("CP/GA", -2.77)]
    [TestCase("GP/CA", -3.29)]
    [TestCase("UP/AA", -1.62)]
    [TestCase("PA/AU", -2.10)]
    [TestCase("PC/AG", -2.49)]
    [TestCase("PG/AC", -2.20)]
    [TestCase("PU/AA", -2.74)]
    public void Table3_Stack_EqualsPublishedValue(string key, double expected)
    {
        Assert.That(MrnaModifiedNucleosideParameters.PseudouridineStackEnergies[key], Is.EqualTo(expected).Within(1e-12), "Hudson 2013 Table 3");
    }

    [Test]
    public void Table3_TerminalPenalty_Is031()
    {
        double terminal = Rows.Num(Rows.OfKind("table3").Single(r => Rows.Str(r, "key") == "terminal"), "dG37");

        Assert.That(MrnaModifiedNucleosideParameters.PseudouridineTerminalPenalty, Is.EqualTo(0.31).Within(1e-12), "Hudson 2013: 0.31 kcal/mol");
        Assert.That(MrnaModifiedNucleosideParameters.PseudouridineTerminalPenalty, Is.EqualTo(terminal).Within(1e-12), "oracle table3 terminal row");
    }

    // M2 / INV-6 - dG = dH - T dS (Eq. 4) within 0.03 for the nine rows, T = 310.15 K
    [Test]
    public void Table3_ThermodynamicConsistency_DgEqualsDhMinusTds()
    {
        var rows = Rows.OfKind("table3");
        Assert.That(rows, Has.Count.EqualTo(9), "8 stacks + terminal");

        foreach (var r in rows)
        {
            string key = Rows.Str(r, "key");
            double dg = key == "terminal"
                ? MrnaModifiedNucleosideParameters.PseudouridineTerminalPenalty
                : MrnaModifiedNucleosideParameters.PseudouridineStackEnergies[key];
            double fromDhDs = Rows.Num(r, "dH") - BodyKelvin * Rows.Num(r, "dS") / 1000.0;

            Assert.That(dg, Is.EqualTo(fromDhDs).Within(0.03), $"Hudson 2013 Eq. 4 for {key}");
        }
    }

    #endregion

    #region PredictDuplexFreeEnergy (M3, M4, M5)

    // M3 - the 24 melted duplexes of Table 1: prediction = published predicted dG37 (published as -dG37) within 0.011 (two-decimal rounding)
    [TestCaseSource(nameof(DuplexRows))]
    public void PredictDuplexFreeEnergy_Table1Duplex_EqualsPublishedPrediction(string topWithP)
    {
        var row = DuplexRow(topWithP);
        var (top, mods) = Parse(topWithP);

        double predicted = MrnaModifiedNucleosides.PredictDuplexFreeEnergy(top, mods);

        Assert.That(predicted, Is.EqualTo(Rows.Num(row, "published_pred_dG37")).Within(0.011),
            $"Hudson 2013 Table 1 predicted dG37 of {topWithP}");
    }

    [Test]
    public void PredictDuplexFreeEnergy_Table1_HasTwentyFourDuplexes()
    {
        Assert.That(Rows.OfKind("duplex_pred"), Has.Count.EqualTo(24), "16 internal + 8 terminal (Table 1)");
    }

    // M3 - named examples from the TestSpec
    [TestCase("CGAPACG", -10.12)]
    [TestCase("GCGCAP", -9.71)]
    [TestCase("PAGCGC", -8.99)]
    public void PredictDuplexFreeEnergy_NamedExamples(string topWithP, double published)
    {
        var (top, mods) = Parse(topWithP);

        Assert.That(MrnaModifiedNucleosides.PredictDuplexFreeEnergy(top, mods), Is.EqualTo(published).Within(0.011), "Hudson 2013 Table 1");
    }

    // M4 - CGAPACG / GCUAUGC written out: CG -2.36, GA -2.35, A-Psi -2.80, Psi-A -2.10, AC -2.24, CG -2.36 (Xia WC values from Hopfinger 2020 Table 1; Table 3) + 4.09
    [Test]
    public void PredictDuplexFreeEnergy_HandComputation_CgaPsiAcg()
    {
        double expected = -2.36 - 2.35 - 2.80 - 2.10 - 2.24 - 2.36 + 4.09;

        double predicted = MrnaModifiedNucleosides.PredictDuplexFreeEnergy("CGAUACG",
            [new NucleosideModification(3, ModifiedNucleoside.Pseudouridine)]);

        Assert.That(expected, Is.EqualTo(-10.12).Within(1e-9), "the written sum is the published prediction (Evidence E1.8)");
        Assert.That(predicted, Is.EqualTo(expected).Within(1e-9), "Hudson 2013 Eq. 5");
    }

    // M4 - terminal Psi-A: GCGCA-Psi = GC -3.42, CG -2.36, GC -3.42, CA/GU -2.11, A-Psi -2.80 + 4.09 + 0.31 = -9.71
    [Test]
    public void PredictDuplexFreeEnergy_HandComputation_TerminalPsiA()
    {
        double expected = -3.42 - 2.36 - 3.42 - 2.11 - 2.80 + 4.09 + 0.31;

        double predicted = MrnaModifiedNucleosides.PredictDuplexFreeEnergy("GCGCAU",
            [new NucleosideModification(5, ModifiedNucleoside.Pseudouridine)]);

        Assert.That(expected, Is.EqualTo(-9.71).Within(1e-9), "Evidence E1.8");
        Assert.That(predicted, Is.EqualTo(expected).Within(1e-9), "terminal Psi-A penalty 0.31 replaces 0.45");
    }

    // M5 / INV-7 - no modification: 4.09 + sum of WC nearest neighbours (Xia 1998): CG -2.36, GA -2.35, AU -1.10, UA -1.33, AC -2.24, CG -2.36
    [Test]
    public void PredictDuplexFreeEnergy_NoModification_IsCanonicalXiaPrediction()
    {
        double expected = -2.36 - 2.35 - 1.10 - 1.33 - 2.24 - 2.36 + 4.09;

        Assert.That(MrnaModifiedNucleosides.PredictDuplexFreeEnergy("CGAUACG", []), Is.EqualTo(expected).Within(1e-9),
            "Hopfinger 2020 Table 1 (Xia 1998) + initiation 4.09");
        Assert.That(expected, Is.EqualTo(-7.65).Within(1e-9));
    }

    // M5 / INV-7 - 0.45 per terminal U-A pair: UCGCGA (self-complementary, U-A and A-U ends): UC/AG -2.35, CG -2.36, GC -3.42, CG -2.36, GA -2.35 + 4.09 + 2 x 0.45
    [Test]
    public void PredictDuplexFreeEnergy_NoModification_TerminalUaPairs_CostPointFourFiveEach()
    {
        double expected = -2.35 - 2.36 - 3.42 - 2.36 - 2.35 + 4.09 + 2 * 0.45;

        Assert.That(MrnaModifiedNucleosides.PredictDuplexFreeEnergy("UCGCGA", []), Is.EqualTo(expected).Within(1e-9),
            "Xia 1998 terminal AU penalty 0.45 per U-A end");
    }

    // Psi replaces U: a duplex with Psi is more stable than the canonical one (all 24 duplexes: Table 2)
    [TestCaseSource(nameof(DuplexRows))]
    public void PredictDuplexFreeEnergy_Psi_IsMoreStableThanUnmodified(string topWithP)
    {
        var (top, mods) = Parse(topWithP);

        double withPsi = MrnaModifiedNucleosides.PredictDuplexFreeEnergy(top, mods);
        double plain = MrnaModifiedNucleosides.PredictDuplexFreeEnergy(top, []);

        Assert.That(withPsi, Is.LessThan(plain), "Hudson 2013 Table 2: every duplex is more stable with Psi-A");
    }

    // C3 - observed vs predicted within 0.5 kcal/mol for the 24 duplexes (paper: average 0.15)
    [TestCaseSource(nameof(DuplexRows))]
    public void PredictDuplexFreeEnergy_Table1_WithinHalfKcalOfObserved(string topWithP)
    {
        var row = DuplexRow(topWithP);
        var (top, mods) = Parse(topWithP);

        double predicted = MrnaModifiedNucleosides.PredictDuplexFreeEnergy(top, mods);

        Assert.That(predicted, Is.EqualTo(Rows.Num(row, "observed_dG37")).Within(0.5), "Hudson 2013 Results: prediction quality (observed vs predicted)");
    }

    // S4 - lower case / DNA input
    [Test]
    public void PredictDuplexFreeEnergy_LowerCaseDna_SameAsRna()
    {
        var mods = new[] { new NucleosideModification(3, ModifiedNucleoside.Pseudouridine) };

        Assert.That(MrnaModifiedNucleosides.PredictDuplexFreeEnergy("cgatacg", mods),
            Is.EqualTo(MrnaModifiedNucleosides.PredictDuplexFreeEnergy("CGAUACG", mods)).Within(1e-12), "A6");
    }

    // S5 - null arguments
    [Test]
    public void PredictDuplexFreeEnergy_NullArguments_ThrowArgumentNull()
    {
        Assert.That(() => MrnaModifiedNucleosides.PredictDuplexFreeEnergy(null!, []), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "top strand");
        Assert.That(() => MrnaModifiedNucleosides.PredictDuplexFreeEnergy("CGAUACG", null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "modifications");
    }

    // M16 - validation is applied
    [Test]
    public void PredictDuplexFreeEnergy_PsiOnNonUridine_Throws()
    {
        Assert.That(() => MrnaModifiedNucleosides.PredictDuplexFreeEnergy("CGAUACG", [new NucleosideModification(0, ModifiedNucleoside.Pseudouridine)]),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "position 0 is C");
    }

    // M17 / A7 - m1Psi, m5C and 5moU have no opened experimental NN set: refused, never approximated
    [TestCase(ModifiedNucleoside.N1MethylPseudouridine, 3)]
    [TestCase(ModifiedNucleoside.FiveMethoxyuridine, 3)]
    [TestCase(ModifiedNucleoside.FiveMethylcytidine, 0)]
    public void PredictDuplexFreeEnergy_UnsupportedModification_ThrowsNotSupported(ModifiedNucleoside n, int position)
    {
        var ex = Assert.Throws<NotSupportedException>(() =>
            MrnaModifiedNucleosides.PredictDuplexFreeEnergy("CGAUACG", [new NucleosideModification(position, n)]),
            "BLOCKED record, A7: no experimental nearest-neighbour source was opened");
        Assert.That(ex!.Message, Is.Not.Empty, "the message names the missing source");
    }

    #endregion
}
