// MRNA-STABILITY-001 - translation-efficiency descriptors (CAI, AUP_init,14, GC) - descriptors only, no composite score (A6)
// (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-STABILITY-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-STABILITY-001.md
// Oracle:   tools/review/oracles/B32/mrna_stability_oracle.py -> TestData/MrnaStability/mrna_stability_oracle.jsonl.gz
// Source: Wayment-Steele HK et al. (2021) Nucleic Acids Res 49:10604, eq. 3 (CAI = geometric mean of the relative usage frequency) and AUP_init,14.
//         https://doi.org/10.1093/nar/gkab764
//         Sharp PM, Li WH (1987) NAR 15:1281. https://doi.org/10.1093/nar/15.3.1281 (via docs/Evidence/CODON-OPT-001-Evidence.md)
// ASSUMPTIONS of the TestSpec (A4, A6, A10): their tests carry Category("Assumption").

using System.Text.Json;
using Seqeron.Genomics.MolTools;
using CodonUsageTable = Seqeron.Genomics.MolTools.CodonOptimizer.CodonUsageTable;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaStability_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaStability_Translation_Tests
{
    /// <summary>Two-amino-acid table of the hand example: Lys (AAA 0.3, AAG 0.7) and Phe (UUU 0.6, UUC 0.4) usage fractions.</summary>
    private static CodonUsageTable HandTable() => CodonOptimizer.CreateCodonUsageTable("hand-2aa", new Dictionary<string, double>
    {
        ["AAA"] = 0.3,
        ["AAG"] = 0.7,
        ["UUU"] = 0.6,
        ["UUC"] = 0.4,
    });

    public static IEnumerable<TestCaseData> ConstructRows()
    {
        foreach (var r in Rows.OfKind("construct"))
            yield return new TestCaseData(r).SetName($"Construct_{Rows.Title(r)}");
    }

    #region CAI component (M13, INV-11)

    // M13 - hand example: w = f / f_max within the synonymous family: w(AAA) = 0.3/0.7, w(AAG) = 1, w(UUU) = 1, w(UUC) = 0.4/0.6;
    // CDS AAA UUC AAG UUU AAG UUC: CAI = (w_AAA * w_UUC * 1 * 1 * 1 * w_UUC)^(1/6) = ((3/7) * (2/3) * (2/3))^(1/6) = (4/21)^(1/6)  (Wayment-Steele eq. 3)
    [Test]
    public void EstimateTranslationDescriptors_Cai_HandExample()
    {
        const string cds = "AAAUUCAAGUUUAAGUUC";
        double expected = Math.Pow((0.3 / 0.7) * (0.4 / 0.6) * (0.4 / 0.6), 1.0 / 6.0);

        var d = MrnaStability.EstimateTranslationDescriptors(null, cds, HandTable());

        Assert.That(expected, Is.EqualTo(Math.Pow(4.0 / 21.0, 1.0 / 6.0)).Within(1e-15), "hand arithmetic: (3/7)(2/3)(2/3) = 4/21");
        Assert.That(d.Cai, Is.EqualTo(expected).Within(1e-12), "eq. 3: geometric mean of the relative codon usage (hand value 0.7586...)");
        Assert.That(d.CodonCount, Is.EqualTo(6), "18 nt = 6 codons");
        Assert.That(d.GcFraction, Is.EqualTo(4.0 / 18.0).Within(1e-12), "G in AAG x 2 + C in UUC x 2 = 4 of 18 nt");
    }

    // M13 / INV-11 - Cai equals the repo's validated CodonOptimizer.CalculateCAI on three construct CDS (human table), 0 < CAI <= 1
    [TestCase(0)]
    [TestCase(11)]
    [TestCase(23)]
    public void EstimateTranslationDescriptors_Cai_EqualsCodonOptimizerOnConstructCds(int index)
    {
        var row = Rows.OfKind("construct")[index];
        string cds = Rows.Str(row, "cds");
        var table = CodonOptimizer.Human;

        var d = MrnaStability.EstimateTranslationDescriptors(null, cds, table);

        Assert.That(d.Cai, Is.EqualTo(CodonOptimizer.CalculateCAI(cds, table)), $"{Rows.Title(row)}: INV-11 (reuse, no re-implementation)");
        Assert.That(d.Cai, Is.GreaterThan(0.0).And.LessThanOrEqualTo(1.0), "INV-11: 0 < CAI <= 1");
        Assert.That(d.CodonCount, Is.EqualTo(cds.Length / 3), "621 nt = 207 codons");
    }

    // A6 - descriptors only: AupInit14 is the AUP_init,14 of the UTR5 + CDS context (UTR length = CDS start), not a composite score
    [Test]
    [Category("Assumption")]
    public void EstimateTranslationDescriptors_AupInit14_UsesTheUtrContext()
    {
        var row = Rows.OfKind("construct")[0];
        string construct = Rows.Str(row, "construct");
        int start = Rows.Int(row, "cds_start");
        string utr5 = construct[..start];
        string cds = Rows.Str(row, "cds");

        var d = MrnaStability.EstimateTranslationDescriptors(utr5, cds, CodonOptimizer.Human);

        Assert.That(d.AupInit14, Is.EqualTo(MrnaStability.CalculateAupInit(utr5 + cds, utr5.Length)).Within(1e-12), "section 2: CalculateAupInit(utr5 + cds, utr5.Length)");
    }

    // A6 - without a 5'UTR the window starts at the first CDS nucleotide
    [Test]
    [Category("Assumption")]
    public void EstimateTranslationDescriptors_AupInit14_NullUtrMeansWindowAtPositionZero()
    {
        string cds = Rows.Str(Rows.OfKind("construct")[0], "cds");

        var d = MrnaStability.EstimateTranslationDescriptors(null, cds, CodonOptimizer.Human);

        Assert.That(d.AupInit14, Is.EqualTo(MrnaStability.CalculateAupInit(cds, 0)).Within(1e-12), "no UTR: CDS start = 0");
    }

    #endregion

    #region AUP_init,14 in the full construct context (U8 finding F-U8f-1)

    // Wayment-Steele 2021: AUP_init,14 is evaluated "in the presence of our model UTRs" (5' and 3'); the corpus value (`vienna_sup_first14_in_hbb`, 883-nt construct,
    // M12) is the whole construct. AssessStability holds all three parts and must report the AUP_init,14 of that fold, the same number as CalculateAupInit(construct, utr5.Length)
    // and as the window mean of its own Unpaired profile. Short row 14: the 3'-end context moves the window mean from 0.289 (5'UTR + CDS fold) to 0.546 (ViennaRNA 2.8.0).
    [Test]
    public void AssessStability_AupInit14_IsTheFullConstructContextValue()
    {
        string seq = Rows.Str(Rows.OfKind("short").Single(r => Rows.Int(r, "id") == 14), "sequence");
        string utr5 = seq[..20], cds = seq[20..80], utr3 = seq[80..];

        var report = MrnaStability.AssessStability(cds, utr5, utr3, CodonOptimizer.Human);

        double window = report.Unpaired.PUnpaired.Skip(utr5.Length).Take(14).Average();
        Assert.That(report.Translation.AupInit14, Is.EqualTo(window).Within(1e-12), "the report's AUP_init,14 is the mean of the report's own profile over the first 14 CDS nucleotides");
        Assert.That(report.Translation.AupInit14, Is.EqualTo(MrnaStability.CalculateAupInit(seq, utr5.Length)).Within(1e-12), "same as CalculateAupInit of the whole construct (M12 definition)");
        Assert.That(report.Translation.AupInit14, Is.Not.EqualTo(MrnaStability.CalculateAupInit(utr5 + cds, utr5.Length)).Within(0.05), "non-vacuous: the 3'UTR changes the value");
    }

    [Test]
    public void EstimateTranslationDescriptors_WithUtr3_UsesTheFullConstructContext()
    {
        string seq = Rows.Str(Rows.OfKind("short").Single(r => Rows.Int(r, "id") == 14), "sequence");
        string utr5 = seq[..20], cds = seq[20..80], utr3 = seq[80..];

        var d = MrnaStability.EstimateTranslationDescriptors(utr5, cds, CodonOptimizer.Human, utr3);

        Assert.That(d.AupInit14, Is.EqualTo(MrnaStability.CalculateAupInit(seq, utr5.Length)).Within(1e-12), "5'UTR + CDS + 3'UTR fold, window at the CDS start");
    }

    // The window is the first 14 nucleotides of the CDS: a CDS shorter than 14 nt has no such window, whatever the UTRs (the parameter named in the error is the CDS).
    [Test]
    [Category("Assumption")]
    public void EstimateTranslationDescriptors_CdsShorterThanTheWindow_ThrowsOnTheCds()
    {
        string utr = new string('A', 40);

        var ex = Assert.Throws<ArgumentOutOfRangeException>(() => MrnaStability.EstimateTranslationDescriptors(utr, "AUGAAAUAA", CodonOptimizer.Human, utr));

        Assert.That(ex!.ParamName, Is.EqualTo("cds"), "A5: the first 14 CDS nucleotides must exist; the UTRs do not substitute for them");
    }

    #endregion

    #region Published CAI cross-check (C1)

    // C1 - the authors' CAI (their codon table is not stated in the opened sources) vs the repo CAI with the human table, within 0.05, informational (A10)
    [TestCaseSource(nameof(ConstructRows))]
    [Category("Assumption")]
    public void EstimateTranslationDescriptors_Cai_IsCloseToThePublishedValue(JsonElement row)
    {
        string cds = Rows.Str(row, "cds");

        var d = MrnaStability.EstimateTranslationDescriptors(null, cds, CodonOptimizer.Human);

        double published = Rows.Num(Rows.Node(row, "published"), "cai");
        TestContext.Out.WriteLine($"{Rows.Title(row)}: CAI {d.Cai:F4} vs published {published:F4}");
        if (Math.Abs(d.Cai - published) > 0.05)
            Assert.Warn($"{Rows.Title(row)}: CAI {d.Cai:F3} differs from the published {published:F3} by more than 0.05 (their codon table is not stated; informational, A10)");
        Assert.That(d.Cai, Is.InRange(0.0, 1.0), "INV-11");
    }

    #endregion
}
