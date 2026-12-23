// MRNA-CODON-STRUCT-001 - relative adaptiveness, sum ln w and CAI of a coding sequence (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-CODON-STRUCT-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-CODON-STRUCT-001.md
// Oracle:   tools/review/oracles/B32/mrna_codon_struct_oracle.py (TestData/MrnaCodonStruct/mrna_codon_struct_oracle.jsonl.gz)
// Source: Zhang H et al. (2023) Nature 621:396, Methods eq. 3 and 5. https://doi.org/10.1038/s41586-023-06127-z
//         Sharp PM, Li WH (1987) NAR 15:1281 (CAI). https://doi.org/10.1093/nar/15.3.1281
//         LinearDesign reference implementation, Codon::calc_cai: geometric mean over ALL codons incl. Met, Trp and stop.
//         https://github.com/LinearDesignSoftware/LinearDesign

using System.Text.Json;
using CodonUsageTable = Seqeron.Genomics.MolTools.CodonOptimizer.CodonUsageTable;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaCodonStructure_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaCodonStructure_CalculateCai_Tests
{
    /// <summary>CAI is printed to 3 decimals (README / Supplementary Tables).</summary>
    private const double Cai3 = 5e-4 + 1e-9;

    private static double W(string codon, CodonUsageTable table) =>
        Math.Exp(MrnaCodonStructure.CalculateSumLogAdaptiveness(codon, table));

    #region CalculateSumLogAdaptiveness / relative adaptiveness w = f / f_max

    // M1 - w of single codons from the human table (D2, D3): GCG 0.275, GAU 0.85185, ACG 0.33333, AAA 0.72414, AAG 1, UAA 0.53846, UAG 0.38462, UGA 1, AUG 1, UGG 1.
    [TestCase("GCG", 0.275)]
    [TestCase("GAU", 0.85185)]
    [TestCase("ACG", 0.33333)]
    [TestCase("AAA", 0.72414)]
    [TestCase("AAG", 1.0)]
    [TestCase("UAA", 0.53846)]
    [TestCase("UAG", 0.38462)]
    [TestCase("UGA", 1.0)]
    [TestCase("AUG", 1.0)]
    [TestCase("UGG", 1.0)]
    public void RelativeAdaptiveness_HumanHandValues(string codon, double expected)
    {
        Assert.That(W(codon, Rows.Table("human")), Is.EqualTo(expected).Within(5e-6), $"{codon}: w = f / f_max (D2/D3, Zhang eq. 3; stop codons form a family)");
    }

    // M1 - all 64 w of both tables equal the oracle table.w (which is f / max f of the synonymous family, incl. the stop family).
    [TestCase("human")]
    [TestCase("yeast")]
    public void RelativeAdaptiveness_All64Codons_EqualOracle(string name)
    {
        CodonUsageTable table = Rows.Table(name);
        var codons = Rows.Codons(name).ToList();

        Assert.That(codons, Has.Count.EqualTo(64), "the tool's table has exactly 64 codons (Ev-Impl#2)");
        foreach (var (codon, aa, _, w) in codons)
            Assert.That(W(codon, table), Is.EqualTo(w).Within(1e-9), $"{name} {codon} ({aa}): oracle table.w");
    }

    // M1 / INV-8 - Met and Trp are single-codon families: w = 1, ln w = 0 (Ev-Corner#7).
    [Test]
    public void SingleCodonFamilies_HaveZeroLogAdaptiveness()
    {
        foreach (string name in new[] { "human", "yeast" })
        {
            CodonUsageTable t = Rows.Table(name);
            Assert.That(MrnaCodonStructure.CalculateSumLogAdaptiveness("AUGUGG", t), Is.EqualTo(0.0).Within(1e-12), $"{name}: Met/Trp ln w = 0");
        }
    }

    // M2 / D2 - AUGAACGAUACGGAGGCGAUC (human): sum ln w = ln 0.85185 + ln 0.33333 + ln 0.275 = -2.54994; CAI = exp(-2.54994 / 7) = 0.695.
    [Test]
    public void ReadmeExample_SumLogAndCai_HandComputation()
    {
        CodonUsageTable human = Rows.Table("human");
        const string seq = "AUGAACGAUACGGAGGCGAUC";

        Assert.That(MrnaCodonStructure.CalculateSumLogAdaptiveness(seq, human), Is.EqualTo(-2.54994).Within(1e-4), "D2: -0.16034 - 1.09861 - 1.29098");
        Assert.That(MrnaCodonStructure.CalculateCai(seq, human), Is.EqualTo(0.695).Within(Cai3), "D2 / README printed CAI 0.695 (all 7 codons, Met included, A5)");
    }

    // M2 - the four README sequences with their tables: CAI 0.695, 0.910, 0.979 (stop UGA scored), 0.670 (oracle readme.cai_independent).
    [Test]
    public void ReadmeSequences_CaiEqualsPrintedAndIndependent()
    {
        double[] expected = [0.695, 0.910, 0.979, 0.670];
        int i = 0;
        foreach (JsonElement r in Rows.OfKind("readme"))
        {
            string seq = Rows.Str(r.GetProperty("printed"), "sequence");
            double cai = MrnaCodonStructure.CalculateCai(seq, Rows.Table(Rows.Str(r, "table")));
            Assert.That(cai, Is.EqualTo(expected[i]).Within(Cai3), $"README {i}: printed CAI (Ev-Impl#9)");
            Assert.That(cai, Is.EqualTo(Rows.Num(r, "cai_independent")).Within(Cai3), $"README {i}: independent CAI (oracle readme.cai_independent)");
            i++;
        }
    }

    // M2 - the stop codon is scored: README example 3 ends in UGA (w = 1), replacing it by UAA (w = 0.53846) lowers sum ln w by 0.61904 (D3).
    [Test]
    public void StopCodon_IsScored()
    {
        CodonUsageTable human = Rows.Table("human");
        double withUga = MrnaCodonStructure.CalculateSumLogAdaptiveness("AAGUGA", human);
        double withUaa = MrnaCodonStructure.CalculateSumLogAdaptiveness("AAGUAA", human);

        Assert.That(withUga, Is.EqualTo(0.0).Within(1e-12), "D3: ln w(AAG) = ln w(UGA) = 0");
        Assert.That(withUaa, Is.EqualTo(Math.Log(0.28 / 0.52)).Within(1e-9), "D3: ln w(UAA) = ln(0.28/0.52) = -0.61904");
    }

    // INV-8 - 0 < CAI <= 1; CAI = 1 iff every codon is the most frequent of its family.
    [Test]
    public void Cai_BoundsAndMaximum()
    {
        CodonUsageTable human = Rows.Table("human");
        Assert.That(MrnaCodonStructure.CalculateCai(Rows.MaxCaiCoding("MNDTEAI", "human"), human), Is.EqualTo(1.0).Within(1e-12), "INV-8: most frequent codons -> CAI 1");
        double c = MrnaCodonStructure.CalculateCai("AUGAACGAUACGGAGGCGAUC", human);
        Assert.That(c, Is.GreaterThan(0.0).And.LessThan(1.0), "INV-8: 0 < CAI < 1 when a codon is not the most frequent");
    }

    #endregion

    #region Consistency with Design (S7) and published CAI (S9)

    // S7 / INV-1 - Design(...).Objective == CalculateObjective(Sequence); Cai == CalculateCai; SumLogAdaptiveness = sum of single-codon ln w.
    [TestCase("MPNTLACP", 3.0)]
    [TestCase("MNDTEAI", 0.3)]
    [TestCase("MHCRLAGK*", 1.0)]
    public void Design_IsConsistentWithCalculators(string protein, double lambda)
    {
        CodonUsageTable human = Rows.Table("human");
        JointDesignResult d = MrnaCodonStructure.Design(protein, human, lambda);
        double sum = Enumerable.Range(0, d.Sequence.Length / 3).Sum(i => MrnaCodonStructure.CalculateSumLogAdaptiveness(d.Sequence.Substring(3 * i, 3), human));

        Assert.That(d.Objective, Is.EqualTo(MrnaCodonStructure.CalculateObjective(d.Sequence, human, lambda)).Within(1e-9), "INV-1: Objective = Mfe - lambda sum ln w (Zhang eq. 5)");
        Assert.That(d.Objective, Is.EqualTo(d.Mfe - lambda * d.SumLogAdaptiveness).Within(1e-9), "INV-1 record identity");
        Assert.That(d.Cai, Is.EqualTo(MrnaCodonStructure.CalculateCai(d.Sequence, human)).Within(1e-12), "S7: Cai delegate");
        Assert.That(d.SumLogAdaptiveness, Is.EqualTo(sum).Within(1e-9), "S7: sum ln w is additive over codons (Zhang eq. 5)");
        Assert.That(d.Cai, Is.EqualTo(Math.Exp(d.SumLogAdaptiveness / protein.Length)).Within(1e-12), "Zhang eq. 3: CAI = exp(mean ln w) over all codons");
    }

    // CalculateObjective - the definition: CalculateMfeNoDangles(cds) - lambda * CalculateSumLogAdaptiveness(cds, table) (TestSpec section 2).
    [Test]
    public void CalculateObjective_IsMfeMinusLambdaSumLog()
    {
        CodonUsageTable human = Rows.Table("human");
        const string seq = "AUGCCAAACACCCUGGCAUGCCCC";

        Assert.That(MrnaCodonStructure.CalculateObjective(seq, human, 3.0),
            Is.EqualTo(MrnaCodonStructure.CalculateMfeNoDangles(seq) - 3.0 * MrnaCodonStructure.CalculateSumLogAdaptiveness(seq, human)).Within(1e-9),
            "Zhang eq. 5: MFE - lambda sum ln w");
        Assert.That(MrnaCodonStructure.CalculateObjective(seq, human, 0.0), Is.EqualTo(-6.0).Within(0.005), "lambda 0: pure MFE (README -6.00)");
    }

    // S9 - CAI of the 16 published sequences with the human table equals the published CAI to 3 decimals (Supp. Tables 2-3; BNT 0.946).
    [Test]
    public void Published_CaiEqualsPublishedValue()
    {
        CodonUsageTable human = Rows.Table("human");
        foreach (JsonElement r in Rows.Published)
        {
            string id = Rows.Str(r, "id");
            double cai = MrnaCodonStructure.CalculateCai(Rows.Str(r, "sequence"), human);
            Assert.That(cai, Is.EqualTo(Rows.Num(r, "publishedCai")).Within(Cai3), $"{id}: published CAI (Supp. Tables 2-3; human table, all codons scored)");
        }
    }

    // S9 - the spike designs a-h and BNT encode one protein (1,273 aa), the seven gE sequences another (623 aa).
    [Test]
    public void Published_SequencesTranslateToTheirProtein()
    {
        string spike = Rows.Translate(Rows.PublishedSequence("Sequence A"));
        string ge = Rows.Translate(Rows.PublishedSequence("gE-A"));

        Assert.That(spike, Has.Length.EqualTo(1273), "SARS-CoV-2 spike, 1,273 aa (Zhang main text; 3,819 nt, stop not included)");
        Assert.That(ge, Has.Length.EqualTo(623), "VZV gE designs, 1,869 nt (Supp. Table 3)");
        foreach (string id in new[] { "Sequence B", "Sequence C", "Sequence D", "Sequence E", "Sequence F", "Sequence G", "Sequence H", "BNT" })
            Assert.That(Rows.Translate(Rows.PublishedSequence(id)), Is.EqualTo(spike), $"{id}: same spike protein (Supp. Table 2)");
        foreach (string id in new[] { "gE-B", "gE-C", "gE-D", "gE-E", "gE-Ther", "gE-WT" })
            Assert.That(Rows.Translate(Rows.PublishedSequence(id)), Is.EqualTo(ge), $"{id}: same gE protein (Supp. Table 3)");
    }

    // S10 - the spike design a evaluates to the published objective at lambda 0 (= MFE -2287.3) and encodes a spike with the paper's counts.
    [Test]
    public void Published_SpikeDesignA_ObjectiveAtLambdaZeroEqualsPublishedMfe()
    {
        string a = Rows.PublishedSequence("Sequence A");
        double publishedMfe = Rows.Num(Rows.Published.Single(r => Rows.Str(r, "id") == "Sequence A"), "publishedMfe");

        Assert.That(MrnaCodonStructure.CalculateObjective(a, Rows.Table("human"), 0.0), Is.EqualTo(publishedMfe).Within(0.05), "S10: published -2287.3 (Supp. Table 2)");
    }

    #endregion
}
