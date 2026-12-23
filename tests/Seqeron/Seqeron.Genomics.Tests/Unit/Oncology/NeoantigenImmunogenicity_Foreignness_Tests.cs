// ONCO-IMMUNOGEN-001 — recognition probability R / foreignness (Luksza 2017, Wells 2020)
// Evidence: docs/Evidence/ONCO-IMMUNOGEN-001-Evidence.md  TestSpec: tests/TestSpecs/ONCO-IMMUNOGEN-001.md
// Source: Luksza M et al. (2017) Nature 551:517 (a = 26, k = 4.87); Wells DK et al. (2020) Cell 183:818.
// Oracle: immunogenicity_oracle.jsonl.gz rows `foreignness` (NeoPredPipe computeR run, relative difference 0).

using System.Text.Json;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class NeoantigenImmunogenicity_Foreignness_Tests
{
    private static double Rel(double expected) => Math.Abs(expected) * 1e-12;

    // M5 — R from scores: single score = a -> 0.5; empty -> 0; {45} -> 1; {26,26} -> 2/3 (S2 formula, hand computation).
    [Test]
    public void RecognitionProbability_HandComputedValues()
    {
        Assert.That(NeoantigenImmunogenicity.RecognitionProbability(new double[] { 26 }), Is.EqualTo(0.5).Within(1e-12), "exp(0)/(1+exp(0)) = 1/2");
        Assert.That(NeoantigenImmunogenicity.RecognitionProbability(Array.Empty<double>()), Is.EqualTo(0.0), "no alignment -> R = 0 (NeoPredPipe getR)");
        Assert.That(NeoantigenImmunogenicity.RecognitionProbability(new double[] { 45 }), Is.EqualTo(1.0).Within(1e-12), "exp(4.869*19) >> 1 -> R = 1");
        Assert.That(NeoantigenImmunogenicity.RecognitionProbability(new double[] { 26, 26 }), Is.EqualTo(2.0 / 3.0).Within(1e-12), "2/(1+2)");
    }

    // M6 — 23 oracle peptides vs the 20 epitopes, a 26, k 4.86936.
    [Test]
    public void Foreignness_OracleRows_MatchWithinRelative1e12()
    {
        List<string> epitopes = ImmunogenicityOracle.Epitopes();
        Assert.That(epitopes, Has.Count.EqualTo(20));
        var rows = ImmunogenicityOracle.Rows("foreignness").ToList();
        Assert.That(rows, Has.Count.EqualTo(23));
        foreach (JsonElement r in rows)
        {
            string pep = r.GetProperty("peptide").GetString()!;
            double expected = r.GetProperty("R").GetDouble();
            double got = NeoantigenImmunogenicity.Foreignness(pep, epitopes);
            Assert.That(got, Is.EqualTo(expected).Within(Rel(expected)), $"R({pep}) vs oracle (NeoPredPipe computeR; Evidence S7.1)");
        }
    }

    // RecognitionProbability on the oracle score lists (the per-epitope positive scores).
    [Test]
    public void RecognitionProbability_OracleScoreLists_Match()
    {
        foreach (JsonElement r in ImmunogenicityOracle.Rows("foreignness"))
        {
            var all = ImmunogenicityOracle.Epitopes();
            string pep = r.GetProperty("peptide").GetString()!;
            var scores = all.Select(e => (double)NeoantigenImmunogenicity.BestUngappedAlignment(pep, e).Score).Where(s => s > 0).ToList();
            Assert.That(scores, Has.Count.EqualTo(r.GetProperty("n_positive").GetInt32()), $"{pep}: number of positively aligned epitopes (oracle)");
            Assert.That(scores.Max(), Is.EqualTo(r.GetProperty("max_score").GetInt32()), $"{pep}: best score (oracle)");
            double expected = r.GetProperty("R").GetDouble();
            Assert.That(NeoantigenImmunogenicity.RecognitionProbability(scores), Is.EqualTo(expected).Within(Rel(expected)), $"{pep}: R from scores");
        }
    }

    // M7 — boundary values.
    [TestCase("YLQEITWLL", 0.5, TestName = "Foreignness_BestScoreEqualsA_IsHalf")]
    [TestCase("GSMGFLGTL", 0.0076197710941842, TestName = "Foreignness_Score25_IsBelowHalf")]
    [TestCase("KLVNLTINAN", 0.9923802289058161, TestName = "Foreignness_Score27_IsAboveHalf")]
    [TestCase("GILGFVFTL", 1.0, TestName = "Foreignness_EpitopeItself_IsOne")]
    public void Foreignness_BoundaryValues(string peptide, double expected)
    {
        Assert.That(NeoantigenImmunogenicity.Foreignness(peptide, ImmunogenicityOracle.Epitopes()), Is.EqualTo(expected).Within(1e-9),
            $"R({peptide}) at a = 26 (oracle rows; Evidence hand computation exp(0)/(1+exp(0)) = 0.5)");
    }

    [Test]
    public void Foreignness_PolyAlanine_IsAbout1e32()
    {
        double r = NeoantigenImmunogenicity.Foreignness("AAAAAAAAA", ImmunogenicityOracle.Epitopes());
        Assert.That(r, Is.EqualTo(1.9008914860442045e-32).Within(1.9008914860442045e-32 * 1e-12), "oracle: ~1.9e-32 (Evidence recommendation 4)");
    }

    // S9 — R at k = 4.87 (paper value) differs from 4.86936 by <= 1e-5 absolute.
    [Test]
    public void Foreignness_PaperK487_AgreesWithCodeKWithin1e5()
    {
        List<string> epitopes = ImmunogenicityOracle.Epitopes();
        foreach (JsonElement r in ImmunogenicityOracle.Rows("foreignness"))
        {
            string pep = r.GetProperty("peptide").GetString()!;
            double at487 = NeoantigenImmunogenicity.Foreignness(pep, epitopes, 26.0, 4.87);
            Assert.That(at487, Is.EqualTo(r.GetProperty("R_k487").GetDouble()).Within(r.GetProperty("R_k487").GetDouble() * 1e-12), $"{pep}: oracle R_k487");
            Assert.That(Math.Abs(at487 - r.GetProperty("R").GetDouble()), Is.LessThanOrEqualTo(1e-5), $"{pep}: |R(4.87) - R(4.86936)| <= 1e-5 (Evidence S9)");
        }
    }

    // S7 — numerical stability (log-sum-exp).
    [Test]
    public void RecognitionProbability_VeryHighScores_NoOverflow()
    {
        double r = NeoantigenImmunogenicity.RecognitionProbability(new double[] { 120, 130 }, 26.0, 4.87);
        Assert.That(r, Is.EqualTo(1.0).Within(1e-12), "exp(4.87*104) would overflow without log-sum-exp (references logSum)");
        Assert.That(double.IsNaN(r), Is.False);
    }

    // S2 / INV-4 — bounds and monotonicity.
    [Test]
    public void RecognitionProbability_BoundsAndMonotonicity()
    {
        var scores = new List<double>();
        double previous = 0.0;
        foreach (double s in new double[] { 5, 20, 25, 26, 15, 30, 10 })
        {
            scores.Add(s);
            double r = NeoantigenImmunogenicity.RecognitionProbability(scores);
            Assert.That(r, Is.InRange(0.0, 1.0), "INV-4 0 <= R <= 1");
            Assert.That(r, Is.GreaterThanOrEqualTo(previous), "INV-4 R is non-decreasing when a score is added");
            previous = r;
        }
    }

    // INV-10 / C2 — order independence, duplicates count.
    [Test]
    public void Foreignness_OrderIndependent_DuplicateCountsAgain()
    {
        List<string> epi = ImmunogenicityOracle.Epitopes();
        var shuffled = Enumerable.Reverse(epi).ToList();
        Assert.That(NeoantigenImmunogenicity.Foreignness("NSCPMIAGV", shuffled), Is.EqualTo(NeoantigenImmunogenicity.Foreignness("NSCPMIAGV", epi)).Within(1e-15), "INV-10: sum over epitopes");
        double single = NeoantigenImmunogenicity.Foreignness("YLQEITWLL", new[] { "YLQPRTFLL" });
        double doubled = NeoantigenImmunogenicity.Foreignness("YLQEITWLL", new[] { "YLQPRTFLL", "YLQPRTFLL" });
        Assert.That(doubled, Is.GreaterThan(single), "INV-10: a duplicate adds its weight to the sum");
    }

    // INV-4 / foreignness monotone when an epitope is added (SHOULD 14).
    [Test]
    public void Foreignness_AddingEpitope_NeverDecreases()
    {
        List<string> epi = ImmunogenicityOracle.Epitopes();
        double prev = 0;
        for (int n = 0; n <= epi.Count; n++)
        {
            double r = NeoantigenImmunogenicity.Foreignness("NSCPMIAGV", epi.Take(n).ToList());
            Assert.That(r, Is.GreaterThanOrEqualTo(prev), "positive terms only");
            prev = r;
        }
    }

    // C4 — R({e}) >= R({mutated e}).
    [Test]
    public void Foreignness_AgainstItself_AtLeastAgainstMutatedCopy()
    {
        double self = NeoantigenImmunogenicity.Foreignness("GILGFVFTL", new[] { "GILGFVFTL" });
        double mutated = NeoantigenImmunogenicity.Foreignness("GILGFVFTL", new[] { "GILGAVFTL" });
        Assert.That(self, Is.GreaterThanOrEqualTo(mutated), "alignment score drops after a substitution");
    }

    // S4 / S5 — input contract.
    [Test]
    public void Foreignness_InvalidInputs_Throw()
    {
        var epi = new[] { "GILGFVFTL" };
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.Foreignness(null!, epi));
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.Foreignness("GILGFVFTL", null!));
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.Foreignness("", epi));
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.Foreignness("GILXFVFTL", epi));
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.Foreignness("GILGFVFTL", new[] { "GIL*FVFTL" }));
        Assert.That(NeoantigenImmunogenicity.Foreignness("gilgfvftl", new[] { "GILGFVFTL" }), Is.EqualTo(NeoantigenImmunogenicity.Foreignness("GILGFVFTL", epi)), "lower case accepted");
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.Foreignness("GILGFVFTL", epi, 26, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.Foreignness("GILGFVFTL", epi, 26, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.Foreignness("GILGFVFTL", epi, 26, double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.RecognitionProbability(new double[] { 1 }, double.NaN, 4.87));
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.RecognitionProbability(null!));
    }

    // M19 (part) — constants used here.
    [Test]
    public void ForeignnessConstants_MatchPublishedValues()
    {
        Assert.That(NeoantigenImmunogenicity.LukszaA, Is.EqualTo(26.0), "Luksza 2017, Wells 2020: a = 26");
        Assert.That(NeoantigenImmunogenicity.LukszaK, Is.EqualTo(4.86936), "code default of NeoPredPipe / antigen.garnish (paper rounds to 4.87)");
    }
}
