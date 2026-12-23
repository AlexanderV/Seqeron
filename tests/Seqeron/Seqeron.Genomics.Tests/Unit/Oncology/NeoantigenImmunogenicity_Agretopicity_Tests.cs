// ONCO-IMMUNOGEN-001 — MHC amplitude, agretopicity, DAI, binding-rank ratio
// Evidence: docs/Evidence/ONCO-IMMUNOGEN-001-Evidence.md  TestSpec: tests/TestSpecs/ONCO-IMMUNOGEN-001.md
// Sources: Luksza 2017 Nature 551:517 (A); Wells 2020 Cell 183:818 (agretopicity); Duan 2014 J Exp Med 211:2231 (DAI, Table 5);
//          Bjerregaard 2017 Front Immunol 8:1566 (improved binding).  Oracle rows: amplitude, dai_duan, bjerregaard_ratio.

using System.Text.Json;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class NeoantigenImmunogenicity_Agretopicity_Tests
{
    // M11 — amplitude, paper form (Kd_wt/Kd_mut) / (1 + eps Kd_wt).
    [Test]
    public void MhcAmplitude_OracleRows_MatchPaperForm()
    {
        var rows = ImmunogenicityOracle.Rows("amplitude").ToList();
        Assert.That(rows, Has.Count.EqualTo(7));
        foreach (JsonElement r in rows)
        {
            double km = r.GetProperty("kd_mut").GetDouble(), kw = r.GetProperty("kd_wt").GetDouble(), exp = r.GetProperty("A_paper").GetDouble();
            Assert.That(NeoantigenImmunogenicity.MhcAmplitude(km, kw), Is.EqualTo(exp).Within(exp * 1e-12), $"A(Kd_mut {km}, Kd_wt {kw}) paper form (Luksza 2017; oracle A_paper)");
        }
    }

    // Hand computations (Evidence): 50/5000 -> 100/2.5 = 40; 200/400 -> 2/1.12.
    [Test]
    public void MhcAmplitude_HandComputations()
    {
        Assert.That(NeoantigenImmunogenicity.MhcAmplitude(50, 5000), Is.EqualTo(40.0).Within(1e-12), "(5000/50)/(1 + 0.0003 x 5000) = 100/2.5");
        Assert.That(NeoantigenImmunogenicity.MhcAmplitude(200, 400), Is.EqualTo(2.0 / 1.12).Within(1e-12), "2/(1 + 0.12)");
    }

    // M12 — NeoPredPipe form.
    [Test]
    public void MhcAmplitudePseudocountExact_OracleRows_MatchNeoPredPipe()
    {
        foreach (JsonElement r in ImmunogenicityOracle.Rows("amplitude"))
        {
            double km = r.GetProperty("kd_mut").GetDouble(), kw = r.GetProperty("kd_wt").GetDouble(), exp = r.GetProperty("A_neopredpipe").GetDouble();
            Assert.That(NeoantigenImmunogenicity.MhcAmplitudePseudocountExact(km, kw), Is.EqualTo(exp).Within(exp * 1e-12), $"NeoPredPipe correctWT form, Kd {km}/{kw} (Evidence S7.2)");
        }
    }

    // S6 — the two forms agree within 3.1e-4 relative (Evidence recommendation 15).
    [Test]
    public void MhcAmplitude_PaperAndNeoPredPipeForms_AgreeWithin3e4()
    {
        foreach (JsonElement r in ImmunogenicityOracle.Rows("amplitude"))
        {
            double km = r.GetProperty("kd_mut").GetDouble(), kw = r.GetProperty("kd_wt").GetDouble();
            double paper = NeoantigenImmunogenicity.MhcAmplitude(km, kw);
            double exact = NeoantigenImmunogenicity.MhcAmplitudePseudocountExact(km, kw);
            Assert.That(Math.Abs(exact - paper) / paper, Is.LessThanOrEqualTo(3.1e-4), $"Kd {km}/{kw}: pseudocount on the mutant side only (Evidence S7.2)");
        }
    }

    // INV-6 — pseudocount zero -> Kd_wt/Kd_mut; with eps strictly below.
    [Test]
    public void MhcAmplitude_Inv6_PseudocountBehaviour()
    {
        Assert.That(NeoantigenImmunogenicity.MhcAmplitude(50, 5000, 0.0), Is.EqualTo(100.0).Within(1e-12), "INV-6: w/k at eps = 0");
        Assert.That(NeoantigenImmunogenicity.MhcAmplitude(50, 5000), Is.LessThan(100.0), "INV-6: strictly below with eps > 0");
    }

    // S3 — invalid input.
    [TestCase(0.0, 100.0, 0.0003)]
    [TestCase(-1.0, 100.0, 0.0003)]
    [TestCase(double.NaN, 100.0, 0.0003)]
    [TestCase(10.0, 0.0, 0.0003)]
    [TestCase(10.0, -5.0, 0.0003)]
    [TestCase(10.0, double.NaN, 0.0003)]
    [TestCase(10.0, 100.0, -0.1)]
    [TestCase(10.0, 100.0, double.NaN)]
    public void MhcAmplitude_InvalidInput_Throws(double km, double kw, double eps)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.MhcAmplitude(km, kw, eps), "Kd <= 0, NaN, pseudocount < 0 are undefined (TestSpec 1.4)");
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.MhcAmplitudePseudocountExact(km, kw, eps));
    }

    // Failure mode 2: very large Kd_wt without pseudocount explodes; with it A saturates near 1/(eps Kd_mut).
    [Test]
    public void MhcAmplitude_VeryLargeWildTypeKd_SaturatesWithPseudocount()
    {
        double a = NeoantigenImmunogenicity.MhcAmplitude(1, 1e12);
        Assert.That(a, Is.EqualTo(1.0 / 0.0003).Within(1e-3), "A -> (1/eps)/Kd_mut as Kd_wt -> infinity (Luksza 2017 pseudocount)");
    }

    // M13 — agretopicity (Wells): mutant / wild type.
    [Test]
    public void Agretopicity_IsMutantOverWildType()
    {
        Assert.That(NeoantigenImmunogenicity.Agretopicity(50, 5000), Is.EqualTo(0.01).Within(1e-15), "Wells 2020: mutant / wild type = 50/5000");
        Assert.That(NeoantigenImmunogenicity.Agretopicity(400, 40), Is.EqualTo(10.0).Within(1e-12), "400/40");
        foreach (JsonElement r in ImmunogenicityOracle.Rows("amplitude"))
        {
            double km = r.GetProperty("kd_mut").GetDouble(), kw = r.GetProperty("kd_wt").GetDouble(), exp = r.GetProperty("agretopicity_wells").GetDouble();
            Assert.That(NeoantigenImmunogenicity.Agretopicity(km, kw), Is.EqualTo(exp).Within(exp * 1e-12), $"oracle agretopicity_wells for {km}/{kw}");
        }
    }

    // INV-7 / C1 — agretopicity is the inverse of the uncorrected amplitude.
    [Test]
    public void Agretopicity_IsInverseOfUncorrectedAmplitude()
    {
        var rng = new Random(20261223);
        for (int i = 0; i < 200; i++)
        {
            double m = 0.5 + rng.NextDouble() * 5e4, w = 0.5 + rng.NextDouble() * 5e4;
            Assert.That(NeoantigenImmunogenicity.Agretopicity(m, w), Is.EqualTo(1.0 / NeoantigenImmunogenicity.MhcAmplitude(m, w, 0.0)).Within(1e-9 * (m / w)), "INV-7");
        }
    }

    [Test]
    public void Agretopicity_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.Agretopicity(0, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.Agretopicity(10, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.Agretopicity(double.NaN, 10));
    }

    // M14 — Duan Table 5.
    [Test]
    public void DifferentialAgretopicityIndex_ReproducesDuanTable5()
    {
        (double Mut, double Wt, double Dai)[] table5 = { (9.3, -2.3, 11.6), (6.8, -4.7, 11.5), (8.2, -5.2, 13.4), (12.8, 1.2, 11.6) };
        foreach (var (mut, wt, dai) in table5)
            Assert.That(NeoantigenImmunogenicity.DifferentialAgretopicityIndex(mut, wt), Is.EqualTo(dai).Within(1e-12), $"Duan 2014 Table 5: {mut} - ({wt}) = {dai}");
        var rows = ImmunogenicityOracle.Rows("dai_duan").ToList();
        Assert.That(rows, Has.Count.EqualTo(4));
        foreach (JsonElement r in rows)
            Assert.That(NeoantigenImmunogenicity.DifferentialAgretopicityIndex(r.GetProperty("score_mut").GetDouble(), r.GetProperty("score_wt").GetDouble()),
                Is.EqualTo(r.GetProperty("dai").GetDouble()).Within(1e-12), "oracle dai_duan");
    }

    // INV-8 / C1 — antisymmetry.
    [Test]
    public void DifferentialAgretopicityIndex_IsAntisymmetric()
    {
        var rng = new Random(11);
        for (int i = 0; i < 100; i++)
        {
            double a = rng.NextDouble() * 20 - 10, b = rng.NextDouble() * 20 - 10;
            Assert.That(NeoantigenImmunogenicity.DifferentialAgretopicityIndex(a, b), Is.EqualTo(-NeoantigenImmunogenicity.DifferentialAgretopicityIndex(b, a)).Within(1e-15), "INV-8");
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.DifferentialAgretopicityIndex(double.NaN, 1));
    }

    // M15 — binding-rank ratio and improved binding (>= 1.2).
    [Test]
    public void BindingRankRatio_OracleRows_RatioAndImprovedBinding()
    {
        var rows = ImmunogenicityOracle.Rows("bjerregaard_ratio").ToList();
        Assert.That(rows, Has.Count.EqualTo(4));
        foreach (JsonElement r in rows)
        {
            double wt = r.GetProperty("rank_wt").GetDouble(), mt = r.GetProperty("rank_mut").GetDouble();
            Assert.That(NeoantigenImmunogenicity.BindingRankRatio(wt, mt), Is.EqualTo(r.GetProperty("ratio").GetDouble()).Within(1e-12), $"EL%Rank_n / EL%Rank_m for {wt}/{mt} (Bjerregaard 2017)");
            Assert.That(NeoantigenImmunogenicity.IsImprovedBinding(wt, mt), Is.EqualTo(r.GetProperty("improved").GetBoolean()), $"IB iff ratio >= 1.2 for {wt}/{mt}");
        }
    }

    [Test]
    public void IsImprovedBinding_BoundaryAt1Point2()
    {
        Assert.That(NeoantigenImmunogenicity.IsImprovedBinding(1.2, 1.0), Is.True, "ratio 1.2 is IB (at least 20% improved)");
        Assert.That(NeoantigenImmunogenicity.IsImprovedBinding(1.19, 1.0), Is.False, "ratio 1.19 < 1.2");
        Assert.That(NeoantigenImmunogenicity.BindingRankRatio(2.0, 0.5), Is.EqualTo(4.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.BindingRankRatio(1.0, 0.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.BindingRankRatio(-1.0, 1.0));
    }

    // M19 (part) — threshold constants of this feature group.
    [Test]
    public void AffinityConstants_MatchPublishedValues()
    {
        Assert.That(NeoantigenImmunogenicity.AmplitudePseudocount, Is.EqualTo(0.0003), "Luksza 2017: eps/[L] = 0.0003");
        Assert.That(NeoantigenImmunogenicity.ImprovedBindingRankRatio, Is.EqualTo(1.2), "Bjerregaard 2017: ratio >= 1.2");
        Assert.That(NeoantigenImmunogenicity.RecognizedAgretopicityBelow, Is.EqualTo(0.1), "Wells 2020");
    }
}
