// NEO-PROCESS-001 — NetCTL / NetCTLpan combined score, IEDB processing / total score, protein scoring
// Evidence: docs/Evidence/NEO-PROCESS-001-Evidence.md (S1 pt 1-2, S2 pt 1, S3, S4 pt 1-4, S5 pt 3; hand computations H4, H6)
// TestSpec: tests/TestSpecs/NEO-PROCESS-001.md (M8, M9, M12, S6, S7, C1, INV-3, INV-5)
// Source: Larsen MV et al. (2005). Eur J Immunol 35:2295-2303. https://doi.org/10.1002/eji.200425811
//         Stranzl T et al. (2010). Immunogenetics 62:357-368. https://doi.org/10.1007/s00251-010-0441-4
//         Oracles: NetCTL 1.1 shipped test.out, NetCTLpan 1.1, NetChop 3.1, IEDB processing API; corpus neo_process_oracle.jsonl
// Research-grade, alpha, not for clinical or diagnostic use.

using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Tests.Unit.Oncology.AntigenProcessingOracle;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class AntigenProcessing_CombinedScore_Tests
{
    [Test]
    public void M8_NetCtl_Combined_Matches115ShippedRows()
    {
        var rows = NetCtl("netctl_test");
        Assert.That(rows, Has.Count.EqualTo(115));
        foreach (var row in rows)
        {
            double actual = AntigenProcessing.CombinedScore(Num(row, "aff_rescale"), Num(row, "cle"), Num(row, "tap"), ProcessingWeights.NetCtl);
            Assert.That(actual, Is.EqualTo(Num(row, "comb")).Within(1.5e-4),
                $"NetCTL 1.1 COMB of {Str(row, "peptide")} = aff_rescale + 0.1 cle + 0.05 tap, 4-decimal print (S1 pt 1-2, S4 pt 2)");
        }
    }

    // H4: 3.6156 + 0.1*0.9988 + 0.05*2.8980 = 3.86038 (printed 3.8604)
    [Test]
    public void M8_Hand_Row55_ISERILSTY()
    {
        var row = NetCtl("netctl_test").Single(r => Int(r, "start") == 55);
        Assert.That(Str(row, "peptide"), Is.EqualTo("ISERILSTY"));
        Assert.That(AntigenProcessing.CombinedScore(3.6156, 0.9988, 2.8980, ProcessingWeights.NetCtl), Is.EqualTo(3.86038).Within(1e-9),
            "H4: 3.6156 + 0.09988 + 0.1449 = 3.86038");
        Assert.That(Num(row, "comb"), Is.EqualTo(3.8604), "the shipped example prints 3.8604");
    }

    // H4: LLTEVETPI: 0.679 + 0.225*0.853657 + 0.025*0.576 = 0.88547
    [Test]
    public void M9_Hand_NetCtlPan_LLTEVETPI()
    {
        Assert.That(AntigenProcessing.CombinedScore(0.679, 0.853657, 0.576, ProcessingWeights.NetCtlPan), Is.EqualTo(0.88547).Within(1e-5),
            "H4: 0.679 + 0.19207 + 0.0144 = 0.88547 (NetCTLpan prints 0.88547)");
    }

    [TestCase(8)]
    [TestCase(9)]
    [TestCase(10)]
    [TestCase(11)]
    public void M9_ScoreProtein_MatchesNetCtlPan_M2(int length) => CheckScoreProtein("m2", length);

    [Test]
    public void M9_ScoreProtein_MatchesNetCtlPan_NetCtlExampleProtein() => CheckScoreProtein("netctl_test", 9);

    private static void CheckScoreProtein(string key, int length)
    {
        string protein = Protein(key);
        var rows = NetCtl("netctlpan").Where(r => Str(r, "protein") == key && Int(r, "length") == length).OrderBy(r => Int(r, "start")).ToList();
        double[] chop = NetCtl("netchop").Single(r => Str(r, "protein") == key).GetProperty("scores").EnumerateArray().Select(x => x.GetDouble()).ToArray();
        Assert.That(chop, Has.Length.EqualTo(protein.Length), "NetChop C-term 3.0 gives one score per residue (S4 pt 5)");
        Assert.That(rows, Has.Count.EqualTo(protein.Length - length + 1));

        var result = AntigenProcessing.ScoreProtein(protein, length, rows.Select(r => Num(r, "mhc")).ToArray(), chop, ProcessingWeights.NetCtlPan, TapPrecursorPolicy.PeptideOnly);

        Assert.That(result, Has.Count.EqualTo(rows.Count));
        for (int i = 0; i < rows.Count; i++)
        {
            var row = rows[i];
            string label = $"NetCTLpan 1.1 {key} length {length} start {Int(row, "start")}";
            Assert.That(result[i].Start, Is.EqualTo(Int(row, "start") - 1), $"{label}: 0-based start");
            Assert.That(result[i].Peptide, Is.EqualTo(Str(row, "peptide")), $"{label}: peptide");
            Assert.That(result[i].Tap, Is.EqualTo(Num(row, "tap")).Within(6e-4), $"{label}: tap (3-decimal print), S4 pt 4");
            Assert.That(result[i].Cleavage, Is.EqualTo(Num(row, "cleavage")).Within(6e-6), $"{label}: cleavage = NetChop score of the last residue (5-decimal print), S4 pt 4");
            Assert.That(result[i].Combined, Is.EqualTo(Num(row, "combined")).Within(2e-5), $"{label}: combined = mhc + 0.225 cle + 0.025 tap, S2 pt 1, S4 pt 4");
        }
    }

    // M12 / H6: every service row, from the service's own components.
    [Test]
    public void M12_IedbComposition_MatchesEveryRow()
    {
        var rows = NetCtl("iedb");
        Assert.That(rows, Has.Count.EqualTo(708));
        foreach (var row in rows)
        {
            double p = Num(row, "proteasome_score");
            double t = Num(row, "tap_score");
            string label = $"IEDB {Str(row, "proteasome")} {Str(row, "peptide")} start {Int(row, "start")}";
            Assert.That(AntigenProcessing.IedbProcessingScore(p, t), Is.EqualTo(Num(row, "processing_score")).Within(1.5e-4), $"{label}: processing = proteasome + tap (S5 pt 3)");
            Assert.That(AntigenProcessing.IedbTotalScore(p, t, Num(row, "ic50")), Is.EqualTo(Num(row, "total_score")).Within(1.5e-4), $"{label}: total = processing - log10(ic50) (S5 pt 3)");
        }
    }

    // H6: LLTEVETPI immuno: 0.8202 + 0.2496 = 1.0698; total = 1.0698 + (-1.3118) = -0.2420 (service -0.2420 / -0.2421)
    [Test]
    public void M12_Hand_H6()
    {
        Assert.That(AntigenProcessing.IedbProcessingScore(0.8202, 0.2496), Is.EqualTo(1.0698).Within(1e-12), "H6");
        Assert.That(AntigenProcessing.IedbTotalScore(0.8202, 0.2496, 20.5), Is.EqualTo(1.0698 - Math.Log10(20.5)).Within(1e-12), "INV-5: total = processing - log10(IC50)");
        Assert.That(-Math.Log10(20.5), Is.EqualTo(-1.3118).Within(5e-5), "H6: mhc_score = -log10(20.5 nM) = -1.3118");
    }

    [Test]
    public void Inv5_Total_Equals_Processing_Minus_Log10Ic50()
    {
        double processing = AntigenProcessing.IedbProcessingScore(1.5, 0.25);
        foreach (double ic50 in new[] { 1.0, 50.0, 500.0, 5000.0 })
        {
            Assert.That(AntigenProcessing.IedbTotalScore(1.5, 0.25, ic50), Is.EqualTo(processing - Math.Log10(ic50)).Within(1e-12), $"INV-5 at IC50 {ic50}");
        }
        Assert.That(AntigenProcessing.IedbTotalScore(1.5, 0.25, 1.0), Is.EqualTo(processing), "log10(1) = 0");
    }

    [Test]
    public void S6_Validation()
    {
        string protein = "MAGRSGDNDEELLKAV"; // 16 residues -> 8 nonamers
        double[] mhc = new double[8];
        double[] cleavage = new double[16];
        var w = ProcessingWeights.NetCtl;
        Assert.Throws<ArgumentException>(() => AntigenProcessing.ScoreProtein(protein, 9, new double[7], cleavage, w), "mhcScores count != n-L+1");
        Assert.Throws<ArgumentException>(() => AntigenProcessing.ScoreProtein(protein, 9, mhc, new double[15], w), "cleavage count != n");
        Assert.Throws<ArgumentNullException>(() => AntigenProcessing.ScoreProtein(protein, 9, null!, cleavage, w));
        Assert.Throws<ArgumentNullException>(() => AntigenProcessing.ScoreProtein(protein, 9, mhc, null!, w));
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.ScoreProtein(protein, 7, mhc, cleavage, w), "length < 8");
        double[] bad = (double[])mhc.Clone();
        bad[3] = double.NaN;
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.ScoreProtein(protein, 9, bad, cleavage, w), "NaN MHC score");
        double[] inf = (double[])cleavage.Clone();
        inf[10] = double.PositiveInfinity;
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.ScoreProtein(protein, 9, mhc, inf, w), "infinite cleavage score");
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.CombinedScore(1, 1, 1, new ProcessingWeights(1, -0.1, 0.05)), "negative weight");
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.CombinedScore(1, 1, double.NaN, w));
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.IedbTotalScore(1, 1, 0.0), "IC50 must be positive");
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.IedbProcessingScore(double.NaN, 1));
        Assert.That(AntigenProcessing.ScoreProtein("ACDEFGH", 8, Array.Empty<double>(), new double[7], w), Is.Empty, "protein shorter than the peptide: empty result");
    }

    [Test]
    public void S7_Presets()
    {
        Assert.That(ProcessingWeights.NetCtl, Is.EqualTo(new ProcessingWeights(1.0, 0.1, 0.05)), "S1 pt 2, S3, S4 pt 1: NetCTL weights 1 / 0.1 / 0.05");
        Assert.That(ProcessingWeights.NetCtlPan, Is.EqualTo(new ProcessingWeights(1.0, 0.225, 0.025)), "S2 pt 1, S4 pt 1: NetCTLpan weights 1 / 0.225 / 0.025");
    }

    // INV-3 / C1: linear in each component, strictly increasing for a positive weight.
    [Test]
    public void C1_Linearity_And_Monotonicity()
    {
        var w = ProcessingWeights.NetCtlPan;
        var rng = new Random(31);
        for (int i = 0; i < 50; i++)
        {
            double m = rng.NextDouble() * 4 - 2, c = rng.NextDouble(), t = rng.NextDouble() * 4 - 2, d = rng.NextDouble() + 0.01;
            double baseValue = AntigenProcessing.CombinedScore(m, c, t, w);
            Assert.That(AntigenProcessing.CombinedScore(m + d, c, t, w), Is.EqualTo(baseValue + w.Mhc * d).Within(1e-12), "INV-3: slope = MHC weight");
            Assert.That(AntigenProcessing.CombinedScore(m, c + d, t, w), Is.EqualTo(baseValue + w.Cleavage * d).Within(1e-12), "INV-3: slope = cleavage weight");
            Assert.That(AntigenProcessing.CombinedScore(m, c, t + d, w), Is.EqualTo(baseValue + w.Tap * d).Within(1e-12), "INV-3: slope = TAP weight");
            Assert.That(AntigenProcessing.CombinedScore(m, c + d, t, w), Is.GreaterThan(baseValue), "positive weight: strictly increasing");
        }
    }
}
