// NEO-STABILITY-001 - pMHC-I complex stability: published transform, %Rank, classes, training table, combination
// Evidence: docs/Evidence/NEO-STABILITY-001-Evidence.md
// TestSpec: tests/TestSpecs/NEO-STABILITY-001.md
// Source: Rasmussen M et al. (2016). J Immunol 197(4):1517-1524. https://doi.org/10.4049/jimmunol.1600582  (s = 2^(-t0/th), t0 = 1 h)
//         DTU NetMHCstabpan 1.0 service documentation (%Rank to 200 000 random natural peptides); Stability.txt (training table)
// Research-grade, alpha, not for clinical or diagnostic use. Oracle corpora: TestData/NetMHCstabpan/*.jsonl.gz
//         (generator tools/review/oracles/B31/neo_stability_oracle.py, closed forms and the real tool's printed output).

using System.Text.Json;
using Seqeron.Genomics.Oncology;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_PmhcStability_Tests
{
    private const string TransformCorpus = "stability_transform.jsonl";
    private const string ToolCorpus = "stability_tool_consistency.jsonl";
    private const string RankCorpus = "stability_rank_cases.jsonl";
    private const string StatsCorpus = "stability_dataset_stats.jsonl";

    private static double Rel(double expected) => Math.Max(1e-300, Math.Abs(expected) * 1e-12);

    #region HalfLifeToStabilityScore / StabilityScoreToHalfLife

    // M1 - hand values of s = 2^(-t0/th), t0 = 1 h (Rasmussen 2016): 2^-1, 2^-0.5, 2^-2, th = 0 -> 0, th = inf -> 1.
    [Test]
    public void HalfLifeToStabilityScore_HandValues_MatchClosedForm()
    {
        Assert.That(OncologyAnalyzer.HalfLifeToStabilityScore(1.0), Is.EqualTo(0.5).Within(1e-12), "2^(-1/1) = 0.5");
        Assert.That(OncologyAnalyzer.HalfLifeToStabilityScore(2.0), Is.EqualTo(0.70710678118).Within(1e-11), "2^(-1/2) = 0.70710678118");
        Assert.That(OncologyAnalyzer.HalfLifeToStabilityScore(0.5), Is.EqualTo(0.25).Within(1e-12), "2^(-1/0.5) = 2^-2 = 0.25");
        Assert.That(OncologyAnalyzer.HalfLifeToStabilityScore(0.0), Is.EqualTo(0.0), "th = 0 h (decoy) -> 0 (Rasmussen 2016: non-binders get 0 h)");
        Assert.That(OncologyAnalyzer.HalfLifeToStabilityScore(double.PositiveInfinity), Is.EqualTo(1.0), "th -> inf gives 2^0 = 1");
    }

    // M2 - the 33-row grid (t0 in {0.5, 1, 2}) computed in Python with the closed form of S1.2.
    [Test]
    public void HalfLifeToStabilityScore_OracleGrid_EqualsOracle()
    {
        var rows = OracleData.ReadRows(TransformCorpus);
        Assert.That(rows, Has.Count.EqualTo(33), "D1 holds 3 thresholds x 11 half-lives");
        foreach (var r in rows)
        {
            double th = r.GetProperty("halfLifeHours").GetDouble();
            double t0 = r.GetProperty("t0").GetDouble();
            double expected = r.GetProperty("score").GetDouble();
            Assert.That(OncologyAnalyzer.HalfLifeToStabilityScore(th, t0), Is.EqualTo(expected).Within(Rel(expected)),
                $"S1.2 closed form, oracle D1: th={th}, t0={t0}");
        }
    }

    // M3 - inverse hand values and the round trip over the grid (INV-2).
    [Test]
    public void StabilityScoreToHalfLife_HandValues()
    {
        Assert.That(OncologyAnalyzer.StabilityScoreToHalfLife(0.5), Is.EqualTo(1.0).Within(1e-12), "-1/log2(0.5) = 1 h");
        Assert.That(OncologyAnalyzer.StabilityScoreToHalfLife(0.25), Is.EqualTo(0.5).Within(1e-12), "-1/log2(0.25) = 0.5 h");
        Assert.That(OncologyAnalyzer.StabilityScoreToHalfLife(0.0), Is.EqualTo(0.0), "score 0 -> 0 h");
        Assert.That(OncologyAnalyzer.StabilityScoreToHalfLife(1.0), Is.EqualTo(double.PositiveInfinity), "score 1 -> +inf h");
    }

    [Test]
    public void StabilityScoreToHalfLife_OracleGrid_RoundTripsAndEqualsOracleInverse()
    {
        foreach (var r in OracleData.ReadRows(TransformCorpus))
        {
            double th = r.GetProperty("halfLifeHours").GetDouble();
            double t0 = r.GetProperty("t0").GetDouble();
            double score = r.GetProperty("score").GetDouble();
            double inverse = r.GetProperty("inverse").GetDouble();
            double back = OncologyAnalyzer.StabilityScoreToHalfLife(score, t0);
            Assert.That(back, Is.EqualTo(inverse).Within(Math.Max(1e-12, Math.Abs(inverse) * 1e-9)),
                $"oracle D1 inverse of score {score} (t0={t0}); the double round trip of the oracle is within 1e-9 relative");
            if (th > 0)
                Assert.That(OncologyAnalyzer.StabilityScoreToHalfLife(OncologyAnalyzer.HalfLifeToStabilityScore(th, t0), t0),
                    Is.EqualTo(th).Within(th * 1e-9), $"INV-2 round trip th={th}, t0={t0} (S1.2); precision bounded by log2 near score ~ 1");
        }
    }

    // M4 / INV-3 - real NetMHCstabpan 1.0 printed (Prediction, Thalf) pairs (mhctools docstring/tests, D2).
    [Test]
    public void StabilityScoreToHalfLife_ReproducesPrintedToolOutput()
    {
        var rows = OracleData.ReadRows(ToolCorpus);
        Assert.That(rows, Has.Count.EqualTo(5), "D2 holds five printed pairs");
        foreach (var r in rows)
        {
            double prediction = r.GetProperty("prediction").GetDouble();
            double reported = r.GetProperty("thalfReported").GetDouble();
            double low = r.GetProperty("thalfLow").GetDouble();
            double high = r.GetProperty("thalfHigh").GetDouble();
            double recomputed = OncologyAnalyzer.StabilityScoreToHalfLife(prediction);

            Assert.That(Math.Round(recomputed, 2, MidpointRounding.AwayFromZero), Is.EqualTo(reported),
                $"D2: tool printed Prediction {prediction} -> Thalf {reported} h (t0 = 1 h, base 2)");
            Assert.That(reported, Is.InRange(low - 0.005, high + 0.005),
                "the printed Thalf lies inside the interval implied by the 3-decimal rounding of Prediction");
        }
    }

    // C5 - 0.1 h is the assay floor of Stability.txt (443 rows): 2^(-1/0.1) = 2^-10.
    [Test]
    public void HalfLifeToStabilityScore_AssayFloor_IsTwoToMinusTen()
    {
        Assert.That(OncologyAnalyzer.HalfLifeToStabilityScore(0.1), Is.EqualTo(0.0009765625).Within(1e-15),
            "2^(-1/0.1) = 2^-10 = 0.0009765625 (Stability.txt floor value 0.10, S3.2)");
    }

    // S1 - argument contract.
    [Test]
    public void HalfLifeToStabilityScore_InvalidArguments_Throw()
    {
        var ex = Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.HalfLifeToStabilityScore(-0.1));
        Assert.That(ex!.ParamName, Is.EqualTo("halfLifeHours"), "a half-life is a duration, never negative");
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.HalfLifeToStabilityScore(double.NaN), "NaN half-life");
        foreach (double t0 in new[] { 0.0, -1.0, double.NaN, double.PositiveInfinity })
        {
            var e = Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.HalfLifeToStabilityScore(1.0, t0),
                $"t0 = {t0} is not a positive finite threshold (S1.2: t0 fitted in 0.5-2 h)");
            Assert.That(e!.ParamName, Is.EqualTo("rescalingThresholdHours"));
        }
    }

    [Test]
    public void StabilityScoreToHalfLife_InvalidArguments_Throw()
    {
        foreach (double s in new[] { -0.01, 1.01, double.NaN })
        {
            var e = Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.StabilityScoreToHalfLife(s),
                $"score {s} is outside [0,1] (target of 2^(-t0/th) is in [0,1])");
            Assert.That(e!.ParamName, Is.EqualTo("score"));
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.StabilityScoreToHalfLife(0.5, 0.0), "t0 <= 0");
    }

    // S11 / INV-1 - range, strict monotonicity, score(t0; t0) = 0.5 on seeded values (seed 31).
    [Test]
    public void HalfLifeToStabilityScore_Invariants_OnSeededValues()
    {
        var rng = new Random(31);
        foreach (double t0 in new[] { 0.5, 1.0, 2.0 })
        {
            Assert.That(OncologyAnalyzer.HalfLifeToStabilityScore(t0, t0), Is.EqualTo(0.5).Within(1e-15), "2^-1 at th = t0");
            double prev = -1;
            var values = Enumerable.Range(0, 200).Select(_ => rng.NextDouble() * 100 + 0.01).OrderBy(x => x).Distinct().ToList();
            foreach (double th in values)
            {
                double s = OncologyAnalyzer.HalfLifeToStabilityScore(th, t0);
                Assert.That(s, Is.InRange(0.0, 1.0), "INV-1 range");
                Assert.That(s, Is.GreaterThan(prev), "INV-1 strictly increasing in half-life");
                prev = s;
            }
        }
    }

    #endregion

    #region CalculateStabilityPercentRank

    // M5 - 9 oracle rows: seeded background of 200 half-lives, percentRank = 100 * #{b >= q} / N (A4).
    [Test]
    public void CalculateStabilityPercentRank_OracleRows_EqualOracle()
    {
        var rows = OracleData.ReadRows(RankCorpus);
        Assert.That(rows, Has.Count.EqualTo(9), "D3 holds nine queries");
        foreach (var r in rows)
        {
            double[] background = r.GetProperty("background").EnumerateArray().Select(e => e.GetDouble()).ToArray();
            double q = r.GetProperty("query").GetDouble();
            double expected = r.GetProperty("percentRank").GetDouble();
            Assert.That(OncologyAnalyzer.CalculateStabilityPercentRank(q, background), Is.EqualTo(expected).Within(1e-12),
                $"D3 upper-tail fraction, query {q} (S2.3 / S2.6, ties inclusive per A4)");
        }
    }

    // M6 - toy background {0,0,1,2,4}: q=1 -> 3/5 = 60, q=0 -> 5/5 = 100, q=5 -> 0/5 = 0 (hand computation, A4).
    [Test]
    public void CalculateStabilityPercentRank_ToyBackground_HandValues()
    {
        double[] bg = { 0, 0, 1, 2, 4 };
        Assert.That(OncologyAnalyzer.CalculateStabilityPercentRank(1, bg), Is.EqualTo(60.0).Within(1e-12), "{1,2,4} >= 1 -> 3/5");
        Assert.That(OncologyAnalyzer.CalculateStabilityPercentRank(0, bg), Is.EqualTo(100.0).Within(1e-12), "all 5 >= 0");
        Assert.That(OncologyAnalyzer.CalculateStabilityPercentRank(5, bg), Is.EqualTo(0.0).Within(1e-12), "none >= 5");
    }

    // S2 - argument contract.
    [Test]
    public void CalculateStabilityPercentRank_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.CalculateStabilityPercentRank(1, null!), "null background");
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateStabilityPercentRank(1, Array.Empty<double>()), "empty background");
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateStabilityPercentRank(1, new[] { 1.0, double.NaN }), "NaN in background");
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateStabilityPercentRank(-1, new[] { 1.0 }), "negative query half-life");
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateStabilityPercentRank(double.NaN, new[] { 1.0 }), "NaN query");
    }

    // S11 / INV-4 - range, non-increasing in half-life, 100 at or below the background minimum (seed 31).
    [Test]
    public void CalculateStabilityPercentRank_Invariants_OnSeededValues()
    {
        var rng = new Random(31);
        double[] bg = Enumerable.Range(0, 300).Select(_ => rng.NextDouble() < 0.4 ? 0.0 : Math.Round(rng.NextDouble() * 10, 2)).ToArray();
        double min = bg.Min();
        double prev = 101;
        foreach (double q in Enumerable.Range(0, 120).Select(i => i * 0.1))
        {
            double rank = OncologyAnalyzer.CalculateStabilityPercentRank(q, bg);
            Assert.That(rank, Is.InRange(0.0, 100.0), "INV-4 range");
            Assert.That(rank, Is.LessThanOrEqualTo(prev), "INV-4 non-increasing in half-life (more stable = lower rank)");
            prev = rank;
        }
        Assert.That(OncologyAnalyzer.CalculateStabilityPercentRank(min, bg), Is.EqualTo(100.0), "INV-4: equals 100 at the background minimum");
    }

    // S12 - the scale of the DTU background (200 000 random peptides); verified against a brute-force count.
    [Test]
    public void CalculateStabilityPercentRank_LargeBackground_MatchesBruteForce()
    {
        var rng = new Random(31);
        double[] bg = new double[200_000];
        for (int i = 0; i < bg.Length; i++)
            bg[i] = rng.NextDouble() < 0.4 ? 0.0 : Math.Round(-Math.Log(1 - rng.NextDouble()) * 1.5, 2);

        for (int k = 0; k < 1000; k++)
        {
            double q = Math.Round(rng.NextDouble() * 12, 2);
            int count = 0;
            foreach (double b in bg) if (b >= q) count++;
            double expected = 100.0 * count / bg.Length;
            Assert.That(OncologyAnalyzer.CalculateStabilityPercentRank(q, bg), Is.EqualTo(expected).Within(1e-9),
                $"100 * #{{b >= q}} / N for q = {q} (A4)");
        }
    }

    #endregion

    #region ClassifyStabilityRank / ClassifyStability

    // M7 - thresholds 0.5 / 2 (%): netMHCstabpan defaults (mhctools header, pVACtools thrs=0.5, thrw=2), both inclusive.
    [Test]
    public void ClassifyStabilityRank_DefaultThresholds()
    {
        Assert.That(OncologyAnalyzer.ClassifyStabilityRank(0.5), Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.Strong), "0.5 is inclusive Strong");
        Assert.That(OncologyAnalyzer.ClassifyStabilityRank(0.51), Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.Weak), "0.51 > 0.5");
        Assert.That(OncologyAnalyzer.ClassifyStabilityRank(2.0), Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.Weak), "2.0 is inclusive Weak");
        Assert.That(OncologyAnalyzer.ClassifyStabilityRank(2.01), Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.None), "2.01 > 2");
        Assert.That(OncologyAnalyzer.ClassifyStabilityRank(0.0), Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.Strong), "rank 0");
        Assert.That(OncologyAnalyzer.ClassifyStabilityRank(2.5, 1.0, 3.0), Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.Weak), "custom thresholds 1 / 3");
        Assert.That(OncologyAnalyzer.ClassifyStabilityRank(0.9, 1.0, 3.0), Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.Strong), "custom strong threshold 1");
    }

    // S3 - contract.
    [Test]
    public void ClassifyStabilityRank_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyStabilityRank(double.NaN), "NaN rank");
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyStabilityRank(-0.1), "negative rank");
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyStabilityRank(1.0, 2.0, 0.5), "weak threshold below strong");
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyStabilityRank(1.0, double.NaN, 2.0), "NaN strong threshold");
    }

    // S11 / INV-5 - lower rank never gives a weaker level.
    [Test]
    public void ClassifyStabilityRank_IsMonotone()
    {
        var rng = new Random(31);
        var ranks = Enumerable.Range(0, 300).Select(_ => rng.NextDouble() * 5).OrderBy(x => x).ToList();
        int prev = int.MaxValue;
        foreach (double r in ranks)
        {
            int level = (int)OncologyAnalyzer.ClassifyStabilityRank(r);
            Assert.That(level, Is.LessThanOrEqualTo(prev), $"INV-5: rank {r} must not be classified stronger than a lower rank");
            prev = level;
        }
    }

    // S4 - the paper's two thresholds are named constants; the boundary is inclusive (A9).
    [Test]
    public void ClassifyStability_Boundary_AndConstants()
    {
        Assert.That(OncologyAnalyzer.StableHalfLifeThresholdHours, Is.EqualTo(2.0), "Rasmussen 2016: 2 h for ligand/epitope analyses");
        Assert.That(OncologyAnalyzer.BinderHalfLifeThresholdHours, Is.EqualTo(1.0), "Rasmussen 2016: 1 h for balanced sets");
        Assert.That(OncologyAnalyzer.StabilityRescalingThresholdHours, Is.EqualTo(1.0), "t0 = 1 h (PCC 0.676)");
        Assert.That(OncologyAnalyzer.ClassifyStability(2.0, 2.0), Is.EqualTo(OncologyAnalyzer.StabilityClass.Stable), "A9 inclusive");
        Assert.That(OncologyAnalyzer.ClassifyStability(1.999, 2.0), Is.EqualTo(OncologyAnalyzer.StabilityClass.Unstable));
        Assert.That(OncologyAnalyzer.ClassifyStability(0.0, 2.0), Is.EqualTo(OncologyAnalyzer.StabilityClass.Unstable), "0 h is a real unstable reading");
        Assert.That(OncologyAnalyzer.ClassifyStability(1.0, OncologyAnalyzer.BinderHalfLifeThresholdHours), Is.EqualTo(OncologyAnalyzer.StabilityClass.Stable));
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyStability(-1, 2.0), "negative half-life");
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyStability(1, double.NaN), "NaN threshold");
    }

    #endregion

    #region Training table (Stability.txt format) and dataset facts

    // M16 - the three published first rows of Stability.txt (S3), with and without the header.
    [Test]
    public void ParseStabilityTrainingTable_PublishedRows_WithAndWithoutHeader()
    {
        string[] rows = { "HLA-A*02:01 VTTEVAFGL 1.80", "HLA-A*02:01\tFVRQCFNPM\t0.10", "HLA-A*02:01 FVRTLFQQM 0.10" };
        string[] withHeader = new[] { "HLA\tPep\tThalf" }.Concat(rows).ToArray();

        foreach (var input in new[] { rows, withHeader })
        {
            var parsed = OncologyAnalyzer.ParseStabilityTrainingTable(input);
            Assert.That(parsed, Has.Count.EqualTo(3), "S3: three data rows");
            Assert.That(parsed[0], Is.EqualTo(new OncologyAnalyzer.StabilityMeasurement("HLA-A*02:01", "VTTEVAFGL", 1.80)));
            Assert.That(parsed[1], Is.EqualTo(new OncologyAnalyzer.StabilityMeasurement("HLA-A*02:01", "FVRQCFNPM", 0.10)));
            Assert.That(parsed[2], Is.EqualTo(new OncologyAnalyzer.StabilityMeasurement("HLA-A*02:01", "FVRTLFQQM", 0.10)));
        }
    }

    // S10 - errors carry the 1-based line number; blank lines are skipped; 0.00 is a legitimate value (S3.2).
    [Test]
    public void ParseStabilityTrainingTable_ErrorsAndBlanks()
    {
        var ok = OncologyAnalyzer.ParseStabilityTrainingTable(new[] { "HLA Pep Thalf", "", "HLA-A*02:01 AAAAAAAAA 0.00", "  ", "HLA-B*07:02 BBBBBBBBB 12.5" });
        Assert.That(ok.Select(m => m.HalfLifeHours), Is.EqualTo(new[] { 0.0, 12.5 }), "blank lines skipped, 0.00 kept (S3.2: 5 679 zero rows)");

        var ex = Assert.Throws<FormatException>(() => OncologyAnalyzer.ParseStabilityTrainingTable(new[] { "HLA Pep Thalf", "HLA-A*02:01 AAAAAAAAA abc" }));
        Assert.That(ex!.Message, Does.Contain("2"), "line number 2 named");
        Assert.Throws<FormatException>(() => OncologyAnalyzer.ParseStabilityTrainingTable(new[] { "HLA-A*02:01 AAAAAAAAA -1.0" }), "negative half-life");
        Assert.Throws<FormatException>(() => OncologyAnalyzer.ParseStabilityTrainingTable(new[] { "HLA-A*02:01 AAAAAAAAA" }), "missing column");
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.ParseStabilityTrainingTable(null!));
    }

    // M17 - dataset facts recomputed by the oracle from the published Stability.txt (file itself not committed: no licence).
    [Test]
    public void StabilityDataset_Facts_AgreeWithPaperCounts()
    {
        var rows = OracleData.ReadRows(StatsCorpus);
        Assert.That(rows, Has.Count.EqualTo(1));
        JsonElement s = rows[0];
        Assert.That(s.GetProperty("rows").GetInt32(), Is.EqualTo(28166), "paper: 28,166 9-mer measurements (S1.3)");
        Assert.That(s.GetProperty("alleles").GetInt32(), Is.EqualTo(75), "paper: 75 HLA molecules (S1.3)");
        Assert.That(s.GetProperty("allLength9").GetBoolean(), Is.True, "all 9-mers");
        Assert.That(s.GetProperty("countsXlsMismatches").EnumerateObject().Count(), Is.EqualTo(0), "counts.xls agrees for all alleles (S2.5)");
        Assert.That(s.GetProperty("countsXlsAllelesCompared").GetInt32(), Is.EqualTo(75));
        var first = s.GetProperty("firstRow").EnumerateArray().Select(e => e.GetString()).ToArray();
        Assert.That(first, Is.EqualTo(new[] { "HLA-A*02:01", "VTTEVAFGL", "1.80" }), "first published row");
        Assert.That(OncologyAnalyzer.ParseStabilityTrainingTable(new[] { string.Join(' ', first) })[0].HalfLifeHours, Is.EqualTo(1.80));
    }

    #endregion

    #region Combination (COULD)

    // C1 - weighted average of the two [0,1] scores (S1.7, A5): 0.8*0.6 + 0.2*0.2 = 0.52.
    [Test]
    public void CombineAffinityAndStabilityScores_HandValues_AndInvariant()
    {
        Assert.That(OncologyAnalyzer.CombineAffinityAndStabilityScores(0.6, 0.2), Is.EqualTo(0.52).Within(1e-12), "0.8*0.6 + 0.2*0.2");
        Assert.That(OncologyAnalyzer.DefaultAffinityWeight, Is.EqualTo(0.8), "server default 0.8:0.2");
        Assert.That(OncologyAnalyzer.CombineAffinityAndStabilityScores(0.6, 0.2, 1.0), Is.EqualTo(0.6).Within(1e-12), "weight 1 = affinity only");
        Assert.That(OncologyAnalyzer.CombineAffinityAndStabilityScores(0.6, 0.2, 0.0), Is.EqualTo(0.2).Within(1e-12), "weight 0 = stability only");
        Assert.That(OncologyAnalyzer.CombineAffinityAndStabilityScores(0.6, 0.2, 0.5), Is.EqualTo(0.4).Within(1e-12), "equal weights");
        var rng = new Random(31);
        for (int i = 0; i < 100; i++)
        {
            double a = rng.NextDouble(), s = rng.NextDouble(), w = rng.NextDouble();
            double c = OncologyAnalyzer.CombineAffinityAndStabilityScores(a, s, w);
            Assert.That(c, Is.InRange(Math.Min(a, s) - 1e-12, Math.Max(a, s) + 1e-12), "INV-12 lies between its inputs");
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CombineAffinityAndStabilityScores(0.6, 0.2, 1.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CombineAffinityAndStabilityScores(0.6, 0.2, double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CombineAffinityAndStabilityScores(1.2, 0.2));
    }

    // C2 - harmonic mean of ranks (S1.7, A6): 2*2*8/(2+8) = 3.2.
    [Test]
    public void CombineRanksHarmonic_HandValues()
    {
        Assert.That(OncologyAnalyzer.CombineRanksHarmonic(2, 8), Is.EqualTo(3.2).Within(1e-12), "2ab/(a+b) = 32/10");
        Assert.That(OncologyAnalyzer.CombineRanksHarmonic(5, 5), Is.EqualTo(5.0).Within(1e-12), "equal ranks");
        Assert.That(OncologyAnalyzer.CombineRanksHarmonic(0, 8), Is.EqualTo(0.0), "a zero rank gives 0 (limit of the harmonic mean)");
        Assert.That(OncologyAnalyzer.CombineRanksHarmonic(0, 0), Is.EqualTo(0.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CombineRanksHarmonic(-1, 8));
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CombineRanksHarmonic(1, double.NaN));
    }

    #endregion
}
