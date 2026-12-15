using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (R10-WP12, A22-10): direct oracle tests of the public tblastn statistics helpers
/// (<see cref="BlastSumStatistics"/>, <see cref="BlastCompositionAdjustment"/>). Reference values come from
/// <c>tools/review/oracles/B10/blast_helpers_oracle.py</c>, an independent transcription of the NCBI C text
/// (blast_stat.c, ncbi_math.c, composition_adjustment.c); iterative C solvers are replaced by scipy brentq / Sinkhorn tilting.
/// </summary>
[TestFixture]
public class BlastHelpers_DirectOracle_Tests
{
    private static List<JsonElement> Rows(string op)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("blast_helpers_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var list = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            if (doc.RootElement.GetProperty("op").GetString() == op) list.Add(doc.RootElement.Clone());
        }
        return list;
    }

    private static double[] Vec(JsonElement e) => [.. e.EnumerateArray().Select(x => x.GetDouble())];

    private static double[,] Mat(JsonElement e)
    {
        var rows = e.EnumerateArray().Select(r => Vec(r)).ToArray();
        var m = new double[rows.Length, rows[0].Length];
        for (int i = 0; i < rows.Length; i++)
            for (int j = 0; j < rows[i].Length; j++) m[i, j] = rows[i][j];
        return m;
    }

    private static int[,] IntMat(JsonElement e)
    {
        var rows = e.EnumerateArray().Select(r => r.EnumerateArray().Select(x => x.GetInt32()).ToArray()).ToArray();
        var m = new int[rows.Length, rows[0].Length];
        for (int i = 0; i < rows.Length; i++)
            for (int j = 0; j < rows[i].Length; j++) m[i, j] = rows[i][j];
        return m;
    }

    private static void AssertRel(double actual, double expected, double rel, string what)
    {
        double tol = Math.Max(Math.Abs(expected) * rel, 1e-300);
        Assert.That(actual, Is.EqualTo(expected).Within(tol), what);
    }

    // ---------------- BlastSumStatistics ----------------

    [Test]
    public void SumGapE_Small_Uneven_Large_EqualTheNcbiTranscription_ForEveryNum()
    {
        int n = 0;
        var kinds = new HashSet<string>();
        foreach (var r in Rows("sumE"))
        {
            int num = r.GetProperty("num").GetInt32();
            double xsum = r.GetProperty("xsum").GetDouble();
            int ql = r.GetProperty("ql").GetInt32(), sl = r.GetProperty("sl").GetInt32();
            long ss = r.GetProperty("ss").GetInt64();
            double wd = r.GetProperty("wd").GetDouble();
            string kind = r.GetProperty("kind").GetString()!;
            double actual = kind switch
            {
                "small" => BlastSumStatistics.SmallGapSumE(r.GetProperty("sp").GetInt32(), num, xsum, ql, sl, ss, wd),
                "uneven" => BlastSumStatistics.UnevenGapSumE(r.GetProperty("qsp").GetInt32(), r.GetProperty("ssp").GetInt32(), num, xsum, ql, sl, ss, wd),
                _ => BlastSumStatistics.LargeGapSumE(num, xsum, ql, sl, ss, wd),
            };
            // tables / closed form to 1e-9; the Romberg integral (num >= 5, epsilon 0.002) and the Lukes ln-gamma (10 digits) to 1e-6
            AssertRel(actual, r.GetProperty("e").GetDouble(), num >= 5 ? 1e-6 : 1e-8, $"{kind} num={num} xsum={xsum}");
            kinds.Add($"{kind}{num}");
            n++;
        }
        Assert.That(n, Is.GreaterThanOrEqualTo(110));
        Assert.That(kinds, Does.Contain("uneven1").And.Contain("small4").And.Contain("large6").And.Contain("uneven8"));
    }

    [Test]
    public void SumE_ZeroWeightDivisor_ReturnsInt4Max()
    {
        Assert.That(BlastSumStatistics.LargeGapSumE(1, 1.0, 100, 100, 10_000, 0.0), Is.EqualTo((double)int.MaxValue));
        Assert.That(BlastSumStatistics.SmallGapSumE(50, 2, 5.0, 100, 100, 10_000, 0.0), Is.EqualTo((double)int.MaxValue));
        Assert.That(BlastSumStatistics.UnevenGapSumE(50, 41, 3, 5.0, 100, 100, 10_000, 0.0), Is.EqualTo((double)int.MaxValue));
    }

    [Test]
    public void KarlinPtoE_EqualsMinusLog1pMinusP_WithTheNcbiBoundaryValues()
    {
        int n = 0;
        foreach (var r in Rows("ptoe"))
        {
            double p = r.GetProperty("p").GetDouble();
            AssertRel(BlastSumStatistics.KarlinPtoE(p), r.GetProperty("e").GetDouble(), 1e-12, $"p={p}");
            n++;
        }
        Assert.That(n, Is.EqualTo(10));
        Assert.That(BlastSumStatistics.KarlinPtoE(1e-12), Is.EqualTo(1e-12).Within(1e-24), "no cancellation for tiny p");
    }

    [Test]
    public void SumP_AllRanges_EqualTheNcbiTranscription()
    {
        int n = 0;
        foreach (var r in Rows("sumP"))
        {
            int k = r.GetProperty("r").GetInt32();
            double s = r.GetProperty("s").GetDouble();
            AssertRel(BlastSumStatistics.SumP(k, s), r.GetProperty("p").GetDouble(), k >= 5 ? 1e-6 : 1e-9, $"r={k} s={s}");
            n++;
        }
        Assert.That(n, Is.EqualTo(72));
    }

    [Test]
    public void LnFactorial_EqualsTheLukesSeries_To1e9_AndIsZeroForNonPositive()
    {
        int n = 0;
        foreach (var r in Rows("lnfact"))
        {
            double x = r.GetProperty("x").GetDouble();
            double expected = r.GetProperty("v").GetDouble();
            Assert.That(BlastSumStatistics.LnFactorial(x), Is.EqualTo(expected).Within(1e-9 * Math.Max(1.0, Math.Abs(expected))), $"x={x}");
            n++;
        }
        Assert.That(n, Is.EqualTo(12));
        Assert.That(BlastSumStatistics.LnFactorial(5), Is.EqualTo(Math.Log(120)).Within(1e-9));
    }

    // ---------------- BlastCompositionAdjustment ----------------

    [Test]
    public void GetRelativeEntropy_EqualsTheSquareRootedSymmetricDivergence()
    {
        int n = 0;
        foreach (var r in Rows("relent"))
        {
            AssertRel(BlastCompositionAdjustment.GetRelativeEntropy(Vec(r.GetProperty("a")), Vec(r.GetProperty("b"))), r.GetProperty("v").GetDouble(), 1e-12, "relent");
            n++;
        }
        Assert.That(n, Is.EqualTo(12));
        var p = Enumerable.Repeat(0.05, 20).ToArray();
        Assert.That(BlastCompositionAdjustment.GetRelativeEntropy(p, p), Is.EqualTo(0.0));
    }

    [Test]
    public void ApplyPseudocounts_MixesTheNormalisedProbabilitiesWithTheBackground()
    {
        int n = 0;
        foreach (var r in Rows("pseudo"))
        {
            var probs = Vec(r.GetProperty("p"));
            BlastCompositionAdjustment.ApplyPseudocounts(probs, r.GetProperty("n").GetInt32(), Vec(r.GetProperty("bg")), r.GetProperty("pc").GetInt32());
            var expected = Vec(r.GetProperty("v"));
            for (int i = 0; i < 20; i++) Assert.That(probs[i], Is.EqualTo(expected[i]).Within(1e-13), $"row {n} aa {i}");
            Assert.That(probs.Sum(), Is.EqualTo(1.0).Within(1e-12));
            n++;
        }
        Assert.That(n, Is.EqualTo(12));
    }

    [Test]
    public void CalcLambdaFullPrecision_And_MatrixEntropy_EqualBrentqRoot()
    {
        int n = 0, failures = 0;
        foreach (var r in Rows("lamfp"))
        {
            var score = Mat(r.GetProperty("score"));
            var rp = Vec(r.GetProperty("rp"));
            var cp = Vec(r.GetProperty("cp"));
            double expected = r.GetProperty("lam").GetDouble();
            double lam = BlastCompositionAdjustment.CalcLambdaFullPrecision(score, 20, rp, cp, 1e-7, 1e-5, 100, out int its);
            if (expected < 0)
            {
                Assert.That(lam, Is.EqualTo(-1.0));
                Assert.That(its, Is.EqualTo(100), "failure reports the iteration limit");
                failures++;
            }
            else
            {
                Assert.That(lam, Is.EqualTo(expected).Within(1e-6 * expected), $"case {n}");
                Assert.That(its, Is.LessThan(100));
                Assert.That(BlastCompositionAdjustment.MatrixEntropy(score, 20, rp, cp, expected),
                    Is.EqualTo(r.GetProperty("ent").GetDouble()).Within(1e-12), $"entropy case {n}");
            }
            n++;
        }
        Assert.That(n, Is.EqualTo(11));
        Assert.That(failures, Is.EqualTo(1));
    }

    [Test]
    public void CalcLambda_IntegerScoreDistribution_EqualsBrentqRoot()
    {
        int n = 0;
        foreach (var r in Rows("calclambda"))
        {
            double expected = r.GetProperty("lam").GetDouble();
            double lam = BlastCompositionAdjustment.CalcLambda(Vec(r.GetProperty("p")), r.GetProperty("lo").GetInt32(), r.GetProperty("hi").GetInt32(), 0.3);
            Assert.That(lam, Is.EqualTo(expected).Within(1e-6 * expected), $"case {n}");
            n++;
        }
        Assert.That(n, Is.EqualTo(12));
        // non-negative mean score: no positive root
        Assert.That(BlastCompositionAdjustment.CalcLambda([0.2, 0.2, 0.6], -1, 1, 0.3), Is.EqualTo(-1.0));
    }

    [Test]
    public void IdealUngappedLambda_EqualsBrentqRootOfBlosum62UnderTheRobinsonBackground()
    {
        double expected = Rows("ideal").Single().GetProperty("v").GetDouble();
        Assert.That(BlastCompositionAdjustment.IdealUngappedLambda(), Is.EqualTo(expected).Within(1e-7));
        Assert.That(expected, Is.EqualTo(0.3176).Within(5e-4), "NCBI ideal ungapped BLOSUM62 lambda");
    }

    [Test]
    public void TargetFreqEntropy_And_EntropyOldFreqNewContext_EqualTheDefinitions()
    {
        var joint = Mat(Rows("tfent").Single().GetProperty("freq"));
        AssertRel(BlastCompositionAdjustment.TargetFreqEntropy(joint), Rows("tfent").Single().GetProperty("v").GetDouble(), 1e-12, "TargetFreqEntropy");
        int n = 0;
        foreach (var r in Rows("entold"))
        {
            int status = BlastCompositionAdjustment.EntropyOldFreqNewContext(out double entropy, out double lambda, out int its, Mat(r.GetProperty("freq")),
                Vec(r.GetProperty("rp")), Vec(r.GetProperty("cp")));
            Assert.That(status, Is.EqualTo(0));
            Assert.That(its, Is.LessThan(100));
            double expectedLambda = r.GetProperty("lam").GetDouble();
            Assert.That(lambda, Is.EqualTo(expectedLambda).Within(1e-6 * expectedLambda));
            Assert.That(entropy, Is.EqualTo(r.GetProperty("ent").GetDouble()).Within(1e-5));
            n++;
        }
        Assert.That(n, Is.EqualTo(6));
    }

    [Test]
    public void TrueAaToStdTargetFreqs_NormalisesAndSumsTheAmbiguityRows()
    {
        var r = Rows("std").Single();
        var std = BlastCompositionAdjustment.TrueAaToStdTargetFreqs(Mat(r.GetProperty("freq")));
        var expected = Mat(r.GetProperty("v"));
        for (int i = 0; i < 28; i++)
            for (int j = 0; j < 28; j++)
                Assert.That(std[i, j], Is.EqualTo(expected[i, j]).Within(1e-15), $"[{i},{j}]");
    }

    [Test]
    public void Int4MatrixFromFreq_RoundsLogRatioOverLambda_AndUsesScoreMinForZeroFrequencies()
    {
        var r = Rows("int4").Single();
        var matrix = new int[28, 28];
        BlastCompositionAdjustment.Int4MatrixFromFreq(matrix, Mat(r.GetProperty("freq")), r.GetProperty("lam").GetDouble());
        var expected = IntMat(r.GetProperty("v"));
        int zeros = 0;
        for (int i = 0; i < 28; i++)
            for (int j = 0; j < 28; j++)
            {
                Assert.That(matrix[i, j], Is.EqualTo(expected[i, j]), $"[{i},{j}]");
                if (expected[i, j] == BlastCompositionAdjustment.ScoreMin) zeros++;
            }
        Assert.That(zeros, Is.GreaterThan(0));
    }

    [Test]
    public void CompositionBasedStats_ScalesTheStartMatrix_ByTheObservedLambdaRatio()
    {
        int n = 0;
        foreach (var r in Rows("cbstats"))
        {
            var info = BlastCompositionAdjustment.CreateMatrixInfo(32);
            var q = BlastCompositionAdjustment.ReadComposition(BlastCompositionAdjustment.Encode(r.GetProperty("q").GetString()!));
            var s = BlastCompositionAdjustment.ReadComposition(BlastCompositionAdjustment.Encode(r.GetProperty("s").GetString()!));
            var matrix = new int[28, 28];
            double ratio = BlastCompositionAdjustment.CompositionBasedStats(matrix, info, q.Prob, s.Prob, 0);
            Assert.That(ratio, Is.EqualTo(r.GetProperty("ratio").GetDouble()).Within(1e-7), $"case {n}");
            var expected = IntMat(r.GetProperty("matrix"));
            for (int i = 0; i < 28; i++)
                for (int j = 0; j < 28; j++)
                    Assert.That(matrix[i, j], Is.EqualTo(expected[i, j]), $"case {n} [{i},{j}]");
            n++;
        }
        Assert.That(n, Is.EqualTo(14));
    }

    [Test]
    public void CompositionMatrixAdj_EveryRule_EqualsTheSinkhornTiltOracleMatrix()
    {
        int n = 0;
        var rules = new HashSet<int>();
        foreach (var r in Rows("cma"))
        {
            int rule = r.GetProperty("rule").GetInt32();
            var info = BlastCompositionAdjustment.CreateMatrixInfo(32);
            var q = BlastCompositionAdjustment.ReadComposition(BlastCompositionAdjustment.Encode(r.GetProperty("q").GetString()!));
            var s = BlastCompositionAdjustment.ReadComposition(BlastCompositionAdjustment.Encode(r.GetProperty("s").GetString()!));
            var matrix = new int[28, 28];
            int status = BlastCompositionAdjustment.CompositionMatrixAdj(matrix, (BlastCompositionAdjustment.Rule)rule, q.NumTrueAminoAcids,
                s.NumTrueAminoAcids, q.Prob, s.Prob, BlastCompositionAdjustment.ReMatrixAdjustmentPseudocounts, BlastCompositionAdjustment.FixedReBlosum62,
                new BlastCompositionAdjustment.Workspace(), info);
            Assert.That(status, Is.EqualTo(0), $"case {n}");
            var expected = IntMat(r.GetProperty("matrix"));
            int diff = 0;
            for (int i = 0; i < 28; i++)
                for (int j = 0; j < 28; j++)
                    if (matrix[i, j] != expected[i, j]) diff++;
            Assert.That(diff, Is.EqualTo(0), $"case {n} rule {rule}");
            rules.Add(rule);
            n++;
        }
        Assert.That(n, Is.EqualTo(10));
        Assert.That(rules.Count, Is.GreaterThanOrEqualTo(3));
    }

    [Test]
    public void AdjustScores_ScaleMode_MatchesCompositionBasedStats_AndEmptyCompositionReturns1()
    {
        var r = Rows("cbstats").First();
        var info = BlastCompositionAdjustment.CreateMatrixInfo(32);
        var q = BlastCompositionAdjustment.ReadComposition(BlastCompositionAdjustment.Encode(r.GetProperty("q").GetString()!));
        var s = BlastCompositionAdjustment.ReadComposition(BlastCompositionAdjustment.Encode(r.GetProperty("s").GetString()!));
        var matrix = new int[28, 28];
        int status = BlastCompositionAdjustment.AdjustScores(matrix, q, r.GetProperty("q").GetString()!.Length, s, r.GetProperty("s").GetString()!.Length, info,
            BlastCompositionAdjustment.Mode.ScaleMatrix, 20, new BlastCompositionAdjustment.Workspace(), out var rule, out double ratio);
        Assert.That(status, Is.EqualTo(0));
        Assert.That(rule, Is.EqualTo(BlastCompositionAdjustment.Rule.ScaleOldMatrix));
        Assert.That(ratio, Is.EqualTo(r.GetProperty("ratio").GetDouble()).Within(1e-7));
        var expected = IntMat(r.GetProperty("matrix"));
        for (int i = 0; i < 28; i++)
            for (int j = 0; j < 28; j++) Assert.That(matrix[i, j], Is.EqualTo(expected[i, j]));
        var empty = BlastCompositionAdjustment.ReadComposition(BlastCompositionAdjustment.Encode("XXXX"));
        Assert.That(BlastCompositionAdjustment.AdjustScores(new int[28, 28], empty, 4, s, 100, info, BlastCompositionAdjustment.Mode.Conditional, 20,
            new BlastCompositionAdjustment.Workspace(), out _, out _), Is.EqualTo(1));
    }
}
