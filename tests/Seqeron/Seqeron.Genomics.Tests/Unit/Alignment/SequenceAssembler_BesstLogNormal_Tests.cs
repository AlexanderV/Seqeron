// ASSEMBLY-SCAFFOLD-001 R2-WP8 (A19-16 remainder) — BESST log-normal gap estimator (mathstats 0.2.6.5 log_normal_param_est.GapEstimator)
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R2-WP8 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Oracle: tools/review/oracles/B10/besst_lognormal_oracle.py — literal transcription of the source; 320 cases (240 NR, 80 linear, 16 where the
//         Python source raises; `stable` = the result survives 1-ulp erf jitter and 1-ulp changes of mu/sigma: 295 stable, 25 ill-conditioned) embedded as TestData/Assembly/besst_lognormal_oracle.jsonl.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_BesstLogNormal_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("besst_lognormal_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static GapEstimate Run(JsonElement row)
    {
        var obs = row.GetProperty("obs").EnumerateArray().Select(e => (double)e.GetInt32()).ToList();
        var method = row.GetProperty("method").GetString() == "linear" ? LogNormalGapMethod.Linear : LogNormalGapMethod.NewtonRaphson;
        return EstimateGapSizeLogNormal(row.GetProperty("mu").GetDouble(), row.GetProperty("sigma").GetDouble(), row.GetProperty("r").GetInt32(),
            row.GetProperty("c1").GetInt32(), row.GetProperty("c2").GetInt32(), obs, method);
    }

    [Test]
    public void EstimateGapSizeLogNormal_MatchesBesstSource_320Cases()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(200));
        int compared = 0, thrown = 0, nr = 0, linear = 0, unstable = 0;
        foreach (var row in rows)
        {
            if (!row.GetProperty("stable").GetBoolean())
            {
                // ill-conditioned (the source's g(d) is a 1e-8 difference of 1e2 terms): a 1-ulp change of erf/exp/log moves the root or turns a zero division on/off; only sanity here
                unstable++;
                try { Assert.That(double.IsFinite(Run(row).Gap), Is.True); } catch (InvalidOperationException) { /* source raises too or may raise */ }
                continue;
            }

            if (row.TryGetProperty("error", out var err))
            {
                Assert.Throws<InvalidOperationException>(() => Run(row), $"{err.GetString()}: {row}");
                thrown++;
                continue;
            }

            double expected = row.GetProperty("gap").GetDouble();
            var got = Run(row);
            Assert.That(got.Gap, Is.EqualTo(expected).Within(1e-6 * Math.Max(1, Math.Abs(expected))), row.ToString());
            Assert.That(double.IsNaN(got.StdDevGivenGap), Is.True);
            compared++;
            if (row.GetProperty("method").GetString() == "linear") linear++; else nr++;
        }

        Assert.That(compared, Is.GreaterThanOrEqualTo(280));
        Assert.That(nr, Is.GreaterThanOrEqualTo(200));
        Assert.That(compared + thrown, Is.GreaterThanOrEqualTo(290));
        Assert.That(linear, Is.GreaterThanOrEqualTo(60));
        Assert.That(thrown, Is.GreaterThanOrEqualTo(3));
        Assert.That(unstable, Is.LessThanOrEqualTo(30), "only the ill-conditioned cases (25 of 320) are exempt");
    }

    [Test]
    public void EstimateGapSizeLogNormal_HandComputed_LongContigs()
    {
        // mu = ln 1000, sigma 0.2, r 100, contigs 1e5, observations 700..900 (mean 800): the transcription of the source gives 143.1... (NR)
        var obs = new double[] { 700, 750, 800, 850, 900 };
        var nr = EstimateGapSizeLogNormal(Math.Log(1000), 0.2, 100, 100_000, 100_000, obs);
        var lin = EstimateGapSizeLogNormal(Math.Log(1000), 0.2, 100, 100_000, 100_000, obs, LogNormalGapMethod.Linear);
        Assert.That(nr.UsedMaximumLikelihood, Is.True);
        Assert.That(nr.NaiveGap, Is.EqualTo(Math.Exp(Math.Log(1000) + 0.02) - 800).Within(1e-9));
        Assert.That(nr.Observations, Is.EqualTo(5));
        // both root finders locate the same crossing of the two curves (linear has the stepSize resolution)
        Assert.That(lin.Gap, Is.EqualTo(nr.Gap).Within(0.1 * 1000 * 0.2 * 1.05 + 1));
    }

    [Test]
    public void EstimateGapSizeLogNormal_LowerBoundAboveUpperBound_ReturnsLowerBound()
    {
        // observations far above the log-normal range: bracket lower = mode - o_max > upper = floor(q - mean of the three largest)
        var got = EstimateGapSizeLogNormal(Math.Log(500), 0.1, 50, 10_000, 10_000, new double[] { 100, 20_000 });
        Assert.That(got.UsedMaximumLikelihood, Is.False);
        double mode = Math.Exp(Math.Log(500) - 0.01);
        Assert.That(got.Gap, Is.EqualTo(Math.Max(Math.Max(-50 + 1, -10_000 + 100), mode - 20_000)).Within(1e-9));
    }

    [Test]
    public void EstimateGapSizeLogNormal_ConsumesInsertSizeEstimate()
    {
        var rng = new Random(7);
        var inserts = Enumerable.Range(0, 3000).Select(_ => (int)Math.Round(Math.Exp(Math.Log(900) + 0.3 * NextGaussian(rng)))).ToList();
        var est = EstimateInsertSize(inserts);
        Assert.That(est.LogNormal, Is.True);
        var obs = new double[] { 600, 700, 800, 900 };
        var viaLibrary = EstimateGapSizeLogNormal(est, 100, 50_000, 40_000, obs);
        var direct = EstimateGapSizeLogNormal(est.LogNormalMu, est.LogNormalSigma, 100, 50_000, 40_000, obs);
        Assert.That(viaLibrary, Is.EqualTo(direct));
        Assert.Throws<ArgumentException>(() => EstimateGapSizeLogNormal(default(InsertSizeEstimate), 100, 5000, 5000, obs));
    }

    [Test]
    public void EstimateGapSizeLogNormal_DoesNotMutateInputAndIgnoresOrder()
    {
        var obs = new double[] { 900, 700, 850, 800 };
        var copy = (double[])obs.Clone();
        var a = EstimateGapSizeLogNormal(Math.Log(1000), 0.2, 100, 20_000, 30_000, obs);
        Assert.That(obs, Is.EqualTo(copy));
        var b = EstimateGapSizeLogNormal(Math.Log(1000), 0.2, 100, 30_000, 20_000, obs.OrderBy(o => o).ToArray());
        Assert.That(b, Is.EqualTo(a), "contig order and observation order do not matter (c_min/c_max, sorted observations)");
    }

    [Test]
    public void EstimateGapSizeLogNormal_InvalidArguments_Throw()
    {
        var o = new double[] { 800 };
        Assert.Throws<ArgumentNullException>(() => EstimateGapSizeLogNormal(6.9, 0.2, 100, 5000, 5000, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateGapSizeLogNormal(6.9, 0, 100, 5000, 5000, o));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateGapSizeLogNormal(double.NaN, 0.2, 100, 5000, 5000, o));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateGapSizeLogNormal(6.9, 0.2, 0, 5000, 5000, o));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateGapSizeLogNormal(6.9, 0.2, 100, 0, 5000, o));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateGapSizeLogNormal(6.9, 0.2, 100, 5000, 5000, Array.Empty<double>()));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateGapSizeLogNormal(6.9, 0.2, 100, 5000, 5000, new[] { double.NaN }));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateGapSizeLogNormal(6.9, 0.2, 100, 5000, 5000, o, LogNormalGapMethod.Linear, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateGapSizeLogNormal(6.9, 40, 100, 5000, 5000, o), "exp(sigma^2) overflows");
    }

    private static double NextGaussian(Random rng)
    {
        double u1 = 1.0 - rng.NextDouble(), u2 = rng.NextDouble();
        return Math.Sqrt(-2.0 * Math.Log(u1)) * Math.Cos(2.0 * Math.PI * u2);
    }
}
