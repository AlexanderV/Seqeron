// ASSEMBLY-SCAFFOLD-001 R2-WP7 (A19-16 a, b) — BESST stddev_given_d and library insert-size estimation
// Evidence: docs/Evidence/ASSEMBLY-SCAFFOLD-001-Evidence.md (R2-WP7 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-SCAFFOLD-001.md
// Sources: mathstats 0.2.6.5 param_est.py (stddev_given_d), BESST 2.2.8 libmetrics.py (get_metrics, getdistr), mathstats normal.py (MaxObsDistr).
// Oracle: tools/review/oracles/B10/besst_estimators_oracle.py — literal transcription of the sources (+ scipy quad cross-check),
//         240 + 220 cases embedded as TestData/Assembly/besst_stddev_oracle.jsonl and besst_insert_oracle.jsonl.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_BesstEstimators_Tests
{
    private static List<JsonElement> Rows(string suffix)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith(suffix, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    [Test]
    public void GapObservationStdDev_MatchesBesstAndQuadrature_240Cases()
    {
        var rows = Rows("besst_stddev_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(200));
        int besstChecked = 0;
        foreach (var row in rows)
        {
            double mu = row.GetProperty("mu").GetDouble(), sd = row.GetProperty("sd").GetDouble();
            int r = row.GetProperty("r").GetInt32(), c1 = row.GetProperty("c1").GetInt32(), c2 = row.GetProperty("c2").GetInt32();
            double d = row.GetProperty("d").GetDouble(), quad = row.GetProperty("quad").GetDouble(), besst = row.GetProperty("besst").GetDouble();
            double got = GapObservationStdDev(mu, sd, r, c1, c2, d);

            Assert.That(got, Is.EqualTo(quad).Within(1e-7 * quad), $"quad: {row}");
            // BESST's un-centred closed form overflows / cancels for some parameters (flag besst_ok = agrees with quadrature to 1e-6).
            if (row.GetProperty("besst_ok").GetBoolean())
            {
                Assert.That(got, Is.EqualTo(besst).Within(1e-6 * besst), $"besst: {row}");
                besstChecked++;
            }
        }
        Assert.That(besstChecked, Is.GreaterThanOrEqualTo(180));
    }

    [Test]
    public void GapObservationStdDev_LongContigs_HandComputed()
    {
        // mu 1000, sigma 100, r 100, contigs 1e5, d 300: weight rising from x = 499, so the density is N(x) * (x - 499) / G on [499, 1500]
        // (5 sigma clamp). scipy quad of the three pieces and the literal BESST transcription both give 97.987031748 (sd of the
        // untruncated N would be 100).
        double got = GapObservationStdDev(1000, 100, 100, 100_000, 100_000, 300);
        Assert.That(got, Is.EqualTo(97.98703174800137).Within(1e-7));
    }

    [Test]
    public void GapObservationStdDev_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => GapObservationStdDev(0, 10, 50, 500, 500, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => GapObservationStdDev(300, 0, 50, 500, 500, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => GapObservationStdDev(300, 30, 0, 500, 500, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => GapObservationStdDev(300, 30, 50, 10, 500, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => GapObservationStdDev(300, 30, 50, 500, 500, double.NaN));
    }

    [Test]
    public void EstimateGapSize_ReportsStdDevGivenTheEstimatedGap()
    {
        var est = EstimateGapSize(300, 30, 150, 2042, 5695, new[] { 324.37760713636584 });
        Assert.That(est.UsedMaximumLikelihood, Is.True);
        Assert.That(est.StdDevGivenGap, Is.EqualTo(GapObservationStdDev(300, 30, 150, 2042, 5695, est.Gap)).Within(1e-12));

        var naive = EstimateGapSize(300, 100, 50, 150, 5000, new[] { 250.0 });
        Assert.That(naive.UsedMaximumLikelihood, Is.False);
        Assert.That(double.IsNaN(naive.StdDevGivenGap), Is.True);
    }

    [Test]
    public void EstimateInsertSize_MatchesBesstLibmetrics_220Cases()
    {
        var rows = Rows("besst_insert_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(200));
        int logNormal = 0;
        foreach (var row in rows)
        {
            var ins = row.GetProperty("inserts").EnumerateArray().Select(x => x.GetInt32()).ToList();
            var ctgs = row.GetProperty("contigs").EnumerateArray().Select(x => x.GetInt32()).ToList();
            var e = EstimateInsertSize(ins, ctgs, minObservations: 30);

            Assert.Multiple(() =>
            {
                Assert.That(e.Retained, Is.EqualTo(row.GetProperty("retained").GetInt32()));
                Assert.That(e.UnadjustedMean, Is.EqualTo(row.GetProperty("unadj_mean").GetDouble()).Within(1e-9));
                Assert.That(e.UnadjustedStdDev, Is.EqualTo(row.GetProperty("unadj_sd").GetDouble()).Within(1e-9));
                Assert.That(e.UnadjustedSkewness, Is.EqualTo(row.GetProperty("unadj_skew").GetDouble()).Within(1e-9));
                Assert.That(e.Mean, Is.EqualTo(row.GetProperty("mean").GetDouble()).Within(1e-7));
                Assert.That(e.StdDev, Is.EqualTo(row.GetProperty("sd").GetDouble()).Within(1e-7));
                Assert.That(e.Skewness, Is.EqualTo(row.GetProperty("skew").GetDouble()).Within(1e-6));
                Assert.That(e.Median, Is.EqualTo(row.GetProperty("median").GetDouble()));
                Assert.That(e.Mode, Is.EqualTo(row.GetProperty("mode").GetDouble()));
                Assert.That(e.LogNormal, Is.EqualTo(row.GetProperty("lognormal").GetBoolean()));
                Assert.That(e.LogNormalMu, Is.EqualTo(row.GetProperty("ln_mu").GetDouble()).Within(1e-12));
                Assert.That(e.LogNormalSigma, Is.EqualTo(row.GetProperty("ln_sigma").GetDouble()).Within(1e-12));
                Assert.That(e.Observations, Is.EqualTo(ins.Count));
            });
            if (e.LogNormal) logNormal++;
        }
        Assert.That(logNormal, Is.GreaterThan(20), "both branches of the log-normal decision are covered");
    }

    [Test]
    public void EstimateInsertSize_TailTrimming_RemovesTheFarOutliers_HandComputed()
    {
        // 200 inserts at 500 +- 10 (alternating) and two at 5000: the outliers are beyond mean + k*s (k = 1.5 * MaxObsDistr(202, .95) ~ 6.5)
        // in the first pass? s is inflated by them (mean 545, s ~ 320): 5000 - 545 = 4455 > 6.5*320 = 2080 -> removed.
        var ins = new List<int>();
        for (int i = 0; i < 200; i++) ins.Add(i % 2 == 0 ? 490 : 510);
        ins.Add(5000); ins.Add(5000);
        var e = EstimateInsertSize(ins, null, minObservations: 30);

        Assert.That(e.Observations, Is.EqualTo(202));
        Assert.That(e.Retained, Is.EqualTo(200));
        Assert.That(e.UnadjustedMean, Is.EqualTo(500.0).Within(1e-12));
        Assert.That(e.UnadjustedStdDev, Is.EqualTo(Math.Sqrt(200 * 100.0 / 199)).Within(1e-12));
        Assert.That(e.LogNormal, Is.False);
    }

    [Test]
    public void EstimateInsertSize_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => EstimateInsertSize(null!));
        Assert.Throws<ArgumentException>(() => EstimateInsertSize(new[] { 300, 310, 320 }));            // < 1000 observations (BESST exits)
        Assert.Throws<ArgumentException>(() => EstimateInsertSize(new[] { 300, -1, 320 }, null, 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateInsertSize(new[] { 300, 310, 320 }, null, 2));
        Assert.Throws<ArgumentException>(() => EstimateInsertSize(new[] { 300, 310, 320 }, new[] { -5 }, 3));
    }
}
