// ASSEMBLY-COMPLETE-001 R2-WP8 (A19-19 remainder) — MINPACK lmdif/lmder port (minpack.lm: lmdif.f, lmder.f, fdjac2.f, lmpar.f, qrfac.f, qrsolv.f, enorm.f,
// nls_lm.c clamping driver) and GenomeScope with optimizer Minpack.
// Evidence: docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md (R2-WP8 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-COMPLETE-001.md
// Oracle: tools/review/oracles/B10/minpack_oracle.py — unbounded problems = scipy.optimize.leastsq (MINPACK lmdif/lmder) results (175 cases),
//         bounded problems = numpy transcription of lmdif + nls_lm.c clamping (187 cases; the transcription itself agrees with scipy on the
//         unbounded set); genomescope_minpack_oracle.py = GenomeScope driver with that optimiser (embedded in this file).

using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_Minpack_Tests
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

    private static double[] Doubles(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(e => e.GetDouble()).ToArray();

    private static (Func<double[], double[]> F, Func<double[], double[,]> J) Problem(JsonElement row)
    {
        string kind = row.GetProperty("kind").GetString()!;
        double[] t = row.TryGetProperty("t", out _) ? Doubles(row, "t") : Array.Empty<double>();
        double[] y = row.TryGetProperty("y", out _) ? Doubles(row, "y") : Array.Empty<double>();
        int n = t.Length;
        switch (kind)
        {
            case "exp":
                return (q => Enumerable.Range(0, n).Select(i => q[0] * Math.Exp(-q[1] * t[i]) + q[2] - y[i]).ToArray(),
                    q =>
                    {
                        var j = new double[n, 3];
                        for (int i = 0; i < n; i++) { j[i, 0] = Math.Exp(-q[1] * t[i]); j[i, 1] = -q[0] * t[i] * Math.Exp(-q[1] * t[i]); j[i, 2] = 1; }
                        return j;
                    });
            case "gauss":
                return (q => Enumerable.Range(0, n).Select(i => q[0] * Math.Exp(-(t[i] - q[1]) * (t[i] - q[1]) / (2 * q[2] * q[2])) - y[i]).ToArray(),
                    q =>
                    {
                        var j = new double[n, 3];
                        for (int i = 0; i < n; i++)
                        {
                            double e = Math.Exp(-(t[i] - q[1]) * (t[i] - q[1]) / (2 * q[2] * q[2]));
                            j[i, 0] = e; j[i, 1] = q[0] * e * (t[i] - q[1]) / (q[2] * q[2]); j[i, 2] = q[0] * e * (t[i] - q[1]) * (t[i] - q[1]) / (q[2] * q[2] * q[2]);
                        }
                        return j;
                    });
            case "logistic":
                return (q => Enumerable.Range(0, n).Select(i => q[0] / (1 + Math.Exp(-q[1] * (t[i] - q[2]))) - y[i]).ToArray(),
                    q =>
                    {
                        var j = new double[n, 3];
                        for (int i = 0; i < n; i++)
                        {
                            double e = Math.Exp(-q[1] * (t[i] - q[2])), s = 1 + e;
                            j[i, 0] = 1 / s; j[i, 1] = q[0] * (t[i] - q[2]) * e / (s * s); j[i, 2] = -q[0] * q[1] * e / (s * s);
                        }
                        return j;
                    });
            case "rosen":
                return (q => new[] { 10 * (q[1] - q[0] * q[0]), 1 - q[0] }, q => new[,] { { -20 * q[0], 10.0 }, { -1.0, 0.0 } });
            case "powell":
                return (q => new[] { q[0] + 10 * q[1], Math.Sqrt(5) * (q[2] - q[3]), (q[1] - 2 * q[2]) * (q[1] - 2 * q[2]), Math.Sqrt(10) * (q[0] - q[3]) * (q[0] - q[3]) },
                    q => new[,]
                    {
                        { 1, 10, 0, 0 }, { 0, 0, Math.Sqrt(5), -Math.Sqrt(5) },
                        { 0, 2 * (q[1] - 2 * q[2]), -4 * (q[1] - 2 * q[2]), 0 },
                        { 2 * Math.Sqrt(10) * (q[0] - q[3]), 0, 0, -2 * Math.Sqrt(10) * (q[0] - q[3]) },
                    });
            case "poly":
                int deg = row.GetProperty("x0").GetArrayLength();
                return (q => Enumerable.Range(0, n).Select(i => Enumerable.Range(0, deg).Sum(k => q[k] * Math.Pow(t[i], k)) - y[i]).ToArray(),
                    q =>
                    {
                        var j = new double[n, deg];
                        for (int i = 0; i < n; i++)
                            for (int k = 0; k < deg; k++) j[i, k] = Math.Pow(t[i], k);
                        return j;
                    });
            default:
                throw new InvalidOperationException(kind);
        }
    }

    /// <summary>info codes 1-3 (ftol / xtol / both) are decided by tests at ~1e-8 that can sit at the last ulp; the other codes must be equal.</summary>
    private static void AssertInfo(int actual, int expected, JsonElement row)
    {
        if (expected is >= 1 and <= 3) Assert.That(actual, Is.InRange(1, 3), $"info {row}");
        else Assert.That(actual, Is.EqualTo(expected), $"info {row}");
    }

    private static double Norm(double[] v) => Math.Sqrt(v.Sum(a => a * a));

    [Test]
    public void MinpackLeastSquares_Unbounded_MatchesScipyLeastsq_175Cases()
    {
        var rows = Rows("minpack_unbounded_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(100));
        int strict = 0, lmder = 0;
        foreach (var row in rows)
        {
            var (f, j) = Problem(row);
            bool analytic = row.GetProperty("analytic").GetBoolean();
            var start = Doubles(row, "x0");
            var fit = MinpackLeastSquares(f, start, null, null,
                new MinpackControl(Epsfcn: 0, Factor: 100, MaxFev: 100 * (start.Length + 1), MaxIter: int.MaxValue), analytic ? j : null);
            double expectedNorm = row.GetProperty("fnorm").GetDouble();
            if (!row.GetProperty("port_matches_scipy").GetBoolean())
            {
                // singular / zero-residual / borderline problems (Powell, exact polynomial fits): the termination test is decided at the last ulp (flag = scipy equality and stability under a 1e-12 start perturbation); the minimum must still be reached
                Assert.That(Norm(fit.Fvec), Is.LessThanOrEqualTo(expectedNorm * (1 + 1e-3) + 1e-4), row.ToString());
                continue;
            }

            AssertInfo(fit.Info, row.GetProperty("info").GetInt32(), row);
            Assert.That(fit.Nfev, Is.EqualTo(row.GetProperty("nfev").GetInt32()), $"nfev {row}");
            if (analytic) Assert.That(fit.Njev, Is.EqualTo(row.GetProperty("njev").GetInt32()), $"njev {row}");
            Assert.That(Norm(fit.Fvec), Is.EqualTo(expectedNorm).Within(1e-7 * Math.Max(1, expectedNorm)), $"fnorm {row}");
            var x = Doubles(row, "x");
            for (int i = 0; i < x.Length; i++)
                Assert.That(fit.X[i], Is.EqualTo(x[i]).Within(1e-6 * Math.Max(1, Math.Abs(x[i]))), $"x[{i}] {row}");
            strict++;
            if (analytic) lmder++;
        }

        Assert.That(strict, Is.GreaterThanOrEqualTo(130));
        Assert.That(lmder, Is.GreaterThanOrEqualTo(40));
    }

    [Test]
    public void MinpackLeastSquares_BoundedClampedDriver_MatchesTranscription_187Cases()
    {
        var rows = Rows("minpack_bounded_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(100));
        int active = 0, maxiterStops = 0, stableCount = 0;
        foreach (var row in rows)
        {
            var (f, j) = Problem(row);
            var start = Doubles(row, "x0");
            double[] lo = row.GetProperty("lower").EnumerateArray().Select(e => e.ValueKind == JsonValueKind.Null ? double.NegativeInfinity : e.GetDouble()).ToArray();
            double[] hi = row.GetProperty("upper").EnumerateArray().Select(e => e.ValueKind == JsonValueKind.Null ? double.PositiveInfinity : e.GetDouble()).ToArray();
            var fit = MinpackLeastSquares(f, start, lo, hi,
                new MinpackControl(Factor: row.GetProperty("factor").GetDouble(), MaxIter: row.GetProperty("maxiter").GetInt32()),
                row.GetProperty("analytic").GetBoolean() ? j : null);
            int info = row.GetProperty("info").GetInt32();
            // the iteration path is exactly reproducible only while no termination test sits at the last ulp (`stable` rows: the outcome
            // survives a 1e-12 perturbation of the start); other rows are only checked to stay inside the bounds
            bool stable = row.GetProperty("stable").GetBoolean();
            if (stable)
            {
                AssertInfo(fit.Info, info, row);
                Assert.That(fit.Nfev, Is.EqualTo(row.GetProperty("nfev").GetInt32()), $"nfev {row}");
                double expectedNorm = row.GetProperty("fnorm").GetDouble();
                Assert.That(Norm(fit.Fvec), Is.EqualTo(expectedNorm).Within(1e-6 * Math.Max(1, expectedNorm)), $"fnorm {row}");
                stableCount++;
            }

            var x = Doubles(row, "x");
            for (int i = 0; i < x.Length; i++)
            {
                if (stable) Assert.That(fit.X[i], Is.EqualTo(x[i]).Within(1e-5 * Math.Max(1, Math.Abs(x[i]))), $"x[{i}] {row}");
                Assert.That(fit.X[i], Is.InRange(lo[i], hi[i]), "result is inside the bounds (clamped)");
                if (fit.X[i] == lo[i] || fit.X[i] == hi[i]) active++;
            }

            if (info == -1) maxiterStops++;
        }

        Assert.That(stableCount, Is.GreaterThanOrEqualTo(150));
        Assert.That(active, Is.GreaterThan(20), "bounds are active in many cases");
        Assert.That(maxiterStops, Is.GreaterThan(5), "maxiter stops (info -1) are exercised");
    }

    [Test]
    public void MinpackLeastSquares_Rosenbrock_HandComputed()
    {
        // MINPACK classic: Rosenbrock residuals (10(x2 - x1^2), 1 - x1) from (-1.2, 1): the minimum is (1, 1) with zero residual (More, Garbow & Hillstrom 1980 problem 1).
        var fit = MinpackLeastSquares(q => new[] { 10 * (q[1] - q[0] * q[0]), 1 - q[0] }, new[] { -1.2, 1.0 }, control: new MinpackControl(MaxIter: int.MaxValue));
        Assert.That(fit.X[0], Is.EqualTo(1.0).Within(1e-6));
        Assert.That(fit.X[1], Is.EqualTo(1.0).Within(1e-6));
        Assert.That(Norm(fit.Fvec), Is.LessThan(1e-6));
        Assert.That(fit.Info, Is.InRange(1, 4));
    }

    [Test]
    public void MinpackLeastSquares_Bounds_AreAppliedByClampingNotActiveSet()
    {
        // minimise (x - 5)^2 with x <= 2: the clamped trial point evaluates at 2, so the residual is constant beyond the bound and the fit stops at 2
        var fit = MinpackLeastSquares(q => new[] { q[0] - 5, 0.0 }, new[] { 0.0 }, new[] { double.NegativeInfinity }, new[] { 2.0 });
        Assert.That(fit.X[0], Is.EqualTo(2.0));
        Assert.That(Norm(fit.Fvec), Is.EqualTo(3.0).Within(1e-12));
    }

    [Test]
    public void MinpackLeastSquares_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => MinpackLeastSquares(null!, new[] { 1.0 }));
        Assert.Throws<ArgumentNullException>(() => MinpackLeastSquares(q => q, null!));
        Assert.Throws<ArgumentException>(() => MinpackLeastSquares(q => q, Array.Empty<double>()));
        Assert.Throws<ArgumentException>(() => MinpackLeastSquares(q => q, new[] { double.NaN }));
        Assert.Throws<ArgumentException>(() => MinpackLeastSquares(q => q, new[] { 1.0 }, new[] { 0.0, 0.0 }));
        Assert.Throws<ArgumentException>(() => MinpackLeastSquares(q => new[] { 1.0 }, new[] { 1.0, 2.0 }), "fewer residuals than parameters");
    }

    [Test]
    public void MinpackLeastSquares_MaxIter_StopsWithInfoMinusOne()
    {
        // nls_lm.c: the iteration counter reaching maxiter sets iflag = -1 (info -1)
        var fit = MinpackLeastSquares(q => new[] { 10 * (q[1] - q[0] * q[0]), 1 - q[0] }, new[] { -1.2, 1.0 }, control: new MinpackControl(MaxIter: 2));
        Assert.That(fit.Info, Is.EqualTo(-1));
    }

    // ---------------------------------------------------------------- GenomeScope with the nlsLM optimiser
    private static IReadOnlyList<(string Name, int Ploidy, int K, (int, long)[] Hist, JsonElement Expected)> GenomeScopeCases() =>
        Rows("genomescope_minpack_oracle.jsonl").Select(r => (r.GetProperty("name").GetString()!, r.GetProperty("ploidy").GetInt32(), r.GetProperty("k").GetInt32(),
            r.GetProperty("hist").EnumerateArray().Select(h => (h[0].GetInt32(), h[1].GetInt64())).ToArray(), r.GetProperty("expected"))).ToList();

    public static IEnumerable<string> GenomeScopeCaseNames() => GenomeScopeCases().Select(c => c.Name);

    [TestCaseSource(nameof(GenomeScopeCaseNames))]
    public void FitGenomeScopeModel_Minpack_MatchesNlsLmTranscription(string name)
    {
        var c = GenomeScopeCases().Single(x => x.Name == name);
        var fit = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, optimizer: GenomeScopeOptimizer.Minpack);
        Assert.That(fit, Is.Not.Null);
        var e = c.Expected;
        void Rel(double got, string key, double tol) => Assert.That(got, Is.EqualTo(e.GetProperty(key).GetDouble()).Within(Math.Abs(e.GetProperty(key).GetDouble()) * tol), key);
        Rel(fit!.KmerCoverage, "kmercov", 1e-4);
        Rel(fit.Repetitiveness, "d", 1e-3);
        Rel(fit.Bias, "bias", 1e-3);
        Rel(fit.ModelLength, "length", 1e-3);
        Rel(fit.GenomeSize, "genome_size", 1e-3);
        Rel(fit.ErrorRate, "error_rate", 5e-3);
        Assert.That(fit.Heterozygosity, Is.EqualTo(e.GetProperty("het").GetDouble()).Within(2e-4), "het");
    }

    [Test]
    public void FitGenomeScopeModel_DefaultOptimizerIsUnchanged()
    {
        var c = GenomeScopeCases()[0];
        var a = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy);
        var b = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, optimizer: GenomeScopeOptimizer.BoundedLevenbergMarquardt);
        Assert.That(a, Is.Not.Null);
        Assert.That(b, Is.Not.Null);
        Assert.That(b!.KmerCoverage, Is.EqualTo(a!.KmerCoverage));
        Assert.That(b.GenomeSize, Is.EqualTo(a.GenomeSize));
        Assert.That(b.Deviance, Is.EqualTo(a.Deviance));
        Assert.That(b.Heterozygosity, Is.EqualTo(a.Heterozygosity));
    }
}
