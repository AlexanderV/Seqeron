// StatisticsHelper.FitLogisticRegressionIrls (R glm.fit(binomial) IRLS port, B11 R3-2 / F57) and
// StatisticsHelper.TrySolveSymmetricPositiveDefinite (relative-pivot rank check). Reference values: R 4.x
// `glm(y ~ x1 + x2, family = binomial())` printed with 17 significant digits; hand-checkable Cholesky systems.

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_LogisticIrls_Tests
{
    private static readonly double[] X1 = { 0.5, 1.2, 1.9, 2.4, 3.1, 3.8, 4.2, 5.0, 5.5, 6.1 };
    private static readonly double[] X2 = { 1, 0, 1, 1, 0, 1, 0, 1, 0, 0 };
    private static readonly double[] Y = { 0, 0, 1, 0, 0, 1, 1, 0, 1, 1 };

    private static double[,] Design(bool constantColumn = false, bool collinear = false)
    {
        var x = new double[X1.Length, 3];
        for (int i = 0; i < X1.Length; i++)
        {
            x[i, 0] = 1;
            x[i, 1] = constantColumn ? 7.0 : X1[i];
            x[i, 2] = collinear ? 2 * X1[i] + 1 : X2[i];
        }
        return x;
    }

    [Test]
    public void FitLogisticRegressionIrls_MatchesRGlm()
    {
        var fit = StatisticsHelper.FitLogisticRegressionIrls(Design(), Y);
        Assert.That(fit.Coefficients[0], Is.EqualTo(-2.358000031190544465).Within(1e-10));
        Assert.That(fit.Coefficients[1], Is.EqualTo(0.711223526812204687).Within(1e-10));
        Assert.That(fit.Coefficients[2], Is.EqualTo(-0.087942245994177409).Within(1e-10));
        Assert.That(fit.Deviance, Is.EqualTo(10.853403594738282).Within(1e-10));
        Assert.That(fit.Iterations, Is.EqualTo(3));
        Assert.That(fit.Converged, Is.True);
    }

    [Test]
    public void FitLogisticRegressionIrls_LargeEta_UsesRMuEtaEpsilon()
    {
        // 3000 CPAT feature rows (Label ~ mRNA + ORF + Fickett + Hexamer; GENCODE v50, see Evidence) on which iterates reach |eta| > 30,
        // where R logit_mu_eta returns DBL_EPSILON (not e^-|eta|/(1+e^-|eta|)^2). R 4.x glm(): 10 iterations, converged,
        // deviance 1067.321389491201. The old max(..., eps) form did not converge in 25 iterations (deviance 36259.9).
        var rows = LoadFixture();
        var x = new double[rows.Count, 5];
        var y = new double[rows.Count];
        for (int i = 0; i < rows.Count; i++)
        {
            x[i, 0] = 1;
            for (int j = 0; j < 4; j++) x[i, j + 1] = rows[i][j];
            y[i] = rows[i][4];
        }

        var fit = StatisticsHelper.FitLogisticRegressionIrls(x, y);
        Assert.That(fit.Iterations, Is.EqualTo(10));
        Assert.That(fit.Converged, Is.True);
        Assert.That(fit.Deviance, Is.EqualTo(1067.321389491201).Within(1e-8));
        Assert.That(fit.Coefficients[0], Is.EqualTo(-5.31813078914551606857).Within(1e-8));
        Assert.That(fit.Coefficients[1], Is.EqualTo(-0.00016111010257475696).Within(1e-11));
        Assert.That(fit.Coefficients[2], Is.EqualTo(0.00667742280028631001).Within(1e-10));
        Assert.That(fit.Coefficients[3], Is.EqualTo(1.84291039161759329090).Within(1e-8));
        Assert.That(fit.Coefficients[4], Is.EqualTo(5.22704974602043748177).Within(1e-8));
    }

    private static List<double[]> LoadFixture()
    {
        var asm = typeof(StatisticsHelper_LogisticIrls_Tests).Assembly;
        using Stream stream = asm.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Cpat.irls_large_eta_fixture.tsv")!;
        using var reader = new StreamReader(stream);
        var rows = new List<double[]>();
        reader.ReadLine(); // header: mRNA ORF Fickett Hexamer Label
        string? line;
        while ((line = reader.ReadLine()) is not null)
            rows.Add(line.Split('\t').Select(v => double.Parse(v, System.Globalization.CultureInfo.InvariantCulture)).ToArray());
        return rows;
    }

    [Test]
    public void FitLogisticRegressionIrls_MaxIterations_MatchesRGlmMaxit()
    {
        // R glm.control(maxit = 2): not converged after 2 iterations, with these intermediate iterates.
        var fit = StatisticsHelper.FitLogisticRegressionIrls(Design(), Y, maxIterations: 2);
        Assert.That(fit.Coefficients[0], Is.EqualTo(-2.357793013545845806).Within(1e-10));
        Assert.That(fit.Coefficients[1], Is.EqualTo(0.711161258098349292).Within(1e-10));
        Assert.That(fit.Coefficients[2], Is.EqualTo(-0.087902761650706193).Within(1e-10));
        Assert.That(fit.Deviance, Is.EqualTo(10.853403614390965).Within(1e-10));
        Assert.That(fit.Iterations, Is.EqualTo(2));
        Assert.That(fit.Converged, Is.False);
    }

    [Test]
    public void FitLogisticRegressionIrls_InterceptOnly_IsLogOddsOfTheMean()
    {
        // Intercept-only MLE: logit(mean(y)) = ln(6/4); deviance = -2[6 ln 0.6 + 4 ln 0.4].
        var x = new double[10, 1];
        for (int i = 0; i < 10; i++) x[i, 0] = 1;
        var y = new double[] { 1, 1, 1, 1, 1, 1, 0, 0, 0, 0 };
        var fit = StatisticsHelper.FitLogisticRegressionIrls(x, y);
        Assert.That(fit.Coefficients[0], Is.EqualTo(Math.Log(1.5)).Within(1e-9));
        Assert.That(fit.Deviance, Is.EqualTo(-2 * (6 * Math.Log(0.6) + 4 * Math.Log(0.4))).Within(1e-9));
        Assert.That(fit.Converged, Is.True);
    }

    [Test]
    public void FitLogisticRegressionIrls_RankDeficientDesign_Throws()
    {
        Assert.Throws<InvalidOperationException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(constantColumn: true), Y));
        Assert.Throws<InvalidOperationException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(collinear: true), Y));
    }

    [Test]
    public void FitLogisticRegressionIrls_ArgumentContract()
    {
        Assert.Throws<ArgumentNullException>(() => StatisticsHelper.FitLogisticRegressionIrls(null!, Y));
        Assert.Throws<ArgumentNullException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(), null!));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(), new double[] { 0, 1 }));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.FitLogisticRegressionIrls(new double[0, 1], Array.Empty<double>()));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(), Y, maxIterations: 0));
    }

    [TestCase(0.0, 0.5)]
    [TestCase(2.5, 0.9241418199787566)]
    [TestCase(31.0, 1.0)]      // eta > 30 -> 1/(1+eps) = 1 - eps (R logit_linkinv)
    public void LogitInverse_MatchesRLinkinv(double eta, double expected) =>
        Assert.That(StatisticsHelper.LogitInverse(eta), Is.EqualTo(expected).Within(1e-15));

    [Test]
    public void LogitInverse_LowerClamp_IsEpsilonOverOnePlusEpsilon()
    {
        const double eps = 2.220446049250313e-16;
        Assert.That(StatisticsHelper.LogitInverse(-31), Is.EqualTo(eps / (1 + eps)).Within(1e-30));
        Assert.That(StatisticsHelper.LogitInverse(-1000), Is.EqualTo(eps / (1 + eps)).Within(1e-30));
    }

    // ---- TrySolveSymmetricPositiveDefinite ----

    [Test]
    public void TrySolve_PositiveDefinite_ReturnsTrueWithSolution()
    {
        var a = new double[,] { { 4, 12, -16 }, { 12, 37, -43 }, { -16, -43, 98 } };
        bool ok = StatisticsHelper.TrySolveSymmetricPositiveDefinite(a, new[] { 1.0, 2, 3 }, 1e-11, out var x);
        Assert.That(ok, Is.True);
        Assert.That(x[0], Is.EqualTo(28.583333333333332).Within(1e-11 * 28.6));
        Assert.That(x[1], Is.EqualTo(-7.666666666666667).Within(1e-11 * 7.67));
        Assert.That(x[2], Is.EqualTo(1.3333333333333333).Within(1e-11 * 1.34));
    }

    [Test]
    public void TrySolve_RelativePivotTolerance_Boundary()
    {
        // Second pivot = (1 + 1e-12) - 1 = 1e-12 (squared diagonal of L), relative to a[1,1] = 1 + 1e-12.
        var a = new double[,] { { 1, 1 }, { 1, 1 + 1e-12 } };
        var b = new[] { 1.0, 1.0 };
        Assert.That(StatisticsHelper.TrySolveSymmetricPositiveDefinite(a, b, 1e-11, out _), Is.False); // 1e-12 < 1e-11 * a11
        Assert.That(StatisticsHelper.TrySolveSymmetricPositiveDefinite(a, b, 1e-13, out var x), Is.True);
        Assert.That(x[0], Is.EqualTo(1.0).Within(1e-3));   // A x = b -> x = (1, 0) up to rounding of 1e-12 pivots
        Assert.That(x[1], Is.EqualTo(0.0).Within(1e-3));
    }

    [Test]
    public void TrySolve_NonPositivePivot_ReturnsFalseAndSolutionNaN()
    {
        // Exactly singular (constant column): second pivot 0 -> false; solution filled (non-finite).
        var singular = new double[,] { { 1, 1 }, { 1, 1 } };
        Assert.That(StatisticsHelper.TrySolveSymmetricPositiveDefinite(singular, new[] { 1.0, 1.0 }, 1e-11, out var s), Is.False);
        Assert.That(s, Is.Not.Null.And.Length.EqualTo(2));
        Assert.That(double.IsFinite(s[1]), Is.False);

        // Negative pivot -> NaN, false.
        var negative = new double[,] { { -1, 0 }, { 0, 1 } };
        Assert.That(StatisticsHelper.TrySolveSymmetricPositiveDefinite(negative, new[] { 1.0, 1.0 }, 1e-11, out var n), Is.False);
        Assert.That(double.IsNaN(n[0]), Is.True);
    }

    [Test]
    public void TrySolve_ContractAndNoMutation()
    {
        var a = new double[,] { { 2, -1 }, { -1, 2 } };
        var b = new[] { 1.0, 0 };
        Assert.That(StatisticsHelper.TrySolveSymmetricPositiveDefinite(a, b, 0.0, out var x), Is.True);
        Assert.That(x, Is.EqualTo(new[] { 2.0 / 3, 1.0 / 3 }).Within(1e-15));
        Assert.That(a, Is.EqualTo(new double[,] { { 2, -1 }, { -1, 2 } }));
        Assert.That(b, Is.EqualTo(new[] { 1.0, 0 }));
        Assert.Throws<ArgumentNullException>(() => StatisticsHelper.TrySolveSymmetricPositiveDefinite(null!, b, 0, out _));
        Assert.Throws<ArgumentNullException>(() => StatisticsHelper.TrySolveSymmetricPositiveDefinite(a, null!, 0, out _));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.TrySolveSymmetricPositiveDefinite(a, new[] { 1.0, 2, 3 }, 0, out _));
    }
}
