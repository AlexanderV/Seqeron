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

    // ---- Ridge option (B13 for B11 R3-2): objective  l(beta)/n - (lambda/2) * sum_{j != intercept} beta_j^2 ----
    // Oracle: scikit-learn 1.9.1 LogisticRegression(penalty='l2', C = 1/(lambda*n), fit_intercept=True, solver='newton-cg',
    // tol=1e-14) (lbfgs tol=1e-12 agrees to 1e-5); 24 random data sets, the last 4 linearly separable (finite optimum for lambda > 0).
    private static readonly (double Lambda, double[,] X, double[] Y, double[] Beta)[] SklearnCases =
    {
        (0.1, new double[,] { { -2.47, 1.068, 0.795 }, { 0.619, -0.01, 3.229 }, { -0.285, -1.707, 1.502 }, { -0.004, -1.407, 0.356 }, { 0.198, 0.59, 0.015 }, { -0.566, -4.137, 3.024 }, { -0.465, 1.782, 1.277 }, { 1.059, 2.158, 1.14 }, { 0.733, -2.524, 2.441 }, { -1.348, -0.089, 2.173 }, { -0.15, -1.427, -0.416 }, { -0.548, 1.243, 1.932 }, { -0.492, -3.081, 1.632 }, { -1.326, -1.735, -0.319 }, { 0.215, -0.291, 1.338 }, { -0.116, -2.012, 1.44 }, { 0.685, -0.805, 1.576 }, { -0.396, 1.201, 1.622 }, { 0.308, -0.08, 2.969 }, { -0.561, -1.364, -0.121 }, { 0.122, -1.907, -0.194 }, { 0.204, 1.452, 1.494 }, { -2.193, -2.531, -0.787 } }, new[] { 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0 }, new[] { 0.36341760401976636, 0.31900662920429645, -0.1932839465572712, 0.21676987735740855 }),
        (2.0, new double[,] { { -0.857, 0.894 }, { -0.497, 0.388 }, { 1.242, 0.276 }, { 0.176, 0.547 }, { 0.548, 1.381 }, { 0.111, 1.046 }, { 0.713, 0.378 }, { -0.398, 0.234 }, { 0.83, 0.876 }, { -0.583, 0.778 }, { 1.525, 1.021 }, { 0.542, 1.468 }, { 0.028, 0.565 }, { -0.164, 0.829 }, { -1.281, 3.126 }, { 0.586, 1.196 }, { -0.086, 0.489 }, { 0.601, 0.959 }, { 0.321, 0.023 }, { 0.261, 2.666 } }, new[] { 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 }, new[] { 0.8061985057927742, -0.04088080521200609, 0.05126002010615229 }),
        (2.0, new double[,] { { 1.26, -0.851 }, { 1.445, -1.383 }, { 1.171, -2.719 }, { 1.283, -0.251 }, { 1.963, 1.651 }, { 2.128, -0.546 }, { 2.737, -1.111 }, { -0.363, -3.999 }, { 2.331, -0.73 }, { 1.88, -1.779 }, { 1.353, 0.8 }, { 1.342, -2.69 }, { 0.538, 0.221 }, { -0.153, -4.397 }, { -1.417, -2.95 }, { 1.83, -1.288 }, { 0.196, -2.888 }, { 0.871, -1.577 }, { 0.399, -1.677 }, { 0.19, 0.708 }, { -1.493, -1.249 }, { -0.074, -0.569 }, { 0.744, -0.965 } }, new[] { 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0 }, new[] { 2.2401976671872204, 0.06445414294834689, -0.04330797251552512 }),
        (0.01, new double[,] { { -1.542, 0.789 }, { -2.059, -0.444 }, { -1.313, -0.169 }, { 0.722, -2.995 }, { -2.055, -2.557 }, { -2.467, 0.187 }, { -1.504, 1.05 }, { -0.913, -3.487 }, { -3.676, 1.751 }, { 1.437, -0.033 }, { -4.524, 2.49 }, { -5.577, 0.209 }, { -1.675, 0.121 }, { -3.833, -0.673 } }, new[] { 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0 }, new[] { 0.03148949317048285, -0.2009846626312178, 0.44464207724690435 }),
        (0.05, new double[,] { { 5.506, -1.378 }, { -0.687, -1.362 }, { -4.35, -1.753 }, { -0.313, -1.821 }, { 2.199, -1.745 }, { -2.961, -2.128 }, { -1.222, -1.805 }, { 1.883, -2.695 }, { 2.884, -0.549 }, { 0.216, -1.09 } }, new[] { 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 }, new[] { 4.485794614481945, 1.2630138848421795, -0.16737988198666706 }),
        (0.1, new double[,] { { -4.707 }, { -0.706 }, { 0.571 }, { 2.413 }, { 1.147 }, { -0.338 }, { 1.666 }, { 0.512 }, { -0.618 }, { -1.39 }, { 1.049 }, { 1.065 }, { 4.578 }, { -0.202 }, { 4.085 }, { 1.472 }, { 3.198 }, { -1.147 }, { -1.081 }, { 0.1 }, { 2.612 } }, new[] { 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0 }, new[] { 0.16487508030337808, -0.391613527021691 }),
        (0.5, new double[,] { { 2.301, -0.904 }, { -2.083, -0.781 }, { 3.069, 0.841 }, { -4.231, -0.754 }, { -1.332, 0.102 }, { 0.926, 0.322 }, { -2.849, -0.583 }, { -1.398, -1.242 }, { -0.622, -1.294 }, { 5.455, -0.344 }, { -2.861, -0.951 }, { 4.308, -0.875 }, { 1.6, -0.245 } }, new[] { 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0 }, new[] { 0.7352165067259981, 0.2341114705324798, -0.22474972828423118 }),
        (0.1, new double[,] { { -1.314, -1.149, 1.066 }, { -2.007, -2.062, 3.206 }, { 0.829, -1.269, -0.394 }, { 0.277, -1.656, -1.471 }, { -2.449, -1.552, 0.331 }, { 0.618, -2.38, 2.303 }, { -1.566, -0.949, 0.648 }, { -1.86, -2.761, -0.642 }, { -1.426, -1.209, -1.746 }, { -3.112, -1.998, 3.308 }, { 1.216, -2.494, -0.94 }, { -0.617, -2.528, -0.884 }, { -1.442, -2.846, -1.606 }, { -1.733, -1.79, -2.698 }, { -0.914, -2.791, -1.975 }, { -2.622, 1.317, 2.019 }, { 0.808, -1.314, -0.866 }, { -0.966, -1.745, 0.454 }, { -0.234, -0.727, -6.134 }, { -1.832, -1.426, -1.104 }, { -1.279, -0.757, -0.041 } }, new[] { 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0 }, new[] { 0.5497805903956563, 0.3906790145392129, -0.17136681454400932, -1.2452150491918288 }),
        (0.5, new double[,] { { 1.364 }, { 2.388 }, { -1.542 }, { 0.165 }, { 0.43 }, { -1.082 }, { 0.569 }, { 1.904 }, { 0.748 }, { -1.2 }, { 1.276 }, { 1.986 } }, new[] { 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0 }, new[] { -0.1752031270450383, -0.2929638223288608 }),
        (0.1, new double[,] { { 4.866 }, { 1.174 }, { -2.645 }, { 0.552 }, { -1.426 }, { -3.665 }, { -1.229 }, { -1.001 }, { 1.073 }, { 2.956 }, { 2.577 }, { 1.889 }, { -0.703 }, { 0.526 }, { 0.117 }, { 3.141 }, { -1.162 }, { -0.948 }, { 3.324 }, { 1.406 }, { -0.737 }, { 0.546 } }, new[] { 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0 }, new[] { -0.46775206908548, -0.2840344856833759 }),
        (0.5, new double[,] { { 4.931, 0.095 }, { 3.25, 2.347 }, { 2.088, 0.321 }, { 2.2, 1.787 }, { 2.907, 2.513 }, { 2.483, 0.436 }, { 2.467, 0.759 }, { 1.197, 2.8 }, { 1.555, -0.334 }, { 2.26, -1.435 }, { 2.117, 2.124 } }, new[] { 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 }, new[] { 3.175141859504356, -0.3740835972652394, 0.12727400545206013 }),
        (0.05, new double[,] { { 4.45, -0.109 }, { 0.027, -0.198 }, { 0.211, -5.561 }, { 1.084, 0.8 }, { 2.89, -1.615 }, { -2.199, 1.14 }, { 0.293, 0.135 }, { 2.841, -0.735 }, { 0.477, -2.846 }, { -0.263, -1.411 }, { -0.324, -0.688 }, { -3.286, -3.692 }, { 0.524, -3.005 }, { -0.484, -3.976 }, { 1.91, 2.058 }, { -1.421, 1.004 }, { -2.312, -1.201 }, { -3.403, -0.451 }, { 0.607, -1.207 }, { 2.975, -0.225 }, { 0.505, -3.308 }, { 0.653, -3.037 }, { -0.288, 1.692 } }, new[] { 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 }, new[] { 1.350824458687941, -0.16793546341097612, -0.7929382948829818 }),
        (0.05, new double[,] { { -2.778, 2.333 }, { 2.012, 0.538 }, { 2.213, 0.011 }, { -0.305, 0.145 }, { -3.512, 0.093 }, { 2.596, -4.424 }, { 2.251, -1.648 }, { -0.856, 0.422 }, { 0.933, 4.074 }, { -0.237, 5.075 }, { 0.318, 1.56 }, { 2.21, -1.732 }, { -3.095, 0.518 }, { 2.317, 2.696 }, { -0.792, 5.303 }, { -0.057, -1.645 }, { 3.812, 3.872 }, { -2.387, 2.799 }, { -3.26, 0.601 } }, new[] { 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 0.0 }, new[] { 0.5153443631292598, 1.5245205251429548, 0.5225304467877888 }),
        (0.1, new double[,] { { 1.569, -1.849 }, { -2.789, 3.22 }, { -5.142, 2.227 }, { 1.038, 3.096 }, { 4.422, 3.915 }, { 3.988, 2.754 }, { 1.517, 3.332 }, { 0.304, -1.16 }, { 0.147, -2.719 }, { -0.969, 5.593 }, { 1.557, 0.507 }, { -1.093, -3.118 }, { -0.952, -0.869 }, { 0.309, 1.065 }, { 0.141, -3.46 }, { 3.728, 1.869 }, { 0.304, 0.124 }, { 1.318, 3.679 }, { 1.706, -1.789 } }, new[] { 0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0 }, new[] { 0.8571298420593756, -1.1244280691394377, 0.38115957144001816 }),
        (0.1, new double[,] { { -0.673, -0.421 }, { 1.011, -2.64 }, { -0.409, -0.589 }, { -2.394, 0.353 }, { -3.698, -0.839 }, { -0.829, -2.637 }, { -1.935, 0.314 }, { 0.361, -2.248 }, { 0.259, -1.118 }, { -1.301, -1.561 }, { 0.029, -1.834 }, { -0.934, 0.057 }, { -0.02, -2.417 }, { 0.016, -0.547 }, { 1.328, -1.205 }, { -2.582, -0.705 }, { -2.089, -0.903 } }, new[] { 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0 }, new[] { -0.45534701445175296, 0.6262469395640987, 0.6659705865413612 }),
        (2.0, new double[,] { { -0.042 }, { 3.779 }, { -2.304 }, { -1.174 }, { 1.154 }, { 1.818 }, { 0.672 }, { 1.388 }, { 1.027 }, { -1.137 }, { 0.232 }, { 1.238 }, { -2.537 }, { 0.994 } }, new[] { 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0 }, new[] { -0.37216021683063666, 0.20851888936427607 }),
        (0.5, new double[,] { { -1.208, -1.572, -1.919 }, { -0.699, -0.132, -2.85 }, { 0.74, 0.366, 7.013 }, { 0.821, 1.503, -0.615 }, { -0.289, 0.232, -2.169 }, { 0.887, -1.19, -3.671 }, { 1.345, -2.151, 6.635 }, { -0.801, -1.84, 1.361 }, { 0.16, -2.674, 1.116 }, { 0.271, -0.362, -2.843 }, { -0.239, -0.999, 2.728 }, { 0.258, -1.272, -0.111 }, { 1.093, -1.807, 1.559 }, { -1.248, 1.055, 1.93 }, { -0.984, -0.189, 4.077 }, { 0.68, -0.791, 2.825 }, { -0.327, -1.165, 0.047 }, { 0.201, -2.062, 4.054 }, { 0.072, -2.102, 0.369 }, { 0.388, -0.825, 3.413 }, { -0.078, -1.752, 2.03 }, { 0.978, -1.974, -2.793 } }, new[] { 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0 }, new[] { 0.7009865116689026, -0.011396183393765327, -0.2095663605587066, -0.43984401730984357 }),
        (0.01, new double[,] { { -0.31, -0.904 }, { 0.526, -5.747 }, { 2.53, -3.431 }, { 1.894, -1.762 }, { 0.755, -2.506 }, { -2.048, -0.616 }, { 1.766, 1.246 }, { 2.727, -2.434 }, { 4.604, 3.818 }, { 3.257, -1.339 }, { -1.771, -0.74 }, { -3.174, 0.776 }, { -0.025, -2.171 }, { 1.877, -3.606 } }, new[] { 1.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0 }, new[] { -0.3435183122156409, 0.9987900026981307, -0.1972623822582488 }),
        (0.5, new double[,] { { -0.145, 3.698, -1.636 }, { -1.053, -0.765, 0.941 }, { 0.692, 1.786, 1.277 }, { 0.227, -0.178, -0.683 }, { 0.396, -1.082, 0.918 }, { 0.57, -0.457, -0.02 }, { -0.196, 2.003, 0.632 }, { -0.266, 1.215, 2.091 }, { 0.297, 0.948, 0.033 }, { -0.421, 0.718, 0.536 }, { -0.053, 2.943, 0.213 }, { 0.036, 1.077, 1.039 }, { -0.929, 1.211, 1.816 }, { -0.527, 1.45, -0.08 }, { -0.453, 1.216, 0.359 }, { -1.096, -0.389, 1.345 }, { -0.214, -0.681, 0.073 }, { -0.129, 2.12, -0.443 }, { -0.555, 1.535, 1.539 }, { 0.548, 2.304, -0.224 }, { -0.733, -0.592, 0.451 }, { -0.864, 0.164, 1.101 }, { -0.27, 4.466, 1.284 }, { -0.579, -1.389, -0.28 } }, new[] { 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0 }, new[] { 0.0089289803645859, -0.05735108982111453, -0.6307683638978555, -0.06480430216710015 }),
        (0.01, new double[,] { { 2.521, 2.307 }, { -0.977, -0.619 }, { -2.327, 1.318 }, { -0.794, -1.12 }, { -3.241, 0.18 }, { -0.786, 0.315 }, { -1.431, -0.442 }, { 0.571, -0.057 }, { 0.734, -0.004 }, { -0.569, 0.349 }, { -0.631, 0.216 } }, new[] { 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0 }, new[] { -0.038746108718434064, 1.1137152975669264, -0.4632754317011047 }),
        (0.05, new double[,] { { 1.179 }, { 0.084 }, { -2.28 }, { -0.657 }, { -1.614 }, { -1.127 }, { 0.293 }, { -3.851 }, { 1.422 }, { 3.985 }, { -0.783 } }, new[] { 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0 }, new[] { 0.3486706107403071, 1.8320926519822889 }),
        (0.5, new double[,] { { 1.304, -0.748 }, { 0.077, 4.664 }, { -1.886, 0.433 }, { -1.633, -0.478 }, { -0.5, -1.205 }, { 0.053, 0.588 }, { 1.223, 1.579 }, { -0.061, 3.165 }, { -1.005, 1.483 }, { -1.733, 3.043 } }, new[] { 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0 }, new[] { -0.04800756421051055, 0.5998403536832815, 0.23748149918151062 }),
        (0.05, new double[,] { { -0.682, -2.826, -0.214 }, { 2.296, -0.16, -0.251 }, { 0.649, -0.278, 1.291 }, { 0.291, -2.455, -0.0 }, { 5.843, -1.407, -1.16 }, { -1.106, -2.391, -1.963 }, { -0.998, 0.381, 0.957 }, { 1.451, -1.087, 0.376 }, { 1.29, -1.061, 0.096 }, { 1.171, 0.779, 3.589 }, { 1.276, -0.776, -1.77 }, { 0.26, -1.071, -0.12 }, { 0.859, -3.061, -0.161 }, { 0.078, -0.57, -0.961 }, { 1.001, -1.323, -3.467 }, { 4.124, -2.617, -0.194 }, { 2.561, -2.08, -2.46 }, { 2.615, -2.689, -0.779 }, { 2.335, -1.951, -2.941 } }, new[] { 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0 }, new[] { -2.134778766648543, 1.6916810922564447, 0.09625739184315128, -0.22805921214536332 }),
        (0.05, new double[,] { { 2.185, 0.718, -1.472 }, { -1.296, 1.281, -1.193 }, { -1.906, 1.675, -3.72 }, { -0.011, 0.76, 1.064 }, { 2.86, 0.952, -2.442 }, { 1.524, 0.408, -3.56 }, { -2.087, -0.714, -5.557 }, { 0.34, 0.654, 0.01 }, { -1.704, 0.032, 1.483 }, { 0.239, -0.063, -2.599 }, { -0.448, 1.358, -0.99 }, { 3.327, 2.508, 0.464 }, { -3.016, -0.181, 1.643 }, { -1.289, -0.615, -1.001 }, { 3.955, -0.401, -5.163 }, { 0.074, 0.472, 0.513 }, { -0.273, 0.417, -2.049 }, { 1.162, 0.044, 0.029 } }, new[] { 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0 }, new[] { 0.13863921705259302, 1.6260573239717178, -0.3638822145282992, 0.00016193644191161256 }),

    };

    private static double[,] WithIntercept(double[,] x)
    {
        int n = x.GetLength(0), p = x.GetLength(1);
        var d = new double[n, p + 1];
        for (int i = 0; i < n; i++) { d[i, 0] = 1; for (int j = 0; j < p; j++) d[i, j + 1] = x[i, j]; }
        return d;
    }

    [Test]
    public void FitLogisticRegressionIrls_Ridge_EqualsScikitLearn_OnRandomAndSeparableData()
    {
        Assert.That(SklearnCases.Length, Is.GreaterThanOrEqualTo(20));
        foreach (var (lambda, x, y, beta) in SklearnCases)
        {
            var fit = StatisticsHelper.FitLogisticRegressionIrls(WithIntercept(x), y, lambda);
            Assert.That(fit.Converged, Is.True);
            Assert.That(fit.Coefficients, Is.EqualTo(beta).Within(1e-8), $"lambda {lambda}, n {y.Length}");
        }
    }

    [Test]
    public void FitLogisticRegressionIrls_Ridge_ZeroLambda_IsTheGlmFitResult()
    {
        var plain = StatisticsHelper.FitLogisticRegressionIrls(Design(), Y);
        var ridge0 = StatisticsHelper.FitLogisticRegressionIrls(Design(), Y, 0.0);
        Assert.That(ridge0.Coefficients, Is.EqualTo(plain.Coefficients));
        Assert.That(ridge0.Deviance, Is.EqualTo(plain.Deviance));
    }

    [Test]
    public void FitLogisticRegressionIrls_Ridge_RankDeficient_FiniteWithPenalty_ThrowsWithout()
    {
        var fit = StatisticsHelper.FitLogisticRegressionIrls(Design(collinear: true), Y, 0.1);
        Assert.That(fit.Converged, Is.True);
        Assert.That(fit.Coefficients, Is.All.Matches<double>(double.IsFinite));
        // Penalised score equation: mean((y - mu) x_j) = lambda * beta_j for penalised columns, = 0 for the intercept.
        var d = Design(collinear: true);
        var score = new double[3];
        for (int i = 0; i < Y.Length; i++)
        {
            double eta = 0;
            for (int j = 0; j < 3; j++) eta += fit.Coefficients[j] * d[i, j];
            for (int j = 0; j < 3; j++) score[j] += (Y[i] - 1 / (1 + Math.Exp(-eta))) * d[i, j] / Y.Length;
        }
        Assert.That(score[0], Is.EqualTo(0).Within(1e-12));
        Assert.That(score[1], Is.EqualTo(0.1 * fit.Coefficients[1]).Within(1e-12));
        Assert.That(score[2], Is.EqualTo(0.1 * fit.Coefficients[2]).Within(1e-12));
        Assert.Throws<InvalidOperationException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(collinear: true), Y, 0.0));
    }

    [Test]
    public void FitLogisticRegressionIrls_Ridge_ArgumentContract()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(), Y, -0.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(), Y, double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(), Y, double.PositiveInfinity));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(), Y, 0.1, interceptColumn: 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(), Y, 0.1, maxIterations: 0));
        Assert.Throws<ArgumentNullException>(() => StatisticsHelper.FitLogisticRegressionIrls(null!, Y, 0.1));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.FitLogisticRegressionIrls(Design(), new double[] { 0, 1 }, 0.1));
    }

    [TestCase(0.0, 0.5)]
    [TestCase(2.5, 0.9241418199787566)]
    [TestCase(31.0, 1.0)]      // eta > 30 -> 1/(1+eps) = 1 - eps (R logit_linkinv)
    public void LogitInverse_MatchesRLinkinv(double eta, double expected) =>
        Assert.That(StatisticsHelper.LogitInverse(eta), Is.EqualTo(expected).Within(1e-15));

    // F55: the objective-only line search stopped about sqrt(eps) short of the optimum (score up to ~1e-9, coefficients
    // ~3e-9 off and row-order dependent) because objective differences there are below rounding noise.
    [Test]
    public void FitLogisticRegressionIrls_Ridge_ConvergesToStationaryPoint_NotOnlyToObjectiveNoise()
    {
        var r = new Random(55);
        for (int k = 0; k < 200; k++)
        {
            int n = r.Next(10, 60), p = r.Next(2, 6);
            double lambda = Math.Pow(10, -3 + 3 * r.NextDouble());
            var x = new double[n, p];
            var y = new double[n];
            for (int i = 0; i < n; i++)
            {
                x[i, 0] = 1;
                for (int j = 1; j < p; j++) x[i, j] = 4 * r.NextDouble() - 2;
                y[i] = i < 2 ? i : r.Next(2);
            }

            var fit = StatisticsHelper.FitLogisticRegressionIrls(x, y, lambda);
            Assert.That(fit.Converged, Is.True);
            for (int j = 0; j < p; j++)
            {
                double score = Enumerable.Range(0, n).Sum(i => (y[i] - StatisticsHelper.Sigmoid(
                    Enumerable.Range(0, p).Sum(a => fit.Coefficients[a] * x[i, a]))) * x[i, j]) / n;
                Assert.That(score - (j == 0 ? 0 : lambda * fit.Coefficients[j]), Is.EqualTo(0.0).Within(1e-12),
                    $"case {k} column {j} lambda {lambda}");
            }
        }
    }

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
