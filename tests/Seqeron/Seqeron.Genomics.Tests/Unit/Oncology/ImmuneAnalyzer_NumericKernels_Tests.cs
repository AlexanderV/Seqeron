// IMMUNE-NUSVR-001 / ONCO-IMMUNE-001 (08_DIFFERENTIAL strategy REF) — differential killers for the
// pure numeric kernels of the CIBERSORT/ABIS deconvolution pipeline. These kernels (Gaussian
// elimination, Pearson correlation, R-style sample z-score standardization, RMSE) are private and only
// observable through the robust NNLS/ν-SVR solvers, which RE-CONVERGE to the same fractions under an
// internal arithmetic mutation — so their index/operator mutants survive at the public API. They are
// exposed internal (Seqeron.Genomics.Tests via IVT) and asserted against CLOSED-FORM expected values
// derived by hand (independent of the implementation), so a mutated index/operator diverges -> killed.

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
[Category("IMMUNE-NUSVR-001")]
public class ImmuneAnalyzer_NumericKernels_Tests
{
    private const double Tol = 1e-10;

    // ---- SolveLinearSystem: Gaussian elimination with partial pivoting ----

    [Test]
    public void SolveLinearSystem_2x2_ExactSolution()
    {
        // 2x + y = 3 ; x + 3y = 5  =>  x = 0.8, y = 1.4 (hand-solved).
        var a = new double[,] { { 2, 1 }, { 1, 3 } };
        var x = ImmuneAnalyzer.SolveLinearSystem(a, new double[] { 3, 5 }, 2);
        Assert.That(x[0], Is.EqualTo(0.8).Within(Tol));
        Assert.That(x[1], Is.EqualTo(1.4).Within(Tol));
    }

    [Test]
    public void SolveLinearSystem_ZeroLeadingPivot_RequiresRowSwap()
    {
        // [[0,1],[1,0]] x = [2,3]. The first pivot a[0,0]=0 forces a partial-pivot row swap;
        // solution is x0 = 3, x1 = 2. Kills the pivot-search / row-swap mutants.
        var a = new double[,] { { 0, 1 }, { 1, 0 } };
        var x = ImmuneAnalyzer.SolveLinearSystem(a, new double[] { 2, 3 }, 2);
        Assert.That(x[0], Is.EqualTo(3.0).Within(Tol));
        Assert.That(x[1], Is.EqualTo(2.0).Within(Tol));
    }

    [Test]
    public void SolveLinearSystem_3x3_ExactSolution()
    {
        // Classic system with solution (2, 3, -1).
        var a = new double[,] { { 2, 1, -1 }, { -3, -1, 2 }, { -2, 1, 2 } };
        var b = new double[] { 8, -11, -3 };
        var x = ImmuneAnalyzer.SolveLinearSystem(a, b, 3);
        Assert.That(x[0], Is.EqualTo(2.0).Within(1e-9));
        Assert.That(x[1], Is.EqualTo(3.0).Within(1e-9));
        Assert.That(x[2], Is.EqualTo(-1.0).Within(1e-9));

        // Reconstruction invariant A·x == b (kills back-substitution / elimination index mutants).
        for (int i = 0; i < 3; i++)
        {
            double row = a[i, 0] * x[0] + a[i, 1] * x[1] + a[i, 2] * x[2];
            Assert.That(row, Is.EqualTo(b[i]).Within(1e-9), $"row {i} reconstruction");
        }
    }

    // ---- ComputePearsonCorrelation ----

    [Test]
    public void Pearson_PerfectPositive_IsOne()
    {
        var r = ImmuneAnalyzer.ComputePearsonCorrelation(new double[] { 1, 2, 3 }, new double[] { 2, 4, 6 });
        Assert.That(r, Is.EqualTo(1.0).Within(Tol));
    }

    [Test]
    public void Pearson_PerfectNegative_IsMinusOne()
    {
        var r = ImmuneAnalyzer.ComputePearsonCorrelation(new double[] { 1, 2, 3 }, new double[] { 6, 4, 2 });
        Assert.That(r, Is.EqualTo(-1.0).Within(Tol));
    }

    [Test]
    public void Pearson_KnownIntermediate_IsExact()
    {
        // x=[1,2,3,4,5], y=[2,1,4,3,5]: n=5, num=5*53-15*15=40, varX=varY=50, r=40/50=0.8.
        var r = ImmuneAnalyzer.ComputePearsonCorrelation(
            new double[] { 1, 2, 3, 4, 5 }, new double[] { 2, 1, 4, 3, 5 });
        Assert.That(r, Is.EqualTo(0.8).Within(Tol));
    }

    [Test]
    public void Pearson_ZeroVarianceOrTooShort_IsZero()
    {
        Assert.That(ImmuneAnalyzer.ComputePearsonCorrelation(new double[] { 5, 5, 5 }, new double[] { 1, 2, 3 }),
            Is.EqualTo(0.0), "constant x → undefined → 0");
        Assert.That(ImmuneAnalyzer.ComputePearsonCorrelation(new double[] { 7 }, new double[] { 9 }),
            Is.EqualTo(0.0), "n < 2 → 0");
    }

    // ---- Standardize / StandardizeMatrix: R scale() — sample standard deviation (n − 1) ----
    // CIBERSORT standardises the mixture vector with y <- (y - mean(y)) / sd(y) and the signature matrix with ONE mean and ONE sd
    // for the whole matrix, X <- (X - mean(X)) / sd(as.vector(X)). R's sd() divides by n − 1; the reference values below are R's.

    [Test]
    public void Standardize_KnownVector_IsRSampleZScore()
    {
        // R: scale(c(1,2,3)) = (-1, 0, 1)   (mean 2, sd 1; the population sd sqrt(2/3) would give ±1.2247)
        var z = ImmuneAnalyzer.Standardize(new double[] { 1, 2, 3 });
        Assert.That(z, Is.EqualTo(new double[] { -1.0, 0.0, 1.0 }).Within(Tol));
    }

    [Test]
    public void Standardize_IrregularVector_MatchesR()
    {
        // R: x <- c(2.5, 4, 8, 1, 6.25); (x - mean(x)) / sd(x);  sd(x) = 2.8151376520518494
        var z = ImmuneAnalyzer.Standardize(new[] { 2.5, 4, 8, 1, 6.25 });
        Assert.That(z, Is.EqualTo(new[]
        {
            -0.65716147082598364, -0.12432784583194276, 1.296561820818833, -1.1899950958200247, 0.67492259165911861,
        }).Within(1e-14));
        Assert.That(z.Sum(), Is.EqualTo(0.0).Within(1e-14), "z-scores have zero mean");
        Assert.That(z.Sum(v => v * v), Is.EqualTo(z.Length - 1.0).Within(1e-12), "sample variance of the z-scores is 1");
    }

    [Test]
    public void Standardize_ConstantVector_IsAllZero()
    {
        // R would yield NaN (0/0); the library returns zeros (no spread, no regression problem).
        var z = ImmuneAnalyzer.Standardize(new double[] { 4, 4, 4 });
        Assert.That(z, Is.EqualTo(new double[] { 0, 0, 0 }));
    }

    [Test]
    public void Standardize_SingleValue_IsZero()
    {
        Assert.That(ImmuneAnalyzer.Standardize(new double[] { 9 }), Is.EqualTo(new double[] { 0 }));
        Assert.That(ImmuneAnalyzer.Standardize(Array.Empty<double>()), Is.Empty);
    }

    [Test]
    public void StandardizeMatrix_UsesOneMeanAndOneSdForTheWholeMatrix()
    {
        // R: M <- matrix(c(1,2,3, 10,20,30, 5,5,9), 3, 3); (M - mean(M)) / sd(as.vector(M))
        //    mean(M) = 9.4444444444444446, sd = 9.6321221845332587. A per-column z-score would give (-1,0,1) for the first two columns.
        var m = new double[,] { { 1, 10, 5 }, { 2, 20, 5 }, { 3, 30, 9 } };
        var z = ImmuneAnalyzer.StandardizeMatrix(m);
        double[] expectedColumnMajor =
        {
            -0.87669615092757824, -0.77287686989668081, -0.66905758886578337,
            0.057677378350498548, 1.0958701886594728, 2.1340629989684472,
            -0.46141902680398855, -0.46141902680398855, -0.046141902680398875,
        };
        Assert.Multiple(() =>
        {
            for (int k = 0; k < 9; k++)
                Assert.That(z[k % 3, k / 3], Is.EqualTo(expectedColumnMajor[k]).Within(1e-14), $"element {k} (column-major)");
        });
    }

    [Test]
    public void StandardizeMatrix_MatrixWithoutSpread_IsAllZero()
    {
        var z = ImmuneAnalyzer.StandardizeMatrix(new double[,] { { 2, 2 }, { 2, 2 } });
        Assert.That(z.Cast<double>(), Is.All.EqualTo(0.0));
    }

    // ---- ComputeRmse ----

    [Test]
    public void Rmse_KnownVectors_IsExact()
    {
        Assert.That(ImmuneAnalyzer.ComputeRmse(new double[] { 1, 2, 3 }, new double[] { 1, 2, 3 }),
            Is.EqualTo(0.0).Within(Tol), "identical → 0");
        // observed=[0,0], predicted=[3,4]: sqrt((9+16)/2) = sqrt(12.5) = 3.53553390593…
        Assert.That(ImmuneAnalyzer.ComputeRmse(new double[] { 0, 0 }, new double[] { 3, 4 }),
            Is.EqualTo(Math.Sqrt(12.5)).Within(Tol));
    }
}
