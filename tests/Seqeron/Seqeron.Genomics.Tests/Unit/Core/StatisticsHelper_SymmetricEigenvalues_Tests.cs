using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

/// <summary>
/// StatisticsHelper.SymmetricEigenvalues (cyclic Jacobi). Oracle: numpy 2.5.3 <c>numpy.linalg.eigvalsh</c> (LAPACK) on the
/// matrices below (random symmetric matrices drawn with numpy default_rng(20261223), the Laplacians of the complete graph
/// K5 and the path graph P7, and a badly scaled matrix), plus closed forms (path Laplacian 2 - 2cos(k pi / n), diagonal and
/// 2x2 matrices) and argument checks.
/// </summary>
[TestFixture]
public class StatisticsHelper_SymmetricEigenvalues_Tests
{
    private static readonly (double[,] Matrix, double[] Expected)[] NumpyCases =
    {
        (new double[,] {{0.906, 1.2235}, {1.2235, 0.604}},
         new double[] {-0.4777827261930627, 1.9877827261930632}),
        (new double[,] {{3.6, -0.1905, -1.6965}, {-0.1905, 3.285, -1.9885}, {-1.6965, -1.9885, -0.374}},
         new double[] {-1.747538034338947, 3.6431846180023797, 4.615353416336568}),
        (new double[,] {{-4.507, -0.6640000000000001, 1.7085, -0.014499999999999957, -0.201}, {-0.6640000000000001, 2.065, 2.6310000000000002, 0.09999999999999998, -0.058499999999999996}, {1.7085, 2.6310000000000002, 1.397, -1.0005, 0.6970000000000001}, {-0.014499999999999957, 0.09999999999999998, -1.0005, -2.766, 2.88}, {-0.201, -0.058499999999999996, 0.6970000000000001, 2.88, -9.798}},
         new double[] {-10.934340714538557, -5.197897334056201, -1.9302599117196393, -0.030939890673070736, 4.484437850987469}),
        (new double[,] {{-3.253, 3.173, 0.123, -1.2149999999999999, -1.006, 0.3065, -0.7555000000000001, -3.0435}, {3.173, -3.844, 2.1384999999999996, -5.3085, -0.6104999999999999, 0.27649999999999997, 3.851, -1.6150000000000002}, {0.123, 2.1384999999999996, 1.485, -2.601, 0.26649999999999974, -3.7605, -0.34850000000000003, -2.6069999999999998}, {-1.2149999999999999, -5.3085, -2.601, 2.692, -5.4335, 1.6900000000000002, 1.3905, 1.186}, {-1.006, -0.6104999999999999, 0.26649999999999974, -5.4335, -1.316, 2.8225, -1.5670000000000002, 1.4615}, {0.3065, 0.27649999999999997, -3.7605, 1.6900000000000002, 2.8225, 2.714, 3.1475, 3.16}, {-0.7555000000000001, 3.851, -0.34850000000000003, 1.3905, -1.5670000000000002, 3.1475, 0.83, 2.459}, {-3.0435, -1.6150000000000002, -2.6069999999999998, 1.186, 1.4615, 3.16, 2.459, -1.174}},
         new double[] {-9.954597053766916, -7.206129465306556, -5.858034904497443, -2.2338862345952966, 0.39738386078990645, 3.978223403831097, 7.331226901372717, 11.679813492172496}),
        (new double[,] {{4.0, -1.0, -1.0, -1.0, -1.0}, {-1.0, 4.0, -1.0, -1.0, -1.0}, {-1.0, -1.0, 4.0, -1.0, -1.0}, {-1.0, -1.0, -1.0, 4.0, -1.0}, {-1.0, -1.0, -1.0, -1.0, 4.0}},
         new double[] {-6.661338147750939e-16, 5.0, 5.0, 5.0, 5.0}),
        (new double[,] {{1.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {-1.0, 2.0, -1.0, 0.0, 0.0, 0.0, 0.0}, {0.0, -1.0, 2.0, -1.0, 0.0, 0.0, 0.0}, {0.0, 0.0, -1.0, 2.0, -1.0, 0.0, 0.0}, {0.0, 0.0, 0.0, -1.0, 2.0, -1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, -1.0, 2.0, -1.0}, {0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 1.0}},
         new double[] {1.272161401859515e-16, 0.19806226419516176, 0.7530203962825327, 1.5549581320873704, 2.4450418679126287, 3.246979603717467, 3.8019377358048385}),
        (new double[,] {{1e-06, 0.0001, 0.0}, {0.0001, 1.0, 10.0}, {0.0, 10.0, 1000000.0}},
         new double[] {9.899989899980099e-07, 0.9999000099010199, 1000000.0001000001}),
    };

    [TestCaseSource(nameof(NumpyCaseIndices))]
    public void MatchesNumpyEigvalsh(int index)
    {
        var (matrix, expected) = NumpyCases[index];
        double[] actual = StatisticsHelper.SymmetricEigenvalues(matrix);
        Assert.That(actual, Has.Length.EqualTo(expected.Length));
        double scale = expected.Max(Math.Abs);
        for (int k = 0; k < expected.Length; k++)
            Assert.That(actual[k], Is.EqualTo(expected[k]).Within(1e-12 * Math.Max(1.0, scale)), $"eigenvalue {k}");
    }

    private static IEnumerable<int> NumpyCaseIndices() => Enumerable.Range(0, NumpyCases.Length);

    // Closed form: the Laplacian of the path graph P_n has eigenvalues 2 - 2 cos(k pi / n), k = 0..n-1 (Fiedler 1973).
    [TestCase(2)]
    [TestCase(5)]
    [TestCase(9)]
    [TestCase(14)]
    public void PathGraphLaplacian_ClosedForm(int n)
    {
        var lap = new double[n, n];
        for (int i = 0; i < n - 1; i++)
        {
            lap[i, i] += 1; lap[i + 1, i + 1] += 1; lap[i, i + 1] -= 1; lap[i + 1, i] -= 1;
        }
        double[] w = StatisticsHelper.SymmetricEigenvalues(lap);
        for (int k = 0; k < n; k++)
            Assert.That(w[k], Is.EqualTo(2 - 2 * Math.Cos(k * Math.PI / n)).Within(1e-12), $"k={k}");
    }

    [Test]
    public void TwoByTwo_ClosedForm_AndDiagonalIsSorted()
    {
        // [[a, b], [b, c]]: (a + c)/2 -/+ sqrt(((a - c)/2)^2 + b^2)
        double[] w = StatisticsHelper.SymmetricEigenvalues(new double[,] { { 2, 1 }, { 1, -3 } });
        double r = Math.Sqrt(6.25 + 1);
        Assert.That(w, Is.EqualTo(new[] { -0.5 - r, -0.5 + r }).Within(1e-14));
        Assert.That(StatisticsHelper.SymmetricEigenvalues(new double[,] { { 3, 0, 0 }, { 0, -1, 0 }, { 0, 0, 2 } }),
            Is.EqualTo(new[] { -1.0, 2.0, 3.0 }));
    }

    [Test]
    public void EmptyAndSingleElement()
    {
        Assert.That(StatisticsHelper.SymmetricEigenvalues(new double[0, 0]), Is.Empty);
        Assert.That(StatisticsHelper.SymmetricEigenvalues(new double[,] { { 4.5 } }), Is.EqualTo(new[] { 4.5 }));
    }

    [Test]
    public void InvalidInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => StatisticsHelper.SymmetricEigenvalues(null!));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.SymmetricEigenvalues(new double[2, 3]));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.SymmetricEigenvalues(new double[,] { { 1, 2 }, { 0, 1 } }));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.SymmetricEigenvalues(new double[,] { { 1, double.NaN }, { double.NaN, 1 } }));
    }
}
