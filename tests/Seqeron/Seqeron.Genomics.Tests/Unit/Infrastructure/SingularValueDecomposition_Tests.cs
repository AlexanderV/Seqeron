using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

/// <summary>Thin singular value decomposition: hand-worked matrices and the defining properties.</summary>
[TestFixture]
public class SingularValueDecomposition_Tests
{
    [Test]
    public void Compute_HandWorkedMatrix()
    {
        // AtA = [[25, 20], [20, 25]] has the eigenvalues 45 and 5 with the vectors (1, 1) and (1, -1) over sqrt 2.
        SingularValueDecomposition.Result svd = SingularValueDecomposition.Compute([[3.0, 0.0], [4.0, 5.0]]);

        Assert.Multiple(() =>
        {
            Assert.That(svd.Values, Is.EqualTo(new[] { Math.Sqrt(45), Math.Sqrt(5) }).Within(1e-14));
            Assert.That(svd.Right[0].Select(Math.Abs), Is.All.EqualTo(Math.Sqrt(0.5)).Within(1e-14));
            Assert.That(svd.Right[1][0] * svd.Right[1][1], Is.EqualTo(-0.5).Within(1e-14));
            Assert.That(Math.Abs(svd.Left[0][1] / svd.Left[0][0]), Is.EqualTo(3.0).Within(1e-13));
        });
    }

    [TestCase(7, 4)]
    [TestCase(4, 7)]
    [TestCase(5, 5)]
    [TestCase(1, 6)]
    [TestCase(96, 12)]
    public void Compute_GivesOrthonormalVectorsAndTheMatrix(int n, int p)
    {
        var random = new Random(n * 100 + p);
        double[][] a = Enumerable.Range(0, n).Select(_ => Enumerable.Range(0, p).Select(_ => random.NextDouble() * 10 - 3).ToArray()).ToArray();

        SingularValueDecomposition.Result svd = SingularValueDecomposition.Compute(a);

        int m = Math.Min(n, p);
        Assert.Multiple(() =>
        {
            Assert.That(svd.Values, Has.Count.EqualTo(m));
            Assert.That(svd.Values, Is.Ordered.Descending);
            Assert.That(svd.Values, Is.All.GreaterThan(0.0));
            for (int i = 0; i < m; i++)
            {
                Assert.That(svd.Left[i], Has.Length.EqualTo(n));
                Assert.That(svd.Right[i], Has.Length.EqualTo(p));
                for (int j = 0; j < m; j++)
                {
                    double expected = i == j ? 1.0 : 0.0;
                    Assert.That(StatisticsHelper.DotProduct(svd.Left[i], svd.Left[j]), Is.EqualTo(expected).Within(1e-13));
                    Assert.That(StatisticsHelper.DotProduct(svd.Right[i], svd.Right[j]), Is.EqualTo(expected).Within(1e-13));
                }
            }

            for (int r = 0; r < n; r++)
            {
                double[] row = Enumerable.Range(0, p).Select(c => Enumerable.Range(0, m).Sum(k => svd.Values[k] * svd.Left[k][r] * svd.Right[k][c])).ToArray();
                Assert.That(row, Is.EqualTo(a[r]).Within(1e-12));
            }
        });
    }

    [Test]
    public void Compute_RankDeficientMatrix_HasZeroValuesWithoutVectors()
    {
        SingularValueDecomposition.Result svd = SingularValueDecomposition.Compute([[1.0, 2.0, 3.0], [2.0, 4.0, 6.0], [1.0, 2.0, 3.0]]);

        Assert.Multiple(() =>
        {
            Assert.That(svd.Values, Is.EqualTo(new[] { Math.Sqrt(84), 0.0, 0.0 }).Within(1e-13));
            Assert.That(svd.Values[1], Is.Zero);
            Assert.That(svd.Left[1], Is.All.Zero);
            Assert.That(svd.Right[2], Is.All.Zero);
        });
    }

    /// <summary>
    /// The third row is twice the first one, so the rank is 2. The rounding leaves a third value of 7.6e-16 of the largest one: more than 3 × 2.2e-16, but too small for the rotations, which leave its vector parallel to another.
    /// </summary>
    [Test]
    public void Compute_ValueBelowTheLimitOfTheRotations_IsZeroWithoutVectors()
    {
        SingularValueDecomposition.Result svd = SingularValueDecomposition.Compute(
            [[0, 0, 505.3200225836225], [434.490794983921, -76.06568610112451, 824.8076419461554], [0, 0, 1010.640045167245]]);

        Assert.That(svd.Values[1], Is.GreaterThan(300.0));
        Assert.That((svd.Values[2], svd.Left[2].Sum(Math.Abs), svd.Right[2].Sum(Math.Abs)), Is.EqualTo((0.0, 0.0, 0.0)));
    }

    [Test]
    public void Compute_ZeroAndEmptyMatrix()
    {
        SingularValueDecomposition.Result zero = SingularValueDecomposition.Compute([[0.0, 0.0], [0.0, 0.0]]);

        Assert.Multiple(() =>
        {
            Assert.That(zero.Values, Is.EqualTo(new[] { 0.0, 0.0 }));
            Assert.That(SingularValueDecomposition.Compute([]).Values, Is.Empty);
        });
    }

    [Test]
    public void Compute_InvalidMatrix_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => SingularValueDecomposition.Compute(null!));
            Assert.Throws<ArgumentException>(() => SingularValueDecomposition.Compute([[1.0, 2.0], [1.0]]));
            Assert.Throws<ArgumentException>(() => SingularValueDecomposition.Compute([[1.0, double.PositiveInfinity]]));
        });
    }
}
