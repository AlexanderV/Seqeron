// QuantileNormalization.NormalizeToTarget = preprocessCore::normalize.quantiles.use.target (qnorm.c using_target), one column (audit R5-A7.3).
// Expected values: R 4.3.3 with preprocessCore 1.68.0 built from source (Bioconductor 3.20 tarball), `%.17g`.

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class QuantileNormalization_NormalizeToTarget_Tests
{
    private const double N = double.NaN;

    private static IEnumerable<TestCaseData> Cases()
    {
        // equal length, ties get the target at the mean rank (0.5 * (t[k] + t[k+1]) for a half rank)
        yield return new TestCaseData(new[] { 0.3, 0.1, 0.5, 0.1, 0.9 }, new double[] { 1, 2, 3, 4, 5 },
            new[] { 3.0, 1.5, 4, 1.5, 5 }).SetName("equal length with a tie");
        yield return new TestCaseData(new[] { 0.3, 0.3, 0.3, 0.1, 0.9, 0.9, 0.2, 0.4 }, new double[] { 8, 7, 6, 5, 4, 3, 2, 1 },
            new[] { 4.0, 4, 4, 1, 7.5, 7.5, 2, 6 }).SetName("unsorted target, triple and double ties");
        yield return new TestCaseData(new[] { 0.2, 0.2, 0.2, 0.2, 0.1 }, new double[] { 10, 20, 30, 40, 50 },
            new[] { 35.0, 35, 35, 35, 10 }).SetName("four-way tie");
        // missing value in the sample: the 5 observed values are spread over the 6 target ranks by linear interpolation
        yield return new TestCaseData(new[] { 0.3, N, 0.5, 0.1, 0.9, 0.2 }, new[] { 1.5, 2, 2.25, 4, 8, 16 },
            new[] { 3.125, N, 7, 1.5, 16, 2.0625 }).SetName("missing value");
        // fewer observed values than target values
        yield return new TestCaseData(new[] { 0.3, 0.1, 0.5, 0.7 }, new double[] { 1, 2, 4, 8, 16, 32, 64 },
            new double[] { 4, 1, 16, 64 }).SetName("shorter sample than target");
        yield return new TestCaseData(new[] { 5.0, N, N, 1, 3, 3, 7, N }, new[] { 0.5, 2.5, 3, 3.5, 9, 9.5, 10, 12 },
            new[] { 9.625, N, N, 0.5, 3.3125, 3.3125, 12, N }).SetName("missing values and a tie");
    }

    [TestCaseSource(nameof(Cases))]
    public void EqualsPreprocessCore(double[] sample, double[] target, double[] expected)
    {
        var actual = QuantileNormalization.NormalizeToTarget(sample, target);
        Assert.That(actual, Has.Length.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
        {
            if (double.IsNaN(expected[i])) Assert.That(actual[i], Is.NaN, $"[{i}]");
            else Assert.That(actual[i], Is.EqualTo(expected[i]).Within(1e-12), $"[{i}]");
        }
    }

    [Test]
    public void Guards()
    {
        Assert.That(() => QuantileNormalization.NormalizeToTarget(null!, new[] { 1.0 }), NUnit.Framework.Throws.ArgumentNullException);
        Assert.That(() => QuantileNormalization.NormalizeToTarget(new[] { 1.0 }, null!), NUnit.Framework.Throws.ArgumentNullException);
        Assert.That(() => QuantileNormalization.NormalizeToTarget(new[] { 1.0, 2.0 }, new[] { N }), NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => QuantileNormalization.NormalizeToTarget(new[] { 1.0, N, N }, new[] { 1.0, 2.0, 3.0 }), NUnit.Framework.Throws.ArgumentException);
        Assert.That(QuantileNormalization.NormalizeToTarget(new[] { N, N }, new[] { 1.0, 2.0 }), Is.All.NaN);
    }
}
