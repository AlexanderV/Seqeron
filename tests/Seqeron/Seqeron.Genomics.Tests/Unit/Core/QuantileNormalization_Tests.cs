// The one quantile normalisation of the repository. Its values against R (preprocessCore, limma) are tested through its callers:
// TranscriptomeAnalyzer_ExpressionQuantification_Tests and ImmuneAnalyzer_CibersortReference_Tests.

using Seqeron.Genomics.Oncology;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class QuantileNormalization_Tests
{
    [Test]
    public void Normalize_IsBitIdenticalToTheCibersortNormalisation()
    {
        // ImmuneAnalyzer.QuantileNormalize is compared with preprocessCore bit by bit in its own tests.
        var random = new Random(3);
        for (int run = 0; run < 50; run++)
        {
            int genes = random.Next(1, 60), count = random.Next(1, 9), distinct = random.Next(2, 80);
            double[][] samples = Enumerable.Range(0, count)
                .Select(_ => Enumerable.Range(0, genes).Select(_ => Math.Exp(random.Next(distinct) / 7.0)).ToArray()).ToArray();
            var matrix = new double[genes, count];
            for (int s = 0; s < count; s++)
            {
                for (int g = 0; g < genes; g++) matrix[g, s] = samples[s][g];
            }

            double[,] expected = ImmuneAnalyzer.QuantileNormalize(matrix);
            var actual = QuantileNormalization.Normalize(samples);
            for (int s = 0; s < count; s++)
                Assert.That(actual[s], Is.EqualTo(Enumerable.Range(0, genes).Select(g => expected[g, s])), $"run {run}, sample {s}");
        }
    }

    [Test]
    public void Normalize_HandlesTiesGapsAndSmallInput()
    {
        // Reference 1.5, 3, 4.5; the first two values of sample 2 tie on ranks 1 and 2.
        double[][] ties = [[1, 2, 3], [4, 4, 6]];
        Assert.That(QuantileNormalization.Normalize(ties)[1], Is.EqualTo(new[] { 2.75, 2.75, 4.5 }).Within(1e-15));
        // With three tied values the two rules differ: the quantile at the middle rank, or the mean of the quantiles.
        double[][] three = [[0, 1, 5], [7, 7, 7]];
        Assert.That(QuantileNormalization.Normalize(three)[1], Is.EqualTo(new[] { 4.0, 4, 4 }));
        Assert.That(QuantileNormalization.Normalize(three, averageTiedQuantiles: true)[1], Is.EqualTo(new[] { 4.5, 4.5, 4.5 }).Within(1e-15));
        // Sample 2 has the quantiles 2, 4, 6 by interpolation.
        Assert.That(QuantileNormalization.Normalize([[1, 2, 3], [2, double.NaN, 6]])[1], Is.EqualTo(new[] { 1.5, double.NaN, 4.5 }));

        double[] single = [3, 1, 2];
        var alone = QuantileNormalization.Normalize([single]);
        Assert.That(alone[0], Is.EqualTo(single).And.Not.SameAs(single));
        Assert.That(QuantileNormalization.Normalize([]), Is.Empty);
        Assert.That(QuantileNormalization.Normalize([[], []]).Select(s => s.Length), Is.EqualTo(new[] { 0, 0 }));
        Assert.Throws<ArgumentException>(() => QuantileNormalization.Normalize([[1, 2], [1]]));
        Assert.Throws<ArgumentException>(() => QuantileNormalization.Normalize([[1, 2], [1, double.NaN]]));
        Assert.Throws<ArgumentNullException>(() => QuantileNormalization.Normalize(null!));
    }
}
