// TRANS-EXPR-001 — TMM normalisation factors (Robinson & Oshlack 2010).
// Reference values: edgeR 4.0.16 calcNormFactors, tools/review/oracles/B19/expr_tmm_oracle.R.

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class TranscriptomeAnalyzer_TmmNormalization_Tests
{
    // Genes in rows, samples in columns.
    private static readonly double[][] Counts =
    [
        [10, 12, 8, 20], [0, 3, 1, 0], [150, 180, 130, 260], [45, 40, 60, 90], [7, 0, 9, 12],
        [500, 640, 410, 1000], [33, 35, 300, 70], [80, 95, 70, 1600], [21, 18, 25, 44], [5, 6, 4, 11],
        [260, 300, 210, 520], [64, 70, 55, 120], [0, 0, 0, 0], [12, 15, 90, 25], [98, 110, 75, 190],
        [18, 25, 14, 30], [720, 810, 600, 900], [2, 4, 2, 5], [55, 60, 48, 115], [37, 41, 30, 72],
    ];

    private static readonly double[][] Sparse =
    [
        [3, 0, 0], [0, 5, 0], [0, 0, 2], [0, 0, 1], [1, 0, 0], [0, 2, 0], [0, 1, 0], [2, 4, 1], [0, 0, 1], [0, 0, 3], [0, 1, 0], [6, 3, 4],
    ];

    private static List<IReadOnlyList<double>> Samples(double[][] genes) =>
        Enumerable.Range(0, genes[0].Length).Select(j => (IReadOnlyList<double>)genes.Select(g => g[j]).ToArray()).ToList();

    [Test]
    public void TmmFactors_MatchEdgeR()
    {
        var samples = Samples(Counts);
        Assert.Multiple(() =>
        {
            Assert.That(TranscriptomeAnalyzer.CalculateTmmFactors(samples), Is.EqualTo(new[]
                { 1.0954575471595467, 1.0874122171258342, 0.9210379155240206, 0.9114497527057041 }).Within(1e-13));
            Assert.That(TranscriptomeAnalyzer.CalculateTmmFactors(samples, referenceSample: 0), Is.EqualTo(new[]
                { 1.1041657719505091, 1.0811495749884779, 0.9118186645628041, 0.9186952268482749 }).Within(1e-13));
            Assert.That(TranscriptomeAnalyzer.CalculateTmmFactors(samples, logRatioTrim: 0.1, sumTrim: 0.2), Is.EqualTo(new[]
                { 1.0930993046031683, 1.0514866330111026, 1.0038234411741853, 0.8667209471078908 }).Within(1e-13));
        });
    }

    [Test]
    public void TmmFactors_SparseCounts_MatchEdgeR()
    {
        // The upper quartile is 0 in most samples of a sparse table, so the reference is chosen by the sum of square roots.
        Assert.That(TranscriptomeAnalyzer.CalculateTmmFactors(Samples(Sparse)), Is.EqualTo(new[]
            { 1.3586124067841736, 0.8504078795433078, 0.8655200806146267 }).Within(1e-13));
    }

    [Test]
    public void TmmFactors_CorrectForRnaComposition()
    {
        // Robinson & Oshlack, introduction: 50 equally expressed genes, and 50 more that are expressed only in sample 1 and take
        // half of its reads. Per read the common genes look half as abundant, and the effective library sizes undo that.
        var sample1 = Enumerable.Repeat(100.0, 100).ToArray();
        var sample2 = Enumerable.Range(0, 100).Select(g => g < 50 ? 200.0 : 0).ToArray();
        var factors = TranscriptomeAnalyzer.CalculateTmmFactors([sample1, sample2]);
        Assert.That(sample1[0] / (sample1.Sum() * factors[0]), Is.EqualTo(sample2[0] / (sample2.Sum() * factors[1])).Within(1e-15));
        Assert.That(factors[0] * factors[1], Is.EqualTo(1).Within(1e-12));
    }

    [Test]
    public void TmmFactors_WithoutCommonGenes_AreOne()
    {
        Assert.That(TranscriptomeAnalyzer.CalculateTmmFactors([[5, 0], [0, 7]]), Is.EqualTo(new[] { 1.0, 1.0 }));
        Assert.That(TranscriptomeAnalyzer.CalculateTmmFactors([[5], [7]]), Is.EqualTo(new[] { 1.0, 1.0 }), "one gene has all reads");
        Assert.That(TranscriptomeAnalyzer.CalculateTmmFactors([]), Is.Empty);
    }

    [Test]
    public void TmmFactors_InvalidInput_Throws()
    {
        var samples = Samples(Counts);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => TranscriptomeAnalyzer.CalculateTmmFactors(null!));
            Assert.Throws<ArgumentException>(() => TranscriptomeAnalyzer.CalculateTmmFactors([[1, 2], [1]]), "ragged");
            Assert.Throws<ArgumentException>(() => TranscriptomeAnalyzer.CalculateTmmFactors([[1, 2], [0, 0]]), "no reads");
            Assert.Throws<ArgumentOutOfRangeException>(() => TranscriptomeAnalyzer.CalculateTmmFactors([[1, 2], [1, -1]]));
            Assert.Throws<ArgumentOutOfRangeException>(() => TranscriptomeAnalyzer.CalculateTmmFactors(samples, referenceSample: 4));
            Assert.Throws<ArgumentOutOfRangeException>(() => TranscriptomeAnalyzer.CalculateTmmFactors(samples, logRatioTrim: 0.5));
            Assert.Throws<ArgumentOutOfRangeException>(() => TranscriptomeAnalyzer.CalculateTmmFactors(samples, sumTrim: double.NaN));
        });
    }

    [Test]
    public void OneDominantGene_RoundingDoesNotSplitTheTiedLogRatios()
    {
        // All genes but one have the same count in both samples, so the effective library sizes are equal (Robinson and Oshlack 2010).
        double[] reference = [.. Enumerable.Range(1, 20).Select(i => 37.0 * i)];
        for (int extra = 1000; extra < 200_000; extra += 997)
        {
            double[] sample = [.. reference];
            sample[7] += extra;
            var factors = TranscriptomeAnalyzer.CalculateTmmFactors([reference, sample], referenceSample: 0);
            Assert.That(factors[1] * sample.Sum() / (factors[0] * reference.Sum()), Is.EqualTo(1).Within(1e-9), $"{extra} more reads");
        }
    }
}
