// ONCO-EXPR-001 - encoding dimension of the OUTRIDER autoencoder (Brechtmann et al. 2018; Gavish and Donoho 2014)
// Evidence: docs/Evidence/ONCO-EXPR-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-EXPR-001.md
// Expected values: Table IV of Gavish and Donoho (2014), the original package OUTRIDER 1.32.0 (outrider_dimension_oracle.R) and
// PRROC (area under the precision-recall curve).

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_EncodingDimension_Tests
{
    // The 16 x 12 table of OncologyAnalyzer_DetectAberrantExpression_Tests.
    private static readonly double[][] Counts =
    [
        [635, 591, 762, 419, 548, 669, 302, 451, 536, 642, 381, 567],
        [21, 22, 19, 16, 29, 14, 8, 23, 22, 24, 8, 15],
        [82, 67, 123, 54, 95, 114, 59, 87, 56, 109, 47, 70],
        [34, 70, 18, 39, 391, 27, 3, 21, 20, 8, 19, 9],
        [1184, 602, 1681, 967, 524, 815, 1036, 878, 526, 1624, 1180, 1267],
        [218, 329, 344, 345, 181, 459, 330, 151, 120, 537, 382, 733],
        [91, 35, 90, 52, 34, 99, 140, 47, 38, 178, 89, 202],
        [16, 27, 33, 13, 19, 18, 12, 7, 16, 24, 3, 13],
        [95, 98, 67, 90, 64, 54, 28, 22, 29, 61, 69, 51],
        [70, 42, 88, 66, 73, 65, 36, 0, 25, 72, 63, 63],
        [512, 242, 771, 179, 688, 644, 447, 1243, 377, 1617, 206, 641],
        [426, 523, 433, 277, 377, 334, 105, 249, 334, 212, 192, 234],
        [0, 3, 0, 0, 0, 1, 0, 0, 2, 0, 0, 0],
        [127, 180, 143, 176, 105, 159, 129, 52, 44, 209, 151, 211],
        [22, 25, 38, 21, 49, 26, 12, 15, 17, 23, 14, 18],
        [559, 1005, 507, 1238, 566, 325, 134, 163, 200, 251, 515, 337],
    ];

    private static readonly string[] Genes = [.. Enumerable.Range(1, 16).Select(i => $"G{i}")];

    // 30 genes x 15 samples: three crossed waves and a small irregular term.
    private static double[][] ThreeWaves() =>
        [.. Enumerable.Range(0, 30).Select(j => Enumerable.Range(0, 15).Select(i => Math.Floor(500 * Math.Exp(
            (Math.Sin((0.7 * j) + 1) * Math.Cos(1.3 * i)) + (Math.Cos(1.9 * j) * Math.Sin((2.1 * i) + 0.5))
            + (Math.Sin(3.1 * j) * Math.Cos(0.4 * i * i)) + (0.15 * Math.Sin((j * j * 12.9898) + (i * 78.233)))))).ToArray())];

    // Published: Gavish and Donoho 2014, Table IV, computed with a median that is accurate to about 0.001. Exact: Eq. 3 and the integral
    // of section III-E evaluated with 25 digits (mpmath).
    [TestCase(0.05, 1.5194, 1.519340959631)]
    [TestCase(0.10, 1.6089, 1.608771557395)]
    [TestCase(0.25, 1.8371, 1.83686579112)]
    [TestCase(0.50, 2.1711, 2.171185348454)]
    [TestCase(0.75, 2.5011, 2.501429736384)]
    [TestCase(1.00, 2.8582, 2.85836242407)]
    public void OptimalHardThresholdCoefficient_MatchesPublishedTable(double beta, double published, double exact)
    {
        double coefficient = OptimalHardThresholdCoefficient(beta);

        Assert.That(coefficient, Is.EqualTo(exact).Within(1e-10));
        Assert.That(coefficient, Is.EqualTo(published).Within(5e-4));
    }

    [Test]
    public void EstimateEncodingDimension_MatchesOutrider()
    {
        double[] singular = [12.7021664252155, 12.5101838190341, 9.65296417415991, 2.12538211208438, 1.70851756924892, 1.23848433249263];
        double[][] counts = ThreeWaves();
        string[] genes = [.. Enumerable.Range(0, 30).Select(j => $"G{j}")];

        var result = EstimateEncodingDimension(genes, counts);

        Assert.Multiple(() =>
        {
            Assert.That(result.Dimension, Is.EqualTo(6));
            Assert.That(result.SingularValues, Has.Count.EqualTo(15));
            Assert.That(result.SingularValues.Take(6), Is.EqualTo(singular).Within(1e-9));
            Assert.That(result.Threshold, Is.EqualTo(2.171185348454 * result.SingularValues[7]).Within(1e-12)); // beta = 1/2, median of 15
        });
    }

    // Fewer than two singular values above the threshold: 2, as in the package.
    [Test]
    public void EstimateEncodingDimension_IsAtLeastTwo()
    {
        Assert.That(EstimateEncodingDimension(Genes, Counts).Dimension, Is.EqualTo(2));
    }

    // PRROC pr.curve(...)$auc.integral; ties are handled as one threshold. The last case is 1 - ln 2.
    [Test]
    public void PrecisionRecallArea_MatchesPrroc()
    {
        double[] p = [0.001, 0.01, 0.01, 0.02, 0.03, 0.03, 0.03, 0.2, 0.5, 0.5, 1];
        bool[] labels = [true, false, true, false, true, false, true, false, false, true, false];

        Assert.Multiple(() =>
        {
            Assert.That(PrecisionRecallArea(p, labels), Is.EqualTo(0.67185365550581233).Within(1e-14));
            Assert.That(PrecisionRecallArea([0.1, 0.2, 0.3], [true, true, false]), Is.EqualTo(1.0).Within(1e-14));
            Assert.That(PrecisionRecallArea([0.1, 0.2, 0.3, 0.4], [false, false, true, true]), Is.EqualTo(1 - Math.Log(2)).Within(1e-14));
        });
    }

    // Same outliers as the package after set.seed(7), and the same dimension.
    [TestCase(InjectedOutlierDirection.Both, 4)]
    [TestCase(InjectedOutlierDirection.Underexpression, 2)]
    public void SearchEncodingDimension_MatchesOutrider(InjectedOutlierDirection direction, int expected)
    {
        (int Gene, int Sample, double Z, double Both, double Low)[] outliers =
        [
            (0, 0, 5.07371429537267, 1430, 283), (7, 0, -1.4547094174961, 9, 9), (2, 1, 2.44169498943849, 114, 41),
            (6, 1, 2.79489753413306, 232, 6), (8, 1, 3.82887721222449, 404, 24), (12, 1, -3.95412003557287, 1, 1),
            (1, 3, -2.8901993010656, 7, 7), (10, 6, -1.72747075881198, 148, 148), (5, 9, -3.4684673287685, 88, 88),
            (14, 9, 1.41168433138794, 33, 18), (3, 11, 4.78038941174095, 1582, 0),
        ];
        bool both = direction == InjectedOutlierDirection.Both;

        var result = SearchEncodingDimension(
            Genes, Counts, new() { Dimensions = [2, 4, 6], Frequency = 0.05, Seed = 7, Direction = direction },
            new() { Control = ConfounderControl.PrincipalComponents });

        Assert.Multiple(() =>
        {
            Assert.That(result.Dimension, Is.EqualTo(expected));
            Assert.That(result.PrecisionRecallAreas.Select(a => a.Dimension), Is.EqualTo(new[] { 2, 4, 6 }));
            Assert.That(result.PrecisionRecallAreas.Max(a => a.Area), Is.EqualTo(result.PrecisionRecallAreas[(expected / 2) - 1].Area));
            Assert.That(result.Outliers.Select(o => (o.Gene, o.Sample)), Is.EqualTo(outliers.Select(o => (o.Gene, o.Sample))));
            Assert.That(result.Outliers.Select(o => o.Count), Is.EqualTo(outliers.Select(o => both ? o.Both : o.Low)));
            Assert.That(
                result.Outliers.Select(o => o.ZScore), Is.EqualTo(outliers.Select(o => both ? o.Z : -Math.Abs(o.Z))).Within(1e-12));
        });
    }

    [Test]
    public void SearchEncodingDimension_Defaults_UseTheAutoencoderAndEvenDimensions()
    {
        double[][] counts = [.. Counts.Select(row => row.Take(6).ToArray())];

        var result = SearchEncodingDimension(Genes, counts, new() { Frequency = 0.1 });

        Assert.That(result.PrecisionRecallAreas.Select(a => a.Dimension), Is.EqualTo(new[] { 2, 4 }));
    }

    [Test]
    public void EncodingDimension_InvalidArguments_Throw()
    {
        void Search(EncodingDimensionSearchOptions options) => SearchEncodingDimension(Genes, Counts, options);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => EstimateEncodingDimension(null!, Counts));
            Assert.Throws<ArgumentException>(() => EstimateEncodingDimension(["A", "B"], [[5, 5, 5], [7, 7, 7]]));
            Assert.Throws<ArgumentNullException>(() => SearchEncodingDimension(Genes, null!));
            Assert.Throws<ArgumentException>(() => Search(new() { Dimensions = [] }));
            Assert.Throws<ArgumentException>(() => Search(new() { Frequency = 1e-9 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => Search(new() { Dimensions = [1], Frequency = 0.05 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => Search(new() { Frequency = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => Search(new() { MedianZScore = double.PositiveInfinity }));
            Assert.Throws<ArgumentOutOfRangeException>(() => Search(new() { ZScoreSpread = 0.9 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => Search(new() { Direction = (InjectedOutlierDirection)7 }));
        });
    }
}
