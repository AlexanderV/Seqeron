// ONCO-EXPR-001 - aberrant expression of single samples from RNA-seq read counts (OUTRIDER, Brechtmann et al. 2018)
// Evidence: docs/Evidence/ONCO-EXPR-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-EXPR-001.md
// Expected values come from the original Bioconductor package OUTRIDER 1.32.0, run by tools/review/oracles/B25/outrider_oracle.R with
// strict optimiser settings; the simulated counts are ours.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_DetectAberrantExpression_Tests
{
    // 16 genes x 12 samples, negative binomial with two hidden factors; G4 of sample 5 raised, G10 of sample 8 set to 0.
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

    private static double[] Column(IReadOnlyList<double[]> matrix, int sample) => [.. matrix.Select(row => row[sample])];

    private static void AssertRelative(IEnumerable<double> actual, double[] expected, double tolerance, string what) =>
        Assert.That(actual.Zip(expected, (a, e) => a / e), Is.All.EqualTo(1.0).Within(tolerance), what);

    #region Negative binomial test without control for confounders

    [Test]
    public void WithoutControl_MatchesOutrider()
    {
        double[] sizeFactors =
        [
            1.198810501, 1.219140812, 1.372986109, 0.9747136473, 1.279146458, 1.22603844, 0.6652847454, 0.7731774711,
            0.7324261742, 1.409691862, 0.7633305511, 0.9217267311,
        ];
        double[] thetas =
        [
            45.80467449, 26.64431352, 35.98977374, 0.8450203852, 6.569685335, 4.134571882, 2.643926261, 19.61300897,
            9.557646412, 2.494014456, 2.862263406, 10.90808906, 0.3159435891, 6.657721506, 34.07137393, 2.941651392,
        ];
        double[] means =
        [
            629.872787, 21.28869473, 92.43820858, 56.66372005, 1223.977328, 409.8033067, 111.264688, 18.93869661,
            69.44351573, 62.48457678, 733.247132, 353.9654377, 0.5899236165, 164.3275953, 26.5644987, 553.645696,
        ];
        double[] p5 =
        [
            0.2172086382, 0.3626365984, 0.9138474901, 0.005916450274, 0.05940469587, 0.1689324185, 0.1563579113,
            0.975039631, 0.7764524817, 0.7314528801, 0.9912176797, 0.9275377015, 1, 0.294832913, 0.0129512434,
            0.9027744548,
        ];
        double[] p8 =
        [
            0.4683151379, 0.07579230306, 0.04815099232, 0.9495191296, 0.6860132783, 0.3927482626, 0.6875311687,
            0.2779068422, 0.1145053771, 0.001668081486, 0.03387094142, 0.7052515536, 1, 0.1542111052, 0.7933122888,
            0.3302696426,
        ];
        double[] adjusted8 =
        [
            1, 1, 0.8681890976, 1, 1, 1, 1, 1, 1, 0.09022930307, 0.8681890976, 1, 1, 1, 1, 1,
        ];
        double[] z5 =
        [
            -1.20786714, 0.8570927112, -0.09175126145, 2.375319022, -1.912848544, -1.444426376, -1.548411425,
            0.0602879595, -0.2231283473, 0.3126243654, 0.08823558656, 0.1390617126, -0.6734939783, -0.9868422641,
            2.565384623, 0.227421513,
        ];
        double[] foldChanges8 =
        [
            0.1504474286, 0.7042548373, 0.53774822, -0.7711359227, 0.1532639488, -0.8035763446, -0.6001228557,
            -0.7240592846, -0.9933314084, -5.368058333, 1.392299727, 0.124745985, -0.4651632135, -1.013326988,
            -0.1805358766, -1.126569743,
        ];

        var result = DetectAberrantExpression(Genes, Counts);

        Assert.Multiple(() =>
        {
            Assert.That(result.Genes, Is.EqualTo(Genes));
            AssertRelative(result.SizeFactors, sizeFactors, 1e-9, "size factors");
            AssertRelative(result.Thetas, thetas, 2e-6, "theta");
            AssertRelative(Column(result.ControlledCounts, 0), means, 1e-7, "expected counts");
            Assert.That(result.MeanAdjustments, Is.All.EqualTo(1.0));
            AssertRelative(Column(result.PValues, 4), p5, 2e-6, "p, sample 5");
            AssertRelative(Column(result.PValues, 7), p8, 2e-6, "p, sample 8");
            AssertRelative(Column(result.AdjustedPValues, 7), adjusted8, 2e-6, "adjusted p, sample 8");
            Assert.That(Column(result.ZScores, 4), Is.EqualTo(z5).Within(1e-8));
            Assert.That(Column(result.Log2FoldChanges, 7), Is.EqualTo(foldChanges8).Within(1e-8));
        });
    }

    // Samples 2 and 6 take no part in the fit but are tested.
    [Test]
    public void WithoutControl_ExcludedSamples_MatchOutrider()
    {
        double[] thetas =
        [
            38.61257842, 26.66138322, 48.61190464, 0.7358625358, 8.342161424, 3.53042599, 2.788495332, 15.80734394,
            9.089550024, 1.965459182, 3.053572309, 10.76794329, 0.06988996101, 5.519515982, 24.90861975, 2.911641306,
        ];
        double[] means =
        [
            632.4869183, 22.11705065, 93.19439874, 58.45605604, 1330.004716, 414.5761687, 120.4624755, 18.20701151,
            68.37930988, 64.49864395, 793.1987618, 340.5565553, 0.3066441669, 163.9702132, 26.86067586, 533.7440769,
        ];
        double[] p2 =
        [
            0.6567383001, 1, 0.08300271067, 0.5989398694, 0.0538114167, 0.7940181877, 0.1415847687, 0.2194761072,
            0.2587656677, 0.7561228512, 0.1233942126, 0.1266772519, 0.07805034118, 0.7534521054, 0.8624758653,
            0.1759418451,
        ];

        var result = DetectAberrantExpression(Genes, Counts, new() { ExcludedSamples = [1, 5] });

        Assert.Multiple(() =>
        {
            AssertRelative(result.Thetas, thetas, 2e-6, "theta");
            AssertRelative(Column(result.ControlledCounts, 0), means, 1e-7, "expected counts");
            AssertRelative(Column(result.PValues, 1), p2, 5e-6, "p, sample 2");
        });
    }

    // R: 2 * min(0.5, pnbinom(k, size, mu = m), pnbinom(k - 1, size, mu = m, lower.tail = FALSE)). The package forms the upper tail
    // as 1 - P(K <= k) + P(K = k) and loses it below about 1e-16.
    [TestCase(0, 100, 50, 2.78591113819707e-24)]
    [TestCase(800, 100, 50, 1.67721383208067e-84)]
    [TestCase(40, 100, 1000, 8.11438082453012e-11)]
    [TestCase(1, 0.3, 0.01, 0.0675139003536064)]
    [TestCase(120000, 100000, 1000, 3.05583311860777e-09)]
    [TestCase(5, 5, 1, 0.803755144032922)]
    [TestCase(0, 0.02, 0.5, 1)]
    public void TwoSidedPValue_MatchesR(double count, double mean, double theta, double expected)
    {
        Assert.That(NegativeBinomialTwoSidedPValue(count, mean, theta) / expected, Is.EqualTo(1.0).Within(1e-9));
    }

    // Counts without any variation beyond the size factors: the likelihood grows with theta up to the limit of the paper.
    [Test]
    public void Theta_StaysInsideTheInterval()
    {
        double[][] counts = [[50, 100, 200], [60, 120, 240], [10, 20, 40], [1, 0, 900]];

        var result = DetectAberrantExpression(["A", "B", "C", "D"], counts);
        var narrow = DetectAberrantExpression(["A", "B", "C", "D"], counts, new() { MinimumTheta = 0.5, MaximumTheta = 20 });

        Assert.Multiple(() =>
        {
            Assert.That(result.Thetas.Take(3), Is.All.EqualTo(1000.0).Within(1e-6));
            Assert.That(narrow.Thetas.Take(3), Is.All.EqualTo(20.0).Within(1e-9));
            Assert.That(narrow.Thetas[3], Is.EqualTo(0.5).Within(1e-9));
        });
    }

    [Test]
    public void InvalidArguments_Throw()
    {
        string[] two = ["A", "B"];
        double[][] valid = [[1, 2, 3], [4, 5, 6]];

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => DetectAberrantExpression(null!, valid));
            Assert.Throws<ArgumentNullException>(() => DetectAberrantExpression(two, null!));
            Assert.Throws<ArgumentException>(() => DetectAberrantExpression(two, [[1, 2, 3], [4, 5]]));
            Assert.Throws<ArgumentException>(() => DetectAberrantExpression(two, [[1, 2.5, 3], [4, 5, 6]]));
            Assert.Throws<ArgumentException>(() => DetectAberrantExpression(two, [[1, -2, 3], [4, 5, 6]]));
            Assert.Throws<ArgumentException>(() => DetectAberrantExpression(two, [[0, 0, 0], [4, 5, 6]]));
            Assert.Throws<ArgumentException>(() => DetectAberrantExpression(two, [[0, 2, 3], [4, 0, 6]]));
            Assert.Throws<ArgumentException>(() => DetectAberrantExpression(two, [[0, 0, 3], [4, 5, 6]], new() { ExcludedSamples = [2] }));
            Assert.Throws<ArgumentException>(() => DetectAberrantExpression(two, valid, new() { ExcludedSamples = [0, 1] }));
            Assert.Throws<ArgumentOutOfRangeException>(() => DetectAberrantExpression(two, valid, new() { ExcludedSamples = [3] }));
            Assert.Throws<ArgumentOutOfRangeException>(() => DetectAberrantExpression(two, valid, new() { MinimumTheta = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => DetectAberrantExpression(two, valid, new() { MinimumTheta = 5, MaximumTheta = 1 }));
        });
    }

    #endregion
}
