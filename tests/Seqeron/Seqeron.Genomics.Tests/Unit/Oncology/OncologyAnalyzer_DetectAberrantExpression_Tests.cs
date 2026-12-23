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

    #region Control for confounders

    [Test]
    public void PrincipalComponents_MatchOutrider()
    {
        double[] adjustments =
        [
            1.007372295, 0.9524907106, 0.9979872686, 0.9914001579, 1.026276096, 1.032979961, 0.9995893644,
            1.021765208, 0.9961760276, 1.042962431, 1.040684084, 1.019373371, 0.3608726875, 1.013522268,
            0.9801869652, 1.0494468,
        ];
        double[] thetas =
        [
            55.52721745, 1000, 267.4908091, 11.08090296, 18.72631146, 14.28475928, 31.33182111, 19.55470676,
            50.38068597, 11.27751872, 12.63752141, 23.59130787, 0.3715535271, 26.92170522, 221.13394, 9.912607862,
        ];
        double[] controlled5 =
        [
            640.2668956, 29.85641355, 83.56002473, 213.9844641, 615.4784693, 193.8775771, 30.43372094, 20.31617172,
            86.55581371, 44.51263363, 361.9739344, 568.6680507, 2.096252413, 109.7903534, 37.5151465, 945.925918,
        ];
        double[] p5 =
        [
            0.280013182, 0.9647768816, 0.2891680161, 0.02101212615, 0.49022531, 0.7916986918, 0.6519924006,
            0.9083828212, 0.1381057666, 0.1174764544, 0.01498571797, 0.06740130591, 1, 0.8567166525, 0.0841429327,
            0.1348914402,
        ];
        double[] p8 =
        [
            0.6848889958, 0.7854351136, 0.70689415, 0.8799947221, 0.2814677784, 0.4068178727, 0.7163458272,
            0.2545923149, 0.560445277, 0.4264485666, 0.4836601193, 0.9173717922, 1, 0.3794867789, 0.7618618272,
            0.213147844,
        ];
        double[] z8 =
        [
            -0.3854672561, -0.3820576941, -0.3705867222, 0.3283562318, 1.033885345, 0.8303588679, 0.4611791512,
            -1.024971996, 0.882500611, -2.074116684, -0.6618910982, -0.0723073599, -0.4191963172, 0.93258743,
            -0.5427658333, 1.210067486,
        ];

        var result = DetectAberrantExpression(
            Genes, Counts, new() { Control = ConfounderControl.PrincipalComponents, EncodingDimension = 2 });

        Assert.Multiple(() =>
        {
            AssertRelative(result.MeanAdjustments, adjustments, 1e-7, "mean adjustments");
            AssertRelative(result.Thetas, thetas, 5e-6, "theta");
            AssertRelative(Column(result.ControlledCounts, 4), controlled5, 1e-9, "expected counts");
            AssertRelative(Column(result.PValues, 4), p5, 5e-6, "p, sample 5");
            AssertRelative(Column(result.PValues, 7), p8, 5e-6, "p, sample 8");
            Assert.That(Column(result.ZScores, 7), Is.EqualTo(z8).Within(1e-9));
            Assert.That(result.Model!.EncodingDimension, Is.EqualTo(2));
            Assert.That(result.Model.LatentSpace, Has.Count.EqualTo(12));
            Assert.That(result.Model.LossHistory, Is.Empty);
        });
    }

    [Test]
    public void PrincipalComponents_ExcludedSamples_MatchOutrider()
    {
        double[] thetas =
        [
            45.82591632, 1000, 1000, 11.00154411, 25.10717102, 13.07926809, 28.49403759, 15.28094827, 51.80485131,
            11.07641218, 12.8237634, 19.98885361, 0.07760217883, 28.53440065, 263.1117585, 9.580472651,
        ];
        double[] p2 =
        [
            0.8802330862, 0.7843282507, 0.2055677434, 0.231669164, 0.1934998121, 0.280288513, 0.3428828563,
            0.2437956373, 0.3903591176, 0.2147977643, 0.1514569766, 0.5182927992, 0.08323857102, 0.08532298537,
            0.2119678743, 0.5720153847,
        ];

        var result = DetectAberrantExpression(
            Genes, Counts, new() { Control = ConfounderControl.PrincipalComponents, EncodingDimension = 2, ExcludedSamples = [1, 5] });

        Assert.Multiple(() =>
        {
            AssertRelative(result.Thetas, thetas, 5e-6, "theta");
            AssertRelative(Column(result.PValues, 1), p2, 5e-6, "p, sample 2");
        });
    }

    // Default optimiser settings of the package. Rounding is amplified from step to step, hence the wider tolerances.
    [Test]
    public void Autoencoder_MatchesOutrider()
    {
        double[] losses =
        [
            4.738898468, 4.725189125, 4.370911482, 4.342594311, 4.319423075, 4.298685093, 4.25842334, 4.250226016,
            4.224032683, 4.20587872, 4.203882495, 4.197320481, 4.192805028, 4.192125776, 4.189810923, 4.187938821,
            4.187671302, 4.186618932, 4.185836271, 4.185727282, 4.185383305, 4.185016777, 4.184977661, 4.184679153,
            4.184338484, 4.184309033, 4.183965879, 4.183481052, 4.183436459, 4.182871771, 4.182138451, 4.18207968,
            4.181139512, 4.179694887, 4.179616947, 4.177584074, 4.174932969, 4.17474672, 4.171065904, 4.16822604,
            4.168135614, 4.167938799, 4.167893516, 4.167889927, 4.167880816, 4.167841224, 4.167837915, 4.167821334,
        ];
        double[] thetas =
        [
            55.87921425, 999.9999443, 949.4026932, 4.138412185, 15.73104088, 58.11407412, 999.9999016, 23.5228618,
            616.4754258, 3.662335613, 20.43259472, 26.14984905, 0.5621912776, 465.7303901, 999.9999153, 999.9999228,
        ];
        double[] controlled5 =
        [
            686.3192331, 31.28103083, 97.91901738, 171.9720555, 732.2626576, 174.0346349, 34.3531075, 23.34711538,
            66.2463999, 46.48041253, 599.0158541, 541.6039933, 3.304541304, 92.97703424, 38.88820065, 575.1770177,
        ];
        double[] p5 =
        [
            0.1327875442, 0.7755467521, 0.8302542594, 0.03888824743, 0.2490643784, 0.7743569961, 1, 0.6066438954,
            0.8562758134, 0.2903004829, 0.4837735926, 0.1034639059, 0.6764212908, 0.2766702216, 0.1386698497,
            0.7815158623,
        ];
        double[] p8 =
        [
            0.9314978985, 0.3007323247, 0.2529443018, 1, 0.1691861612, 0.773670487, 0.7996087617, 0.1401369545,
            0.4368651199, 0.001355555795, 0.08740379494, 0.7141772245, 1, 0.3872413094, 0.3994578656, 0.09863854619,
        ];
        double[] adjusted8 =
        [
            1, 1, 1, 1, 1, 1, 1, 1, 1, 0.07332426844, 1, 1, 1, 1, 1, 1,
        ];
        double[] z5 =
        [
            -1.471140846, -0.3458685215, -0.2762596528, 1.808220605, -1.11759069, 0.3198206358, -0.08106689151,
            -0.2871176067, -0.1320795311, 0.6857227372, 0.6898578683, -1.575343662, -2.377525732, 1.185284683,
            1.406732963, -0.3482164796,
        ];

        var result = DetectAberrantExpression(
            Genes, Counts, new() { Control = ConfounderControl.Autoencoder, EncodingDimension = 2 });

        Assert.Multiple(() =>
        {
            Assert.That(result.Model!.LossHistory, Is.EqualTo(losses).Within(1e-4));
            Assert.That(result.Model.LossHistory.Take(3), Is.EqualTo(losses.Take(3)).Within(1e-9));
            AssertRelative(result.Thetas, thetas, 1e-4, "theta");
            Assert.That(result.MeanAdjustments, Is.All.EqualTo(1.0));
            AssertRelative(Column(result.ControlledCounts, 4), controlled5, 1e-4, "expected counts");
            AssertRelative(Column(result.PValues, 4), p5, 1e-4, "p, sample 5");
            AssertRelative(Column(result.PValues, 7), p8, 1e-4, "p, sample 8");
            AssertRelative(Column(result.AdjustedPValues, 7), adjusted8, 1e-4, "adjusted p, sample 8");
            Assert.That(Column(result.ZScores, 4), Is.EqualTo(z5).Within(1e-4));
        });
    }

    // With 10 samples the encoder is less determined; the first steps still agree closely.
    [Test]
    public void Autoencoder_ExcludedSamples_MatchOutrider()
    {
        double[] losses =
        [
            4.738898468, 4.733278712, 4.40089656, 4.37258315, 4.359663696, 4.356745408,
        ];
        double[] thetas =
        [
            45.95093222, 999.9998951, 999.9999351, 3.423737597, 24.18832409, 79.5427979, 999.9999404, 23.4328881,
            191.1318757, 3.104195287, 21.76648965, 23.73832302, 999.9998977, 999.9998905, 999.9999139, 999.9999419,
        ];

        var result = DetectAberrantExpression(
            Genes, Counts, new() { Control = ConfounderControl.Autoencoder, EncodingDimension = 2, ExcludedSamples = [1, 5] });

        Assert.Multiple(() =>
        {
            Assert.That(result.Model!.LossHistory.Take(6), Is.EqualTo(losses).Within(1e-6));
            AssertRelative(result.Thetas, thetas, 0.01, "theta");
        });
    }

    [Test]
    public void Autoencoder_StopsAtTheIterationLimitOrThreshold()
    {
        var limited = DetectAberrantExpression(
            Genes, Counts, new() { Control = ConfounderControl.Autoencoder, EncodingDimension = 2, MaximumIterations = 2 });
        var loose = DetectAberrantExpression(
            Genes, Counts, new() { Control = ConfounderControl.Autoencoder, EncodingDimension = 2, ConvergenceThreshold = 10 });

        Assert.Multiple(() =>
        {
            Assert.That(limited.Model!.LossHistory, Has.Count.EqualTo(3 + (2 * 3)));
            Assert.That(loose.Model!.LossHistory, Has.Count.EqualTo(3 + 3));
        });
    }

    [Test]
    public void ControlForConfounders_InvalidOptions_Throw()
    {
        void Run(AberrantExpressionOptions options) => DetectAberrantExpression(Genes, Counts, options);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => Run(new() { Control = ConfounderControl.Autoencoder }));
            Assert.Throws<ArgumentOutOfRangeException>(() => Run(new() { Control = ConfounderControl.Autoencoder, EncodingDimension = 1 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => Run(new() { Control = ConfounderControl.PrincipalComponents, EncodingDimension = 13 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => Run(new() { Control = (ConfounderControl)9, EncodingDimension = 2 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => Run(new() { Control = ConfounderControl.Autoencoder, EncodingDimension = 2, MaximumIterations = -1 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => Run(new() { Control = ConfounderControl.Autoencoder, EncodingDimension = 2, ConvergenceThreshold = double.NaN }));
        });
    }

    #endregion
}
