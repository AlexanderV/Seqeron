// ONCO-EXPR-001 - cohort z-scores, cancer outlier statistics and gene-signature scores
// Evidence: docs/Evidence/ONCO-EXPR-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-EXPR-001.md
// Expected values come from the original programs, not from this library: NormalizeExpressionLevels.java and
// NormalizeExpressionLevels_allsampleref.py (cBioPortal, 4 decimals), GSVA, singscore and copa (Bioconductor), run by
// tools/review/oracles/B25/expr_outlier_oracle.R; OS, ORT, CORG from the equations of the papers in R; MOST from the
// equations with scipy integration of the order-statistic moments.

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ExpressionOutlierStatistics_Tests
{
    private const double Tolerance = 1e-12;
    private const double Rounded = 0.5001e-4; // the cBioPortal programs print 4 decimals

    #region cBioPortal cohort z-scores

    // Worked example of docs/Z-Score-normalization-script.md (gene RPS11, 18 samples).
    private static readonly double[] Rps11 =
    [
        0.765, 0.716, 0.417125, 0.115, 0.492875, -0.525, -0.169, 0.396, 0.50475,
        0.400875, 0.393125, 0.9165, 0.627125, 0.337125, 0.705, 0.16425, 0.325, 0.11175,
    ];

    private static readonly int?[] Rps11CopyNumber = [0, 0, 0, 1, 1, 0, -1, 0, 0, 2, 0, 0, 1, -1, 0, 0, -1, 0];

    private static double[] WithMissingFirst() => [double.NaN, .. Rps11.Skip(1)];

    [Test]
    public void DiploidZScores_Rps11_MatchPublishedExample()
    {
        double[] expected =
        [
            0.8762, 0.7535, 0.0054, -0.7508, 0.1950, -2.3528, -1.4617, -0.0474, 0.2248,
            -0.0352, -0.0546, 1.2554, 0.5311, -0.1948, 0.7260, -0.6275, -0.2252, -0.7590,
        ];

        Assert.That(OncologyAnalyzer.CalculateDiploidExpressionZScores(Rps11, Rps11CopyNumber),
            Is.EqualTo(expected).Within(Rounded));
    }

    [Test]
    public void DiploidZScores_MissingValue_IsNaAndLeftOutOfTheReference()
    {
        double[] z = OncologyAnalyzer.CalculateDiploidExpressionZScores(WithMissingFirst(), Rps11CopyNumber);

        Assert.Multiple(() =>
        {
            Assert.That(z[0], Is.NaN);
            Assert.That(z[1], Is.EqualTo(0.8340).Within(Rounded));
            Assert.That(z[5], Is.EqualTo(-2.2459).Within(Rounded));
            Assert.That(z[17], Is.EqualTo(-0.6656).Within(Rounded));
        });
    }

    [Test]
    public void DiploidZScores_FewerDiploidSamplesThanMinimum_AreNa()
    {
        int?[] nineDiploid = [1, 1, .. Rps11CopyNumber.Skip(2)];

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CalculateDiploidExpressionZScores(Rps11, nineDiploid), Is.All.NaN);
            double[] z = OncologyAnalyzer.CalculateDiploidExpressionZScores(Rps11, nineDiploid, 9);
            Assert.That(z[0], Is.EqualTo(1.0337).Within(Rounded));
            Assert.That(z[5], Is.EqualTo(-2.1233).Within(Rounded));
            Assert.That(OncologyAnalyzer.CalculateDiploidExpressionZScores(Rps11, new int?[18], 3), Is.All.NaN);
            Assert.That(OncologyAnalyzer.CalculateDiploidExpressionZScores(new double[18], Rps11CopyNumber), Is.All.NaN);
        });
    }

    [Test]
    public void DiploidZScores_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.CalculateDiploidExpressionZScores(null!, Rps11CopyNumber));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.CalculateDiploidExpressionZScores(Rps11, null!));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateDiploidExpressionZScores(Rps11, new int?[17]));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CalculateDiploidExpressionZScores(Rps11, Rps11CopyNumber, 2));
        });
    }

    // The all-sample program divides by n (1.1624 for the first sample; n - 1 would give 1.1296).
    [TestCase(false, false, 1.1624, 0.1338, -2.6517, -0.7691)]
    [TestCase(true, false, 1.2879, 0.1177, -1.7408, -1.1761)] // published example (-l)
    [TestCase(false, true, 1.3292, -0.1954, -4.3246, -1.5338)]
    [TestCase(true, true, 1.2803, -0.1195, -2.3426, -1.6671)]
    public void AllSampleZScores_Rps11_MatchReferenceProgram(
        bool log2, bool excludeNonPositive, double first, double third, double sixth, double last)
    {
        double[] z = OncologyAnalyzer.CalculateAllSampleExpressionZScores(Rps11, log2, excludeNonPositive);

        Assert.That(new[] { z[0], z[2], z[5], z[17] }, Is.EqualTo(new[] { first, third, sixth, last }).Within(Rounded));
    }

    [Test]
    public void AllSampleZScores_MissingAndConstantValues_FollowReferenceProgram()
    {
        double[] z = OncologyAnalyzer.CalculateAllSampleExpressionZScores(WithMissingFirst());

        Assert.Multiple(() =>
        {
            Assert.That(z[0], Is.NaN);
            Assert.That(z[1], Is.EqualTo(1.0999).Within(Rounded));
            Assert.That(z[5], Is.EqualTo(-2.6167).Within(Rounded));
            Assert.That(OncologyAnalyzer.CalculateAllSampleExpressionZScores([5, 5, 5]), Is.All.NaN);
            Assert.That(OncologyAnalyzer.CalculateAllSampleExpressionZScores([5, 5, 5], log2Transform: true), Is.All.NaN);
            Assert.That(OncologyAnalyzer.CalculateAllSampleExpressionZScores([5]), Is.All.NaN);
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.CalculateAllSampleExpressionZScores(null!));
        });
    }

    #endregion

    #region Cancer outlier statistics

    // Oracle matrix: 12 genes; samples 1-5 normal, 6-10 cancer.
    private static readonly Dictionary<string, double[]> Matrix = new()
    {
        ["G1"] = [3.4, 7.8, 5.3, 6.8, 4.8, 4.2, 5.1, 6.6, 10.0, 10.1],
        ["G2"] = [4.9, 2.2, 6.0, 6.2, 5.8, 4.0, 6.5, 6.4, -0.3, 0.5],
        ["G3"] = [4.9, 5.9, 6.1, 6.0, 0.1, 3.4, 7.7, 3.6, 5.6, 6.8],
        ["G4"] = [2.2, 3.8, 6.9, 6.5, 2.6, 6.6, 5.5, 5.7, 9.2, 13.3],
        ["G5"] = [6.3, 2.1, 4.6, 5.0, 6.1, 2.2, 5.6, 2.9, -3.5, -1.7],
        ["G6"] = [7.1, 5.7, 6.4, 6.6, 6.2, 4.9, 7.4, 4.6, 6.4, 6.2],
        ["G7"] = [5.1, 6.7, 7.0, 4.7, 4.4, 7.4, 4.9, 6.6, 12.4, 8.6],
        ["G8"] = [3.9, 6.5, 6.3, 7.0, 6.6, 6.1, 4.4, 6.2, 10.6, 8.8],
        ["G9"] = [1.3, 7.3, 5.7, 6.9, 6.5, 3.9, 7.0, 4.2, 7.3, 7.8],
        ["G10"] = [6.6, 5.3, 6.0, 4.3, 6.2, 2.6, 4.3, 6.1, 5.0, 4.8],
        ["G11"] = [3.4, 5.0, 3.4, 5.1, 5.8, 7.7, 7.6, 6.5, 7.1, 6.4],
        ["G12"] = [5.4, 6.6, 5.1, 5.9, 3.3, 6.1, 1.8, 3.0, 7.6, 6.8],
    };

    private const int NormalSamples = 5;

    private static readonly string[] Genes = [.. Matrix.Keys];

    private static readonly double[][] Rows = [.. Matrix.Values];

    private static double[] PerGene(Func<double[], double[], double> statistic) =>
        [.. Rows.Select(r => statistic(r[..NormalSamples], r[NormalSamples..]))];

    [Test]
    public void CopaScore_MatchesCopaPackageStandardisation()
    {
        double[] upper = [
            1.9118324285853847, 0.68062249365365513, 1.1288845342818807, 2.4194636275418504,
            0.29677593416970149, 1.0492078480747031, 1.7291490379309069, 5.2160618732856658,
            0.75880210441116935, 0.40469445568595613, 1.0021005569366561, 1.047066607568429,
        ];
        double[] lower = [
            -0.73031068439879621, -3.3663220632059145, -1.6400775309378268, -0.24368698406896322,
            -2.655566475882138, -2.4581441012035943, -0.57638301264363589, -2.488121468291439,
            -2.3101308512073397, -1.7536759746391466, 0.20555908860239136, -2.3189634682957241,
        ];

        Assert.Multiple(() =>
        {
            Assert.That(PerGene((x, y) => OncologyAnalyzer.CalculateCopaScore(x, y)), Is.EqualTo(upper).Within(Tolerance));
            Assert.That(PerGene((x, y) => OncologyAnalyzer.CalculateCopaScore(x, y, 0.05)), Is.EqualTo(lower).Within(Tolerance));
        });
    }

    // Tomlins et al. standardise by the cancer samples alone: {1,2,3,4,10}: median 3, MAD 1.4826, q90 = 7.6.
    [Test]
    public void CopaScore_WithoutNormalSamples_UsesCancerSamplesOnly()
    {
        Assert.That(OncologyAnalyzer.CalculateCopaScore([], [1, 2, 3, 4, 10]), Is.EqualTo(4.6 / 1.4826).Within(Tolerance));
    }

    [Test]
    public void OutlierSum_MatchesTibshiraniHastieEquations()
    {
        double[] over = [
            0, 0, 0, 3.1331183666009585, 0, 1.6487551898316775, 2.3504981012063162,
            9.8925311389900585, 0, 0, 0, 0,
        ];
        double[] under = [
            0, 0, 0, 0, -4.8948757973444348, -4.6464918986165493, 0, -2.9977367087848661, 0,
            -2.0234722784297845, 0, 0,
        ];
        double[] twoSided = [.. over.Zip(under, (w, v) => Math.Abs(v) > w ? v : w)];

        Assert.Multiple(() =>
        {
            Assert.That(PerGene((x, y) => OncologyAnalyzer.CalculateOutlierSum(x, y)), Is.EqualTo(over).Within(Tolerance));
            Assert.That(PerGene((x, y) => OncologyAnalyzer.CalculateOutlierSum(x, y, OncologyAnalyzer.ExpressionDirection.Under)),
                Is.EqualTo(under).Within(Tolerance));
            Assert.That(PerGene(OncologyAnalyzer.CalculateTwoSidedOutlierSum), Is.EqualTo(twoSided).Within(Tolerance));
        });
    }

    [Test]
    public void OutlierRobustT_MatchesWuEquations()
    {
        double[] over = [
            5.5882352941176476, 0, 1.636363636363636, 6.7857142857142874, 0, 2.2222222222222237,
            7.3000000000000007, 18.285714285714281, 0, 0, 12.33333333333333, 3.7894736842105261,
        ];
        double[] under = [
            0, -6.9090909090909083, -4.3636363636363642, 0, -16.750000000000004,
            -7.3333333333333393, 0, -5.9999999999999973, -6.1250000000000018, -9.2727272727272751,
            0, -6.3157894736842133,
        ];

        Assert.Multiple(() =>
        {
            Assert.That(PerGene((x, y) => OncologyAnalyzer.CalculateOutlierRobustT(x, y)), Is.EqualTo(over).Within(1e-11));
            Assert.That(PerGene((x, y) => OncologyAnalyzer.CalculateOutlierRobustT(x, y, OncologyAnalyzer.ExpressionDirection.Under)),
                Is.EqualTo(under).Within(1e-11));
        });
    }

    [Test]
    public void MaximumOrderedSubsetT_MatchesLianEquations()
    {
        double[] over = [
            1.921114507358998, -1.0251197634229634, -0.0021977273363937982, 5.103198544337674,
            -1.234295871331333, 0.5021135834668684, 5.621720814710593, 10.072370302078141,
            0.3594681778748049, -1.5550987911327605, 5.178178013455602, 0.9388470418414089,
        ];
        double[] under = [
            -1.0393422088444881, 2.731793896385894, 1.1695129685445873, -2.9627034392410625,
            6.265524566503138, 2.9921740510261157, -1.5367671957155362, 4.311011742379046,
            2.25055557486335, 4.494327696551294, -4.0909694905154685, 2.367653228994313,
        ];

        Assert.Multiple(() =>
        {
            Assert.That(PerGene((x, y) => OncologyAnalyzer.CalculateMaximumOrderedSubsetT(x, y)), Is.EqualTo(over).Within(1e-11));
            Assert.That(PerGene((x, y) => OncologyAnalyzer.CalculateMaximumOrderedSubsetT(x, y, OncologyAnalyzer.ExpressionDirection.Under)),
                Is.EqualTo(under).Within(1e-11));
        });
    }

    // Closed forms for the largest of 2 and 3 normal values; the pair sums from scipy dblquad of the joint density.
    [Test]
    public void TopNormalSumMoments_MatchClosedFormsAndIntegration()
    {
        (int K, int M, double Mean, double Deviation)[] expected =
        [
            (1, 2, 1 / Math.Sqrt(Math.PI), Math.Sqrt(1 - (1 / Math.PI))),
            (1, 3, 1.5 / Math.Sqrt(Math.PI), Math.Sqrt(1 + (Math.Sqrt(3) / (2 * Math.PI)) - (2.25 / Math.PI))),
            (2, 5, 1.657983444098262, 1.098960845632998),
            (2, 10, 2.5401097754109876, 0.9494175963747994),
            (2, 20, 3.2750791557067256, 0.8392008829786519),
            (7, 7, 0, Math.Sqrt(7)),
        ];

        Assert.Multiple(() =>
        {
            foreach ((int k, int m, double mean, double deviation) in expected)
            {
                (double actualMean, double actualDeviation) = OncologyAnalyzer.TopNormalSumMoments(k, m);
                Assert.That(actualMean, Is.EqualTo(mean).Within(1e-11), $"mean of the top {k} of {m}");
                Assert.That(actualDeviation, Is.EqualTo(deviation).Within(1e-11), $"deviation of the top {k} of {m}");
            }
        });
    }

    [Test]
    public void OutlierStatistics_DegenerateAndMissingValues()
    {
        double[] constant = [1, 1, 1];
        double[] x = Rows[0][..NormalSamples];
        double[] y = Rows[0][NormalSamples..];
        double[] withMissing = [double.NaN, .. y];

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CalculateCopaScore(constant, constant), Is.NaN);
            Assert.That(OncologyAnalyzer.CalculateOutlierSum(constant, constant), Is.NaN);
            Assert.That(OncologyAnalyzer.CalculateTwoSidedOutlierSum(constant, constant), Is.NaN);
            Assert.That(OncologyAnalyzer.CalculateOutlierRobustT(constant, constant), Is.NaN);
            Assert.That(OncologyAnalyzer.CalculateMaximumOrderedSubsetT(constant, constant), Is.NaN);
            Assert.That(OncologyAnalyzer.CalculateMaximumOrderedSubsetT(x, withMissing),
                Is.EqualTo(OncologyAnalyzer.CalculateMaximumOrderedSubsetT(x, y)));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.CalculateCopaScore(null!, y));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.CalculateOutlierSum(x, null!));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateOutlierSum(x, []));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateOutlierRobustT([], y));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateMaximumOrderedSubsetT(x, [double.PositiveInfinity]));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateCopaScore(x, y, 1.1));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateCopaScore(x, y, double.NaN));
        });
    }

    #endregion

    #region Gene-signature scores

    private static readonly string[] Up = ["G1", "G2", "G3"];
    private static readonly string[] Down = ["G4", "G5", "G6"];
    private static readonly string[] Stable = ["G10", "G11", "G12"];

    private static readonly Dictionary<string, IReadOnlyCollection<string>> Sets = new()
    {
        ["up"] = ["G1", "G2", "G3", "G3", "UNKNOWN"],
        ["down"] = Down,
        ["none"] = ["UNKNOWN"],
    };

    private static Dictionary<string, double> Sample(int column) => Matrix.ToDictionary(g => g.Key, g => g.Value[column]);

    [Test]
    public void CombinedZScores_MatchGsvaZscore()
    {
        double[] expected = [
            -0.62676315442358577, 0.12586021316556772, 0.41603392965000613, 0.80935586405643256,
            -1.3492198981203987, -1.0297471540503629, 0.90476952056242588, 0.16671828435610897,
            0.028841166285653703, 0.55415122851815279,
        ];

        var scores = OncologyAnalyzer.CalculateCombinedZScores(Genes, Rows, Sets);

        Assert.Multiple(() =>
        {
            Assert.That(scores.Keys, Is.EquivalentTo(new[] { "up", "down" }));
            Assert.That(scores["up"], Is.EqualTo(expected).Within(Tolerance));
        });
    }

    // GSVA removes constant genes before the z-score method, so they do not count in sqrt(k).
    [Test]
    public void CombinedZScores_ConstantGene_IsLeftOut()
    {
        double[][] rows = [[1, 2, 3], [5, 5, 5]];
        var sets = new Dictionary<string, IReadOnlyCollection<string>> { ["s"] = ["A", "B"] };

        Assert.That(OncologyAnalyzer.CalculateCombinedZScores(["A", "B"], rows, sets)["s"],
            Is.EqualTo(new[] { -1.0, 0.0, 1.0 }).Within(Tolerance));
    }

    [Test]
    public void SsGseaScores_MatchGsva()
    {
        double[] up = [
            -1.0177699249207208, 1.3850797009180988, -0.10496509754289107, 1.6473997021964211,
            -2.4364434056419437, -2.3549273222091873, 2.6983652217117253, 2.5003448835796753,
            -0.99664111637645103, 0.8481180341105059,
        ];
        double[] down = [
            2.8006622922877185, -3.8611098956788688, 2.2824858829080323, 0.53052306769838786,
            0.75801034656065003, 0.18232685908056023, 1.6473997021964211, -2.9330021871894738,
            -1.307327550004902, 0.0031580419916679148,
        ];
        double[] normalizedUp = [
            -0.15277765378395217, 0.20791460017501365, -0.01575633248649564, 0.24729150978356509,
            -0.36573502318842188, -0.35349862705647339, 0.40505216113302178, 0.37532728724890108,
            -0.1496060039664403, 0.12731117339054221,
        ];

        var raw = OncologyAnalyzer.CalculateSsGseaScores(Genes, Rows, Sets, normalize: false);

        Assert.Multiple(() =>
        {
            Assert.That(raw["up"], Is.EqualTo(up).Within(Tolerance));
            Assert.That(raw["down"], Is.EqualTo(down).Within(Tolerance));
            Assert.That(OncologyAnalyzer.CalculateSsGseaScores(Genes, Rows, Sets)["up"], Is.EqualTo(normalizedUp).Within(Tolerance));
        });
    }

    [Test]
    public void SsGseaScores_SetOfAllGenes_HasNoScore()
    {
        var all = new Dictionary<string, IReadOnlyCollection<string>> { ["all"] = Genes };

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CalculateSsGseaScores(Genes, Rows, all, normalize: false)["all"], Is.All.NaN);
            Assert.Throws<InvalidOperationException>(() => OncologyAnalyzer.CalculateSsGseaScores(Genes, Rows, all));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateSsGseaScores(Genes, Rows, all, -1));
        });
    }

    [Test]
    public void Singscore_MatchesBioconductorPackage()
    {
        double[] up = [
            -0.16666666666666669, 0.05555555555555558, -0.05555555555555558, 0.12962962962962965,
            -0.27777777777777779, -0.20370370370370366, 0.20370370370370372, 0.12962962962962965,
            -0.12962962962962965, -0.018518518518518545,
        ];
        double[] upDispersion = [
            0, 7.4129999999999994, 2.9651999999999998, 1.4825999999999999, 1.4825999999999999,
            1.4825999999999999, 4.4478, 2.9651999999999998, 2.9651999999999998, 5.9303999999999997,
        ];
        double[] both = [
            -0.33333333333333331, 0.40740740740740744, -0.18518518518518523, 0.11111111111111105,
            -0.25925925925925919, -0.14814814814814808, 0.07407407407407407, 0.40740740740740744,
            0.03703703703703709, 0.074074074074074014,
        ];
        double[] bothDispersion = [
            1.4825999999999999, 5.1890999999999998, 2.2239, 1.4825999999999999, 1.4825999999999999,
            2.9651999999999998, 2.9651999999999998, 2.2239, 4.4478, 5.1890999999999998,
        ];
        double[] down = [
            -0.16666666666666663, 0.35185185185185186, -0.12962962962962965, -0.018518518518518601,
            0.018518518518518601, 0.05555555555555558, -0.12962962962962965, 0.27777777777777779,
            0.16666666666666674, 0.09259259259259256,
        ];
        double[] undirected = [
            0, 0.46666666666666667, 0.066666666666666652, 0.066666666666666652, 0.20000000000000001,
            0.26666666666666672, 0.33333333333333331, 0.46666666666666667, 0.53333333333333333,
            0.40000000000000002,
        ];

        Assert.Multiple(() =>
        {
            for (int i = 0; i < up.Length; i++)
            {
                var one = OncologyAnalyzer.CalculateSingscore(Sample(i), Up)!.Value;
                var two = OncologyAnalyzer.CalculateSingscore(Sample(i), Up, Down)!.Value;
                Assert.That(one.TotalScore, Is.EqualTo(up[i]).Within(Tolerance));
                Assert.That(one.TotalDispersion, Is.EqualTo(upDispersion[i]).Within(Tolerance));
                Assert.That(one.UpScore, Is.Null);
                Assert.That(two.TotalScore, Is.EqualTo(both[i]).Within(Tolerance));
                Assert.That(two.TotalDispersion, Is.EqualTo(bothDispersion[i]).Within(Tolerance));
                Assert.That(two.UpScore, Is.EqualTo(up[i]).Within(Tolerance));
                Assert.That(two.DownScore, Is.EqualTo(down[i]).Within(Tolerance));
                Assert.That(OncologyAnalyzer.CalculateSingscore(Sample(i), Up, knownDirection: false)!.Value.TotalScore,
                    Is.EqualTo(undirected[i]).Within(Tolerance));
                Assert.That(OncologyAnalyzer.CalculateSingscore(Sample(i), Up, centerScore: false)!.Value.TotalScore,
                    Is.EqualTo(up[i] + 0.5).Within(Tolerance));
            }
        });
    }

    [Test]
    public void Singscore_WithStableGenes_MatchesBioconductorPackage()
    {
        double[] up = [
            -0.083333333333333315, 0.16666666666666663, 0.33333333333333337, 0.5,
            -0.083333333333333315, 0, 0.33333333333333337, 0.25, 0.08333333333333337,
            0.16666666666666663,
        ];
        double[] both = [
            -0.24999999999999994, 0.24999999999999989, 0, 0.16666666666666663, -0.16666666666666669,
            0, 0.08333333333333337, 0.33333333333333326, 0, 0.083333333333333259,
        ];

        Assert.Multiple(() =>
        {
            for (int i = 0; i < up.Length; i++)
            {
                Assert.That(OncologyAnalyzer.CalculateSingscore(Sample(i), Up, stableGenes: Stable)!.Value.TotalScore,
                    Is.EqualTo(up[i]).Within(Tolerance));
                Assert.That(OncologyAnalyzer.CalculateSingscore(Sample(i), Up, Down, Stable)!.Value.TotalScore,
                    Is.EqualTo(both[i]).Within(Tolerance));
            }
        });
    }

    [Test]
    public void Singscore_MissingOrInvalidInput()
    {
        Dictionary<string, double> sample = Sample(0);

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CalculateSingscore(sample, ["UNKNOWN"]), Is.Null);
            Assert.That(OncologyAnalyzer.CalculateSingscore(sample, Up, ["UNKNOWN"]), Is.Null);
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateSingscore(sample, Up, stableGenes: ["UNKNOWN"]));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateSingscore(sample, Up, Down, knownDirection: false));
            Assert.Throws<ArgumentException>(
                () => OncologyAnalyzer.CalculateSingscore(new Dictionary<string, double> { ["G1"] = double.NaN }, Up));
        });
    }

    // Lee et al. 2008: ranking by t, ascending when the mean t is negative; the search stops at the first gene that does not help.
    [Test]
    public void ConditionResponsiveGenes_NegativeMeanT_SelectsMostNegativeGene()
    {
        bool[] isCase = [.. Enumerable.Range(0, 10).Select(i => i >= NormalSamples)];

        var corg = OncologyAnalyzer.IdentifyConditionResponsiveGenes(Genes, Rows, isCase, [.. Up, .. Down]);

        Assert.Multiple(() =>
        {
            Assert.That(corg.Genes, Is.EqualTo(new[] { "G5" }));
            Assert.That(corg.DiscriminativeScore, Is.EqualTo(-2.0633577580025304).Within(Tolerance));
            Assert.That(corg.Activity, Has.Count.EqualTo(10));
        });
    }

    // R t.test(var.equal = TRUE) on scale()d rows: t = 1.09, 2.08, 1.76, 0.94, 4.54; G11 and G4 give 5.0048, adding G7 lowers it.
    [Test]
    public void ConditionResponsiveGenes_PositiveMeanT_AddsGenesWhileScoreIncreases()
    {
        bool[] isCase = [.. Enumerable.Range(0, 10).Select(i => i >= NormalSamples)];

        var corg = OncologyAnalyzer.IdentifyConditionResponsiveGenes(Genes, Rows, isCase, ["G1", "G4", "G7", "G8", "G11"]);

        Assert.Multiple(() =>
        {
            Assert.That(corg.Genes, Is.EqualTo(new[] { "G11", "G4" }));
            Assert.That(corg.DiscriminativeScore, Is.EqualTo(5.0048228188464545).Within(Tolerance));
            Assert.That(corg.Activity[0], Is.EqualTo(-1.9587948925582022).Within(Tolerance));
            Assert.That(corg.Activity[9], Is.EqualTo(1.8050046920269729).Within(Tolerance));
        });
    }

    [Test]
    public void SignatureMethods_InvalidMatrix_Throw()
    {
        bool[] isCase = [true, false, false];
        double[][] rows = [[1, 2, 3]];

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.CalculateCombinedZScores(null!, Rows, Sets));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateCombinedZScores(["A", "B"], rows, Sets));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateCombinedZScores(["A", "A"], [[1, 2], [3, 4]], Sets));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateCombinedZScores(["A", "B"], [[1, 2], [3]], Sets));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateSsGseaScores(["A"], [[double.NaN]], Sets));
            Assert.Throws<ArgumentException>(
                () => OncologyAnalyzer.IdentifyConditionResponsiveGenes(["A"], rows, [true, true, true], ["A"]));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.IdentifyConditionResponsiveGenes(["A"], rows, isCase, ["B"]));
        });
    }

    #endregion
}
