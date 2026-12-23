// ONCO-EXPR-001 - mutually exclusive outlier pairs and permutation significance of the cancer outlier statistics
// Evidence: docs/Evidence/ONCO-EXPR-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-EXPR-001.md
// Expected values come from the original Bioconductor packages copa 1.82.0 (pairs, permuted labels) and qvalue 2.46.0 (p-values)
// and from the equations of the papers in R; run by tools/review/oracles/B25/copa_pairs_oracle.R, outlier_permutation_oracle.R.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ExpressionOutlierSignificance_Tests
{
    // Oracle matrix: genes G1-G12; samples 1-5 normal, 6-14 cancer. G9 has a MAD of 0, G10 an outlier in a normal sample.
    private static readonly double[][] Matrix =
    [
        [6, 6, 6, 6.9, 3.9, 16.1, 10.8, 17.9, 4.5, 5.4, 7.1, 6.2, 6.4, 5.9],
        [6.5, 5.7, 6.1, 6.8, 6.7, 4.7, 6, 5.8, 14.2, 18.3, 16.4, 15.1, 6.2, 5.9],
        [5.4, 5.2, 6.2, 7.6, 6, 6, 5.5, 8.5, 13.3, 5.8, 4.8, 5.8, 5.8, 6.2],
        [6.9, 4.6, 5.3, 5.6, 5.6, 4.7, 4.9, 6.3, 5.5, 5.2, 7.1, 6.2, 14.3, 12.3],
        [5.9, 4.9, 6.1, 6.5, 6, 17.9, 8.5, 6.2, 5.9, 6.1, 7.3, 5.7, 5.9, 16.6],
        [5.4, 6.5, 6.2, 5.8, 6.4, 6.8, 18.5, 6.7, 5.8, 5.3, 6, 7.8, 4.3, 6.5],
        [7.1, 6.9, 8, 6, 6.6, 6.1, 6.6, 7.3, 6.2, 6.4, 15.1, 11.5, 10.2, 17.8],
        [5.2, 6.3, 7.9, 5, 5.2, 6.4, 7.3, 3.6, 4.9, 15.7, 7, 5, 5.5, 5.4],
        [5, 5, 5, 5, 5, 5, 5, 5, 5.2, 5, 5, 4.9, 5, 5],
        [7.1, 22.4, 7.6, 6.7, 6.5, 5, 6.2, 6.2, 6.1, 14.3, 5.9, 5.5, 5.9, 6.3],
        [8.3, 7.4, 6.4, 3.8, 6, 6.9, 5, 4.9, 5.4, 7, 6, 5.8, 5, 5.9],
        [5.8, 7.3, 7.6, 5.2, 6.3, 5.5, 5.2, 6.5, 5.2, 5.7, 5.6, 5.6, 7.8, 6.2],
    ];

    private static readonly string[] Genes = [.. Enumerable.Range(1, 12).Select(i => $"G{i}")];
    private static readonly bool[] IsCancer = [.. Enumerable.Range(0, 14).Select(i => i >= 5)];
    private static readonly OncologyAnalyzer.CopaPairOptions Half = new() { GenePercentile = 0.5 };

    private static readonly OncologyAnalyzer.CopaPairOptions Relaxed =
        new() { GenePercentile = 0.5, MaximumOverlap = 1, MaximumNormalOutliers = 1 };

    #region Mutually exclusive outlier pairs (copa)

    [Test]
    public void OutlierPairs_MatchCopa()
    {
        (string, string, int)[] expected =
        [
            ("G5", "G2", 7), ("G2", "G1", 6), ("G4", "G2", 6), ("G5", "G3", 5),
            ("G7", "G1", 4), ("G4", "G1", 4), ("G7", "G3", 4), ("G4", "G3", 4),
        ];
        double[] difference =
        [
            16.72737083501957, 15.648185619857008, 12.776782100942359, 5.3959260758127732,
            7.8082224391172907, 5.762078202385772, 3.4914815784670807, 1.4453373417355617,
        ];

        var pairs = OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(Genes, Matrix, IsCancer, Half);

        Assert.Multiple(() =>
        {
            Assert.That(pairs.Select(p => (p.Gene1, p.Gene2, p.OutlierCount)), Is.EqualTo(expected));
            Assert.That(pairs.Select(p => p.UpperQuartileDifference), Is.EqualTo(difference).Within(1e-12));
        });
    }

    [Test]
    public void OutlierPairs_WithOverlapAndNormalOutlier_MatchCopa()
    {
        (string, string, int)[] expected =
        [
            ("G5", "G2", 7), ("G2", "G1", 6), ("G7", "G2", 6), ("G4", "G2", 6), ("G3", "G2", 6),
            ("G5", "G1", 5), ("G7", "G5", 5), ("G5", "G4", 5), ("G5", "G3", 5), ("G7", "G1", 4),
            ("G4", "G1", 4), ("G7", "G4", 4), ("G3", "G1", 4), ("G7", "G3", 4), ("G4", "G3", 4),
        ];

        var pairs = OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(Genes, Matrix, IsCancer, Relaxed);

        Assert.That(pairs.Select(p => (p.Gene1, p.Gene2, p.OutlierCount)), Is.EqualTo(expected));
    }

    // set.seed(1); copaPerm(X, fit, outlier.num = 5, gene.pairs = 3, B = 20, pval = TRUE); the package prints 35 % and 75 %.
    [Test]
    public void OutlierPairSignificance_MatchesCopaPerm()
    {
        var permutations = OncologyAnalyzer.CreateClassPermutations(IsCancer, 20, seed: 1);

        var strict = OncologyAnalyzer.AssessMutuallyExclusiveOutlierPairs(Genes, Matrix, IsCancer, 5, 3, permutations, Half);
        var relaxed = OncologyAnalyzer.AssessMutuallyExclusiveOutlierPairs(Genes, Matrix, IsCancer, 5, 3, permutations, Relaxed);

        Assert.Multiple(() =>
        {
            Assert.That(strict.PairCounts, Is.EqualTo(new[] { 3, 0, 3, 0, 0, 0, 1, 0, 1, 0, 0, 2, 0, 2, 4, 3, 1, 1, 0, 0 }));
            Assert.That(strict.PValue, Is.EqualTo(0.2).Within(1e-12));
            Assert.That(strict.FalseDiscoveryRate, Is.EqualTo(0.35).Within(1e-12));
            Assert.That(relaxed.PairCounts, Is.EqualTo(new[] { 4, 0, 4, 0, 1, 0, 3, 1, 2, 0, 1, 5, 1, 4, 8, 7, 2, 1, 1, 0 }));
            Assert.That(relaxed.PValue, Is.EqualTo(0.35).Within(1e-12));
            Assert.That(relaxed.FalseDiscoveryRate, Is.EqualTo(0.75).Within(1e-12));
        });
    }

    // do.copaFilter keeps G2 (4 outliers) and G5 (3) at 0.9, and G2 alone at the default 0.95.
    [Test]
    public void OutlierPairs_TopPercentileFilter()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(Genes, Matrix, IsCancer), Is.Empty);
            Assert.That(
                OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(Genes, Matrix, IsCancer, new() { GenePercentile = 0.9 })
                    .Select(p => (p.Gene1, p.Gene2, p.OutlierCount)),
                Is.EqualTo(new[] { ("G5", "G2", 7) }));
        });
    }

    [Test]
    public void OutlierPairs_InvalidArguments_Throw()
    {
        double[][] quiet = [[1, 2, 3, 4], [4, 3, 2, 1]];
        double[][] normalOutliers = [[99, 1, 2, 3, 2, 1], [99, 3, 2, 1, 2, 3]];
        string[] two = ["A", "B"];
        bool[] classes = [false, false, true, true];

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(two, quiet, classes));
            Assert.Throws<ArgumentException>(
                () => OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(two, normalOutliers, [false, false, false, true, true, true]));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(two, quiet, new bool[4]));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(Genes, Matrix, classes));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(Genes, Matrix, null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(
                Genes, Matrix, IsCancer, new() { GenePercentile = 1.5 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(
                Genes, Matrix, IsCancer, new() { OutlierCutoff = double.NaN }));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.FindMutuallyExclusiveOutlierPairs(
                Genes, Matrix, IsCancer, new() { MaximumOverlap = -1 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.AssessMutuallyExclusiveOutlierPairs(Genes, Matrix, IsCancer, 5, 0, [IsCancer], Half));
            Assert.Throws<ArgumentException>(
                () => OncologyAnalyzer.AssessMutuallyExclusiveOutlierPairs(Genes, Matrix, IsCancer, 5, 1, [], Half));
            Assert.Throws<ArgumentException>(
                () => OncologyAnalyzer.AssessMutuallyExclusiveOutlierPairs(Genes, Matrix, IsCancer, 5, 1, [new bool[14]], Half));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CreateClassPermutations(IsCancer, 0, 1));
        });
    }

    #endregion

    #region Zero MAD

    // G9 = {5 x 12, 5.2, 4.9}: copa scales by 0.001, so 5.2 becomes 200 and 4.9 becomes -100.
    [Test]
    public void ZeroMadReplacement_MatchesCopaScaling()
    {
        double[] normal = Matrix[8][..5];
        double[] cancer = Matrix[8][5..];
        const double Mad = OncologyAnalyzer.CopaZeroMadReplacement;

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CalculateCopaScore(normal, cancer), Is.NaN);
            Assert.That(OncologyAnalyzer.CalculateCopaScore(normal, cancer, 0.9, Mad), Is.EqualTo(40).Within(1e-9));
            Assert.That(OncologyAnalyzer.CalculateOutlierSum(normal, cancer, zeroMadReplacement: Mad), Is.EqualTo(200).Within(1e-9));
            Assert.That(
                OncologyAnalyzer.CalculateOutlierSum(normal, cancer, OncologyAnalyzer.ExpressionDirection.Under, Mad),
                Is.EqualTo(-100).Within(1e-9));
            Assert.That(OncologyAnalyzer.CalculateTwoSidedOutlierSum(normal, cancer, Mad), Is.EqualTo(200).Within(1e-9));
            Assert.That(
                OncologyAnalyzer.CalculateCopaScore(Matrix[0][..5], Matrix[0][5..], 0.9, Mad),
                Is.EqualTo(OncologyAnalyzer.CalculateCopaScore(Matrix[0][..5], Matrix[0][5..])));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateCopaScore(normal, cancer, 0.9, -1));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CalculateOutlierSum(normal, cancer, zeroMadReplacement: double.NaN));
        });
    }

    #endregion

    #region Permutation significance

    // Matrix without G9; 50 permutations of set.seed(3). p-values as counts of 50 and of 550 = 11 x 50 permuted statistics.
    [TestCase(CancerOutlierStatistic.Copa, ExpressionDirection.Over,
        new[] { 9.3169656909, 14.0698772427, 6.8605345821, 6.84126341755, 24.1917352399, 4.91029272899, 6.85600019044, 3.40136054422, 2.78227438284, 0.688690564939, 1.23861030377 },
        new[] { 22, 21, 20, 15, 18, 17, 16, 28, 45, 45, 38 },
        new[] { 121, 64, 164, 195, 18, 237, 180, 322, 349, 534, 447 },
        new[] { 0.65, 0.64, 0.65, 0.65, 0.36, 0.677142857143, 0.65, 0.775555555556, 0.775555555556, 0.970909090909, 0.894 })]
    [TestCase(CancerOutlierStatistic.Copa, ExpressionDirection.Under,
        new[] { -0.791402491119, -1.03871576959, -1.04064288605, -0.71303308859, -0.539592607581, -1.61877782274, -0.65068520326, -0.780482164537, -1.43329286389, -0.688690564939, -0.674490759477 },
        new[] { 39, 28, 41, 37, 44, 20, 32, 20, 18, 44, 34 },
        new[] { 276, 165, 157, 363, 466, 20, 441, 300, 77, 390, 427 },
        new[] { 0.847272727273, 0.825, 0.825, 0.847272727273, 0.847272727273, 0.4, 0.847272727273, 0.847272727273, 0.77, 0.847272727273, 0.847272727273 })]
    [TestCase(CancerOutlierStatistic.OutlierSum, ExpressionDirection.Over,
        new[] { 23.8320068348, 0.0, 19.2711645565, 14.8387967085, 55.5330725302, 18.4810468097, 14.9975004166, 9.87647183519, 13.5741265345, 0.0, 2.51401101259 },
        new[] { 11, 50, 20, 15, 8, 17, 16, 34, 45, 50, 30 },
        new[] { 86, 550, 122, 199, 8, 139, 173, 257, 211, 550, 377 },
        new[] { 0.602857142857, 1.0, 0.602857142857, 0.602857142857, 0.16, 0.602857142857, 0.602857142857, 0.6425, 0.602857142857, 1.0, 0.837777777778 })]
    [TestCase(CancerOutlierStatistic.OutlierSum, ExpressionDirection.Under,
        new[] { -1.43891362022, 0.0, -2.11982810121, 0.0, 0.0, -2.69796303791, 0.0, 0.0, 0.0, 0.0, 0.0 },
        new[] { 47, 50, 29, 50, 50, 30, 50, 50, 50, 50, 50 },
        new[] { 106, 550, 74, 550, 550, 45, 550, 550, 550, 550, 550 },
        new[] { 0.706666666667, 1.0, 0.706666666667, 1.0, 1.0, 0.706666666667, 1.0, 1.0, 1.0, 1.0, 1.0 })]
    [TestCase(CancerOutlierStatistic.OutlierRobustT, ExpressionDirection.Over,
        new[] { 35.625, 95, 28, 19.1578947368, 65.75, 30.8888888889, 27.0, 14.0, 24, 0.0, 0.0 },
        new[] { 10, 1, 19, 16, 17, 8, 14, 23, 37, 50, 50 },
        new[] { 121, 5, 179, 260, 25, 150, 190, 304, 220, 550, 550 },
        new[] { 0.628571428571, 0.1, 0.628571428571, 0.65, 0.25, 0.628571428571, 0.628571428571, 0.675555555556, 0.628571428571, 1.0, 1.0 })]
    [TestCase(CancerOutlierStatistic.OutlierRobustT, ExpressionDirection.Under,
        new[] { -2.75, -4.5, 0.0, -1.68421052632, -0.75, -4.22222222222, 0.0, -2.13333333333, -12.3333333333, 0.0, 0.0 },
        new[] { 27, 3, 50, 9, 18, 19, 50, 18, 1, 50, 50 },
        new[] { 161, 80, 550, 213, 224, 82, 550, 197, 9, 550, 550 },
        new[] { 0.64, 0.546666666667, 1.0, 0.64, 0.64, 0.546666666667, 1.0, 0.64, 0.18, 1.0, 1.0 })]
    [TestCase(CancerOutlierStatistic.MaximumOrderedSubsetT, ExpressionDirection.Over,
        new[] { 16.6439174229, 38.1065010193, 21.0490794054, 8.78723908237, 36.6518919848, 28.3562072091, 10.7981092031, 13.3121205543, 24.5951855454, -1.53724207027, 1.27685123046 },
        new[] { 22, 2, 15, 36, 38, 14, 34, 15, 36, 47, 41 },
        new[] { 218, 59, 166, 355, 69, 99, 321, 274, 122, 526, 468 },
        new[] { 0.726666666667, 0.61, 0.664, 0.788888888889, 0.61, 0.61, 0.788888888889, 0.782857142857, 0.61, 0.956363636364, 0.936 })]
    [TestCase(CancerOutlierStatistic.MaximumOrderedSubsetT, ExpressionDirection.Under,
        new[] { -0.368595747408, 2.59320881276, 1.38430899228, -1.11088859396, -1.5539619019, 2.27979034078, -1.0525591808, -0.077116568471, 7.49269669277, 1.60191555376, 2.16020733574 },
        new[] { 48, 6, 16, 41, 41, 15, 34, 33, 1, 10, 9 },
        new[] { 362, 86, 202, 444, 491, 100, 435, 345, 18, 177, 110 },
        new[] { 0.888, 0.55, 0.673333333333, 0.888, 0.892727272727, 0.55, 0.888, 0.888, 0.36, 0.673333333333, 0.55 })]
    public void OutlierSignificance_MatchesReference(
        CancerOutlierStatistic statistic, ExpressionDirection direction,
        double[] statistics, int[] geneCounts, int[] pooledCounts, double[] falseDiscoveryRates)
    {
        string[] genes = [.. Genes.Where(g => g != "G9")];
        double[][] matrix = [.. Matrix.Where((_, i) => i != 8)];

        var result = CalculateOutlierSignificance(
            genes, matrix, IsCancer, statistic, CreateClassPermutations(IsCancer, 50, seed: 3), direction);

        Assert.Multiple(() =>
        {
            Assert.That(result.Select(r => r.Gene), Is.EqualTo(genes));
            Assert.That(result.Select(r => r.Statistic), Is.EqualTo(statistics).Within(1e-9));
            Assert.That(result.Select(r => r.PValue * 50), Is.EqualTo(geneCounts).Within(1e-9));
            Assert.That(result.Select(r => r.PooledPValue * 550), Is.EqualTo(pooledCounts).Within(1e-9));
            Assert.That(result.Select(r => r.FalseDiscoveryRate), Is.EqualTo(falseDiscoveryRates).Within(1e-9));
        });
    }

    // The gene with a MAD of 0 has no value and does not change the pooled results of the others; with 0.001 it has one.
    [Test]
    public void OutlierSignificance_ZeroMad_IsNaNUnlessReplaced()
    {
        var permutations = CreateClassPermutations(IsCancer, 50, seed: 3);

        var all = CalculateOutlierSignificance(Genes, Matrix, IsCancer, CancerOutlierStatistic.Copa, permutations);
        var without = CalculateOutlierSignificance(
            [.. Genes.Where(g => g != "G9")], [.. Matrix.Where((_, i) => i != 8)], IsCancer, CancerOutlierStatistic.Copa, permutations);
        var replaced = CalculateOutlierSignificance(
            Genes, Matrix, IsCancer, CancerOutlierStatistic.Copa, permutations, zeroMadReplacement: CopaZeroMadReplacement);

        Assert.Multiple(() =>
        {
            Assert.That(all[8], Is.EqualTo(new OutlierSignificance("G9", double.NaN, double.NaN, double.NaN, double.NaN)));
            Assert.That(all.Where(r => r.Gene != "G9"), Is.EqualTo(without));
            Assert.That(replaced[8].Statistic, Is.EqualTo(40).Within(1e-9));
            Assert.That(replaced[8].PValue, Is.InRange(1 / 50.0, 1));
        });
    }

    [Test]
    public void OutlierSignificance_InvalidArguments_Throw()
    {
        const CancerOutlierStatistic Copa = CancerOutlierStatistic.Copa;
        bool[][] one = [IsCancer];

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => CalculateOutlierSignificance(Genes, Matrix, null!, Copa, one));
            Assert.Throws<ArgumentNullException>(() => CalculateOutlierSignificance(Genes, Matrix, IsCancer, Copa, null!));
            Assert.Throws<ArgumentException>(() => CalculateOutlierSignificance(Genes, Matrix, IsCancer, Copa, []));
            Assert.Throws<ArgumentException>(() => CalculateOutlierSignificance(Genes, Matrix, new bool[14], Copa, one));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => CalculateOutlierSignificance(Genes, Matrix, IsCancer, (CancerOutlierStatistic)9, one));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => CalculateOutlierSignificance(Genes, Matrix, IsCancer, Copa, one, copaPercentile: 2));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => CalculateOutlierSignificance(Genes, Matrix, IsCancer, Copa, one, zeroMadReplacement: -1));
        });
    }

    #endregion
}
