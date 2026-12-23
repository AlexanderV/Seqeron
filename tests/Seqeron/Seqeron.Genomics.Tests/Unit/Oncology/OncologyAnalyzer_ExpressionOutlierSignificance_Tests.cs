// ONCO-EXPR-001 - mutually exclusive outlier pairs and permutation significance of the cancer outlier statistics
// Evidence: docs/Evidence/ONCO-EXPR-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-EXPR-001.md
// Expected values come from the original Bioconductor package copa 1.82.0, run by tools/review/oracles/B25/copa_pairs_oracle.R.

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
}
