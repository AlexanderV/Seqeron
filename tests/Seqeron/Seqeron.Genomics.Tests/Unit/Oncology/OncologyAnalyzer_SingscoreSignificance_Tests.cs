// ONCO-EXPR-001 — singscore permutation test.
// Evidence: docs/Evidence/ONCO-EXPR-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-EXPR-001.md
// Sources: Foroutan et al. (2018) BMC Bioinformatics 19:404; Bioconductor singscore generateNull() / getPvals().
// Expected values: output of the original functions for these gene sets (tools/review/oracles/B25/expr_singscore_permutation_oracle.R).

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_SingscoreSignificance_Tests
{
    private static readonly double[][] Expression =
    [
        [1.17, 5.3, 1.87, 0.27, 0.21, 0.24, 0.15, 0.02, 0.51, 0.84, 2.68, 0.29],
        [0.4, 0.43, 0.34, 1.05, 0.06, 0.13, 1.84, 1.01, 0.24, 1.25, 5.54, 0.17]
    ];

    private static readonly string[] Genes = Enumerable.Range(1, 12).Select(i => $"g{i}").ToArray();
    private static readonly string[] Up = Genes[..3], Down = Genes[3..8], Stable = Genes[3..];

    // Drawn by generateNull() with seed 4: three genes for the up set, then five for the down set.
    private static readonly RandomSignature[] Pairs = new[]
    {
        "g11 g9 g3 g7 g6 g2 g4 g8", "g10 g11 g1 g2 g4 g7 g12 g9", "g9 g4 g6 g5 g2 g7 g12 g1", "g1 g10 g3 g9 g2 g6 g11 g5",
        "g10 g8 g1 g6 g2 g9 g11 g4", "g10 g5 g1 g8 g9 g12 g3 g7", "g1 g7 g10 g4 g8 g5 g12 g3", "g12 g5 g3 g11 g1 g2 g4 g6"
    }.Select(line => line.Split(' ')).Select(g => new RandomSignature(g[..3], g[3..])).ToArray();

    private static readonly RandomSignature[] Singles = Array.ConvertAll(Pairs, p => p with { Down = null });

    private static Dictionary<string, double> Sample(int i) => Genes.Zip(Expression[i]).ToDictionary(g => g.First, g => g.Second);

    [TestCase(0, 0.42592592592592604, 0, 0.125, new[]
    {
        0.31481481481481488, 0.31481481481481488, -0.12962962962962965, 0.27777777777777779,
        -0.05555555555555558, 0.018518518518518601, -0.018518518518518545, -0.018518518518518545
    })]
    [TestCase(1, -0.05555555555555558, 5, 0.625, new[]
    {
        0.05555555555555558, 0.31481481481481488, -0.16666666666666669, 0.05555555555555558,
        0.16666666666666663, -0.09259259259259256, 0.27777777777777779, -0.3888888888888889
    })]
    public void TestSingscore_UpSet_EqualsPackage(int sample, double score, int exceeding, double p, double[] nullScores)
        => AssertTest(TestSingscore(Sample(sample), Singles, Up), score, exceeding, p, nullScores);

    [TestCase(0, 0.92592592592592604, 0, 0.125, new[]
    {
        0.55767195767195776, 0.32910052910052912, -0.11534391534391542, 0.14920634920634912,
        -0.2412698412698413, 0.20423280423280432, 0.19576719576719576, -0.26137566137566132
    })]
    [TestCase(1, -0.012698412698412764, 4, 0.5, new[]
    {
        -0.07301587301587309, 0.27195767195767206, -0.038095238095238126, 0.2412698412698413,
        0.12380952380952381, -0.049735449735449744, 0.46349206349206351, -0.48888888888888887
    })]
    public void TestSingscore_UpAndDownSet_EqualsPackage(int sample, double score, int exceeding, double p, double[] nullScores)
        => AssertTest(TestSingscore(Sample(sample), Pairs, Up, Down), score, exceeding, p, nullScores);

    [Test]
    public void TestSingscore_StableGenes_EqualsPackage()
        => AssertTest(TestSingscore(Sample(1), Pairs, Up, Down, Stable), 0.06, 4, 0.5,
            [0.08, 0.18, -0.04, 0.14666666666666661, 0.046666666666666634, -0.066666666666666652, 0.26666666666666661, -0.24]);

    [Test]
    public void TestSingscore_UndirectedSet_NullIsUndirectedToo()
        // simpleScore(knownDirection = FALSE) on the same sets. generateNull itself scores them as directed sets and gives p = 0.625.
        => AssertTest(TestSingscore(Sample(1), Singles, Up, knownDirection: false), 0, 8, 1,
            [0.46666666666666667, 0.4, 0.46666666666666667, 0.2, 0.13333333333333336, 0.46666666666666667, 0.33333333333333331, 0.6]);

    private static void AssertTest(SingscoreTest? test, double score, int exceeding, double p, double[] nullScores)
        => Assert.Multiple(() =>
        {
            Assert.That(test!.Score.TotalScore, Is.EqualTo(score).Within(1e-15));
            Assert.That(test.NullScores, Is.EqualTo(nullScores).Within(1e-15));
            Assert.That(test.ExceedingCount, Is.EqualTo(exceeding));
            Assert.That(test.PValue, Is.EqualTo(p));
        });

    [Test]
    public void TestSingscore_CenterScore_SamePValue()
        => Assert.That(TestSingscore(Sample(1), Pairs, Up, Down, centerScore: false)!.PValue, Is.EqualTo(0.5));

    [Test]
    public void TestSingscore_EqualScore_IsNotHigher()
    {
        // The same genes in every order: rounding of the sum must not count as a higher score.
        var orders = (from a in Up from b in Up from c in Up where a != b && b != c && a != c select new RandomSignature([a, b, c], null)).ToArray();
        foreach (int i in new[] { 0, 1 })
        {
            Assert.That(TestSingscore(Sample(i), orders, Up, stableGenes: Stable)!.ExceedingCount, Is.Zero);
        }
    }

    [Test]
    public void TestSingscore_UnmeasuredGenes_AreIgnored()
    {
        var test = TestSingscore(Sample(1), CreateRandomSignatures(Genes, [.. Up, "absent"], Down, 20), [.. Up, "absent"], Down);
        Assert.Multiple(() =>
        {
            Assert.That(test!.NullScores, Has.Count.EqualTo(20));
            Assert.That(TestSingscore(Sample(0), Singles, ["absent"]), Is.Null);
            Assert.That(TestSingscore(Sample(0), Pairs, Up, ["absent"]), Is.Null);
        });
    }

    [Test]
    public void CreateRandomSignatures_EqualsRSample()
    {
        // R 4.3.3: set.seed(5); for (i in 1:3) sample(letters[1:8], 5)
        var drawn = CreateRandomSignatures(["a", "b", "c", "d", "e", "f", "g", "h"], ["a", "b", "absent"], ["c", "d", "e"], count: 3, seed: 5);
        Assert.That(drawn.Select(s => $"{string.Join(' ', s.Up)} | {string.Join(' ', s.Down!)}"),
            Is.EqualTo(new[] { "b c | a g f", "a e | f c g", "f b | e d h" }));
    }

    [Test]
    public void CreateRandomSignatures_WithoutDownSet_DefaultCount()
    {
        var drawn = CreateRandomSignatures(Genes, Up);
        Assert.Multiple(() =>
        {
            Assert.That(drawn, Has.Count.EqualTo(1000));
            Assert.That(drawn.All(s => s.Up.Distinct().Count() == 3 && s.Down is null), Is.True);
        });
    }

    [Test]
    public void SingscoreSignificance_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => CreateRandomSignatures(null!, Up));
            Assert.Throws<ArgumentNullException>(() => CreateRandomSignatures(Genes, null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => CreateRandomSignatures(Genes, Up, count: 0));
            Assert.Throws<ArgumentException>(() => CreateRandomSignatures([.. Genes, "g1"], Up));
            Assert.Throws<ArgumentException>(() => CreateRandomSignatures(Genes, ["absent"]));
            Assert.Throws<ArgumentException>(() => CreateRandomSignatures(Genes, Up, ["absent"]));
            Assert.Throws<ArgumentException>(() => CreateRandomSignatures(Genes, Genes, Up), "15 of 12 genes");
            Assert.Throws<ArgumentNullException>(() => TestSingscore(null!, Singles, Up));
            Assert.Throws<ArgumentNullException>(() => TestSingscore(Sample(0), null!, Up));
            Assert.Throws<ArgumentNullException>(() => TestSingscore(Sample(0), Singles, null!));
            Assert.Throws<ArgumentException>(() => TestSingscore(Sample(0), [], Up));
            Assert.Throws<ArgumentException>(() => TestSingscore(Sample(0), Singles, Up[..2]), "other size");
            Assert.Throws<ArgumentException>(() => TestSingscore(Sample(0), Singles, Up, Down), "random sets without a down set");
            Assert.Throws<ArgumentException>(() => TestSingscore(Sample(0), Pairs, Up, Down, knownDirection: false));
        });
    }
}
