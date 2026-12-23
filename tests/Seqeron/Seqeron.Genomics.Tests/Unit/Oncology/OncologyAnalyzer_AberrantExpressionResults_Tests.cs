// ONCO-EXPR-001 - expressed genes, FDR within genes of interest and list of aberrant events (OUTRIDER, Brechtmann et al. 2018)
// Evidence: docs/Evidence/ONCO-EXPR-001-Evidence.md; TestSpec: tests/TestSpecs/ONCO-EXPR-001.md
// Expected values: the original package OUTRIDER 1.32.0 (tools/review/oracles/B25/outrider_results_oracle.R).

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_AberrantExpressionResults_Tests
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

    private static AberrantExpressionResult Detect() =>
        DetectAberrantExpression(Genes, Counts, new() { Control = ConfounderControl.PrincipalComponents, EncodingDimension = 2 });

    // Gene lengths 300, 1700, 3100, 1300, ...; the cutoff is high because 16 genes share all reads.
    [TestCase(0.05, new[] { "G2", "G10", "G13" })]
    [TestCase(0.5, new[] { "G2", "G3", "G4", "G8", "G9", "G10", "G13", "G15" })]
    public void SelectExpressedGenes_MatchesOutrider(double sampleShare, string[] notExpressed)
    {
        int[] lengths = [.. Enumerable.Range(0, 16).Select(j => 300 + (200 * (7 * j % 16)))];

        IReadOnlyList<bool> expressed = SelectExpressedGenes(Genes, Counts, lengths, 8000, sampleShare);

        Assert.That(Genes.Where((_, j) => !expressed[j]), Is.EqualTo(notExpressed));
    }

    // Fewer than one read per 100 samples: never expressed, whatever the cutoff.
    [Test]
    public void SelectExpressedGenes_GeneWithoutReads_IsNotExpressed()
    {
        Assert.That(SelectExpressedGenes(["A", "B"], [[0, 0, 0], [5, 6, 7]], [1000, 1000], 0, 1), Is.EqualTo(new[] { false, true }));
    }

    // Every third gene is of interest; sample 2 has no genes of interest.
    [Test]
    public void AdjustWithinGenesOfInterest_MatchesOutrider()
    {
        double[] expected = [1, 0.3088787411, 1, 0.6609697064, 1, 0.6609697064];
        string[] interest = [.. Genes.Where((_, j) => j % 3 == 0), "not in the table"];
        IReadOnlyCollection<string>?[] ofSample = [.. Enumerable.Range(0, 12).Select(i => i == 1 ? null : interest)];

        IReadOnlyList<double[]> adjusted = AdjustWithinGenesOfInterest(Detect(), ofSample);

        Assert.Multiple(() =>
        {
            Assert.That(adjusted.Where((_, j) => j % 3 == 0).Select(row => row[4]), Is.EqualTo(expected).Within(1e-5));
            Assert.That(adjusted.Where((_, j) => j % 3 != 0).Select(row => row[4]), Is.All.NaN);
            Assert.That(adjusted.Select(row => row[1]), Is.All.NaN);
        });
    }

    // Events with |z| >= 2, whatever their FDR.
    [Test]
    public void FindAberrantEvents_MatchesOutrider()
    {
        (string Gene, int Sample, double P, double Adjusted, double Z, double FoldChange, double Count, double Normalized)[] expected =
        [
            ("G4", 4, 0.02101215926, 0.5682913282, 2.320166637, 0.8666212477, 391, 46.23892482),
            ("G11", 4, 0.01498573788, 0.5682913282, 2.218665337, 0.9246380326, 688, 979.0014733),
            ("G10", 7, 0.4264460783, 1, -2.074116684, -1.371880828, 0, 0),
            ("G1", 8, 0.02002619001, 1, 2.176402813, 0.4560886182, 536, 722.9848714),
            ("G8", 10, 0.02088134034, 1, -2.546917956, -1.664115622, 3, 4.016512022),
        ];

        var events = FindAberrantEvents(Detect(), maximumFalseDiscoveryRate: 1, minimumAbsoluteZScore: 2)
            .OrderBy(e => e.Sample).ThenBy(e => e.Gene).ToArray();
        var ordered = expected.OrderBy(e => e.Sample).ThenBy(e => e.Gene).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(events.Select(e => (e.Gene, e.Sample, e.Count)), Is.EqualTo(ordered.Select(e => (e.Gene, e.Sample, e.Count))));
            // The package's fit stops a little before the maximum of the likelihood (relative difference of p up to 6e-6).
            Assert.That(events.Select(e => e.PValue), Is.EqualTo(ordered.Select(e => e.P)).Within(5e-6));
            Assert.That(events.Select(e => e.AdjustedPValue), Is.EqualTo(ordered.Select(e => e.Adjusted)).Within(1e-5));
            Assert.That(events.Select(e => e.ZScore), Is.EqualTo(ordered.Select(e => e.Z)).Within(1e-8));
            Assert.That(events.Select(e => e.Log2FoldChange), Is.EqualTo(ordered.Select(e => e.FoldChange)).Within(1e-8));
            Assert.That(events.Select(e => e.NormalizedCount), Is.EqualTo(ordered.Select(e => e.Normalized)).Within(1e-6));
        });
    }

    [Test]
    public void FindAberrantEvents_UsesTheCutoffAndTheGivenAdjustedPValues_MostSignificantFirst()
    {
        AberrantExpressionResult result = Detect();
        double[][] adjusted = [.. Counts.Select(row => row.Select(_ => double.NaN).ToArray())];
        (adjusted[2][3], adjusted[5][6], adjusted[7][1]) = (0.05, 0.01, 0.051);

        Assert.Multiple(() =>
        {
            Assert.That(FindAberrantEvents(result), Is.Empty);
            Assert.That(
                FindAberrantEvents(result, adjustedPValues: adjusted).Select(e => (e.Gene, e.Sample)),
                Is.EqualTo(new[] { ("G6", 6), ("G3", 3) }));
        });
    }

    [Test]
    public void InvalidArguments_Throw()
    {
        AberrantExpressionResult result = Detect();
        int[] lengths = [.. Enumerable.Repeat(1000, 16)];

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => SelectExpressedGenes(Genes, Counts, null!));
            Assert.Throws<ArgumentException>(() => SelectExpressedGenes(Genes, Counts, [1000]));
            Assert.Throws<ArgumentException>(() => SelectExpressedGenes(Genes, Counts, [.. lengths.Skip(1), 0]));
            Assert.Throws<ArgumentOutOfRangeException>(() => SelectExpressedGenes(Genes, Counts, lengths, -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => SelectExpressedGenes(Genes, Counts, lengths, 1, 1.1));
            Assert.Throws<ArgumentNullException>(() => AdjustWithinGenesOfInterest(null!, []));
            Assert.Throws<ArgumentNullException>(() => AdjustWithinGenesOfInterest(result, null!));
            Assert.Throws<ArgumentException>(() => AdjustWithinGenesOfInterest(result, [Genes]));
            Assert.Throws<ArgumentNullException>(() => FindAberrantEvents(null!));
            Assert.Throws<ArgumentException>(() => FindAberrantEvents(result, adjustedPValues: [[1.0]]));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindAberrantEvents(result, 1.5));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindAberrantEvents(result, 0.05, -1));
        });
    }
}
