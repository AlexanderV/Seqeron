using System.Text.Json;
using ModelContextProtocol;
using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;
using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// Tests for the count-model, normalisation-factor and gene-set-enrichment tools. The model itself is compared with DESeq2, PyDESeq2
/// and edgeR in the unit tests of TranscriptomeAnalyzer; here the tools must give the results of the canonical methods.
/// </summary>
[TestFixture]
public class CountModelToolsTests
{
    private static readonly string[] Batches = "x x x x y y y y".Split(' ');
    private static readonly string[] Conditions = "a a b b a a b b".Split(' ');

    /// <summary>60 genes in 8 samples; every tenth gene is four times higher in condition b.</summary>
    private static readonly List<GeneCountsInputDto> Genes = CreateGenes();

    private static readonly CountModelDesignDto Design = new(
        [new("batch", Batches), new("condition", Conditions, "a")]);

    private static List<GeneCountsInputDto> CreateGenes()
    {
        var random = new Random(7);
        return Enumerable.Range(0, 60).Select(g => new GeneCountsInputDto($"g{g}", Enumerable.Range(0, 8).Select(j =>
        {
            double mean = 40 + 25 * g * (Batches[j] == "y" ? 1.3 : 1) * (g % 10 == 0 && Conditions[j] == "b" ? 4 : 1);
            return Math.Round(mean * (0.7 + 0.6 * random.NextDouble()));
        }).ToList())).ToList();
    }

    private static CountModel Model(CountModelDesign design) => FitCountModel(Genes.Select(g => (g.GeneId, g.Counts)), design);

    private static CountModel Model() => Model(CountModelDesign.Create(
        CountModelVariable.Factor("batch", Batches), CountModelVariable.Factor("condition", Conditions, "a")));

    private static string Json<T>(T result) => JsonSerializer.Serialize(result, McpJsonUtilities.DefaultOptions);

    [Test]
    public void CalculateSizeFactors_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.CalculateSizeFactors(null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CalculateSizeFactors([[1, 2], [1]]));
        Assert.Catch<ArgumentException>(() => AnnotationTools.CalculateSizeFactors([[1, -2], [1, 2]]));
    }

    [Test]
    public void CalculateSizeFactors_Binding_InvokesSuccessfully()
    {
        // Sample 2 has twice the depth; the fourth gene is missing in one sample and the third differs.
        var result = AnnotationTools.CalculateSizeFactors([[10, 20, 30, 0, 50], [20, 40, 6000, 7, 100]]);
        Assert.That(result.SizeFactors, Is.EqualTo(new[] { Math.Sqrt(0.5), Math.Sqrt(2) }).Within(1e-12));
    }

    [Test]
    public void CalculateTmmFactors_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.CalculateTmmFactors(null!));
        Assert.Catch<ArgumentException>(() => AnnotationTools.CalculateTmmFactors([[1, 2], [1, 2]], referenceSample: 2));
        Assert.Catch<ArgumentException>(() => AnnotationTools.CalculateTmmFactors([[1, 2], [1, 2]], logRatioTrim: 0.5));
        Assert.Catch<ArgumentException>(() => AnnotationTools.CalculateTmmFactors([[1, 2], [1, 2]], sumTrim: -0.1));
    }

    [Test]
    public void CalculateTmmFactors_Binding_InvokesSuccessfully()
    {
        // edgeR 4.0.16 calcNormFactors, tools/review/oracles/B19/expr_tmm_oracle.R.
        IReadOnlyList<double>[] samples =
        [
            [10, 0, 150, 45, 7, 500, 33, 80, 21, 5, 260, 64, 0, 12, 98, 18, 720, 2, 55, 37],
            [12, 3, 180, 40, 0, 640, 35, 95, 18, 6, 300, 70, 0, 15, 110, 25, 810, 4, 60, 41],
            [8, 1, 130, 60, 9, 410, 300, 70, 25, 4, 210, 55, 0, 90, 75, 14, 600, 2, 48, 30],
            [20, 0, 260, 90, 12, 1000, 70, 1600, 44, 11, 520, 120, 0, 25, 190, 30, 900, 5, 115, 72],
        ];
        Assert.That(AnnotationTools.CalculateTmmFactors(samples).Factors,
            Is.EqualTo(new[] { 1.0954575471595467, 1.0874122171258342, 0.9210379155240206, 0.9114497527057041 }).Within(1e-13));
        Assert.That(AnnotationTools.CalculateTmmFactors(samples, referenceSample: 0).Factors,
            Is.EqualTo(new[] { 1.1041657719505091, 1.0811495749884779, 0.9118186645628041, 0.9186952268482749 }).Within(1e-13));
        Assert.That(AnnotationTools.CalculateTmmFactors(samples, logRatioTrim: 0.1, sumTrim: 0.2).Factors,
            Is.EqualTo(new[] { 1.0930993046031683, 1.0514866330111026, 1.0038234411741853, 0.8667209471078908 }).Within(1e-13));
    }

    [Test]
    public void CountModelWaldTest_Schema_ValidatesCorrectly()
    {
        CountModelContrastDto contrast = new(Coefficient: "condition_b_vs_a");
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.CountModelWaldTest(null!, Design, contrast));
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.CountModelWaldTest(Genes, null!, contrast));
            Assert.Throws<ArgumentNullException>(() => AnnotationTools.CountModelWaldTest(Genes, Design, null!));
            Assert.Throws<ArgumentException>(() => AnnotationTools.CountModelWaldTest([], Design, contrast));

            CountModelDesignDto[] designs =
            [
                new(), new(CoefficientNames: ["a"]), new(Matrix: [[1.0]]), new(Design.Variables, ["a"], [[1.0]]),
                new([new("v")]), new([new("v", Batches, Values: [1, 2])]), new([new("v", Reference: "x", Values: [1, 2])]),
                new(CoefficientNames: ["a", "b"], Matrix: [[1.0]]),
            ];
            foreach (var design in designs)
                Assert.Throws<ArgumentException>(() => AnnotationTools.CountModelWaldTest(Genes, design, contrast));

            CountModelContrastDto[] contrasts =
            [
                new(), new("condition"), new("condition", "b"), new("condition", "b", "a", "condition_b_vs_a"),
                new(Coefficient: "condition_b_vs_a", Weights: [0, 0, 1]), new(Coefficient: "none"), new("condition", "b", "z"),
            ];
            foreach (var invalid in contrasts)
                Assert.Catch<ArgumentException>(() => AnnotationTools.CountModelWaldTest(Genes, Design, invalid));
        });
    }

    [Test]
    public void CountModelWaldTest_Binding_InvokesSuccessfully()
    {
        var model = Model();
        var expected = model.WaldTest(model.Design.Contrast("condition", "b", "a"), 0.1, 0.5, false);

        var result = AnnotationTools.CountModelWaldTest(Genes, Design, new("condition", "b", "a"), 0.1, 0.5, false);

        Assert.That(result.CoefficientNames, Is.EqualTo(new[] { "Intercept", "batch_y_vs_x", "condition_b_vs_a" }));
        Assert.That(result.Results.Select(r => (r.GeneId, r.BaseMean, r.Log2FoldChange, r.StandardError, r.Dispersion, r.PValue, r.AdjustedPValue, r.IsSignificant, r.Regulation)),
            Is.EqualTo(expected.Select(r => (r.GeneId, r.BaseMean, r.Log2FoldChange, r.StandardError, r.Dispersion, r.PValue, r.AdjustedPValue, r.IsSignificant, r.Regulation))));
        Assert.That(result.Results.Where(r => r.IsSignificant).Select(r => r.GeneId), Is.SupersetOf(new[] { "g10", "g20", "g30", "g40", "g50" }));
        Assert.That(result.Results[10].Log2FoldChange, Is.EqualTo(2).Within(0.6), "four times 250 of 290");
    }

    [TestCase("greaterAbs", FoldChangeAlternative.GreaterAbsolute)]
    [TestCase("lessAbs", FoldChangeAlternative.LessAbsolute)]
    [TestCase("greater", FoldChangeAlternative.Greater)]
    [TestCase("less", FoldChangeAlternative.Less)]
    public void CountModelWaldTest_AgainstAThreshold_InvokesSuccessfully(string name, FoldChangeAlternative alternative)
    {
        var model = Model();
        var expected = model.WaldTest(model.Design.Contrast("condition", "b", "a"), 0.1, 0.8, alternative: alternative);
        var result = AnnotationTools.CountModelWaldTest(Genes, Design, new("condition", "b", "a"), 0.1, 0.8, alternative: name);
        Assert.That(result.Results.Select(r => (r.PValue, r.AdjustedPValue, r.IsSignificant)),
            Is.EqualTo(expected.Select(r => (r.PValue, r.AdjustedPValue, r.IsSignificant))));
        Assert.Throws<ArgumentException>(
            () => AnnotationTools.CountModelWaldTest(Genes, Design, new("condition", "b", "a"), alternative: "two-sided"));
    }

    [Test]
    public void CountModelWaldTest_EquivalentDesignsAndContrasts_GiveTheSameResult()
    {
        double[] FoldChanges(CountModelDesignDto design, CountModelContrastDto contrast) =>
            AnnotationTools.CountModelWaldTest(Genes, design, contrast).Results.Select(r => r.Log2FoldChange).ToArray();

        var expected = FoldChanges(Design, new("condition", "b", "a"));
        var matrix = Enumerable.Range(0, 8).Select(j =>
            (IReadOnlyList<double>)[1, Batches[j] == "y" ? 1 : 0, Conditions[j] == "b" ? 1 : 0]).ToList();
        var numeric = new CountModelDesignDto([new("batch", Batches), new("dose", Values: Conditions.Select(c => c == "b" ? 1.0 : 0).ToList())]);

        Assert.That(FoldChanges(Design, new(Coefficient: "condition_b_vs_a")), Is.EqualTo(expected).Within(1e-9));
        Assert.That(FoldChanges(Design, new(Weights: [0, 0, 1])), Is.EqualTo(expected).Within(1e-9));
        Assert.That(FoldChanges(new(CoefficientNames: ["base", "batch", "b"], Matrix: matrix), new(Coefficient: "b")), Is.EqualTo(expected).Within(1e-9));
        Assert.That(FoldChanges(numeric, new(Coefficient: "dose")), Is.EqualTo(expected).Within(1e-9));
    }

    [Test]
    public void CountModelWaldTest_GeneWithoutReads_IsNaNInJson()
    {
        var genes = Genes.Append(new GeneCountsInputDto("silent", new double[8])).ToList();
        var result = AnnotationTools.CountModelWaldTest(genes, Design, new("condition", "b", "a"));
        Assert.That(result.Results[^1].PValue, Is.NaN);
        Assert.That(Json(result.Results[^1]), Does.Contain("\"pValue\":\"NaN\""));
    }

    [Test]
    public void CountModelLikelihoodRatioTest_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.CountModelLikelihoodRatioTest(null!, Design));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.CountModelLikelihoodRatioTest(Genes, null!));
        Assert.Catch<ArgumentException>(() => AnnotationTools.CountModelLikelihoodRatioTest(Genes, Design, Design), "nothing to test");
    }

    [Test]
    public void CountModelLikelihoodRatioTest_Binding_InvokesSuccessfully()
    {
        var batch = new CountModelDesignDto([new("batch", Batches)]);

        var result = AnnotationTools.CountModelLikelihoodRatioTest(Genes, Design, batch, 0.1, false);
        var expected = Model().LikelihoodRatioTest(CountModelDesign.Create(CountModelVariable.Factor("batch", Batches)), 0.1, false);
        Assert.That(result.ReducedCoefficientNames, Is.EqualTo(new[] { "Intercept", "batch_y_vs_x" }));
        Assert.That(result.Results.Select(r => (r.GeneId, r.BaseMean, r.Dispersion, r.Statistic, r.PValue, r.AdjustedPValue, r.IsSignificant)),
            Is.EqualTo(expected.Select(r => (r.GeneId, r.BaseMean, r.Dispersion, r.Statistic, r.PValue, r.AdjustedPValue, r.IsSignificant))));

        var intercept = AnnotationTools.CountModelLikelihoodRatioTest(Genes, Design);
        Assert.That(intercept.ReducedCoefficientNames, Is.EqualTo(new[] { "Intercept" }));
        Assert.That(AnnotationTools.CountModelLikelihoodRatioTest(Genes, Design, new([])).Results, Is.EqualTo(intercept.Results));
    }

    [Test]
    public void CountModelShrinkFoldChanges_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.CountModelShrinkFoldChanges(null!, Design, "condition_b_vs_a"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CountModelShrinkFoldChanges(Genes, Design, "condition_b_vs_a", "flat"));
        Assert.Catch<ArgumentException>(() => AnnotationTools.CountModelShrinkFoldChanges(Genes, Design, "none"));
    }

    [TestCase("cauchy", FoldChangePrior.Cauchy)]
    [TestCase("normal", FoldChangePrior.Normal)]
    public void CountModelShrinkFoldChanges_Binding_InvokesSuccessfully(string name, FoldChangePrior prior)
    {
        var expected = Model().ShrinkFoldChanges("condition_b_vs_a", prior);
        var result = AnnotationTools.CountModelShrinkFoldChanges(Genes, Design, "condition_b_vs_a", name);
        Assert.That(result.PriorScale, Is.EqualTo(expected.PriorScale));
        Assert.That(result.Results.Select(r => (r.GeneId, r.Log2FoldChange, r.PosteriorDeviation, r.FalseSignRate, r.SValue)),
            Is.EqualTo(expected.Genes.Select(r => (r.GeneId, r.Log2FoldChange, r.PosteriorDeviation, r.FalseSignRate, r.SValue))));
    }

    private static readonly List<RankedGeneInputDto> Ranked =
        new[] { 3.1, 2.4, 2.0, 1.2, .9, .5, -.1, -.4, -.8, -1.5, -2.2, -2.9 }.Select((m, i) => new RankedGeneInputDto($"G{i}", m)).ToList();

    [Test]
    public void GeneSetEnrichmentAnalysis_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.GeneSetEnrichmentAnalysis(null!, []));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.GeneSetEnrichmentAnalysis(Ranked, null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.GeneSetEnrichmentAnalysis([.. Ranked, new("G0", 1)], []));
    }

    [Test]
    public void GeneSetEnrichmentAnalysis_Binding_InvokesSuccessfully()
    {
        PathwayInputDto[] sets = [new("A", "top", ["G0", "G1", "G3", "G6"]), new("B", "bottom", ["G2", "G9", "G10", "G11"])];

        var results = AnnotationTools.GeneSetEnrichmentAnalysis(Ranked, sets, permutations: 20_000, minSize: 1).Results;

        // All 495 gene sets of four genes: p = 2/45 and 0.106667.
        Assert.That(results.Select(r => (r.GeneSetId, r.GeneSetName, r.Size)), Is.EqualTo(new[] { ("A", "top", 4), ("B", "bottom", 4) }));
        Assert.That(results.Select(r => r.EnrichmentScore), Is.EqualTo(new[] { 0.8602941176470589, -0.7674418604651163 }).Within(1e-12));
        Assert.That(results.Select(r => r.PValue), Is.EqualTo(new[] { 2.0 / 45, 0.1066667 }).Within(0.015));
        Assert.That(results[0].LeadingEdge, Is.EqualTo(new[] { "G0", "G1", "G3" }));
        Assert.That(AnnotationTools.GeneSetEnrichmentAnalysis(Ranked, sets).Results, Is.Empty, "default minimum size 15");
        Assert.That(AnnotationTools.GeneSetEnrichmentAnalysis(Ranked, sets, weight: 0, permutations: 10, minSize: 1).Results[0].EnrichmentScore,
            Is.EqualTo(0.625).Within(1e-12));
    }
}
