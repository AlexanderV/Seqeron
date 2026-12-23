using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class DifferentialExpressionTests
{
    // Mirrors Seqeron.Genomics.Tests TranscriptomeAnalyzerTests.AnalyzeDifferentialExpression_* :
    // GENE1 group1 {10,12,11,13} -> group2 {100,110,105,115} is a clear ~10x upregulation.
    private static List<DiffExprInputDto> Upregulated() =>
        new()
        {
            new DiffExprInputDto("GENE1",
                new List<double> { 10, 12, 11, 13 },
                new List<double> { 100, 110, 105, 115 }),
        };

    [Test]
    public void DifferentialExpression_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.DifferentialExpression(Upregulated()));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.DifferentialExpression(null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.DifferentialExpression(new List<DiffExprInputDto>()));
    }

    [Test]
    public void DifferentialExpression_Binding_InvokesSuccessfully()
    {
        // TranscriptomeAnalyzer.AnalyzeDifferentialExpression: log2 fold change > 2 (~10x),
        // Regulation "Upregulated", significant (|log2FC| >= 1 and adjusted p < 0.05).
        var result = AnnotationTools.DifferentialExpression(Upregulated());

        Assert.That(result.Results, Has.Count.EqualTo(1));
        var g = result.Results[0];
        Assert.Multiple(() =>
        {
            Assert.That(g.GeneId, Is.EqualTo("GENE1"));
            Assert.That(g.Log2FoldChange, Is.GreaterThan(2.0));
            Assert.That(g.Regulation, Is.EqualTo("Upregulated"));
            Assert.That(g.IsSignificant, Is.True);
            // Single gene: BH-adjusted p equals the raw p (m/rank = 1).
            Assert.That(g.AdjustedPValue, Is.EqualTo(g.PValue).Within(1e-12));
        });
    }

    [Test]
    public void DifferentialExpression_Downregulated_AnnotatesCorrectly()
    {
        // Reversed groups -> negative log2 fold change, "Downregulated".
        var data = new List<DiffExprInputDto>
        {
            new DiffExprInputDto("GENE1",
                new List<double> { 100, 110, 105 },
                new List<double> { 10, 12, 11 }),
        };
        var result = AnnotationTools.DifferentialExpression(data);
        Assert.Multiple(() =>
        {
            Assert.That(result.Results[0].Log2FoldChange, Is.LessThan(0));
            Assert.That(result.Results[0].Regulation, Is.EqualTo("Downregulated"));
        });
    }

    [Test]
    public void DifferentialExpression_NoChange_NotSignificant()
    {
        var data = new List<DiffExprInputDto>
        {
            new DiffExprInputDto("GENE1",
                new List<double> { 100, 102, 98, 101 },
                new List<double> { 101, 99, 100, 102 }),
        };
        var result = AnnotationTools.DifferentialExpression(data);
        Assert.That(result.Results[0].IsSignificant, Is.False);
    }

    [Test]
    public void DifferentialExpression_WelchPValue_IsExact()
    {
        var data = new List<DiffExprInputDto> { new("g", [1, 2, 3], [7, 8, 9]) };
        // R t.test(c(1,2,3), c(7,8,9))
        Assert.That(AnnotationTools.DifferentialExpression(data).Results[0].PValue, Is.EqualTo(0.001826260668259982).Within(1e-14));
    }

    [Test]
    public void DifferentialExpression_Pseudocount()
    {
        var data = new List<DiffExprInputDto> { new("g", [0, 0], [3, 3]) };
        Assert.That(AnnotationTools.DifferentialExpression(data).Results[0].Log2FoldChange, Is.EqualTo(2).Within(1e-15));
        Assert.That(AnnotationTools.DifferentialExpression(data, pseudocount: 3).Results[0].Log2FoldChange, Is.EqualTo(1).Within(1e-15));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.DifferentialExpression(data, pseudocount: -1));
    }

    [Test]
    public void DifferentialExpression_OtherMethods()
    {
        // limma eBayes on log2 values with equal variances; see TranscriptomeAnalyzer_ExpressionStatistics_Tests.
        var log2 = new List<DiffExprInputDto>
        {
            new("g2", [5, 6.1, 7.2], [6, 7.1, 8.2]), new("g1", [1, 2, 3], [4, 5, 6]), new("g3", [2, 2.9, 3.8], [2.5, 3.4, 4.3]),
        };
        var moderated = AnnotationTools.DifferentialExpression(log2, method: "moderated-t").Results;
        Assert.That(moderated.Select(r => r.GeneId), Is.EqualTo(new[] { "g1", "g2", "g3" }), "sorted by p-value");
        Assert.That(moderated[0].PValue, Is.EqualTo(0.003253980077500919).Within(1e-12));

        // Three genes: limma eBayes(trend = TRUE) puts a line through the log variances (1, 1.21, 0.81) over the means.
        var trend = AnnotationTools.DifferentialExpression(log2, method: "moderated-t-trend").Results;
        Assert.That(trend[0].GeneId, Is.EqualTo("g1"));
        Assert.That(trend[0].PValue, Is.EqualTo(0.00563948597927908).Within(1e-10));

        var counts = Enumerable.Range(0, 20)
            .Select(i => new DiffExprInputDto($"c{i}", [50 + i, 60 - i, 55], [52, 58 - i, 50 + i])).ToList();
        counts.Add(new DiffExprInputDto("up", [50, 55, 60], [500, 550, 600]));
        counts.Add(new DiffExprInputDto("none", [0, 0, 0], [0, 0, 0]));
        var model = AnnotationTools.DifferentialExpression(counts, method: "negative-binomial");
        Assert.Multiple(() =>
        {
            Assert.That(model.Results[0].GeneId, Is.EqualTo("up"));
            Assert.That(model.Results[0].Log2FoldChange, Is.EqualTo(Math.Log2(10)).Within(0.1));
            Assert.That(model.Results[0].IsSignificant, Is.True);
            Assert.That(model.Results[^1].GeneId, Is.EqualTo("none"));
            Assert.That(model.Results[^1].PValue, Is.NaN);
            Assert.That(System.Text.Json.JsonSerializer.Serialize(model), Does.Contain("\"NaN\""));
        });
        Assert.Throws<ArgumentException>(() => AnnotationTools.DifferentialExpression(log2, method: "deseq"));
    }

    [Test]
    public void DifferentialExpression_FoldChangeShrinkage()
    {
        // The reference values are in TranscriptomeAnalyzer_CountDesigns_Tests.
        var counts = Enumerable.Range(0, 20)
            .Select(i => new DiffExprInputDto($"c{i}", [50 + i, 60 - i, 55], [52, 58 - i, 50 + i])).ToList();
        counts.Add(new DiffExprInputDto("few", [1, 2, 3], [4, 5, 6]));
        double FoldChange(string shrinkage) => AnnotationTools
            .DifferentialExpression(counts, method: "negative-binomial", foldChangeShrinkage: shrinkage)
            .Results.Single(r => r.GeneId == "few").Log2FoldChange;
        Assert.That(FoldChange("normal"), Is.GreaterThan(0).And.LessThan(FoldChange("none") / 2));
        Assert.That(FoldChange("cauchy"), Is.GreaterThan(0).And.LessThan(FoldChange("none") / 2));
        Assert.Throws<ArgumentException>(() => FoldChange("ashr"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.DifferentialExpression(counts, foldChangeShrinkage: "normal"));
    }
}
