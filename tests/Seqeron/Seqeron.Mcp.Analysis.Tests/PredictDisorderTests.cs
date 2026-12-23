using NUnit.Framework;
using Seqeron.Genomics.Core;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>predict_disorder</c> MCP tool.
/// Expected values from DisorderPredictor's own unit test
/// (DisorderPredictor_DisorderedRegion_Tests: 30xP -> one region [0,29] fully disordered;
/// 30xW -> no regions), NOT the wrapper output.
/// </summary>
[TestFixture]
public class PredictDisorderTests
{
    [Test]
    public void PredictDisorder_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.PredictDisorder(new string('P', 30)));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisorder(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisorder(null!));
    }

    [Test]
    public void PredictDisorder_Binding_InvokesSuccessfully()
    {
        // 30xP: most disorder-promoting (normalized 1.0) -> one full-length region.
        var disordered = AnalysisTools.PredictDisorder(new string('P', 30), minRegionLength: 5);
        Assert.Multiple(() =>
        {
            Assert.That(disordered.DisorderedRegions, Has.Length.EqualTo(1));
            Assert.That(disordered.DisorderedRegions[0].Start, Is.EqualTo(0));
            Assert.That(disordered.DisorderedRegions[0].End, Is.EqualTo(29));
            Assert.That(disordered.OverallDisorderContent, Is.EqualTo(1.0).Within(1e-9));
        });

        // 30xW: most order-promoting (normalized 0.0) -> no disordered regions.
        var ordered = AnalysisTools.PredictDisorder(new string('W', 30), minRegionLength: 5);
        Assert.Multiple(() =>
        {
            Assert.That(ordered.DisorderedRegions, Is.Empty);
            Assert.That(ordered.OverallDisorderContent, Is.EqualTo(0.0).Within(1e-9));
        });
    }

    // A1: the test bootstrap sets Permissive; these tests scope the mode explicitly so they do
    // not rely on it. The library default is Moderate, which the MCP server runs under.

    [TestCase(LimitationMode.Strict)]
    [TestCase(LimitationMode.Moderate)]
    [TestCase(LimitationMode.Permissive)]
    public void PredictDisorder_Default_WorksInEveryMode_NoConfidence(LimitationMode mode)
    {
        using var _ = LimitationPolicy.Use(mode);
        var r = AnalysisTools.PredictDisorder(new string('P', 30), minRegionLength: 5);
        Assert.Multiple(() =>
        {
            Assert.That(r.DisorderedRegions, Has.Length.EqualTo(1));
            Assert.That(r.DisorderedRegions[0].Start, Is.EqualTo(0));
            Assert.That(r.DisorderedRegions[0].End, Is.EqualTo(29));
            Assert.That(r.DisorderedRegions[0].Confidence, Is.Null);
            Assert.That(r.OverallDisorderContent, Is.EqualTo(1.0).Within(1e-9));
        });
        var w = AnalysisTools.PredictDisorder(new string('W', 30), minRegionLength: 5);
        Assert.That(w.DisorderedRegions, Is.Empty);
    }

    [TestCase(LimitationMode.Strict)]
    [TestCase(LimitationMode.Moderate)]
    public void PredictDisorder_IncludeConfidence_BlockedOutsidePermissive(LimitationMode mode)
    {
        using var _ = LimitationPolicy.Use(mode);
        var ex = Assert.Throws<SeqeronLimitationException>(() =>
            AnalysisTools.PredictDisorder(new string('P', 30), includeConfidence: true));
        Assert.That(ex!.Message, Does.Contain("DISORDER-REGION-001"));
    }

    [Test]
    public void PredictDisorder_IncludeConfidence_Permissive_ReturnsConfidence()
    {
        using var _ = LimitationPolicy.UsePermissive();
        var r = AnalysisTools.PredictDisorder(new string('P', 30), minRegionLength: 5, includeConfidence: true);
        Assert.Multiple(() =>
        {
            Assert.That(r.DisorderedRegions, Has.Length.EqualTo(1));
            Assert.That(r.DisorderedRegions[0].Confidence, Is.Not.Null);
            Assert.That(r.DisorderedRegions[0].Confidence!.Value, Is.InRange(0.0, 1.0));
        });
    }
}
