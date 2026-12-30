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
    public void PredictDisorder_Default_WorksInEveryMode_SourcedAttributesOnly(LimitationMode mode)
    {
        using var _ = LimitationPolicy.Use(mode);
        var r = AnalysisTools.PredictDisorder(new string('P', 30), minRegionLength: 5);
        Assert.Multiple(() =>
        {
            Assert.That(r.DisorderedRegions, Has.Length.EqualTo(1));
            Assert.That(r.DisorderedRegions[0].Start, Is.EqualTo(0));
            Assert.That(r.DisorderedRegions[0].End, Is.EqualTo(29));
            Assert.That(r.DisorderedRegions[0].RegionType, Is.EqualTo("ProlineRich"), "RegionType is the MobiDB-lite flavor name");
            Assert.That(r.DisorderedRegions[0].Flavor, Is.EqualTo("ProlineRich"));
            Assert.That(r.DisorderedRegions[0].ScoreMargin, Is.EqualTo(r.DisorderedRegions[0].MeanScore - 0.542).Within(1e-12));
            Assert.That(r.OverallDisorderContent, Is.EqualTo(1.0).Within(1e-9));
        });
        var w = AnalysisTools.PredictDisorder(new string('W', 30), minRegionLength: 5);
        Assert.That(w.DisorderedRegions, Is.Empty);
    }

    [Test]
    public void PredictDisorder_DefaultMinRegionLength_IsOne()
    {
        // Campen 2008 defines no minimum region length (audit R3-A7.3): every maximal run is a region; 5 filters the 3-residue runs out.
        const string seq = "NNNNNNNNPNNNNNNPPENNNNNNNNPNNNNN";
        Assert.That(AnalysisTools.PredictDisorder(seq, windowSize: 3).DisorderedRegions.Select(r => (r.Start, r.End)),
            Is.EqualTo(new[] { (7, 9), (14, 18), (25, 27) }));
        Assert.That(AnalysisTools.PredictDisorder(seq, windowSize: 3, minRegionLength: 5).DisorderedRegions.Select(r => (r.Start, r.End)),
            Is.EqualTo(new[] { (14, 18) }));
    }

    // Audit R4-A4.3: a NaN / infinite threshold is an error, not an empty / all-region result.
    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    [TestCase(double.NegativeInfinity)]
    public void PredictDisorder_NonFiniteThreshold_Throws(double threshold) =>
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            AnalysisTools.PredictDisorder(new string('P', 30), disorderThreshold: threshold));
}
