using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>find_protein_low_complexity_regions</c> MCP tool.
/// Expected values are the regions printed by <c>segmasker</c> 2.12.0 and <c>ncbi-seg</c>
/// (tools/review/oracles/B14/low_complexity_seg_oracle.py), NOT the wrapper output.
/// </summary>
[TestFixture]
public class FindProteinLowComplexityRegionsTests
{
    [Test]
    public void FindProteinLowComplexityRegions_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.FindProteinLowComplexityRegions("ACDEFGHIKLMN" + new string('Q', 20) + "NMLKIHGFEDCA"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindProteinLowComplexityRegions(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindProteinLowComplexityRegions(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.FindProteinLowComplexityRegions("QQQQ", 0));
    }

    [Test]
    public void FindProteinLowComplexityRegions_Binding_InvokesSuccessfully()
    {
        // flank[12] + Q20 + flank[12]: SEG trims the raw segment 6..37 to the poly-Q tract.
        string sequence = "ACDEFGHIKLMN" + new string('Q', 20) + "NMLKIHGFEDCA";
        var regions = AnalysisTools.FindProteinLowComplexityRegions(sequence).Items;
        Assert.Multiple(() =>
        {
            Assert.That(regions, Has.Length.EqualTo(1));
            Assert.That(regions[0].Start, Is.EqualTo(12));
            Assert.That(regions[0].End, Is.EqualTo(31));
            Assert.That(regions[0].Complexity, Is.EqualTo(0.0).Within(1e-10));
        });

        // W, K1 and K2 are passed on: 4..12 is the poly-S tract at the seg.doc homopolymer settings (7 0 0).
        var homopolymer = AnalysisTools.FindProteinLowComplexityRegions("MKLASSSSSSSSSDEFGHIK", 7, 0, 0).Items;
        Assert.That(homopolymer.Select(r => (r.Start, r.End, r.Complexity)), Is.EqualTo(new[] { (4, 12, 0.0) }));

        // All 20 distinct residues -> maximal complexity, no low-complexity region.
        var none = AnalysisTools.FindProteinLowComplexityRegions("ACDEFGHIKLMNPQRSTVWY").Items;
        Assert.That(none, Is.Empty);
    }

    [Test]
    public void FindProteinLowComplexityRegions_SegOptions_ArePassedOn()
    {
        const string twoLeftTrimSegments = "PPQQQQPQPQQIYIIGKGKGMKKKGLLLLLLLLLLLLLLLLLLLL";
        const string longRaw =
            "TRTETETRTKRNRTNEEEERRTNTKRNKNTNTEEERRNKRKEKKKLKLKLKLCLKKKCKDSSSDDSDSDSSDDSDSSDDSDDDDDSSDSDSDDDDDSSSDDSSD";
        const string polyQ = "ACDEFGHIKLMNQQQQQQQQQQQQQQQQQQQQNMLKIHGFEDCA";
        const string nested = "IFQLGIICIFGILCCCKFFFILILFFKLQCLFLIIKQQF";

        static (int, int)[] Spans(FindProteinLowComplexityRegionsResult result) =>
            result.Items.Select(r => (r.Start, r.End)).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(Spans(AnalysisTools.FindProteinLowComplexityRegions(longRaw, maxTrim: 100)), Is.EqualTo(new[] { (0, 58), (59, 103) }));
            Assert.That(Spans(AnalysisTools.FindProteinLowComplexityRegions("QQQQXXXQQQQQ", maxNonStandardResidues: -1)), Is.EqualTo(new[] { (0, 11) }));
            Assert.That(Spans(AnalysisTools.FindProteinLowComplexityRegions("QQQQXXXQQQQQ")), Is.Empty);
            Assert.That(Spans(AnalysisTools.FindProteinLowComplexityRegions(polyQ, minHighComplexityLength: 13)), Is.EqualTo(new[] { (0, 43) }));
            Assert.That(Spans(AnalysisTools.FindProteinLowComplexityRegions(twoLeftTrimSegments, compatibility: "segmasker")), Is.EqualTo(new[] { (15, 24), (25, 44) }));
            Assert.That(Spans(AnalysisTools.FindProteinLowComplexityRegions(nested, 7, 2.2, 2.5, 100, -1, compatibility: "seg")), Is.EqualTo(new[] { (5, 38) }));
            Assert.That(Spans(AnalysisTools.FindProteinLowComplexityRegions(nested, 7, 2.2, 2.5, 100, -1, mergeOverlaps: false, compatibility: "seg")),
                Is.EqualTo(new[] { (2, 38), (5, 6) }));
            Assert.Throws<ArgumentException>(() => AnalysisTools.FindProteinLowComplexityRegions(polyQ, compatibility: "other"));
            Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.FindProteinLowComplexityRegions(polyQ, maxTrim: -1));
            Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.FindProteinLowComplexityRegions(polyQ, maxNonStandardResidues: -2));
            Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.FindProteinLowComplexityRegions(polyQ, minHighComplexityLength: -1));
        });
    }
}
