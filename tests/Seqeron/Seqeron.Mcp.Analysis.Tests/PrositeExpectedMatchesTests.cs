using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>prosite_expected_matches</c> MCP tool. Expected values: numbers printed by ScanProsite for 50 000 000
/// residues (its Swiss-Prot release is not stated, hence 15 %), and exhaustive enumeration
/// (tools/review/oracles/B14/expected_random_matches_oracle.py).
/// </summary>
[TestFixture]
public class PrositeExpectedMatchesTests
{
    [Test]
    public void PrositeExpectedMatches_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.PrositeExpectedMatches("R-G-D"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PrositeExpectedMatches(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PrositeExpectedMatches(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PrositeExpectedMatches("R-G-D", -1));
        Assert.Throws<FormatException>(() => AnalysisTools.PrositeExpectedMatches("A-x?"));
    }

    [TestCase("S-[DSRHP]-C-A-W", 13)]
    [TestCase("C-x(4)-C-x(9,15)-[FL]-x(2)-[FL]-P-x(8,9)-W", 1.9)]
    [TestCase("C-S-x-H-F-x(10,27)-[VI]-P", 5.1)]
    public void PrositeExpectedMatches_Default_ReproducesScanProsite(string pattern, double printed) =>
        Assert.That(AnalysisTools.PrositeExpectedMatches(pattern).ExpectedMatches, Is.EqualTo(printed).Within(15).Percent);

    [TestCase("A-x(1,3)-C", 7, 0.01433429544)]
    [TestCase("<{C}*>", 10, 0.858334946166568)]
    public void PrositeExpectedMatches_ResidueCount_EqualsEnumeration(string pattern, int residues, double expected) =>
        Assert.That(AnalysisTools.PrositeExpectedMatches(pattern, residues).ExpectedMatches, Is.EqualTo(expected).Within(1e-12));
}
