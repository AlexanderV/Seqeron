// MCP-ONCO-001 - MCP tool `assess_diagnostic_implications` (delegates to OncologyAnalyzer.AssessDiagnosticImplications(IEnumerable<CuratedImplication<OncoKbDiagnosticLevel>>, OncoTreeTumorType?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S010 / D010 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ACTION-001 - docs/Evidence/ONCO-ACTION-001-Evidence.md, tests/TestSpecs/ONCO-ACTION-001.md
// Source: oncokb/oncokb LevelUtils (opened: raw.githubusercontent.com/oncokb/oncokb/master, accessed 2026-12-23) - DIAGNOSTIC_LEVELS = [Dx3, Dx2, Dx1] and PROGNOSTIC_LEVELS = [Px3, Px2, Px1] in increasing order; getHighestDiagnosticImplicationLevel / getHighestPrognosticImplicationLevel return the highest level present; https://www.oncokb.org/levels
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AssessDiagnosticImplicationsTests
{
    #region assess_diagnostic_implications

    // S010 - schema: the implication list is required and every level is a case-insensitive enum name.
    [Test]
    public void AssessDiagnosticImplications_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AssessDiagnosticImplications(Implications()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AssessDiagnosticImplications(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.AssessDiagnosticImplications(new[]
            {
                new CuratedImplicationItem("Dx9", []),
            }), "an unknown OncoKbDiagnosticLevel name must list the allowed names (INV-8)");
        });
    }

    // D010 (ASM-9 closed at U4) - oncokb/oncokb LevelUtils: DIAGNOSTIC_LEVELS = [Dx3, Dx2, Dx1] in increasing
    // order and getHighestDiagnosticImplicationLevel returns the highest level present, so a variant curated at
    // Dx3, Dx2 and Dx1 has highest level Dx1 and all three rows are preserved.
    [Test]
    public void AssessDiagnosticImplications_Binding_InvokesSuccessfully()
    {
        var assessment = OncologyTools.AssessDiagnosticImplications(Implications());

        Assert.Multiple(() =>
        {
            Assert.That(assessment.HighestLevel, Is.EqualTo("Dx1"),
                "LevelUtils.getHighestDiagnosticImplicationLevel over [Dx3, Dx2, Dx1] (oncokb/oncokb, opened 2026-12-23)");
            Assert.That(assessment.Implications, Has.Count.EqualTo(3),
                "the curated rows are returned unchanged, most specific tumour type first");
            Assert.That(OncologyTools.AssessDiagnosticImplications(
                    Array.Empty<CuratedImplicationItem>()).HighestLevel, Is.EqualTo("None"),
                "LevelUtils: no curated implication, no diagnostic level");
        });
    }

    private static CuratedImplicationItem[] Implications() =>
    [
        new("Dx3", []), new("Dx2", []), new("Dx1", []),
    ];

    #endregion
}
