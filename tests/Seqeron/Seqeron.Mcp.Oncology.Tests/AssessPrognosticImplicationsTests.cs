// MCP-ONCO-001 - MCP tool `assess_prognostic_implications` (delegates to OncologyAnalyzer.AssessPrognosticImplications(IEnumerable<CuratedImplication<OncoKbPrognosticLevel>>, OncoTreeTumorType?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S011 / D011 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ACTION-001 - docs/Evidence/ONCO-ACTION-001-Evidence.md, tests/TestSpecs/ONCO-ACTION-001.md
// Source: oncokb/oncokb LevelUtils (opened: raw.githubusercontent.com/oncokb/oncokb/master, accessed 2026-12-23) - DIAGNOSTIC_LEVELS = [Dx3, Dx2, Dx1] and PROGNOSTIC_LEVELS = [Px3, Px2, Px1] in increasing order; getHighestDiagnosticImplicationLevel / getHighestPrognosticImplicationLevel return the highest level present; https://www.oncokb.org/levels
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AssessPrognosticImplicationsTests
{
    #region assess_prognostic_implications

    // S011 - schema: the implication list is required and every level is a case-insensitive enum name.
    [Test]
    public void AssessPrognosticImplications_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AssessPrognosticImplications(Implications()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AssessPrognosticImplications(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.AssessPrognosticImplications(new[]
            {
                new CuratedPrognosticImplicationItem("Px9", []),
            }), "an unknown OncoKbPrognosticLevel name must list the allowed names (INV-8)");
        });
    }

    // D011 (ASM-9 closed at U4) - oncokb/oncokb LevelUtils: PROGNOSTIC_LEVELS = [Px3, Px2, Px1] in increasing
    // order and getHighestPrognosticImplicationLevel returns the highest level present, so a variant curated at
    // Px3, Px2 and Px1 has highest level Px1 and all three rows are preserved.
    [Test]
    public void AssessPrognosticImplications_Binding_InvokesSuccessfully()
    {
        var assessment = OncologyTools.AssessPrognosticImplications(Implications());

        Assert.Multiple(() =>
        {
            Assert.That(assessment.HighestLevel, Is.EqualTo("Px1"),
                "LevelUtils.getHighestPrognosticImplicationLevel over [Px3, Px2, Px1] (oncokb/oncokb, opened 2026-12-23)");
            Assert.That(assessment.Implications, Has.Count.EqualTo(3),
                "the curated rows are returned unchanged, most specific tumour type first");
            Assert.That(OncologyTools.AssessPrognosticImplications(
                    Array.Empty<CuratedPrognosticImplicationItem>()).HighestLevel, Is.EqualTo("None"),
                "LevelUtils: no curated implication, no prognostic level");
        });
    }

    private static CuratedPrognosticImplicationItem[] Implications() =>
    [
        new("Px3", []), new("Px2", []), new("Px1", []),
    ];

    #endregion
}
