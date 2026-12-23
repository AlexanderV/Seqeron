// MCP-ONCO-001 - MCP tool `assess_actionability` (delegates to OncologyAnalyzer.AssessActionability(IEnumerable<VariantActionabilityInput>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S009 / D009 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ACTION-001 - docs/Evidence/ONCO-ACTION-001-Evidence.md, tests/TestSpecs/ONCO-ACTION-001.md
// Source: oncokb/oncokb LevelUtils (opened: raw.githubusercontent.com/oncokb/oncokb/master/core/src/main/java/org/mskcc/cbio/oncokb/util/LevelUtils.java, accessed 2026-12-23) PUBLIC_LEVELS / compareLevel, and the oncokb-annotator README HIGHEST_LEVEL order - the combined therapeutic order is R1 > 1 > 2 > 3A > 3B > 4 > R2, and None ranks below every leveled value; https://www.oncokb.org/levels
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AssessActionabilityTests
{
    #region assess_actionability

    // S009 - schema: the variant list is required and each record is validated as for the single-variant
    // tool.
    [Test]
    public void AssessActionability_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AssessActionability(Variants()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AssessActionability(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.AssessActionability(new[]
            {
                new VariantActionabilityInputItem("BRAF", "p.V600E", [new("drug", "Level9")]),
            }));
        });
    }

    // D009 - ONCO-ACTION-001 M10: three input variants give three assessments in input order; the per-variant
    // levels follow the OncoKB combined order (R1 > 1 > 2 > 3A > 3B > 4 > R2), so the resistance-only variant's
    // combined level is R1 and the variant with no association has none.
    [Test]
    public void AssessActionability_Binding_InvokesSuccessfully()
    {
        var assessments = OncologyTools.AssessActionability(Variants()).Assessments;

        Assert.That(assessments, Has.Count.EqualTo(3),
            "ONCO-ACTION-001 M10: one assessment per input variant, in input order");
        Assert.Multiple(() =>
        {
            Assert.That(assessments.Select(a => a.Gene), Is.EqualTo(new[] { "BRAF", "EGFR", "GENE1" }),
                "ONCO-ACTION-001 M10: input order is preserved");
            Assert.That(assessments[0].HighestSensitiveLevel, Is.EqualTo("Level1"),
                "ONCO-ACTION-001 M10: BRAF has a level 1 sensitivity association (OncoKB)");
            Assert.That(assessments[1].HighestCombinedLevel, Is.EqualTo("R1"),
                "ONCO-ACTION-001 M1: R1 is the highest level in the combined order");
            Assert.That(assessments[2].HighestCombinedLevel, Is.EqualTo("None"),
                "ONCO-ACTION-001 M10: no leveled association, no level");
            Assert.That(assessments[2].IsActionable, Is.False, "OncoKB: no level means not actionable");
        });
    }

    private static VariantActionabilityInputItem[] Variants() =>
    [
        new("BRAF", "p.V600E", [new("vemurafenib", "Level1")]),
        new("EGFR", "p.T790M", [new("gefitinib", "R1")]),
        new("GENE1", "p.X1Y", []),
    ];

    #endregion
}
