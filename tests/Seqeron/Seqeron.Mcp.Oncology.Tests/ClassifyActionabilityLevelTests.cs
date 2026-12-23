// MCP-ONCO-001 - MCP tool `classify_actionability_level` (delegates to OncologyAnalyzer.ClassifyActionabilityLevel(VariantActionabilityInput); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S035 / D035 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ACTION-001 - docs/Evidence/ONCO-ACTION-001-Evidence.md, tests/TestSpecs/ONCO-ACTION-001.md
// Source: oncokb/oncokb LevelUtils (opened: raw.githubusercontent.com/oncokb/oncokb/master/core/src/main/java/org/mskcc/cbio/oncokb/util/LevelUtils.java, accessed 2026-12-23) PUBLIC_LEVELS / compareLevel, and the oncokb-annotator README HIGHEST_LEVEL order - the combined therapeutic order is R1 > 1 > 2 > 3A > 3B > 4 > R2, and None ranks below every leveled value; https://www.oncokb.org/levels
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClassifyActionabilityLevelTests
{
    #region classify_actionability_level

    // S035 - schema: the variant is required, the gene is non-empty and every association level is a
    // case-insensitive enum name.
    [Test]
    public void ClassifyActionabilityLevel_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifyActionabilityLevel(Variant()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ClassifyActionabilityLevel(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyActionabilityLevel(
                new VariantActionabilityInputItem("", "p.V600E", [])));
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifyActionabilityLevel(
                new VariantActionabilityInputItem("BRAF", "p.V600E", [new("drug", "Level9")])),
                "an unknown OncoKbLevel name must list the allowed names (INV-8)");
        });
    }

    // D035 - ONCO-ACTION-001 M11: three associations at levels 3B, 2 and 4 on one variant collapse to the highest
    // in the combined order (R1 > 1 > 2 > 3A > 3B > 4 > R2), i.e. Level 2.
    [Test]
    public void ClassifyActionabilityLevel_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ClassifyActionabilityLevel(Variant()).Level, Is.EqualTo("Level2"),
                "ONCO-ACTION-001 M11: highest of {3B, 2, 4} in the OncoKB combined order");
            Assert.That(OncologyTools.ClassifyActionabilityLevel(
                    new VariantActionabilityInputItem("GENE1", "p.X1Y", [])).Level, Is.EqualTo("None"),
                "ONCO-ACTION-001: a variant with no leveled association has no level");
        });
    }

    private static VariantActionabilityInputItem Variant() => new("BRAF", "p.V600E",
    [
        new("drugC", "Level3B"), new("drugA", "Level2"), new("drugB", "Level4"),
    ]);

    #endregion
}
