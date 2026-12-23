// MCP-ONCO-001 - MCP tool `compare_oncokb_levels` (delegates to OncologyAnalyzer.CompareLevel(OncoKbLevel, OncoKbLevel); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S055 / D055 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ACTION-001 - docs/Evidence/ONCO-ACTION-001-Evidence.md, tests/TestSpecs/ONCO-ACTION-001.md
// Source: oncokb/oncokb LevelUtils (opened: raw.githubusercontent.com/oncokb/oncokb/master/core/src/main/java/org/mskcc/cbio/oncokb/util/LevelUtils.java, accessed 2026-12-23) PUBLIC_LEVELS / compareLevel, and the oncokb-annotator README HIGHEST_LEVEL order - the combined therapeutic order is R1 > 1 > 2 > 3A > 3B > 4 > R2, and None ranks below every leveled value; https://www.oncokb.org/levels
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CompareOncokbLevelsTests
{
    #region compare_oncokb_levels

    // S055 - schema: both levels are case-insensitive enum names.
    [Test]
    public void CompareOncokbLevels_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CompareOncokbLevels("R1", "Level1"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.CompareOncokbLevels("Level9", "Level1"),
                "an unknown OncoKbLevel name must list the allowed names (INV-8)");
            Assert.Throws<ArgumentException>(() => OncologyTools.CompareOncokbLevels("", "Level1"));
        });
    }

    // D055 - ONCO-ACTION-001 M1-M3: the combined OncoKB order is R1 > 1 > 2 > 3A > 3B > 4 > R2, so R1 outranks
    // Level 1 and Level 4 outranks R2; None ranks below every leveled value.
    [Test]
    public void CompareOncokbLevels_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.CompareOncokbLevels("R1", "Level1").Comparison, Is.Positive,
                "ONCO-ACTION-001 M1: R1 is the highest level in the combined order (OncoKB LevelUtils)");
            Assert.That(OncologyTools.CompareOncokbLevels("Level4", "R2").Comparison, Is.Positive,
                "ONCO-ACTION-001 M2: 4 outranks R2 (OncoKB HIGHEST_LEVEL order)");
            Assert.That(OncologyTools.CompareOncokbLevels("Level1", "Level1").Comparison, Is.Zero,
                "ONCO-ACTION-001 M3: equal levels compare equal");
            Assert.That(OncologyTools.CompareOncokbLevels("None", "Level4").Comparison, Is.Negative,
                "OncoKB LevelUtils.compareLevel: a value outside the level list ranks last");
        });
    }

    #endregion
}
