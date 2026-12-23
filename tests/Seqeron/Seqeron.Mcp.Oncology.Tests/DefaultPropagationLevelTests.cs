// MCP-ONCO-001 - MCP tool `default_propagation_level` (delegates to OncologyAnalyzer.GetDefaultPropagationLevel(OncoKbLevel, TumorForm, TumorForm); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S064 / D064 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ACTION-001 - docs/Evidence/ONCO-ACTION-001-Evidence.md, tests/TestSpecs/ONCO-ACTION-001.md
// Source: oncokb/oncokb LevelUtils.getDefaultPropagationLevelByTumorForm (opened: raw.githubusercontent.com/oncokb/oncokb/master, accessed 2026-12-23) - for a solid-tumour evidence row in a solid tumour, levels 1, 2 and 3A propagate to LEVEL_3B and level 4 does not propagate; every other form combination does not propagate; https://www.oncokb.org/levels
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class DefaultPropagationLevelTests
{
    #region default_propagation_level

    // S064 - schema: the level and both tumour forms are case-insensitive enum names.
    [Test]
    public void DefaultPropagationLevel_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.DefaultPropagationLevel("Level1", "Solid", "Solid"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.DefaultPropagationLevel("Level9", "Solid", "Solid"));
            Assert.Throws<ArgumentException>(() => OncologyTools.DefaultPropagationLevel("Level1", "Gaseous", "Solid"),
                "an unknown TumorForm name must list the allowed names (INV-8)");
        });
    }

    // D064 (ASM-9 closed at U4) - oncokb/oncokb LevelUtils.getDefaultPropagationLevelByTumorForm, read from the
    // published source: a solid-tumour evidence row in a solid tumour propagates levels 1, 2 and 3A to LEVEL_3B;
    // level 4 does not propagate; any other form combination does not propagate.
    [TestCase("Level1", "Solid", "Solid", "Level3B")]
    [TestCase("Level2", "Solid", "Solid", "Level3B")]
    [TestCase("Level3A", "Solid", "Solid", "Level3B")]
    [TestCase("Level4", "Solid", "Solid", "None")]
    [TestCase("Level1", "Solid", "Liquid", "None")]
    [TestCase("Level1", "Liquid", "Liquid", "None")]
    [TestCase("Level1", "Unknown", "Solid", "None")]
    public void DefaultPropagationLevel_Binding_InvokesSuccessfully(
        string level, string evidenceForm, string tumorForm, string expected)
    {
        Assert.That(OncologyTools.DefaultPropagationLevel(level, evidenceForm, tumorForm).Level, Is.EqualTo(expected),
            $"LevelUtils.getDefaultPropagationLevelByTumorForm({level}, {evidenceForm}, {tumorForm}) = {expected} "
            + "(oncokb/oncokb, opened 2026-12-23)");
    }

    #endregion
}
