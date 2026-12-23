// MCP-ONCO-001 - MCP tool `to_fda_evidence_level` (delegates to OncologyAnalyzer.ToFdaEvidenceLevel(OncoKbLevel); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S184 / D184 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ACTION-001 - docs/Evidence/ONCO-ACTION-001-Evidence.md, tests/TestSpecs/ONCO-ACTION-001.md
// Source: oncokb/oncokb FdaAlterationUtils.convertToFdaLevel (opened: raw.githubusercontent.com/oncokb/oncokb/master, accessed 2026-12-23) - LEVEL_1, LEVEL_R1 and LEVEL_2 map to LEVEL_Fda2; LEVEL_3A, LEVEL_3B, LEVEL_4 and LEVEL_R2 map to LEVEL_Fda3; every other level maps to no FDA level; https://www.oncokb.org/levels
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ToFdaEvidenceLevelTests
{
    #region to_fda_evidence_level

    // S185 - schema: the level is a case-insensitive OncoKbLevel name.
    [Test]
    public void ToFdaEvidenceLevel_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ToFdaEvidenceLevel("Level1"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.ToFdaEvidenceLevel("Level9"),
                "an unknown OncoKbLevel name must list the allowed names (INV-8)");
            Assert.Throws<ArgumentException>(() => OncologyTools.ToFdaEvidenceLevel(""));
        });
    }

    // D184 (ASM-9 closed at U4) - oncokb/oncokb FdaAlterationUtils.convertToFdaLevel, read from the published
    // source: LEVEL_1, LEVEL_R1 and LEVEL_2 return LEVEL_Fda2; LEVEL_3A, LEVEL_3B, LEVEL_4 and LEVEL_R2 return
    // LEVEL_Fda3; every other level returns null, which this contract renders as FdaEvidenceLevel.None.
    [TestCase("Level1", "Level2")]
    [TestCase("R1", "Level2")]
    [TestCase("Level2", "Level2")]
    [TestCase("Level3A", "Level3")]
    [TestCase("Level3B", "Level3")]
    [TestCase("Level4", "Level3")]
    [TestCase("R2", "Level3")]
    [TestCase("None", "None")]
    public void ToFdaEvidenceLevel_Binding_InvokesSuccessfully(string oncoKbLevel, string expected)
    {
        Assert.That(OncologyTools.ToFdaEvidenceLevel(oncoKbLevel).FdaEvidenceLevel, Is.EqualTo(expected),
            $"FdaAlterationUtils.convertToFdaLevel maps {oncoKbLevel} to FDA {expected} (oncokb/oncokb, opened 2026-12-23)");
    }

    #endregion
}
