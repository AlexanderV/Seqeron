// MCP-ONCO-001 - MCP tool `is_standard_care_level` (delegates to OncologyAnalyzer.IsStandardCare(OncoKbLevel); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S143 / D143 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ACTION-001 - docs/Evidence/ONCO-ACTION-001-Evidence.md, tests/TestSpecs/ONCO-ACTION-001.md C1
// Source: Chakravarty D et al. (2017), JCO Precis Oncol 2017:1-16, and the OncoKB SOP v3 Therapeutic Levels
//   of Evidence: levels 1, 2 and R1 are standard care (FDA-recognized or standard-care biomarkers), while
//   3A, 3B, 4 and R2 are investigational or hypothetical; https://doi.org/10.1200/PO.17.00011
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IsStandardCareLevelTests
{
    #region is_standard_care_level

    // S143 - schema: the level is required and must be one of the documented OncoKB level names.
    [Test]
    public void IsStandardCareLevel_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IsStandardCareLevel("Level1"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IsStandardCareLevel(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.IsStandardCareLevel("Level9"));

            // U5 correction (B34): the level name is matched CASE-INSENSITIVELY, like every other
            // enumeration name of this server - Evidence D-3 ("enums are case-insensitive strings"),
            // TestSpec INV-8 and TestSpec S-4; the schema comment of every neighbouring actionability
            // fixture says "case-insensitive enum name" too. The replaced assertion demanded an exact-case
            // match and cited INV-6, which is the determinism invariant, not a naming rule.
            Assert.That(OncologyTools.IsStandardCareLevel("level1").IsStandardCare,
                Is.EqualTo(OncologyTools.IsStandardCareLevel("Level1").IsStandardCare),
                "Evidence D-3 / TestSpec INV-8: an enumeration name is matched case-insensitively");
        });
    }

    // D143 - ONCO-ACTION-001 C1 (OncoKB SOP v3): levels 1, 2 and R1 are standard care; 3A, 3B, 4 and R2 are
    // investigational or hypothetical, and None is not a level at all.
    [TestCase("Level1", true, TestName = "IsStandardCareLevel_Binding_Sop_Level1")]
    [TestCase("Level2", true, TestName = "IsStandardCareLevel_Binding_Sop_Level2")]
    [TestCase("R1", true, TestName = "IsStandardCareLevel_Binding_Sop_R1")]
    [TestCase("Level3A", false, TestName = "IsStandardCareLevel_Binding_Sop_Level3A")]
    [TestCase("Level3B", false, TestName = "IsStandardCareLevel_Binding_Sop_Level3B")]
    [TestCase("Level4", false, TestName = "IsStandardCareLevel_Binding_Sop_Level4")]
    [TestCase("R2", false, TestName = "IsStandardCareLevel_Binding_Sop_R2")]
    [TestCase("None", false, TestName = "IsStandardCareLevel_Binding_Sop_None")]
    public void IsStandardCareLevel_Binding_InvokesSuccessfully(string level, bool expected)
    {
        Assert.That(OncologyTools.IsStandardCareLevel(level).IsStandardCare, Is.EqualTo(expected),
            $"ONCO-ACTION-001 C1: OncoKB {level} standard-care grouping (SOP v3; Chakravarty et al. 2017)");
    }

    #endregion
}
