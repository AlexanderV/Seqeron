// MCP-ONCO-001 - MCP tool `assess_sample_actionability` (delegates to OncologyAnalyzer.AssessSampleActionability(IEnumerable<AnnotatedSampleVariant>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S012 / D012 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ACTION-001 - docs/Evidence/ONCO-ACTION-001-Evidence.md, tests/TestSpecs/ONCO-ACTION-001.md
// Source: oncokb-annotator AnnotatorCore.process_clinical_data (opened: raw.githubusercontent.com/oncokb/oncokb-annotator/master/AnnotatorCore.py, accessed 2026-12-23) - the per-sample summary counts each input row in #MUTATIONS, counts DISTINCT variants for the sensitive and resistance tallies, counts rows for the diagnostic and prognostic tallies, and takes the highest level with get_highest_tx_level / get_highest_dxpx_level; https://github.com/oncokb/oncokb-annotator
// Source: oncokb/oncokb LevelUtils (opened: raw.githubusercontent.com/oncokb/oncokb/master/core/src/main/java/org/mskcc/cbio/oncokb/util/LevelUtils.java, accessed 2026-12-23) PUBLIC_LEVELS / compareLevel, and the oncokb-annotator README HIGHEST_LEVEL order - the combined therapeutic order is R1 > 1 > 2 > 3A > 3B > 4 > R2, and None ranks below every leveled value; https://www.oncokb.org/levels
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class AssessSampleActionabilityTests
{
    #region assess_sample_actionability

    // S012 - schema: the variant list is required and every level is a case-insensitive enum name.
    [Test]
    public void AssessSampleActionability_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.AssessSampleActionability(SampleVariants()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.AssessSampleActionability(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.AssessSampleActionability(new[]
            {
                new AnnotatedSampleVariantItem(new VariantActionabilityInputItem("BRAF", "p.V600E", []), "Dx9", "None"),
            }));
        });
    }

    // D012 (ASM-9 closed at U4) - oncokb-annotator AnnotatorCore.process_clinical_data, read from the published
    // source: #MUTATIONS counts input ROWS (3), the sensitive and resistance tallies count DISTINCT variants
    // (1 each: BRAF p.V600E appears twice but is one variant; EGFR p.T790M carries the R1), the diagnostic and
    // prognostic tallies count rows carrying such a level (1 each), and the highest levels come from
    // get_highest_tx_level / get_highest_dxpx_level - R1 over the combined order, Level1 for sensitivity,
    // Dx2 and Px1 for the implications.
    [Test]
    public void AssessSampleActionability_Binding_InvokesSuccessfully()
    {
        var sample = OncologyTools.AssessSampleActionability(SampleVariants());

        Assert.Multiple(() =>
        {
            Assert.That(sample.HighestLevel, Is.EqualTo("R1"),
                "AnnotatorCore get_highest_tx_level over the combined order R1 > 1 > 2 > 3A > 3B > 4 > R2");
            Assert.That(sample.HighestSensitiveLevel, Is.EqualTo("Level1"),
                "AnnotatorCore: the highest sensitivity level of the sample (oncokb-annotator, opened 2026-12-23)");
            Assert.That(sample.HighestResistanceLevel, Is.EqualTo("R1"),
                "AnnotatorCore: LEVEL_R* rows feed the resistance tally");
            Assert.That(sample.HighestDiagnosticLevel, Is.EqualTo("Dx2"),
                "AnnotatorCore get_highest_dxpx_level over the diagnostic levels");
            Assert.That(sample.HighestPrognosticLevel, Is.EqualTo("Px1"),
                "AnnotatorCore get_highest_dxpx_level over the prognostic levels");
            Assert.That(sample.SensitiveVariantCount, Is.EqualTo(1),
                "AnnotatorCore: sample_tx_sensitive_count is keyed by VARIANT, so the repeated BRAF row counts once");
            Assert.That(sample.ResistanceVariantCount, Is.EqualTo(1),
                "AnnotatorCore: sample_tx_resistance_count is keyed by variant");
            Assert.That(sample.DiagnosticVariantCount, Is.EqualTo(1),
                "AnnotatorCore: samplemutationswithdiagnosis appends one entry per ROW with a diagnostic level");
            Assert.That(sample.PrognosticVariantCount, Is.EqualTo(1), "AnnotatorCore: one row with a prognostic level");
            Assert.That(sample.VariantCount, Is.EqualTo(3),
                "AnnotatorCore: #MUTATIONS counts input rows, not distinct variants");
        });
    }

    // Dataset derived from AnnotatorCore.process_clinical_data: three rows, two of them the same BRAF variant.
    private static AnnotatedSampleVariantItem[] SampleVariants() =>
    [
        new(new VariantActionabilityInputItem("BRAF", "p.V600E", [new("vemurafenib", "Level1")]), "None", "None"),
        new(new VariantActionabilityInputItem("BRAF", "p.V600E", [new("dabrafenib", "Level1")]), "None", "None"),
        new(new VariantActionabilityInputItem("EGFR", "p.T790M", [new("gefitinib", "R1")]), "Dx2", "Px1"),
    ];

    #endregion
}
