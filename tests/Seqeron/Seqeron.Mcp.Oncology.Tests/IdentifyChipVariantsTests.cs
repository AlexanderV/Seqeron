// MCP-ONCO-001 - MCP tool `identify_chip_variants` (delegates to OncologyAnalyzer.IdentifyCHIPVariants(IEnumerable<ChipVariant>, IReadOnlyCollection<string>?, double, bool); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S126 / D126 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CHIP-001 - docs/Evidence/ONCO-CHIP-001-Evidence.md, tests/TestSpecs/ONCO-CHIP-001.md
// Source: Steensma et al. (2015), Blood 126(1):9-16 - clonal haematopoiesis of indeterminate potential is a somatic variant in a canonical CH driver gene at a VAF of at least 2%; https://doi.org/10.1182/blood-2015-03-631747
//
// NOTE (U5): the argument-domain assertions use Assert.Catch<ArgumentException>, not Assert.Throws. The
// backing unit raises ArgumentOutOfRangeException - an ArgumentException - wherever a value is out of its
// documented range, and the tool delegates without re-wrapping it (no logic of its own); NUnit's
// Assert.Throws demands the exact type, Assert.Catch accepts the documented type or a derived one.
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IdentifyChipVariantsTests
{
    #region identify_chip_variants

    // S126 - schema: the variant list is required, the minimum VAF is a fraction and gene names are
    // non-empty.
    [Test]
    public void IdentifyChipVariants_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IdentifyChipVariants(Variants()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IdentifyChipVariants(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.IdentifyChipVariants(Variants(), minVaf: 1.5));
        });
    }

    // D126 - ONCO-CHIP-001 M1-M4 (Steensma et al. 2015): a canonical CH driver gene at VAF >= 0.02 is CHIP.
    // DNMT3A at 0.05 and TET2 at 0.02 are flagged; DNMT3A at 0.01 is below the 2% cut-off and EGFR is not
    // a canonical CH driver gene.
    [Test]
    public void IdentifyChipVariants_Binding_InvokesSuccessfully()
    {
        var flagged = OncologyTools.IdentifyChipVariants(Variants()).Variants;

        Assert.Multiple(() =>
        {
            Assert.That(flagged.Select(v => v.Gene), Is.EqualTo(new[] { "DNMT3A", "TET2" }),
                "ONCO-CHIP-001 M1-M4: canonical CH driver genes at VAF >= 2% (Steensma et al. 2015)");
            Assert.That(flagged.Select(v => v.Vaf), Is.EqualTo(new[] { 0.05, 0.02 }).Within(1e-10),
                "ONCO-CHIP-001 M4: the 2% cut-off is inclusive");
        });
    }

    private static ChipVariantItem[] Variants() =>
    [
        new("chr2", 25_457_242, "C", "T", "DNMT3A", 0.05),  // M1: flagged
        new("chr2", 25_457_243, "C", "T", "DNMT3A", 0.01),  // M2: below the 2% cut-off
        new("chr7", 55_191_822, "C", "T", "EGFR", 0.30),    // M3: not a CH driver gene
        new("chr4", 105_235_000, "C", "T", "TET2", 0.02),   // M4: at the cut-off -> flagged
    ];

    #endregion
}
