// MCP-ONCO-001 - MCP tool `filter_chip` (delegates to OncologyAnalyzer.FilterCHIP(IEnumerable<ChipVariant>, IEnumerable<ChipVariant>, IReadOnlyCollection<string>?, double, int, bool); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S100 / D100 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CHIP-001 - docs/Evidence/ONCO-CHIP-001-Evidence.md, tests/TestSpecs/ONCO-CHIP-001.md
// Source: Razavi et al. (2019), Nat Med 25:1928-1937 - a cfDNA variant also seen in the matched white-blood-cell sample is of clonal-haematopoiesis origin and is removed from the tumour call set; https://doi.org/10.1038/s41591-019-0652-7
// Source: Steensma et al. (2015), Blood 126(1):9-16 - clonal haematopoiesis of indeterminate potential is a somatic variant in a canonical CH driver gene at a VAF of at least 2%; https://doi.org/10.1182/blood-2015-03-631747
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class FilterChipTests
{
    #region filter_chip

    // S100 - schema: both variant lists are required; the minimum WBC alt-read count is positive.
    [Test]
    public void FilterChip_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FilterChip(Plasma(), WhiteBloodCells()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FilterChip(null!, WhiteBloodCells()));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FilterChip(Plasma(), null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.FilterChip(Plasma(), WhiteBloodCells(), minWbcAltReads: 0));
        });
    }

    // D100 - ONCO-CHIP-001 TestSpec M8: the EGFR variant is also present in the matched white-blood-cell
    // sample with supporting reads, so it is removed from the plasma call set (Razavi et al. 2019); the
    // TP53 variant, absent from the WBC sample, is kept.
    [Test]
    public void FilterChip_Binding_InvokesSuccessfully()
    {
        var kept = OncologyTools.FilterChip(Plasma(), WhiteBloodCells()).Variants;

        Assert.Multiple(() =>
        {
            Assert.That(kept.Select(v => v.Gene), Is.EqualTo(new[] { "TP53" }),
                "ONCO-CHIP-001 M8: the WBC-matched EGFR variant is removed (Razavi et al. 2019)");
            Assert.That(kept, Has.Count.LessThanOrEqualTo(Plasma().Length),
                "the filter returns a subset of the input");
        });
    }

    private static ChipVariantItem[] Plasma() =>
    [
        new("chr7", 55_191_822, "C", "T", "EGFR", 0.30, 300),
        new("chr17", 7_675_088, "C", "T", "TP53", 0.30, 300),
    ];

    private static ChipVariantItem[] WhiteBloodCells() =>
    [
        new("chr7", 55_191_822, "C", "T", "EGFR", 0.30, 300),
    ];

    #endregion
}
