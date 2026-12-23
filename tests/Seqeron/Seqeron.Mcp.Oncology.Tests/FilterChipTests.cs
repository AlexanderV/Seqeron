// MCP-ONCO-001 - MCP tool `filter_chip` (delegates to OncologyAnalyzer.FilterCHIP(IEnumerable<ChipVariant>, IEnumerable<ChipVariant>, IReadOnlyCollection<string>?, double, int, bool); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S100 / D100 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-CHIP-001 - docs/Evidence/ONCO-CHIP-001-Evidence.md, tests/TestSpecs/ONCO-CHIP-001.md
// Source: Razavi et al. (2019), Nat Med 25:1928-1937 - a cfDNA variant also seen in the matched white-blood-cell sample is of clonal-haematopoiesis origin and is removed from the tumour call set; https://doi.org/10.1038/s41591-019-0652-7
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
            Assert.Catch<ArgumentException>(() => OncologyTools.FilterChip(Plasma(), WhiteBloodCells(), minWbcAltReads: 0));
        });
    }

    // D100 - ONCO-CHIP-001 TestSpec M8: the KRAS variant is also present in the matched white-blood-cell
    // sample with supporting reads, so it is removed from the plasma call set (Razavi et al. 2019); the
    // EGFR variant, absent from the WBC sample and not a CHIP gene, is kept.
    //
    // NOTE (U5): this fixture asked for a retained TP53 variant at VAF 0.30. TP53 is one of the canonical
    // clonal-haematopoiesis driver genes of the bundled panel (Genovese et al. 2014, NEJM 371(26):2477-2487;
    // Steensma et al. 2015, Blood 126(1):9-16), so filter_chip's second rule - the CHIP heuristic, which
    // drops a variant in a CH driver gene at a VAF of at least 2 % even when the WBC sample is negative -
    // removes it as well. That behaviour is the backing unit's validated oracle
    // (OncologyAnalyzer_FilterCHIP_Tests.FilterCHIP_MixedPanel_OnlyTumorVariantRetained: EGFR retained,
    // DNMT3A removed by the heuristic, KRAS removed by the matched-WBC rule), so the retained variant here
    // is EGFR and the WBC-matched one is KRAS, exactly as in that oracle.
    [Test]
    public void FilterChip_Binding_InvokesSuccessfully()
    {
        var kept = OncologyTools.FilterChip(Plasma(), WhiteBloodCells()).Variants;

        Assert.Multiple(() =>
        {
            Assert.That(kept.Select(v => v.Gene), Is.EqualTo(new[] { "EGFR" }),
                "ONCO-CHIP-001 M8: the WBC-matched KRAS variant is removed (Razavi et al. 2019)");
            Assert.That(kept, Has.Count.LessThanOrEqualTo(Plasma().Length),
                "the filter returns a subset of the input");
        });
    }

    private static ChipVariantItem[] Plasma() =>
    [
        new("chr7", 55_191_822, "C", "T", "EGFR", 0.30, 300),
        new("chr12", 25_245_350, "C", "A", "KRAS", 0.20, 300),
    ];

    private static ChipVariantItem[] WhiteBloodCells() =>
    [
        new("chr12", 25_245_350, "C", "A", "KRAS", 0.18, 300),
    ];

    #endregion
}
