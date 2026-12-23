// MCP-ONCO-001 - MCP tool `filter_germline_variants` (delegates to OncologyAnalyzer.FilterGermlineVariants(IEnumerable<VariantObservation>, double, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S101 / D101 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SOMATIC-001 - docs/Evidence/ONCO-SOMATIC-001-Evidence.md, tests/TestSpecs/ONCO-SOMATIC-001.md
// Source: Saunders et al. (2012), Strelka, Bioinformatics 28(14):1811-1817, https://doi.org/10.1093/bioinformatics/bts271 (tumour/normal somatic calling)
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
public sealed class FilterGermlineVariantsTests
{
    #region filter_germline_variants

    private static VariantObservationItem Somatic => new("chr7", 140753336, "A", "T", 25, 100, 0, 100);

    private static VariantObservationItem Germline => new("chr1", 100, "C", "G", 48, 100, 50, 100);

    // S101 - schema: the variant list is required; thresholds stay fractions.
    [Test]
    public void FilterGermlineVariants_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FilterGermlineVariants(new[] { Somatic, Germline }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FilterGermlineVariants(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.FilterGermlineVariants(new[] { Somatic }, tumorVafThreshold: -0.1));
        });
    }

    // D101 - ONCO-SOMATIC-001 M1/M2: of the two variants above only the somatic one survives the filter.
    [Test]
    public void FilterGermlineVariants_Binding_InvokesSuccessfully()
    {
        var kept = OncologyTools.FilterGermlineVariants(new[] { Somatic, Germline }).Calls;

        Assert.Multiple(() =>
        {
            Assert.That(kept, Has.Count.EqualTo(1),
                "ONCO-SOMATIC-001 M1/M2: the germline variant is removed");
            Assert.That(kept[0].Status, Is.EqualTo("Somatic"), "ONCO-SOMATIC-001 M1");
            Assert.That(kept[0].Variant.Position, Is.EqualTo(140753336), "the surviving call is the somatic one");
        });
    }

    #endregion
}
