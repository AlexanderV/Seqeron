// MCP-ONCO-001 - MCP tool `calculate_tmb_from_variants` (delegates to OncologyAnalyzer.CalculateTMB(IEnumerable<TmbVariant>, double, TmbCountingRules); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S025 / D025 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-TMB-001 - docs/Evidence/ONCO-TMB-001-Evidence.md, tests/TestSpecs/ONCO-TMB-001.md
// Source: ONCO-TMB-001 TestSpec M10 (CalculateTMB from somatic calls) - only calls with somatic status count; Chalmers et al. 2017, Genome Medicine 9:34, https://doi.org/10.1186/s13073-017-0424-2
// Source: Chalmers et al. (2017) counting rules (Chalmers2017 preset) and FoundationOne CDx rules - the preset is selected by name, the library holds the constants (Evidence D-3)
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class CalculateTmbFromVariantsTests
{
    #region calculate_tmb_from_variants

    private static TmbVariantItem Variant(string effect, bool germline = false, bool driver = false) =>
        new(effect, 0.25, germline, driver);

    // S025 - schema: the counting-rule preset is a case-insensitive name; an unknown name lists the
    // allowed presets (Evidence D-3, INV-8).
    [Test]
    public void CalculateTmbFromVariants_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.CalculateTmbFromVariants(
            new[] { Variant("NonSynonymous") }, 1.0, "foundation_one_cdx"));
        Assert.DoesNotThrow(() => OncologyTools.CalculateTmbFromVariants(
            new[] { Variant("NonSynonymous") }, 1.0, "CHALMERS_2017"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.CalculateTmbFromVariants(
                new[] { Variant("NonSynonymous") }, 1.0, "no_such_preset"));
            Assert.Throws<ArgumentException>(() => OncologyTools.CalculateTmbFromVariants(
                new[] { Variant("NonSynonymous") }, 0.0, "foundation_one_cdx"));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CalculateTmbFromVariants(
                null!, 1.0, "foundation_one_cdx"));
        });
    }

    // D025 - ONCO-TMB-001 TestSpec M10 (same data through the variant-level overload): 3 counted
    // non-synonymous somatic variants + 1 germline + 1 synonymous over 1.0 Mb = 3.0 mut/Mb under the
    // FoundationOne CDx rules (germline excluded, synonymous not counted).
    [Test]
    public void CalculateTmbFromVariants_Binding_InvokesSuccessfully()
    {
        var variants = new[]
        {
            Variant("NonSynonymous"), Variant("NonSynonymous"), Variant("NonSynonymous"),
            Variant("NonSynonymous", germline: true), Variant("Synonymous"),
        };

        Assert.That(
            OncologyTools.CalculateTmbFromVariants(variants, 1.0, "foundation_one_cdx").TmbPerMb,
            Is.EqualTo(3.0).Within(1e-10),
            "ONCO-TMB-001 M10: only the three counted somatic non-synonymous variants / 1.0 Mb");
    }

    #endregion
}
