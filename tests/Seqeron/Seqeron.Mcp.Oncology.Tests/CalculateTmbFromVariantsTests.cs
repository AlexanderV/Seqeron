// MCP-ONCO-001 - MCP tool `calculate_tmb_from_variants` (delegates to OncologyAnalyzer.CalculateTMB(IEnumerable<TmbVariant>, double, TmbCountingRules); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S025 / D025 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-TMB-001 - docs/Evidence/ONCO-TMB-001-Evidence.md, tests/TestSpecs/ONCO-TMB-001.md
// Source: ONCO-TMB-001 TestSpec M10 (CalculateTMB from somatic calls) - only calls with somatic status count; Chalmers et al. 2017, Genome Medicine 9:34, https://doi.org/10.1186/s13073-017-0424-2
// Source: Chalmers et al. (2017) counting rules (Chalmers2017 preset) and FoundationOne CDx rules - the preset is selected by name, the library holds the constants (Evidence D-3)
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
            Assert.Catch<ArgumentException>(() => OncologyTools.CalculateTmbFromVariants(
                new[] { Variant("NonSynonymous") }, 1.0, "no_such_preset"));
            Assert.Catch<ArgumentException>(() => OncologyTools.CalculateTmbFromVariants(
                new[] { Variant("NonSynonymous") }, 0.0, "foundation_one_cdx"));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.CalculateTmbFromVariants(
                null!, 1.0, "foundation_one_cdx"));
        });
    }

    // D025 - ONCO-TMB-001 / FDA SSED P170019/S016: the FoundationOne CDx rules count BOTH synonymous and
    // non-synonymous substitutions and indels at VAF >= 5 % and remove germline and known-driver variants.
    // So of 3 somatic non-synonymous + 1 germline + 1 synonymous variant, 4 are counted over 1.0 Mb = 4.0
    // mut/Mb. (Only the non_synonymous_exome preset drops synonymous variants, Marcus et al. 2021.)
    [Test]
    public void CalculateTmbFromVariants_Binding_InvokesSuccessfully()
    {
        var variants = new[]
        {
            Variant("NonSynonymous"), Variant("NonSynonymous"), Variant("NonSynonymous"),
            Variant("NonSynonymous", germline: true), Variant("Synonymous"),
        };

        Assert.Multiple(() =>
        {
            Assert.That(
                OncologyTools.CalculateTmbFromVariants(variants, 1.0, "foundation_one_cdx").TmbPerMb,
                Is.EqualTo(4.0).Within(1e-10),
                "FDA SSED P170019/S016: FoundationOne CDx counts synonymous variants too, germline excluded");
            Assert.That(
                OncologyTools.CalculateTmbFromVariants(variants, 1.0, "non_synonymous_exome").TmbPerMb,
                Is.EqualTo(3.0).Within(1e-10),
                "Marcus et al. 2021: the whole-exome convention counts non-synonymous variants only");
        });
    }

    #endregion
}
