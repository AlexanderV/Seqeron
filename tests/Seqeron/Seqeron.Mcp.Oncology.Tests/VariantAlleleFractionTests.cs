// MCP-ONCO-001 - MCP tool `variant_allele_fraction` (delegates to OncologyAnalyzer.CalculateVAF(int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S187 / D187 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-VAF-001 - docs/Evidence/ONCO-VAF-001-Evidence.md, tests/TestSpecs/ONCO-VAF-001.md
// Source: GATK Mutect2 FAQ / AlleleFraction - VAF = alt reads / total reads at the site; https://gatk.broadinstitute.org/hc/en-us/articles/360050722212-FAQ-for-Mutect2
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
public sealed class VariantAlleleFractionTests
{
    #region variant_allele_fraction

    // S187 - schema: read counts are non-negative and alt may not exceed total; a site with no covering read
    // is reported as 0, the documented no-coverage convention of the backing unit.
    [Test]
    public void VariantAlleleFraction_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.VariantAlleleFraction(25, 100));
        Assert.Multiple(() =>
        {
            Assert.Catch<ArgumentException>(() => OncologyTools.VariantAlleleFraction(-1, 100));
            Assert.Catch<ArgumentException>(() => OncologyTools.VariantAlleleFraction(101, 100),
                "more alt reads than total reads is impossible");
            Assert.That(OncologyTools.VariantAlleleFraction(0, 0).VariantAlleleFraction, Is.EqualTo(0.0),
                "ONCO-VAF-001 corner case: \"totalReads = 0 => VAF undefined (0/0); treated as 0 "
                + "(no coverage)\" (tests/TestSpecs/ONCO-VAF-001.md section 1.3, GATK AlleleFraction). "
                + "The backing unit returns a defined 0, so the tool - which delegates and adds no logic - "
                + "reports 0; INV-7 applies to the values the library leaves undefined (NaN), not to this one");
        });
    }

    // D187 - ONCO-VAF-001 M1-M4: AF = alt / total (GATK Mutect2 allele-fraction definition).
    [Test]
    public void VariantAlleleFraction_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.VariantAlleleFraction(25, 100).VariantAlleleFraction,
                Is.EqualTo(0.25).Within(1e-10), "ONCO-VAF-001 M1: 25/100 = 0.25 (GATK Mutect2 AF)");
            Assert.That(OncologyTools.VariantAlleleFraction(10, 10).VariantAlleleFraction,
                Is.EqualTo(1.0).Within(1e-10), "ONCO-VAF-001 M2: 10/10 = 1.0");
            Assert.That(OncologyTools.VariantAlleleFraction(0, 10).VariantAlleleFraction,
                Is.EqualTo(0.0).Within(1e-10), "ONCO-VAF-001 M3: 0/10 = 0.0");
        });
    }

    #endregion
}
