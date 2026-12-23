// MCP-ONCO-001 - MCP tool `variant_allele_fraction` (delegates to OncologyAnalyzer.CalculateVAF(int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S187 / D187 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-VAF-001 - docs/Evidence/ONCO-VAF-001-Evidence.md, tests/TestSpecs/ONCO-VAF-001.md
// Source: GATK Mutect2 FAQ / AlleleFraction - VAF = alt reads / total reads at the site; https://gatk.broadinstitute.org/hc/en-us/articles/360050722212-FAQ-for-Mutect2
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class VariantAlleleFractionTests
{
    #region variant_allele_fraction

    // S187 - schema: read counts are non-negative and alt may not exceed total; 0/0 is undefined and is
    // reported as null, not as NaN (INV-7, JSON has no NaN).
    [Test]
    public void VariantAlleleFraction_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.VariantAlleleFraction(25, 100));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.VariantAlleleFraction(-1, 100));
            Assert.Throws<ArgumentException>(() => OncologyTools.VariantAlleleFraction(101, 100),
                "more alt reads than total reads is impossible");
            Assert.That(OncologyTools.VariantAlleleFraction(0, 0).VariantAlleleFraction, Is.Null,
                "0/0 is undefined; JSON has no NaN (INV-7)");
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
