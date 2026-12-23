// MCP-ONCO-001 - MCP tool `integrated_mutant_allele_fraction` (delegates to OncologyAnalyzer.IntegratedMutantAlleleFractionV2(IEnumerable<InvarLocus>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S135 / D135 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md M9-M11, M26
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2), R/4_detection/generalisedLikelihoodRatioTest.R
//   `calculateIMAFv2`: the loci of one mutation context are pooled, the context background is subtracted with
//   `pmax(0, .)` and the per-context values are averaged weighted by depth; https://github.com/nrlab-CRUK/INVAR2
// Source: Wan et al. (2020), Sci Transl Med 12(548):eaaz8084 (INVAR integrated mutant allele fraction);
//   https://www.science.org/doi/10.1126/scitranslmed.aaz8084
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class IntegratedMutantAlleleFractionTests
{
    #region integrated_mutant_allele_fraction

    // S135 - schema: the locus list is required; alt reads may not exceed the depth and the tumour allele
    // fraction and background error rate are fractions (INVAR2: 0 <= e < 1, 0 <= AF <= 1).
    [Test]
    public void IntegratedMutantAlleleFraction_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.IntegratedMutantAlleleFraction(TwoLociAboveBackground()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.IntegratedMutantAlleleFraction(null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.IntegratedMutantAlleleFraction(
                [new InvarLocusItem(1001, 1000, 0.5, 0.01)]), "more mutant reads than depth is impossible");
            Assert.Throws<ArgumentException>(() => OncologyTools.IntegratedMutantAlleleFraction(
                [new InvarLocusItem(50, 1000, 1.5, 0.01)]), "a tumour allele fraction above 1 is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.IntegratedMutantAlleleFraction(
                [new InvarLocusItem(50, 1000, 0.5, 1.0)]), "a background error rate of 1 is invalid (INVAR2: e < 1)");
        });
    }

    // D135 - ONCO-MRD-001 M9: two loci above background, each depth 1000 - VAF 50/1000 = 0.05 and
    // 20/1000 = 0.02 against background 0.01 subtract to 0.04 and 0.01, so the depth-weighted mean is
    // (0.04*1000 + 0.01*1000)/2000 = 0.025 (INVAR2 `calculateIMAFv2`).
    [Test]
    public void IntegratedMutantAlleleFraction_Binding_InvokesSuccessfully()
    {
        Assert.That(OncologyTools.IntegratedMutantAlleleFraction(TwoLociAboveBackground()).IntegratedMutantAlleleFraction,
            Is.EqualTo(0.025).Within(1e-12),
            "ONCO-MRD-001 M9: weighted.mean(pmax(0, VAF - bg), depth) = (0.04*1000 + 0.01*1000)/2000 = 0.025 (INVAR2 calculateIMAFv2)");
    }

    // D135 / ONCO-MRD-001 M10 + M11: `pmax(0, .)` clamps a locus at or below its background to zero, so a
    // pure-background sample reports no ctDNA burden at all.
    [Test]
    public void IntegratedMutantAlleleFraction_Binding_BelowBackgroundContributesZero()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.IntegratedMutantAlleleFraction(
                    [new InvarLocusItem(50, 1000, 0.5, 0.01), new InvarLocusItem(5, 1000, 0.5, 0.01)])
                .IntegratedMutantAlleleFraction,
                Is.EqualTo(0.02).Within(1e-12),
                "ONCO-MRD-001 M10: the below-background locus subtracts to 0 => 0.04*1000/2000 = 0.02 (INVAR2 pmax)");
            Assert.That(OncologyTools.IntegratedMutantAlleleFraction(
                    [new InvarLocusItem(1, 1000, 0.5, 0.001), new InvarLocusItem(1, 1000, 0.5, 0.001)])
                .IntegratedMutantAlleleFraction,
                Is.EqualTo(0.0).Within(1e-12),
                "ONCO-MRD-001 M11: VAF == background at every locus => IMAFv2 = 0 (INVAR2 background subtraction)");
        });
    }

    private static InvarLocusItem[] TwoLociAboveBackground() =>
    [
        new(50, 1000, 0.5, 0.01),
        new(20, 1000, 0.5, 0.01),
    ];

    #endregion
}
