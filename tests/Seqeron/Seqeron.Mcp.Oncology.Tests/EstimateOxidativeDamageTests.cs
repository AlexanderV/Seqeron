// MCP-ONCO-001 - MCP tool `estimate_oxidative_damage` (delegates to OncologyAnalyzer.EstimateDamage(IEnumerable<string>, IEnumerable<string>, DamageEstimationOptions?); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S086 / D086 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-ARTIFACT-001 - docs/Evidence/ONCO-ARTIFACT-001-Evidence.md, tests/TestSpecs/ONCO-ARTIFACT-001.md R3
// Source: Ettwiller Damage-estimator `estimate_damage.pl` (reference implementation): per substitution family
//   the read-oriented counts of read 1 and read 2 are turned into a frequency over the reference-base totals
//   and GIV(X) = freq(X) / freq(revcomp X); https://github.com/Ettwiller/Damage-estimator
// Source: Chen L. et al. (2017), Science 355:752-756; https://www.science.org/doi/10.1126/science.aai8690
// The expected rows are the ONCO-ARTIFACT-001 R3 oracle printed by estimate_damage.pl on exactly the mpileup
// lines of DamageEstimatorPileupData, not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class EstimateOxidativeDamageTests
{
    #region estimate_oxidative_damage

    // S086 - schema: both mpileup tracks are required (an empty pair is a valid empty result) and the
    // coverage window of the options may not be inverted.
    [Test]
    public void EstimateOxidativeDamage_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EstimateOxidativeDamage(
            DamageEstimatorPileupData.Read1Mpileup(), DamageEstimatorPileupData.Read2Mpileup()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimateOxidativeDamage(null!, []));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimateOxidativeDamage([], null!));
            Assert.That(OncologyTools.EstimateOxidativeDamage([], []).Estimates, Is.Empty,
                "no pileup line is no damage row (Damage-estimator prints nothing)");
            Assert.Throws<ArgumentException>(() => OncologyTools.EstimateOxidativeDamage(
                DamageEstimatorPileupData.Read1Mpileup(),
                DamageEstimatorPileupData.Read2Mpileup(),
                minCoverageLimit: 500,
                maxCoverageLimit: 18), "an inverted coverage window selects nothing");
        });
    }

    // D086 - ONCO-ARTIFACT-001 R3: with the Damage-estimator defaults the two synthetic mpileup tracks give
    // eight substitution rows; the oxidation pair G_T / C_A carries GIV 1.3125 and 0.761904761904762 and the
    // FFPE pair C_T / G_A carries 0.914285714285714 and 1.09375 (estimate_damage.pl oracle).
    [Test]
    public void EstimateOxidativeDamage_Binding_InvokesSuccessfully()
    {
        var rows = OncologyTools.EstimateOxidativeDamage(
            DamageEstimatorPileupData.Read1Mpileup(), DamageEstimatorPileupData.Read2Mpileup()).Estimates;

        Assert.That(rows.Select(r => r.VariantType),
            Is.EqualTo(new[] { "A_A", "C_A", "C_C", "C_T", "G_A", "G_G", "G_T", "T_T" }),
            "ONCO-ARTIFACT-001 R3: the substitution families printed by estimate_damage.pl, in its order");
        Assert.Multiple(() =>
        {
            AssertRow(rows, "G_T", count: 12, frequency: 0.1875, giv: 1.3125);
            AssertRow(rows, "C_A", count: 10, frequency: 0.142857142857143, giv: 0.761904761904762);
            AssertRow(rows, "C_T", count: 6, frequency: 0.0857142857142857, giv: 0.914285714285714);
            AssertRow(rows, "G_A", count: 6, frequency: 0.09375, giv: 1.09375);
        });
    }

    // D086 / ONCO-ARTIFACT-001 R3 with the custom filters of the reference run
    // (--qualityscore 25 --min_coverage_limit 18 --max_coverage_limit 500): six rows, C_T at GIV
    // 2.26470588235294 (above the damaged-library threshold 1.5) and G_A at 0.441558441558442.
    [Test]
    public void EstimateOxidativeDamage_Binding_CustomFiltersMatchTheReferenceRun()
    {
        var rows = OncologyTools.EstimateOxidativeDamage(
            DamageEstimatorPileupData.Read1Mpileup(),
            DamageEstimatorPileupData.Read2Mpileup(),
            qualityScore: 25,
            minCoverageLimit: 18,
            maxCoverageLimit: 500).Estimates;

        Assert.That(rows.Select(r => r.VariantType),
            Is.EqualTo(new[] { "C_A", "C_C", "C_T", "G_A", "G_G", "G_T" }),
            "ONCO-ARTIFACT-001 R3: the families that survive the custom filters (estimate_damage.pl)");
        Assert.Multiple(() =>
        {
            AssertRow(rows, "C_T", count: 11, frequency: 0.107843137254902, giv: 2.26470588235294);
            AssertRow(rows, "G_A", count: 2, frequency: 0.0476190476190476, giv: 0.441558441558442);
            AssertRow(rows, "G_T", count: 7, frequency: 0.166666666666667, giv: 1.21428571428571);
        });
    }

    private static void AssertRow(
        IReadOnlyList<GivEstimateResult> rows, string variantType, long count, double frequency, double giv)
    {
        var row = rows.Single(r => r.VariantType == variantType);
        Assert.That(row.Count, Is.EqualTo(count),
            $"ONCO-ARTIFACT-001 R3: {variantType} read count (estimate_damage.pl oracle)");
        Assert.That(row.Frequency, Is.EqualTo(frequency).Within(1e-12),
            $"ONCO-ARTIFACT-001 R3: {variantType} frequency over the reference-base totals (estimate_damage.pl)");
        Assert.That(row.GivScore, Is.EqualTo(giv).Within(1e-12),
            $"ONCO-ARTIFACT-001 R3: {variantType} GIV = freq(X)/freq(revcomp X) (Chen et al. 2017)");
    }

    #endregion
}
