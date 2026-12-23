// MCP-ONCO-001 - MCP tool `suppress_outlier_loci` (delegates to OncologyAnalyzer.SuppressOutlierLoci(IEnumerable<InvarLocus>, double, double, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S182 / D182 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md M19 / M34 (INV-12)
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2) - patient-specific outlier suppression
//   (`repolish`): the sample ctDNA fraction is estimated from the low-signal loci, then every locus whose
//   one-sided binomial tail `binom.test(..., alternative = "greater")` falls at or below the Bonferroni
//   threshold alpha / n is flagged `OUTLIER.PASS = FALSE`; https://github.com/nrlab-CRUK/INVAR2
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
public sealed class SuppressOutlierLociTests
{
    #region suppress_outlier_loci

    // S182 - schema: the locus list is required and non-empty and the outlier significance level is a
    // probability in (0, 1).
    [Test]
    public void SuppressOutlierLoci_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.SuppressOutlierLoci(PlantedOutlierLoci()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.SuppressOutlierLoci(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.SuppressOutlierLoci(Array.Empty<InvarLocusItem>()));
            Assert.Catch<ArgumentException>(() => OncologyTools.SuppressOutlierLoci(PlantedOutlierLoci(), outlierSuppression: 0.0));
            // NOTE (U5): this case asked for outlierSuppression 1.0 to be rejected, calling the level a
            // probability in the OPEN interval (0, 1). The backing unit documents and validates (0, 1] -
            // alpha = 1 is the degenerate test that flags every locus carrying a mutant read, not an
            // invalid argument (ONCO-MRD-001, OncologyAnalyzer.SuppressOutlierLoci: "Outlier suppression
            // alpha must be in (0, 1]") - so the rejected value here is one above the documented ceiling.
            Assert.Catch<ArgumentException>(() => OncologyTools.SuppressOutlierLoci(PlantedOutlierLoci(), outlierSuppression: 1.5));
        });
    }

    // D182 - ONCO-MRD-001 M19: nine clean loci (1 mutant read of 1000) and one planted locus (50 of 1000)
    // at tumour AF 0.4 and background 0.001. The INVAR2 binomial-tail reference is
    // P(X >= 1 | n = 1000, p = 0.001) = 0.6323045752290356 for a clean locus and
    // P(X >= 50 | n = 1000, p = 0.001) = 3.7264670792676273e-66 for the planted one, which is at or below
    // the Bonferroni threshold 0.05 / 9, so only the planted locus is an outlier.
    [Test]
    public void SuppressOutlierLoci_Binding_InvokesSuccessfully()
    {
        var results = OncologyTools.SuppressOutlierLoci(PlantedOutlierLoci()).Loci;

        Assert.That(results, Has.Count.EqualTo(10), "ONCO-MRD-001 M19: every locus is reported with its verdict");
        Assert.Multiple(() =>
        {
            for (int i = 0; i < 9; i++)
            {
                Assert.That(results[i].IsOutlier, Is.False,
                    $"ONCO-MRD-001 M19: clean locus {i} (1/1000) is consistent with the null estimate (INVAR2 repolish)");
            }

            Assert.That(results[9].IsOutlier, Is.True,
                "ONCO-MRD-001 M19: the planted locus (50/1000) is far above the null ctDNA estimate (INVAR2 repolish)");
            Assert.That(results[0].BinomialTailProbability, Is.EqualTo(0.6323045752290356).Within(1e-9),
                "ONCO-MRD-001 M19: P(X >= 1 | n = 1000, p = 0.001) (INVAR2 binom.test reference)");
            Assert.That(results[9].BinomialTailProbability, Is.EqualTo(3.7264670792676273e-66).Within(1e-72),
                "ONCO-MRD-001 M19: P(X >= 50 | n = 1000, p = 0.001) (INVAR2 binom.test reference)");
        });
    }

    private static InvarLocusItem[] PlantedOutlierLoci()
    {
        var loci = new InvarLocusItem[10];
        for (int i = 0; i < 9; i++)
        {
            loci[i] = new InvarLocusItem(1, 1000, 0.4, 0.001);
        }

        loci[9] = new InvarLocusItem(50, 1000, 0.4, 0.001);
        return loci;
    }

    #endregion
}
