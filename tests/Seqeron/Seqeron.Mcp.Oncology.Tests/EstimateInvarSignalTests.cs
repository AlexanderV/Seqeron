// MCP-ONCO-001 - MCP tool `estimate_invar_signal` (delegates to OncologyAnalyzer.EstimateInvarSignal(IEnumerable<InvarLocus>, double); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S083 / D083 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-MRD-001 - docs/Evidence/ONCO-MRD-001-Evidence.md, tests/TestSpecs/ONCO-MRD-001.md M12-M14
// Source: INVAR2 reference implementation (nrlab-CRUK/INVAR2), R/shared/detectionFunctions.R - `calc_log_likelihood`,
//   `estimate_p_EM` (initial p 0.01, 200 iterations) and `calc_likelihood_ratio` (LR = logL(p-hat) - logL(0),
//   one row per read, DP = 1); re-opened 2026-12-23 at
//   https://raw.githubusercontent.com/nrlab-CRUK/INVAR2/master/R/shared/detectionFunctions.R
// Source: Wan et al. (2020), Sci Transl Med 12(548):eaaz8084 (INVAR); https://www.science.org/doi/10.1126/scitranslmed.aaz8084
// The expected numbers below are the R-locked oracle of ONCO-MRD-001 M12-M14 (original INVAR2 R code), not a
// run of this library.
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
public sealed class EstimateInvarSignalTests
{
    #region estimate_invar_signal

    // S083 - schema: the locus list is required, at least one locus must be informative (tumour AF > 0),
    // the detection threshold is non-negative and the per-locus fractions are in range.
    [Test]
    public void EstimateInvarSignal_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.EstimateInvarSignal(UniformLoci(50, 5, 1000, 0.4, 0.001)));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.EstimateInvarSignal(null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateInvarSignal(UniformLoci(2, 0, 1000, 0.0, 0.001)),
                "no informative locus: INVAR only uses loci with tumour AF > 0");
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateInvarSignal(
                UniformLoci(2, 5, 1000, 1.5, 0.001)), "a tumour allele fraction above 1 is invalid");
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateInvarSignal(
                UniformLoci(2, 5, 1000, 0.4, 1.0)), "INVAR2 requires a background error rate below 1");
            Assert.Catch<ArgumentException>(() => OncologyTools.EstimateInvarSignal(
                UniformLoci(2, 5, 1000, 0.4, 0.001), detectionThreshold: -1.0));
        });
    }

    // D083 - ONCO-MRD-001 M13: 50 loci with 5 mutant reads per 1000, tumour AF 0.4 and background 0.001
    // (an injected ctDNA fraction of 1 %) give the INVAR2 reference p-hat 0.010020040080160301 and the
    // per-read GLRT statistic 0.004055208279659564, and the sample is detected.
    [Test]
    public void EstimateInvarSignal_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.EstimateInvarSignal(UniformLoci(50, 5, 1000, 0.4, 0.001));

        Assert.Multiple(() =>
        {
            Assert.That(result.EstimatedTumorFraction, Is.EqualTo(0.010020040080160301).Within(1e-12),
                "ONCO-MRD-001 M13: INVAR2 estimate_p_EM recovers the injected 1 % ctDNA fraction");
            Assert.That(result.LikelihoodRatio, Is.EqualTo(0.004055208279659564).Within(1e-13),
                "ONCO-MRD-001 M13: INVAR2 calc_likelihood_ratio per-read GLRT statistic");
            Assert.That(result.Detected, Is.True,
                "ONCO-MRD-001 M13: a positive GLRT statistic at the default threshold 0 is a detection");
            Assert.That(result.LocusCount, Is.EqualTo(50),
                "ONCO-MRD-001 M13: all 50 loci are informative (tumour AF > 0)");
        });
    }

    // D083 / ONCO-MRD-001 M12: mutant reads at exactly the background rate (1 per 1000, e = 0.001) leave
    // no ctDNA evidence - the INVAR2 reference gives p-hat 3.2757161125010135e-05 and LR
    // -8.4846956774700666e-08, and the sample is not detected.
    [Test]
    public void EstimateInvarSignal_Binding_PureBackgroundIsNotDetected()
    {
        var result = OncologyTools.EstimateInvarSignal(UniformLoci(50, 1, 1000, 0.4, 0.001));

        Assert.Multiple(() =>
        {
            Assert.That(result.EstimatedTumorFraction, Is.EqualTo(3.2757161125010135e-05).Within(1e-15),
                "ONCO-MRD-001 M12: pure-background reads leave p-hat at ~0 (INVAR2 estimate_p_EM)");
            Assert.That(result.LikelihoodRatio, Is.EqualTo(-8.4846956774700666e-08).Within(1e-13),
                "ONCO-MRD-001 M12: pure background gives no likelihood gain over p = 0 (INVAR2)");
            Assert.That(result.Detected, Is.False,
                "ONCO-MRD-001 M12: a non-positive GLRT statistic is not a detection");
        });
    }

    private static InvarLocusItem[] UniformLoci(int count, int altReads, int totalReads, double tumorAf, double background)
    {
        var loci = new InvarLocusItem[count];
        for (int i = 0; i < count; i++)
        {
            loci[i] = new InvarLocusItem(altReads, totalReads, tumorAf, background);
        }

        return loci;
    }

    #endregion
}
