// MCP-ONCO-001 - MCP tool `extract_signatures` (delegates to OncologyAnalyzer.ExtractSignatures(IReadOnlyList<IReadOnlyList<double>>, int, NmfObjective, int, double, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory rows 215, 216 - the two overloads are folded, the objective is an optional string)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S093 / D093 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-001 / ONCO-SIG-002 - docs/Evidence/ONCO-SIG-002-Evidence.md, tests/TestSpecs/ONCO-SIG-002.md (B23 F3-F8)
// Source: Lee DD & Seung HS (2001), NIPS 13, "Algorithms for Non-negative Matrix Factorization" - the
//   multiplicative update rules for the Frobenius and Kullback-Leibler objectives;
//   https://papers.nips.cc/paper/1861-algorithms-for-non-negative-matrix-factorization
// Source: Alexandrov LB et al. (2013), Cell Reports 3(1):246-259, NMF for mutational signatures;
//   https://doi.org/10.1016/j.celrep.2012.12.008
// Source: scikit-learn 1.10 `non_negative_factorization(solver = "mu")` run from the same seeded initial
//   factors produced the expected factors and objective values below (ONCO-SIG-002 oracle); they are not a
//   run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ExtractSignaturesTests
{
    // The ONCO-SIG-002 count matrix (8 channels x 6 samples).
    private static double[][] CountMatrix() =>
    [
        [6.0, 28.0, 5.0, 10.0, 10.0, 5.0],
        [38.0, 19.0, 2.0, 45.0, 40.0, 43.0],
        [6.0, 17.0, 3.0, 23.0, 29.0, 8.0],
        [43.0, 92.0, 16.0, 58.0, 52.0, 43.0],
        [9.0, 15.0, 3.0, 12.0, 12.0, 9.0],
        [14.0, 19.0, 3.0, 35.0, 41.0, 18.0],
        [36.0, 46.0, 8.0, 55.0, 54.0, 40.0],
        [6.0, 10.0, 2.0, 15.0, 17.0, 8.0],
    ];

    #region extract_signatures

    // S093 - schema: the count matrix is required and rectangular with non-negative finite counts, the rank
    // is at least 1 and at most the number of channels, the seed is required (ASM-7: a tool result is a pure
    // function of its arguments) and the objective must be one of the documented enum names.
    [Test]
    public void ExtractSignatures_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ExtractSignatures(
            CountMatrix(), rank: 3, seed: 42, maxIterations: 200, tolerance: 0.0));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ExtractSignatures(null!, rank: 3, seed: 42));
            Assert.Throws<ArgumentException>(() => OncologyTools.ExtractSignatures(
                CountMatrix(), rank: 0, seed: 42));
            Assert.Throws<ArgumentException>(() => OncologyTools.ExtractSignatures(
                [[1.0, 2.0], [3.0]], rank: 1, seed: 42), "the count matrix must be rectangular");
            Assert.Throws<ArgumentException>(() => OncologyTools.ExtractSignatures(
                [[1.0, -2.0]], rank: 1, seed: 42), "mutation counts are non-negative");
            Assert.Throws<ArgumentException>(() => OncologyTools.ExtractSignatures(
                CountMatrix(), rank: 3, seed: 42, objective: "Poisson"),
                "the objective must be one of the documented names (Frobenius, KullbackLeibler)");
        });
    }

    // D093 - ONCO-SIG-002 (scikit-learn 1.10 non_negative_factorization, solver "mu", 200 multiplicative
    // updates from the same seeded initial factors): the Frobenius run reports 200 iterations, a final
    // objective of 4.584169819009819, and the L1-normalised signature 0 of the oracle, whose first channel is
    // 0.13061465710242348 and whose fourth is 0.4418264655858418, with exposure 51.75155242262496 in sample 0.
    [Test]
    public void ExtractSignatures_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.ExtractSignatures(
            CountMatrix(), rank: 3, seed: 42, maxIterations: 200, tolerance: 0.0, objective: "Frobenius");

        Assert.Multiple(() =>
        {
            Assert.That(result.Iterations, Is.EqualTo(200),
                "ONCO-SIG-002: with tolerance 0 the run uses every iteration (scikit-learn 'mu')");
            Assert.That(result.FinalResidual, Is.EqualTo(4.584169819009819).Within(1e-9 * 4.584169819009819),
                "ONCO-SIG-002: the Frobenius objective after 200 updates (scikit-learn 1.10 oracle)");
            Assert.That(result.Signatures[0][0], Is.EqualTo(0.13061465710242348).Within(1e-9),
                "ONCO-SIG-002: W[0,0] of the scikit-learn oracle (signatures are L1-normalised)");
            Assert.That(result.Signatures[0][3], Is.EqualTo(0.4418264655858418).Within(1e-9),
                "ONCO-SIG-002: W[3,0] of the scikit-learn oracle");
            Assert.That(result.Exposures[0][0], Is.EqualTo(51.75155242262496).Within(1e-7),
                "ONCO-SIG-002: H[0,0] of the scikit-learn oracle (the scale is absorbed in H)");
        });
    }

    // D093 / ONCO-SIG-002: the Kullback-Leibler objective is a different NMF and gives the oracle's KL
    // factors and divergence (scikit-learn solver "mu", beta_loss = "kullback-leibler").
    [Test]
    public void ExtractSignatures_Binding_KullbackLeiblerObjective()
    {
        var result = OncologyTools.ExtractSignatures(
            CountMatrix(), rank: 3, seed: 42, maxIterations: 200, tolerance: 0.0, objective: "KullbackLeibler");

        Assert.Multiple(() =>
        {
            Assert.That(result.FinalResidual, Is.EqualTo(0.3138916936993923).Within(1e-9 * 0.3138916936993923),
                "ONCO-SIG-002: the KL divergence after 200 updates (scikit-learn 1.10 oracle)");
            Assert.That(result.Signatures[0][0], Is.EqualTo(0.13041328577019629).Within(1e-9),
                "ONCO-SIG-002: W[0,0] of the KL oracle");
            Assert.That(result.Exposures[0][0], Is.EqualTo(46.1440571539962).Within(1e-7),
                "ONCO-SIG-002: H[0,0] of the KL oracle");
        });
    }

    // D093 / ONCO-SIG-002 (ASM-7): the seed is part of the tool's arguments, so the same arguments give the
    // same factorisation every time.
    [Test]
    public void ExtractSignatures_Binding_SameSeedGivesTheSameFactorisation()
    {
        var first = OncologyTools.ExtractSignatures(CountMatrix(), rank: 3, seed: 42, maxIterations: 50);
        var second = OncologyTools.ExtractSignatures(CountMatrix(), rank: 3, seed: 42, maxIterations: 50);

        Assert.That(second.Signatures[0], Is.EqualTo(first.Signatures[0]),
            "MCP-ONCO-001 ASM-7: with an explicit seed the tool is a pure function of its arguments");
    }

    #endregion
}
