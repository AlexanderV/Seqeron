// MCP-ONCO-001 - MCP tool `bootstrap_signature_exposures` (delegates to OncologyAnalyzer.BootstrapExposures(IReadOnlyList<int>, IReadOnlyList<IReadOnlyList<double>>, int, double, int, BootstrapResampling); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S016 / D016 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-003 - docs/Evidence/ONCO-SIG-003-Evidence.md, tests/TestSpecs/ONCO-SIG-003.md
// Source: Senkin (2021), MSA, BMC Bioinformatics 22:540 and sigminer sig_fit_bootstrap - the bootstrap resamples the mutation catalogue (multinomial) and refits the exposures per replicate, reporting the percentile interval (Efron 1979); https://pmc.ncbi.nlm.nih.gov/articles/PMC8567580/
// Source: Lawson & Hanson (1974), Solving Least Squares Problems, Ch. 23 (active-set non-negative least squares) as used by MutationalPatterns (Blokzijl et al. 2018, Genome Medicine 10:33) and deconstructSigs - the signature exposures are the NNLS solution of catalog = signatures^T * exposures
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
public sealed class BootstrapSignatureExposuresTests
{
    #region bootstrap_signature_exposures

    // S016 - schema: catalog and signatures are required, replicates and the confidence level are in
    // range, and the seed is explicit so two identical calls agree (INV-6).
    [Test]
    public void BootstrapSignatureExposures_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.BootstrapSignatureExposures(
            new[] { 10 }, new[] { new[] { 1.0 } }, replicates: 100, seed: 42));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.BootstrapSignatureExposures(
                null!, new[] { new[] { 1.0 } }, replicates: 100, seed: 42));
            Assert.Catch<ArgumentException>(() => OncologyTools.BootstrapSignatureExposures(
                new[] { 10 }, new[] { new[] { 1.0 } }, replicates: 0, seed: 42));
            Assert.Catch<ArgumentException>(() => OncologyTools.BootstrapSignatureExposures(
                new[] { 10 }, new[] { new[] { 1.0 } }, replicates: 100, confidence: 1.5, seed: 42));
            Assert.Catch<ArgumentException>(() => OncologyTools.BootstrapSignatureExposures(
                new[] { -1 }, new[] { new[] { 1.0 } }, replicates: 100, seed: 42));
        });
    }

    // D016 - ONCO-SIG-003 M1: a one-channel catalogue of 10 mutations against the single signature [1.0].
    // Multinomial resampling of a one-channel catalogue returns the same 10 counts in every replicate, so
    // the NNLS exposure is 10 in each one and point estimate, mean and both percentile bounds are 10
    // (Senkin 2021 / sigminer sig_fit_bootstrap; hand derivation, the seed cannot change the outcome).
    [Test]
    public void BootstrapSignatureExposures_Binding_InvokesSuccessfully()
    {
        var intervals = OncologyTools.BootstrapSignatureExposures(
            new[] { 10 }, new[] { new[] { 1.0 } }, replicates: 100, seed: 42).Intervals;

        Assert.That(intervals, Has.Count.EqualTo(1), "one signature, one confidence interval");
        Assert.Multiple(() =>
        {
            Assert.That(intervals[0].PointEstimate, Is.EqualTo(10.0).Within(1e-10), "ONCO-SIG-003 M1");
            Assert.That(intervals[0].Mean, Is.EqualTo(10.0).Within(1e-10), "ONCO-SIG-003 M1");
            Assert.That(intervals[0].Lower, Is.EqualTo(10.0).Within(1e-10), "ONCO-SIG-003 M1");
            Assert.That(intervals[0].Upper, Is.EqualTo(10.0).Within(1e-10), "ONCO-SIG-003 M1");
        });
    }

    // INV-6 - the bootstrap is deterministic for a given seed.
    [Test]
    public void BootstrapSignatureExposures_Binding_IsDeterministicForTheSameSeed()
    {
        var first = OncologyTools.BootstrapSignatureExposures(
            new[] { 7, 3 }, new[] { new[] { 1.0, 0.0 }, new[] { 0.0, 1.0 } }, replicates: 50, seed: 1234).Intervals;
        var second = OncologyTools.BootstrapSignatureExposures(
            new[] { 7, 3 }, new[] { new[] { 1.0, 0.0 }, new[] { 0.0, 1.0 } }, replicates: 50, seed: 1234).Intervals;

        Assert.That(second.Select(i => i.Lower), Is.EqualTo(first.Select(i => i.Lower)).Within(0.0),
            "INV-6: identical arguments give identical results (no wall clock, no hidden state)");
    }

    #endregion
}
