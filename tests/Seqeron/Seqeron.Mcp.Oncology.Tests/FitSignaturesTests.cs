// MCP-ONCO-001 - MCP tool `fit_signatures` (delegates to OncologyAnalyzer.FitSignatures(IReadOnlyList<double>, IReadOnlyList<IReadOnlyList<double>>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S106 / D106 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-002 - docs/Evidence/ONCO-SIG-002-Evidence.md, tests/TestSpecs/ONCO-SIG-002.md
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
public sealed class FitSignaturesTests
{
    #region fit_signatures

    // S106 - schema: catalog and signatures are required, every signature has the catalog's length and
    // counts are non-negative.
    [Test]
    public void FitSignatures_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.FitSignatures(
            new[] { 3.0, 4.0 }, new[] { new[] { 1.0, 0.0 }, new[] { 0.0, 1.0 } }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.FitSignatures(null!, new[] { new[] { 1.0 } }));
            Assert.Catch<ArgumentException>(() => OncologyTools.FitSignatures(
                new[] { 3.0, 4.0 }, new[] { new[] { 1.0 } }),
                "a signature must have one weight per catalogue channel");
            Assert.Catch<ArgumentException>(() => OncologyTools.FitSignatures(
                new[] { -1.0, 4.0 }, new[] { new[] { 1.0, 0.0 } }),
                "a mutation catalogue has no negative channel");
        });
    }

    // D106 - NNLS on an orthonormal basis has a closed form: with signatures [1,0] and [0,1] the
    // non-negative least-squares solution of catalog [3,4] is exposures [3,4], the reconstruction is the
    // catalogue itself and the reconstruction cosine similarity is exactly 1 (Lawson & Hanson 1974;
    // ONCO-SIG-002 fitting contract). Hand derivation, not a second call of the library.
    [Test]
    public void FitSignatures_Binding_InvokesSuccessfully()
    {
        var fit = OncologyTools.FitSignatures(
            new[] { 3.0, 4.0 }, new[] { new[] { 1.0, 0.0 }, new[] { 0.0, 1.0 } });

        Assert.Multiple(() =>
        {
            Assert.That(fit.Exposures, Is.EqualTo(new[] { 3.0, 4.0 }).Within(1e-10),
                "NNLS against an orthonormal basis returns the catalogue coordinates (Lawson & Hanson 1974)");
            Assert.That(fit.Reconstruction, Is.EqualTo(new[] { 3.0, 4.0 }).Within(1e-10),
                "the reconstruction of an exactly representable catalogue is the catalogue");
            Assert.That(fit.ReconstructionCosineSimilarity, Is.EqualTo(1.0).Within(1e-12),
                "an exact reconstruction has cosine similarity 1");
            Assert.That(fit.NormalizedExposures, Is.EqualTo(new[] { 3.0 / 7.0, 4.0 / 7.0 }).Within(1e-10),
                "normalised exposures are the exposures divided by their sum (7)");
        });
    }

    #endregion
}
