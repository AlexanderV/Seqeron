// MCP-ONCO-001 - MCP tool `reconstruct_signature_catalog` (delegates to OncologyAnalyzer.ReconstructCatalog(IReadOnlyList<IReadOnlyList<double>>, IReadOnlyList<double>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 213)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S167 / D167 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-002 - docs/Evidence/ONCO-SIG-002-Evidence.md, tests/TestSpecs/ONCO-SIG-002.md M7
// Source: Blokzijl F et al. (2018), Genome Medicine 10:33 (MutationalPatterns) - the reconstructed catalog of
//   a sample is the signature matrix times the exposure vector, S.x;
//   https://doi.org/10.1186/s13073-018-0539-0
// Source: Rosenthal R et al. (2016), Genome Biology 17:31 (deconstructSigs), which reconstructs a tumour
//   profile the same way; https://doi.org/10.1186/s13059-016-0893-4
// The expected channel values are that matrix-vector product written out in full: with signatures s0 = (1, 0)
// and s1 = (1, 1) and exposures (2, 3), channel 0 = 1*2 + 1*3 = 5 and channel 1 = 0*2 + 1*3 = 3
// (ONCO-SIG-002 M7) - not a run of this library.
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
public sealed class ReconstructSignatureCatalogTests
{
    #region reconstruct_signature_catalog

    // S167 - schema: both the signature matrix and the exposure vector are required, there must be one
    // exposure per signature, every signature must have the same number of channels, and all values must be
    // finite.
    [Test]
    public void ReconstructSignatureCatalog_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ReconstructSignatureCatalog(TwoSignatures(), [2.0, 3.0]));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ReconstructSignatureCatalog(null!, [1.0]));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.ReconstructSignatureCatalog(TwoSignatures(), null!));
            Assert.Catch<ArgumentException>(() => OncologyTools.ReconstructSignatureCatalog(
                [[1.0, 0.0]], [1.0, 2.0]),
                "ONCO-SIG-002: there is exactly one exposure per signature");
            Assert.Catch<ArgumentException>(() => OncologyTools.ReconstructSignatureCatalog(
                [[1.0, 0.0], [1.0]], [1.0, 2.0]),
                "all signatures span the same channels");
            Assert.Catch<ArgumentException>(() => OncologyTools.ReconstructSignatureCatalog(
                TwoSignatures(), [2.0, double.NaN]));
        });
    }

    // D167 - ONCO-SIG-002 M7: with signatures s0 = (1, 0) and s1 = (1, 1) and exposures (2, 3) the
    // reconstruction is S.x = (1*2 + 1*3, 0*2 + 1*3) = (5, 3) (MutationalPatterns; deconstructSigs).
    [Test]
    public void ReconstructSignatureCatalog_Binding_InvokesSuccessfully()
    {
        var reconstruction = OncologyTools.ReconstructSignatureCatalog(TwoSignatures(), [2.0, 3.0]).Catalog;

        Assert.Multiple(() =>
        {
            Assert.That(reconstruction, Has.Count.EqualTo(2),
                "ONCO-SIG-002 M7: the reconstruction spans the signatures' channels");
            Assert.That(reconstruction[0], Is.EqualTo(5.0).Within(1e-10),
                "ONCO-SIG-002 M7: channel 0 = 1*2 + 1*3 = 5 (S.x, MutationalPatterns)");
            Assert.That(reconstruction[1], Is.EqualTo(3.0).Within(1e-10),
                "ONCO-SIG-002 M7: channel 1 = 0*2 + 1*3 = 3 (S.x, MutationalPatterns)");
        });
    }

    // D167 / ONCO-SIG-002: a zero exposure contributes nothing, so dropping a signature's exposure to 0 is
    // the same as leaving that signature out of the reconstruction.
    [Test]
    public void ReconstructSignatureCatalog_Binding_ZeroExposureContributesNothing()
    {
        var withZero = OncologyTools.ReconstructSignatureCatalog(TwoSignatures(), [2.0, 0.0]).Catalog;
        var withoutSignature = OncologyTools.ReconstructSignatureCatalog([[1.0, 0.0]], [2.0]).Catalog;

        Assert.That(withZero, Is.EqualTo(withoutSignature),
            "ONCO-SIG-002 M7: S.x is linear in the exposures, so a zero exposure drops its signature");
    }

    // ONCO-SIG-002 M7 dataset: s0 = (1, 0), s1 = (1, 1) over two channels.
    private static double[][] TwoSignatures() => [[1.0, 0.0], [1.0, 1.0]];

    #endregion
}
