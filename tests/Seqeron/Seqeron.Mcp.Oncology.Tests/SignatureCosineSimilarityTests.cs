// MCP-ONCO-001 - MCP tool `signature_cosine_similarity` (delegates to OncologyAnalyzer.CosineSimilarity(IReadOnlyList<double>, IReadOnlyList<double>); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S177 / D177 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-002 - docs/Evidence/ONCO-SIG-002-Evidence.md, tests/TestSpecs/ONCO-SIG-002.md
// Source: cosine similarity definition cos(a,b) = (a . b) / (|a| |b|), as used for signature comparison by MutationalPatterns (Blokzijl et al. 2018, Genome Medicine 10:33) and iMutSig; https://pmc.ncbi.nlm.nih.gov/articles/PMC5922316/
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
public sealed class SignatureCosineSimilarityTests
{
    #region signature_cosine_similarity

    // S177 - schema: both vectors are required and must have the same length. A zero-norm vector would
    // divide by 0, which the backing unit resolves to 0.0 by its documented convention (ONCO-SIG-002
    // assumption 2 / S2: "Cosine similarity returns 0.0 when either vector has zero norm"), so this is a
    // defined value, not an INV-7 null.
    [Test]
    public void SignatureCosineSimilarity_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.SignatureCosineSimilarity(new[] { 1.0, 1.0 }, new[] { 1.0, 0.0 }));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.SignatureCosineSimilarity(null!, new[] { 1.0 }));
            Assert.Catch<ArgumentException>(() => OncologyTools.SignatureCosineSimilarity(
                new[] { 1.0, 1.0 }, new[] { 1.0 }), "the two vectors must have the same dimension");
            Assert.That(OncologyTools.SignatureCosineSimilarity(new[] { 0.0, 0.0 }, new[] { 1.0, 0.0 }).CosineSimilarity,
                Is.EqualTo(0.0), "ONCO-SIG-002 S2: a zero-norm vector gives the documented 0.0, never a NaN");
        });
    }

    // D177 - ONCO-SIG-002 M3/M4: cos([1,1],[1,0]) = 1/sqrt(2) = 0.70710678118654752 and two parallel
    // vectors have similarity exactly 1.0.
    [Test]
    public void SignatureCosineSimilarity_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.SignatureCosineSimilarity(new[] { 1.0, 1.0 }, new[] { 1.0, 0.0 }).CosineSimilarity,
                Is.EqualTo(0.70710678118654752).Within(1e-15),
                "ONCO-SIG-002 M3: 1/sqrt(2) by the cosine definition");
            Assert.That(OncologyTools.SignatureCosineSimilarity(new[] { 3.0, 4.0 }, new[] { 6.0, 8.0 }).CosineSimilarity,
                Is.EqualTo(1.0).Within(1e-15),
                "ONCO-SIG-002 M4: parallel vectors have cosine similarity 1");
        });
    }

    #endregion
}
