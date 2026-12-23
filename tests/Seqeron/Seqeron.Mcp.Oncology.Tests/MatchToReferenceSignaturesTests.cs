// MCP-ONCO-001 - MCP tool `match_to_reference_signatures` (delegates to OncologyAnalyzer.MatchToReferenceSignatures(IReadOnlyList<IReadOnlyList<double>>, IReadOnlyList<IReadOnlyList<double>>, bool); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 218)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S151 / D151 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-001 / ONCO-SIG-002 - docs/Evidence/ONCO-SIG-002-Evidence.md, tests/TestSpecs/ONCO-SIG-002.md (B23 F8, A1-22)
// Source: scipy.spatial.distance.cdist(metric = "cosine") between the extracted and the reference signatures,
//   with the per-signature argmax of the similarity - the matching the reference implementations use;
//   https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.distance.cdist.html
// Source: Blokzijl F et al. (2018), Genome Medicine 10:33 (MutationalPatterns), whose `which.max` - like
//   numpy argmax - gives the first reference the tie; https://doi.org/10.1186/s13073-018-0539-0
// Source: for the one-to-one variant, scipy.optimize.linear_sum_assignment as SigProfilerExtractor 1.6.1
//   subroutines.py uses it; https://doi.org/10.1016/j.xgen.2022.100179
// The cosine similarities below are the scipy output on the same vectors (ONCO-SIG-002 oracle), not a run of
// this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class MatchToReferenceSignaturesTests
{
    #region match_to_reference_signatures

    // S151 - schema: both signature matrices are required and non-empty, every signature must span the same
    // channels in both matrices, and all values must be finite.
    [Test]
    public void MatchToReferenceSignatures_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.MatchToReferenceSignatures(Extracted(), References()));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MatchToReferenceSignatures(null!, References()));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.MatchToReferenceSignatures(Extracted(), null!));
            Assert.Throws<ArgumentException>(() => OncologyTools.MatchToReferenceSignatures(
                Extracted(), Array.Empty<double[]>()), "there must be a reference to match against");
            Assert.Throws<ArgumentException>(() => OncologyTools.MatchToReferenceSignatures(
                [[double.NaN, 1.0]], [[1.0, 0.0]]),
                "ONCO-SIG-002: a non-finite signature value is invalid");
            Assert.Throws<ArgumentException>(() => OncologyTools.MatchToReferenceSignatures(
                [[1.0, 0.0, 0.0]], [[1.0, 0.0]]),
                "the extracted and reference signatures must span the same channels");
        });
    }

    // D151 - ONCO-SIG-002 (scipy cdist(metric = "cosine"), argmax per extracted signature): the three
    // extracted signatures match references 2, 1 and 2 at cosine similarities 0.9737260471306499,
    // 0.91459812518659 and 0.5144957554275265.
    [Test]
    public void MatchToReferenceSignatures_Binding_InvokesSuccessfully()
    {
        var matches = OncologyTools.MatchToReferenceSignatures(Extracted(), References()).Matches;

        int[] expectedIndex = [2, 1, 2];
        double[] expectedCosine = [0.9737260471306499, 0.91459812518659, 0.5144957554275265];

        Assert.That(matches, Has.Count.EqualTo(3), "ONCO-SIG-002: one match per extracted signature");
        Assert.Multiple(() =>
        {
            for (int i = 0; i < 3; i++)
            {
                Assert.That(matches[i].ReferenceIndex, Is.EqualTo(expectedIndex[i]),
                    $"ONCO-SIG-002: extracted signature {i} matches reference {expectedIndex[i]} " +
                    "(scipy cdist cosine, argmax)");
                Assert.That(matches[i].CosineSimilarity, Is.EqualTo(expectedCosine[i]).Within(1e-12),
                    $"ONCO-SIG-002: cosine similarity of extracted signature {i} (scipy cdist oracle)");
            }
        });
    }

    // D151 / ONCO-SIG-002: a tie goes to the first reference, as numpy argmax and MutationalPatterns'
    // which.max do - the two references here are collinear, so both have cosine similarity 1.
    [Test]
    public void MatchToReferenceSignatures_Binding_TiePicksTheFirstReference()
    {
        var matches = OncologyTools.MatchToReferenceSignatures(
            [[3.0, 0.0]], [[1.0, 0.0], [2.0, 0.0]]).Matches;

        Assert.Multiple(() =>
        {
            Assert.That(matches[0].ReferenceIndex, Is.EqualTo(0),
                "ONCO-SIG-002: the first reference wins a tie (numpy argmax / MutationalPatterns which.max)");
            Assert.That(matches[0].CosineSimilarity, Is.EqualTo(1.0).Within(1e-12),
                "ONCO-SIG-002: collinear vectors have cosine similarity 1 (scipy cdist cosine)");
        });
    }

    // ONCO-SIG-002 oracle vectors (three channels).
    private static double[][] Extracted() => [[0.2, 0.3, 0.5], [0.9, 0.05, 0.05], [0.0, 1.0, 0.0]];

    private static double[][] References() => [[0.1, 0.1, 0.8], [0.6, 0.3, 0.1], [0.3, 0.3, 0.4]];

    #endregion
}
