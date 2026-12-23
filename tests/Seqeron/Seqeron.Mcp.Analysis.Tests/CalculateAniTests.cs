using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>calculate_ani</c> MCP tool. Expected values are BLAST+ 2.12 blastn identities
/// (see ComparativeGenomics_CalculateANI_Tests, COMPGEN-ANI-001), not the wrapper's output.
/// </summary>
[TestFixture]
public class CalculateAniTests
{
    private const string Reference =
        "GATTACAGGCTTAACGGATCCGTACGATTGCAGTCAGGATACCGTTAGCATGCAACGTGGATCCTTAGGCATCGATCGGTACAAGTCCGATAGCTTGCAA";

    // One substitution in the middle: blastn identity 99/100.
    private static readonly string OneSubstitution =
        Reference[..50] + (Reference[50] == 'A' ? 'C' : 'A') + Reference[51..];

    [Test]
    public void CalculateAni_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.CalculateAni(Reference, Reference, 100));
        Assert.Throws<ArgumentException>(() => AnalysisTools.CalculateAni("", Reference, 100));
        Assert.Throws<ArgumentException>(() => AnalysisTools.CalculateAni(Reference, null!, 100));
        Assert.Throws<ArgumentException>(() => AnalysisTools.CalculateAni(Reference, Reference, 0));
    }

    [Test]
    public void CalculateAni_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.CalculateAni(Reference, Reference).Ani, Is.EqualTo(1.0).Within(1e-12));
            Assert.That(AnalysisTools.CalculateAni(OneSubstitution, Reference).Ani,
                Is.EqualTo(0.99).Within(1e-12));
            Assert.That(AnalysisTools.CalculateAni(OneSubstitution, Reference, reciprocal: true).Ani,
                Is.EqualTo(0.99).Within(1e-12));
        });
    }

    [Test]
    public void CalculateAni_IdentityCutoff_ExcludesLowFragment()
    {
        // Identity over the fragment is 0.99: excluded when the cut-off is 0.995.
        Assert.That(AnalysisTools.CalculateAni(OneSubstitution, Reference, 100, 0.995).Ani,
            Is.EqualTo(0.0));
    }
}
