using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class SiteAccessibilityTests
{
    // MiRnaAnalyzer.CalculateSiteAccessibility = P(site entirely unpaired) by RNAplfold -W 80 -L 40 -u <site length>
    // (WP-R5-1): RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities; ViennaRNA 2.8 RNA.pfl_fold_up(seq, u, 80, 40).
    private const string AccSeq = "GAAAAUAAAC";

    [Test]
    public void SiteAccessibility_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.SiteAccessibility(AccSeq, 2, 7));
        Assert.Throws<ArgumentException>(() => AnnotationTools.SiteAccessibility("", 0, 0));
        // Out-of-range site indices are rejected by the wrapper guard.
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.SiteAccessibility("AAAA", -1, 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.SiteAccessibility("AAAA", 0, 100));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.SiteAccessibility("AAAA", 3, 1));
    }

    [Test]
    public void SiteAccessibility_Binding_InvokesSuccessfully()
    {
        double expected = RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities(AccSeq, 80, 40, 6)[7][5];
        var result = AnnotationTools.SiteAccessibility(AccSeq, 2, 7);
        Assert.That(result.Accessibility, Is.EqualTo(expected).Within(1e-9));
        // ViennaRNA 2.8 RNA.pfl_fold_up(seq, 6, 80, 40)[8][6] = 0.999703.
        Assert.That(result.Accessibility, Is.EqualTo(0.999703).Within(0.002));
    }

    [Test]
    public void SiteAccessibility_UnstructuredSite_MatchesViennaRna()
    {
        // ViennaRNA 2.8 RNA.pfl_fold_up(seq, 8, 80, 40)[11][8] = 0.970119 (library 0.967373).
        var result = AnnotationTools.SiteAccessibility("AUGCUACCUCAAAAAAAAAAAAAAAAA", 3, 10);
        Assert.That(result.Accessibility, Is.EqualTo(0.970119).Within(0.01));
    }
}
