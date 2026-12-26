using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class CpGObservedExpectedTests
{
    [Test]
    public void CpGObservedExpected_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.CpGObservedExpected("CGCG"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CpGObservedExpected(""));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CpGObservedExpected(null!));
    }

    [Test]
    public void CpGObservedExpected_Binding_InvokesSuccessfully()
    {
        // EpigeneticsAnalyzer.CalculateCpGObservedExpected: observed CpG / ((C * G) / length).
        // CGCGCG: length 6, C=3, G=3, observed CpG=3 -> expected=(3*3)/6=1.5 -> ratio=3/1.5=2.0.
        var result = AnnotationTools.CpGObservedExpected("CGCGCG");
        Assert.That(result.Ratio, Is.EqualTo(2.0).Within(1e-9));
    }

    [Test]
    public void CpGObservedExpected_NoCpG_ReturnsZero()
    {
        // No C or G (expected=0) -> the guarded branch returns 0.
        Assert.That(AnnotationTools.CpGObservedExpected("ATAT").Ratio, Is.EqualTo(0));
        // C and G present but no CG dinucleotide (GC only) -> observed=0 -> ratio 0.
        Assert.That(AnnotationTools.CpGObservedExpected("ATGCATGC").Ratio, Is.EqualTo(0).Within(1e-9));
    }

    [Test]
    public void CpGObservedExpected_SaxonovModel_UsesGcContentSquared()
    {
        // 100 x CCCG: C=300, G=100, CpG=100, N=400. G-G&F = 100*400/(300*100) = 4/3; Saxonov = 4*100*400/400^2 = 1.0.
        var seq = string.Concat(Enumerable.Repeat("CCCG", 100));
        Assert.That(AnnotationTools.CpGObservedExpected(seq).Ratio, Is.EqualTo(4.0 / 3.0).Within(1e-12));
        Assert.That(AnnotationTools.CpGObservedExpected(seq, "gardiner_garden_frommer").Ratio, Is.EqualTo(4.0 / 3.0).Within(1e-12));
        Assert.That(AnnotationTools.CpGObservedExpected(seq, "saxonov").Ratio, Is.EqualTo(1.0).Within(1e-12));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CpGObservedExpected(seq, "nope"));
    }
}
