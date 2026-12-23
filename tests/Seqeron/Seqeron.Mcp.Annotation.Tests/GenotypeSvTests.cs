using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class GenotypeSvTests
{
    private static StructuralVariantDto Sv() =>
        new("sv1", "chr1", 1000, 2000, "Deletion", 1000, 40, 5, null);

    [Test]
    public void GenotypeSv_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.GenotypeSv(Sv(), 10, 10, 20));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.GenotypeSv(null!, 10, 10, 20));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.GenotypeSv(Sv(), -1, 10, 20));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.GenotypeSv(Sv(), 10, -1, 20));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.GenotypeSv(Sv(), 10, 10, -1));
    }

    [Test]
    public void GenotypeSv_Binding_InvokesSuccessfully()
    {
        // SVTyper bayes_gt (hall-lab/svtyper statistics.py) reference values.
        Assert.Multiple(() =>
        {
            var het = AnnotationTools.GenotypeSv(Sv(), 10, 10, 20);
            Assert.That(het.Genotype, Is.EqualTo("0/1"));
            Assert.That(het.Quality, Is.EqualTo(44.0));

            var homRef = AnnotationTools.GenotypeSv(Sv(), 20, 0, 20);
            Assert.That(homRef.Genotype, Is.EqualTo("0/0"));
            Assert.That(homRef.Quality, Is.EqualTo(60.0));

            var homAlt = AnnotationTools.GenotypeSv(Sv(), 0, 20, 20);
            Assert.That(homAlt.Genotype, Is.EqualTo("1/1"));
            Assert.That(homAlt.Quality, Is.EqualTo(51.0));

            // No reads -> missing genotype.
            var missing = AnnotationTools.GenotypeSv(Sv(), 0, 0, 0);
            Assert.That(missing.Genotype, Is.EqualTo("./."));
            Assert.That(missing.Quality, Is.EqualTo(0));
        });
    }

    [Test]
    public void GenotypeSv_QualityCappedAt200()
    {
        var result = AnnotationTools.GenotypeSv(Sv(), 0, 500, 500);
        Assert.That(result.Genotype, Is.EqualTo("1/1"));
        Assert.That(result.Quality, Is.EqualTo(200.0));
    }
}
