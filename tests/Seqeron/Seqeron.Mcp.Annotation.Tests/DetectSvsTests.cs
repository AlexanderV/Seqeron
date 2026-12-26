using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class DetectSvsTests
{
    private static PairedEndReadPairDto Pair(string id, int pos1, int pos2, int insert, int? mapq1 = null, int? mapq2 = null) =>
        new(id, "chr1", pos1, '+', "chr1", pos2, '-', insert, mapq1, mapq2);

    /// <summary>The library set of StructuralVariantAnalyzer_BreakDancerColumns_Tests without the translocation.</summary>
    private static List<PairedEndLibraryDto> Libraries()
    {
        var a = new List<PairedEndReadPairDto>();
        var b = new List<PairedEndReadPairDto>();
        for (int p = 0; p < 20000; p += 40)
            a.Add(Pair($"ca{p}", p, p + 300, 400, 60, 60));
        for (int p = 7; p < 20000; p += 90)
            b.Add(Pair($"cb{p}", p, p + 350, 450));
        a.Add(Pair("d0", 4700, 8050, 3450, 60, 60));
        a.Add(Pair("d1", 4713, 8063, 3450, 60, 60));
        a.Add(Pair("d2", 4729, 8079, 3450, 20, 60));
        a.Add(Pair("d3", 4741, 8091, 3450, 60, 60));
        b.Add(Pair("e0", 4712, 8052, 3440));
        b.Add(Pair("e1", 4738, 8078, 3440));
        return new List<PairedEndLibraryDto>
        {
            new(a, 400, 30, Name: "a", BamFile: "t/s.bam"),
            new(b, 450, 40, Name: "b", BamFile: "t/t.bam"),
        };
    }

    [Test]
    public void DetectSvs_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.DetectSvs(Libraries()));
        Assert.That(AnnotationTools.DetectSvs(new List<PairedEndLibraryDto>()).Variants, Is.Empty);
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.DetectSvs(null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.DetectSvs(new List<PairedEndLibraryDto> { new(null!) }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.DetectSvs(new List<PairedEndLibraryDto>
        {
            new(new[] { Pair("x", 1, 900, 1000, 60, 60), Pair("y", 2, 901, 1000) })
        }));
    }

    [Test]
    public void DetectSvs_Binding_MultiLibraryColumnsAndQualityFilter()
    {
        // Columns: breakdancer-max -h -y -1 on the same reads (translocation aside).
        var call = AnnotationTools.DetectSvs(Libraries(), minScore: -1, readLength: 100).Variants.Single();
        var perLibrary = AnnotationTools.DetectSvs(Libraries(), minScore: -1, readLength: 100,
            minMappingQuality: 10, perLibraryCopyNumber: true).Variants.Single();

        Assert.Multiple(() =>
        {
            Assert.That((call.Type, call.Start, call.End, call.SupportingReads), Is.EqualTo(("Deletion", 4836, 8050, 5)));
            Assert.That(call.Libraries.Select(l => (l.Library, l.SupportingPairs)),
                Is.EqualTo(new[] { ("t/s.bam", 3), ("t/t.bam", 2) }));
            Assert.That(call.Libraries[0].CopyNumber, Is.EqualTo(2.03).Within(0.005));
            Assert.That(call.Libraries[1].CopyNumber, Is.EqualTo(2.04).Within(0.005));
            Assert.That(call.AlleleFrequency, Is.EqualTo(-0.0165592).Within(1e-3));
            Assert.That(perLibrary.Libraries.Select(l => (l.Library, l.SupportingPairs)),
                Is.EqualTo(new[] { ("a", 4), ("b", 2) }));
            Assert.That(AnnotationTools.DetectSvs(Libraries(), transchromosomalOnly: true).Variants, Is.Empty);
        });
    }
}
