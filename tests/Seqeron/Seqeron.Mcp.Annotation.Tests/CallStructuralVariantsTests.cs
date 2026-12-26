using NUnit.Framework;
using Seqeron.Genomics.Tests.Unit.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class CallStructuralVariantsTests
{
    private static List<PairedSamAlignmentInputDto> Inputs(out Dictionary<string, string> reference)
    {
        var (sequences, records) = DellyCallScenario.Build();
        reference = sequences;
        return records.Select(r => new PairedSamAlignmentInputDto(r.ReadName, r.Flag, r.ReferenceName, r.Position,
            r.MappingQuality, r.Cigar, r.Sequence, r.MateReferenceName, r.MatePosition, r.TemplateLength)).ToList();
    }

    [Test]
    public void CallStructuralVariants_Schema_ValidatesCorrectly()
    {
        var inputs = Inputs(out var reference);

        Assert.DoesNotThrow(() => AnnotationTools.CallStructuralVariants(inputs, reference));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.CallStructuralVariants(null!, reference));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.CallStructuralVariants(inputs, null!));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CallStructuralVariants(inputs.Take(10).ToList(), reference));
    }

    [Test]
    public void CallStructuralVariants_Binding_ReturnsDellysRecords()
    {
        var inputs = Inputs(out var reference);

        var calls = AnnotationTools.CallStructuralVariants(inputs, reference, ["chr1", "chr2"]).Calls;

        // Rows of the DELLY 2.8.5 binary for this input (StructuralVariantAnalyzer_DellyCall_Tests).
        Assert.That(calls.Select(c => (c.Breakpoint.Chromosome1, c.Breakpoint.Position1, c.End, c.Genotype, c.GenotypeQuality)),
            Is.EqualTo(new[]
            {
                ("chr1", 3000, 3801, "0/1", 35), ("chr1", 6000, 6150, "1/1", 18), ("chr1", 8001, 8600, "0/1", 51),
                ("chr1", 11000, 11700, "0/1", 35), ("chr1", 11001, 11701, "0/1", 35),
                ("chr1", 13962, 15009, "0/1", 10000), ("chr2", 3001, 3001, "0/1", 54)
            }));
        Assert.That(calls[^1].Breakpoint.Position2, Is.EqualTo(19000));
    }

    [Test]
    public void CallStructuralVariants_Binding_UsesTheGivenLibrary()
    {
        var inputs = Inputs(out var reference);

        var calls = AnnotationTools.CallStructuralVariants(inputs, reference, ["chr1", "chr2"],
            new SvLibraryInputDto(100, 0, 0)).Calls;

        Assert.That(calls.Select(c => (c.Precise, c.PairedEndSupport)), Is.All.EqualTo((true, 0)));
    }
}
