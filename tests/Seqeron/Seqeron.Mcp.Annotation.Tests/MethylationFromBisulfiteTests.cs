using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class MethylationFromBisulfiteTests
{
    private const string Reference = "ACGTACGT"; // CpG sites at 1 and 5

    private static List<BisulfiteReadDto> Reads() =>
        new()
        {
            new BisulfiteReadDto("ACGTACGT", 0), // C at both CpG sites (methylated)
            new BisulfiteReadDto("ACGTATGT", 0), // C at site 1, T at site 5 (converted)
        };

    [Test]
    public void MethylationFromBisulfite_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.MethylationFromBisulfite(Reference, Reads()));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationFromBisulfite("", Reads()));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationFromBisulfite(null!, Reads()));
        Assert.Throws<ArgumentException>(
            () => AnnotationTools.MethylationFromBisulfite(Reference, new List<BisulfiteReadDto>()));
        Assert.Throws<ArgumentException>(
            () => AnnotationTools.MethylationFromBisulfite(Reference, null!));
    }

    [Test]
    public void MethylationFromBisulfite_Binding_InvokesSuccessfully()
    {
        // EpigeneticsAnalyzer.CalculateMethylationFromBisulfite (Bismark): at each reference CpG,
        // read C = methylated, read T = unmethylated; level = meth/(meth+unmeth), coverage = C/T calls.
        // Site 1: two C calls -> level 1.0, coverage 2. Site 5: one C + one T -> level 0.5, coverage 2.
        var result = AnnotationTools.MethylationFromBisulfite(Reference, Reads());

        Assert.That(result.Sites, Has.Count.EqualTo(2));
        Assert.Multiple(() =>
        {
            Assert.That(result.Sites[0].Position, Is.EqualTo(1));
            Assert.That(result.Sites[0].Type, Is.EqualTo("CpG"));
            Assert.That(result.Sites[0].Context, Is.EqualTo("CGT"));
            Assert.That(result.Sites[0].MethylationLevel, Is.EqualTo(1.0).Within(1e-9));
            Assert.That(result.Sites[0].Coverage, Is.EqualTo(2));

            Assert.That(result.Sites[1].Position, Is.EqualTo(5));
            Assert.That(result.Sites[1].MethylationLevel, Is.EqualTo(0.5).Within(1e-9));
            Assert.That(result.Sites[1].Coverage, Is.EqualTo(2));
        });
    }

    [Test]
    public void MethylationFromBisulfite_UncoveredSites_Excluded()
    {
        // A read covering only site 1 leaves site 5 at zero coverage -> excluded.
        var reads = new List<BisulfiteReadDto> { new BisulfiteReadDto("ACG", 0) };
        var result = AnnotationTools.MethylationFromBisulfite(Reference, reads);
        Assert.That(result.Sites, Has.Count.EqualTo(1));
        Assert.That(result.Sites[0].Position, Is.EqualTo(1));
    }

    [Test]
    public void MethylationFromBisulfite_BottomStrandRead_CallsOppositeG()
    {
        // Bismark GA rule: ACGTACGT has bottom-strand CpG cytosines opposite G@2 and G@6; G kept = methylated, A = unmethylated.
        var result = AnnotationTools.MethylationFromBisulfite(
            Reference, new List<BisulfiteReadDto> { new("ACATACGT", 0, ReverseStrand: true) });

        Assert.That(result.Sites, Has.Count.EqualTo(2));
        Assert.Multiple(() =>
        {
            Assert.That(result.Sites[0], Is.EqualTo(new MethylationSiteDto(2, "CpG", "CGT", 0.0, 1, true)));
            Assert.That(result.Sites[1], Is.EqualTo(new MethylationSiteDto(6, "CpG", "CGT", 1.0, 1, true)));
        });
    }

    [Test]
    public void MethylationFromBisulfite_ContextsAndMerge_Delegate()
    {
        // ACAGCTTA: C@1 = CHG, C@4 = CHH; default contexts are CpG only (legacy behaviour).
        var reads = new List<BisulfiteReadDto> { new("ATAGCTTA", 0) };
        Assert.That(AnnotationTools.MethylationFromBisulfite("ACAGCTTA", reads).Sites, Is.Empty);

        var all = AnnotationTools.MethylationFromBisulfite("ACAGCTTA", reads, new[] { "chg", "CHH" });
        Assert.That(all.Sites.Select(s => (s.Position, s.Type, s.MethylationLevel)),
            Is.EqualTo(new[] { (1, "CHG", 0.0), (4, "CHH", 1.0) }));

        // CpG merge (Bismark coverage2cytosine --merge_CpG): top C@1 methylated, bottom C opposite G@2 unmethylated → 1 of 2 at C@1.
        var both = new List<BisulfiteReadDto> { new("ACGTACGT", 0), new("ACATACGT", 0, ReverseStrand: true) };
        var merged = AnnotationTools.MethylationFromBisulfite(Reference, both, mergeStrands: true);
        Assert.That(merged.Sites[0], Is.EqualTo(new MethylationSiteDto(1, "CpG", "CG", 0.5, 2, false)));
        var heldBack = AnnotationTools.MethylationFromBisulfite(Reference, both, mergeStrands: true, maxStrandDiscordance: 0.5);
        Assert.That(heldBack.Sites.Any(s => s.Position == 1), Is.False, "100 % vs 0 % differ by more than 50 points");

        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationFromBisulfite(Reference, both, new[] { "N6A" }));
    }
}
