using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class FindMethylationSitesTests
{
    [Test]
    public void FindMethylationSites_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.FindMethylationSites("CG"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindMethylationSites(""));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FindMethylationSites(null!));
    }

    [Test]
    public void FindMethylationSites_Binding_InvokesSuccessfully()
    {
        // EpigeneticsAnalyzer.FindMethylationSites classifies each cytosine into CpG/CHG/CHH context
        // and reports 0-based position + up-to-3-base context window; level/coverage are 0 (no reads).
        // CAGCTTCG: idx0 CHG "CAG"; idx3 CHH "CTT"; idx6 CpG "CG" (2-base terminal window).
        var result = AnnotationTools.FindMethylationSites("CAGCTTCG");

        Assert.That(result.Sites, Has.Count.EqualTo(3));
        Assert.Multiple(() =>
        {
            Assert.That(result.Sites[0].Position, Is.EqualTo(0));
            Assert.That(result.Sites[0].Type, Is.EqualTo("CHG"));
            Assert.That(result.Sites[0].Context, Is.EqualTo("CAG"));

            Assert.That(result.Sites[1].Position, Is.EqualTo(3));
            Assert.That(result.Sites[1].Type, Is.EqualTo("CHH"));
            Assert.That(result.Sites[1].Context, Is.EqualTo("CTT"));

            Assert.That(result.Sites[2].Position, Is.EqualTo(6));
            Assert.That(result.Sites[2].Type, Is.EqualTo("CpG"));
            Assert.That(result.Sites[2].Context, Is.EqualTo("CG"));

            // Sequence-only input carries no bisulfite evidence.
            Assert.That(result.Sites[0].MethylationLevel, Is.EqualTo(0));
            Assert.That(result.Sites[0].Coverage, Is.EqualTo(0));
        });
    }

    [Test]
    public void FindMethylationSites_NoCytosineContext_ReturnsEmpty()
    {
        // No classifiable cytosine (all A/T) -> no sites.
        Assert.That(AnnotationTools.FindMethylationSites("ATATAT").Sites, Is.Empty);
    }

    [Test]
    public void FindMethylationSites_IncludeReverseStrand_AddsComplementaryStrandCytosines()
    {
        // CAGCTTCG (C0 A1 G2 C3 T4 T5 C6 G7). Bismark GA rule on the forward G's:
        // G2: upstream A (H), second upstream C -> CHG, read 5'->3' on the bottom strand "CTG";
        // G7: upstream C -> CpG, window T5 C6 G7 -> "CGA".
        var result = AnnotationTools.FindMethylationSites("CAGCTTCG", includeReverseStrand: true);

        Assert.That(result.Sites.Select(x => (x.Position, x.Type, x.Context, x.ReverseStrand)), Is.EqualTo(new[]
        {
            (0, "CHG", "CAG", false),
            (2, "CHG", "CTG", true),
            (3, "CHH", "CTT", false),
            (6, "CpG", "CG", false),
            (7, "CpG", "CGA", true),
        }));
        Assert.That(AnnotationTools.FindMethylationSites("CAGCTTCG").Sites.Any(x => x.ReverseStrand), Is.False);
    }
}
