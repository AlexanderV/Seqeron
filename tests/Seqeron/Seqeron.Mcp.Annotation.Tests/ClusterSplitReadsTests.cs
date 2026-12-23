using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class ClusterSplitReadsTests
{
    private static SplitReadDto Read(string id, int primary) =>
        new(id, "chr1", primary, 2000, 30, "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA");

    // Two split reads sharing the junction -> one breakpoint.
    private static List<SplitReadDto> Reads() =>
        new() { Read("r1", 1000), Read("r2", 1004) };

    [Test]
    public void ClusterSplitReads_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.ClusterSplitReads(Reads()));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.ClusterSplitReads(null!));
    }

    [Test]
    public void ClusterSplitReads_Binding_InvokesSuccessfully()
    {
        // ClusterSplitReads delegates to FindBreakpoints: the breakpoint is the shared junction (2000), not the
        // alignment starts; quality is the number of supporting reads.
        var result = AnnotationTools.ClusterSplitReads(Reads());

        Assert.That(result.Breakpoints, Has.Count.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(result.Breakpoints[0].Position1, Is.EqualTo(2000));
            Assert.That(result.Breakpoints[0].Position2, Is.EqualTo(2000));
            Assert.That(result.Breakpoints[0].SupportingReads, Is.EqualTo(2));
            Assert.That(result.Breakpoints[0].Quality, Is.EqualTo(2.0).Within(1e-9));
        });
    }

    [Test]
    public void ClusterSplitReads_BelowMinSupport_ReturnsEmpty()
    {
        // A single split read is below the default minSupport of 2.
        var result = AnnotationTools.ClusterSplitReads(new List<SplitReadDto> { Read("r1", 1000) });
        Assert.That(result.Breakpoints, Is.Empty);
    }
}
