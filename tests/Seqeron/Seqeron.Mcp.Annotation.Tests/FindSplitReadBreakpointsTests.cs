using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class FindSplitReadBreakpointsTests
{
    private static List<SamAlignmentInputDto> Deletion() => new()
    {
        new("r1", 0, "c1", 9900, 60, "100M50S"), new("r1", 2048, "c1", 15000, 60, "100H50M"),
        new("r2", 0, "c1", 9910, 40, "90M60S"), new("r2", 2048, "c1", 15000, 40, "90H60M"),
    };

    [Test]
    public void FindSplitReadBreakpoints_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.FindSplitReadBreakpoints(Deletion()));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.FindSplitReadBreakpoints(null!));
    }

    [Test]
    public void FindSplitReadBreakpoints_Binding_MatchesDelly()
    {
        // Expected values: output of the DELLY 2.8.5 junction/cluster functions for these records.
        var call = AnnotationTools.FindSplitReadBreakpoints(Deletion()).Breakpoints.Single();

        Assert.That((call.Chromosome1, call.Position1, call.Strand1, call.Position2, call.Strand2, call.SupportingReads, call.Quality, call.Type),
            Is.EqualTo(("c1", 9999, '+', 14999, '-', 2, 50.0, "Deletion")));
    }

    [Test]
    public void ClipSide_RoundTripsFromFindSplitReadsIntoClustering()
    {
        var reads = AnnotationTools.FindSplitReads(new List<AlignmentInputDto>
        {
            new("a", "chr1", 901, "100M30S", new string('A', 130)),
            new("b", "chr1", 1001, "30S70M", new string('C', 100)),
        }).Reads;

        Assert.That(reads.Select(r => r.ClipSide), Is.EqualTo(new[] { "Right", "Left" }));
        // Same junction, opposite sides: not combined.
        Assert.That(AnnotationTools.ClusterSplitReads(reads).Breakpoints, Is.Empty);
        Assert.Throws<ArgumentException>(() =>
            AnnotationTools.ClusterSplitReads(new List<SplitReadDto> { reads[0] with { ClipSide = "middle" } }));
    }
}
