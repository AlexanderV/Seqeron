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
    public void FindSplitReadBreakpoints_WithReference_ReturnsAssembledCall()
    {
        // 400 bp deletion of a non-repetitive reference; two split reads with different SEQ.
        var random = new Random(7);
        string reference = new(Enumerable.Range(0, 2000).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        var records = new List<SamAlignmentInputDto>();
        foreach (var (name, left) in new[] { ("r1", 90), ("r2", 70) })
        {
            string head = reference[(800 - left)..800], tail = reference[1200..(1350 - left)];
            records.Add(new(name, 0, "c1", 800 - left + 1, 60, $"{left}M{150 - left}S", head + tail));
            records.Add(new(name, 2048, "c1", 1201, 60, $"{left}H{150 - left}M", tail));
        }

        var result = AnnotationTools.FindSplitReadBreakpoints(records,
            referenceSequences: new Dictionary<string, string> { ["c1"] = reference });
        var call = result.Breakpoints.Single();
        var assembly = result.Assemblies!.Single();

        Assert.Multiple(() =>
        {
            Assert.That((call.Type, call.SupportingReads, call.Quality), Is.EqualTo(("Deletion", 2, 60.0)));
            Assert.That(assembly.Consensus, Is.EqualTo(reference[730..800] + reference[1200..1260]));
            Assert.That(assembly.ReferenceAllele, Has.Length.EqualTo(401));
            Assert.That(assembly.AlternateAllele, Is.EqualTo(assembly.ReferenceAllele![..1]));
            Assert.That(assembly.AlignmentQuality, Is.EqualTo(1.0));
            Assert.That(AnnotationTools.FindSplitReadBreakpoints(records).Assemblies, Is.Null);
        });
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
