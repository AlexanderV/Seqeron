using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R9-WP2 (F770-F779): <c>align_read</c> / <c>align_read_pair</c> checkpoint options (<c>cminlen</c>, <c>cpow2</c>, <c>--tri</c>) delegate to the library's checkpointed backtrace.</summary>
[TestFixture]
public class AssemblyToolsR9Wp2Tests
{
    private static string RandomRef(int n, int seed)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    private static string Mutated(string reference, int start, int length, int[] mismatchAt)
    {
        var c = reference.Substring(start, length).ToCharArray();
        foreach (int p in mismatchAt) c[p] = c[p] == 'A' ? 'C' : 'A';
        return new string(c);
    }

    [Test]
    public void AlignRead_LongRead_UsesTheCheckpointedBacktrace_AndMatchesTheLibrary()
    {
        string reference = RandomRef(3000, 21);
        string read = Mutated(reference, 400, 2010, [100, 600, 1200, 1800]);
        foreach (bool local in new[] { false, true })
        foreach (bool tri in new[] { false, true })
        {
            var r = AlignmentTools.AlignRead(reference, read, placementMode: local ? "local" : "end-to-end", heuristic: true, readName: "ck/1",
                checkpointMinLength: 2000, checkpointPow2: 4, checkpointTriangles: tri);
            var direct = global::Seqeron.Genomics.Alignment.SequenceAssembler.AlignRead(reference, read,
                new global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions
                {
                    Mode = local ? global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.Local : global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.EndToEnd,
                    Heuristic = new global::Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2SearchOptions { CheckpointTriangles = tri },
                }, true, null, 33, "ck/1");
            Assert.That(r.Aligned, Is.True, $"local {local} tri {tri}");
            Assert.That((r.Position, r.ReferenceEnd, r.Cigar, r.Score, r.Mapq),
                Is.EqualTo((direct!.Value.Position, direct.Value.ReferenceEnd, direct.Value.Cigar, direct.Value.Score, direct.Value.Mapq)), $"local {local} tri {tri}");
        }
    }

    [Test]
    public void AlignRead_EndToEnd_FourMismatchesOf2010Bases_ScoreIsTheMismatchPenalties()
    {
        string reference = RandomRef(3000, 21);
        string read = Mutated(reference, 400, 2010, [100, 600, 1200, 1800]);
        var r = AlignmentTools.AlignRead(reference, read, heuristic: true, readName: "ck/1");
        Assert.Multiple(() =>
        {
            Assert.That(r.Aligned, Is.True);
            Assert.That(r.Position, Is.EqualTo(400));
            Assert.That(r.Cigar, Is.EqualTo("2010M"));
            Assert.That(r.Score, Is.EqualTo(-24)); // 4 x --mp 6 at the default quality
        });
    }

    [Test]
    public void AlignRead_RejectsInvalidCheckpointOptions()
    {
        string reference = RandomRef(500, 3);
        string read = reference.Substring(100, 60);
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignRead(reference, read, heuristic: true, checkpointPow2: 0));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignRead(reference, read, heuristic: true, checkpointPow2: 17));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignRead(reference, read, heuristic: true, checkpointMinLength: 0));
    }

    [Test]
    public void AlignReadPair_LongMates_AreAlignedConcordantly_WithTheCheckpointedBacktrace()
    {
        string reference = RandomRef(6000, 33);
        string m1 = Mutated(reference, 500, 2000, [50, 900]);
        string rcSource = Mutated(reference, 1900, 2000, [300]);
        string m2 = new(rcSource.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var r = AlignmentTools.AlignReadPair(reference, m1, m2, "lp/1", "lp/2", minFragment: 0, maxFragment: 4000);
        Assert.Multiple(() =>
        {
            Assert.That(r.Aligned, Is.True);
            Assert.That(r.Kind, Is.EqualTo("concordant"));
            Assert.That(r.Mate1!.Position, Is.EqualTo(500));
            Assert.That(r.Mate2!.Position, Is.EqualTo(1900));
        });
    }
}
