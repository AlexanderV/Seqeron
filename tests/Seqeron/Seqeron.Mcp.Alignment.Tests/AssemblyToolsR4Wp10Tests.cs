using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R4-WP10: <c>align_read</c> heuristic option and the <c>align_read_pair</c> tool (Bowtie 2 heuristic / paired-end search).</summary>
[TestFixture]
public class AssemblyToolsR4Wp10Tests
{
    private static string RandomRef(int n, int seed)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    [Test]
    public void AlignRead_Heuristic_MatchesLibraryAndIsDeterministic()
    {
        string reference = RandomRef(900, 3);
        string read = reference.Substring(200, 60);
        var r = AlignmentTools.AlignRead(reference, read, heuristic: true, readName: "x/1");
        Assert.Multiple(() =>
        {
            Assert.That(r.Aligned, Is.True);
            Assert.That((r.Position, r.Score, r.Mapq), Is.EqualTo((200, 0, 42)));
        });
        Assert.That(AlignmentTools.AlignRead(reference, read, heuristic: true, readName: "x/1"), Is.EqualTo(r));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignRead(reference, read, heuristic: true, seedLength: 40));
        // R5-WP1: --local is implemented in the heuristic search (see AssemblyToolsR5Wp1Tests).
        Assert.DoesNotThrow(() => AlignmentTools.AlignRead(reference, read, placementMode: "local", heuristic: true));
    }

    [Test]
    public void AlignReadPair_Concordant_ReportsFlagsAndTlen()
    {
        string reference = RandomRef(2000, 5);
        string frag = reference.Substring(400, 300);
        var r = AlignmentTools.AlignReadPair(reference, frag[..50], Rc(frag[^50..]), "p/1", "p/2");
        Assert.Multiple(() =>
        {
            Assert.That(r.Aligned, Is.True);
            Assert.That(r.Kind, Is.EqualTo("concordant"));
            Assert.That(r.Mate1!.Position, Is.EqualTo(400));
            Assert.That(r.Mate2!.Position, Is.EqualTo(650));
            Assert.That((r.Mate1.TemplateLength, r.Mate2.TemplateLength), Is.EqualTo((300, -300)));
            Assert.That((r.Mate1.SamFlag, r.Mate2.SamFlag), Is.EqualTo((99, 147)));
        });
        var tight = AlignmentTools.AlignReadPair(reference, frag[..50], Rc(frag[^50..]), "p/1", "p/2", maxFragment: 200);
        Assert.That(tight.Kind, Is.EqualTo("discordant"));
    }

    [Test]
    public void AlignReadPair_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignReadPair("ACGTACGTACGT", "ACGTAC", "ACGTAC", orientation: "zz"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignReadPair("ACGTACGTACGT", "ACGTAC", "ACGTAC", minFragment: 600, maxFragment: 500));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignReadPair(null!, "ACGTAC", "ACGTAC"));
    }
}
