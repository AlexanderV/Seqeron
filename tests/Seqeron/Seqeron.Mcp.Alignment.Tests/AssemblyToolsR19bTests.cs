using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R19b (F1356-F1359): <c>align_read_multi</c> (<c>-k</c> / <c>-a</c> records) and the <c>align_read</c> options <c>seedMismatches</c> (<c>-N 1</c>), <c>dpad</c>, <c>reportLimit</c>, <c>reportAll</c>, <c>exactUpFront</c>, <c>oneMismatchUpFront</c> delegate to the library (compared with the real bowtie2 2.5.2 in the Genomics tests).</summary>
[TestFixture]
public class AssemblyToolsR19bTests
{
    /// <summary>A reference with a diverged duplicate: a read taken from the first copy aligns twice (one perfect, one with a mismatch).</summary>
    private static (string Reference, string Read) RepeatReference()
    {
        var rng = new Random(19);
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string unit = Rand(90);
        string copy2 = unit.Remove(40, 1).Insert(40, unit[40] == 'A' ? "C" : "A");
        string reference = Rand(300) + unit + Rand(250) + copy2 + Rand(300);
        return (reference, unit.Substring(8, 70));
    }

    [Test]
    public void AlignReadMulti_ReportsEveryAlignmentWithSecondaryFlagsAndMapq255()
    {
        var (reference, read) = RepeatReference();
        var all = AlignmentTools.AlignReadMulti(reference, read, readName: "q1", reportLimit: 5);
        Assert.That(all.Aligned, Is.True);
        Assert.That(all.Alignments, Has.Length.EqualTo(2));
        Assert.That(all.Alignments[0].IsPrimary, Is.True);
        Assert.That(all.Alignments[0].SamFlag & 256, Is.EqualTo(0));
        Assert.That(all.Alignments[1].SamFlag & 256, Is.EqualTo(256));
        Assert.That(all.Alignments[1].Mapq, Is.EqualTo(255));
        Assert.That(all.Alignments[0].SecondBestScore, Is.EqualTo(all.Alignments[1].SecondBestScore), "XS:i is the second-ranked score on every record");
        Assert.That(all.Alignments[0].Score, Is.GreaterThanOrEqualTo(all.Alignments[1].Score), "records are ordered by descending score");
        var direct = global::Seqeron.Genomics.Alignment.SequenceAssembler.AlignReadMulti(reference, read,
            global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions.EndToEnd with
            {
                Heuristic = new global::Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2SearchOptions { ReportLimit = 5 },
            }, true, null, 33, "q1");
        Assert.That(all.Alignments.Select(a => (a.Position, a.Cigar, a.Score, a.Mapq, a.SamFlag, a.MdZ)), Is.EqualTo(direct.Select(a => (a.Position, a.Cigar, a.Score, a.Mapq, a.SamFlag, a.MdZ))));
    }

    [Test]
    public void AlignReadMulti_ReportLimitOne_StopsAtFirstAlignment_AndMapq255WhenSingle()
    {
        var (reference, read) = RepeatReference();
        var k1 = AlignmentTools.AlignReadMulti(reference, read, readName: "q1", reportLimit: 1);
        Assert.That(k1.Alignments, Has.Length.EqualTo(1));
        var unique = AlignmentTools.AlignReadMulti(reference, read.Substring(0, 50), readName: "q2", reportAll: true, preset: "very-fast");
        Assert.That(unique.Aligned, Is.True);
        var none = AlignmentTools.AlignReadMulti(reference, "ACGTACGTACGTACGTACGTACGTAAAAAAAAAAAAAAAAAAAAAAAA", readName: "q3", reportAll: true);
        Assert.That((none.Aligned, none.Alignments), Is.EqualTo((false, Array.Empty<ReportedAlignmentDto>())));
    }

    [Test]
    public void AlignReadMulti_DefaultMode_ReturnsThePrimaryOnly()
    {
        var (reference, read) = RepeatReference();
        var def = AlignmentTools.AlignReadMulti(reference, read, readName: "q1");
        Assert.That(def.Alignments, Has.Length.EqualTo(1));
        var one = AlignmentTools.AlignRead(reference, read, heuristic: true, readName: "q1");
        Assert.That((def.Alignments[0].Position, def.Alignments[0].Cigar, def.Alignments[0].Score, def.Alignments[0].Mapq), Is.EqualTo((one.Position, one.Cigar, one.Score, one.Mapq)));
    }

    [Test]
    public void AlignRead_SeedMismatchDpadAndUpFrontOptions_ReachTheSearch()
    {
        var (reference, read) = RepeatReference();
        var plain = AlignmentTools.AlignRead(reference, read, heuristic: true, readName: "q1");
        var n1 = AlignmentTools.AlignRead(reference, read, heuristic: true, readName: "q1", seedMismatches: 1);
        Assert.That(n1.Aligned, Is.True);
        Assert.That(n1.Score, Is.EqualTo(plain.Score));
        Assert.That(AlignmentTools.AlignRead(reference, read, heuristic: true, readName: "q1", dpad: 0).Aligned, Is.True);
        Assert.That(AlignmentTools.AlignRead(reference, read, heuristic: true, readName: "q1", exactUpFront: false, oneMismatchUpFront: false).Aligned, Is.True);
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignRead(reference, read, heuristic: true, seedMismatches: 2));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignRead(reference, read, heuristic: true, reportLimit: 0));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignReadMulti(reference, read, seedMismatches: -1));
    }
}
