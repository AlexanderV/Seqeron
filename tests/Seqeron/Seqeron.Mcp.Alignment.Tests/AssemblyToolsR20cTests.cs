using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R20c (F1900-F1905): <c>align_read_pair</c> <c>reportLimit</c> / <c>reportAll</c> (<c>records</c>), <c>noForward</c> / <c>noReverse</c>, <c>seedMismatches</c> and the <c>XN:i</c> field of <c>align_read_multi</c>.</summary>
[TestFixture]
public class AssemblyToolsR20cTests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    /// <summary>A reference with a diverged duplicate of a 140-base unit, one pair per copy.</summary>
    private static (string Reference, string Read1, string Read2) RepeatPair()
    {
        var rng = new Random(20);
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string unit = Rand(200);
        string copy2 = unit.Remove(60, 1).Insert(60, unit[60] == 'A' ? "C" : "A");
        string reference = Rand(300) + unit + Rand(150) + copy2 + Rand(300);
        return (reference, unit[..60], Rc(unit[130..190]));
    }

    [Test]
    public void AlignReadPair_ReportLimit_ReturnsConcordantRecordsMate1ThenMate2PerPair()
    {
        var (reference, r1, r2) = RepeatPair();
        var res = AlignmentTools.AlignReadPair(reference, r1, r2, name1: "p1", name2: "p1", reportLimit: 5);
        Assert.That(res.Aligned, Is.True);
        Assert.That(res.Records, Is.Not.Null);
        Assert.That(res.Records!.Length % 2, Is.EqualTo(0));
        Assert.That(res.Records[0].IsPrimary && res.Records[1].IsPrimary, Is.True);
        Assert.That(res.Records[0].Mate, Is.EqualTo(1));
        Assert.That(res.Records[1].Mate, Is.EqualTo(2));
        Assert.That(res.Records[0].Kind, Is.EqualTo("concordant"));
        Assert.That(res.Records[0].SamFlag & 0x100, Is.EqualTo(0));
        foreach (var r in res.Records.Skip(2))
        {
            Assert.That(r.SamFlag & 0x100, Is.EqualTo(0x100));
            Assert.That(r.Mapq, Is.EqualTo(255));
        }

        Assert.That(res.Records[0].MateScore, Is.EqualTo(res.Records[1].Score));
        Assert.That(res.Records[0].MatePosition, Is.EqualTo(res.Records[1].Position));
        var direct = global::Seqeron.Genomics.Alignment.SequenceAssembler.AlignReadPairMulti(reference, r1, r2,
            global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions.EndToEnd with
            {
                Heuristic = new global::Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2SearchOptions { ReportLimit = 5 },
            }, null, "p1", "p1");
        Assert.That(res.Records.Select(x => (x.Mate, x.Position, x.Cigar, x.Score, x.Mapq, x.SamFlag, x.TemplateLength)), Is.EqualTo(direct.Select(x => (x.Mate, x.Position, x.Cigar, x.Score, x.Mapq, x.SamFlag, x.TemplateLength))));
    }

    [Test]
    public void AlignReadPair_NoForward_RemovesTheForwardStrandOfMate1AndTheReverseStrandOfMate2()
    {
        var (reference, r1, r2) = RepeatPair();
        var res = AlignmentTools.AlignReadPair(reference, r1, r2, name1: "p1", name2: "p1", noForward: true);
        Assert.That(res.Mate1?.Reverse != false, "mate 1 (forward in --fr) cannot align forward under --nofw");
        Assert.That(res.Mate2?.Reverse != true, "mate 2 (reverse in --fr) cannot align reverse under --nofw");
        Assert.That(res.Kind, Is.Not.EqualTo("concordant"));
    }

    [Test]
    public void AlignReadMulti_ReportsReferenceNs()
    {
        var rng = new Random(21);
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string left = Rand(200), right = Rand(200);
        string reference = left + "NN" + right;
        string read = string.Concat(left.AsSpan(150), "AC", right.AsSpan(0, 40));
        var res = AlignmentTools.AlignReadMulti(reference, read, readName: "q", reportLimit: 2);
        Assert.That(res.Alignments, Is.Not.Empty);
        Assert.That(res.Alignments[0].ReferenceNs, Is.EqualTo(2));
    }

    [Test]
    public void AbyssPathOverlap_Trim_DelegatesToTheLibrary()
    {
        const string adj = "0 50 100\t; 1+\t; \n1 60 100\t; 2+\t; 0+\n2 70 100\t;\t; 1+\n";
        const string paths = "9\t0+ 1+\n10\t1+ 2+\n";
        var res = AlignmentTools.AbyssPathOverlap(adj, paths, "trim");
        var direct = global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPathOverlap(adj, paths,
            new global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPathOverlapOptions(global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPathOverlapMode.Trim));
        Assert.That(res.Paths.Select(p => (p.Id, p.Path)), Is.EqualTo(direct.Paths.Select(p => (p.Id, p.Path))));
        Assert.That(res.RepeatContigs, Is.EqualTo(direct.RepeatContigs));
        Assert.That(res.OverlapRounds, Is.EqualTo(direct.OverlapRounds));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssPathOverlap(adj, paths, "merge"));
    }
}
