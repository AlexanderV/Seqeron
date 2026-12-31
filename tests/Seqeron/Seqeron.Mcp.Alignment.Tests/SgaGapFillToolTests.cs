using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>B10 p25: MCP surface of <c>sga_gapfill</c> (the library call is compared with real sga 0.10.15 in SequenceAssembler_SgaGapFill_Tests).</summary>
[TestFixture]
public class SgaGapFillToolTests
{
    private static string Dna(int seed, int n)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    [Test]
    public void SgaGapFill_ClosesTheGap_AndReportsTheCounters()
    {
        string g = Dna(1, 700);
        string[] reads = Enumerable.Range(0, 151).Select(i => g.Substring(i * 4, 100)).ToArray();
        var got = AlignmentTools.SgaGapFill(">s1\n" + g[..300] + new string('N', 50) + g[350..] + "\n", reads);
        Assert.Multiple(() =>
        {
            Assert.That(got.Output, Is.EqualTo(">s1\n" + g + "\n"));
            Assert.That((got.GapsAttempted, got.GapsFilled, got.FailedNoAnchor), Is.EqualTo((1, 1, 0)));
        });
    }

    [Test]
    public void SgaGapFill_ReportsBadInputAsArgumentException()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentTools.SgaGapFill(">a\nACGT\n", ["ACGN"]));
            Assert.Throws<ArgumentException>(() => AlignmentTools.SgaGapFill(">a\nACGT\n", [null!]));
            // the program's crash: k = 5 then -5 while the gap is open
            Assert.Throws<ArgumentException>(() => AlignmentTools.SgaGapFill(">a\nACGTNNNNACGT\n", ["ACGTACGT"], startKmer: 5, endKmer: 1));
        });
    }
}

/// <summary>B10 p25: MCP surface of <c>sga_astat</c> and <c>sga_bam2de</c> (library calls compared with the real scripts in SequenceAssembler_SgaBamTools_Tests).</summary>
[TestFixture]
public class SgaBamToolsToolTests
{
    private static string Record(string name, int flag, string contig, int position) =>
        $"{name}\t{flag}\t{contig}\t{position}\t60\t100M\t*\t0\t0\t{new string('A', 100)}\t*";

    [Test]
    public void SgaAStat_WritesTheAStatLine()
    {
        var sam = new List<string> { "@SQ\tSN:c\tLN:1099" };
        sam.AddRange(Enumerable.Range(1, 10).Select(i => Record("r", 0, "c", i)));
        var got = AlignmentTools.SgaAStat([.. sam], genomeSize: 1000);
        Assert.That(got.AStat, Is.EqualTo("c\t1099\t1000\t10\t1.000000\t3.068528\n"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaAStat(["@SQ\tSN:c\tLN:100"]));
    }

    [Test]
    public void SgaBamToDe_LinksTwoContigs_AndTheResultFeedsSgaScaffold()
    {
        var rng = new Random(5);
        var sam = new List<string> { "@SQ\tSN:contig-0\tLN:2000", "@SQ\tSN:contig-1\tLN:2000" };
        // fragments of about 300 bp over a genome of contig-0, a gap of 50 bp and contig-1
        for (int i = 0; i < 1500; i++)
        {
            int size = 280 + rng.Next(41), start = rng.Next(0, 4050 - size), end = start + size - 100;
            (string Contig, int Position)? Place(int a) => a + 100 <= 2000 ? ("contig-0", a + 1) : a >= 2050 ? ("contig-1", a - 2049) : null;
            if (Place(start) is not { } x || Place(end) is not { } y)
                continue;
            sam.Add(Record($"p{i}", 1 | 64 | 32, x.Contig, x.Position));
            sam.Add(Record($"p{i}", 1 | 128 | 16, y.Contig, y.Position));
        }

        var got = AlignmentTools.SgaBamToDe([.. sam]);
        Assert.That(got.De, Does.StartWith("contig-0 contig-1+,"));
        var scaffold = AlignmentTools.SgaScaffold([new string('A', 2000), new string('C', 2000)], ["contig-0", "contig-1"], [got.De]);
        Assert.That(scaffold.Scaffolds, Does.StartWith("contig-0\tcontig-1,"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaBamToDe(["@SQ\tSN:c\tLN:100"]));
    }
}

/// <summary>B10 p25: MCP surface of <c>sga_filter_bam</c> (the library call is compared with real sga 0.10.15 in SequenceAssembler_SgaFilterBam_Tests).</summary>
[TestFixture]
public class SgaFilterBamToolTests
{
    private static string Record(string name, int flag, string contig, int position) =>
        $"{name}\t{flag}\t{contig}\t{position}\t60\t50M\t*\t0\t0\t{new string('A', 50)}\t*";

    [Test]
    public void SgaFilterBam_KeepsTheGoodPair_FromSamOrBam()
    {
        string[] sam =
        [
            "@SQ\tSN:c1\tLN:3000", "@SQ\tSN:c2\tLN:3000",
            Record("keep", 81, "c1", 600), Record("keep", 129, "c2", 700), Record("end", 81, "c1", 100), Record("end", 129, "c2", 700),
        ];
        var got = AlignmentTools.SgaFilterBam(sam);
        var path = Path.GetTempFileName();
        try
        {
            File.WriteAllBytes(path, Seqeron.Genomics.IO.BamWriter.FromSamLines(sam));
            var fromBam = AlignmentTools.SgaFilterBam(bamFile: path);
            Assert.Multiple(() =>
            {
                Assert.That(got.SamLines, Is.EqualTo(new[] { sam[0], sam[1], sam[2], sam[3] }));
                Assert.That((got.TotalPairs, got.PairsWritten, got.CloseToEnd), Is.EqualTo((3, 1, 1)));
                Assert.That(fromBam.SamLines, Is.EqualTo(got.SamLines));
            });
        }
        finally
        {
            File.Delete(path);
        }
    }

    [Test]
    public void SgaFilterBam_NeedsExactlyOneInput()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentTools.SgaFilterBam());
            Assert.Throws<ArgumentException>(() => AlignmentTools.SgaFilterBam(["@SQ\tSN:c1\tLN:9"], "x.bam"));
            Assert.Throws<ArgumentException>(() => AlignmentTools.SgaFilterBam(["bad line"]));
        });
    }
}
