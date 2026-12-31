// B10 p25: sga-astat and sga-bam2de against the REAL scripts of the sga 0.10.15 package (apt, with samtools and abyss 2.3.7).
// Oracle: tools/review/oracles/B10/sga_bamtools_real_oracle.py (frozen rows sga_bamtools_real_oracle.jsonl: standard output of sga-astat; prefix.de and prefix.hist of sga-bam2de).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaBamTools_Tests
{
    private static List<JsonElement> Rows(string cmd) =>
        OracleData.ReadRows("sga_bamtools_real_oracle.jsonl").Where(r => r.GetProperty("cmd").GetString() == cmd).ToList();

    private static List<string> Sam(JsonElement row) => row.GetProperty("sam").EnumerateArray().Select(x => x.GetString()!).ToList();

    private static int[] Options(JsonElement row) => row.GetProperty("opts").EnumerateArray().Select(x => x.GetInt32()).ToArray();

    [Test]
    public void SgaAStat_EqualsRealScript()
    {
        var rows = Rows("astat");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(30));
        foreach (var row in rows)
        {
            var o = Options(row);
            var options = new SgaAStatOptions { MinLength = o[0], BootstrapContigs = o[1], Iterations = o[2], GenomeSize = o[3], NoDuplicates = o[4] == 1 };
            string expected = row.GetProperty("out").GetString()!;
            if (expected == "ERROR")
                Assert.Throws<InvalidOperationException>(() => SequenceAssembler.SgaAStat(Sam(row), options));
            else
                Assert.That(SequenceAssembler.SgaAStat(Sam(row), options).AStat, Is.EqualTo(expected));
        }
    }

    [Test]
    public void SgaBamToDe_EqualsRealScript()
    {
        var rows = Rows("b2d");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(15));
        foreach (var row in rows)
        {
            var o = Options(row);
            var options = new SgaBamToDeOptions { MinPairs = o[0], MinContigLength = o[1], MinDistance = o[2], MinAlign = o[3], Kmer = o[4] };
            string expected = row.GetProperty("out").GetString()!;
            if (expected == "ERROR")
            {
                Assert.Throws<InvalidOperationException>(() => SequenceAssembler.SgaBamToDe(Sam(row), options));
                continue;
            }

            var got = SequenceAssembler.SgaBamToDe(Sam(row), options);
            Assert.That(got.De, Is.EqualTo(expected));
            Assert.That(got.Histogram, Is.EqualTo(row.GetProperty("hist").GetString()));
        }
    }

    private static string Record(string contig, int position, string cigar = "50M", int flag = 0) =>
        $"r\t{flag}\t{contig}\t{position}\t60\t{cigar}\t*\t0\t0\t{new string('A', 50)}\t*";

    [Test]
    public void SgaAStat_ValuesOfOneContig()
    {
        // 10 reads of 50 bases on one 1049 bp contig: 1000 start positions, arrival rate 0.01 (genome size 1000)
        var sam = new List<string> { "@SQ\tSN:c\tLN:1049" };
        sam.AddRange(Enumerable.Range(1, 10).Select(i => Record("c", i)));
        sam.Add(Record("c", 1, flag: 4));
        sam.Add(Record("c", 1, cigar: "*"));
        var got = SequenceAssembler.SgaAStat(sam, new SgaAStatOptions { GenomeSize = 1000 });
        Assert.Multiple(() =>
        {
            Assert.That(got.AStat, Is.EqualTo("c\t1049\t1000\t10\t1.000000\t3.068528\n"));
            Assert.That((got.ArrivalRate, got.GenomeSize), Is.EqualTo((0.01, 1000L)));
            Assert.That(got.Records.Single().Reads, Is.EqualTo(10));
        });
    }

    [Test]
    public void SgaBamTools_RejectBadInput()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => SequenceAssembler.SgaAStat(null!));
            Assert.Throws<ArgumentNullException>(() => SequenceAssembler.SgaBamToDe(null!));
            Assert.Throws<InvalidOperationException>(() => SequenceAssembler.SgaAStat(["@SQ\tSN:c\tLN:100"]));
            Assert.Throws<InvalidOperationException>(() => SequenceAssembler.SgaBamToDe(["@SQ\tSN:c\tLN:100"]));
            Assert.Throws<FormatException>(() => SequenceAssembler.SgaAStat([Record("unknown", 1)]));
            Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.SgaBamToDe([], new SgaBamToDeOptions { MinPairs = 0 }));
        });
    }
}
