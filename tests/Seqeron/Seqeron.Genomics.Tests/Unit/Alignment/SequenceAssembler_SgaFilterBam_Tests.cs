// B10 p25: sga filterBAM against the REAL sga 0.10.15 (apt 0.10.15-7build1, BamTools 2.5.2).
// Oracle: tools/review/oracles/B10/sga_filterbam_real_oracle.py (frozen rows sga_filterbam_real_oracle.jsonl: decompressed output BAM and the "Total ..." lines, program aborts).

using System.Globalization;
using System.IO.Compression;
using System.Text;
using System.Text.Json;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaFilterBam_Tests
{
    private static byte[] Inflate(byte[] bgzf)
    {
        using var gzip = new GZipStream(new MemoryStream(bgzf), CompressionMode.Decompress);
        var output = new MemoryStream();
        gzip.CopyTo(output);
        return output.ToArray();
    }

    [Test]
    public void SgaFilterBam_EqualsRealSga()
    {
        var rows = OracleData.ReadRows("sga_filterbam_real_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(60));
        var totals = new int[9];
        int aborts = 0;
        foreach (var row in rows)
        {
            var o = row.GetProperty("opts").EnumerateArray().ToArray();
            var options = new SgaFilterBamOptions
            {
                MaxDistance = o[0].GetInt32(), MaxErrorRate = double.Parse(o[1].GetString()!, CultureInfo.InvariantCulture), MinQuality = o[2].GetInt32(),
                MaxKmerDepth = o[3].GetInt32(),
                Asqg = row.GetProperty("asqg").GetString(),
                IndexReads = row.GetProperty("reads").ValueKind == JsonValueKind.Null ? null : row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList(),
            };
            var bam = row.GetProperty("bam").GetBytesFromBase64();
            string report = row.GetProperty("report").GetString()!;
            if (report == "ERROR")
            {
                aborts++;
                Assert.That(Assert.Catch(() => SequenceAssembler.SgaFilterBam(bam, options)), Is.InstanceOf<InvalidOperationException>().Or.InstanceOf<InvalidDataException>());
                continue;
            }

            var got = SequenceAssembler.SgaFilterBam(bam, options);
            Assert.That(got.Report, Is.EqualTo(report));
            Assert.That(Inflate(got.Bam), Is.EqualTo(row.GetProperty("out").GetBytesFromBase64()));
            totals = totals.Zip(report.Trim().Split('\n'), (a, line) => a + int.Parse(line.Split(": ")[1], CultureInfo.InvariantCulture)).ToArray();
        }

        Assert.That(totals, Has.All.GreaterThan(0), "every counter of the program occurs in the corpus");
        Assert.That(aborts, Is.GreaterThan(0));
    }

    private static string Record(string name, int flag, string contig, int position, int mapq = 60, params string[] tags) =>
        string.Join('\t', [name, flag.ToString(CultureInfo.InvariantCulture), contig, position.ToString(CultureInfo.InvariantCulture),
            mapq.ToString(CultureInfo.InvariantCulture), "50M", "*", "0", "0", new string('A', 50), "*", .. tags]);

    private static byte[] Bam(params string[] records) =>
        BamWriter.FromSamLines(["@HD\tVN:1.6", "@SQ\tSN:c1\tLN:3000", "@SQ\tSN:c2\tLN:3000", .. records]);

    [Test]
    public void SgaFilterBam_AppliesTheFiltersOfTheProgram()
    {
        var bam = Bam(
            Record("keep", 81, "c1", 600), Record("keep", 129, "c2", 700),
            Record("end", 81, "c1", 100), Record("end", 129, "c2", 700),
            Record("fr", 65, "c1", 600), Record("fr", 145, "c1", 900),
            Record("low", 81, "c1", 600, mapq: 3), Record("low", 129, "c2", 700),
            // samtools stores NM as an unsigned byte, which the program cannot read: the error filter does not fire
            Record("nm", 81, "c1", 600, tags: "NM:i:40"), Record("nm", 129, "c2", 700));
        var got = SequenceAssembler.SgaFilterBam(bam, new SgaFilterBamOptions { MaxErrorRate = 0 });
        Assert.Multiple(() =>
        {
            Assert.That((got.TotalPairs, got.PairsWritten, got.CloseToEnd, got.ByOrientation, got.ByQuality, got.ByErrorRate), Is.EqualTo((6, 2, 1, 1, 1, 0)));
            Assert.That(BamReader.Read(got.Bam).Records.Select(r => r.ReadName), Is.EqualTo(new[] { "keep", "keep", "nm", "nm" }));
        });
    }

    [Test]
    public void SgaFilterBam_WithAGraph_KeepsOnlyShortPairs()
    {
        var bam = Bam(Record("short", 81, "c1", 600), Record("short", 129, "c1", 700), Record("long", 81, "c1", 600), Record("long", 129, "c1", 2000));
        var bytes = BamReader.Read(bam);
        var withInsert = BamWriter.FromSamLines([.. bytes.HeaderLines(), .. bytes.ToSamLines(false).Select((line, i) =>
        {
            var f = line.Split('\t');
            f[8] = i < 2 ? "150" : "1450";
            return string.Join('\t', f);
        })]);
        var graph = "HT\tVN:i:1\tTE:i:0\nVT\tc1\t" + new string('A', 3000) + "\nVT\tc2\t" + new string('A', 3000) + "\n";
        var got = SequenceAssembler.SgaFilterBam(withInsert, new SgaFilterBamOptions { Asqg = graph });
        Assert.Multiple(() =>
        {
            Assert.That((got.PairsWritten, got.ByDistance), Is.EqualTo((1, 2)));
            Assert.That(BamReader.Read(got.Bam).Records.Select(r => r.ReadName), Is.EqualTo(new[] { "short", "short" }));
        });
    }

    [Test]
    public void SgaFilterBam_RewritesTheHeaderAsBamTools()
    {
        var bam = BamWriter.FromSamText("@CO\tc\n@PG\tID:a\tVN:1\tPP:b\tCL:x\n@SQ\tSN:c1\tXX:1\tLN:9\n@HD\tSO:unsorted\tVN:1.6\n");
        var got = BamReader.Read(SequenceAssembler.SgaFilterBam(bam).Bam);
        Assert.That(got.HeaderText, Is.EqualTo("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:9\tXX:1\n@PG\tID:a\tCL:x\tPP:b\tVN:1\n@CO\tc\n"));
    }

    [Test]
    public void SgaFilterBam_RejectsWhatTheProgramRejects()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => SequenceAssembler.SgaFilterBam(null!));
            Assert.Throws<InvalidDataException>(() => SequenceAssembler.SgaFilterBam(Encoding.ASCII.GetBytes("not a bam")));
            Assert.Throws<InvalidOperationException>(() => SequenceAssembler.SgaFilterBam(Bam(Record("a", 81, "c1", 600), Record("b", 129, "c2", 700))));
        });
    }

    [Test]
    public void ReadRaw_WriteRaw_KeepsTheRecordBlocks()
    {
        var bam = Bam(Record("a", 81, "c1", 600, tags: "NM:i:3"));
        var raw = BamReader.ReadRaw(new MemoryStream(bam));
        var output = new MemoryStream();
        BamWriter.WriteRaw(output, raw.HeaderText, raw.References, raw.Records);
        Assert.That(Inflate(output.ToArray()), Is.EqualTo(Inflate(bam)));
    }
}
