using System.IO.Compression;
using System.Security.Cryptography;
using NUnit.Framework;
using Seqeron.Mcp.Parsers.Tools;

namespace Seqeron.Mcp.Parsers.Tests;

// B20 audit R2-WP4 (A2-15): bgzf_compress, tabix_index, bcf_write, bigbed_write.
// Byte expectations: UCSC bedToBigBed v2.10; region results: the input lines.
[TestFixture]
public class BinaryWriteToolTests
{
    private string _directory = null!;

    [OneTimeSetUp]
    public void CreateDirectory() => _directory = Directory.CreateTempSubdirectory("seqeron-mcp-write-").FullName;

    [OneTimeTearDown]
    public void RemoveDirectory() => Directory.Delete(_directory, recursive: true);

    private string Target(string name) => Path.Combine(_directory, name);

    [Test]
    public void BgzfCompress_ThenTabixIndex_AnswersRegionQueries()
    {
        const string text = "chr1\t10\t20\nchr1\t100\t200\nchr2\t5\t6\n";
        var source = Target("a.bed");
        File.WriteAllText(source, text);

        var compressed = ParsersTools.BgzfCompress(source, source + ".gz");
        var index = ParsersTools.TabixIndexBuild(source + ".gz", "bed");

        Assert.That(compressed.UncompressedBytes, Is.EqualTo(text.Length));
        Assert.That(index.IndexPath, Is.EqualTo(source + ".gz.tbi"));
        Assert.That(index.Format, Is.EqualTo("tbi"));
        Assert.That(ParsersTools.TabixQuery(source + ".gz", "chr1", 150, 160).Lines,
            Is.EqualTo(new[] { "chr1\t100\t200" }));
        Assert.That(() => ParsersTools.BgzfCompress(source, source), Throws.ArgumentException);
        Assert.That(() => ParsersTools.TabixIndexBuild(source, "bed"), Throws.ArgumentException);
        Assert.That(() => ParsersTools.TabixIndexBuild(source + ".gz", "xml"), Throws.ArgumentException);
    }

    [Test]
    public void BcfWrite_ThenTabixIndex_ReadsBack()
    {
        const string vcf = "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n" +
            "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"d\">\n" +
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\trs1\tA\tG\t50\tPASS\tDB\n";
        var path = Target("a.bcf");

        var written = ParsersTools.BcfWrite(path, vcf);
        var index = ParsersTools.TabixIndexBuild(path, "bcf");

        Assert.That(written.RecordsWritten, Is.EqualTo(1));
        Assert.That(index.Format, Is.EqualTo("csi"));
        var records = ParsersTools.VcfQueryRegion(path, "chr1", 100, 100).Records;
        Assert.That(records.Select(r => (r.Chrom, r.Pos, r.Id)), Is.EqualTo(new[] { ("chr1", 100, "rs1") }));

        var bad = Target("bad.bcf");
        Assert.That(() => ParsersTools.BcfWrite(bad, vcf.Replace("\tDB\n", "\tXX\n")), Throws.ArgumentException);
        Assert.That(File.Exists(bad), Is.False);
    }

    [Test]
    public void BigBedWrite_Uncompressed_EqualsBedToBigBed()
    {
        const string bed =
            "chr2\t10\t50\ta\t100\t+\nchr2\t30\t80\tb\t200\t-\nchr2\t80\t80\tc\t0\t.\nchr1\t5\t2000\td\t1000\t+\n";
        var path = Target("a.bb");

        var result = ParsersTools.BigBedWrite(path, bed, "chr1\t10000\nchr2\t5000\n",
            bedFields: 6, extraIndex: "name", compress: false);

        Assert.That((result.ItemCount, result.Chromosomes, result.FieldCount, result.DefinedFieldCount),
            Is.EqualTo((4L, 2, 6, 6)));
        Assert.That(Convert.ToHexString(SHA256.HashData(File.ReadAllBytes(path))),
            Is.EqualTo("626D475F61A5B5F6291C1F4F1BF3352BBCBEC5BBC8C868086F7A0CA8724A3EF7"));

        var bad = Target("bad.bb");
        Assert.That(() => ParsersTools.BigBedWrite(bad, "chr9\t1\t2\n", "chr1\t10\n"), Throws.ArgumentException);
        Assert.That(File.Exists(bad), Is.False);
    }
}
