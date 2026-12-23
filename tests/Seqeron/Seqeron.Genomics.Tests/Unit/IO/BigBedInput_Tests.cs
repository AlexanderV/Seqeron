using System.IO.Compression;
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.IO;
using BigBedWriteOptions = Seqeron.Genomics.IO.BigBedWriteOptions; // the bedToBigBed options; Seqeron.Genomics.Infrastructure has the Biopython alignment writer ones

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// bigBed input as bedToBigBed 2.10 takes it (F127-F130): <c>-fixScores</c>, compressed files (kent
/// <c>linefile.c</c> getDecompressor), bytes that are not UTF-8, and a one-base block overlap read back. The
/// verdicts and files are compared with the binary by <c>tools/review/oracles/B20/writers_crosscheck.py bedinput</c>.
/// </summary>
[TestFixture]
[Category("IO")]
[FixtureLifeCycle(LifeCycle.InstancePerTestCase)]
public class BigBedInput_Tests
{
    private static readonly Dictionary<string, long> Sizes = new() { ["chr1"] = 1000 };

    private string _directory = null!;

    [SetUp]
    public void SetUp() => _directory = Directory.CreateTempSubdirectory("bbin").FullName;

    [TearDown]
    public void TearDown() => Directory.Delete(_directory, recursive: true);

    private string Save(string name, byte[] content)
    {
        var path = Path.Combine(_directory, name);
        File.WriteAllBytes(path, content);
        return path;
    }

    private static byte[] Gzip(byte[] content)
    {
        var output = new MemoryStream();
        using (var gzip = new GZipStream(output, CompressionLevel.Optimal, leaveOpen: true))
            gzip.Write(content);
        return output.ToArray();
    }

    private static readonly byte[] Bed = Encoding.ASCII.GetBytes(
        string.Concat(Enumerable.Range(0, 3000).Select(i => $"chr1\t{i / 10}\t900\tn{i}\n")));

    private static List<BigBedItem> Read(string path) => BigBedWriter.ReadBedItems(path).ToList();

    [Test]
    public void ReadBedItems_Gzip_ReadsAllMembersAsGzipDoes()
    {
        var expected = BigBedWriter.ReadBedItems(new StringReader(Encoding.ASCII.GetString(Bed))).ToList();
        var split = Gzip(Bed[..100]).Concat(Gzip([])).Concat(Gzip(Bed[100..])).Concat(Gzip([])).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(Read(Save("a.bed.gz", Gzip(Bed))), Is.EqualTo(expected));
            Assert.That(Read(Save("m.bed.gz", split)), Is.EqualTo(expected), "concatenated and empty members");
            Assert.That(Read(Save("z.bed.gz", [.. Gzip(Bed), .. new byte[600]])), Is.EqualTo(expected), "zero padding");
        });
    }

    // gzip -dc exits with an error on each of these, so bedToBigBed fails; GZipStream alone would return data.
    [TestCase("truncated")]
    [TestCase("no trailer")]
    [TestCase("wrong CRC")]
    [TestCase("trailing data")]
    [TestCase("not gzip")]
    [TestCase("empty file")]
    public void ReadBedItems_DamagedGzip_Throws(string damage)
    {
        var good = Gzip(Bed);
        var bytes = damage switch
        {
            "truncated" => good[..(good.Length / 2)],
            "no trailer" => good[..^8],
            "wrong CRC" => [.. good[..^8], (byte)(good[^8] ^ 1), .. good[^7..]],
            "trailing data" => [.. good, 1, 2, 3],
            "not gzip" => Bed,
            _ => Array.Empty<byte>()
        };
        var path = Save("d.bed.gz", bytes);

        Assert.That(() => Read(path), NUnit.Framework.Throws.TypeOf<InvalidDataException>());
    }

    [Test]
    public void ReadBedItems_ZipWithOneEntry_IsDecompressed_OtherCompressionsAreRejected()
    {
        var zip = Path.Combine(_directory, "a.bed.zip");
        using (var archive = ZipFile.Open(zip, ZipArchiveMode.Create))
        {
            using var entry = archive.CreateEntry("a.bed").Open();
            entry.Write(Bed);
        }

        Assert.That(Read(zip), Has.Count.EqualTo(3000));
        using (var archive = ZipFile.Open(zip, ZipArchiveMode.Update))
            archive.CreateEntry("b.bed");

        Assert.Multiple(() =>
        {
            Assert.That(() => Read(zip), NUnit.Framework.Throws.TypeOf<InvalidDataException>(), "two entries");
            Assert.That(() => Read(Save("a.bed.bz2", "BZh9"u8.ToArray())), NUnit.Framework.Throws.TypeOf<InvalidDataException>());
            Assert.That(() => Read(Save("a.bed.Z", [0x1f, 0x9d, 0x90])), NUnit.Framework.Throws.TypeOf<InvalidDataException>());
        });
    }

    [Test]
    public void ReadChromosomeSizes_Gzip_IsDecompressed() =>
        Assert.That(BigBedWriter.ReadChromosomeSizes(Save("s.gz", Gzip("chr1\t1000\n"u8.ToArray()))),
            Is.EqualTo(Sizes));

    [Test]
    public void NonUtf8Bytes_AreStoredAndReadBackUnchanged()
    {
        byte[] bed = [.. "chr"u8, 0xFC, .. "\t0\t10\tn"u8, 0xE9, 0xFF, .. "\t"u8, 0xC3, 0xA9, 0xED, 0xB2, 0x80, (byte)'\n'];
        var sizes = BigBedWriter.ReadChromosomeSizes(Save("s", [.. "chr"u8, 0xFC, .. "\t500\n"u8]));
        var output = Path.Combine(_directory, "a.bb");

        BigBedWriter.Write(output, BigBedWriter.ReadBedItems(Save("a.bed", bed)), sizes,
            new BigBedWriteOptions { Compress = false, DefinedFieldCount = 4, ExtraIndexFields = ["name"] });

        using var reader = BigBedReader.Open(output);
        var item = reader.ReadItems().Single();
        Assert.Multiple(() =>
        {
            Assert.That(BigBedText.GetBytes(item.Chrom), Is.EqualTo(new byte[] { (byte)'c', (byte)'h', (byte)'r', 0xFC }));
            Assert.That(BigBedText.GetBytes(item.Rest), Is.EqualTo(bed[10..^1]));
            Assert.That(reader.QueryByName(item.RestFields[0], "name"), Has.Exactly(1).Items);
            Assert.That(File.ReadAllBytes(output).AsSpan().IndexOf(bed.AsSpan(10, bed.Length - 11)), Is.Positive);
        });
    }

    [TestCase("foo", "0")]
    [TestCase("-5", "0")]
    [TestCase("+7", "0")]
    [TestCase("1.5", "0")]
    [TestCase("", "0")]
    [TestCase("5000", "1000")]
    [TestCase("0007", "7")]
    [TestCase("1000", "1000")]
    public void FixScores_StoresWhatBedToBigBedStores(string score, string stored)
    {
        var output = Path.Combine(_directory, "f.bb");
        var item = new BigBedItem("chr1", 0, 10, $"a\t{score}\t+");

        BigBedWriter.Write(output, [item], Sizes, new BigBedWriteOptions { FixScores = true });

        using var reader = BigBedReader.Open(output);
        Assert.That(reader.ReadItems().Single().Rest, Is.EqualTo($"a\t{stored}\t+"));
    }

    [Test]
    public void FixScores_ScoreAsLastColumn_IsFixed_CustomColumnFiveIsKept()
    {
        // bedToBigBed 2.10 stores a last-column score unchanged and writes 0 over a custom column 5.
        var output = Path.Combine(_directory, "f.bb");
        BigBedWriter.Write(output, [new BigBedItem("chr1", 0, 10, "a\t5000")], Sizes,
            new BigBedWriteOptions { FixScores = true });
        using (var reader = BigBedReader.Open(output))
            Assert.That(reader.ReadItems().Single().Rest, Is.EqualTo("a\t1000"));

        BigBedWriter.Write(output, [new BigBedItem("chr1", 0, 10, "a\tfoo")], Sizes,
            new BigBedWriteOptions { FixScores = true, DefinedFieldCount = 4 });
        using (var reader = BigBedReader.Open(output))
            Assert.That(reader.ReadItems().Single().Rest, Is.EqualTo("a\tfoo"));
    }

    [Test]
    public void FixScores_ScoreBeyond32Bits_Throws() =>
        Assert.That(() => BigBedWriter.Write(Stream.Null,
                [new BigBedItem("chr1", 0, 10, "a\t99999999999999999999")], Sizes,
                new BigBedWriteOptions { FixScores = true }),
            NUnit.Framework.Throws.TypeOf<InvalidDataException>());

    [Test]
    public void ReadRecords_OneBaseBlockOverlap_IsReadBack()
    {
        var output = Path.Combine(_directory, "o.bb");
        var item = new BigBedItem("chr1", 0, 10, "n\t0\t+\t0\t10\t0\t2\t5,6,\t0,4,");
        BigBedWriter.Write(output, [item], Sizes, new BigBedWriteOptions { AllowOneBaseOverlap = true });

        using var reader = BigBedReader.Open(output);
        var record = reader.ReadRecords().Single();

        Assert.That(record.BlockStarts, Is.EqualTo(new long[] { 0, 4 }));
        Assert.That(record.BlockSizes, Is.EqualTo(new long[] { 5, 6 }));
    }
}
