using System.Buffers.Binary;
using System.IO.Compression;
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

// Every file reader of gzip / BGZF input fails on a truncated or corrupt file. Reference behaviour (checked with
// gzip 1.12, bgzip / bcftools 1.19, pysam 0.24.1): a cut inside a gzip or BGZF file makes gzip -t, bgzip -t,
// bcftools and pysam fail; a cut on a BGZF block boundary leaves a valid gzip file that bcftools view and pysam
// VariantFile reject for the missing end-of-file marker (SAMv1 4.1.2).
[TestFixture]
[Category("PARSE-VCF-001")]
public class CompressedInput_Truncation_Tests
{
    private const int Records = 4000; // text above 65280 bytes: at least two BGZF blocks

    private string _directory = null!;

    [OneTimeSetUp]
    public void Create() => _directory = Directory.CreateTempSubdirectory("seqeron-truncated-").FullName;

    [OneTimeTearDown]
    public void Remove() => Directory.Delete(_directory, recursive: true);

    private static string Lines(Func<int, string> line, string header = "") =>
        header + string.Concat(Enumerable.Range(1, Records).Select(line));

    private static readonly string Vcf = Lines(i => $"1\t{i * 10}\trs{i * 7919}\tA\tG\t{i % 90}\tPASS\tDP={i % 50}\n",
        "##fileformat=VCFv4.3\n##contig=<ID=1,length=100000000>\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");

    private static readonly Dictionary<string, (string Text, Func<string, int> Count)> Readers = new()
    {
        ["vcf"] = (Vcf, p => VcfParser.ParseFile(p).Count()),
        ["vcfHeader"] = (Vcf, p => VcfParser.ParseFileWithHeader(p).Records.Count()),
        ["vcfValidate"] = (Vcf, p => VcfParser.ValidateFile(p).Count),
        ["fasta"] = (Lines(i => $">s{i}\nACGTACGTAGCATCGATCGA\n"), p => FastaParser.ParseFile(p).Count()),
        ["fastaAlphabet"] = (Lines(i => $">s{i}\nACGTNNNNRYACGTACGTAC\n"), p => FastaParser.ParseFile(p, SequenceAlphabet.IupacNucleotide).Count()),
        ["fastaAsync"] = (Lines(i => $">s{i}\nACGTACGTAGCATCGATCGA\n"), p => CountAsync(FastaParser.ParseFileAsync(p))),
        ["fastq"] = (Lines(i => $"@r{i}\nACGTACGTAC\n+\nIIIII#IIII\n"), p => FastqParser.ParseFile(p).Count()),
        ["fastqPhred33"] = (Lines(i => $"@r{i}\nACGTACGTAC\n+\nIIIII#IIII\n"), p => FastqParser.ParseFile(p, QualityEncoding.Phred33).Count()),
        ["gff"] = (Lines(i => $"1\tsrc\tgene\t{i}\t{i + 5}\t.\t+\t.\tID=g{i}\n", "##gff-version 3\n"), p => GffParser.ParseFile(p).Count()),
        ["bed"] = (Lines(i => $"chr1\t{i}\t{i + 5}\tf{i}\n"), p => BedParser.ParseFile(p).Count()),
        ["genbank"] = (Lines(i => $"LOCUS       s{i}   4 bp    DNA     linear   UNK 01-JAN-2000\nORIGIN\n        1 acgt\n//\n"),
            p => GenBankParser.ParseFile(p).Count()),
        ["embl"] = (Lines(i => $"ID   s{i}; SV 1; linear; DNA; STD; UNC; 4 BP.\nSQ   Sequence 4 BP;\n     acgt                                                                      4\n//\n"),
            p => EmblParser.ParseFile(p).Count()),
    };

    private static int CountAsync<T>(IAsyncEnumerable<T> source)
    {
        return Task.Run(async () =>
        {
            int count = 0;
            await foreach (var _ in source)
                count++;
            return count;
        }).GetAwaiter().GetResult();
    }

    private string Save(string name, byte[] bytes)
    {
        string directory = Path.Combine(_directory, TestContext.CurrentContext.Test.ID); // cases run in parallel
        Directory.CreateDirectory(directory);
        string path = Path.Combine(directory, name);
        File.WriteAllBytes(path, bytes);
        return path;
    }

    private static byte[] Gzip(string text)
    {
        var output = new MemoryStream();
        using (var gzip = new GZipStream(output, CompressionLevel.Optimal, leaveOpen: true))
            gzip.Write(Encoding.ASCII.GetBytes(text));
        return output.ToArray();
    }

    private static byte[] Bgzf(byte[] content)
    {
        var output = new MemoryStream();
        using (var writer = new BgzfWriter(output, leaveOpen: true))
            writer.Write(content);
        return output.ToArray();
    }

    // Offsets of the BGZF blocks, the end-of-file marker being the last.
    private static List<int> Blocks(byte[] bgzf)
    {
        var offsets = new List<int>();
        for (int at = 0; at < bgzf.Length; at += BinaryPrimitives.ReadUInt16LittleEndian(bgzf.AsSpan(at + 16)) + 1)
            offsets.Add(at);
        return offsets;
    }

    private static IEnumerable<(string Name, byte[] Bytes)> Damaged(byte[] gzip, byte[] bgzf)
    {
        foreach (int cut in new[] { 2, 5, 10, 17, gzip.Length / 2, gzip.Length - 9, gzip.Length - 8, gzip.Length - 4, gzip.Length - 1 })
            yield return ($"gzip cut at {cut}", gzip[..cut]);
        yield return ("gzip wrong CRC", [.. gzip[..^8], (byte)(gzip[^8] ^ 1), .. gzip[^7..]]);
        yield return ("gzip trailing data", [.. gzip, .. "junk"u8]);

        var blocks = Blocks(bgzf);
        Assert.That(blocks, Has.Count.GreaterThan(2));
        foreach (int cut in new[]
        {
            5, 17, blocks[1] / 2, blocks[1] - 4, blocks[1], blocks[1] + 5, blocks[1] + 40,
            bgzf.Length - 28, bgzf.Length - 10, bgzf.Length - 1
        })
        {
            yield return ($"BGZF cut at {cut}", bgzf[..cut]);
        }

        var corrupt = (byte[])bgzf.Clone();
        corrupt[blocks[1] / 2] ^= 0xFF;
        yield return ("BGZF corrupt data", corrupt);
        yield return ("BGZF without its first byte of a later block", [.. bgzf[..blocks[1]], .. bgzf[(blocks[1] + 1)..]]);
    }

    private void AssertDamageFails(Func<string, int> read, string extension, byte[] gzip, byte[] bgzf, int expected)
    {
        Assert.Multiple(() =>
        {
            Assert.That(read(Save("whole.gzip" + extension, gzip)), Is.EqualTo(expected), "whole gzip");
            Assert.That(read(Save("whole.bgzf" + extension, bgzf)), Is.EqualTo(expected), "whole BGZF");
            foreach (var (name, bytes) in Damaged(gzip, bgzf))
            {
                string path = Save("damaged" + extension, bytes);
                // "cut at 2" keeps only the magic number; a shorter file is not gzip at all.
                Assert.That(() => read(path), NUnit.Framework.Throws.InstanceOf<InvalidDataException>(), name);
            }
        });
    }

    [TestCaseSource(nameof(ReaderNames))]
    public void TextReader_ReadsGzipAndRejectsTruncatedInput(string reader)
    {
        var (text, read) = Readers[reader];
        int expected = read(Save("plain.txt", Encoding.ASCII.GetBytes(text)));
        Assert.That(expected, Is.EqualTo(reader == "vcfValidate" ? 0 : Records));

        AssertDamageFails(read, ".gz", Gzip(text), Bgzf(Encoding.ASCII.GetBytes(text)), expected);
    }

    private static IEnumerable<string> ReaderNames() => Readers.Keys;

    [Test]
    public void BcfReaders_RejectTruncatedInput()
    {
        var (header, records) = VcfParser.ParseWithHeader(Vcf);
        var raw = new MemoryStream();
        using (var writer = new BcfWriter(raw, header, leaveOpen: true))
        {
            foreach (var record in records)
                writer.Write(record);
        }

        var bcf = raw.ToArray();
        var gzip = new MemoryStream();
        using (var zip = new GZipStream(gzip, CompressionLevel.Optimal, leaveOpen: true))
            zip.Write(bcf);

        Func<string, int>[] readers =
        [
            p => { using var reader = BcfReader.Open(p); return reader.ReadRecords().Count(); },
            p => VcfParser.ParseFile(p).Count(),
        ];
        foreach (var read in readers)
        {
            Assert.That(read(Save("plain.bcf", bcf)), Is.EqualTo(Records));
            AssertDamageFails(read, ".bcf", gzip.ToArray(), Bgzf(bcf), Records);
        }
    }

    [Test]
    public void IndexedReaders_RejectTruncatedData()
    {
        var whole = Bgzf(Encoding.ASCII.GetBytes(Vcf));
        string path = Save("indexed.vcf.gz", whole);
        string index = TabixIndexWriter.Build(path, TabixConfig.Vcf);
        var blocks = Blocks(whole);

        Assert.Multiple(() =>
        {
            foreach (int cut in new[] { blocks[1], blocks[1] + 5, whole.Length - 28, whole.Length - 1 })
            {
                string damaged = Save($"cut{cut}.vcf.gz", whole[..cut]);
                Assert.That(() => IndexedVcfReader.Open(damaged, index), NUnit.Framework.Throws.InstanceOf<InvalidDataException>(), $"vcf {cut}");
                Assert.That(() => TabixReader.Open(damaged, index), NUnit.Framework.Throws.InstanceOf<InvalidDataException>(), $"tabix {cut}");
                Assert.That(() => TabixIndexWriter.Build(damaged, TabixConfig.Vcf), NUnit.Framework.Throws.InstanceOf<InvalidDataException>(), $"index {cut}");
                Assert.That(() =>
                {
                    using var data = BgzfReader.Open(damaged);
                    data.CopyTo(Stream.Null);
                }, NUnit.Framework.Throws.InstanceOf<InvalidDataException>(), $"stream {cut}");
            }
        });
    }

    [Test]
    public void TabixIndexLoad_RejectsTruncatedIndex()
    {
        string path = Save("small.vcf.gz", Bgzf(Encoding.ASCII.GetBytes(Vcf)));
        var index = File.ReadAllBytes(TabixIndexWriter.Build(path, TabixConfig.Vcf));

        Assert.Multiple(() =>
        {
            foreach (int cut in new[] { 5, index.Length / 2, index.Length - 29, index.Length - 28 - 9 })
            {
                string damaged = Save("cut.tbi", index[..cut]);
                Assert.That(() => TabixIndex.Load(damaged), NUnit.Framework.Throws.InstanceOf<InvalidDataException>(), $"{cut}");
            }
        });
    }

    // bigBed data blocks are zlib streams; kent's uncompress fails on a short one.
    [Test]
    public void BigBedReader_RejectsATruncatedDataBlock()
    {
        var output = new MemoryStream();
        BigBedWriter.Write(output, Enumerable.Range(0, 100).Select(i => new BigBedItem("chr1", i * 10, i * 10 + 5, $"f{i}")),
            new Dictionary<string, long> { ["chr1"] = 100_000 });
        var bytes = output.ToArray();
        // Header fullIndexOffset -> 48-byte R-tree header, 4-byte node header, first leaf item: 16 bytes of
        // bounds, data offset, data size.
        int size = (int)BinaryPrimitives.ReadUInt64LittleEndian(bytes.AsSpan(24)) + 48 + 4 + 24;
        ulong block = BinaryPrimitives.ReadUInt64LittleEndian(bytes.AsSpan(size));

        int Read(ulong blockSize)
        {
            var copy = (byte[])bytes.Clone();
            BinaryPrimitives.WriteUInt64LittleEndian(copy.AsSpan(size), blockSize);
            using var reader = BigBedReader.Open(Save("x.bb", copy));
            return reader.ReadItems().Count();
        }

        Assert.Multiple(() =>
        {
            Assert.That(Read(block), Is.EqualTo(100));
            foreach (ulong cut in new ulong[] { 1, 4, 5, block / 2 })
                Assert.That(() => Read(block - cut), NUnit.Framework.Throws.InstanceOf<InvalidDataException>(), $"{cut}");
        });
    }

    // bgzip -c of "chr1\t0\t10\nchr1\t20\t30\n" (bgzip 1.19): BGZF members carry an FEXTRA field.
    private const string BgzipBed = "H4sIBAAAAAAA/wYAQkMCADMAARUA6v9jaHIxCTAJMTAKY2hyMQkyMAkzMAptFuPDFQAAAB+LCAQAAAAAAP8GAEJDAgAbAAMAAAAAAAAAAAA=";

    // A gzip member with an FEXTRA field that is not BGZF (RFC 1952 2.3.1.1); gzip -dc reads it.
    [Test]
    public void ExtraField_IsSkipped()
    {
        var gzip = Gzip("chr1\t0\t10\n");
        byte[] extra = [4, 0, (byte)'X', (byte)'Y', 0, 0];
        byte[] bytes = [.. gzip[..3], (byte)(gzip[3] | 4), .. gzip[4..10], .. extra, .. gzip[10..]];

        Assert.That(BedParser.ParseFile(Save("extra.bed.gz", bytes)).Single().ChromEnd, Is.EqualTo(10));
    }

    [Test]
    public void ReadBedItems_ReadsBgzipOutputAndRejectsItCutAtTheMarker()
    {
        var bytes = Convert.FromBase64String(BgzipBed);

        Assert.Multiple(() =>
        {
            Assert.That(BigBedWriter.ReadBedItems(Save("b.bed.gz", bytes)).Count(), Is.EqualTo(2));
            Assert.That(BedParser.ParseFile(Save("b.bed.gz", bytes)).Count(), Is.EqualTo(2));
            foreach (int cut in new[] { bytes.Length - 28, bytes.Length - 1, 30 })
            {
                string damaged = Save("cut.bed.gz", bytes[..cut]);
                Assert.That(() => BigBedWriter.ReadBedItems(damaged).Count(), NUnit.Framework.Throws.InstanceOf<InvalidDataException>(), $"{cut}");
                Assert.That(() => BedParser.ParseFile(damaged).Count(), NUnit.Framework.Throws.InstanceOf<InvalidDataException>(), $"{cut}");
            }
        });
    }
}
