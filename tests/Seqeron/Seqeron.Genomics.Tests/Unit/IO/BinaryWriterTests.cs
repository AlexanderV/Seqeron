using System.Buffers.Binary;
using System.IO.Compression;
using System.Security.Cryptography;
using System.Text;
using Seqeron.Genomics.IO;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// Writers of the binary and indexed formats (audit A2-15). Every expected hash is that of the file the reference
/// implementation writes for the same input: htslib 1.24 (pysam 0.24.1: <c>bcftools view -Ou</c>,
/// <c>tabix_index</c>) and UCSC <c>bedToBigBed</c> v2.10. The wider comparison (random data, bigBedToBed,
/// bigBedInfo, pyBigWig, bgzip) is tools/review/oracles/B20/writers_crosscheck.py.
/// </summary>
[TestFixture]
[Category("IO")]
public class BinaryWriterTests
{
    /// <summary>SAMv1 4.1.2: the end-of-file marker block.</summary>
    private const string EofMarkerHex = "1F8B08040000000000FF0600424302001B0003000000000000000000";

    private const string Bed =
        "chr2\t10\t50\ta\t100\t+\nchr2\t30\t80\tb\t200\t-\nchr2\t80\t80\tc\t0\t.\nchr1\t5\t2000\td\t1000\t+\n";

    private const string ChromSizes = "chr1\t10000\nchr2\t5000\n";

    /// <summary><c>bedToBigBed -unc -type=bed6 -tab -extraIndex=name</c> of <see cref="Bed"/>.</summary>
    private const string BigBedSha256 = "626D475F61A5B5F6291C1F4F1BF3352BBCBEC5BBC8C868086F7A0CA8724A3EF7";

    private const string Vcf =
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=10000>\n##contig=<ID=chr2,length=5000>\n" +
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n" +
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n" +
        "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP\">\n" +
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n##FILTER=<ID=q10,Description=\"Low\">\n" +
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n" +
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n" +
        "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"FT\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n" +
        "chr1\t100\trs1\tA\tG,T\t30.5\tPASS\tDP=200;AF=0.5,.;DB\tGT:AD:FT\t0|1:3,4,5:PASS\t./.:.:q10\n" +
        "chr1\t40000\t.\tACGT\t<DEL>\t.\tq10\tEND=40100;DP=-121\tGT\t1\t0/0/1\n" +
        "chr2\t7\t.\tC\t.\t.\t.\t.\tGT:AD\t0/0:40000\t.\n";

    /// <summary>The BCF bytes of <c>bcftools view --no-version -Ou</c> of <see cref="Vcf"/> (BGZF framing removed).</summary>
    private const string BcfSha256 = "17E1B97C12643FC0C8116F8F06F0E1A24F0AA6287FE2CDDF66BB26889CD79899";

    /// <summary>A BED file compressed by htslib (<c>pysam.tabix_compress</c>).</summary>
    private const string HtslibBedGz =
        "H4sIBAAAAAAA/wYAQkMCAEoAU87gSs4oMuI0NOA0NYAyzQwMDDgNzYEkRMDIAAQglCFIyJDTFMyDsA0NoADKApJcAG4eFztXAAAAH4sI" +
        "BAAAAAAA/wYAQkMCABsAAwAAAAAAAAAAAA==";

    /// <summary>The index htslib (<c>pysam.tabix_index</c>) wrote for <see cref="HtslibBedGz"/>: TBI.</summary>
    private const string HtslibTbi =
        "H4sIBAAAAAAA/wYAQkMCAOYA7c8hDsIwFADQbjgSEBjkSHA4dgAEbmDhBBg0R+F0HId1a4EUR5DvN+3b0v/b39O+q+oQo+pHCPF70s91" +
        "GGPaz8v11sZlO+x0dRgyJymjSR7u7+oYbTL/5zgvxvqmyJt95M6Ls/9tvGe1GfvYvTo7DmuX+st95f38vrbIr4v3PZbftSRJkiRJkiRJ" +
        "kiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiRJkiTJ38zxBH9SVYIewAAAH4sI" +
        "BAAAAAAA/wYAQkMCABsAAwAAAAAAAAAAAA==";

    /// <summary>The same as CSI (min_shift 14).</summary>
    private const string HtslibCsi =
        "H4sIBAAAAAAA/wYAQkMCAIcAcw72ZORjYGDgAGI1BhBgBEIGBiYgZgZiZQYI4ALi5IwiIxBhCJf1nMQCpiH6GOBseSjtNUmFEcqE6wEB" +
        "IygN48NA6CQVuF5GJHOQ1SusUmGwQ1JjB9ftDSY9gWYYIcnD2DB16G6CycP0MzFgBwCEbTFpKgEAAB+LCAQAAAAAAP8GAEJDAgAbAAMA" +
        "AAAAAAAAAAA=";

    private string _directory = null!;

    [OneTimeSetUp]
    public void CreateDirectory() => _directory = Directory.CreateTempSubdirectory("seqeron-binwrite-").FullName;

    [OneTimeTearDown]
    public void RemoveDirectory() => Directory.Delete(_directory, recursive: true);

    private string File_(string name) => Path.Combine(_directory, name);

    private string Text(string name, string content)
    {
        var path = File_(name);
        File.WriteAllText(path, content);
        return path;
    }

    private static string Sha(byte[] data) => Convert.ToHexString(SHA256.HashData(data));

    private static byte[] Gunzip(string path)
    {
        using var gzip = new GZipStream(File.OpenRead(path), CompressionMode.Decompress);
        var result = new MemoryStream();
        gzip.CopyTo(result);
        return result.ToArray();
    }

    private static IReadOnlyDictionary<string, long> Sizes(string text) =>
        BigBedWriter.ReadChromosomeSizes(new StringReader(text));

    private static IEnumerable<BigBedItem> Items(string bed) => BigBedWriter.ReadBedItems(new StringReader(bed));

    private byte[] BigBed(string name, string bed, string sizes, BigBedWriteOptions options)
    {
        var path = File_(name);
        BigBedWriter.Write(path, Items(bed), Sizes(sizes), options);
        return File.ReadAllBytes(path);
    }

    // ── BGZF ──────────────────────────────────────────────────────────────────────────────

    [TestCase(0, new int[0])]
    [TestCase(65280, new[] { 65280 })]
    [TestCase(65281, new[] { 65280, 1 })]
    public void Bgzf_WritesBlocksOf0xff00BytesAndTheEofMarker(int length, int[] blockSizes)
    {
        var data = Enumerable.Range(0, length).Select(i => (byte)(i % 251)).ToArray();
        var output = new MemoryStream();
        using (var writer = new BgzfWriter(output, leaveOpen: true))
            writer.Write(data);
        var bytes = output.ToArray();

        var sizes = new List<int>();
        for (int at = 0; at < bytes.Length; at += BinaryPrimitives.ReadUInt16LittleEndian(bytes.AsSpan(at + 16)) + 1)
        {
            Assert.That(bytes.AsSpan(at, 4).ToArray(), Is.EqualTo(new byte[] { 0x1f, 0x8b, 8, 4 }));
            Assert.That(Encoding.ASCII.GetString(bytes, at + 12, 2), Is.EqualTo("BC"));
            int next = at + BinaryPrimitives.ReadUInt16LittleEndian(bytes.AsSpan(at + 16)) + 1;
            sizes.Add(BinaryPrimitives.ReadInt32LittleEndian(bytes.AsSpan(next - 4)));
        }

        Assert.That(sizes, Is.EqualTo(blockSizes.Append(0)));
        Assert.That(Convert.ToHexString(bytes[^28..]), Is.EqualTo(EofMarkerHex));

        var file = File_($"blocks{length}.gz");
        File.WriteAllBytes(file, bytes);
        using (var reader = BgzfReader.Open(file))
            Assert.That(reader.HasEofMarker(), Is.True);
        Assert.That(Gunzip(file), Is.EqualTo(data));
    }

    // ── tabix / CSI ───────────────────────────────────────────────────────────────────────

    [TestCase(false, HtslibTbi)]
    [TestCase(true, HtslibCsi)]
    public void TabixIndex_OfAnHtslibFile_EqualsHtslibs(bool csi, string htslibIndex)
    {
        var data = File_($"htslib{csi}.bed.gz");
        File.WriteAllBytes(data, Convert.FromBase64String(HtslibBedGz));
        var theirs = File_($"htslib{csi}.index");
        File.WriteAllBytes(theirs, Convert.FromBase64String(htslibIndex));

        var index = TabixIndexWriter.Build(data, TabixConfig.Bed, csi);

        Assert.That(index, Is.EqualTo(data + (csi ? ".csi" : ".tbi")));
        Assert.That(Canonical(Gunzip(index), csi), Is.EqualTo(Canonical(Gunzip(theirs), csi)));
    }

    // tabix.tex / CSIv1.tex. htslib writes the bins of a sequence in hash-table order, so they are sorted here.
    private static List<string> Canonical(byte[] index, bool csi)
    {
        using var reader = new BinaryReader(new MemoryStream(index));
        var result = new List<string>();
        string Hex(int count) => Convert.ToHexString(reader.ReadBytes(count));

        result.Add(Hex(4)); // magic
        int sequences;
        if (csi)
        {
            result.Add(Hex(8)); // min_shift, depth
            int auxiliary = reader.ReadInt32();
            result.Add(Hex(auxiliary));
            sequences = reader.ReadInt32();
        }
        else
        {
            sequences = reader.ReadInt32();
            result.Add(Hex(24)); // format, columns, meta, skip
            result.Add(Hex(reader.ReadInt32())); // names
        }

        for (int s = 0; s < sequences; s++)
        {
            var bins = new SortedDictionary<uint, string>();
            for (int count = reader.ReadInt32(); count > 0; count--)
            {
                uint bin = reader.ReadUInt32();
                var offset = csi ? Hex(8) : "";
                int chunks = reader.ReadInt32();
                bins.Add(bin, $"{bin} {offset} {Hex(16 * chunks)}");
            }

            result.Add($"sequence {s}");
            result.AddRange(bins.Values);
            if (!csi)
                result.Add(Hex(8 * reader.ReadInt32())); // linear index
        }

        result.Add(Hex(index.Length - (int)reader.BaseStream.Position)); // n_no_coor
        return result;
    }

    private string Compress(string name, string content)
    {
        var path = File_(name);
        BgzfWriter.CompressFile(Text(name + ".txt", content), path);
        return path;
    }

    [TestCase("chr1\t10\t20\nchr1\t5\t9\n")] // unsorted
    [TestCase("chr1\t10\t20\nchr2\t5\t9\nchr1\t30\t40\n")] // sequence not contiguous
    public void TabixIndex_UnsortedInput_Throws(string content)
    {
        var data = Compress("unsorted.bed.gz", content);

        Assert.That(() => TabixIndexWriter.Build(data, TabixConfig.Bed), Throws.TypeOf<InvalidDataException>());
    }

    [Test]
    public void TabixIndex_BeyondTheTbiLimit_NeedsCsi()
    {
        var data = Compress("long.bed.gz", "chr1\t600000000\t600000001\n"); // > 2^29

        Assert.That(() => TabixIndexWriter.Build(data, TabixConfig.Bed),
            Throws.TypeOf<InvalidDataException>().With.Message.Contains("CSI"));

        TabixIndexWriter.Build(data, TabixConfig.Bed, csi: true);
        using var reader = TabixReader.Open(data);
        Assert.That(reader.Query("chr1", 600000000, 600000001), Is.EqualTo(new[] { "chr1\t600000000\t600000001" }));
    }

    // ── BCF ───────────────────────────────────────────────────────────────────────────────

    private static byte[] Bcf(string vcf)
    {
        var (header, _) = VcfParser.ParseWithHeader(vcf);
        var output = new MemoryStream();
        using (var writer = new BcfWriter(output, header, leaveOpen: true))
        {
            foreach (var line in vcf.Split('\n').Where(l => l.Length > 0 && l[0] != '#'))
                writer.WriteVcfLine(line);
        }

        return output.ToArray();
    }

    [Test]
    public void Bcf_UncompressedBytes_EqualBcftools() => Assert.That(Sha(Bcf(Vcf)), Is.EqualTo(BcfSha256));

    [Test]
    public void Bcf_WrittenFile_ReadsBackAndIsIndexed()
    {
        // Position 40000 needs a contig length that covers it (bcftools index refuses the file otherwise, too).
        var (header, records) = VcfParser.ParseWithHeader(Vcf.Replace("length=10000>", "length=100000>"));
        var path = File_("records.bcf");
        BcfWriter.WriteToFile(path, records, header);
        TabixIndexWriter.BuildBcf(path);

        using var reader = IndexedVcfReader.Open(path);
        Assert.That(reader.Query("chr1", 40050, 40060).Select(r => (r.Chrom, r.Pos, r.Ref)),
            Is.EqualTo(new[] { ("chr1", 40000, "ACGT") }));
    }

    [TestCase("chr3\t1\t.\tA\tC\t.\t.\t.")] // undeclared contig
    [TestCase("chr1\t1\t.\tA\tC\t.\tq20\t.")] // undeclared FILTER
    [TestCase("chr1\t1\t.\tA\tC\t.\t.\tXX=1")] // undeclared INFO
    [TestCase("chr1\t1\t.\tA\tC\t.\t.\t.\tXX\t1\t1")] // undeclared FORMAT
    public void Bcf_UndeclaredName_Throws(string line)
    {
        var (header, _) = VcfParser.ParseWithHeader(Vcf);
        using var writer = new BcfWriter(new MemoryStream(), header);

        Assert.That(() => writer.WriteVcfLine(line), Throws.TypeOf<InvalidDataException>());
    }

    // ── bigBed ────────────────────────────────────────────────────────────────────────────

    private static BigBedWriteOptions Bed6 => new()
    {
        Compress = false,
        DefinedFieldCount = 6,
        ExtraIndexFields = new[] { "name" }
    };

    [Test]
    public void BigBed_Uncompressed_EqualsBedToBigBed() =>
        Assert.That(Sha(BigBed("unc.bb", Bed, ChromSizes, Bed6)), Is.EqualTo(BigBedSha256));

    [Test]
    public void BigBed_Compressed_ReadsBack()
    {
        BigBed("zip.bb", Bed, ChromSizes, Bed6 with { Compress = true });

        using var reader = BigBedReader.Open(File_("zip.bb"));
        Assert.That(reader.ReadItems().Select(i => $"{i.Chrom}\t{i.Start}\t{i.End}\t{i.Rest}"),
            Is.EquivalentTo(Bed.TrimEnd('\n').Split('\n')));
        Assert.That(reader.QueryByName(new[] { "b" }).Select(i => i.Start), Is.EqualTo(new[] { 30L }));
        Assert.That(reader.AutoSql, Does.StartWith("table bed\n\"Browser Extensible Data\"\n   (\n"));
    }

    /// <summary>kent splits expScores in place and stores only "1.5"; the writer keeps the column.</summary>
    [Test]
    public void BigBed_Bed15_KeepsAllExpScores()
    {
        const string rest = "g\t1\t+\t0\t10\t0\t1\t10,\t0,\t2\t0,1,\t1.5,-2,";
        BigBed("bed15.bb", "chr1\t0\t10\t" + rest + "\n", ChromSizes, new BigBedWriteOptions());

        using var reader = BigBedReader.Open(File_("bed15.bb"));
        Assert.That(reader.DefinedFieldCount, Is.EqualTo(15));
        Assert.That(reader.ReadItems().Single().Rest, Is.EqualTo(rest));
    }

    /// <summary>kent's int reduction wraps above 2^32 (it writes a second level 3705030704); none is written.</summary>
    [Test]
    public void BigBed_ZoomLevelsAbove32Bits_AreNotWritten()
    {
        var bed = string.Concat(Enumerable.Range(0, 1000).Select(i => $"chrH\t{i}\t2000000000\n"));
        BigBed("wrap.bb", bed, "chrH\t2000000000\n", new BigBedWriteOptions { ItemsPerSlot = 16, Compress = false });

        using var reader = BigBedReader.Open(File_("wrap.bb"));
        Assert.That(reader.ZoomLevels.Select(z => z.ReductionLevel), Is.EqualTo(new[] { 1999999500L }));
    }

    [TestCase("chr1\t10\t20\nchr1\t5\t9\n")] // unsorted
    [TestCase("chr1\t10\t20\nchr2\t5\t9\nchr1\t30\t40\n")] // chromosome not contiguous
    [TestCase("chr3\t1\t2\n")] // not in chrom.sizes
    [TestCase("chr1\t1\t10001\n")] // beyond the chromosome
    [TestCase("chr1\t1\t2\tn\t1001\n")] // score above 1000
    [TestCase("chr1\t1\t2\tn\nchr1\t3\t4\n")] // column count changes
    public void BigBed_InvalidItems_ThrowAndWriteNothing(string bed)
    {
        var path = File_("bad.bb");

        Assert.That(() => BigBedWriter.Write(path, Items(bed), Sizes(ChromSizes)),
            Throws.TypeOf<InvalidDataException>());
        Assert.That(File.Exists(path), Is.False);
    }

    [Test]
    public void BigBed_AutoSqlWithoutTheStandardColumnCount_Throws()
    {
        var options = new BigBedWriteOptions
        {
            AutoSql = "table t \"t\" (string chrom; \"c\" uint chromStart; \"s\" uint chromEnd; \"e\")"
        };

        Assert.That(() => BigBedWriter.Write(new MemoryStream(), Items("chr1\t1\t2\n"), Sizes(ChromSizes), options),
            Throws.ArgumentException);
    }
}
