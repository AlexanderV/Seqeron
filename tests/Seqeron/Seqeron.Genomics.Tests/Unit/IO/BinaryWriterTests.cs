using System.Buffers.Binary;
using System.IO.Compression;
using System.Security.Cryptography;
using System.Text;
using Seqeron.Genomics.IO;
using BigBedWriteOptions = Seqeron.Genomics.IO.BigBedWriteOptions; // the bedToBigBed options; Seqeron.Genomics.Infrastructure has the Biopython alignment writer ones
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
        var data = Compress($"unsorted-{Guid.NewGuid():N}.bed.gz", content); // the cases run in parallel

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

    // ── bigBed input handling and options (audit A3-3 / A3-4; hashes of bedToBigBed 2.10 -unc) ──

    private static byte[] BigBedBytes(IEnumerable<BigBedItem> items, IReadOnlyDictionary<string, long> sizes, BigBedWriteOptions? options = null)
    {
        var output = new MemoryStream();
        BigBedWriter.Write(output, items, sizes, (options ?? new BigBedWriteOptions()) with { Compress = false });
        return output.ToArray();
    }

    private static List<BigBedItem> Parsed(string bed, bool tab = false, bool sort = false) => BigBedWriter
        .ReadBedItems(new StringReader(bed), new BigBedInputOptions { TabSeparated = tab, Sort = sort }).ToList();

    [Test]
    public void ReadBedItems_EmptyFourthColumn_IsBed4WithTab_AndBed3Without()
    {
        const string bed = "chr1\t0\t10\t\nchr1\t1\t10\t\n";

        var tab = Parsed(bed, tab: true);
        Assert.That(tab.Select(i => (i.Rest, i.HasEmptyName, i.RestFields.Count)), Is.All.EqualTo(("", true, 1)));
        Assert.That(Sha(BigBedBytes(tab, Sizes(ChromSizes))),
            Is.EqualTo("587A4EFEBEF6D47BF02B44C80164773D44935DCD55E3E848096DF9EBBF51CA07"));
        Assert.That(Sha(BigBedBytes(Parsed(bed), Sizes(ChromSizes))),
            Is.EqualTo("3F2A8F700B18A73F70DE1CB0C4E33FAF54F4E7C9BE8F0BA064954D906C8AE6AD"));
    }

    [Test]
    public void ReadBedItems_EmptyFourthColumn_RoundTripsThroughTheReader()
    {
        var path = File_("emptyname.bb");
        File.WriteAllBytes(path, BigBedBytes(Parsed("chr1\t0\t10\t\n", tab: true), Sizes(ChromSizes)));

        using var reader = BigBedReader.Open(path);
        Assert.That(reader.FieldCount, Is.EqualTo(4));
        Assert.That(reader.ReadItems(), Is.EqualTo(Parsed("chr1\t0\t10\t\n", tab: true)));
        Assert.That(reader.ReadRecords().Single().Name, Is.EqualTo(""));
    }

    [TestCase("chr1 0 10 a\t\n", "a")] // a trailing tab is white space
    [TestCase("chr1\t0\t10\ta\r\nchr1\t1\t10\tb\r\n", "a|b")] // CRLF
    [TestCase("chr1\t0\t10\ta\rchr1\t1\t10\tb\r", "a|b")] // CR
    [TestCase("  # header\n\nchr1\t0\t10\ta\n   \n#x\nchr1\t1\t10\tb\n", "a|b")]
    public void ReadBedItems_DefaultMode_SplitsAtWhiteSpace(string bed, string names) =>
        Assert.That(string.Join('|', Parsed(bed).Select(i => i.Rest)), Is.EqualTo(names));

    [Test]
    public void ReadBedItems_TabMode_KeepsBlanksAndALaterCarriageReturn() =>
        Assert.That(Parsed("chr1\t0\t10\ta b\nchr1\t1\t10\tc\r\n", tab: true).Select(i => i.Rest),
            Is.EqualTo(new[] { "a b", "c\r" }));

    [TestCase("track name=x\nchr1\t0\t10\n", false)]
    [TestCase("browser position chr1\nchr1\t0\t10\n", false)]
    [TestCase("  chr1\t0\t10\n", false)]
    [TestCase("chr1\t0\t10\n  # c\n", false)]
    [TestCase("chr1\t0\t10\n   \n", true)]
    [TestCase("chr1 0 10\n", true)]
    [TestCase("chr1\t0\t10\ta\t\nchr1\t1\t10\tb\n", true)]
    [TestCase("chr1\t+1\t10\n", false)]
    public void ReadBedItems_LinesBedToBigBedFailsOn_Throw(string bed, bool tab) =>
        Assert.That(() => Parsed(bed, tab), Throws.TypeOf<InvalidDataException>());

    [Test]
    public void BigBed_EmptyInput_NeedsTheColumnCount()
    {
        Assert.That(() => BigBedBytes(Parsed(""), Sizes(ChromSizes)), Throws.TypeOf<InvalidDataException>());
        Assert.That(Sha(BigBedBytes(Parsed(""), Sizes(ChromSizes), new BigBedWriteOptions { DefinedFieldCount = 4 })),
            Is.EqualTo("AB59B9362E5DD6FD4C4DFA46D5F35441FBE1EF7460BBEF40FFB88D52CD634794"));
    }

    [Test]
    public void ReadBedItems_Sort_EqualsBedToBigBedSort()
    {
        var items = Parsed("chr2\t5\t10\nchr1\t20\t30\nchr1\t3\t30\n", sort: true);

        Assert.That(items.Select(i => (i.Chrom, i.Start)), Is.EqualTo(new[] { ("chr1", 3L), ("chr1", 20L), ("chr2", 5L) }));
        Assert.That(Sha(BigBedBytes(items, Sizes(ChromSizes))),
            Is.EqualTo("69450D25B37051A4B566314F4FDF6913BACDA8700DE6B2C9D7E3AFB8B7A944C9"));
    }

    /// <summary>LC_ALL=C sort -k1,1 -k2,2n: bytes of column 1, the number of column 2, then the whole line.</summary>
    [Test]
    public void ReadBedItems_Sort_BreaksTiesByTheWholeLine() =>
        Assert.That(Parsed("chr2 1 2 a\nchr10 5 9 b\nchr10 05 9 c\nchr10 4 9 d\n", sort: true).Select(i => i.Rest),
            Is.EqualTo(new[] { "d", "c", "b", "a" }));

    [Test]
    public void BigBed_AllowOneBaseOverlap_EqualsBedToBigBed()
    {
        const string bed = "chr1\t0\t10\tn\t0\t+\t0\t10\t0\t2\t1,10,\t0,0,\n";

        Assert.That(() => BigBedBytes(Parsed(bed), Sizes(ChromSizes)), Throws.TypeOf<InvalidDataException>());
        Assert.That(Sha(BigBedBytes(Parsed(bed), Sizes(ChromSizes), new BigBedWriteOptions { AllowOneBaseOverlap = true })),
            Is.EqualTo("A046E54B63BA289B1217A127AD2BB39CF9A8C6218398DF44E0E1A75766F20E90"));
    }

    // A .2bit file (UCSC format) of sequences of T bases.
    private string TwoBit(string name, bool bigEndian, int version, params (string Name, uint Length)[] sequences)
    {
        var data = new MemoryStream();
        void U32(uint v) => data.Write(BitConverter.GetBytes(bigEndian ? BinaryPrimitives.ReverseEndianness(v) : v));
        U32(0x1A412743);
        U32((uint)version);
        U32((uint)sequences.Length);
        U32(0);
        long offset = 16 + sequences.Sum(s => 1 + s.Name.Length + (version == 0 ? 4 : 8));
        foreach (var (sequence, length) in sequences)
        {
            data.WriteByte((byte)sequence.Length);
            data.Write(Encoding.ASCII.GetBytes(sequence));
            if (version == 0)
                U32((uint)offset);
            else
                data.Write(BitConverter.GetBytes(bigEndian ? BinaryPrimitives.ReverseEndianness(offset) : offset));
            offset += 16 + (length + 3) / 4;
        }

        foreach (var (_, length) in sequences)
        {
            U32(length);
            data.Write(new byte[12 + (length + 3) / 4]);
        }

        var path = File_(name);
        File.WriteAllBytes(path, data.ToArray());
        return path;
    }

    [TestCase(false, 0)]
    [TestCase(true, 0)]
    [TestCase(false, 1)]
    [TestCase(true, 1)]
    public void ReadTwoBitSizes_EqualsBedToBigBedSizesIs2Bit(bool bigEndian, int version)
    {
        var sizes = BigBedWriter.ReadTwoBitSizes(
            TwoBit($"{bigEndian}{version}.2bit", bigEndian, version, ("chr2", 5000), ("chr1", 10000)));

        Assert.That(sizes, Is.EquivalentTo(Sizes(ChromSizes)));
        Assert.That(Sha(BigBedBytes(Parsed("chr1\t0\t10\nchr2\t0\t500\n"), sizes)),
            Is.EqualTo("6F82064E90E810D7E4576224CA9B1D14399F723403A1AA12EB0BF543ED3499F5"));
    }

    [Test]
    public void ReadTwoBitSizes_NotTwoBit_Throws() =>
        Assert.That(() => BigBedWriter.ReadTwoBitSizes(Text("not.2bit", "chr1\t10\n")),
            Throws.TypeOf<InvalidDataException>());

    private BigBedChromosomeAliases Aliases(string name)
    {
        const string autoSql = "table chromAlias\n\"aliases\"\n(\nstring chrom; \"c\"\nuint chromStart; \"s\"\n" +
            "uint chromEnd; \"e\"\nstring ucsc; \"u\"\nstring ensembl; \"n\"\nstring other; \"o\"\n)\n";
        var path = File_(name);
        BigBedWriter.Write(path, Parsed("NC_1\t0\t1000\tchr1\t1\tone\nNC_2\t0\t500\tchr2\t2\ttwo\n", tab: true),
            Sizes("NC_1\t1000\nNC_2\t500\n"),
            new BigBedWriteOptions { AutoSql = autoSql, DefinedFieldCount = 3, ExtraIndexFields = ["ucsc", "ensembl"] });
        return BigBedChromosomeAliases.Open(path);
    }

    [Test]
    public void ChromAlias_EqualsBedToBigBedSizesIsChromAliasBb()
    {
        var aliases = Aliases("alias.bb");

        Assert.That((aliases["NC_1"], aliases["chr1"], aliases["2"], aliases["chrNC_2"]), Is.EqualTo((1000L, 1000L, 500L, 500L)));
        Assert.That(aliases.ContainsKey("one"), Is.False, "column 'other' has no index");
        Assert.That(Sha(BigBedBytes(Parsed("chr1\t0\t10\nchr2\t0\t10\n"), aliases)),
            Is.EqualTo("9162DD7A7AB135F12DBFAAE8037AF446E7327066EE64CC7D09DA7177FE9F5B20"));
    }

    [TestCase("NC_1\t0\t10\nchr1\t0\t10\n")] // another name of a sequence already seen
    [TestCase("chr1\t0\t10\n1\t0\t10\n")]
    [TestCase("chr2\t0\t501\n")]
    [TestCase("one\t0\t10\n")]
    public void ChromAlias_BedToBigBedFailures_Throw(string bed) =>
        Assert.That(() => BigBedBytes(Parsed(bed), Aliases($"alias-{Guid.NewGuid():N}.bb")), Throws.TypeOf<InvalidDataException>());

    // Audit A3-5.
    [Test]
    public void QueryByName_RepeatedChromosomeId_ThrowsInvalidData()
    {
        var bytes = BigBedBytes(Parsed("chr1\t1\t2\ta\nchr2\t1\t2\ta\n"), Sizes(ChromSizes),
            new BigBedWriteOptions { ExtraIndexFields = ["name"] });
        int tree = (int)BinaryPrimitives.ReadUInt64LittleEndian(bytes.AsSpan(8));
        const int keySize = 4; // "chr1"
        int secondId = tree + 32 + 4 + (keySize + 8) + keySize;
        Assert.That(BinaryPrimitives.ReadUInt32LittleEndian(bytes.AsSpan(secondId)), Is.EqualTo(1u));
        BinaryPrimitives.WriteUInt32LittleEndian(bytes.AsSpan(secondId), 0);
        var path = File_("sameid.bb");
        File.WriteAllBytes(path, bytes);

        using var reader = BigBedReader.Open(path);
        Assert.That(() => reader.QueryByName("a"), Throws.TypeOf<InvalidDataException>());
    }
}
