using System.Buffers.Binary;
using System.IO.Compression;
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.IO;
using static Seqeron.Genomics.IO.VcfParser;

namespace Seqeron.Genomics.Tests.Unit.IO;

// PARSE-VCF-001: BGZF (SAM spec), BCF2.2 (VCF 4.3 §6), tabix / CSI (tabix.tex, CSIv1.tex).
// Fixtures and expected values (TestData/Htslib) were written by htslib / bcftools 1.24 (pysam 0.24.1):
// variants.bcf is annotated after writing, so its header dictionary has an IDX gap; *.view.vcf.gz is
// `bcftools view` of it; *.queries.tsv are `bcftools view -r` and TabixFile.fetch results.
[TestFixture]
public class BinaryVariantReaderTests
{
    private string _directory = null!;

    [OneTimeSetUp]
    public void ExtractFixtures()
    {
        _directory = Directory.CreateTempSubdirectory("seqeron-htslib-").FullName;
        var assembly = typeof(BinaryVariantReaderTests).Assembly;
        const string marker = ".TestData.Htslib.";
        foreach (var resource in assembly.GetManifestResourceNames())
        {
            int at = resource.IndexOf(marker, StringComparison.Ordinal);
            if (at < 0)
                continue;
            using var input = assembly.GetManifestResourceStream(resource)!;
            using var output = File.Create(Path.Combine(_directory, resource[(at + marker.Length)..]));
            input.CopyTo(output);
        }
    }

    [OneTimeTearDown]
    public void RemoveFixtures() => Directory.Delete(_directory, recursive: true);

    private string Fixture(string name) => Path.Combine(_directory, name);

    private string ViewText()
    {
        using var reader = new StreamReader(new GZipStream(File.OpenRead(Fixture("variants.bcf.view.vcf.gz")), CompressionMode.Decompress));
        return reader.ReadToEnd();
    }

    private static string Canonical(VcfRecord r) => string.Join('\t', r.Chrom, r.Pos, r.Id, r.Ref, string.Join(',', r.Alt),
        r.Qual?.ToString("R", System.Globalization.CultureInfo.InvariantCulture) ?? ".", string.Join(';', r.Filter),
        string.Join(';', r.Info.Select(p => p.Key + "=" + p.Value)), r.Format == null ? "-" : string.Join(':', r.Format),
        r.Samples == null ? "-" : string.Join(' ', r.Samples.Select(s => string.Join(';', s.Select(p => p.Key + "=" + p.Value)))));

    #region BCF

    [Test]
    public void BcfReader_TextOfHeaderAndRecords_EqualsBcftoolsView()
    {
        using var bcf = BcfReader.Open(Fixture("variants.bcf"));
        var text = bcf.HeaderText + string.Concat(bcf.ReadVcfLines().Select(l => l + "\n"));

        Assert.That(text, Is.EqualTo(ViewText()));
    }

    [Test]
    public void ParseFile_Bcf_EqualsVcfParserOnBcftoolsViewText()
    {
        var expected = VcfParser.ParseWithHeader(ViewText());
        var expectedRecords = expected.Records.Select(Canonical).ToList();
        var actual = VcfParser.ParseFileWithHeader(Fixture("variants.bcf"));
        using var reader = BcfReader.Open(Fixture("variants.bcf"));

        Assert.Multiple(() =>
        {
            Assert.That(expectedRecords, Has.Count.EqualTo(2510));
            Assert.That(actual.Records.Select(Canonical), Is.EqualTo(expectedRecords));
            Assert.That(VcfParser.ParseFile(Fixture("variants.bcf")).Count(), Is.EqualTo(2510));
            Assert.That(reader.ReadRecords().Select(Canonical), Is.EqualTo(expectedRecords));
            Assert.That(actual.Header.FileFormat, Is.EqualTo("VCFv4.4"));
            Assert.That(actual.Header.InfoFields, Is.EqualTo(expected.Header.InfoFields));
            Assert.That(actual.Header.FormatFields, Is.EqualTo(expected.Header.FormatFields));
            Assert.That(actual.Header.FilterFields, Is.EqualTo(expected.Header.FilterFields));
            Assert.That(actual.Header.SampleNames, Is.EqualTo(new[] { "NA1", "NA2", "NA3" }));
            Assert.That(actual.Header.MetaLines, Is.EqualTo(expected.Header.MetaLines));
            Assert.That(reader.Contigs, Is.EqualTo(new[] { "chr1", "chr2", "empty" }));
        });
    }

    // htslib kputd (kstring.c): QUAL text of single-precision values, from `bcftools view`.
    [TestCase(0x42E9999Au, "116.8")]
    [TestCase(0x3DCCCCCDu, "0.1")]
    [TestCase(0x38D1B717u, "0.0001")]
    [TestCase(0x38D1B716u, "0.0001")]
    [TestCase(0x497423F0u, "999999")]
    [TestCase(0x49742400u, "1e+06")]
    [TestCase(0x3C23D70Au, "0.01")]
    [TestCase(0x33D6BF95u, "1e-07")]
    [TestCase(0x7F7FFFFFu, "3.40282e+38")]
    [TestCase(0x00000001u, "1.4013e-45")]
    [TestCase(0x80000000u, "-0")]
    [TestCase(0x7F800000u, "inf")]
    [TestCase(0xFF800000u, "-inf")]
    [TestCase(0x7FC00000u, "nan")]
    [TestCase(0xC2C80000u, "-100")]
    [TestCase(0x461C3FFFu, "10000")]
    [TestCase(0x47C34FE0u, "99999.8")]
    [TestCase(0x7F800001u, ".")] // MISSING
    public void BcfReader_Float_IsWrittenAsHtslibWritesIt(uint bits, string expected)
    {
        using var bcf = Bcf(Header(samples: 0), Record(qual: bits));

        Assert.That(bcf.ReadVcfLines().Single().Split('\t')[5], Is.EqualTo(expected));
    }

    // VCF 4.3 §6.3.3: the GT encoding examples ((allele+1) << 1 | phased, END_OF_VECTOR padding).
    [TestCase(new byte[] { 0x02, 0x04 }, "0/1")]
    [TestCase(new byte[] { 0x04, 0x04 }, "1/1")]
    [TestCase(new byte[] { 0x02, 0x05 }, "0|1")]
    [TestCase(new byte[] { 0x00, 0x00 }, "./.")]
    [TestCase(new byte[] { 0x02, 0x81 }, "0")]
    public void BcfReader_Genotype_SpecEncodingExamples(byte[] encoded, string expected)
    {
        // FORMAT: dictionary key 1 (GT), 2-element INT8 vector per sample.
        using var bcf = Bcf(Header(samples: 1), Record(samples: 1, formats: 1, individual: [0x11, 0x01, 0x21, .. encoded]));

        Assert.That(bcf.ReadRecords().Single().Samples![0]["GT"], Is.EqualTo(expected));
    }

    [Test]
    public void BcfReader_TypedValues_MissingEndOfVectorWideIntegersLongStringsAndFlags()
    {
        byte[] info =
        [
            // XI (key 2): INT16 [1000, MISSING, END_OF_VECTOR]
            0x11, 0x02, 0x32, 0xE8, 0x03, 0x00, 0x80, 0x01, 0x80,
            // FL (key 3): a Flag written as INT8 1 (spec §6.3.3 recommendation)
            0x11, 0x03, 0x11, 0x01,
            // XS (key 4): 16-character string (overflow length)
            0x11, 0x04, 0xF7, 0x11, 0x10, .. "abcdefghijklmnop"u8,
            // XI again with INT32 100000
            0x11, 0x02, 0x13, 0xA0, 0x86, 0x01, 0x00
        ];
        using var bcf = Bcf(Header(samples: 0), Record(infoCount: 4, info: info));

        Assert.That(bcf.ReadVcfLines().Single().Split('\t')[7],
            Is.EqualTo("XI=1000,.;FL;XS=abcdefghijklmnop;XI=100000"));
    }

    [Test]
    public void BcfReader_MalformedInput_ThrowsInvalidData()
    {
        var header = Header(samples: 0);
        var good = Record();
        var badContig = Record();
        badContig[8] = 7;
        var badKey = Record(infoCount: 1, info: [0x11, 0x63, 0x00]);
        var version = BcfBytes(header, good);
        version[4] = 1;

        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(() => new BcfReader(new MemoryStream(version)));
            Assert.Throws<InvalidDataException>(() => new BcfReader(new MemoryStream("VCF\u0002\u0002\0\0\0\0"u8.ToArray())));
            Assert.Throws<InvalidDataException>(() => Bcf(header, badContig).ReadRecords().ToList());
            Assert.Throws<InvalidDataException>(() => Bcf(header, badKey).ReadRecords().ToList());
            Assert.Throws<InvalidDataException>(() => Bcf(header, good[..^1]).ReadRecords().ToList());
            Assert.Throws<InvalidDataException>(() => Bcf(header, Record(samples: 1)).ReadRecords().ToList());
        });
    }

    #endregion

    #region Indexed queries

    private List<string[]> Rows(string file) => File.ReadLines(Fixture(file)).Select(l => l.Split('\t')).ToList();

    [TestCase("variants.bcf")]
    [TestCase("variants.vcf.gz")]
    public void IndexedVcfReader_Query_EqualsBcftoolsViewRegions(string file)
    {
        var rows = Rows("variants.queries.tsv");
        using var reader = IndexedVcfReader.Open(Fixture(file));
        Assert.That(reader.IsBcf, Is.EqualTo(file.EndsWith(".bcf", StringComparison.Ordinal)));

        foreach (var row in rows.Where(r => r[0] == file))
        {
            // htslib 1.24 tbx.c ends a SVLEN-only allele one base early (DEL at 400, SVLEN=-50000 ends at
            // 50400 in vcf.c and in the BCF); the VCF.gz query follows vcf.c / the specification.
            var expected = file == "variants.vcf.gz" && row[2] == "50400"
                ? rows.Single(r => r[0] == "variants.bcf" && r[2] == "50400")[4]
                : row[4];

            var actual = reader.Query(row[1], long.Parse(row[2]), long.Parse(row[3]));

            Assert.That(string.Join(',', actual.Select(r => $"{r.Chrom}:{r.Pos}")), Is.EqualTo(expected),
                $"{file} {row[1]}:{row[2]}-{row[3]}");
        }
    }

    [Test]
    public void IndexedVcfReader_WholeContigs_ReturnTheRecordsVcfParserReads()
    {
        using var reader = IndexedVcfReader.Open(Fixture("variants.vcf.gz"));
        var expected = VcfParser.ParseFile(Fixture("variants.vcf.gz")).ToList();

        var actual = reader.Query("chr1").Concat(reader.Query("chr2")).ToList();

        // htslib reads POS=0 (telomere) as the empty interval before the sequence, so no region holds it.
        Assert.That(actual.Select(Canonical), Is.EqualTo(expected.Where(r => r.Pos > 0).Select(Canonical)));
        Assert.That(reader.Header.SampleNames, Has.Count.EqualTo(3));
    }

    [TestCase("regions.bed.gz", 3)]
    [TestCase("genes.gff.gz", 8)]
    [TestCase("reads.sam.gz", 0)]
    [TestCase("generic.txt.gz", 0)]
    public void TabixReader_Query_EqualsHtslib(string file, int column)
    {
        var rows = Rows("tabix.queries.tsv").Where(r => r[0] == file && r[1] != "#header").ToList();
        using var reader = TabixReader.Open(Fixture(file));
        Assert.That(rows, Is.Not.Empty);

        foreach (var row in rows)
        {
            var actual = reader.Query(row[1], long.Parse(row[2]), long.Parse(row[3])).Select(l => l.Split('\t')[column]);

            Assert.That(string.Join(',', actual), Is.EqualTo(row[4]), $"{file} {row[1]}:{row[2]}-{row[3]}");
        }
    }

    [Test]
    public void TabixReader_HeaderLines_AreTheLeadingMetaLines()
    {
        using var bed = TabixReader.Open(Fixture("regions.bed.gz"));
        using var gff = TabixReader.Open(Fixture("genes.gff.gz"));
        using var sam = TabixReader.Open(Fixture("reads.sam.gz"));
        // A skipped title line does not start with the meta character, so `tabix -H` prints nothing.
        using var generic = TabixReader.Open(Fixture("generic.txt.gz"));

        Assert.Multiple(() =>
        {
            Assert.That(bed.ReadHeaderLines(), Is.EqualTo(new[] { "#track" }));
            Assert.That(gff.ReadHeaderLines(), Is.EqualTo(new[] { "##gff-version 3" }));
            Assert.That(sam.ReadHeaderLines(), Is.EqualTo(new[] { "@HD\tVN:1.6", "@SQ\tSN:c1\tLN:1000000" }));
            Assert.That(generic.ReadHeaderLines(), Is.Empty);
            Assert.That(bed.SequenceNames, Is.EqualTo(new[] { "c1", "c2" }));
        });
    }

    [Test]
    public void TabixIndex_Load_ReadsTabixAndCsiLayouts()
    {
        var bed = TabixIndex.Load(Fixture("regions.bed.gz.tbi"));
        var gff = TabixIndex.Load(Fixture("genes.gff.gz.csi"));
        var bcf = TabixIndex.Load(Fixture("variants.bcf.csi"));

        Assert.Multiple(() =>
        {
            Assert.That((bed.IsCsi, bed.MinShift, bed.Depth), Is.EqualTo((false, 14, 5)));
            Assert.That(bed.Config, Is.EqualTo(new TabixConfig(0x10000, 1, 2, 3, '#', 0)));
            Assert.That((gff.IsCsi, gff.MinShift), Is.EqualTo((true, 12)));
            Assert.That(gff.Config, Is.EqualTo(new TabixConfig(0, 1, 4, 5, '#', 0)));
            Assert.That(bcf.Config, Is.Null);
            Assert.That(bcf.SequenceNames, Is.Empty);
            Assert.Throws<InvalidDataException>(() => TabixIndex.Load(new MemoryStream("TBI\u0001\u0005"u8.ToArray())));
            Assert.Throws<InvalidDataException>(() => TabixReader.Open(Fixture("variants.bcf")));
            Assert.Throws<InvalidDataException>(() => IndexedVcfReader.Open(Fixture("regions.bed.gz")));
            Assert.Throws<FileNotFoundException>(() => TabixReader.Open(Fixture("variants.bcf.view.vcf.gz")));
        });
    }

    #endregion

    #region BGZF

    [Test]
    public void BgzfReader_Bytes_VirtualOffsetsAndEofMarker()
    {
        byte[] whole;
        using (var gzip = new GZipStream(File.OpenRead(Fixture("variants.vcf.gz")), CompressionMode.Decompress))
        {
            var buffer = new MemoryStream();
            gzip.CopyTo(buffer);
            whole = buffer.ToArray();
        }

        using var reader = BgzfReader.Open(Fixture("variants.vcf.gz"));
        var lines = new List<(long Offset, string Line)>();
        long offset = reader.VirtualPosition;
        while (reader.ReadLine() is { } line)
        {
            lines.Add((offset, line));
            offset = reader.VirtualPosition;
        }

        Assert.That(string.Concat(lines.Select(l => l.Line + "\n")), Is.EqualTo(Encoding.UTF8.GetString(whole)));
        Assert.That(lines.Select(l => l.Offset >> 16).Distinct().Count(), Is.GreaterThan(2), "several blocks");
        Assert.That(reader.HasEofMarker(), Is.True);
        foreach (var (address, line) in Enumerable.Reverse(lines).Where((_, i) => i % 97 == 0))
        {
            reader.SeekVirtual(address);
            Assert.That(reader.ReadLine(), Is.EqualTo(line));
        }

        reader.SeekVirtual(0);
        var all = new MemoryStream();
        reader.CopyTo(all);
        Assert.That(all.ToArray(), Is.EqualTo(whole));
        Assert.That(BgzfReader.IsBgzfFile(Fixture("variants.vcf.gz")), Is.True);
        Assert.That(BgzfReader.IsBgzfFile(Fixture("variants.queries.tsv")), Is.False);
    }

    [Test]
    public void BgzfReader_CorruptTruncatedOrPlainGzip_ThrowsInvalidData()
    {
        var file = File.ReadAllBytes(Fixture("variants.vcf.gz"));
        int firstBlock = BinaryPrimitives.ReadUInt16LittleEndian(file.AsSpan(16)) + 1;
        var badCrc = file[..firstBlock];
        badCrc[^8] ^= 0xff;
        var plain = new MemoryStream();
        using (var gzip = new GZipStream(plain, CompressionMode.Compress, leaveOpen: true))
            gzip.Write("x\n"u8);

        static void ReadAll(byte[] data) => new BgzfReader(new MemoryStream(data)).CopyTo(Stream.Null);

        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(() => ReadAll(badCrc));
            Assert.Throws<InvalidDataException>(() => ReadAll(file[..(firstBlock - 3)]));
            Assert.Throws<InvalidDataException>(() => ReadAll(plain.ToArray()));
            Assert.That(new BgzfReader(new MemoryStream(file[..firstBlock])).HasEofMarker(), Is.False);
        });
    }

    #endregion

    // Uncompressed BCF2.2 built to the layout of VCF 4.3 §6.
    private static string Header(int samples) =>
        "##fileformat=VCFv4.3\n##contig=<ID=1>\n" +
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"d\">\n" +
        "##INFO=<ID=XI,Number=.,Type=Integer,Description=\"d\">\n" +
        "##INFO=<ID=FL,Number=0,Type=Flag,Description=\"d\">\n" +
        "##INFO=<ID=XS,Number=1,Type=String,Description=\"d\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" + (samples > 0 ? "\tFORMAT\tS1" : "") + "\n";

    private static byte[] Record(uint qual = 0x7F800001, int infoCount = 0, byte[]? info = null,
        int samples = 0, int formats = 0, byte[]? individual = null)
    {
        // ID ".", REF "A", ALT "C", empty FILTER.
        byte[] shared = [0x07, 0x17, (byte)'A', 0x17, (byte)'C', 0x00, .. info ?? []];
        individual ??= [];
        var record = new byte[32 + shared.Length + individual.Length];
        var span = record.AsSpan();
        BinaryPrimitives.WriteInt32LittleEndian(span, 24 + shared.Length);
        BinaryPrimitives.WriteInt32LittleEndian(span[4..], individual.Length);
        BinaryPrimitives.WriteInt32LittleEndian(span[16..], 1); // rlen (CHROM 0, POS 0)
        BinaryPrimitives.WriteUInt32LittleEndian(span[20..], qual);
        BinaryPrimitives.WriteUInt16LittleEndian(span[24..], (ushort)infoCount);
        BinaryPrimitives.WriteUInt16LittleEndian(span[26..], 2);
        BinaryPrimitives.WriteUInt32LittleEndian(span[28..], (uint)(samples | formats << 24));
        shared.CopyTo(span[32..]);
        individual.CopyTo(span[(32 + shared.Length)..]);
        return record;
    }

    private static byte[] BcfBytes(string header, byte[] record)
    {
        var text = Encoding.UTF8.GetBytes(header + "\0");
        var length = new byte[4];
        BinaryPrimitives.WriteInt32LittleEndian(length, text.Length);
        return [.. "BCF\u0002\u0002"u8, .. length, .. text, .. record];
    }

    private static BcfReader Bcf(string header, byte[] record) => new(new MemoryStream(BcfBytes(header, record)));
}
