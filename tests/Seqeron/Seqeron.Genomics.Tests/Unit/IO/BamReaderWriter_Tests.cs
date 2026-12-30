using System.IO.Compression;
using NUnit.Framework;
using Seqeron.Genomics.IO;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// IO-BAM-001 (B15 audit R6-A1): <see cref="BamReader"/> and <see cref="BamWriter"/> against samtools 1.19.2 on 42 generated SAM files
/// (SE, PE, gapped, N, clips, padding, unmapped, secondary / supplementary, '*' fields, tags of every type and integer width, B arrays,
/// multi-block files, a 65600-operation CIGAR). Oracle rows (tools/review/oracles/B15/bam_samtools_oracle.py): the SAM text, the BAM made by
/// <c>samtools view --no-PG -b</c> and the text <c>samtools view --no-PG -h</c> prints for that BAM.
/// </summary>
[TestFixture]
public class BamReaderWriter_Tests
{
    private sealed record Case(string Name, string? Sam, byte[] Bam, string? View);

    private static readonly Lazy<IReadOnlyList<Case>> Corpus = new(() =>
        OracleData.ReadRows("bam_samtools_oracle.jsonl")
            .Select(r => new Case(r.GetProperty("name").GetString()!, r.TryGetProperty("sam", out var sam) ? sam.GetString() : null,
                Convert.FromBase64String(r.GetProperty("bam").GetString()!), r.TryGetProperty("view", out var view) ? view.GetString() : null))
            .ToList(), LazyThreadSafetyMode.ExecutionAndPublication);

    // rows with a SAM text; the "bismark_*" rows (the BAMs samtools made of the real bismark SAM output) are checked by the Bismark main-output tests
    public static IEnumerable<string> CaseNames() => Corpus.Value.Where(c => c.Sam is not null).Select(c => c.Name);

    private static Case Get(string name) => Corpus.Value.Single(c => c.Name == name);

    private static byte[] Decompress(byte[] bgzf)
    {
        using var reader = new BgzfReader(new MemoryStream(bgzf));
        using var output = new MemoryStream();
        reader.CopyTo(output);
        return output.ToArray();
    }

    [Test]
    public void Corpus_Has42GeneratedCasesAnd15BismarkRuns()
    {
        Assert.That(Corpus.Value.Count(c => c.Sam is not null), Is.EqualTo(42));
        Assert.That(Corpus.Value.Count(c => c.Name.StartsWith("bismark_", StringComparison.Ordinal)), Is.EqualTo(15));
    }

    [TestCaseSource(nameof(CaseNames))]
    public void Read_EqualsSamtoolsViewHeader(string name)
    {
        var c = Get(name);
        Assert.That(BamReader.Read(c.Bam).ToSamText(), Is.EqualTo(c.View));
    }

    [TestCaseSource(nameof(CaseNames))]
    public void Write_DecompressedBytesEqualSamtoolsBam(string name)
    {
        var c = Get(name);
        byte[] ours = BamWriter.FromSamText(c.Sam!);
        Assert.That(Decompress(ours), Is.EqualTo(Decompress(c.Bam)));
    }

    [TestCaseSource(nameof(CaseNames))]
    public void Write_ThenRead_EqualsSamtoolsView(string name)
    {
        var c = Get(name);
        Assert.That(BamReader.Read(BamWriter.FromSamText(c.Sam!)).ToSamText(), Is.EqualTo(c.View));
    }

    [Test]
    public void Read_ExposesHeaderReferencesAndRecords()
    {
        var file = BamReader.Read(Get("misc_03").Bam);
        Assert.That(file.References, Is.EqualTo(new[] { new BamReference("c1", 100000) }));
        Assert.That(file.HeaderText, Is.EqualTo("@SQ\tSN:c1\tLN:100000\n"));
        var record = file.Records.Single();
        Assert.That((record.ReadName, record.Flag, record.ReferenceName, record.Position, record.MappingQuality, record.Cigar),
            Is.EqualTo(("x", 0, "c1", 99990, 5, "100M")));
        Assert.That(record.MateReferenceName, Is.EqualTo("*"));
        Assert.That(record.Sequence, Is.EqualTo(new string('A', 100)));
    }

    [Test]
    public void Read_LongCigar_IsRestoredFromTheCgTag()
    {
        var record = BamReader.Read(Get("longcigar").Bam).Records.Single();
        Assert.That(record.Cigar, Is.EqualTo(string.Concat(Enumerable.Repeat("1M1D", 32800))));
        Assert.That(record.Tags.Select(t => t.Name), Is.EqualTo(new[] { "NM" }));
    }

    [Test]
    public void Read_FloatTags_AreKeptExactInRecordsAndPrintedAsPercentG()
    {
        // samtools prints 3.14159265 as 3.14159 (%g); the record keeps the single-precision value.
        var bam = BamWriter.FromSamText("@SQ\tSN:c\tLN:10\nr\t0\tc\t1\t1\t1M\t*\t0\t0\tA\tI\tXf:f:3.14159265\tYf:B:f,0.1,1e10\n");
        var file = BamReader.Read(bam);
        Assert.That(file.Records[0].Tags[0].Value, Is.EqualTo("3.1415927"));
        Assert.That(file.Records[0].Tags[1].Value, Is.EqualTo("f,0.1,1E+10"));
        Assert.That(file.ToSamLines(false)[0], Does.EndWith("Xf:f:3.14159\tYf:B:f,0.1,1e+10"));
    }

    [Test]
    public void Read_FileOverloadAndStream_AreEqual()
    {
        var c = Get("pe_03");
        string path = Path.GetTempFileName();
        try
        {
            File.WriteAllBytes(path, c.Bam);
            Assert.That(BamReader.ReadFile(path).ToSamText(), Is.EqualTo(c.View));
            using var stream = new MemoryStream(c.Bam);
            Assert.That(BamReader.Read(stream).ToSamText(), Is.EqualTo(c.View));
        }
        finally
        {
            File.Delete(path);
        }
    }

    [Test]
    public void Read_HeaderWithoutSqLines_AddsTheBinaryReferences()
    {
        // BAM with l_text = 0 and one reference: samtools prints the @SQ line from the binary list.
        var data = new MemoryStream();
        data.Write("BAM\u0001"u8);
        data.Write(BitConverter.GetBytes(0));
        data.Write(BitConverter.GetBytes(1));
        data.Write(BitConverter.GetBytes(3));
        data.Write("ch\0"u8);
        data.Write(BitConverter.GetBytes(77));
        var output = new MemoryStream();
        using (var w = new BgzfWriter(output, leaveOpen: true))
            w.Write(data.ToArray());
        var file = BamReader.Read(output.ToArray());
        Assert.That(file.ToSamText(), Is.EqualTo("@SQ\tSN:ch\tLN:77\n"));
    }

    [Test]
    public void Read_Malformed_RaisesInvalidData()
    {
        var good = Get("se_00").Bam;
        Assert.Throws<InvalidDataException>(() => BamReader.Read(good[..(good.Length / 2)]));
        Assert.Throws<InvalidDataException>(() => BamReader.Read("not bam at all, more than eighteen bytes"u8.ToArray()));
        var notBam = new MemoryStream();
        using (var w = new BgzfWriter(notBam, leaveOpen: true))
            w.Write("BAI\u0001...."u8);
        Assert.Throws<InvalidDataException>(() => BamReader.Read(notBam.ToArray()));
        var truncatedRecord = new MemoryStream();
        using (var w = new BgzfWriter(truncatedRecord, leaveOpen: true))
        {
            w.Write("BAM\u0001"u8);
            w.Write(new byte[8]);
            w.Write(BitConverter.GetBytes(100)); // block_size larger than the data that follows
            w.Write(new byte[10]);
        }

        Assert.Throws<InvalidDataException>(() => BamReader.Read(truncatedRecord.ToArray()));
    }

    [Test]
    public void Write_RejectsWhatSamtoolsRejects()
    {
        // samtools: "no SQ lines present in the header" / "unrecognized reference name".
        Assert.Throws<FormatException>(() => BamWriter.FromSamText("r\t0\tchr1\t1\t1\t1M\t*\t0\t0\tA\tI\n"));
        Assert.Throws<FormatException>(() => BamWriter.FromSamText("@SQ\tSN:chr1\tLN:5\nr\t0\tchr2\t1\t1\t1M\t*\t0\t0\tA\tI\n"));
        Assert.Throws<FormatException>(() => BamWriter.FromSamText("@SQ\tSN:chr1\tLN:5\nr\t0\tchr1\t1\t1\t1M\t*\t0\t0\n"));
        Assert.Throws<FormatException>(() => BamWriter.FromSamText("@SQ\tSN:chr1\tLN:5\nr\t0\tchr1\t1\t1\t2M\t*\t0\t0\tAC\tI\n"));
    }

    [Test]
    public void Write_Level_ChangesTheCompressedBytesButNotTheContent()
    {
        var c = Get("long_01");
        byte[] fast = BamWriter.FromSamText(c.Sam!, CompressionLevel.Fastest);
        byte[] none = BamWriter.FromSamText(c.Sam!, CompressionLevel.NoCompression);
        Assert.That(none.Length, Is.GreaterThan(fast.Length));
        Assert.That(Decompress(fast), Is.EqualTo(Decompress(none)));
        Assert.That(Decompress(fast), Is.EqualTo(Decompress(c.Bam)));
    }

    [Test]
    public void Write_FromDecodedFile_RoundTripsTheRecords()
    {
        var c = Get("tags_01");
        var file = BamReader.Read(c.Bam);
        var output = new MemoryStream();
        BamWriter.Write(output, file);
        Assert.That(BamReader.Read(output.ToArray()).ToSamText(), Is.EqualTo(c.View));
    }
}
