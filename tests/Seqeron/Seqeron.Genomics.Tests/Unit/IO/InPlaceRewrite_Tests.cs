using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using NUnit.Framework;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// The path readers are lazy, so writing their records back to the source file must not truncate it before
/// they have been read (B20 A5-1).
/// </summary>
[TestFixture]
[FixtureLifeCycle(LifeCycle.InstancePerTestCase)]
public class InPlaceRewrite_Tests
{
    private const string Vcf = "##fileformat=VCFv4.3\n##contig=<ID=1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "1\t10\t.\tA\tG\t50\tPASS\t.\n1\t20\t.\tC\tT\t50\tPASS\t.\n";

    private string _dir = null!;

    [SetUp]
    public void SetUp() => _dir = Directory.CreateTempSubdirectory("seqeron-inplace-").FullName;

    [TearDown]
    public void TearDown() => Directory.Delete(_dir, recursive: true);

    private string File_(string name, string content)
    {
        string path = Path.Combine(_dir, name);
        File.WriteAllText(path, content);
        return path;
    }

    [Test]
    public void Vcf_ParseFile_ThenWriteToSamePath_KeepsRecords()
    {
        string path = File_("a.vcf", Vcf);

        VcfParser.WriteToFile(path, VcfParser.ParseFile(path));

        Assert.That(VcfParser.ParseFile(path).Select(r => r.Pos), Is.EqualTo(new[] { 10, 20 }));
    }

    [Test]
    public void Vcf_ParseFileWithHeader_ThenFilteredWriteToSamePath_KeepsSelectedRecords()
    {
        string path = File_("a.vcf", Vcf);

        var (header, records) = VcfParser.ParseFileWithHeader(path);
        VcfParser.WriteToFile(path, records.Where(r => r.Pos > 10), header);

        Assert.That(VcfParser.ParseFile(path).Select(r => r.Pos), Is.EqualTo(new[] { 20 }));
    }

    [Test]
    public void Bcf_WriteToSamePathAsTextSource_KeepsRecords()
    {
        string path = File_("a.vcf", Vcf);

        var (header, records) = VcfParser.ParseFileWithHeader(path);
        BcfWriter.WriteToFile(path, records, header);

        Assert.That(VcfParser.ParseFile(path).Select(r => r.Pos), Is.EqualTo(new[] { 10, 20 }));
    }

    [TestCase("a.bed", "chr1\t0\t10\nchr1\t20\t30\n")]
    public void Bed_WriteToSamePath_KeepsRecords(string name, string content)
    {
        string path = File_(name, content);

        BedParser.WriteToFile(path, BedParser.ParseFile(path), BedParser.BedFormat.BED3);

        Assert.That(File.ReadAllText(path), Is.EqualTo(content));
    }

    [Test]
    public void Fastq_WriteToSamePath_KeepsRecords()
    {
        const string content = "@r1\nACGT\n+\nIIII\n@r2\nGG\n+\nII\n";
        string path = File_("a.fastq", content);

        FastqParser.WriteToFile(path, FastqParser.ParseFile(path, QualityEncoding.Phred33));

        Assert.That(File.ReadAllText(path).ReplaceLineEndings("\n"), Is.EqualTo(content));
    }

    [Test]
    public void Gff_WriteToSamePath_KeepsRecords()
    {
        string path = File_("a.gff3", "##gff-version 3\nchr1\t.\tgene\t1\t9\t.\t+\t.\tID=g1\n");

        GffParser.WriteToFile(path, GffParser.ParseFile(path));

        Assert.That(GffParser.ParseFile(path).Count(), Is.EqualTo(1));
    }

    [Test]
    public void FailedWrite_LeavesExistingTargetUnchanged()
    {
        string path = File_("a.vcf", Vcf);

        Assert.Throws<InvalidOperationException>(() => VcfParser.WriteToFile(path, Failing()));

        Assert.That(File.ReadAllText(path), Is.EqualTo(Vcf));

        static IEnumerable<VcfParser.VcfRecord> Failing()
        {
            foreach (var record in Array.Empty<VcfParser.VcfRecord>())
                yield return record;
            throw new InvalidOperationException("source failed");
        }
    }
}
