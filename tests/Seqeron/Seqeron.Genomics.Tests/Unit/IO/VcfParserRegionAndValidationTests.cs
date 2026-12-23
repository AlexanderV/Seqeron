using NUnit.Framework;
using Seqeron.Genomics.IO;
using static Seqeron.Genomics.IO.VcfParser;

namespace Seqeron.Genomics.Tests.Unit.IO;

// PARSE-VCF-001: record extent, region overlap modes, percent encoding and VCF 4.3 validation.
// Region and rlen values: htslib / bcftools 1.24 (pysam 0.24.1) on an indexed BCF of the same records.
// Validation cases: VCF 4.3 §1.3-§1.6; EBI vcf-validator 0.10.2 and htslib 1.24 accept/reject.
[TestFixture]
public class VcfParserRegionAndValidationTests
{
    private const string Header =
        "##fileformat=VCFv4.3\n" +
        "##contig=<ID=1,length=100000>\n" +
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"d\">\n" +
        "##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"d\">\n" +
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"d\">\n" +
        "##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"d\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";

    private static string Line(string pos, string id, string reference, string alt, string info = ".",
        string format = "GT", string sample = "0/1") =>
        string.Join('\t', "1", pos, id, reference, alt, ".", ".", info, format, sample) + "\n";

    private static readonly string RegionVcf = Header +
        Line("90", "del", "ACGTACGTACG", "A") +
        Line("95", "ins", "A", "ATT") +
        Line("96", "sv", "A", "<DEL>", "SVLEN=-10") +
        Line("97", "mnp", "ACGT", "ACCA,ACGG") +
        Line("98", "ref", "ACG", ".") +
        Line("99", "same", "AC", "AC") +
        Line("100", "snp", "A", "G") +
        Line("101", "after", "A", "G");

    [TestCase(100, 100, VcfRegionOverlap.Position, "snp")]
    [TestCase(100, 100, VcfRegionOverlap.Record, "del,sv,mnp,ref,same,snp")]
    [TestCase(100, 100, VcfRegionOverlap.Variant, "del,sv,mnp,snp")]
    [TestCase(95, 95, VcfRegionOverlap.Position, "ins")]
    [TestCase(95, 95, VcfRegionOverlap.Record, "del,ins")]
    [TestCase(95, 95, VcfRegionOverlap.Variant, "del")]
    [TestCase(96, 96, VcfRegionOverlap.Variant, "del,sv")]
    [TestCase(99, 99, VcfRegionOverlap.Record, "del,sv,mnp,ref,same")]
    [TestCase(99, 99, VcfRegionOverlap.Variant, "del,sv,mnp")]
    [TestCase(101, 101, VcfRegionOverlap.Record, "sv,after")]
    [TestCase(106, 106, VcfRegionOverlap.Variant, "sv")]
    [TestCase(107, 200, VcfRegionOverlap.Record, "")]
    [TestCase(101, 100, VcfRegionOverlap.Record, "")]
    public void FilterByRegion_OverlapModes_MatchBcftools(int start, int end, VcfRegionOverlap mode, string expected)
    {
        var hits = FilterByRegion(Parse(RegionVcf), "1", start, end, mode);

        Assert.That(string.Join(',', hits.Select(r => r.Id)), Is.EqualTo(expected));
    }

    // Expected = pysam VariantRecord.stop (1-based inclusive end).
    [TestCase("A", "<DEL>", "END=200", 200)]
    [TestCase("A", "G", "END=200", 200)]
    [TestCase("A", "<DEL>", "SVLEN=-50", 150)]
    [TestCase("A", "<DUP:TANDEM>", "SVLEN=50", 150)]
    [TestCase("A", "<INS>", "SVLEN=50", 100)]
    [TestCase("A", "<DEL>", "SVLEN=50;END=300", 300)]
    [TestCase("A", "<DEL>", "SVLEN=500;END=300", 600)]
    [TestCase("A", "<INS>,<DEL>", "SVLEN=70,20", 120)]
    [TestCase("A", "<DEL>", "SVLEN=.;END=150", 150)]
    [TestCase("ACGT", "A", "SVLEN=-50", 103)]
    [TestCase("ACGT", "A", "END=10", 103)]
    public void GetRecordEnd_UsesRefEndAndSvlen_LikeHtslib(string reference, string alt, string info, int expected)
    {
        var record = Parse(Header + Line("100", "v", reference, alt, info)).Single();

        Assert.That(GetRecordEnd(record), Is.EqualTo(expected));
    }

    [TestCase("<*>", ".", 129)]
    [TestCase("<NON_REF>", "END=110", 129)]
    [TestCase("G", ".", 100)]
    public void GetRecordEnd_ReferenceBlock_UsesFormatLen(string alt, string info, int expected)
    {
        var record = Parse(Header + Line("100", "v", "A", alt, info, "GT:LEN", "0/0:30")).Single();

        Assert.That(GetRecordEnd(record), Is.EqualTo(expected));
    }

    [Test]
    public void PercentEncoding_DecodesSpecTableOnly_InOnePass()
    {
        Assert.Multiple(() =>
        {
            Assert.That(DecodePercentEncoding("%3A%3B%3D%25%2C%0D%0A%09"), Is.EqualTo(":;=%,\r\n\t"));
            Assert.That(DecodePercentEncoding("%253A %41 %3a 50% %2"), Is.EqualTo("%3A %41 %3a 50% %2"));
            Assert.That(EncodePercentEncoding("a:b;c=d%e,f\r\n\tg"), Is.EqualTo("a%3Ab%3Bc%3Dd%25e%2Cf%0D%0A%09g"));
        });
    }

    [Test]
    public void Values_AreKeptEncodedByParser_AndDecodedAfterSplitting()
    {
        var record = Parse(Header + Line("100", "v", "A", "G", "S=a%3Bb%2Cc,.,d%25", "GT:S", "0/1:x%3Ay,.")).Single();

        Assert.Multiple(() =>
        {
            // htslib also returns the text as written.
            Assert.That(record.Info["S"], Is.EqualTo("a%3Bb%2Cc,.,d%25"));
            Assert.That(GetInfoValues(record, "S"), Is.EqualTo(new[] { "a;b,c", null, "d%" }));
            Assert.That(GetSampleValues(record, 0, "S"), Is.EqualTo(new[] { "x:y", null }));
            Assert.That(GetInfoValues(record, "NONE"), Is.Null);
            Assert.That(GetSampleValues(record, 1, "S"), Is.Null);
        });
    }

    private const string ValidationHeader =
        "##fileformat=VCFv4.3\n" +
        "##contig=<ID=1,length=100000>\n" +
        "##FILTER=<ID=q10,Description=\"d\">\n" +
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n" +
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"d\">\n" +
        "##INFO=<ID=AD,Number=R,Type=Integer,Description=\"d\">\n" +
        "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"d\">\n" +
        "##INFO=<ID=C,Number=1,Type=Character,Description=\"d\">\n" +
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"d\">\n" +
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"d\">\n" +
        "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"d\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";

    private static IReadOnlyList<VcfDiagnostic> Check(string columns) =>
        Validate(ValidationHeader + columns.Replace(' ', '\t') + "\n");

    [TestCase("1 100 . A G . . DP=3;AF=0.5;AD=1,2;DB;C=%3A GT:AD:PL 0/1:1,2:1,2,3")]
    [TestCase("1 100 rs1;rs2 acgtn a,*,<DEL> inf PASS AF=1e-3,nan,. GT:PL 1|2|0:.")]   // vcf_validator accepts nan, not inf, in AF
    [TestCase("1 100 . A G 30 q10 DP=. GT:AD:PL 1:1,2:1,2")]
    [TestCase("1 0 . N .[13:123457[ . . . GT ./.")]
    [TestCase("1 100 . T ]13:123456]T,C[<c1>:1[,.TG,TG. . . . GT 0/1")]
    [TestCase("1 100 . A . . . AD=5 GT 0/0")]
    public void Validate_ConformantLines_HaveNoDiagnostics(string columns)
    {
        Assert.That(Check(columns), Is.Empty);
    }

    [TestCase("1 100 . R G . . . GT 0/1", VcfDiagnosticKind.InvalidRef, "REF", false)]
    [TestCase("1 100 . A Z . . . GT 0/1", VcfDiagnosticKind.InvalidAlt, "ALT", false)]
    [TestCase("1 100 . A <DEL . . . GT 0/1", VcfDiagnosticKind.InvalidAlt, "ALT", false)]
    [TestCase("1 100 . A G, . . . GT 0/1", VcfDiagnosticKind.InvalidAlt, "ALT", false)]
    [TestCase("1 100 . A G . . DP=abc GT 0/1", VcfDiagnosticKind.ValueType, "DP", false)]
    [TestCase("1 100 . A G . . DP=1.5 GT 0/1", VcfDiagnosticKind.ValueType, "DP", false)]
    [TestCase("1 100 . A G . . DP=-2147483648 GT 0/1", VcfDiagnosticKind.ValueType, "DP", false)]
    [TestCase("1 100 . A G . . AF=x GT 0/1", VcfDiagnosticKind.ValueType, "AF", false)]
    [TestCase("1 100 . A G . . C=ab GT 0/1", VcfDiagnosticKind.ValueType, "C", false)]
    [TestCase("1 100 . A G . . DP=1,2 GT 0/1", VcfDiagnosticKind.ValueCount, "DP", false)]
    [TestCase("1 100 . A G . . DP GT 0/1", VcfDiagnosticKind.ValueCount, "DP", false)]
    [TestCase("1 100 . A G,T . . AF=0.5 GT 0/1", VcfDiagnosticKind.ValueCount, "AF", false)]
    [TestCase("1 100 . A G . . AD=1 GT 0/1", VcfDiagnosticKind.ValueCount, "AD", false)]
    [TestCase("1 100 . A G . . DB=1 GT 0/1", VcfDiagnosticKind.ValueCount, "DB", false)]
    [TestCase("1 100 . A G . . . GT:AD 0/1:1,2,3", VcfDiagnosticKind.ValueCount, "AD", false)]
    [TestCase("1 100 . A G . . . GT:PL 0/1:1,2", VcfDiagnosticKind.ValueCount, "PL", false)]
    [TestCase("1 100 . A G . . . GT:AD 0/1:a,1", VcfDiagnosticKind.ValueType, "AD", true)]
    [TestCase("1 100 . A G . . . GT x/1", VcfDiagnosticKind.InvalidGenotype, "GT", true)]
    [TestCase("1 100 . A G . . . GT |0|1", VcfDiagnosticKind.InvalidGenotype, "GT", true)]
    [TestCase("1 100 . A G . . . GT 0/2", VcfDiagnosticKind.InvalidGenotype, "GT", false)]
    [TestCase("1 100 . A G . . . AD:GT 1,2:0/1", VcfDiagnosticKind.InvalidKey, "GT", false)]
    [TestCase("1 100 . A G . . . GT:AD:AD 0/1:1,2:1,2", VcfDiagnosticKind.DuplicateKey, "AD", true)]
    [TestCase("1 100 . A G . . DP=1;DP=2 GT 0/1", VcfDiagnosticKind.DuplicateKey, "DP", false)]
    [TestCase("1 100 . A G . . ZZ=1 GT 0/1", VcfDiagnosticKind.UndeclaredField, "ZZ", false)]
    [TestCase("1 100 . A G . nope . GT 0/1", VcfDiagnosticKind.UndeclaredField, "nope", false)]
    [TestCase("1 100 . A G . 0 . GT 0/1", VcfDiagnosticKind.InvalidFilter, "FILTER", false)]
    [TestCase("1 100 a;a A G . . . GT 0/1", VcfDiagnosticKind.InvalidId, "ID", false)]
    [TestCase("1 100 . A G abc . . GT 0/1", VcfDiagnosticKind.InvalidQual, "QUAL", false)]
    [TestCase("1 -1 . A G . . . GT 0/1", VcfDiagnosticKind.InvalidPosition, "POS", true)]
    [TestCase("1 100 . A G . . . GT 0/1:5", VcfDiagnosticKind.ColumnCount, "FORMAT", true)]
    [TestCase("1 100 . A G . . . GT", VcfDiagnosticKind.ColumnCount, "FORMAT", true)]
    [TestCase("1 100 . A G . .", VcfDiagnosticKind.ColumnCount, "line", true)]
    public void Validate_Violation_IsReported(string columns, VcfDiagnosticKind kind, string field, bool rejected)
    {
        var diagnostics = Check(columns);

        Assert.That(diagnostics.Select(d => (d.Kind, d.Field, d.RejectedByHtslib)), Does.Contain((kind, field, rejected)));
    }

    [Test]
    public void Validate_ReportsLineAndSample_AndKeepsParsingLenient()
    {
        var content = ValidationHeader + "1\t100\t.\tR\tG\t.\t.\tDP=abc\tGT:AD\t0/1:1\n";

        var diagnostics = Validate(content);

        Assert.Multiple(() =>
        {
            Assert.That(diagnostics.Select(d => (d.Line, d.Kind, d.SampleIndex)), Is.EqualTo(new (int, VcfDiagnosticKind, int?)[]
            {
                (13, VcfDiagnosticKind.InvalidRef, null),
                (13, VcfDiagnosticKind.ValueType, null),
                (13, VcfDiagnosticKind.ValueCount, 0)
            }));
            Assert.That(Parse(content).Single().Info["DP"], Is.EqualTo("abc"));
            // VCF 4.3 §1.4.2: the fileformat line is required (vcf_validator rejects an empty file).
            Assert.That(Validate("").Select(d => d.Kind), Is.EqualTo(new[] { VcfDiagnosticKind.InvalidFileFormat }));
        });
    }

    // From VCF 4.4 on a leading phasing indicator is allowed (htslib 1.24 accepts it there and rejects it in 4.3).
    [Test]
    public void Validate_LeadingPhaseIndicator_DependsOnVersion()
    {
        var content = ValidationHeader.Replace("VCFv4.3", "VCFv4.4") + "1\t100\t.\tA\tG\t.\t.\t.\tGT\t|0|1\n";

        Assert.That(Validate(content), Is.Empty);
    }
}
