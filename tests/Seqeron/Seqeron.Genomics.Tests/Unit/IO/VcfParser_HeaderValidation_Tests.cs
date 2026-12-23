using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// Audit A2-14: header validation against VCF 4.3 §1.4 and §1.5. Every header below was run through EBI
/// <c>vcf_validator</c> 0.10.2; unless a test says otherwise it rejects what is rejected here.
/// </summary>
[TestFixture]
[Category("IO")]
public class VcfParser_HeaderValidation_Tests
{
    private const string Format = "##fileformat=VCFv4.3\n";
    private const string Gt = "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    private const string Columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";
    private const string Data = "1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n";

    private static string[] Kinds(string content) =>
        VcfParser.Validate(content).Select(d => d.Kind.ToString()).ToArray();

    private static string[] Meta(string line) => Kinds(Format + line + "\n" + Gt + Columns + Data);

    [TestCase("##INFO=<ID=XX,Number=1,Type=Integer,Description=\"a \\\"q\\\" \\\\ b\",Source=\"s\",Version=\"1\">")]
    [TestCase("##INFO=<ID=1000G,Number=0,Type=Flag,Description=\"x\">")]
    [TestCase("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">")]
    [TestCase("##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"x\">")]
    [TestCase("##ALT=<ID=DEL:ME,Description=\"x\">")]
    [TestCase("##META=<ID=Assay,Type=String,Number=.,Values=[WholeGenome, Exome]>")]
    [TestCase("##PEDIGREE=<ID=c,Father=f,Mother=m>")]
    [TestCase("##pedigreeDB=<ftp://host/db>")]
    [TestCase("##contig=<ID=2,length=5,md5=f126cdf8a6e0c7f379d618ff66beb2da,species=\"Homo sapiens\">")]
    public void WellFormedMetaLine_HasNoDiagnostic(string line) => Assert.That(Meta(line), Is.Empty);

    [TestCase("##justtext", "InvalidMetaLine")]
    [TestCase("##source=", "InvalidMetaLine")]
    [TestCase("##source=<abc", "InvalidMetaLine")]
    [TestCase("##INFO=abc", "InvalidMetaLine")]
    [TestCase("##INFO=<ID=XX,Number=1,Type=Integer,Description=\"x\"", "InvalidMetaLine")]
    [TestCase("##INFO=<ID=XX,Number=1,Type=Integer,Description=\"a \"q\" b\">", "InvalidMetaLine")]
    [TestCase("##INFO=<ID=XX,Type=Integer,Number=1,Description=\"x\">", "InvalidMetaLine")]
    [TestCase("##contig=<length=5,ID=2>", "InvalidMetaLine")]
    [TestCase("##pedigreeDB=<>", "InvalidMetaLine")]
    [TestCase("##INFO=<Number=1,Type=Integer,Description=\"x\">", "MissingMetaAttribute")]
    [TestCase("##INFO=<ID=XX,Type=Integer,Description=\"x\">", "MissingMetaAttribute")]
    [TestCase("##INFO=<ID=XX,Number=1,Description=\"x\">", "MissingMetaAttribute")]
    [TestCase("##INFO=<ID=XX,Number=1,Type=Integer>", "MissingMetaAttribute")]
    [TestCase("##FILTER=<ID=q10>", "MissingMetaAttribute")]
    [TestCase("##ALT=<ID=DEL>", "MissingMetaAttribute")]
    [TestCase("##SAMPLE=<Assay=x>", "MissingMetaAttribute")]
    [TestCase("##INFO=<ID=XX,Number=Z,Type=Integer,Description=\"x\">", "InvalidMetaValue")]
    [TestCase("##INFO=<ID=XX,Number=-1,Type=Integer,Description=\"x\">", "InvalidMetaValue")]
    [TestCase("##INFO=<ID=XX,Number=1,Type=Int,Description=\"x\">", "InvalidMetaValue")]
    [TestCase("##INFO=<ID=XX,Number=1,Type=Integer,Description=x>", "InvalidMetaValue")]
    [TestCase("##INFO=<ID=XX,Number=1,Type=Integer,Description=\"x\",Source=abc>", "InvalidMetaValue")]
    [TestCase("##FORMAT=<ID=XX,Number=0,Type=Flag,Description=\"x\">", "InvalidMetaValue")]
    [TestCase("##FILTER=<ID=0,Description=\"x\">", "InvalidMetaValue")]
    [TestCase("##FILTER=<ID=a;b,Description=\"x\">", "InvalidMetaValue")]
    [TestCase("##ALT=<ID=DE L,Description=\"x\">", "InvalidMetaValue")]
    [TestCase("##contig=<ID=*x,length=5>", "InvalidMetaValue")]
    [TestCase("##INFO=<ID=AC,Number=1,Type=Integer,Description=\"x\">", "ReservedKeyMismatch")]
    [TestCase("##INFO=<ID=DP,Number=1,Type=String,Description=\"x\">", "ReservedKeyMismatch")]
    [TestCase("##FORMAT=<ID=AD,Number=1,Type=Integer,Description=\"x\">", "ReservedKeyMismatch")]
    public void BadMetaLine_IsReported(string line, string kind) => Assert.That(Meta(line), Is.EqualTo(new[] { kind }));

    // Rules of the specification text that vcf_validator 0.10.2 does not check.
    [TestCase("##contig=<ID=2,length=abc>", "InvalidMetaValue")]
    [TestCase("##contig=<ID=2,md5=xyz>", "InvalidMetaValue")]
    [TestCase("##INFO=<ID=XX,Number=1,Type=Flag,Description=\"x\">", "InvalidMetaValue")]
    [TestCase("##INFO=<ID=1X,Number=1,Type=Integer,Description=\"x\">", "InvalidMetaValue")]
    [TestCase("##myKey=<a=1>", "MissingMetaAttribute")]
    [TestCase("##fileformat=VCFv4.3", "InvalidFileFormat")]
    public void SpecificationOnlyRule_IsReported(string line, string kind) =>
        Assert.That(Meta(line), Is.EqualTo(new[] { kind }));

    [Test]
    public void RepeatedId_IsReportedOnItsLine()
    {
        var diagnostic = VcfParser.Validate(Format + Gt + Gt + Columns + Data).Single();

        Assert.That((diagnostic.Line, diagnostic.Kind, diagnostic.Field),
            Is.EqualTo((3, VcfParser.VcfDiagnosticKind.DuplicateMetaId, "GT")));
    }

    [TestCase(Gt + Columns + Data, "InvalidFileFormat", TestName = "NoFileFormat")]
    [TestCase("##fileformat=VCF4.3\n" + Gt + Columns + Data, "InvalidFileFormat", TestName = "BadVersion")]
    [TestCase(Format + Gt + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\n", "InvalidHeaderLine", TestName = "MissingColumn")]
    [TestCase(Format + Gt + "#CHROM POS ID REF ALT QUAL FILTER INFO\n", "InvalidHeaderLine", TestName = "Spaces")]
    [TestCase(Format + Gt + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tS1\n", "InvalidHeaderLine", TestName = "NoFormat")]
    [TestCase(Format + Gt + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n", "InvalidHeaderLine", TestName = "NoSample")]
    [TestCase(Format + Gt + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\tS\n", "InvalidHeaderLine", TestName = "RepeatedSample")]
    [TestCase(Format + Gt + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\t\n", "InvalidHeaderLine", TestName = "TrailingTab")]
    [TestCase(Format + Gt + Columns + Columns + Data, "InvalidHeaderLine", TestName = "TwoColumnLines")]
    [TestCase(Format + Gt, "InvalidHeaderLine", TestName = "NoColumnLine")]
    public void BadHeaderStructure_IsReported(string content, string kind)
    {
        Assert.That(Kinds(content), Has.Member(kind));
        Assert.That(VcfParser.Validate(content).Any(d => d.RejectedByHtslib || d.Line == 1), Is.True);
    }
}
