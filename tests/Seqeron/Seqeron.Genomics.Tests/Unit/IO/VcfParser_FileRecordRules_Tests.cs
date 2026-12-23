using System.IO.Compression;
using System.Text;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// Audit A3-1 / A3-2: file-level rules of VCF 4.3 (§1.2, §1.6, §1.6.1) and the record rules of EBI
/// <c>vcf_validator</c> 0.10.2. Every case was run through that validator; unless a test says otherwise it
/// rejects what is reported here and accepts what is not.
/// </summary>
[TestFixture]
[Category("IO")]
public class VcfParser_FileRecordRules_Tests
{
    private const string Header =
        "##fileformat=VCFv4.3\n" +
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"x\">\n" +
        "##INFO=<ID=CIGAR,Number=A,Type=String,Description=\"x\">\n" +
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">\n" +
        "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"x\">\n" +
        "##FORMAT=<ID=CNP,Number=G,Type=Float,Description=\"x\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";

    // "CHROM POS REF ALT [INFO [FORMAT sample]]" lines, completed to VCF data lines.
    private static string File(params string[] records) => Header + string.Concat(records.Select(r =>
    {
        var f = r.Split(' ');
        return $"{f[0]}\t{f[1]}\t.\t{f[2]}\t{f[3]}\t.\t.\t{(f.Length > 4 ? f[4] : ".")}\t" +
               $"{(f.Length > 5 ? f[5] : "GT")}\t{(f.Length > 6 ? f[6] : "0/1")}\n";
    }));

    private static VcfParser.VcfDiagnosticKind[] Kinds(string content) =>
        VcfParser.Validate(content).Select(d => d.Kind).ToArray();

    [Test]
    public void EmptyContent_LacksFileFormat()
    {
        var diagnostic = VcfParser.Validate("").Single();

        Assert.That((diagnostic.Line, diagnostic.Kind, diagnostic.RejectedByHtslib),
            Is.EqualTo((1, VcfParser.VcfDiagnosticKind.InvalidFileFormat, true)));
    }

    // §1.6: "The last data line must end with a line separator." vcf_validator requires it of a header line too.
    [Test]
    public void MissingFinalNewline_IsReportedOnTheLastLine()
    {
        var content = File("1 1 A G");

        var diagnostic = VcfParser.Validate(content.TrimEnd('\n')).Single();

        Assert.Multiple(() =>
        {
            Assert.That(diagnostic.Kind, Is.EqualTo(VcfParser.VcfDiagnosticKind.MissingFinalNewline));
            Assert.That(diagnostic.Line, Is.EqualTo(8));
            Assert.That(Kinds(Header.TrimEnd('\n')), Is.EqualTo(new[] { VcfParser.VcfDiagnosticKind.MissingFinalNewline }));
            Assert.That(Kinds(content), Is.Empty);
            Assert.That(Kinds(content.Replace("\n", "\r\n")), Is.Empty);
        });
    }

    // §1.2: "Line separators must be CR+LF or LF"; U+0000-0008, U+000B-000C, U+000E-001F are disallowed.
    [Test]
    public void LoneCrAndControlCharacters_AreReported_From43()
    {
        var loneCr = File("1 1 A G", "1 2 A G").Replace("0/1\n1\t2", "0/1\r1\t2");
        var control = File("1 1 A G").Replace("0/1\n", "0/1\u000B\n");

        Assert.Multiple(() =>
        {
            Assert.That(Kinds(loneCr), Is.EqualTo(new[] { VcfParser.VcfDiagnosticKind.InvalidLineSeparator }));
            Assert.That(Kinds(control), Does.Contain(VcfParser.VcfDiagnosticKind.InvalidCharacter));
            Assert.That(Kinds(control.Replace("VCFv4.3", "VCFv4.2")),
                Does.Not.Contain(VcfParser.VcfDiagnosticKind.InvalidCharacter));
        });
    }

    // §1.2: "VCF files must not contain a byte order mark" and the encoding is UTF-8.
    [Test]
    public void ValidateFile_InspectsTheStoredBytes()
    {
        var directory = Directory.CreateTempSubdirectory("vcf-bytes");
        try
        {
            string Write(string name, byte[] bytes)
            {
                var path = Path.Combine(directory.FullName, name);
                System.IO.File.WriteAllBytes(path, bytes);
                return path;
            }

            var plain = Encoding.UTF8.GetBytes(File("1 1 A G"));
            byte[] bom = [0xEF, 0xBB, 0xBF, .. plain];
            var zipped = new MemoryStream();
            using (var gzip = new GZipStream(zipped, CompressionLevel.Optimal, leaveOpen: true))
                gzip.Write(bom);
            byte[] utf16 = [0xFF, 0xFE, .. Encoding.Unicode.GetBytes(File("1 1 A G"))];
            byte[] latin1 = [.. plain.AsSpan(0, plain.Length - 4), 0xE9, .. plain.AsSpan(plain.Length - 4)];

            Assert.Multiple(() =>
            {
                Assert.That(VcfParser.ValidateFile(Write("plain.vcf", plain)), Is.Empty);
                foreach (var path in new[] { Write("bom.vcf", bom), Write("bom.vcf.gz", zipped.ToArray()), Write("u16.vcf", utf16) })
                {
                    var diagnostic = VcfParser.ValidateFile(path).Single();
                    Assert.That((diagnostic.Line, diagnostic.Kind, diagnostic.RejectedByHtslib),
                        Is.EqualTo((1, VcfParser.VcfDiagnosticKind.ByteOrderMark, true)), path);
                }

                Assert.That(VcfParser.ValidateFile(Write("latin1.vcf", latin1))
                    .Any(d => d.Kind == VcfParser.VcfDiagnosticKind.InvalidCharacter && d.Field == "encoding" && d.Line == 8));
                Assert.That(Kinds("\uFEFF" + File("1 1 A G")), Is.EqualTo(new[] { VcfParser.VcfDiagnosticKind.ByteOrderMark }));
                Assert.That(VcfParser.ValidateFile(Write("empty.vcf", [])).Single().Kind,
                    Is.EqualTo(VcfParser.VcfDiagnosticKind.InvalidFileFormat));
            });
        }
        finally
        {
            directory.Delete(recursive: true);
        }
    }

    // §1.6.1: increasing POS within a CHROM (equal allowed), one contiguous block per CHROM.
    [Test]
    public void PositionsMustBeSorted_AndChromosomesContiguous()
    {
        var sorted = File("2 5 A G", "2 5 A T", "1 1 A G", "<1> 3 A G");
        var unsorted = VcfParser.Validate(File("1 5 A G", "1 4 A G", "1 4 A T", "1 5 A T")).ToList();
        var split = VcfParser.Validate(File("1 5 A G", "2 1 A G", "1 6 A G", "1 7 A G")).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(Kinds(sorted), Is.Empty);
            Assert.That(unsorted.Select(d => (d.Line, d.Kind)), Is.EqualTo(new[]
            {
                (9, VcfParser.VcfDiagnosticKind.UnsortedPosition), (10, VcfParser.VcfDiagnosticKind.UnsortedPosition)
            }));
            Assert.That(split.Select(d => (d.Line, d.Kind)),
                Is.EqualTo(new[] { (10, VcfParser.VcfDiagnosticKind.NonContiguousChrom) }));
            // "<1>" is compared as "1" (vcf_validator).
            Assert.That(Kinds(File("1 5 A G", "<1> 3 A G")), Is.EqualTo(new[] { VcfParser.VcfDiagnosticKind.UnsortedPosition }));
        });
    }

    [TestCase("G,G", "DuplicateAltAllele")]
    [TestCase("G,g", "DuplicateAltAllele")]     // allele case is not significant (§1.6.1); vcf_validator compares bytes
    [TestCase("AT,AT", "DuplicateAltAllele")]
    [TestCase("*,*", "DuplicateAltAllele")]
    [TestCase("A[1:5[,A[1:5[", "DuplicateAltAllele")]
    [TestCase("A", "AltEqualsRef")]
    [TestCase("a", "AltEqualsRef")]             // vcf_validator compares bytes and accepts it
    public void RepeatedOrReferenceAllele_IsReported(string alt, string kind) =>
        Assert.That(Kinds(File($"1 1 A {alt}")).Select(k => k.ToString()), Is.EqualTo(new[] { kind }));

    // vcf_validator only warns about repeated symbolic alleles (SVLEN tells them apart).
    [TestCase("<DEL>,<DEL>")]
    [TestCase("<*>")]
    public void SymbolicAlleles_AreNotCompared(string alt) => Assert.That(Kinds(File($"1 1 A {alt}", $"1 1 A {alt}")), Is.Empty);

    [TestCase("1 1 A G", "1 1 A G", true)]
    [TestCase("1 1 A . . GT 0/0", "1 1 A . . GT 0/0", true)]
    [TestCase("1 1 CA CG", "1 2 A G", true)]    // equal after trimming the shared base
    [TestCase("1 1 A G", "1 1 A T", false)]
    [TestCase("1 1 A G", "2 1 A G", false)]
    public void RepeatedVariant_IsReportedOnTheLaterRecord(string first, string second, bool repeated)
    {
        var diagnostics = VcfParser.Validate(File(first, second));

        Assert.That(diagnostics.Select(d => (d.Line, d.Kind)), repeated
            ? Is.EqualTo(new[] { (9, VcfParser.VcfDiagnosticKind.DuplicateVariant) })
            : Is.Empty);
    }

    // AF: vcf_validator; GP and CNP: VCF 4.3 §1.6.2 and §3, "in the range 0 to 1".
    [TestCase("AF=0", true)]
    [TestCase("AF=1.0", true)]
    [TestCase("AF=nan", true)]
    [TestCase("AF=.", true)]
    [TestCase("AF=2", false)]
    [TestCase("AF=-0.1", false)]
    [TestCase("AF=inf", false)]
    [TestCase("AF=-Infinity", false)]
    public void AlleleFrequency_LiesInTheUnitInterval(string info, bool valid) => Assert.That(
        Kinds(File($"1 1 A G {info}")),
        valid ? Is.Empty : Is.EqualTo(new[] { VcfParser.VcfDiagnosticKind.ValueOutOfRange }));

    [TestCase("GT:GP", "0/1:0,1,0", "VCFv4.3", true)]
    [TestCase("GT:GP", "0/1:.,.,.", "VCFv4.3", true)]
    [TestCase("GT:GP", "0/1:0,2,0", "VCFv4.3", false)]
    [TestCase("GT:GP", "0/1:-1,1,0", "VCFv4.4", false)]
    [TestCase("GT:CNP", "0/1:0,2,0", "VCFv4.3", false)]
    // VCF 4.1 and 4.2 define GP as phred-scaled (vcf_validator applies the range there too).
    [TestCase("GT:GP", "0/1:0,30,60", "VCFv4.2", true)]
    public void Probabilities_LieInTheUnitInterval_From43(string format, string sample, string version, bool valid) =>
        Assert.That(
            Kinds(File($"1 1 A G . {format} {sample}").Replace("VCFv4.3", version)),
            valid ? Is.Empty : Is.EqualTo(new[] { VcfParser.VcfDiagnosticKind.ValueOutOfRange }));

    [TestCase("10M", true)]
    [TestCase("3M1I1D2S5H7N1P2X", true)]
    [TestCase("10%3D", true)]       // '=' percent-encoded (§1.2)
    [TestCase("0M", true)]
    [TestCase(".", true)]
    [TestCase("*", false)]
    [TestCase("10", false)]
    [TestCase("M", false)]
    [TestCase("10B", false)]
    [TestCase("10m", false)]
    public void InfoCigar_IsASamCigar(string cigar, bool valid) => Assert.That(
        Kinds(File($"1 1 A G CIGAR={cigar}")),
        valid ? Is.Empty : Is.EqualTo(new[] { VcfParser.VcfDiagnosticKind.InvalidCigar }));
}
