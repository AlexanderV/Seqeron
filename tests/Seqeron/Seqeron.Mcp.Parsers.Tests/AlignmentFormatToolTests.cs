using NUnit.Framework;
using Seqeron.Mcp.Parsers.Tools;

namespace Seqeron.Mcp.Parsers.Tests;

// B20 audit R2-WP2: sam_parse, sam_write, phylip_parse, phylip_write, clustal_parse.
// Expected values: pysam 0.24.1 (SAM), Biopython 1.89 AlignIO (PHYLIP, Clustal).
[TestFixture]
public class AlignmentFormatToolTests
{
    private const string Sam =
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ref\tLN:45\n@CO\tfree text\n" +
        "r001\t99\tref\t7\t30\t8M2I4M1D3M\t=\t37\t39\tTTAGATAAAGGATACTG\t*\n" +
        "r003\t2064\tref\t29\t17\t6H5M\t*\t0\t0\tTAGGC\t*\tSA:Z:ref,9,+,5S6M,30,1;\tNM:i:1\n";

    private string _directory = null!;

    [OneTimeSetUp]
    public void CreateDirectory() => _directory = Directory.CreateTempSubdirectory("seqeron-mcp-sam-").FullName;

    [OneTimeTearDown]
    public void RemoveDirectory() => Directory.Delete(_directory, recursive: true);

    [Test]
    public void SamParse_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.SamParse(""));
        Assert.Throws<ArgumentException>(() => ParsersTools.SamParse(Sam, 0));
        var ex = Assert.Throws<ArgumentException>(() => ParsersTools.SamParse("r\t0\t*\t0\t0\t*\t*\t0\t0\t*\n"));
        Assert.That(ex!.Message, Does.Contain("SAM line 1"));
    }

    [Test]
    public void SamParse_Binding_EqualsPysam()
    {
        var result = ParsersTools.SamParse(Sam);

        Assert.That(result.Count, Is.EqualTo(2));
        Assert.That(result.Truncated, Is.False);
        Assert.That(result.Header.Select(h => h.RecordType), Is.EqualTo(new[] { "HD", "SQ", "CO" }));
        Assert.That(result.Header[0].Fields["SO"], Is.EqualTo("coordinate"));
        Assert.That(result.Header[2].Comment, Is.EqualTo("free text"));
        Assert.That(result.References.Single(), Is.EqualTo(new SamReferenceResult("ref", 45)));
        var first = result.Records[0];
        Assert.That((first.ReadName, first.Flag, first.Position, first.MappingQuality, first.Cigar),
            Is.EqualTo(("r001", 99, 7, 30, "8M2I4M1D3M")));
        Assert.That((first.MateReferenceName, first.MatePosition, first.TemplateLength), Is.EqualTo(("=", 37, 39)));
        Assert.That(result.Records[1].Tags, Is.EqualTo(new[]
        {
            new SamTagResult("SA", "Z", "ref,9,+,5S6M,30,1;"), new SamTagResult("NM", "i", "1")
        }));

        var cut = ParsersTools.SamParse(Sam, 1);
        Assert.That((cut.Count, cut.Truncated), Is.EqualTo((1, true)));
    }

    [Test]
    public void SamWrite_Schema_ValidatesCorrectly()
    {
        var path = Path.Combine(_directory, "bad.sam");
        Assert.Throws<ArgumentException>(() => ParsersTools.SamWrite("", Sam));
        Assert.Throws<ArgumentException>(() => ParsersTools.SamWrite(path, ""));
        Assert.Throws<ArgumentException>(() => ParsersTools.SamWrite(path, "not sam\n"));
        Assert.That(File.Exists(path), Is.False);
    }

    [Test]
    public void SamWrite_Binding_RoundTripsText()
    {
        var path = Path.Combine(_directory, "out.sam");

        var result = ParsersTools.SamWrite(path, Sam);

        Assert.That((result.HeaderLinesWritten, result.RecordsWritten), Is.EqualTo((3, 2)));
        Assert.That(File.ReadAllText(path), Is.EqualTo(Sam));
    }

    [Test]
    public void PhylipParse_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.PhylipParse(""));
        Assert.Throws<ArgumentException>(() => ParsersTools.PhylipParse(" 1 4\nA         ACGT\n", "nexus"));
        Assert.Throws<ArgumentException>(() => ParsersTools.PhylipParse(" 2 4\nA         ACGT\n"));
    }

    [Test]
    public void PhylipParse_Binding_EqualsBiopython()
    {
        var result = ParsersTools.PhylipParse(" 2 12\nHuman      ACGTACGTAC\nChimp      ACGTACGAAC\n\nGT\nAT\n");

        Assert.That(result.Entries.Select(e => (e.Name, e.Sequence, e.Length)),
            Is.EqualTo(new[] { ("Human", "ACGTACGTACGT", 12), ("Chimp", "ACGTACGAACAT", 12) }));
    }

    [Test]
    public void PhylipWrite_Schema_ValidatesCorrectly()
    {
        var path = Path.Combine(_directory, "bad.phy");
        Assert.Throws<ArgumentException>(() => ParsersTools.PhylipWrite("", [new("a", "A")]));
        Assert.Throws<ArgumentException>(() => ParsersTools.PhylipWrite(path, []));
        Assert.Throws<ArgumentException>(() => ParsersTools.PhylipWrite(path, [new("a", "AC"), new("b", "A")]));
        Assert.Throws<ArgumentException>(() => ParsersTools.PhylipWrite(path, [new("a", "A")], "nexus"));
        Assert.That(File.Exists(path), Is.False);
    }

    [TestCase("interleaved", " 2 12\nHomo_sapie ACGTACGTAC GT\nPan|x      ACGTACGAAC AT\n")]
    [TestCase("sequential", " 2 12\nHomo_sapieACGTACGTACGT\nPan|x     ACGTACGAACAT\n")]
    [TestCase("relaxed", " 2 12\nHomo_sapiens_1  ACGTACGTAC GT\nPan|x           ACGTACGAAC AT\n")]
    public void PhylipWrite_Binding_EqualsBiopython(string format, string expected)
    {
        var path = Path.Combine(_directory, format + ".phy");

        var result = ParsersTools.PhylipWrite(
            path, [new("Homo_sapiens_1", "ACGTACGTACGT"), new("Pan:x", "ACGTACGAACAT")], format);

        Assert.That((result.SequencesWritten, result.AlignmentLength), Is.EqualTo((2, 12)));
        Assert.That(File.ReadAllText(path).ReplaceLineEndings("\n"), Is.EqualTo(expected));
    }

    [Test]
    public void ClustalParse_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.ClustalParse(""));
        Assert.Throws<ArgumentException>(() => ParsersTools.ClustalParse("s1 ACGT\n"));
    }

    [Test]
    public void ClustalParse_Binding_EqualsBiopython()
    {
        var result = ParsersTools.ClustalParse(
            "CLUSTAL W (1.83) multiple sequence alignment\n\ns1      ACGT-ACG 7\ns2      ACGTTACG 8\n        **** ***\n\n" +
            "s1      TT 9\ns2      T- 9\n        * \n");

        Assert.That(result.Entries.Select(e => (e.Name, e.Sequence)),
            Is.EqualTo(new[] { ("s1", "ACGT-ACGTT"), ("s2", "ACGTTACGT-") }));
    }
}
