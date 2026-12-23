using NUnit.Framework;
using Seqeron.Mcp.Parsers.Tools;

namespace Seqeron.Mcp.Parsers.Tests;

// B20 audit R1-WP5: gff_document, gff_convert, contig_assemble, vcf_validate, fastq_position_quality,
// fastq_combine_overlap and the Target/Gap, infoValues output fields.
[TestFixture]
public class DocumentAndUtilityToolTests
{
    private const string Document =
        "##gff-version 3\n##sequence-region c 1 20\n# note\n" +
        "c\ts\tgene\t1\t12\t.\t+\t.\tID=g\nc\ts\tmRNA\t1\t12\t.\t+\t.\tID=t;Parent=g\n" +
        "c\ts\texon\t1\t12\t.\t+\t.\tParent=t\n###\n##FASTA\n>c\nACGTACGTACGTACGTACGT\n";

    [Test]
    public void GffDocument_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.GffDocumentParse(""));
        Assert.Throws<ArgumentException>(() => ParsersTools.GffDocumentParse(Document, "xyz"));
        Assert.Throws<ArgumentException>(() => ParsersTools.GffDocumentParse(Document, "auto", "xyz"));
    }

    [Test]
    public void GffDocument_Binding_ReturnsDirectivesCommentsAndSequences()
    {
        var result = ParsersTools.GffDocumentParse(Document);

        Assert.That(result.Version, Is.EqualTo("3"));
        Assert.That(result.SequenceRegions.Single().End, Is.EqualTo(20));
        Assert.That(result.Count, Is.EqualTo(3));
        Assert.That(result.Comments.Select(c => (c.RecordIndex, c.Text)), Is.EqualTo(new[] { (0, "# note"), (3, "###") }));
        Assert.That(result.Sequences.Single().Sequence, Is.EqualTo("ACGTACGTACGTACGTACGT"));
    }

    [Test]
    public void GffConvert_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.GffConvert("", "gtf"));
        Assert.Throws<ArgumentException>(() => ParsersTools.GffConvert(Document, "auto"));
        Assert.Throws<ArgumentException>(() => ParsersTools.GffConvert(Document, "bed"));
    }

    [Test]
    public void GffConvert_Binding_GtfDerivesIdentifiers_Gff3KeepsDocument()
    {
        var gtf = ParsersTools.GffConvert(Document, "gtf");
        Assert.That(gtf.LinesWritten, Is.EqualTo(3));
        Assert.That(gtf.Content.Split('\n')[2],
            Is.EqualTo("c\ts\texon\t1\t12\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\"; Parent \"t\";"));

        var gff3 = ParsersTools.GffConvert(Document, "gff3");
        Assert.That(gff3.Content, Is.EqualTo(Document));
        Assert.That(gff3.LinesWritten, Is.EqualTo(3));
    }

    [Test]
    public void GffParse_Binding_ReturnsTargetAndGap()
    {
        var record = ParsersTools.GffParse("c\t.\tmatch\t1\t23\t.\t.\t.\tTarget=EST23 1 21;Gap=M8 D3 M6 I1 M6").Records.Single();

        Assert.That(record.Target, Is.EqualTo(new Seqeron.Mcp.Parsers.Tools.GffTargetResult("EST23", 1, 21, null)));
        Assert.That(record.Gap!.Select(o => o.Code + o.Length), Is.EqualTo(new[] { "M8", "D3", "M6", "I1", "M6" }));
    }

    private const string Con =
        "LOCUS       CON1                      12 bp    DNA     linear   CON 01-JAN-2000\n" +
        "ACCESSION   CON1\nCONTIG      join(AB1.1:1..4,gap(2),complement(AB2.1:1..6))\n//\n";

    [Test]
    public void ContigAssemble_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.ContigAssemble("", ">a\nA\n"));
        Assert.Throws<ArgumentException>(() => ParsersTools.ContigAssemble(Con, ""));
        Assert.Throws<ArgumentException>(() => ParsersTools.ContigAssemble(Con, ">AB1.1\nACGT\n")); // AB2.1 missing
        Assert.Throws<ArgumentException>(() => ParsersTools.ContigAssemble(Con, ">AB1.1\nACGT\n>AB1.1\nACGT\n"));
        Assert.Throws<ArgumentException>(() => ParsersTools.ContigAssemble(Con, ">a\nA\n", "fasta"));
        Assert.Throws<ArgumentException>(() => ParsersTools.ContigAssemble("LOCUS       X 4 bp DNA\n//\n", ">a\nA\n"));
    }

    [Test]
    public void ContigAssemble_Binding_JoinsSpansGapsAndComplements()
    {
        var result = ParsersTools.ContigAssemble(Con, ">AB1.1\nAACCGG\n>AB2.1\nAAACGT\n");

        Assert.That(result.Records.Single().Sequence, Is.EqualTo("AACCNNACGTTT"));
        Assert.That(result.Records.Single().Length, Is.EqualTo(12));
        Assert.That(result.Records.Single().Diagnostics, Is.Empty);
    }

    [Test]
    public void ContigAssemble_GapsLongerThanAString_ThrowsArgumentException()
    {
        string content = Con.Replace("gap(2)", "gap(2000000000),gap(2000000000)");

        Assert.That(() => ParsersTools.ContigAssemble(content, ">AB1.1\nAACCGG\n>AB2.1\nAAACGT\n"),
            Throws.ArgumentException.With.Message.Contains("1073741791"));
    }

    private const string Vcf =
        "##fileformat=VCFv4.3\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"f\">\n" +
        "##INFO=<ID=NOTE,Number=.,Type=String,Description=\"n\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nc\t5\t.\tA\tG\t.\tPASS\tAF=0.5,0.1;NOTE=a%3Bb,.\n";

    [Test]
    public void VcfValidate_Schema_ValidatesCorrectly() =>
        Assert.Throws<ArgumentException>(() => ParsersTools.VcfValidate(""));

    [Test]
    public void VcfValidate_Binding_ReportsNumberViolation()
    {
        var result = ParsersTools.VcfValidate(Vcf);

        Assert.That(result.Valid, Is.False);
        Assert.That(result.Diagnostics.Single().Kind, Is.EqualTo("ValueCount"));
        Assert.That(result.Diagnostics.Single().Line, Is.EqualTo(5));
        Assert.That(result.Diagnostics.Single().Field, Is.EqualTo("AF"));
    }

    [Test]
    public void VcfParse_DecodeValues_ReturnsDecodedLists()
    {
        Assert.That(ParsersTools.VcfParse(Vcf).Records.Single().InfoValues, Is.Null);

        var record = ParsersTools.VcfParse(Vcf, decodeValues: true).Records.Single();

        Assert.That(record.InfoValues!["NOTE"], Is.EqualTo(new[] { "a;b", null }));
        Assert.That(record.Info["NOTE"], Is.EqualTo("a%3Bb,."));
    }

    [Test]
    public void FastqPositionQuality_Schema_ValidatesCorrectly() =>
        Assert.Throws<ArgumentException>(() => ParsersTools.FastqPositionQuality(""));

    [Test]
    public void FastqPositionQuality_Binding_PerPositionStatistics()
    {
        // Phred: read 1 = 40,40; read 2 = 20.
        var result = ParsersTools.FastqPositionQuality("@a\nAC\n+\nII\n@b\nA\n+\n5\n", "phred33");

        Assert.That(result.ReadCount, Is.EqualTo(2));
        Assert.That(result.Positions.Select(p => (p.Position, p.Count, p.Mean)), Is.EqualTo(new[] { (1, 2, 30.0), (2, 1, 40.0) }));
        Assert.That(result.Positions[0].Median, Is.EqualTo(20)); // FastQC: rank floor(N*P/100)
    }

    [Test]
    public void FastqCombineOverlap_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.FastqCombineOverlap("", "", "", ""));
        Assert.Throws<ArgumentException>(() => ParsersTools.FastqCombineOverlap("AC", "II", "A", "I"));
    }

    [Test]
    public void FastqCombineOverlap_Binding_FlashRule()
    {
        // Q40/Q20 mismatch keeps the Q40 base at |40-20| = 20; a match keeps the higher quality.
        var result = ParsersTools.FastqCombineOverlap("AC", "5I", "AG", "I5");

        Assert.That(result.Sequence, Is.EqualTo("AC"));
        Assert.That(result.Quality, Is.EqualTo("I5"));
    }
}
