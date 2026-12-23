using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// Audit A2-10 (GFF3 <c>Gap</c> on coordinates) and A2-11 (directive positions, GTF/GFF2 document writing).
/// Expected coordinates are the worked examples of the GFF3 specification v1.26, "The Gap attribute"; GTF 2.2
/// allows <c>#</c> comments anywhere; <c>##DNA … ##end-DNA</c> is the sequence block of the Sanger GFF2 specification.
/// </summary>
[TestFixture]
[Category("IO")]
public class GffParser_GapBlocks_Directives_Tests
{
    private static IReadOnlyList<GffParser.GapBlock> Blocks(string line) =>
        GffParser.GetGapBlocks(GffParser.ParseGff3(new[] { line }).Single())!;

    private static string Text(IEnumerable<GffParser.GapBlock> blocks) => string.Join(" ", blocks.Select(b =>
        $"{b.Code}{b.Length}:{b.ReferenceStart}-{b.ReferenceEnd}/{b.TargetStart}-{b.TargetEnd}"));

    [Test]
    public void GetGapBlocks_SpecEstExample()
    {
        var blocks = Blocks("chr3\t.\tMatch\t1\t23\t.\t.\t.\tID=Match2;Target=EST23 1 21;Gap=M8 D3 M6 I1 M6");

        Assert.That(Text(blocks), Is.EqualTo("M8:1-8/1-8 D3:9-11/- M6:12-17/9-14 I1:-/15-15 M6:18-23/16-21"));
    }

    [TestCase(129, "M3 I1 M2 D1 M4",
        "M3:100-108/1-3 I1:-/4-4 M2:109-114/5-6 D1:115-117/- M4:118-129/7-10", TestName = "Protein")]
    [TestCase(127, "M3 I1 M2 F1 M4",
        "M3:100-108/1-3 I1:-/4-4 M2:109-114/5-6 F1:115-115/- M4:116-127/7-10", TestName = "ForwardFrameshift")]
    [TestCase(125, "M3 I1 M2 R1 M4",
        "M3:100-108/1-3 I1:-/4-4 M2:109-114/5-6 R1:114-114/- M4:114-125/7-10", TestName = "ReverseFrameshift")]
    public void GetGapBlocks_SpecProteinExamples(int end, string gap, string expected)
    {
        var blocks = Blocks($"ctg123\t.\tnucleotide_to_protein_match\t100\t{end}\t.\t+\t.\tID=m;Target=p101 1 10;Gap={gap}");

        Assert.That(Text(blocks), Is.EqualTo(expected));
    }

    [Test]
    public void GetGapBlocks_MinusStrandReadsGapLeftToRightAndTargetBackwards()
    {
        var blocks = Blocks("ctg123\t.\tcDNA_match\t7000\t9000\t.\t-\t.\tID=m;Target=mjm1123.3 1 502;Gap=M101 D1499 M401");

        Assert.That(Text(blocks), Is.EqualTo("M101:7000-7100/402-502 D1499:7101-8599/- M401:8600-9000/1-401"));
    }

    [Test]
    public void GetGapBlocks_WithoutGap_IsNull() =>
        Assert.That(GffParser.GetGapBlocks(
            GffParser.ParseGff3(new[] { "c\t.\tmatch\t1\t5\t.\t+\t.\tID=m" }).Single()), Is.Null);

    // Audit A3-6: totals match the feature and the Target, but a frameshift block leaves 1..2147483647.
    [TestCase(1, 10, "R100 F100 M10", TestName = "StepsBeforePosition1")]
    [TestCase(2147483638, 2147483647, "F100 R100 M10", TestName = "PassesInt32Max")]
    [TestCase(1, 10, "F2147483647 F2147483647 R2147483647 R2147483647 M10", TestName = "Int32Overflow")]
    public void GetGapBlocks_BlockOutsideCoordinates_IsNull(int start, int end, string gap)
    {
        var record = GffParser.ParseGff3(new[]
            { $"c\t.\tmatch\t{start}\t{end}\t.\t+\t.\tID=m;Target=t 1 10;Gap={gap}" }).Single();

        Assert.That(GffParser.GetGapResidueWidth(record), Is.EqualTo(1));
        Assert.That(GffParser.GetGapBlocks(record), Is.Null);
        Assert.That(() => GffParser.MapGap(GffParser.GetGap(record)!, start, 1),
            NUnit.Framework.Throws.TypeOf<OverflowException>());
    }

    private const string Gff3 =
        "##gff-version 3\n" +
        "##sequence-region c 1 100\n" +
        "c\t.\tgene\t1\t9\t.\t+\t.\tID=g\n" +
        "# between\n" +
        "##species x\n" +
        "c\t.\tgene\t20\t29\t.\t+\t.\tID=h\n" +
        "##sequence-region d 1 50\n";

    private static string Write(GffParser.GffDocument document, GffParser.GffFormat format)
    {
        var writer = new StringWriter { NewLine = "\n" };
        GffParser.WriteDocument(writer, document, format);
        return writer.ToString();
    }

    [Test]
    public void WriteDocument_Gff3_KeepsDirectivePositions()
    {
        var document = GffParser.ParseDocument(Gff3);

        Assert.That(Write(document, GffParser.GffFormat.GFF3), Is.EqualTo(Gff3));
    }

    [Test]
    public void WriteDocument_DirectiveRemovedFromTheDocument_IsNotWritten()
    {
        var document = GffParser.ParseDocument(Gff3) with { Directives = Array.Empty<string>() };

        Assert.That(Write(document, GffParser.GffFormat.GFF3), Is.EqualTo(Gff3.Replace("##species x\n", "")));
    }

    [Test]
    public void WriteDocument_Gtf_KeepsCommentsAndWritesNoVersionLine()
    {
        const string gtf = "#!genome-build b\nc\ts\texon\t1\t9\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\";\n# tail\n";
        var document = GffParser.ParseDocument(gtf, GffParser.GffFormat.GTF);

        Assert.That(Write(document, GffParser.GffFormat.GTF), Is.EqualTo(gtf));
    }

    [Test]
    public void WriteDocument_Gtf_WithSequences_Throws()
    {
        var document = GffParser.ParseDocument("##gff-version 3\n##FASTA\n>c\nACGT\n");

        Assert.Throws<ArgumentException>(() => Write(document, GffParser.GffFormat.GTF));
    }

    [Test]
    public void Gff2SequenceBlocks_AreReadAndWrittenBack()
    {
        const string gff2 =
            "##gff-version 2\n##DNA c\n##ACGTACGT\n##end-DNA\nc\ts\texon\t1\t4\t.\t+\t.\tSequence \"x\"\n";
        var document = GffParser.ParseDocument(gff2);

        Assert.That(document.Sequences.Single().Id, Is.EqualTo("c"));
        Assert.That(document.Sequences.Single().Sequence.ToString(), Does.Contain("ACGTACGT"));
        var again = GffParser.ParseDocument(Write(document, GffParser.GffFormat.GFF2));
        Assert.That(again.Sequences.Single().Sequence.ToString(), Is.EqualTo(document.Sequences.Single().Sequence.ToString()));
        Assert.That(again.Records, Has.Count.EqualTo(1));
    }
}
