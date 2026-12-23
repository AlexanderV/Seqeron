// PARSE-GFF-001 (B20 F31-F38): GTF 2.2 / GFF2 dialects, format detection, merge, gene models, document I/O.
// Expected values: GTF2.2 specification (mblab.wustl.edu/GTF22.html), GMOD GFF2 page, BioPerl Bio::Tools::GFF,
// gffutils 0.14, gffread 0.12.7, bedtools 2.31.1.

using System.Collections.Generic;
using System.IO;
using System.Linq;
using NUnit.Framework;
using Seqeron.Genomics.IO;
using static Seqeron.Genomics.IO.GffParser;

namespace Seqeron.Genomics.Tests.Unit.IO;

[TestFixture]
public class GffParser_GtfGff2_Tests
{
    private static string Line(string attributes, string start = "1", string end = "10", string score = ".",
        string strand = "+", string frame = ".", string type = "exon", string seqid = "c") =>
        $"{seqid}\ts\t{type}\t{start}\t{end}\t{score}\t{strand}\t{frame}\t{attributes}";

    private static GffRecord Rec(int start, int end, string type = "exon", char strand = '+', string seqid = "c",
        params (string Key, string Value)[] attributes) =>
        new(seqid, "s", type, start, end, null, strand, null, attributes.ToDictionary(a => a.Key, a => a.Value));

    #region F31 - dialect detection

    [Test]
    public void Auto_GtfWithoutVersionDirective_IsReadAsGtf()
    {
        var records = Parse("#!genome-build X\n" + Line("gene_id \"g1\"; transcript_id \"t1\";")).ToList();

        Assert.That(records, Has.Count.EqualTo(1));
        Assert.That(records[0].Attributes["gene_id"], Is.EqualTo("g1"));
        Assert.That(records[0].Attributes["transcript_id"], Is.EqualTo("t1"));
    }

    [Test]
    public void Auto_Gff2WithoutVersionDirective_IsReadAsGff2()
    {
        var records = Parse(Line("Transcript \"R119.7\" ; Note \"Zn-Finger\"")).ToList();

        Assert.That(records.Single().Attributes["Transcript"], Is.EqualTo("R119.7"));
        Assert.That(records.Single().Attributes["Note"], Is.EqualTo("Zn-Finger"));
    }

    [Test]
    public void Auto_Gff3WithoutVersionDirective_KeepsGff3Rules()
    {
        var records = Parse(Line(".") + "\n" + Line("ID=a%3Bb") + "\n" + Line("ID=x;junk")).ToList();

        Assert.That(records, Has.Count.EqualTo(2), "the bad token line is rejected by the GFF3 rules");
        Assert.That(records[1].Attributes["ID"], Is.EqualTo("a;b"));
    }

    [TestCase("##gff-version 3", GffFormat.GTF)]
    [TestCase("##gff-version 2", GffFormat.GTF)]
    public void ExplicitFormat_IsNotOverriddenByDirective(string directive, GffFormat format)
    {
        var record = Parse(directive + "\n" + Line("gene_id \"g1\"; transcript_id \"t1\";"), format).Single();

        Assert.That(record.Attributes["gene_id"], Is.EqualTo("g1"));
    }

    #endregion

    #region F32 - column 9 and column rules

    [Test]
    public void Gtf_QuotedSemicolonHashAndTrailingComment_MatchBioPerl()
    {
        var r = Parse(Line("gene_id \"g;1\"; Note \"a; b # c\"; exon_number 1; # tail \"x\""), GffFormat.GTF).Single();

        Assert.That(r.Attributes.Keys, Is.EquivalentTo(new[] { "gene_id", "Note", "exon_number" }));
        Assert.That(r.Attributes["gene_id"], Is.EqualTo("g;1"));
        Assert.That(r.Attributes["Note"], Is.EqualTo("a; b # c"));
        Assert.That(r.Attributes["exon_number"], Is.EqualTo("1"));
    }

    [Test]
    public void Gtf_RepeatedTag_KeepsEveryValue()
    {
        var r = Parse(Line("gene_id \"g\"; tag \"basic\"; tag \"CCDS\";"), GffFormat.GTF).Single();

        Assert.That(r.AttributeValues!["tag"], Is.EqualTo(new[] { "basic", "CCDS" }));
        Assert.That(r.Attributes["tag"], Is.EqualTo("basic,CCDS"));
    }

    [Test]
    public void Gff2_MultipleValuesAndBareGroup()
    {
        var records = Parse("##gff-version 2\n" + Line("Target \"Sequence:F08\" 1 100") + "\n" + Line("touch1")).ToList();

        Assert.That(records[0].AttributeValues!["Target"], Is.EqualTo(new[] { "Sequence:F08", "1", "100" }));
        Assert.That(records[1].AttributeValues!["touch1"], Is.Empty);
    }

    [Test]
    public void Gtf_PercentIsLiteral()
    {
        var r = Parse("c%41\ts%3B\texon\t1\t10\t.\t+\t.\tgene_id \"a%3Bx\";", GffFormat.GTF).Single();

        Assert.That((r.Seqid, r.Source, r.Attributes["gene_id"]), Is.EqualTo(("c%41", "s%3B", "a%3Bx")));
    }

    // GTF2.2: start <= end, numbering starts at 1, strand +/-/., frame 0/1/2 or ".";
    // gffread 0.12.7 rejects end<start, strand x / ?, frame 5 and a non-numeric score.
    [TestCase("0", "10", ".", "+", ".")]
    [TestCase("30", "20", ".", "+", ".")]
    [TestCase("1", "10", "abc", "+", ".")]
    [TestCase("1", "10", ".", "x", ".")]
    [TestCase("1", "10", ".", "?", ".")]
    [TestCase("1", "10", ".", "+", "5")]
    public void Gtf_InvalidColumns_AreRejected(string start, string end, string score, string strand, string frame)
    {
        var line = Line("gene_id \"g\"; transcript_id \"t\";", start, end, score, strand, frame);

        Assert.That(Parse(line, GffFormat.GTF), Is.Empty);
        Assert.That(Parse(line, GffFormat.GFF2), Is.Empty);
    }

    #endregion

    #region F33 - writers

    [Test]
    public void WriteGtf_MandatoryTagsFirst_RepeatedTags_NoEscaping()
    {
        var source = Parse(Line("tag \"a\"; transcript_id \"t\"; tag \"b;c\"; gene_id \"g%\";"), GffFormat.GTF).ToList();
        using var writer = new StringWriter();

        WriteToStream(writer, source, GffFormat.GTF);

        Assert.That(writer.ToString().TrimEnd(),
            Is.EqualTo("c\ts\texon\t1\t10\t.\t+\t.\tgene_id \"g%\"; transcript_id \"t\"; tag \"a\"; tag \"b;c\";"));
    }

    [Test]
    public void WriteGtf_MissingMandatoryTags_AreWrittenEmpty()
    {
        using var writer = new StringWriter();

        WriteToStream(writer, new[] { Rec(1, 10, "inter", '?') }, GffFormat.GTF);

        Assert.That(writer.ToString().TrimEnd(),
            Is.EqualTo("c\ts\tinter\t1\t10\t.\t.\t.\tgene_id \"\"; transcript_id \"\";"));
    }

    [Test]
    public void WriteGff2_HasVersionAndTagValueSyntax_AndRoundTrips()
    {
        var source = Parse("##gff-version 2\n" + Line("Target \"Sequence:F08\" 1 100 ; Note \"a;b\"")).ToList();
        using var writer = new StringWriter();

        WriteToStream(writer, source, GffFormat.GFF2);
        var text = writer.ToString();
        var back = Parse(text).Single();

        Assert.That(text, Does.StartWith("##gff-version 2"));
        Assert.That(text, Does.Contain("Target \"Sequence:F08\" \"1\" \"100\"; Note \"a;b\";"));
        Assert.That(back.AttributeValues!["Target"], Is.EqualTo(new[] { "Sequence:F08", "1", "100" }));
        Assert.That(back.Attributes["Note"], Is.EqualTo("a;b"));
    }

    [Test]
    public void WriteGtf_UnrepresentableValue_Throws()
    {
        foreach (var value in new[] { "a\"b", "a\tb", "a\nb" })
        {
            var record = Rec(1, 10, attributes: ("gene_id", value));
            Assert.Throws<System.ArgumentException>(() => WriteToStream(new StringWriter(), new[] { record }, GffFormat.GTF));
        }
    }

    [Test]
    public void WriteAuto_IsGff3WithVersionDirective()
    {
        using var writer = new StringWriter();

        WriteToStream(writer, new[] { Rec(1, 10) }, GffFormat.Auto);

        Assert.That(writer.ToString(), Does.StartWith("##gff-version 3"));
    }

    #endregion

    #region F34 - filtering and merge

    [Test]
    public void Filters_SeqidIsCaseSensitive_InvertedRegionThrows()
    {
        var records = new[] { Rec(1, 10, seqid: "chr1"), Rec(1, 10, seqid: "Chr1") };

        Assert.That(FilterBySeqid(records, "chr1").Single().Seqid, Is.EqualTo("chr1"));
        Assert.That(FilterByRegion(records, "Chr1", 5, 5).Single().Seqid, Is.EqualTo("Chr1"));
        Assert.Throws<System.ArgumentException>(() => FilterByRegion(records, "chr1", 9, 5).ToList());
    }

    // bedtools 2.31.1 merge on the same intervals: default -> 1-30, 41-50; -s -> + 1-10, - 8-30, + 41-50;
    // -d 10 -> 1-50; -d -5 -> 1-10, 8-30, 41-50.
    [Test]
    public void Merge_MatchesBedtools()
    {
        var records = new[]
        {
            Rec(1, 10, "exon", '+', "c", ("ID", "a"), ("Parent", "t")),
            Rec(8, 30, "exon", '-', "c", ("ID", "b"), ("Parent", "t")),
            Rec(41, 50, "CDS")
        };
        static (int, int, char)[] Spans(IEnumerable<GffRecord> r) => r.Select(x => (x.Start, x.End, x.Strand)).ToArray();

        var merged = MergeOverlapping(records).ToList();

        Assert.That(Spans(merged), Is.EqualTo(new[] { (1, 30, '.'), (41, 50, '+') }));
        Assert.That(merged[0].Attributes.Keys, Is.EqualTo(new[] { "Parent" }), "only shared attributes survive");
        Assert.That(merged[0].Type, Is.EqualTo("exon"));
        Assert.That(merged[1], Is.EqualTo(records[2]), "a feature merged with nothing is unchanged");
        Assert.That(Spans(MergeOverlapping(records, 0, strandSpecific: true)),
            Is.EqualTo(new[] { (1, 10, '+'), (8, 30, '-'), (41, 50, '+') }));
        Assert.That(Spans(MergeOverlapping(records, 10)), Is.EqualTo(new[] { (1, 50, '.') }));
        Assert.That(MergeOverlapping(records, -5).Count(), Is.EqualTo(3));
    }

    [Test]
    public void ExtractSequence_KeepsCaseAndIupac_AndWrapsCircular()
    {
        // bedtools getfasta -s on "acgTNRacgt" [0,6) '-' -> "YNAcgt".
        Assert.That(ExtractSequence(Rec(1, 6, strand: '-'), "acgTNRacgt"), Is.EqualTo("YNAcgt"));
        Assert.That(ExtractSequence(Rec(9, 12), "ACGTACGTAA", circular: true), Is.EqualTo("AAAC"));
        Assert.That(ExtractSequence(Rec(9, 12), "ACGTACGTAA"), Is.EqualTo("AA"));
    }

    #endregion

    #region F35 - gene models

    // gffutils 0.14 create_db on the same lines infers gene 100-600, t1 100-400, t2 500-600.
    [Test]
    public void GeneModels_Gtf_InfersGeneAndTranscripts()
    {
        const string ids1 = "gene_id \"g1\"; transcript_id \"t1\";";
        var gtf = string.Join('\n',
            Line(ids1, "100", "200"), Line(ids1, "150", "200", frame: "0", type: "CDS"), Line(ids1, "300", "400"),
            Line("gene_id \"g1\"; transcript_id \"t2\";", "500", "600"));

        var model = BuildGeneModels(Parse(gtf)).Single();

        Assert.That((model.Gene.Type, model.Gene.Start, model.Gene.End), Is.EqualTo(("gene", 100, 600)));
        Assert.That(model.Transcripts.Select(t => (t.Attributes["transcript_id"], t.Start, t.End)),
            Is.EqualTo(new[] { ("t1", 100, 400), ("t2", 500, 600) }));
        Assert.That(model.Exons, Has.Count.EqualTo(3));
        Assert.That(model.CDS, Has.Count.EqualTo(1));
    }

    [Test]
    public void GeneModels_Gff3_AnyTranscriptType_NestedAndNcRnaGene()
    {
        const string gff = """
            ##gff-version 3
            c	s	ncRNA_gene	1	100	.	+	.	ID=g
            c	s	tRNA	1	50	.	+	.	ID=t;Parent=g
            c	s	exon	1	50	.	+	.	ID=e1;Parent=t
            c	s	primary_transcript	1	100	.	+	.	ID=p;Parent=g
            c	s	miRNA	60	80	.	+	.	ID=m;Parent=p
            c	s	exon	60	80	.	+	.	ID=e2;Parent=m
            c	s	gene	200	300	.	+	.	ID=G
            c	s	gene	200	300	.	+	.	ID=g2
            """;

        var models = BuildGeneModels(Parse(gff)).ToList();

        Assert.That(models.Select(m => m.Gene.Attributes["ID"]), Is.EqualTo(new[] { "g", "G", "g2" }), "IDs are case-sensitive");
        Assert.That(models[0].Transcripts.Select(t => t.Type), Is.EqualTo(new[] { "tRNA", "primary_transcript" }));
        Assert.That(models[0].Exons.Select(e => e.Attributes["ID"]), Is.EqualTo(new[] { "e1", "e2" }));
        Assert.That(models[1].Exons, Is.Empty);
    }

    [Test]
    public void GeneModels_DiscontinuousGeneId_IsOneModel_AndParentCycleTerminates()
    {
        var records = new[]
        {
            Rec(1, 10, "gene", attributes: ("ID", "g")),
            Rec(20, 30, "gene", attributes: ("ID", "g")),
            Rec(1, 10, "mRNA", '+', "c", ("ID", "a"), ("Parent", "g,b")),
            Rec(1, 10, "mRNA", '+', "c", ("ID", "b"), ("Parent", "a"))
        };

        var model = BuildGeneModels(records).Single();

        Assert.That(model.Transcripts, Has.Count.EqualTo(1));
    }

    #endregion

    #region F36 - directives and ##FASTA

    [Test]
    public void Document_ParsesDirectivesAndFasta_AndRoundTrips()
    {
        const string gff = "##gff-version 3.1.26\n##sequence-region ctg%20x 1 1497228\n##species s\n" +
                           "ctg%20x\ts\tgene\t1\t8\t.\t+\t.\tID=g\n###\n##FASTA\n>ctg%20x\nACGTN\nryacg\n";

        var document = ParseDocument(gff);
        using var writer = new StringWriter();
        WriteDocument(writer, document);
        var back = ParseDocument(writer.ToString());

        foreach (var d in new[] { document, back })
        {
            Assert.That(d.Version, Is.EqualTo("3.1.26"));
            Assert.That(d.SequenceRegions, Is.EqualTo(new[] { new SequenceRegion("ctg x", 1, 1497228) }));
            Assert.That(d.Directives, Is.EqualTo(new[] { "##species s" }));
            Assert.That(d.Records.Single().Attributes["ID"], Is.EqualTo("g"));
            Assert.That(d.Sequences.Single().Sequence, Is.EqualTo("ACGTNRYACG"));
        }
    }

    [Test]
    public void Document_ImpliedFasta_AndAlphabet()
    {
        var document = ParseDocument("##gff-version 3\n>p\nMKV*\n", alphabet: SequenceAlphabet.Protein);

        Assert.That(document.Records, Is.Empty);
        Assert.That(document.Sequences.Single().Sequence, Is.EqualTo("MKV*"));
    }

    #endregion

    #region F37 - SequenceIO delegates to GffParser

    [Test]
    public void SequenceIO_Gff_UsesCanonicalParserAndWriter()
    {
        var entry = SequenceIO.ParseGffString(Line("gene_id \"g;1\"; transcript_id \"t\";")).Single();
        var gff3 = SequenceIO.ToGff(new[] { entry });

        Assert.That(entry.Attributes["gene_id"], Is.EqualTo("g;1"));
        Assert.That(gff3, Does.Contain("gene_id=g%3B1;transcript_id=t"));
        Assert.That(SequenceIO.ToGff(new[] { entry }, gff3: false),
            Does.Contain("gene_id \"g;1\"; transcript_id \"t\";"));
        Assert.That(SequenceIO.ParseGffString(Line("ID=x", "30", "20")), Is.Empty);
    }

    #endregion
}
