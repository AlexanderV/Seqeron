// PARSE-GFF-001 (B20 audit R1-WP5, F91-F93): GTF identifiers from the GFF3 ID/Parent hierarchy, Target / Gap,
// comment and ### preservation.
// Expected values: gffread 0.12.7 (gffread -T), GTF2.2, Sequence Ontology GFF3 v1.26 ("The Gap Attribute",
// "Alignments", "Other Syntax"), genometools gt gff3validator 1.6.

using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text.RegularExpressions;
using NUnit.Framework;
using Seqeron.Genomics.IO;
using static Seqeron.Genomics.IO.GffParser;

namespace Seqeron.Genomics.Tests.Unit.IO;

[TestFixture]
public class GffParser_GtfHierarchy_Alignment_Tests
{
    private static string Gff(params (string Type, int Start, int End, string Attributes)[] lines) =>
        "##gff-version 3\n" + string.Concat(lines.Select(l =>
            $"c1\tx\t{l.Type}\t{l.Start}\t{l.End}\t.\t+\t.\t{l.Attributes}\n"));

    // "type start gene_id transcript_id gene_name" of every written GTF line ("-" = attribute absent).
    private static List<string> Gtf(string gff)
    {
        using var writer = new StringWriter();
        WriteToStream(writer, Parse(gff), GffFormat.GTF);
        return writer.ToString().Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(line =>
        {
            var f = line.TrimEnd('\r').Split('\t');
            string Get(string tag) =>
                Regex.Match(f[8], $"(?:^| ){tag} \"([^\"]*)\";") is { Success: true } m ? m.Groups[1].Value : "-";
            return $"{f[2]} {f[3]} {Get("gene_id")} {Get("transcript_id")} {Get("gene_name")}";
        }).ToList();
    }

    [Test]
    public void WriteGtf_Gff3Hierarchy_DerivesIdentifiersAsGffread()
    {
        var lines = Gtf(Gff(
            ("gene", 1, 1000, "ID=g1;gene_name=ABC"),
            ("mRNA", 1, 900, "ID=t1;Parent=g1"),
            ("mRNA", 100, 1000, "ID=t2;Parent=g1"),
            ("exon", 1, 200, "ID=e1;Parent=t1,t2"),
            ("CDS", 50, 200, "ID=cds1;Parent=t1")));

        Assert.That(lines, Is.EqualTo(new[]
        {
            "gene 1 g1 - ABC",
            "mRNA 1 g1 t1 ABC",
            "mRNA 100 g1 t2 ABC",
            "exon 1 g1 t1 ABC",   // one line per parent transcript
            "exon 1 g1 t2 ABC",
            "CDS 50 g1 t1 ABC"
        }));
    }

    [Test]
    public void WriteGtf_OrphansMissingParentsAndGeneParts_FollowGffread()
    {
        var lines = Gtf(Gff(
            ("gene", 2000, 3000, "ID=g2"),
            ("exon", 2000, 2100, "Parent=g2"),
            ("mRNA", 4000, 5000, "ID=orph"),
            ("exon", 4000, 4100, "Parent=orph"),
            ("exon", 6000, 6100, "Parent=missing"),
            ("CDS", 7000, 7100, "ID=lonecds"),
            ("mRNA", 8000, 8100, "ID=t9;Parent=nogene;geneID=GG"),
            ("exon", 8000, 8100, "Parent=t9;gene_id=OTHER")));

        Assert.That(lines, Is.EqualTo(new[]
        {
            "gene 2000 g2 - -",
            "exon 2000 g2 g2 -",
            "mRNA 4000 orph orph -",
            "exon 4000 orph orph -",
            "exon 6000 missing missing -",
            "CDS 7000 lonecds lonecds -",
            "mRNA 8000 GG t9 -",
            "exon 8000 GG t9 -"
        }));
    }

    [Test]
    public void WriteGtf_EnsemblStyleIds_UseIdAndKeepReplacedValues()
    {
        using var writer = new StringWriter();
        WriteToStream(writer, Parse(Gff(
            ("gene", 1, 9, "ID=gene:ENSG1;gene_id=ENSG1"),
            ("mRNA", 1, 9, "ID=transcript:ENST1;Parent=gene:ENSG1;transcript_id=ENST1"))), GffFormat.GTF);

        var mrna = writer.ToString().Split('\n')[1];
        Assert.That(mrna, Does.Contain(
            "gene_id \"gene:ENSG1\"; transcript_id \"transcript:ENST1\";"));
        Assert.That(mrna, Does.Contain("transcriptID \"ENST1\";"));
    }

    [Test]
    public void WriteGtf_NestedTranscript_UsesGeneLevelAncestor_AndRecordsOutsideAnyHierarchyStayEmpty()
    {
        var lines = Gtf(Gff(
            ("region", 1, 10000, "ID=c1"),
            ("gene", 2000, 2500, "ID=g2"),
            ("primary_transcript", 2000, 2500, "ID=pt;Parent=g2"),
            ("miRNA", 2100, 2120, "ID=mi;Parent=pt"),
            ("exon", 2100, 2120, "Parent=mi")));

        // gffread 0.12.7 writes gene_id "pt" (the direct Parent); GTF2.2 gene_id identifies the gene locus.
        Assert.That(lines, Is.EqualTo(new[]
        {
            "region 1   -",
            "gene 2000 g2 - -",
            "primary_transcript 2000 g2 pt -",
            "miRNA 2100 g2 mi -",
            "exon 2100 g2 mi -"
        }));
    }

    [Test]
    public void WriteGtf_OutputReadsBackIdentically()
    {
        using var first = new StringWriter();
        WriteToStream(first, Parse(Gff(
            ("gene", 1, 100, "ID=g"), ("mRNA", 1, 100, "ID=t;Parent=g"), ("exon", 1, 100, "Parent=t"))), GffFormat.GTF);

        using var second = new StringWriter();
        WriteToStream(second, Parse(first.ToString()), GffFormat.GTF);

        Assert.That(second.ToString(), Is.EqualTo(first.ToString()));
    }

    // GFF3 v1.26 examples.
    [TestCase("EST23 1 21", "EST23", 1, 21, null)]
    [TestCase("EST_B 1 500 -", "EST_B", 1, 500, '-')]
    [TestCase("Y 500  1000 +", "Y", 500, 1000, '+')]
    [TestCase("my seq 5 9 +", "my seq", 5, 9, '+')] // "my%20seq" after decoding
    public void TryParseTarget_SpecForms(string value, string id, int start, int end, char? strand)
    {
        Assert.That(TryParseTarget(value, out var target), Is.True);
        Assert.That(target, Is.EqualTo(new GffTarget(id, start, end, strand)));
    }

    // gt gff3validator rejects the first two; the strand is "+" or "-" (spec), the coordinates 1-based.
    [TestCase("E 1")]
    [TestCase("E 5 1")]
    [TestCase("E 1 2 ?")]
    [TestCase("E 0 2")]
    [TestCase("1 2")]
    [TestCase("")]
    public void TryParseTarget_Malformed(string value) => Assert.That(TryParseTarget(value, out _), Is.False);

    [Test]
    public void GetTarget_DecodesEscapedSpaces()
    {
        var record = Parse(Gff(("match", 1, 9, "Target=my%20seq 1 9"))).Single();

        Assert.That(GetTarget(record)!.Value.TargetId, Is.EqualTo("my seq"));
    }

    // The five alignment examples of the specification: operations, reference and target spans.
    [TestCase(1, 23, "EST23 1 21", "M8 D3 M6 I1 M6", 1)]
    [TestCase(1050, 9000, "cdna0123 12 2964", "M451 D3499 M501 D1499 M2001", 1)]
    [TestCase(100, 129, "p101 1 10", "M3 I1 M2 D1 M4", 3)]
    [TestCase(1200, 3200, "mjm1123.5 5 506", "M301 D1499 M201", 1)]
    [TestCase(100, 127, "p101 1 10", "M3 I1 M2 F1 M4", 3)] // 9 codons + 1 nt
    [TestCase(100, 125, "p101 1 10", "M3 I1 M2 R1 M4", 3)] // 9 codons - 1 nt
    public void Gap_SpecExamples_MatchFeatureAndTargetLengths(int start, int end, string target, string gap, int width)
    {
        var record = Parse(Gff(("match", start, end, $"Target={target};Gap={gap}"))).Single();

        Assert.That(GetGapResidueWidth(record), Is.EqualTo(width));
        var operations = GetGap(record)!;
        Assert.That(string.Join(' ', operations.Select(o => $"{o.Code}{o.Length}")), Is.EqualTo(gap));
        Assert.That(GetGapSpan(operations, width), Is.EqualTo(((long)end - start + 1, (long)GetTarget(record)!.Value.Length)));
    }

    [TestCase("M8D3")]
    [TestCase("X3")]
    [TestCase("M0")]
    [TestCase("M")]
    [TestCase("")]
    public void TryParseGap_Malformed(string value) => Assert.That(TryParseGap(value, out _), Is.False);

    [Test]
    public void Gap_InconsistentWithCoordinates_HasNoResidueWidth()
    {
        var record = Parse(Gff(("match", 1, 24, "Target=EST23 1 21;Gap=M8 D3 M6 I1 M6"))).Single();

        Assert.That(GetGapResidueWidth(record), Is.Null);
        Assert.That(GetGap(record), Has.Count.EqualTo(5));
    }

    [Test]
    public void Document_KeepsCommentsAndResolutionDirectivesInPlace()
    {
        const string text = "##gff-version 3\n# head\n#!genome-build X\n" +
                            "c\ts\tgene\t1\t8\t.\t+\t.\tID=a\n###\n# between\n" +
                            "c\ts\tgene\t9\t12\t.\t+\t.\tID=b\n###\n# tail\n##FASTA\n>c\nACGTACGTACGT\n";

        var document = ParseDocument(text);

        Assert.That(document.Comments, Is.EqualTo(new[]
        {
            new GffDocumentLine(0, "# head"), new GffDocumentLine(0, "#!genome-build X"),
            new GffDocumentLine(1, "###"), new GffDocumentLine(1, "# between"),
            new GffDocumentLine(2, "###"), new GffDocumentLine(2, "# tail")
        }));
        using var writer = new StringWriter { NewLine = "\n" };
        WriteDocument(writer, document);
        Assert.That(writer.ToString().Replace("\r", ""), Is.EqualTo(text));
    }

    [Test]
    public void Document_CommentsOfRemovedRecordsFollowTheLastRecord_AndBadLinesAreRejected()
    {
        var document = ParseDocument("c\ts\tgene\t1\t8\t.\t+\t.\tID=a\n###\nbad line\nc\ts\tgene\t9\t12\t.\t+\t.\tID=b\n###\n");
        Assert.That(document.Comments.Select(c => c.RecordIndex), Is.EqualTo(new[] { 1, 2 }));

        using var writer = new StringWriter { NewLine = "\n" };
        WriteDocument(writer, document with { Records = document.Records.Take(0).ToList() });
        Assert.That(writer.ToString(), Is.EqualTo("##gff-version 3\n###\n###\n"));

        var bad = document with { Comments = new[] { new GffDocumentLine(0, "c\ts") } };
        Assert.Throws<ArgumentException>(() => WriteDocument(new StringWriter(), bad));
    }
}
