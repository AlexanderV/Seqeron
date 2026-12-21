using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class PredictGenesTests
{
    // Mirrors GenomeAnnotator_Gene_Tests.CreateMinimalOrf: ATG + (aa-1)*3 A's + TAA.
    private static string CreateMinimalOrf(int aminoAcidCount = 100)
        => "ATG" + new string('A', (aminoAcidCount - 1) * 3) + "TAA";

    [Test]
    public void PredictGenes_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.PredictGenes(CreateMinimalOrf(100), minOrfLength: 50));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictGenes(""));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictGenes(null!));
    }

    [Test]
    public void PredictGenes_AllGenesHaveCdsTypeAndProduct()
    {
        // Mirrors PredictGenes_AllGenesHaveCdsType.
        var result = AnnotationTools.PredictGenes(CreateMinimalOrf(100), minOrfLength: 50);

        Assert.That(result.Genes, Is.Not.Empty);
        Assert.Multiple(() =>
        {
            Assert.That(result.Genes.All(g => g.Type == "CDS"), Is.True);
            Assert.That(result.Genes.All(g => g.Product == "hypothetical protein"), Is.True);
            Assert.That(result.Genes.All(g => g.Strand == '+' || g.Strand == '-'), Is.True);
        });
    }

    [Test]
    public void PredictGenes_AssignsSequentialGeneIds()
    {
        // Mirrors PredictGenes_AssignsSequentialGeneIds: two ORFs -> test_0001, test_0002, ...
        string sequence = CreateMinimalOrf(100) + new string('C', 20) + CreateMinimalOrf(100);

        var result = AnnotationTools.PredictGenes(sequence, minOrfLength: 50, prefix: "test");

        Assert.That(result.Genes.Count, Is.GreaterThanOrEqualTo(2));
        for (int i = 0; i < result.Genes.Count; i++)
            Assert.That(result.Genes[i].GeneId, Is.EqualTo($"test_{(i + 1):D4}"));
    }

    [Test]
    public void PredictGenes_ForwardOrf_HasFrameAndTranslationAttributes()
    {
        var result = AnnotationTools.PredictGenes(CreateMinimalOrf(100), minOrfLength: 50);

        var forward = result.Genes.First(g => g.Strand == '+');
        Assert.Multiple(() =>
        {
            Assert.That(forward.Start, Is.EqualTo(0));
            Assert.That(forward.End, Is.EqualTo(303)); // ATG + 297 A + TAA = 303 nt
            Assert.That(forward.Attributes["translation"], Does.StartWith("M"));
            Assert.That(forward.Attributes["translation"], Does.EndWith("*"));
        });
    }

    [Test]
    public void PredictGenes_StartSelection_DefaultEqualsLongestOrf()
    {
        var def = AnnotationTools.PredictGenes(CreateMinimalOrf(100), minOrfLength: 50);
        var explicitMode = AnnotationTools.PredictGenes(CreateMinimalOrf(100), minOrfLength: 50, startSelection: "LongestOrf");

        Assert.That(explicitMode.Genes.Select(g => (g.Start, g.End, g.Strand)), Is.EqualTo(def.Genes.Select(g => (g.Start, g.End, g.Strand))));
    }

    [Test]
    public void PredictGenes_StartSelection_InvalidOrTooShortForProdigal_Throws()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictGenes(CreateMinimalOrf(100), startSelection: "Bogus"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictGenes(CreateMinimalOrf(100), startSelection: "7"));
        // Prodigal modes train on the input: < 20000 nt cannot be trained on.
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictGenes(CreateMinimalOrf(100), minOrfLength: 50, startSelection: "ProdigalScore"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictGenes(CreateMinimalOrf(100), minOrfLength: 50, startSelection: "ProdigalDynamicProgramming"));
    }

    [Test]
    public void PredictGenes_TranslationTable_DelegatesToProdigalTables()
    {
        // ATG AAA TGA AAA TAA: TGA stops in table 11 (MK*) and is Trp in table 4 (MKWK*), as prodigal -g 4.
        const string seq = "ATGAAATGAAAATAA";
        Assert.That(AnnotationTools.PredictGenes(seq, minOrfLength: 1).Genes.Single().Attributes["translation"], Is.EqualTo("MK*"));
        var t4 = AnnotationTools.PredictGenes(seq, minOrfLength: 1, translationTable: 4).Genes.Single();
        Assert.That(t4.Attributes["translation"], Is.EqualTo("MKWK*"));
        Assert.That((t4.Start, t4.End), Is.EqualTo((0, 15)));
        Assert.That(AnnotationTools.PredictGenes("GTGAAAAAATAA", minOrfLength: 1, translationTable: 6).Genes, Is.Empty);
        Assert.That(AnnotationTools.PredictGenes("GTGAAAAAATAA", minOrfLength: 1).Genes, Has.Count.EqualTo(1));
    }

    [TestCase(0)]
    [TestCase(7)]
    [TestCase(18)]
    [TestCase(26)]
    public void PredictGenes_UnsupportedTranslationTable_Throws(int table) =>
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictGenes(CreateMinimalOrf(100), minOrfLength: 50, translationTable: table));

    [Test]
    public void PredictGenes_Table24_ProdigalStopsAtTga_OrfScanEqualsLibrary()
    {
        var result = AnnotationTools.PredictGenes("ATGAGAAGGTGAAAATAA", minOrfLength: 1, translationTable: 24);
        var expected = GenomeAnnotator.PredictGenes("ATGAGAAGGTGAAAATAA", 1, "gene", StartSelection.LongestOrf, null, 24).Single();
        Assert.That(result.Genes.Single().Attributes["translation"], Is.EqualTo("MSK*").And.EqualTo(expected.Attributes["translation"]));
    }

    [Test]
    public void PredictGenes_AdditionalRecords_ReportRecordLocalGenesWithRecordIndices()
    {
        var result = AnnotationTools.PredictGenes("ATGAAATAA", minOrfLength: 1, additionalRecords: new[] { "ATGCCCGGGTGA", "ATGAAATAA" });
        Assert.That(result.RecordIndices, Is.EqualTo(new[] { 0, 1, 2 }));
        Assert.That(result.Genes.Select(g => (g.Start, g.End)), Is.EqualTo(new[] { (0, 9), (0, 12), (0, 9) }));
        Assert.That(result.Genes.Select(g => g.GeneId), Is.All.EqualTo("gene_0001"));
        Assert.That(AnnotationTools.PredictGenes("ATGAAATAA", minOrfLength: 1).RecordIndices, Is.Null);
        Assert.That(AnnotationTools.PredictGenes("ATGAAATAA", minOrfLength: 1, additionalRecords: Array.Empty<string>()).RecordIndices, Is.Null);
    }

    [Test]
    public void PredictGenes_AdditionalRecords_EmptyRecordOrShortProdigalTraining_Throws()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictGenes("ATGAAATAA", minOrfLength: 1, additionalRecords: new[] { "" }));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictGenes(CreateMinimalOrf(100), minOrfLength: 50,
            startSelection: "ProdigalDynamicProgramming", additionalRecords: new[] { CreateMinimalOrf(100) }));
    }

    // Seeded coding-like contig: 12 ORFs of 120 codons (ATG + 118 sense codons from a fixed GC-balanced codon pool + TAA) separated by short spacers.
    private static string MetaContig()
    {
        string[] pool = { "GCT", "GAA", "AAA", "CTG", "GGT", "ATT", "GTT", "ACC", "CAG", "GAT", "CGT", "AAC", "TTC", "TCT", "CCG", "GAC" };
        var rng = new Random(20261221);
        var sb = new System.Text.StringBuilder();
        for (int g = 0; g < 12; g++)
        {
            sb.Append("TTGACATTATAAGGAGGAAC");
            sb.Append("ATG");
            for (int i = 0; i < 118; i++) sb.Append(pool[rng.Next(pool.Length)]);
            sb.Append("TAA");
        }
        return sb.ToString();
    }

    [Test]
    public void PredictGenes_Metagenomic_DelegatesToLibraryMetagenomicProcedure()
    {
        string seq = MetaContig();
        var viaTool = AnnotationTools.PredictGenes(seq, startSelection: "Metagenomic");
        var library = GenomeAnnotator.PredictGenesMetagenomic(seq).Genes;
        Assert.That(viaTool.Genes.Select(g => (g.Start, g.End, g.Strand)), Is.EqualTo(library.Select(g => (g.Start, g.End, g.Strand))));
        Assert.That(viaTool.Genes, Is.Not.Empty);
        Assert.That(viaTool.Genes.All(g => g.Attributes.ContainsKey("partial") && g.Attributes.ContainsKey("model")), Is.True);
        // translationTable is ignored (the model's table applies), no training on the input: short input is fine
        Assert.That(AnnotationTools.PredictGenes(seq, startSelection: "metagenomic", translationTable: 4).Genes.Count, Is.EqualTo(viaTool.Genes.Count));
    }

    [Test]
    public void PredictGenes_Metagenomic_AdditionalRecords_ArePredictedIndependently()
    {
        string a = MetaContig(), b = MetaContig().Substring(0, 1800);
        var result = AnnotationTools.PredictGenes(a, startSelection: "Metagenomic", additionalRecords: new[] { b });
        var first = GenomeAnnotator.PredictGenesMetagenomic(a).Genes;
        var second = GenomeAnnotator.PredictGenesMetagenomic(b).Genes;
        Assert.That(result.RecordIndices, Is.EqualTo(Enumerable.Repeat(0, first.Count).Concat(Enumerable.Repeat(1, second.Count))));
        Assert.That(result.Genes.Select(g => (g.Start, g.End)), Is.EqualTo(first.Concat(second).Select(g => (g.Start, g.End))));
    }
}
