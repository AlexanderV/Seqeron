using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// B15 audit R6-A3 (F206-F211): MCP bindings of <c>--yacht</c> (bismark_methylation_extractor_files), <c>NOMe_filtering</c> (nome_filtering), <c>bismark2bedGraph --ucsc /
/// --scaffolds / --remove_spaces</c> (bismark_bedgraph) and <c>bismark --slam / --icpc</c> (align / SAM / report / call tools). The values are locked against the Perl scripts of
/// Bismark v0.24.2 in <c>EpigeneticsAnalyzer_BismarkYachtNome_Tests</c>, <c>_BismarkBedGraphExtras_Tests</c> and <c>_BismarkSlamIcpc_Tests</c>; here the bindings are checked for
/// delegation, chaining and argument errors.
/// </summary>
[TestFixture]
public class BismarkYachtSlamToolsTests
{
    private static string Resource(string name)
    {
        using var stream = typeof(BismarkYachtSlamToolsTests).Assembly.GetManifestResourceStream(name)!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

    private static BisulfiteChromosomeDto[] Genome()
    {
        var chromosomes = new List<BisulfiteChromosomeDto>();
        string? name = null;
        var sb = new StringBuilder();
        foreach (var line in Resource("bismark_aligner_genome.fa").Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (name is not null) chromosomes.Add(new(name, sb.ToString()));
                name = new string(line[1..].TakeWhile(ch => ch != ' ' && ch != '\t').ToArray());
                sb.Clear();
            }
            else sb.Append(line.Trim());
        }

        chromosomes.Add(new(name!, sb.ToString()));
        return chromosomes.ToArray();
    }

    private static List<BisulfiteReadInputDto> Reads(string file, int take)
    {
        var lines = Resource(file).Split('\n');
        var reads = new List<BisulfiteReadInputDto>();
        for (int i = 0; i + 3 < lines.Length && reads.Count < take; i += 4)
            reads.Add(new BisulfiteReadInputDto(lines[i][1..], lines[i + 1], lines[i + 3]));
        return reads;
    }

    private static EpigeneticsAnalyzer.BisulfiteGenome LibraryGenome(bool slam) =>
        new(Genome().Select(c => new KeyValuePair<string, string>(c.Name, c.Sequence)), slam: slam);

    [Test]
    public void NomeFiltering_CountsAcgTcgCpGsAndGcContext_AndNamesTheFile()
    {
        // genome (1-based): ACG at 5-7, GCG at 12-14 (CpG after G is not counted), GCA at 19-21, GCC at 33-35; the read of 5..40 has a methylated ACG, an unmethylated GCA and a methylated GCC
        var chromosomes = new BisulfiteChromosomeDto[] { new("c", "TTTTACGTTTTGCGTTTTGCATTTTCCGTTTTGCCTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT") };
        string[] lines =
        [
            "Bismark methylation extractor version v0.24.2",
            "r1\t+\tc\t6\tZ\t5\t40\t+", "r1\t-\tc\t13\tz\t5\t40\t+", "r1\t-\tc\t20\th\t5\t40\t+", "r1\t+\tc\t27\tZ\t5\t40\t+", "r1\t+\tc\t34\tH\t5\t40\t+",
        ];
        var result = AnnotationTools.NomeFiltering(chromosomes, lines);
        Assert.Multiple(() =>
        {
            Assert.That(result.Reads, Is.EqualTo(new[] { new NomeReadDto("r1", "c", 5, 40, 1, 0, 1, 1) }));
            Assert.That(result.FileName, Is.EqualTo("any_C_context_reads_bismark_bt2.manOwar.txt.gz"));
            Assert.That(result.Text, Is.EqualTo("ReadID\tChr\tStart\tEnd\tmeth_CG\tunmeth_CG\tmeth_GC\tunmeth_GC\nr1\tc\t5\t40\t1\t0\t1\t1\n"));
        });
        Assert.Throws<ArgumentException>(() => AnnotationTools.NomeFiltering(chromosomes, ["Bismark methylation extractor version v0.24.2"]), "the script dies without a read");
        Assert.Throws<ArgumentException>(() => AnnotationTools.NomeFiltering([], lines));
    }

    [Test]
    public void YachtFiles_ChainIntoNomeFiltering_LikeTheLibrary()
    {
        var reads = Reads("bismark_slam_reads.fq", 60);
        var files = AnnotationTools.BismarkMethylationExtractorFiles(perRead: true, referenceChromosomes: Genome(), reads: reads, library: "NonDirectional", yacht: false, slam: false);
        var yacht = AnnotationTools.BismarkMethylationExtractorFiles(perRead: true, referenceChromosomes: Genome(), reads: reads, library: "NonDirectional", yacht: true);
        var file = yacht.RawFiles!.Single(f => f.Name.StartsWith("any_C_context_", StringComparison.Ordinal));
        var columns = file.Text.Split('\n').Skip(1).Where(l => l.Length > 0).Select(l => l.Split('\t').Length).Distinct().ToList();
        Assert.Multiple(() =>
        {
            Assert.That(columns, Is.EqualTo(new[] { 8 }), "read start, read end and orientation are added");
            Assert.That(files.RawFiles!.Any(f => f.Name.StartsWith("any_C_context_", StringComparison.Ordinal)), Is.False);
            Assert.That(yacht.RawFiles!.Count(f => f.Name.Contains("_context_", StringComparison.Ordinal) || f.Name.StartsWith("any_C", StringComparison.Ordinal)), Is.EqualTo(1), "a single context file");
        });
        var nome = AnnotationTools.NomeFiltering(Genome(), file.Text.Split('\n').SkipLast(1).ToList());
        var direct = EpigeneticsAnalyzer.FilterNomeSeq(LibraryGenome(false), file.Text);
        Assert.That(nome.Reads.Select(r => (r.ReadId, r.Start, r.End, r.MethylatedCpG, r.UnmethylatedGpC)), Is.EqualTo(direct.Select(r => (r.ReadId, r.Start, r.End, r.MethylatedCpG, r.UnmethylatedGpC))));
    }

    [Test]
    public void YachtFiles_AreSingleEndOnly()
    {
        var pairs = new List<BisulfitePairInputDto> { new("p", "ACGTACGTACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGTACGTACGT", null, null) };
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationExtractorFiles(perRead: true, referenceChromosomes: Genome(), pairs: pairs, yacht: true));
    }

    [Test]
    public void BedGraph_Ucsc_ScaffoldsAndRemoveSpaces()
    {
        var lines = new[] { "Bismark methylation extractor version v0.24.2", "r 1\t+\t1\t5\tZ", "r2\t+\tMT\t6\tZ", "r3\t-\tchr10\t7\tz", "r4\t+\tchr2\t8\tZ" };
        BismarkContextFileDto[] Files(IReadOnlyList<string> l) => [new("CpG_context_x.txt", l)];
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkBedGraph(Files(lines)), "a space in an id garbles the script's output");
        var plain = AnnotationTools.BismarkBedGraph(Files(lines), removeSpaces: true, ucsc: true, outputName: "o.bedGraph");
        var scaffolds = AnnotationTools.BismarkBedGraph(Files(lines), removeSpaces: true, scaffolds: true);
        Assert.Multiple(() =>
        {
            Assert.That(plain.SpacesRemovedFiles!.Single().Name, Is.EqualTo("CpG_context_x.txt.spaces_removed.txt"));
            Assert.That(plain.SpacesRemovedFiles!.Single().Text, Does.Contain("r_1\t+\t1\t5\tZ"));
            Assert.That(plain.UcscFileName, Is.EqualTo("o.bedGraph_UCSC.bedGraph.gz"));
            Assert.That(plain.UcscBedGraph.Split('\n').Skip(1).Select(l => l.Split('\t')[0]).Where(c => c.Length > 0).Order(), Is.EqualTo(new[] { "chr1", "chr10", "chr2", "chrM" }));
            Assert.That(plain.BedGraph.Split('\n').Skip(1).Select(l => l.Split('\t')[0]).Where(c => c.Length > 0), Is.EqualTo(new[] { "1", "MT", "chr10", "chr2" }), "temporary file name order");
            Assert.That(scaffolds.BedGraph.Split('\n').Skip(1).Select(l => l.Split('\t')[0]).Where(c => c.Length > 0), Is.EqualTo(new[] { "1", "MT", "chr2", "chr10" }), "version order");
            Assert.That(AnnotationTools.BismarkBedGraph(Files(lines.Where(l => !l.StartsWith("r 1")).ToList())).UcscBedGraph, Is.Empty);
        });
    }

    [Test]
    public void Slam_AlignAndSam_DelegateToTheSlamGenome()
    {
        var reads = Reads("bismark_slam_reads.fq", 80);
        var aligned = AnnotationTools.AlignBisulfiteReads(Genome(), reads, library: "NonDirectional", slam: true);
        var expected = EpigeneticsAnalyzer.AlignBisulfiteReads(LibraryGenome(true), reads.Select(r => new EpigeneticsAnalyzer.BisulfiteReadInput(r.Name, r.Sequence, r.Qualities)).ToList(),
            new EpigeneticsAnalyzer.BisulfiteAlignmentOptions { Library = EpigeneticsAnalyzer.BisulfiteLibrary.NonDirectional });
        var sam = AnnotationTools.FormatBismarkSam(Genome(), reads: reads, library: "NonDirectional", commandLine: "x", slam: true);
        Assert.Multiple(() =>
        {
            Assert.That(aligned.Alignments.Select(a => (a.Status, a.Chromosome, a.Position, a.Strand, a.Score)), Is.EqualTo(expected.Select(a => (a.Status.ToString(), a.Chromosome, a.Strand is null ? (int?)null : a.Position, a.Strand?.ToString(), a.Strand is null ? (int?)null : a.Score))));
            Assert.That(sam.Lines, Is.Not.EqualTo(AnnotationTools.FormatBismarkSam(Genome(), reads: reads, library: "NonDirectional", commandLine: "x").Lines), "the SLAM conversion changes the records");
            Assert.That(sam.Lines.Where(l => l[0] != '@').Select(l => l.Split('\t')[13][5..]).All(x => x.All(c => c is '.' or 'z' or 'Z')), Is.True, "methylation_call_slam knows no context");
        });
    }

    [Test]
    public void Icpc_TruncatesReadIdentifiersAtTheFirstSpaceOrTab()
    {
        var chromosomes = Genome();
        var read = Reads("bismark_slam_reads.fq", 4)[3];
        var named = read with { Name = "id9 comment\tmore" };
        var withIcpc = AnnotationTools.FormatBismarkSam(chromosomes, reads: [named], library: "NonDirectional", commandLine: "x", slam: true, icpc: true);
        var without = AnnotationTools.FormatBismarkSam(chromosomes, reads: [named], library: "NonDirectional", commandLine: "x", slam: true);
        Assert.Multiple(() =>
        {
            Assert.That(withIcpc.Lines.Where(l => l[0] != '@').Select(l => l.Split('\t')[0]).Distinct(), Is.SubsetOf(new[] { "id9" }));
            Assert.That(without.Lines.Where(l => l[0] != '@').Select(l => l.Split('\t')[0]).Distinct(), Is.SubsetOf(new[] { "id9_comment_more" }));
        });
    }
}
