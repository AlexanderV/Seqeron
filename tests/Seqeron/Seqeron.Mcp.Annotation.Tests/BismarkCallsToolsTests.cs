using System.IO.Compression;
using System.Text;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// B15 audit R4-A3 (F157-F159): MCP bindings of the XM:Z call strings (bismark_methylation_calls), the extractor context files (bismark_methylation_extractor_files)
/// and samtools calmd (add_md_tags). The expected values are the output of the real Perl scripts of Bismark v0.24.2 (XM:Z of its SAM files, bismark2bedGraph on the
/// extractor files) and of samtools calmd (MD tags of the macs3 callvar corpus), as locked in the library tests; here the bindings are checked for delegation and chaining.
/// </summary>
[TestFixture]
public class BismarkCallsToolsTests
{
    private static string Resource(string name)
    {
        using var stream = typeof(BismarkCallsToolsTests).Assembly.GetManifestResourceStream(name)!;
        using var reader = new StreamReader(name.EndsWith(".gz", StringComparison.Ordinal) ? new GZipStream(stream, CompressionMode.Decompress) : stream);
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

    private static List<BisulfiteReadInputDto> Reads()
    {
        var lines = Resource("bismark_postalign_reads.fq").Split('\n');
        var reads = new List<BisulfiteReadInputDto>();
        for (int i = 0; i + 3 < lines.Length; i += 4)
            reads.Add(new BisulfiteReadInputDto(lines[i][1..], lines[i + 1], lines[i + 3]));
        return reads;
    }

    private static List<BisulfitePairInputDto> Pairs()
    {
        var l1 = Resource("bismark_postalign_reads_1.fq").Split('\n');
        var l2 = Resource("bismark_postalign_reads_2.fq").Split('\n');
        var pairs = new List<BisulfitePairInputDto>();
        for (int i = 0; i + 3 < l1.Length; i += 4)
            pairs.Add(new BisulfitePairInputDto(l1[i][1..], l1[i + 1], l2[i + 1], l1[i + 3], l2[i + 3]));
        return pairs;
    }

    private static List<string[]> XmOracle(string mode) =>
        Resource("bismark_postalign_xm_oracle.tsv").Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t')).Where(r => r[0] == mode).ToList();

    [Test]
    public void BismarkMethylationCalls_Reads_EqualTheXmTagsOfBismark()
    {
        var result = AnnotationTools.BismarkMethylationCalls(Genome(), reads: Reads(), library: "NonDirectional");
        var oracle = XmOracle("se_nd");
        var unique = result.Reads!.Where(r => r.MethylationCall is not null).ToList();
        Assert.That(result.Pairs, Is.Null);
        Assert.That(unique.Select(r => r.Name), Is.EqualTo(oracle.Select(r => r[1])));
        Assert.That(unique.Select(r => r.MethylationCall), Is.EqualTo(oracle.Select(r => r[2])));
        Assert.That(unique.Select(r => r.Status), Is.All.EqualTo("Unique"));
        Assert.That(result.Reads!.Where(r => r.MethylationCall is null).Select(r => r.Status), Is.All.Not.EqualTo("Unique"));
    }

    [Test]
    public void BismarkMethylationCalls_Pairs_EqualTheXmTagsOfBothMates()
    {
        var result = AnnotationTools.BismarkMethylationCalls(Genome(), pairs: Pairs(), library: "NonDirectional");
        var oracle = XmOracle("pe_nd");
        var unique = result.Pairs!.Where(p => p.Status == "Unique").ToList();
        Assert.That(result.Reads, Is.Null);
        Assert.That(unique.Select(p => p.Name), Is.EqualTo(oracle.Select(r => r[1])));
        Assert.That(unique.Select(p => p.Mate1), Is.EqualTo(oracle.Select(r => r[2])));
        Assert.That(unique.Select(p => p.Mate2), Is.EqualTo(oracle.Select(r => r[3])));
        Assert.That(result.Pairs!.Where(p => p.Status != "Unique").Select(p => p.Mate1), Is.All.Null);
    }

    [Test]
    public void BismarkMethylationCalls_PlacedReads_GiveTheSameStringsAsTheAlignedReads()
    {
        var genome = Genome();
        var aligned = AnnotationTools.AlignBisulfiteReads(genome, Reads(), "NonDirectional");
        var libraryAlignments = EpigeneticsAnalyzer.AlignBisulfiteReads(
            new EpigeneticsAnalyzer.BisulfiteGenome(genome.Select(c => new KeyValuePair<string, string>(c.Name, c.Sequence))),
            Reads().Select(r => new EpigeneticsAnalyzer.BisulfiteReadInput(r.Name, r.Sequence, r.Qualities)).ToList(),
            new EpigeneticsAnalyzer.BisulfiteAlignmentOptions { Library = EpigeneticsAnalyzer.BisulfiteLibrary.NonDirectional });
        var placed = libraryAlignments.Where(a => a.Status == EpigeneticsAnalyzer.BisulfiteAlignmentStatus.Unique)
            .Select(a => new BismarkPlacedReadDto(a.Chromosome!,
                new BisulfiteReadDto(a.Read!.Value.Sequence, a.Read.Value.StartPosition, a.Read.Value.ReverseStrand, a.Read.Value.ComplementaryStrand, null, a.Read.Value.Cigar), a.ReadName))
            .ToList();

        var result = AnnotationTools.BismarkMethylationCalls(genome, placedReads: placed);
        var oracle = XmOracle("se_nd");
        Assert.That(aligned.Alignments.Count(a => a.Status == "Unique"), Is.EqualTo(oracle.Count));
        Assert.That(result.Reads!.Select(r => r.Name), Is.EqualTo(oracle.Select(r => r[1])));
        Assert.That(result.Reads!.Select(r => r.MethylationCall), Is.EqualTo(oracle.Select(r => r[2])));
    }

    [Test]
    public void BismarkMethylationCalls_HandWrittenRead_UsesTheContextOfEveryCytosine()
    {
        // reference AACGTCCCGATCAAG: CpG C at 2 and 7, CHH C at 5 and 11, CHG C at 6; the read keeps C at 2, 5, 7 and shows T at 6 and 11
        var genome = new[] { new BisulfiteChromosomeDto("c", "AACGTCCCGATCAAGTTT") };
        var read = new BismarkPlacedReadDto("c", new BisulfiteReadDto("AACGTCTCGATT", 0));
        var xm = AnnotationTools.BismarkMethylationCalls(genome, placedReads: [read]).Reads!.Single().MethylationCall!;
        Assert.That(xm, Is.EqualTo("..Z..HxZ...h"));
    }

    [Test]
    public void BismarkMethylationCalls_ArgumentErrors()
    {
        var genome = Genome();
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationCalls(genome));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationCalls(genome, reads: Reads(), pairs: Pairs()));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationCalls([], reads: Reads()));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationCalls(genome, reads: Reads(), library: "Sideways"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationCalls(genome, placedReads: [new BismarkPlacedReadDto("none", new BisulfiteReadDto("ACGT", 0))]));
    }

    private static List<string> OracleLines(string setting, string kind) =>
        Resource("bismark_postalign_bedgraph_oracle.tsv.gz").Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t', 4))
            .Where(r => r[0] == "se_nd" && r[1] == setting && r[2] == kind).Select(r => r[3]).ToList();

    private static List<string> Lines(string text) => text.Split('\n').Where(l => l.Length > 0).ToList();

    [TestCase("cpg", 1, false)]
    [TestCase("cx_cpgfirst", 2, true)]
    public void ExtractorFiles_ChainedIntoBedGraph_EqualBismark2BedGraph(string setting, int cutoff, bool cx)
    {
        var sites = AnnotationTools.MethylationFromBisulfiteReads(Genome(), Reads(), "NonDirectional", ["CpG", "CHG", "CHH"]);
        var files = AnnotationTools.BismarkMethylationExtractorFiles(sites.Chromosomes, "x");
        Assert.That(files.Files.Select(f => f.Name), Is.EqualTo(new[] { "CpG_context_x.txt", "CHG_context_x.txt", "CHH_context_x.txt" }));

        var bedGraph = AnnotationTools.BismarkBedGraph([], cutoff, cx, files.Files);
        Assert.That(Lines(bedGraph.BedGraph), Is.EqualTo(OracleLines(setting, "bedGraph")));
        Assert.That(Lines(bedGraph.Coverage), Is.EqualTo(OracleLines(setting, "cov")));
        Assert.That(OracleLines(setting, "cov"), Has.Count.GreaterThan(100));
    }

    [Test]
    public void ExtractorFiles_RowsAreOneBasedAndRounded_AndEmptyContextsAreOmitted()
    {
        var sites = new[]
        {
            new ChromosomeMethylationSitesDto("chr1",
            [
                new MethylationSiteDto(9, "CpG", "CG", 0.5, 4), new MethylationSiteDto(12, "CHH", "CAT", 0.25, 4), new MethylationSiteDto(20, "N6A", "A", 1.0, 3),
            ]),
            new ChromosomeMethylationSitesDto("chr2", [new MethylationSiteDto(0, "CpG", "CG", 1.0, 2)]),
        };
        var result = AnnotationTools.BismarkMethylationExtractorFiles(sites, "s1");
        Assert.That(result.Files.Select(f => f.Name), Is.EqualTo(new[] { "CpG_context_s1.txt", "CHH_context_s1.txt" }));
        Assert.That(result.Files[0].Calls, Is.EqualTo(new[] { new BismarkCytosineCallsDto("chr1", 10, 2, 2), new BismarkCytosineCallsDto("chr2", 1, 2, 0) }));
        Assert.That(result.Files[1].Calls, Is.EqualTo(new[] { new BismarkCytosineCallsDto("chr1", 13, 1, 3) }));

        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationExtractorFiles([sites[0], sites[0]]));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationExtractorFiles([new ChromosomeMethylationSitesDto("", [])]));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BismarkMethylationExtractorFiles([new ChromosomeMethylationSitesDto("c", [new MethylationSiteDto(1, "XYZ", "C", 0.5, 2)])]));
    }

    [Test]
    public void AddMdTags_EqualSamtoolsCalmdOnTheMacs3Corpus()
    {
        var files = new Dictionary<string, string>();
        var cases = new List<(string Reference, string Sam, string Md)>();
        foreach (var line in Resource("macs3_callvar_oracle.jsonl.gz").Split('\n').Where(l => l.Length > 0))
        {
            using var doc = JsonDocument.Parse(line);
            var root = doc.RootElement;
            if (root.TryGetProperty("file", out var file))
                files[file.GetString()!] = root.GetProperty("text").GetString()!;
            else if (root.GetProperty("kind").GetString() == "md")
                cases.Add((root.GetProperty("reference").GetString()!, root.GetProperty("sam").GetString()!, root.GetProperty("md").GetString()!));
        }

        Assert.That(cases, Has.Count.EqualTo(3));
        foreach (var (reference, sam, md) in cases)
        {
            var references = new List<ReferenceSequenceDto>();
            string? name = null;
            var sb = new StringBuilder();
            foreach (var l in files[reference].Split('\n'))
            {
                if (l.StartsWith('>'))
                {
                    if (name is not null) references.Add(new(name, sb.ToString()));
                    name = new string(l[1..].TakeWhile(ch => ch != ' ' && ch != '\t').ToArray());
                    sb.Clear();
                }
                else sb.Append(l.Trim());
            }

            references.Add(new(name!, sb.ToString()));
            var result = AnnotationTools.AddMdTags(files[sam].Split('\n'), references);
            var actual = result.Lines.Where(l => l.Length > 0 && l[0] != '@').Select(l => l.Split('\t'))
                .Select(f => f[0] + "\t" + f.Single(x => x.StartsWith("MD:Z:", StringComparison.Ordinal))).OrderBy(x => x, StringComparer.Ordinal);
            Assert.That(actual, Is.EqualTo(md.Split('\n').OrderBy(x => x, StringComparer.Ordinal)), reference);
        }
    }

    [Test]
    public void AddMdTags_HeaderUnmappedAndExistingTags_AndArgumentErrors()
    {
        ReferenceSequenceDto[] reference = [new("c", "ACGTACGT")];
        string[] sam = ["@HD\tVN:1.6", "u\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII", "r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGA\tIIII\tMD:Z:9", "d\t0\tc\t1\t60\t2M2D2M\t*\t0\t0\tACAC\tIIII"];
        var lines = AnnotationTools.AddMdTags(sam, reference).Lines;
        Assert.That(lines[0], Is.EqualTo(sam[0]));
        Assert.That(lines[1], Is.EqualTo(sam[1]));
        Assert.That(lines[2], Does.EndWith("\tMD:Z:3T0").And.Not.Contain("MD:Z:9"));
        Assert.That(lines[3], Does.EndWith("\tMD:Z:2^GT2"));

        Assert.Throws<ArgumentException>(() => AnnotationTools.AddMdTags(["r\t0\tzz\t1\t60\t4M\t*\t0\t0\tACGA\tIIII"], reference));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AddMdTags(sam, [new("c", "A"), new("c", "C")]));
        Assert.Throws<ArgumentException>(() => AnnotationTools.AddMdTags(sam, [new("", "A")]));
    }
}
