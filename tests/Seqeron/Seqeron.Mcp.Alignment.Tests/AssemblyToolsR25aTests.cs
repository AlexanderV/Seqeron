using System.IO.Compression;
using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R25a (F2300-F2306): the MCP tools <c>abyss_pe</c>, <c>abyss_adj_list</c>, <c>abyss_convert_graph</c>, <c>abyss_merge_contigs</c>, <c>abyss_map</c>, <c>abyss_overlap</c> and
/// <c>abyss_simple_graph</c> delegate to the library ports; every expected value is the output of the real apt abyss 2.3.7 binaries (rows of the R25a corpora).</summary>
[TestFixture]
public class AssemblyToolsR25aTests
{
    [Test]
    public void AbyssAdjList_ReturnsTheGraphOfTheRealAdjList()
    {
        // real: AdjList -k5 -m4 --SS --adj c.fa
        var got = AlignmentTools.AbyssAdjList(">0\nCCGCTGTGAGATCGTT\n>1\nTCACCTGACACTTAACG\n>2\nGTGACCTCAAAGAAG\n>3\nTCCTCGCGGAACAAGACT\n>4\nAGGAC\n>5\nCCAGTAACCAA\n>6\nCCAAAC\n>7\nAAWCTAACCCC\n>8\nGAGGG\n>9\nAGCCG\n>10\nTTTGCGCGCTTT\n>11\nTTAAAG\n>12\nGTTCCAACGAAACTACT\n>13\nGAACAGAATCATAC\n",
            5, 4, true, "adj");
        Assert.That(got, Is.EqualTo("0 16 0\t;\t;\n1 17 0\t;\t;\n2 15 0\t;\t;\n3 18 0\t;\t;\n4 5 0\t;\t;\n5 11 0\t; 6+\t;\n6 6 0\t; 7+\t; 5+\n7 11 0\t;\t; 6+\n8 5 0\t;\t;\n9 5 0\t;\t;\n10 12 0\t;\t;\n11 6 0\t;\t;\n12 17 0\t;\t;\n13 14 0\t;\t;\n"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssAdjList(null!, 25));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssAdjList(">0\nACGT\n", 25, format: "png"));
    }

    [Test]
    public void AbyssConvertGraph_ReturnsTheGraphOfTheRealTodot()
    {
        var got = AlignmentTools.AbyssConvertGraph("H\tVN:Z:2.0\nS\t0\t95\t*\nS\t1\t104\t*\nS\t2\t48\t*\nS\t3\t40\t*\nS\t4\t95\t*\nE\t*\t1-\t2-\t0\t30\t18\t48$\t30M\n",
            31, "gfa1");
        Assert.That(got, Is.EqualTo("H\tVN:Z:1.0\nS\t0\t*\tLN:i:95\nS\t1\t*\tLN:i:104\nS\t2\t*\tLN:i:48\nS\t3\t*\tLN:i:40\nS\t4\t*\tLN:i:95\nL\t1\t-\t2\t-\t30M\n"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssConvertGraph(null!, 25));
    }

    [Test]
    public void AbyssMergeContigs_SpellsThePathsLikeTheRealBinary()
    {
        var r = AlignmentTools.AbyssMergeContigs(">0 55 4280\nTTGTATTCTGCCTAAGATGGGGCAAGCACACGTATCTATGCGAGACACAATAAAA\n>1 89 961\nTGCGAGACACAATAAAAACGCATAAAGGATGGGATACCACTAGGTATTGGCCTCTAGTTAATCATCATCGGTACGCATTAATCTAAAGA\n>2 121 3710\nAATCATCATCGGTACGCATTAATCTAAAGAAGCGGCCTGATGCGAAAATCTTCAAGAGGTGATGTTAGTCGAGGGATACTCCTACCGCCTCCATATTCGATGTAGATATCGCGGCGAGTGC\n>3 59 4407\nAGTGCGTCACCATGTATCACTAAACAAGCCTAGTCCCTAGCGCTATAGCGCAGAAACAG\n",
            "4\t1-\n5\t1- 55N 0-\n6\t2- 33N 0- 56N 0+ 19N 3+\n3\n", 31, "0 55 4280\t;\t;\n1 89 961\t; 2+\t;\n2 121 3710\t;\t; 1+\n3 59 4407\t;\t;\n", false, writeGraph: true, graphFormat: "adj");
        Assert.That(r.Fasta, Is.EqualTo(">4 89 961 1-\nTCTTTAGATTAATGCGTACCGATGATGATTAACTAGAGGCCAATACCTAGTGGTATCCCATCCTTTATGCGTTTTTATTGTGTCTCGCA\n>5 169 5241 1-,55N,0-\nTCTTTAGATTAATGCGTACCGATGATGATTAACTAGAGGCCAATACCTAGTGGTATCCCATCCTTTATGCGTTTTTATTGTGTCTCGCANNNNNNNNNNNNNNNNNNNNNNNNNTTTTATTGTGTCTCGCATAGATACGTGTGCTTGCCCCATCTTAGGCAGAATACAA\n>6 320 16677 2-,...,3+\nGCACTCGCCGCGATATCTACATCGAATATGGAGGCGGTAGGAGTATCCCTCGACTAACATCACCTCTTGAAGATTTTCGCATCAGGCCGCTTCTTTAGATTAATGCGTACCGATGATGATTNNNTTTTATTGTGTCTCGCATAGATACGTGTGCTTGCCCCATCTTAGGCAGAATACAANNNNNNNNNNNNNNNNNNNNNNNNNNTTGTATTCTGCCTAAGATGGGGCAAGCACACGTATCTATGCGAGACACAATAAAAnAGTGCGTCACCATGTATCACTAAACAAGCCTAGTCCCTAGCGCTATAGCGCAGAAACAG\n"));
        Assert.That(r.Graph, Is.EqualTo("4 89 961\t;\t;\n5 169 5241\t;\t;\n6 308 16677\t;\t;\n"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssMergeContigs(null!, "", 25));
    }

    [Test]
    public void AbyssMap_ReturnsTheSamRecordsOfTheRealAbyssMap()
    {
        var sam = AlignmentTools.AbyssMap(
            ["r0/1", "r0/2", "r1/1", "r1/2", "r2/1", "r2/2", "r3/1"],
            ["ATAACTGGGCGTCCCTTGTT", "AAAGTAGCCGCACGCAATGAGNACCTACATAACTGGACGTCCCTTGTTTTTACTAATGGTAAA", "ATTAAATATGGCATAAATAACACCATTTCATACGGCGAACGATCAGCCGACGTAACTCTAGGTCAGGTCGC", "TAAATAACACCTTTTCATACGGCGAtCGATC", "TCCCGAGTAGGTAGGAAAGTAGCCGCACGCgATGA", "AGAGTTACGTCGGCTGATCGTTCGCCGTATGAAATGGTGTAATT", "TTACGCCGGCTGATCGTTCGCCGTATGAAATGGTGTTATTTATGCCATATTTAATCAACAGTCATAAATTGTATCCTCTG"],
            ">0 214 575\nCGCAGAGGATACAATTTATGACTGTTGATTAAATATGGCATAAATAACACCATTTCATACGGCGAACGATCAGCCGACGTAACTCTAGGTCAGGTCGCATTGGCTCNNGGTGTCCTCTCCCTTCTCAGAAGGTTATTTTACCATTAGTAAAAACAAGGGACGTCCAGTTATGTAGGTGCTCATTGCGTGCGGCTACTTTCCTACCTACTCGGGA\n", 1, true);
        // all lines but @PG, which echoes the command line
        Assert.That(sam.Where(l => !l.StartsWith("@PG", StringComparison.Ordinal)), Is.EqualTo("@HD\tVN:1.4\n@PG\tID:abyss-map\tPN:abyss-map\tVN:2.3.7\tCL:/usr/lib/abyss/abyss-map -j1 --SS r.fa t.fa\n@SQ\tSN:0\tLN:214\nr0/1\t16\t0\t152\t11\t11M9S\t*\t0\t0\t*\t*\nr0/2\t0\t0\t158\t8\t34S8M21S\t*\t0\t0\t*\t*\nr1/1\t16\t0\t14\t0\t53S7M11S\t*\t0\t0\t*\t*\nr1/2\t0\t0\t53\t13\t12S13M6S\t*\t0\t0\t*\t*\nr2/1\t16\t0\t185\t30\t5S30M\t*\t0\t0\t*\t*\nr2/2\t0\t0\t109\t0\t35S5M4S\t*\t0\t0\t*\t*\nr3/1\t16\t0\t3\t74\t74M6S\t*\t0\t0\t*\t*\n"
            .Split('\n', StringSplitOptions.RemoveEmptyEntries).Where(l => !l.StartsWith("@PG", StringComparison.Ordinal))));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssMap(["a"], [], ">0\nACGT\n"));
    }

    [Test]
    public void AbyssOverlap_JoinsEstimatedNeighboursLikeTheRealBinary()
    {
        var r = AlignmentTools.AbyssOverlap(">0 77 1001\nGCCTCTGGGGCGATTGTATGCTACTCACCGGTCTCCTGTATGGCGGACAAACGAGAGAATTGGCGGCGGCGGTCGAG\n>1 182 390\nGGTGGCTTGCAGCTCCTGCCTTAGGCAGATCACGGTGTTACAGAATTGGAAATACGTCCCTTGCGCCCGCGAGCCCTGGACCCTCCCGTTCTATAAGCATGCAGTTCTCTTAATCAACTAAAAGGACGATTTAGTCCGGGAATACGGGGTTTTCAACTTAGGCCGCTATTTTCTGGTCAGCA\n>2 212 1888\nCACATAGCAAAAGACGCAGTAGTCCATAACGTCAGCACTGCGGCTAGACCTACCAACACGATGAGCCCAATCAGTTTAGTTCGTCAGCACGTCACCCTGGGTCTCGCCTATCCCAGAGCACTGAATATTCACACATGGGGCTAATGGCAAGTTCGTGTATCAGGTCGTTCAACTCTACCAGCTCCGCGCGGCCAGGCAACTACCCGAGAATG\n",
            "0 77 1001\t;\t;\n1 182 390\t;\t;\n2 212 1888\t;\t;\n",
            "digraph dist {\ngraph [k=21 s=100 n=2]\n\"1+\" -> \"2-\" [d=68 e=8.0 n=6]\n\"2+\" -> \"1-\" [d=68 e=8.0 n=6]\n}\n", 21, 5, true, true, true);
        Assert.That(r.Fasta, Is.EqualTo(">3 108 0 1+ 2- 68\nCCGCTATTTTCTGGTCAGCANNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNCATTCTCGGGTAGTTGCCTG\n"));
        Assert.That(r.Graph, Is.EqualTo("0 77 1001\t;\t;\n1 182 390\t; 3+\t;\n2 212 1888\t; 3-\t;\n3 108 0\t; 2-\t; 1+\n"));
        Assert.That(r.Stdout, Is.EqualTo("Overlap: 0\nScaffold: 1\nNo overlap: 0\nInsignificant (<5bp): 0\nHomopolymer: 0\nMotif: 0\nAmbiguous: 0\n"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssOverlap(null!, "", "", 25));
    }

    [Test]
    public void AbyssSimpleGraph_FindsThePathsOfTheRealBinary()
    {
        var r = AlignmentTools.AbyssSimpleGraph("0 176 604\t;\t; 1+\n1 150 3050\t; 0+\t; 2- [d=-19]\n2 33 1773\t;\t; 1- [d=-19]\n",
            "0 ; 1+,-21,22,20.0 2-,111,10,3.0\n1 0+,-21,22,20.0 ; 2-,-19,2,0.5\n2 ; 0-,111,10,3.0 1-,-19,2,0.5\n", 25, 2, 0, 6, false, false);
        Assert.That(r.Paths.Select(p => (p.Id, p.Path)), Is.EqualTo(new[] { ("0", "2- 1+ 0+"), ("1", "2- 1+ 0+"), ("2", "0- 1- 2+") }));
        Assert.That(r.Stdout, Is.EqualTo("Seed too short: 0\nSeeds with no edges: 0\nEdges removed: 0\nTotal paths attempted: 4\nUnique path: 4\nNo possible paths: 0\nNo valid paths: 0\nRepetitive: 0\nMultiple valid paths: 0\nToo many solutions: 0\nToo complex: 0\n\nThe minimum number of pairs in a distance estimate is 2.\nThe minimum number of pairs used in a path is 2.\n"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssSimpleGraph(null!, "", 25));
    }

    private static List<JsonElement> Rows(string resource)
    {
        using var raw = Assembly.GetExecutingAssembly().GetManifestResourceStream(resource)!;
        using var lines = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var rows = new List<JsonElement>();
        while (lines.ReadLine() is { } line) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static string[] Strings(JsonElement e, string name) => e.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToArray();

    /// <summary>R27c: <c>libraries</c>, <c>longLibraries</c>, FASTQ qualities and <c>np1</c> reach the pipeline; expected values are real <c>abyss-pe</c> files.</summary>
    [TestCase("abyss_pe_libs_real_oracle.jsonl.gz", false)]
    [TestCase("abyss_pe_long_real_oracle.jsonl.gz", true)]
    public void AbyssPe_FurtherAndLongLibraries_ReturnTheFilesOfTheRealPipeline(string resource, bool longRun)
    {
        var row = Rows(resource).Where(r => r.GetProperty("exit").GetInt32() == 0
                && r.GetProperty("params").EnumerateObject().All(p => p.Name is "k" or "s" or "n" or "S" or "N")
                && r.GetProperty("se").GetArrayLength() == 0
                && r.GetProperty("libs").EnumerateArray().All(l => !l.TryGetProperty("unchaste", out var u) || u.GetArrayLength() == 0)
                && (longRun || r.GetProperty("libs").EnumerateArray().Any(l => l.GetProperty("mp").GetBoolean())))
            .MinBy(r => r.GetRawText().Length);
        var p = row.GetProperty("params");
        var libraries = row.GetProperty("libs").EnumerateArray().Select(l => new AbyssPeLibraryDto(l.GetProperty("name").GetString()!,
            Strings(l, "r1"), Strings(l, "r2"), l.TryGetProperty("q1", out _) ? Strings(l, "q1") : null, l.TryGetProperty("q2", out _) ? Strings(l, "q2") : null,
            l.GetProperty("pe").GetBoolean(), l.GetProperty("mp").GetBoolean())).ToList();
        var longs = longRun
            ? row.GetProperty("long").EnumerateArray().Select(l => new AbyssPeLongLibraryDto(l.GetProperty("name").GetString()!, Strings(l, "seqs"))).ToArray()
            : null;
        var first = libraries[0];
        var result = AlignmentTools.AbyssPe(first.Reads1, first.Reads2, p.GetProperty("k").GetInt32(), s: p.GetProperty("s").GetInt32(), n: p.GetProperty("n").GetInt32(),
            scaffoldS: p.TryGetProperty("S", out var seed) ? seed.GetString()! : "100-5000",
            scaffoldN: p.TryGetProperty("N", out var pairs) ? pairs.ToString() : "15-20",
            quality1: first.Quality1, quality2: first.Quality2, libraries: libraries.Skip(1).ToArray(), longLibraries: longs, name: "x");
        var files = row.GetProperty("files");
        Assert.Multiple(() =>
        {
            Assert.That(result.Unitigs, Is.EqualTo(files.GetProperty("x-3.fa").GetString()));
            Assert.That(result.Contigs, Is.EqualTo(files.GetProperty("x-6.fa").GetString()));
            Assert.That(result.Scaffolds, Is.EqualTo(files.GetProperty("x-8.fa").GetString()));
            Assert.That(result.Stats, Is.EqualTo(files.GetProperty("x-stats.tab").GetString()));
            Assert.That(result.LongScaffolds, Is.EqualTo(longRun ? files.GetProperty("x-10.fa").GetString() : null));
        });
    }

    [Test]
    public void AbyssPe_LibraryArguments_AreValidated()
    {
        var reads = new[] { new string('A', 60) };
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssPe(reads, reads, 25, quality1: []));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssPe(reads, reads, 25, libraries: [new AbyssPeLibraryDto("b", reads, [])]));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssPe(reads, reads, 25, longLibraries: [new AbyssPeLongLibraryDto("r", null!)]));
    }

    [Test]
    public void AbyssPe_ReturnsEveryFileOfTheRealPipeline()
    {
        using var raw = Assembly.GetExecutingAssembly().GetManifestResourceStream("abyss_pe_real_oracle.jsonl.gz")!;
        using var lines = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var rows = new List<JsonElement>();
        while (lines.ReadLine() is { } line) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        // the smallest frozen run with default ABYSS parameters and non-empty scaffolds
        var row = rows.Where(r => r.GetProperty("exit").GetInt32() == 0 && r.GetProperty("params").EnumerateObject().All(p => p.Name is "k" or "s" or "n" or "graph")
                                  && (!r.TryGetProperty("se", out var unpaired) || unpaired.GetArrayLength() == 0) && r.GetProperty("files").GetProperty("x-8.fa").GetString()!.Length > 0)
            .MinBy(r => r.GetRawText().Length);
        var p = row.GetProperty("params");
        string[] Reads(string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToArray();
        int Get(string name, int fallback) => p.TryGetProperty(name, out var v) ? v.GetInt32() : fallback;
        var result = AlignmentTools.AbyssPe(Reads("p1"), Reads("p2"), Get("k", 0), s: Get("s", 1000), n: Get("n", 10),
            graph: p.GetProperty("graph").GetString()!, name: "x", allFiles: true);
        var files = row.GetProperty("files");
        Assert.That(result.Unitigs, Is.EqualTo(files.GetProperty("x-3.fa").GetString()));
        Assert.That(result.Contigs, Is.EqualTo(files.GetProperty("x-6.fa").GetString()));
        Assert.That(result.Scaffolds, Is.EqualTo(files.GetProperty("x-8.fa").GetString()));
        Assert.That(result.Stats, Is.EqualTo(files.GetProperty("x-stats.tab").GetString()));
        // the alignment files of abyss_pe are named pe-3.* / pe-6.* (library "pe"); the frozen run used lib=pe1
        var got = result.Files!.ToDictionary(f => f.Name.StartsWith("pe-", StringComparison.Ordinal) ? "pe1" + f.Name[2..] : f.Name, f => f.Content);
        foreach (var file in files.EnumerateObject().Where(f => !f.Name.EndsWith(".md", StringComparison.Ordinal)))
            Assert.That(got.GetValueOrDefault(file.Name), Is.EqualTo(file.Value.GetString()), file.Name);
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssPe(["ACGT"], [], 25));
    }
}
