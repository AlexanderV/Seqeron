using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R23a (F2140-F2146): the MCP tools <c>abyss_merge_paths</c>, <c>abyss_path_consensus</c>, <c>abyss_pop_bubbles</c>, <c>abyss_scaffold</c> and <c>abyss_filter_graph</c> delegate to the library ports (verified against the real ABySS 2.3.7 in Seqeron.Genomics.Tests).</summary>
[TestFixture]
public class AssemblyToolsR23aTests
{
    private const string Len = "0 100 0\n1 80 0\n2 60 0\n3 90 0\n4 70 0\n5 50 0\n";
    private const string Paths = "0\t0+ 1+ 2+\n1\t1+ 2+ 3+\n3\t2+ 3+ 4+\n4\t3+ 4+ 5+\n";

    [Test]
    public void AbyssMergePaths_MergesOverlappingPaths_LikeTheRealBinary()
    {
        // real MergePaths 2.3.7: MergePaths -k25 -s30 -G1000 -o out.path len.fai p.path -> "6\t0+ 1+ 2+ 3+ 4+ 5+"
        var r = AlignmentTools.AbyssMergePaths(Len, Paths, 25, seedLength: 30, genomeSize: 1000);
        Assert.That(r.Paths.Select(p => (p.Id, p.Path)), Is.EqualTo(new[] { ("6", "0+ 1+ 2+ 3+ 4+ 5+") }));
        Assert.That(r.Stdout, Is.EqualTo("Ignored 0 paths whose seeds are shorter than 30 bp.\n"));
        var greedy = AlignmentTools.AbyssMergePaths(Len, Paths, 25, greedy: true);
        Assert.That(greedy.Paths.Select(p => p.Path), Is.EqualTo(new[] { "0+ 1+ 2+ 3+ 4+ 5+" }));
        var graph = AlignmentTools.AbyssMergePaths(Len, Paths, 25, writeGraph: true);
        Assert.That(graph.Graph, Does.StartWith("digraph adj {\ngraph [k=25]\nedge [d=-24]\n"));
    }

    [Test]
    public void AbyssMergePaths_RejectsNullAndUnknownIds()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssMergePaths(null!, Paths, 25));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssMergePaths(Len, "0\t0+ 9+\n", 25));
    }

    [Test]
    public void AbyssScaffold_ScaffoldsAChainWithAGap()
    {
        string fai = "0\t500\t0\t60\t61\n1\t400\t1000\t60\t61\n2\t300\t2000\t60\t61\n";
        string dist = "0 1+,124,10,12.0 ;\n1  ; 0+,124,10,12.0\n";
        var r = AlignmentTools.AbyssScaffold([fai, dist], 25, minPairs: 1, seedLength: 100);
        Assert.That(r.Paths.Select(p => (p.Id, p.Path)), Is.EqualTo(new[] { ("3", "0+ 148N 1+") }));
        Assert.That(r.MinPairs, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.Contain("n=1 s=100"));
        var search = AlignmentTools.AbyssScaffold([fai, dist], 25, minPairs: 0, minPairsEnd: 2, seedLength: 100, seedLengthEnd: 300, writeGraph: true);
        Assert.That(search.Stderr, Does.Contain("Best scaffold N50 is"));
        Assert.That(search.Graph, Does.StartWith("digraph adj {"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssScaffold(null!, 25));
    }

    [Test]
    public void AbyssFilterGraph_RemovesAShim_AndRejectsNull()
    {
        // contig 1 is a shim: 0 -> 1 -> 2 with overlaps 24 and 24 on a 30-base contig (-24 + 30 - 24 = -18 <= -10); real abyss-filtergraph 2.3.7 -k25 -g out.adj shim.adj
        string adj = "0 100 10\t; 1+\t;\n1 30 10\t; 2+\t; 0+\n2 100 10\t;\t; 1+\n";
        var r = AlignmentTools.AbyssFilterGraph(adj, 25);
        Assert.That(r.Graph, Is.EqualTo("0 100 10\t; 2+ [d=-18]\t;\n2 100 10\t;\t; 0+ [d=-18]\n"));
        var noShim = AlignmentTools.AbyssFilterGraph(adj, 25, shim: false);
        Assert.That(noShim.Graph, Is.EqualTo(adj));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssFilterGraph(null!, 25));
    }

    [Test]
    public void AbyssPopBubbles_PopsTheLowerCoverageBranch()
    {
        // 0 -> {1, 2} -> 3, branches of one base difference (k = 5, overlaps 4); real PopBubbles 2.3.7 -k5 -p0.5 prints 2 (the branch of coverage 3 < 9)
        string a = "ACGTACGTAC", b = "TTGACCAGTA";
        string m1 = a[^4..] + "G" + b[..4], m2 = a[^4..] + "T" + b[..4];
        string fasta = $">0\n{a}\n>1\n{m1}\n>2\n{m2}\n>3\n{b}\n";
        string adj = $"0 {a.Length} 10\t; 1+ 2+\t;\n1 {m1.Length} 9\t; 3+\t; 0+\n2 {m2.Length} 3\t; 3+\t; 0+\n3 {b.Length} 10\t;\t; 1+ 2+\n";
        var r = AlignmentTools.AbyssPopBubbles(fasta, adj, 5, identity: 0.5f);
        Assert.That(r.Popped, Is.EqualTo(new[] { "2" }));
        Assert.That(r.Stdout, Is.EqualTo("2\n"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssPopBubbles(null!, adj, 5));
    }

    [Test]
    public void AbyssPathConsensus_CountsAmbiguousPaths_AndRejectsNull()
    {
        var r = AlignmentTools.AbyssPathConsensus(">0\nACGTACGTAC\n>1\nTTGACCAGTA\n", "0 10 1\t;\t;\n1 10 1\t;\t;\n", "5\t0+ 3N 1+\n", 5);
        Assert.That(r.Stderr, Does.Contain("Ambiguous paths: 1"));
        Assert.That(r.Stderr, Does.Contain("No paths:        1"));
        Assert.That(r.OutPath, Does.Contain("5\t0+ 3N 1+"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssPathConsensus(null!, "", "", 5));
    }
}
