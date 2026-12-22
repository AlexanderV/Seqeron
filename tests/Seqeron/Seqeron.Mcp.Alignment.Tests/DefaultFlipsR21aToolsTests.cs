using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R21a (F1510-F1514, A23-11 a/b): the MCP defaults follow the flipped library defaults - <c>velvethHashLength</c> true for <c>assemble_de_bruijn</c>,
/// <c>resolve_repeats_with_read_pairs</c> and <c>resolve_repeats_with_long_reads</c>, the node graph for <c>resolve_repeats_with_long_reads</c> (the unitig-string models are deleted).
/// </summary>
[TestFixture]
public class DefaultFlipsR21aToolsTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string[] Tile(string genome, int length, int step)
    {
        var reads = new List<string>();
        for (int p = 0; p + length <= genome.Length; p += step)
            reads.Add(genome.Substring(p, length));
        return reads.ToArray();
    }

    [Test]
    public void AssembleDeBruijn_DefaultsToVelvethsHashLength_AndOptOutKeepsK()
    {
        var reads = Tile(Rand(new Random(1510), 400), 120, 15);
        var even = AlignmentTools.AssembleDeBruijn(reads, 20);
        Assert.That(even.Contigs, Is.EqualTo(AlignmentTools.AssembleDeBruijn(reads, 19, velvethHashLength: false).Contigs), "k = 20 runs as k = 19 (velveth, run.c)");
        Assert.That(AlignmentTools.AssembleDeBruijn(reads, 40).Contigs, Is.EqualTo(AlignmentTools.AssembleDeBruijn(reads, 31, velvethHashLength: false).Contigs), "k above 31 is reduced to 31");
        var shortReads = Tile(Rand(new Random(1511), 100), 38, 3);
        Assert.That(AlignmentTools.AssembleDeBruijn(shortReads, 40).Contigs, Is.Not.Empty);
        Assert.That(AlignmentTools.AssembleDeBruijn(shortReads, 40, velvethHashLength: false).Contigs, Is.Empty, "opt-out: k = 40 exactly, no 38-base read holds a k-mer");
    }

    [Test]
    public void ResolveRepeatsWithLongReads_DefaultsToTheNodeGraph_AndTheHashLength()
    {
        var rng = new Random(1514);
        string rep = Rand(rng, 60);
        string genome = Rand(rng, 110) + rep + Rand(rng, 110) + Rand(rng, 70) + Rand(rng, 110) + rep + Rand(rng, 110);
        var shorts = Tile(genome, 50, 4);
        var longs = Tile(genome, 220, 20);
        double cov = (shorts.Length * 36.0 + longs.Length * 206.0) / genome.Length;

        var byDefault = AlignmentTools.ResolveRepeatsWithLongReads(longs, 15, cov, shorts);
        Assert.That(byDefault.Contigs, Is.EqualTo(AlignmentTools.ResolveRepeatsWithLongReads(longs, 15, cov, shorts, velvetNodeGraph: true).Contigs));
        Assert.That(byDefault.Contigs, Is.EqualTo(global::Seqeron.Genomics.Alignment.SequenceAssembler.ResolveRepeatsWithLongReads(shorts, longs, 15, cov)));
        Assert.That(byDefault.LongestContig, Is.GreaterThan(genome.Length - 10));
        Assert.DoesNotThrow(() => AlignmentTools.ResolveRepeatsWithLongReads(longs, 15, null, shorts), "-exp_cov auto");
        Assert.That(AlignmentTools.ResolveRepeatsWithLongReads(longs, 16, cov, shorts).Contigs, Is.EqualTo(byDefault.Contigs), "k = 16 runs as k = 15");
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithLongReads(longs, 16, cov, shorts, velvethHashLength: false));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithLongReads(longs, 15, cov, shorts, velvetNodeGraph: false), "the private-marker string model was deleted");
    }

    [Test]
    public void ResolveRepeatsWithReadPairs_EvenKIsDecremented_ByDefault()
    {
        var rng = new Random(1513);
        var genome = Rand(rng, 600);
        var pairs = new List<ReadPairDto>();
        for (int i = 0; i < 200; i++)
        {
            int st = rng.Next(0, genome.Length - 200 + 1);
            string frag = genome.Substring(st, 200);
            string rc = new(frag.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
            pairs.Add(new ReadPairDto(frag[..40], rc[..40]));
        }

        var odd = AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 21, 200, 15, 8);
        Assert.That(AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 22, 200, 15, 8).Contigs, Is.EqualTo(odd.Contigs));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 22, 200, 15, 8, velvethHashLength: false));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 21, 200, 15, 8, velvetNodeGraph: false));
    }
}
