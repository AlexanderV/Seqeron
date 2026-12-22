using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R10-WP16 (F950-F969): the MCP wrappers expose Velvet's hash-length rule (velveth run.c), -coverage_mask, long reads on the node graph; they delegate to the core (oracle: real velveth/velvetg 1.2.10, velvet_remainder_real_oracle.py).</summary>
[TestFixture]
public class VelvetRemainderToolsTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static (string[] Shorts, string[] Longs) Reads(int seed)
    {
        var rng = new Random(seed);
        string rep = Rand(rng, 120);
        string genome = Rand(rng, 400) + rep + Rand(rng, 400) + Rand(rng, 200) + Rand(rng, 400) + rep + Rand(rng, 400);
        var shorts = new List<string>();
        for (int p = 0; p + 50 <= genome.Length; p += 5) shorts.Add(genome.Substring(p, 50));
        var longs = new List<string>();
        for (int p = 0; p + 700 <= genome.Length; p += 90) longs.Add(genome.Substring(p, 700));
        return (shorts.ToArray(), longs.ToArray());
    }

    [Test]
    public void AssembleDeBruijn_VelvethHashLength_DecrementsEvenK()
    {
        var (shorts, _) = Reads(3);
        var even = AlignmentTools.AssembleDeBruijn(shorts, 22, velvethHashLength: true);
        var odd = AlignmentTools.AssembleDeBruijn(shorts, 21);
        Assert.That(even.Contigs, Is.EqualTo(odd.Contigs));
        var core = SequenceAssembler.AssembleDeBruijn(shorts, new SequenceAssembler.AssemblyParameters(KmerSize: 22), true, velvethHashLength: true);
        Assert.That(even.Contigs, Is.EqualTo(core.Contigs));
        // above Velvet's MAXKMERLENGTH 31 the hash length is capped
        Assert.That(AlignmentTools.AssembleDeBruijn(shorts, 40, velvethHashLength: true).Contigs, Is.EqualTo(AlignmentTools.AssembleDeBruijn(shorts, 31).Contigs));
    }

    [Test]
    public void ResolveRepeatsWithLongReads_NodeGraph_DelegatesToCore_WithExpCovAuto()
    {
        var (shorts, longs) = Reads(5);
        var tool = AlignmentTools.ResolveRepeatsWithLongReads(longs, 21, null, shorts, cleanGraph: true, velvetNodeGraph: true, autoCoverageCutoff: true);
        var core = SequenceAssembler.ResolveRepeatsWithLongReads(shorts, longs, 21, null, cleanGraph: true, velvetGraph: true, autoCoverageCutoff: true);
        Assert.That(tool.Contigs, Is.EqualTo(core));
        Assert.That(tool.ContigCount, Is.GreaterThan(0));
        // R21a: the node graph is the default, -exp_cov auto needs no flag; the retired string model throws
        Assert.DoesNotThrow(() => AlignmentTools.ResolveRepeatsWithLongReads(longs, 21, null, shorts));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithLongReads(longs, 21, 5.0, shorts, velvetNodeGraph: false));
    }

    [Test]
    public void ResolveRepeatsWithReadPairs_LongReadsAndCoverageMask_DelegateToCore()
    {
        var (shorts, longs) = Reads(8);
        var pairs = Enumerable.Range(0, shorts.Length / 2).Select(i => new ReadPairDto(shorts[2 * i], shorts[2 * i + 1])).ToArray();
        var tool = AlignmentTools.ResolveRepeatsWithReadPairs(pairs, 21, 300, 30, null, cleanGraph: true, autoCoverageCutoff: true, coverageMask: 2, longReads: longs, longMultCutoff: 2);
        var core = SequenceAssembler.ResolveRepeatsWithLibraries(pairs.SelectMany(p => new[] { p.Read1, p.Read2 }).ToList(),
            [new PebbleLibrary(Enumerable.Range(0, pairs.Length).Select(i => (2 * i, 2 * i + 1)).ToList(), 300, 30)], 21, null,
            cleanGraph: true, autoCoverageCutoff: true, coverageMask: 2, longReads: longs, longMultCutoff: 2);
        Assert.That(tool.Contigs, Is.EqualTo(core));
        Assert.That(tool.ContigCount, Is.GreaterThan(0));
    }
}
