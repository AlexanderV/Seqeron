using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R32d: core methods that had no MCP use (IDBA insert size, containment removal) and the coverage of AssembleDeBruijnSpadesCorrectedPaired by assemble_de_bruijn_spades.</summary>
[TestFixture]
public class R32dToolCoverageTests
{
    private static string Random(System.Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));

    private static (string Genome, string[] Reads) Pairs(int seed, int count)
    {
        var rng = new System.Random(seed);
        string genome = Random(rng, 3000);
        var reads = new List<string>();
        for (int i = 0; i < count; i++)
        {
            int at = rng.Next(0, genome.Length - 300);
            reads.Add(genome.Substring(at, 100));
            reads.Add(Rc(genome.Substring(at + 200, 100)));
        }

        return (genome, reads.ToArray());
    }

    [Test]
    public void EstimateIdbaInsertDistance_EqualsTheCoreMethod_FragmentLength300()
    {
        var (genome, reads) = Pairs(1, 60);
        var got = AlignmentTools.EstimateIdbaInsertDistance(reads, new[] { genome });
        var core = SequenceAssembler.EstimateIdbaInsertDistance(reads, new[] { genome });
        Assert.That((got.Mean, got.StdDev, got.Pairs, got.IsValid), Is.EqualTo(((double?)core.Mean, (double?)core.StdDev, core.Pairs, core.IsValid)));
        Assert.That(got.Mean, Is.EqualTo(300.0));
        Assert.That(got.StdDev, Is.EqualTo(0.0));
        var none = AlignmentTools.EstimateIdbaInsertDistance(Array.Empty<string>(), new[] { genome });
        Assert.That((none.Mean, none.Pairs, none.IsValid), Is.EqualTo(((double?)null, 0, false)));
    }

    [Test]
    public void CleanStringGraph_ContainedReads_AreRemovedWithTheirEdges()
    {
        string[] nodes = { new('A', 100), new('T', 100), new('C', 100), new('G', 100), new('A', 40), new('T', 40) };
        var edges = new[]
        {
            new StringGraphEdgeDto(0, 2, 50, 50), new StringGraphEdgeDto(3, 1, 50, 50),
            new StringGraphEdgeDto(0, 4, 10, 40), new StringGraphEdgeDto(5, 1, 70, 40),
        };
        var r = AlignmentTools.CleanStringGraph(nodes, edges, new[] { 1, 1, 1 }, minTipLength: 0, bubbleRounds: 0, containedReads: new[] { false, false, true });
        Assert.That(r.RemovedReads, Is.EqualTo(new[] { false, false, true }));
        Assert.That(r.Edges, Is.EquivalentTo(edges.Take(2)));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CleanStringGraph(nodes, edges, new[] { 1, 1, 1 }, containedReads: new[] { true }));
    }

    [Test]
    public void AssembleDeBruijnSpades_WithQualitiesAndInsertSize_IsAssembleDeBruijnSpadesCorrectedPaired()
    {
        var (_, reads) = Pairs(2, 300);
        var qualities = reads.Select(r => new string('I', r.Length)).ToArray();
        var viaTool = AlignmentTools.AssembleDeBruijnSpades(reads, new[] { 21, 33 }, pairedInsertSize: 300, qualities: qualities, qualityOffset: 33);
        var left = reads.Where((_, i) => i % 2 == 0).ToArray();
        var right = reads.Where((_, i) => i % 2 == 1).ToArray();
        var q = left.Select(r => (string?)new string('I', r.Length)).ToArray();
        var core = SequenceAssembler.AssembleDeBruijnSpadesCorrectedPaired(left, q, right, q, new[] { 21, 33 }, new SpadesPairedLibrary(300), hammerOptions: new BayesHammerOptions { QualityOffset = 33 });
        Assert.That(viaTool.Contigs, Is.Not.Empty);
        Assert.That(viaTool.Contigs, Is.EqualTo(core.Contigs));
    }
}
