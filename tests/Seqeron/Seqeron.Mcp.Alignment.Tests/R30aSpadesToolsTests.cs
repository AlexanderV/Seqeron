using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>B10 R30a (F2706, F2708, F2710): the opt-in SPAdes switches of <c>estimate_spades_paths</c> / <c>estimate_spades_distances</c> / <c>assemble_de_bruijn_spades</c> delegate to the core.</summary>
[TestFixture]
public class R30aSpadesToolsTests
{
    private static string[] Pairs()
    {
        var rng = new Random(5);
        string g = new(Enumerable.Range(0, 1500).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var reads = new List<string>();
        for (int s = 0; s + 300 <= 1500; s += 3) { reads.Add(g.Substring(s, 100)); reads.Add(Rc(g.Substring(s + 200, 100))); }
        return reads.ToArray();
    }

    [Test]
    public void EstimateSpadesPaths_ScaffoldGraph_ReturnsTheCoreFiles()
    {
        var reads = Pairs();
        var tool = AlignmentTools.EstimateSpadesPaths(reads, [21], [new SpadesLibraryInput(300, 10)], scaffoldGraph: true);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, [21],
            [new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(300, 10)],
            pathExtendOptions: new global::Seqeron.Genomics.Alignment.SpadesPathExtendOptions { ScaffoldGraph = new() });
        Assert.That(tool.ScaffoldGraphData, Is.EqualTo(core.ScaffoldGraph!.ToData()).And.StartsWith("Vertex "));
        Assert.That(tool.ScaffoldGraphDot, Is.EqualTo(core.ScaffoldGraph.ToDot()).And.StartsWith("digraph graph_picture {"));
        var plain = AlignmentTools.EstimateSpadesPaths(reads, [21], [new SpadesLibraryInput(300, 10)]);
        Assert.That(plain.ScaffoldGraphData, Is.Null);
        Assert.That(tool.Contigs.Select(c => c.Sequence), Is.EqualTo(plain.Contigs.Select(c => c.Sequence)), "the graph is an output only");
    }

    [Test]
    public void AmbiguousPairInfoAndStopRule_AreBound()
    {
        var reads = Pairs();
        var tool = AlignmentTools.EstimateSpadesDistances(reads, [21], [new SpadesLibraryInput(300, 10)], ambiguousPairInfoFilter: true);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesDistances(reads, [21],
            [new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(300, 10)],
            distanceOptions: new global::Seqeron.Genomics.Alignment.SpadesDistanceEstimationOptions { AmbiguousPairInfoFilter = true });
        Assert.That(tool.Libraries[0].Clustered, Has.Length.EqualTo(core.Libraries[0].Clustered.Count));
        Assert.That(() => AlignmentTools.EstimateSpadesDistances(reads, [21], [new SpadesLibraryInput(300, 10)], ambiguousHaplomeThreshold: -1), Throws.InstanceOf<ArgumentOutOfRangeException>());
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(reads, [21], systemNloptStopRule: true).Contigs, Is.EqualTo(AlignmentTools.AssembleDeBruijnSpades(reads, [21]).Contigs));
    }
}
