using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;
using Core = Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>B10 R34b: <c>mode = meta</c> (metaSPAdes) of the SPAdes tools delegates to the core; explicit tool defaults do not override the meta presets.</summary>
[TestFixture]
public class R34bSpadesMetaToolsTests
{
    private static string[] Pairs()
    {
        var rng = new Random(34);
        string Random(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        string repeat = Random(300);
        var reads = new List<string>();
        foreach (var (genome, step) in new[] { (Random(1200) + repeat + Random(900), 4), (Random(800) + repeat + Random(700), 11) })
            for (int s = 0; s + 300 <= genome.Length; s += step) { reads.Add(genome.Substring(s, 100)); reads.Add(Rc(genome.Substring(s + 200, 100))); }
        return reads.ToArray();
    }

    [Test]
    public void AssembleAndPaths_Meta_EqualTheCore()
    {
        var reads = Pairs();
        var library = new Core.SpadesPairedLibrary(300, 10);
        var core = Core.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, null, [library], mode: Core.SpadesAssemblyMode.Meta);
        var paths = AlignmentTools.EstimateSpadesPaths(reads, null, [new SpadesLibraryInput(300, 10)], mode: "meta");
        Assert.That(paths.Contigs.Select(c => c.Sequence), Is.EqualTo(core.Contigs.Select(c => c.Sequence)));
        Assert.That(paths.Scaffolds.Select(c => c.Sequence), Is.EqualTo(core.Scaffolds.Select(c => c.Sequence)));

        var assembled = AlignmentTools.AssembleDeBruijnSpades(reads, null, pairedInsertSize: 300, pairedInsertSizeDeviation: 10, mode: "metaspades");
        var expected = Core.SequenceAssembler.AssembleDeBruijnSpades(reads, null, pairedLibrary: library, mode: Core.SpadesAssemblyMode.Meta);
        Assert.That(assembled.Contigs, Is.EqualTo(expected.Contigs));
    }

    [Test]
    public void PairInfo_Meta_TakesTheMetaDefaults_AndRefusesWhatSpadesPyRefuses()
    {
        var reads = Pairs();
        var tool = AlignmentTools.EstimateSpadesPairInfo(reads, null, [new SpadesLibraryInput(300, 10)], mode: "meta");
        Assert.That(tool.MinEdgeLengthForEstimation, Is.EqualTo(900), "min_edge_length_for_is_count, no N50 bound");
        Assert.That(() => AlignmentTools.EstimateSpadesPaths(reads, null, [new SpadesLibraryInput(300, 10)], careful: true, mode: "meta"), Throws.InstanceOf<ArgumentException>());
        Assert.That(() => AlignmentTools.AssembleDeBruijnSpades(reads, null, mode: "meta"), Throws.InstanceOf<ArgumentException>(), "one paired-end library is required");
    }
}
