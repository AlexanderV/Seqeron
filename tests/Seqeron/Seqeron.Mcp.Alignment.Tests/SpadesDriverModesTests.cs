using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;
using Core = Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// MCP binding of the spades.py driver options (R16-WP10, F1390-F1399): <c>kSizes</c> omitted = <c>-k auto</c>, <c>mode</c> = default | sc | isolate, <c>coverageCutoff</c> = off | auto | value and
/// <c>disableRepeatResolution</c> delegate to <see cref="Core.SequenceAssembler"/>; the values themselves are locked against the real binary in the Genomics tests
/// (<c>SequenceAssembler_SpadesDriverModes_R16WP10_Tests</c>).
/// </summary>
[TestFixture]
public class SpadesDriverModesTests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    /// <summary>Paired reads of a 1500-base genome with 2 % substitutions (mates 2i, 2i + 1 of a 300-base fragment).</summary>
    private static string[] PairedReads(int seed, int rl = 100, int pairs = 160)
    {
        var rng = new Random(seed);
        string g = new(Enumerable.Range(0, 1500).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string Noisy(string r) => new(r.Select(c => rng.NextDouble() < 0.02 ? "ACGT".Replace(c.ToString(), "")[rng.Next(3)] : c).ToArray());
        var reads = new List<string>();
        for (int i = 0; i < pairs; i++)
        {
            int s = rng.Next(0, g.Length - 300);
            reads.Add(Noisy(g.Substring(s, rl)));
            reads.Add(Noisy(Rc(g.Substring(s + 300 - rl, rl))));
        }

        return reads.ToArray();
    }

    [Test]
    public void KSizesOmitted_IsTheDriverAutoList()
    {
        var reads = PairedReads(1, pairs: 640);        // F3900: deep enough for the coverage model at the largest default k
        var tool = AlignmentTools.AssembleDeBruijnSpades(reads);
        var core = Core.SequenceAssembler.AssembleDeBruijnSpades(reads, [21, 33, 55]);
        Assert.That(tool.Contigs, Is.EqualTo(core.Contigs));
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(reads, null).Contigs, Is.EqualTo(core.Contigs));
        // 150-base reads: the list gains 77
        var longReads = PairedReads(2, 150, 640);
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(longReads).Contigs, Is.EqualTo(Core.SequenceAssembler.AssembleDeBruijnSpades(longReads, [21, 33, 55, 77]).Contigs));
        // --sc keeps the short list
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(longReads, mode: "sc").Contigs,
            Is.EqualTo(Core.SequenceAssembler.AssembleDeBruijnSpades(longReads, [21, 33, 55], mode: Core.SpadesAssemblyMode.SingleCell).Contigs));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnSpades(["ACGTACGTACGTACGTACGT"]));
    }

    [Test]
    public void Mode_DelegatesToTheCorePresets()
    {
        var reads = PairedReads(3);
        foreach (var (name, mode) in new[] { ("sc", Core.SpadesAssemblyMode.SingleCell), ("isolate", Core.SpadesAssemblyMode.Isolate), ("default", Core.SpadesAssemblyMode.Default) })
        {
            var tool = AlignmentTools.AssembleDeBruijnSpades(reads, [21, 33], mode: name);
            var core = Core.SequenceAssembler.AssembleDeBruijnSpades(reads, [21, 33], mode: mode);
            Assert.That(tool.Contigs, Is.EqualTo(core.Contigs), name);
        }

        var sc = AlignmentTools.AssembleDeBruijnSpades(reads, [21, 33], careful: true, mode: "sc");
        Assert.That(sc.Contigs, Is.EqualTo(Core.SequenceAssembler.AssembleDeBruijnSpades(reads, [21, 33], careful: true, mode: Core.SpadesAssemblyMode.SingleCell).Contigs), "careful_mda_mode.info layer");
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(reads, [21, 33], mode: "isolate").Contigs, Is.EqualTo(AlignmentTools.AssembleDeBruijnSpades(reads, [21, 33], careful: true).Contigs), "isolate_mode.info = careful_mode.info");
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21, 33], careful: true, mode: "isolate"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21, 33], mode: "meta"));
    }

    [Test]
    public void CoverageCutoff_DelegatesToTheCore()
    {
        var reads = PairedReads(4);
        foreach (string text in new[] { "off", "auto", "3", "7.5" })
        {
            var tool = AlignmentTools.AssembleDeBruijnSpades(reads, [21, 33], coverageCutoff: text);
            var core = Core.SequenceAssembler.AssembleDeBruijnSpades(reads, [21, 33], coverageCutoff: Core.SpadesCoverageCutoff.Parse(text));
            Assert.That(tool.Contigs, Is.EqualTo(core.Contigs), text);
        }

        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21, 33], coverageCutoff: "-1"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21, 33], coverageCutoff: "high"));
    }

    [Test]
    public void PathExtendTool_DisableRepeatResolution_AndSingleCellPreset()
    {
        var reads = PairedReads(5);
        var libs = new[] { new SpadesLibraryInput(300, 20) };
        var coreLib = new[] { new Core.SpadesPairedLibrary(300, 20) };
        var noRr = AlignmentTools.EstimateSpadesPaths(reads, [21, 33], libs, disableRepeatResolution: true);
        var core = Core.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, [21, 33], coreLib, disableRepeatResolution: true);
        Assert.That(noRr.Scaffolds, Is.Empty);
        Assert.That(noRr.Contigs.Select(c => c.Sequence), Is.EqualTo(core.Contigs.Select(c => c.Sequence)));
        Assert.That(noRr.Contigs.All(c => c.Edges.Length == 1), Is.True);

        var sc = AlignmentTools.EstimateSpadesPaths(reads, null, libs, mode: "sc");
        var coreSc = Core.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, null, coreLib, mode: Core.SpadesAssemblyMode.SingleCell);
        Assert.That(sc.Contigs.Select(c => c.Sequence), Is.EqualTo(coreSc.Contigs.Select(c => c.Sequence)));
        Assert.That(sc.Scaffolds.Select(c => c.Sequence), Is.EqualTo(coreSc.Scaffolds.Select(c => c.Sequence)));

        var mp = new SpadesLibraryInput(3000, 200, "rf", null, "hq-mate-pairs");
        // R22b (F1843): --sc selects scaffolding_mode old; an hq-mate-pair library then adds no extender (spades_r22b_scmp_real.jsonl: 100 of 100 real spades 3.15.5 rows equal in the Genomics tests)
        var scMate = AlignmentTools.EstimateSpadesPaths(reads, [21, 33], [libs[0], mp], mode: "sc");
        var coreMate = Core.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, [21, 33], [coreLib[0], new Core.SpadesPairedLibrary(3000, 200, Core.SpadesLibraryOrientation.ReverseForward, null, Core.SpadesLibraryType.HighQualityMatePairs)], mode: Core.SpadesAssemblyMode.SingleCell);
        Assert.That(scMate.Scaffolds.Select(c => c.Sequence), Is.EqualTo(coreMate.Scaffolds.Select(c => c.Sequence)));
        Assert.That(scMate.UniqueEdgeStorages, Is.Empty, "scaffolding_mode old builds no unique-edge storage");
    }

    [Test]
    public void PathExtendTool_CoordinatedCoverage_AndSingleCellTrustedContigs_DelegateToTheCore()
    {
        // R22b (F1840, F1844): the new options reach the core; the values are locked against the real binary in the Genomics tests (SequenceAssembler_DeBruijnSpadesR22b_Tests)
        var reads = PairedReads(7);
        var libs = new[] { new SpadesLibraryInput(300, 20) };
        var coreLib = new[] { new Core.SpadesPairedLibrary(300, 20) };
        var tool = AlignmentTools.EstimateSpadesPaths(reads, [21, 33], libs, useCoordinatedCoverage: true, coordinatedCoverageMinPathLength: 10, coordinatedCoverageDelta: 0.4, coordinatedCoverageMaxEdgeLength: 200);
        var core = Core.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, [21, 33], coreLib,
            pathExtendOptions: new Core.SpadesPathExtendOptions { UseCoordinatedCoverage = true, CoordinatedCoverageMinPathLength = 10, CoordinatedCoverageDelta = 0.4, CoordinatedCoverageMaxEdgeLength = 200 });
        Assert.That(tool.Contigs.Select(c => c.Sequence), Is.EqualTo(core.Contigs.Select(c => c.Sequence)));
        Assert.That(tool.Scaffolds.Select(c => c.Sequence), Is.EqualTo(core.Scaffolds.Select(c => c.Sequence)));

        string contig = string.Concat(reads.Take(2).Select(r => r[..60]));
        var sc = AlignmentTools.EstimateSpadesPaths(reads, [21, 33], libs, mode: "sc", contigLibraries: [new SpadesContigLibraryInput([contig])]);
        var coreSc = Core.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, [21, 33], coreLib, mode: Core.SpadesAssemblyMode.SingleCell, contigLibraries: [new Core.SpadesContigLibrary([contig])]);
        Assert.That(sc.Scaffolds.Select(c => c.Sequence), Is.EqualTo(coreSc.Scaffolds.Select(c => c.Sequence)));
        Assert.That(sc.UniqueEdgeStorages, Is.Empty, "scaffolding_mode old builds no unique-edge storage");
    }

    [Test]
    public void PathExtendTool_MateLibrariesAlone_AreRejectedLikeSpadesPy()
    {
        var reads = PairedReads(8);
        var ex = Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateSpadesPaths(reads, [21, 33], [new SpadesLibraryInput(2000, 100, "rf", null, "mate-pairs")]))!;
        Assert.That(ex.Message, Does.Contain("you should specify at least one unpaired, paired-end, or high-quality mate-pairs library"));
    }

    [Test]
    public void PairInfoAndDistanceTools_TakeTheModePreset()
    {
        var reads = PairedReads(6, pairs: 640);
        var libs = new[] { new SpadesLibraryInput(300, 20) };
        var coreLib = new[] { new Core.SpadesPairedLibrary(300, 20) };
        var pi = AlignmentTools.EstimateSpadesPairInfo(reads, null, libs, mode: "sc");
        var corePi = Core.SequenceAssembler.AssembleDeBruijnSpadesPairInfo(reads, null, coreLib, mode: Core.SpadesAssemblyMode.SingleCell);
        Assert.That(pi.Edges.Select(e => e.Sequence), Is.EqualTo(corePi.Edges.Select(e => e.Sequence)));
        Assert.That(pi.Libraries[0].RawIndex.Length, Is.EqualTo(corePi.Libraries[0].RawIndex.Count), "raw_filter_threshold 0 under --sc");
        var de = AlignmentTools.EstimateSpadesDistances(reads, null, libs, coverageCutoff: "auto");
        var coreDe = Core.SequenceAssembler.AssembleDeBruijnSpadesDistances(reads, null, coreLib, coverageCutoff: Core.SpadesCoverageCutoff.Auto);
        Assert.That(de.PairInfo.Edges.Select(e => e.Sequence), Is.EqualTo(coreDe.PairInfo.Edges.Select(e => e.Sequence)));
    }
}
