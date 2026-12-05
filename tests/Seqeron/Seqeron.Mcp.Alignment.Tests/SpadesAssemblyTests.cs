using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// Tests for <c>assemble_de_bruijn_spades</c> (R4-WP9c, A21-32): the wrapper delegates to SequenceAssembler.AssembleDeBruijnSpades
/// (oracle: tools/review/oracles/B10/spades_oracle.py, core tests in SequenceAssembler_DeBruijnSpades_Tests).
/// </summary>
[TestFixture]
public class SpadesAssemblyTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    [Test]
    public void AssembleDeBruijnSpades_Binding_DelegatesToCore()
    {
        var rng = new Random(31);
        string g = Rand(rng, 240);
        var reads = Enumerable.Range(0, 40).Select(i => g.Substring(i * 5, 40)).ToArray();
        var r = AlignmentTools.AssembleDeBruijnSpades(reads, [13, 21], coverageBound: 2.0, meanCoverage: 12.0, careful: true, minContigLength: 20);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [13, 21], 2.0, 12.0, true, 20);
        Assert.That(r.Contigs, Is.EqualTo(core.Contigs));
        Assert.That(r.TotalReads, Is.EqualTo(40));
        Assert.That(r.N50, Is.EqualTo(core.N50));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(reads, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnSpades(reads, [12]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21, 13]));
    }

    [Test]
    public void AssembleDeBruijnSpades_Binding_PassesSimplificationOptions()
    {
        var rng = new Random(32);
        string g = Rand(rng, 120);
        string pal = Rand(rng, 20);
        string rcPal = new(pal.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        g = Rand(rng, 60) + pal + rcPal + Rand(rng, 60);
        var reads = Enumerable.Range(0, 40).Select(i => g.Substring(i * 3, 40)).ToArray();
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions
            {
                ParallelBulgeRemover = false, BulgeBufferSize = 3, BulgeBufferCoverageDifference = 1.0, BulgeBufferRelativeCoverageDifference = 0.1,
                DisruptSelfConjugateEdges = false, MaxRepeatLength = 5, UseCoverageThreshold = true, CoverageThreshold = 1.0,
                RelativeCoverageEcRemover = true, RelativeCoverageEcMaxLength = 40, RelativeCoverageEcRatio = 1.0, EarlyTipClipper = true, EarlyTipLengthBound = 7, BulgeMinIdentity = 0.9, FinalBulgeRemover = true, SubspeciesBulgeRemover = true, LowCoverageEdgeRemover = true, LowCoverageEdgeThreshold = 2.0, HiddenEcRemover = true, HiddenEcUniquenessLength = 30, HiddenEcUnreliabilityThreshold = 2.0, HiddenEcRelativeThreshold = 3.0,
            });
        var r = AlignmentTools.AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, false, 3, 1.0, 0.1, false, 5, true, 1.0, true, 40, 1.0, true, 7, 0.9, true, 30, 2.0, 3.0, true, true, true, 2.0);
        Assert.That(r.Contigs, Is.EqualTo(core.Contigs));
        // null bounds = the coverage model
        var viaModel = AlignmentTools.AssembleDeBruijnSpades(reads, [15]);
        var coreModel = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [15]);
        Assert.That(viaModel.Contigs, Is.EqualTo(coreModel.Contigs));
    }

    [Test]
    public void FitSpadesCoverageModel_Binding_DelegatesToCore()
    {
        var rng = new Random(33);
        string g = Rand(rng, 2000);
        var reads = Enumerable.Range(0, 2400).Select(_ => { int p = rng.Next(0, g.Length - 50 + 1); return g.Substring(p, 50); }).ToArray();
        var hist = global::Seqeron.Genomics.Alignment.SequenceAssembler.SpadesKmerCoverageHistogram(reads, 21).ToArray();
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.FitSpadesKmerCoverageModel(hist);
        var fromHist = AlignmentTools.FitSpadesCoverageModel(histogram: hist);
        Assert.That(fromHist.Fitted, Is.EqualTo(core.Fitted));
        Assert.That(fromHist.EcBound, Is.EqualTo(core.EcBound));
        Assert.That(fromHist.EstimatedMean, Is.EqualTo(core.EstimatedMean));
        Assert.That(fromHist.GenomeSize, Is.EqualTo(core.GenomeSize));
        Assert.That(fromHist.Histogram, Is.EqualTo(hist));
        var fromReads = AlignmentTools.FitSpadesCoverageModel(reads: reads, k: 21);
        Assert.That(fromReads.Histogram, Is.EqualTo(hist));
        Assert.That(fromReads.EcBound, Is.EqualTo(core.EcBound));
        var tooSmall = AlignmentTools.FitSpadesCoverageModel(histogram: new long[] { 3, 2, 1 });
        Assert.That(tooSmall.Fitted, Is.False);
        Assert.Throws<ArgumentException>(() => AlignmentTools.FitSpadesCoverageModel());
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.FitSpadesCoverageModel(reads: reads, k: 20));
    }
}
