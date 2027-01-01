using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// B10 P39: consecutive mates need an even number of reads, as spades.py (3.15.5) stops with "Unequal number of read-pairs"
/// (tools/review/oracles/B10/spades_unequal_mates.sh); explicit readIndices stay the way to pass unpaired reads.
/// Also the sample k-mer counts of analyze_spades_series must not be negative.
/// </summary>
[TestFixture]
public class SpadesUnequalMatesTests
{
    private static string[] OddReads(int count = 7)
    {
        var random = new Random(2);
        string genome = new(Enumerable.Range(0, 400).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        return Enumerable.Range(0, count).Select(i => genome.Substring(i * 20, 60)).ToArray();
    }

    private static void AssertUnequal(TestDelegate call)
        => Assert.That(call, Throws.ArgumentException.With.Message.Contains("Unequal number of read-pairs"));

    [Test]
    public void OddConsecutiveMates_AreRejected_ByEveryPairedEntryPoint()
    {
        var reads = OddReads();
        var samples = new[] { new Dictionary<string, long> { ["ACGTACGTACGTACGTACGTA"] = 10 } };
        Assert.Multiple(() =>
        {
            AssertUnequal(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21], pairedInsertSize: 300));
            AssertUnequal(() => AlignmentTools.AssembleSpadesRna(reads, libraries: [new SpadesLibraryInput(300)]));
            AssertUnequal(() => AlignmentTools.AnalyzeSpadesSeries(reads, 21, 100, 1000, samples, libraries: [new SpadesLibraryInput(300)]));
            AssertUnequal(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21], pairedInsertSize: 300, additionalLibraries: [new SpadesLibraryInput(500, 0, "fr", [0, 1])]));
        });
    }

    [Test]
    public void OddReads_WithExplicitPairs_AreAccepted()
    {
        var reads = OddReads();
        Assert.DoesNotThrow(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21], pairedInsertSize: 300, pairedReadIndices: [0, 1, 2, 3, 4, 5], coverageBound: 0, meanCoverage: 0));
    }

    [Test]
    public void SeriesAnalysis_NegativeSampleCount_IsRejected()
    {
        var samples = new[] { new Dictionary<string, long> { ["ACGTACGTACGTACGTACGTA"] = -1 } };
        Assert.That(() => AlignmentTools.AnalyzeSpadesSeries(OddReads(6), 21, 100, 1000, samples),
            Throws.ArgumentException.With.Message.Contains("negative"));
    }
}
