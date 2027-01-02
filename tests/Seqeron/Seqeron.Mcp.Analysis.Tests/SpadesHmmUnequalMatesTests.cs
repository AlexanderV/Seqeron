using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>B10 P39: assemble_spades_hmm rejects an odd number of consecutive mates, as spades.py does (insertSize or libraries without readIndices).</summary>
[TestFixture]
public class SpadesHmmUnequalMatesTests
{
    [Test]
    public void AssembleSpadesHmm_OddConsecutiveMates_AreRejected()
    {
        var random = new Random(2);
        string genome = new(Enumerable.Range(0, 400).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        var reads = Enumerable.Range(0, 7).Select(i => genome.Substring(i * 20, 60)).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, dnaQueries: ">q\n" + genome[..60], libraries: [new SpadesLibraryInput(300)], kSizes: [21]),
                Throws.ArgumentException.With.Message.Contains("Unequal number of read-pairs"));
            Assert.That(() => AnalysisTools.AssembleSpadesHmm(reads, dnaQueries: ">q\n" + genome[..60], insertSize: 300, kSizes: [21]),
                Throws.ArgumentException.With.Message.Contains("consecutive mates"));
        });
    }
}
