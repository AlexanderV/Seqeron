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
}
