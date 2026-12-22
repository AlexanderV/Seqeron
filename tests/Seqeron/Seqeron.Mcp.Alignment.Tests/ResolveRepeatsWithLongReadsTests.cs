using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>Tests for <c>resolve_repeats_with_long_reads</c> (R4-WP7a): delegates to SequenceAssembler.ResolveRepeatsWithLongReads (oracle: rockband_oracle.py).</summary>
[TestFixture]
public class ResolveRepeatsWithLongReadsTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    [Test]
    public void Binding_DelegatesToCore_AndJoinsThroughRepeat()
    {
        var rng = new Random(11);
        string rep = Rand(rng, 60);
        string genome = Rand(rng, 110) + rep + Rand(rng, 110) + Rand(rng, 70) + Rand(rng, 110) + rep + Rand(rng, 110);
        var shortReads = new List<string>();
        for (int p = 0; p + 50 <= genome.Length; p += 4) shortReads.Add(genome.Substring(p, 50));
        var longReads = new List<string>();
        for (int p = 0; p + 220 <= genome.Length; p += 20) longReads.Add(genome.Substring(p, 220));
        double cov = (shortReads.Count * 36.0 + longReads.Count * 206.0) / genome.Length;

        var r = AlignmentTools.ResolveRepeatsWithLongReads(longReads.ToArray(), 15, cov, shortReads.ToArray());
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.ResolveRepeatsWithLongReads(shortReads, longReads, 15, cov);
        Assert.That(r.Contigs, Is.EqualTo(core));
        Assert.That(r.ContigCount, Is.EqualTo(core.Count));
        Assert.That(r.LongestContig, Is.GreaterThan(genome.Length - 10));
        Assert.That(AlignmentTools.ResolveRepeatsWithLongReads(longReads.ToArray(), 15, cov, shortReads.ToArray(), minContigLength: 10000).Contigs, Is.Empty);
        // the multiplicity cut-off reaches the core (on the node graph a high cut-off no longer keeps the repeat open: Pebble's single-read round also projects the long reads, run2.c)
        Assert.That(AlignmentTools.ResolveRepeatsWithLongReads(longReads.ToArray(), 15, cov, shortReads.ToArray(), longMultCutoff: 100000).Contigs,
            Is.EqualTo(global::Seqeron.Genomics.Alignment.SequenceAssembler.ResolveRepeatsWithLongReads(shortReads, longReads, 15, cov, 100000)));
    }

    [Test]
    public void Validation()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithLongReads(null!, 7, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithLongReads(["ACGTACGT"], 1, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithLongReads(["ACGTACGT"], 7, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithLongReads(["ACGTACGT"], 7, 10, null, -1));
    }
}
