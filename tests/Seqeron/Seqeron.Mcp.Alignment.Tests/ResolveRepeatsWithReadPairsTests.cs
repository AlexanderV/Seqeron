using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>Tests for <c>resolve_repeats_with_read_pairs</c> (R1-WP31): delegates to SequenceAssembler.ResolveRepeatsWithReadPairs (oracle: pebble_oracle.py).</summary>
[TestFixture]
public class ResolveRepeatsWithReadPairsTests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    [Test]
    public void Binding_DelegatesToCore_AndJoinsThroughRepeat()
    {
        var rng = new Random(5);
        string rep = Rand(rng, 40);
        string genome = Rand(rng, 70) + rep + Rand(rng, 70) + Rand(rng, 30) + Rand(rng, 70) + rep + Rand(rng, 70);
        var pairs = new List<ReadPairDto>();
        for (int i = 0; i < 560; i++)
        {
            int fl = Math.Max(60, 200 + rng.Next(-20, 21)), st = rng.Next(0, genome.Length - fl + 1);
            string frag = genome.Substring(st, fl);
            pairs.Add(new ReadPairDto(frag[..30], Rc(frag)[..30]));
        }

        double cov = pairs.Count * 2 * 16.0 / genome.Length;
        var r = AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 15, 200, 15, cov);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.ResolveRepeatsWithReadPairs(
            pairs.SelectMany(p => new[] { p.Read1, p.Read2 }).ToList(), Enumerable.Range(0, pairs.Count).Select(i => (2 * i, 2 * i + 1)).ToList(),
            15, 200, 15, cov);
        Assert.That(r.Contigs, Is.EqualTo(core));
        Assert.That(r.ContigCount, Is.EqualTo(core.Count));
        Assert.That(r.LongestContig, Is.GreaterThan(genome.Length - 10));
        Assert.That(AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 15, 200, 15, cov, minContigLength: 1000).Contigs, Is.Empty);
    }

    [Test]
    public void NodeGraphOption_DefaultsToTheNodeGraphForOddK_FalseSelectsTheEarlierModel_EvenKFallsBack()
    {
        // R9-WP1 (F760-F769): velvetNodeGraph / autoCoverageCutoff reach the core
        var rng = new Random(5);
        string rep = Rand(rng, 40);
        string genome = Rand(rng, 70) + rep + Rand(rng, 70) + Rand(rng, 30) + Rand(rng, 70) + rep + Rand(rng, 70);
        var pairs = new List<ReadPairDto>();
        for (int i = 0; i < 560; i++)
        {
            int fl = Math.Max(60, 200 + rng.Next(-20, 21)), st = rng.Next(0, genome.Length - fl + 1);
            string frag = genome.Substring(st, fl);
            pairs.Add(new ReadPairDto(frag[..30], Rc(frag)[..30]));
        }

        double cov = pairs.Count * 2 * 16.0 / genome.Length;
        var reads = pairs.SelectMany(p => new[] { p.Read1, p.Read2 }).ToList();
        var idx = Enumerable.Range(0, pairs.Count).Select(i => (2 * i, 2 * i + 1)).ToList();
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.ResolveRepeatsWithReadPairs(reads, idx, 15, 200, 15, cov, velvetGraph: true);
        var earlier = global::Seqeron.Genomics.Alignment.SequenceAssembler.ResolveRepeatsWithReadPairs(reads, idx, 15, 200, 15, cov, velvetGraph: false);
        Assert.That(AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 15, 200, 15, cov).Contigs, Is.EqualTo(core));
        Assert.That(AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 15, 200, 15, cov, velvetNodeGraph: true).Contigs, Is.EqualTo(core));
        Assert.That(AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 15, 200, 15, cov, velvetNodeGraph: false).Contigs, Is.EqualTo(earlier));
        Assert.That(AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 16, 200, 15, cov).Contigs,
            Is.EqualTo(global::Seqeron.Genomics.Alignment.SequenceAssembler.ResolveRepeatsWithReadPairs(reads, idx, 16, 200, 15, cov, velvetGraph: false)),
            "an even k keeps the earlier model by default (velveth needs an odd k)");
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 16, 200, 15, cov, velvetNodeGraph: true));
        var auto = global::Seqeron.Genomics.Alignment.SequenceAssembler.ResolveRepeatsWithReadPairs(reads, idx, 15, 200, 15, cov, velvetGraph: true, autoCoverageCutoff: true);
        Assert.That(AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 15, 200, 15, cov, autoCoverageCutoff: true).Contigs, Is.EqualTo(auto));
    }

    [Test]
    public void Validation()
    {
        var p = new[] { new ReadPairDto("ACGTACGT", "ACGTACGT") };
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs(null!, 7, 200, 15, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithReadPairs(p, 1, 200, 15, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithReadPairs(p, 7, 0, 15, 10));
    }
}
