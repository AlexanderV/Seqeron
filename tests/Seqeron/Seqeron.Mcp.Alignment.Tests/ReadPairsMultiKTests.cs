using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// Tests for <c>build_scaffold_links_from_pairs</c> and <c>assemble_de_bruijn_multik</c> (R1-WP27b): the wrappers delegate to
/// SequenceAssembler.BuildScaffoldLinksFromPairs / AssembleDeBruijnMultiK (oracles: readpairs_oracle.py, multik_oracle.py).
/// </summary>
[TestFixture]
public class ReadPairsMultiKTests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    [Test]
    public void BuildScaffoldLinksFromPairs_Binding_DelegatesToCore()
    {
        var rng = new Random(2);
        string a = Rand(rng, 300), b = Rand(rng, 300), genome = a + Rand(rng, 40) + b;
        var pairs = Enumerable.Range(0, 12).Select(i =>
        {
            int s = 200 + i * 5;
            return new ReadPairDto(genome.Substring(s, 40), Rc(genome.Substring(s + 250 - 40, 40)));
        }).ToArray();

        var r = AlignmentTools.BuildScaffoldLinksFromPairs([a, b], pairs, 250, 25);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.BuildScaffoldLinksFromPairs(
            [a, b], pairs.Select(p => (p.Read1, p.Read2)).ToList(), 250, 25);

        Assert.That(r.Links, Has.Length.EqualTo(1));
        Assert.That(r.Links.Select(l => (l.Contig1, l.Contig2, l.Weight)), Is.EqualTo(core.Select(l => (l.Contig1, l.Contig2, l.Weight))));
        Assert.That(r.Links[0].Weight, Is.EqualTo(12));
        Assert.That(AlignmentTools.BuildScaffoldLinksFromPairs([a, b], pairs, 250, 25, minLinks: 13).Links, Is.Empty);
    }

    [Test]
    public void BuildScaffoldLinksFromPairs_Validation()
    {
        var p = new[] { new ReadPairDto("ACGT", "ACGT") };
        Assert.Throws<ArgumentException>(() => AlignmentTools.BuildScaffoldLinksFromPairs(null!, p, 300, 30));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BuildScaffoldLinksFromPairs(["ACGTACGT"], null!, 300, 30));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BuildScaffoldLinksFromPairs(["ACGTACGT"], p, 300, 30, orientation: "XX"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.BuildScaffoldLinksFromPairs(["ACGTACGT"], p, 0, 30));
    }

    [Test]
    public void AssembleDeBruijnMultiK_Binding_DelegatesToCore()
    {
        var rng = new Random(9);
        string g = Rand(rng, 150);
        var reads = Enumerable.Range(0, 36).Select(i => g.Substring(i * 3, 40)).ToArray();
        var r = AlignmentTools.AssembleDeBruijnMultiK(reads, [11, 19], minContigLength: 0, clipTips: false, removeBubbles: false);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnMultiK(reads, [11, 19], 0, 1, true, false, false);
        Assert.That(r.Contigs, Is.EqualTo(core.Contigs));
        Assert.That(r.TotalReads, Is.EqualTo(36));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnMultiK(reads, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnMultiK(reads, [19, 11]));
    }
}
