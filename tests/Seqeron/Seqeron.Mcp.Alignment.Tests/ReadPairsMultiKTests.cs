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

    [Test]
    public void AssembleDeBruijnMultiK_IdbaOptions_DelegateToCore()
    {
        // R4-WP9a: hash-graph edges, read correction and the first-iteration hash graph are options of the core call
        var rng = new Random(19);
        string g = Rand(rng, 300);
        var reads = new List<string>();
        for (int s = 0; s + 60 <= g.Length; s += 2)
        {
            var c = g.Substring(s, 60).ToCharArray();
            if (s == 100) c[30] = c[30] == 'A' ? 'C' : 'A';
            reads.Add(new string(c));
        }

        foreach (var (edges, correct, first) in new[] { (true, true, false), (false, false, false), (true, false, true), (false, true, true) })
        {
            var r = AlignmentTools.AssembleDeBruijnMultiK(reads.ToArray(), [13, 21], minContigLength: 30, clipTips: false, removeBubbles: false,
                readAdjacencyEdges: edges, correctReads: correct, similar: 0.9, maxMismatch: 2, seedKmerSize: 20, firstIterationHashGraph: first, minCount: 2);
            var expected = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnMultiK(reads, [13, 21], 30, 1, true, false, false, 0,
                edges, correct, new global::Seqeron.Genomics.Alignment.IdbaCorrectionOptions(0.9, 2, 20), first, 2);
            Assert.That(r.Contigs, Is.EqualTo(expected.Contigs), $"edges={edges} correct={correct} first={first}");
        }

        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnMultiK(reads.ToArray(), [13, 21], minCount: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnMultiK(reads.ToArray(), [13, 21], similar: 0));
    }

    [Test]
    public void AssembleDeBruijnMultiK_IdbaContigGraphOptions_DelegateToCore()
    {
        // R4-WP9b: the contig-graph / local-assembler options map one-to-one onto IdbaContigGraphOptions
        var rng = new Random(23);
        string g = Rand(rng, 500);
        var reads = new List<string>();
        for (int s = 0; s + 200 <= g.Length; s += 7)
        {
            string frag = g.Substring(s, 200);
            string rev = new(frag.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
            reads.Add(frag.Substring(0, 60));
            reads.Add(rev.Substring(0, 60));
        }

        foreach (var (bubble, coverage, local) in new[] { (true, true, true), (false, true, true), (true, false, false), (false, false, true) })
        {
            var r = AlignmentTools.AssembleDeBruijnMultiK(reads.ToArray(), [15, 25], minContigLength: 40, correctReads: true, similar: 0.9, maxMismatch: 2, seedKmerSize: 20,
                idbaContigGraph: true, idbaBubble: bubble, idbaCoverage: coverage, idbaLocalAssembly: local, idbaInnerMinK: 11, idbaInnerStep: 4);
            var expected = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnMultiK(reads, [15, 25], 40, 1, true, true, true, 0,
                true, true, new global::Seqeron.Genomics.Alignment.IdbaCorrectionOptions(0.9, 2, 20), false, 2,
                new global::Seqeron.Genomics.Alignment.IdbaContigGraphOptions(bubble, coverage, local, 11, 4));
            Assert.That(r.Contigs, Is.EqualTo(expected.Contigs), $"bubble={bubble} coverage={coverage} local={local}");
        }

        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnMultiK(reads.ToArray(), [15, 25], idbaContigGraph: true, idbaInnerMinK: 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnMultiK(reads.ToArray(), [15, 25], idbaContigGraph: true, idbaInnerStep: 0));
    }
}
