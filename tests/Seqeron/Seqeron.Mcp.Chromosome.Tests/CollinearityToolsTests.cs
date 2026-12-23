using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// Tests for the MCScanX tools. The one-genome data and the expected values are those of ChromosomeAnalyzer_Synteny_Tests
/// (MCScanX -b 1, tools/review/oracles/B19/synt_mcscanx_oracle.py).
/// </summary>
[TestFixture]
public class CollinearityToolsTests
{
    private static readonly List<GeneLocation> OneGenome =
    [
        .. Enumerable.Range(0, 70).Select(i => new GeneLocation("at1", i * 1000, $"a{i:00}")),
        .. Enumerable.Range(0, 40).Select(i => new GeneLocation("at2", i * 1000, $"b{i:00}")),
    ];

    private static readonly List<GenePair> Homologues =
    [
        .. Enumerable.Range(0, 10).Where(i => i != 5).Select(i => new GenePair($"a{i:00}", $"a{i + 30:00}")),
        .. Enumerable.Range(2, 10).Select(i => new GenePair($"b{i + 8:00}", $"a{i:00}")),
        .. Enumerable.Range(44, 10).Select(i => new GenePair($"a{i:00}", $"a{109 - i:00}")),
        .. Enumerable.Range(15, 12).Select(i => new GenePair($"a{i + 1:00}", $"a{i:00}")),
    ];

    private static readonly List<OrthologPair> Paralogs = Homologues.ConvertAll(h =>
    {
        GeneLocation a = OneGenome.Single(g => g.Gene == h.Gene1), b = OneGenome.Single(g => g.Gene == h.Gene2);
        return new OrthologPair(a.Chromosome, a.Start, a.Start + 500, a.Gene, b.Chromosome, b.Start, b.Start + 500, b.Gene);
    });

    private static OrthologPair Pair(int i, int j) => new("1", i * 1000, i * 1000 + 500, $"g{i}", "A", j * 1000, j * 1000 + 500, $"h{j}");

    private static List<GeneLocation> Genes(string chromosome, string prefix) =>
        Enumerable.Range(0, 60).Select(i => new GeneLocation(chromosome, i * 1000, $"{prefix}{i}")).ToList();

    [Test]
    public void FindCollinearBlocks_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.FindCollinearBlocks(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCollinearBlocks([Pair(0, 0)], matchScore: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCollinearBlocks([Pair(0, 0)], matchSize: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCollinearBlocks([Pair(0, 0)], gapPenalty: 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCollinearBlocks([Pair(0, 0)], maxGaps: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCollinearBlocks([Pair(0, 0)], maxEValue: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCollinearBlocks([Pair(0, 0)], overlapWindow: -1));
        Assert.That(ChromosomeTools.FindCollinearBlocks([]).Items, Is.Empty);
    }

    [Test]
    public void FindCollinearBlocks_Binding_InvokesSuccessfully()
    {
        // Ten pairs, 26 other genes, ten pairs: one gene more than MCScanX allows.
        var pairs = Enumerable.Range(0, 20).Select(i => i < 10 ? i : i + 26).Select(i => Pair(i, i)).ToList();

        Assert.That(ChromosomeTools.FindCollinearBlocks(pairs).Items.Select(b => (b.GenePairs.Count, b.Score)), Is.EqualTo(new[] { (20, 1000.0) }));
        Assert.That(ChromosomeTools.FindCollinearBlocks(pairs, Genes("1", "g"), Genes("A", "h")).Items.Select(b => b.GenePairs.Count),
            Is.EqualTo(new[] { 10, 10 }));
        Assert.That(ChromosomeTools.FindCollinearBlocks(pairs, Genes("1", "g"), Genes("A", "h"), maxGaps: 26).Items.Single().Score,
            Is.EqualTo(1000 - 26), "one point per intervening gene");
    }

    [Test]
    public void FindCollinearBlocksWithinGenome_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.FindCollinearBlocksWithinGenome(null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindCollinearBlocksWithinGenome([new("1", 5, 4, "a", "1", 7, 9, "b")]));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindCollinearBlocksWithinGenome(Paralogs, OneGenome, matchSize: 0));
    }

    [Test]
    public void FindCollinearBlocksWithinGenome_Binding_InvokesSuccessfully()
    {
        var blocks = ChromosomeTools.FindCollinearBlocksWithinGenome(Paralogs, OneGenome).Items;

        Assert.That(blocks.Select(b => (b.Block.Species1Chromosome, b.Block.Species2Chromosome, b.Block.Strand, b.Score, b.GenePairs.Count)),
            Is.EqualTo(new[] { ("at1", "at1", '+', 449.0, 9), ("at1", "at1", '-', 500.0, 10), ("at1", "at2", '+', 500.0, 10) }));
        Assert.That(blocks[0].GenePairs[0], Is.EqualTo(new GenePair("a00", "a30")));
        Assert.That(blocks[0].EValue, Is.EqualTo(1.6e-9).Within(0.05e-9));
    }

    [Test]
    public void AlignCollinearBlocks_Schema_ValidatesCorrectly()
    {
        var blocks = ChromosomeTools.FindCollinearBlocksWithinGenome(Paralogs, OneGenome).Items;
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.AlignCollinearBlocks(null!, OneGenome));
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.AlignCollinearBlocks(blocks, null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AlignCollinearBlocks(blocks, OneGenome.Skip(1).ToList()));
    }

    [Test]
    public void AlignCollinearBlocks_Binding_InvokesSuccessfully()
    {
        var blocks = ChromosomeTools.FindCollinearBlocksWithinGenome(Paralogs, OneGenome).Items;

        var rows = ChromosomeTools.AlignCollinearBlocks(blocks, OneGenome).Items.ToDictionary(r => r.Gene);

        Assert.That(rows, Has.Count.EqualTo(OneGenome.Count));
        Assert.That((rows["a00"].Depth, rows["a02"].Depth, rows["a20"].Depth), Is.EqualTo((1, 2, 0)));
        Assert.That(rows["a02"].Columns.Select(c => c?.Partner), Is.EqualTo(new[] { "a32", "b10" }));
        Assert.That(rows["a05"].Columns.Select(c => (c is null, c?.Partner)), Is.EqualTo(new[] { (false, null), (false, "b13") }), "inside the first block, without a partner");
    }

    [Test]
    public void FindTandemPairs_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.FindTandemPairs(null!, OneGenome));
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.FindTandemPairs(Homologues, null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindTandemPairs([new("a00", "x")], OneGenome));
    }

    [Test]
    public void FindTandemPairs_Binding_InvokesSuccessfully()
    {
        Assert.That(ChromosomeTools.FindTandemPairs(Homologues, OneGenome).Items,
            Is.EqualTo(Enumerable.Range(15, 12).Select(i => new GenePair($"a{i + 1:00}", $"a{i:00}"))));
        Assert.That(ChromosomeTools.FindTandemPairs([new("a69", "b00")], OneGenome).Items, Is.Empty, "ends of two chromosomes");
    }
}
