using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// Tests for <c>find_syntenic_blocks_assemblies</c>. GenomeAssemblyAnalyzer.FindSyntenicBlocks anchors
/// shared k-mers between two assemblies and clusters them into blocks, flagging inversions. Identical
/// assemblies yield a forward (non-inverted) block spanning the shared sequence.
/// </summary>
[TestFixture]
public class FindSyntenicBlocksAssembliesTests
{
    private static string Rand(int seed, int len)
    {
        var r = new Random(seed);
        var b = new[] { 'A', 'C', 'G', 'T' };
        var a = new char[len];
        for (int i = 0; i < len; i++) a[i] = b[r.Next(4)];
        return new string(a);
    }

    [Test]
    public void FindSyntenicBlocksAssemblies_Schema_ValidatesCorrectly()
    {
        var a = new List<NamedSequence> { new("s1", Rand(7, 5000)) };
        Assert.DoesNotThrow(() => ChromosomeTools.FindSyntenicBlocksAssemblies(a, a));
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.FindSyntenicBlocksAssemblies(null!, a));
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.FindSyntenicBlocksAssemblies(a, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindSyntenicBlocksAssemblies(a, a, minBlockSize: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindSyntenicBlocksAssemblies(a, a, kmerSize: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindSyntenicBlocksAssemblies(a, a, maxGap: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindSyntenicBlocksAssemblies(a, a, diagonalDifference: -1));
    }

    [Test]
    public void FindSyntenicBlocksAssemblies_IdenticalAssemblies_ForwardBlock()
    {
        var a = new List<NamedSequence> { new("s1", Rand(7, 5000)) };
        var result = ChromosomeTools.FindSyntenicBlocksAssemblies(a, a, 1000, 21);

        Assert.That(result.Items, Has.Count.EqualTo(1));
        var b = result.Items[0];
        Assert.Multiple(() =>
        {
            Assert.That(b.Seq1, Is.EqualTo("s1"));
            Assert.That(b.Seq2, Is.EqualTo("s1"));
            Assert.That(b.Start1, Is.EqualTo(0));
            Assert.That(b.End1, Is.EqualTo(4999));
            Assert.That(b.Start2, Is.EqualTo(0));
            Assert.That(b.End2, Is.EqualTo(4999));
            Assert.That(b.IsInverted, Is.False);
        });
    }

    [Test]
    public void FindSyntenicBlocksAssemblies_InvertedSegment_IsFlaggedAndOptionsForwarded()
    {
        // query = A + RC(B) + C with 150-bp random segments (oracle compare_oracle.py: [0,149] +, [150,299] −, [300,449] +).
        const string a = "CTGTTTCTGTCCATTAGGTGCAGGTATAGGACACCTCACTTCTCCATCGTTTTGATTGCGTGAATCTCTGGGGAAGTTTTCTGGTTACGTGCTGGCGGATACACCCGCCCGGGCCTGAAAACGTTGTGACATTCCATTATCGGACTATCT";
        const string b = "TAACCTGAACGATGAGCACTAGGTATCGTGCTTCGATATTGCCGTATGGAGGGGGTGGGGCTCGGCATAGATACAAAGAACCTGAGCCGATAACCTATTCTTAGCCTCCACGGTAGTCCTGTCCCTTTGGGCGAACTACTGGGCGCTAAT";
        const string c = "TACACTTCCGATGAACATAAGCAAAGGCCAGTGAGAGCCCCGACCCTGGGATATCGCCTAAAGATGGAGTAGGGGTAAACTTGGAAGGACGTCGGTCCTCGGACTCTGTGTGGTGATAAAGCGGGGTGCGTGCTCCGTGTCACGTTGCCG";
        string rcB = new string(b.Reverse().Select(ch => ch switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var asm1 = new List<NamedSequence> { new("r", a + b + c) };
        var asm2 = new List<NamedSequence> { new("q", a + rcB + c) };
        var items = ChromosomeTools.FindSyntenicBlocksAssemblies(asm1, asm2, 65, 20).Items;
        Assert.That(items.Select(i => (i.Start1, i.End1, i.Start2, i.End2, i.IsInverted)), Is.EqualTo(new[]
        {
            (0, 149, 0, 149, false), (150, 299, 150, 299, true), (300, 449, 300, 449, false),
        }));
        // diagonal/gap options are forwarded: --mum gives the same blocks for unique sequences
        var both = ChromosomeTools.FindSyntenicBlocksAssemblies(asm1, asm2, 65, 20, uniqueInBoth: true).Items;
        Assert.That(both, Has.Count.EqualTo(3));
    }

    [Test]
    public void FindSyntenicBlocksAssemblies_Defaults_AreNucmerDefaults()
    {
        // nucmer -c 65 -l 20: a 150-bp identical sequence is a block without passing any option (old default 1000 gave none).
        var a = new List<NamedSequence> { new("s1", Rand(11, 150)) };
        var items = ChromosomeTools.FindSyntenicBlocksAssemblies(a, a).Items;
        Assert.That(items.Select(i => (i.Start1, i.End1, i.Start2, i.End2, i.IsInverted)), Is.EqualTo(new[] { (0, 149, 0, 149, false) }));
    }
}
