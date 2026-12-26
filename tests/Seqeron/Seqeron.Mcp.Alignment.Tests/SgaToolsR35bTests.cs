using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>B10 R35b: MCP surface of <c>sga_rmdup</c>, <c>sga_fm_merge</c>, <c>sga_correct</c>, <c>sga_scaffold</c> and <c>sga_scaffold2fasta</c>: each tool equals its library call
/// (the library calls are compared with real sga 0.10.15 in SequenceAssembler_SgaTools_R35b_Tests).</summary>
[TestFixture]
public class SgaToolsR35bTests
{
    private static string Dna(int seed, int n)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    [Test]
    public void SgaRmdup_RemovesTheCopyAndTheSubstring()
    {
        string a = Dna(1, 60);
        var got = AlignmentTools.SgaRmdup([a, a, a[5..40], Dna(2, 60)], ["x", "y", "z", "w"]);
        Assert.Multiple(() =>
        {
            Assert.That(got.ReadIds, Is.EqualTo(new[] { "x", "w" }));
            Assert.That(got.NumDuplicates, Is.EqualTo(new[] { 2, 1 }));
            Assert.That((got.SubstringRemoved, got.IdenticalRemoved), Is.EqualTo((1, 1)));
            Assert.That(got.Fasta, Does.StartWith(">x x NumDuplicates=2\n" + a + "\n"));
        });
    }

    [Test]
    public void SgaFmMerge_JoinsTheTilingReads()
    {
        string g = Dna(3, 200);
        string[] reads = [g[..100], g[40..140], g[80..180], g[100..]];
        var got = AlignmentTools.SgaFmMerge(reads, 30);
        Assert.That(got.Sequences, Has.Length.EqualTo(1));
        Assert.That(got.Sequences[0].Length, Is.EqualTo(200));
    }

    [Test]
    public void SgaCorrect_FixesTheSingleError_AndRejectsUnknownAlgorithms()
    {
        string g = Dna(4, 60);
        string bad = g[..30] + (g[30] == 'A' ? 'C' : 'A') + g[31..];
        var reads = Enumerable.Repeat(g, 6).Append(bad).ToArray();
        var got = AlignmentTools.SgaCorrect(reads, kmerLength: 15);
        Assert.Multiple(() =>
        {
            Assert.That(got.Reads, Is.All.EqualTo(g));
            Assert.That(got.KmerPassedCount, Is.EqualTo(7));
            Assert.That(got.Metrics, Is.Null);
            Assert.Throws<ArgumentException>(() => AlignmentTools.SgaCorrect(reads, algorithm: "thread"));
            Assert.Throws<ArgumentException>(() => AlignmentTools.SgaCorrect(reads, qualities: ["I"]));
        });
    }

    [Test]
    public void SgaScaffold_AndScaffold2Fasta_JoinTwoContigs()
    {
        string a = Dna(5, 300), b = Dna(6, 200);
        var got = AlignmentTools.SgaScaffold([a, b], ["a", "b"], ["a b+,40,10,5 ;\nb ; a+,40,10,5\n"]);
        Assert.That(got.Scaffolds, Is.EqualTo("a\tb,40,5,0,0,D\n").Or.EqualTo("b\ta,40,5,1,0,D\n"));
        var fasta = AlignmentTools.SgaScaffold2Fasta(got.Scaffolds, [a, b], ["a", "b"]);
        Assert.Multiple(() =>
        {
            Assert.That(fasta.Fasta.Replace("\n", ""), Does.Contain(a[^20..] + new string('N', 40) + b[..20]));
            Assert.That(fasta.Fasta, Does.StartWith(">scaffold-0 540\n"));
            Assert.Throws<ArgumentException>(() => AlignmentTools.SgaScaffold([a], ["a"]));
            Assert.Throws<ArgumentException>(() => AlignmentTools.SgaScaffold2Fasta("zz\n", [a], ["a"]));
        });
    }
}
