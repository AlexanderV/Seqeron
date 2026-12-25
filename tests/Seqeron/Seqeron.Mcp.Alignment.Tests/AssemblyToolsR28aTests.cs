using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R28a (F2620-F2627): the <c>abyss_pe</c> parameters <c>bloomSize</c>, <c>bloomHashes</c>, <c>spacedSeed</c>, <c>singleKmer</c>, <c>aligner</c>, <c>cs</c> and
/// <c>contigsOnly</c> reach the pipeline (the values themselves are compared with the real binaries by the library tests).</summary>
[TestFixture]
public class AssemblyToolsR28aTests
{
    private static (string[] Reads1, string[] Reads2) Reads()
    {
        var random = new Random(28);
        var genome = new string(Enumerable.Range(0, 1500).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var starts = Enumerable.Range(0, (1500 - 300) / 3).Select(i => i * 3).ToList();
        return (starts.Select(i => genome.Substring(i, 80)).ToArray(), starts.Select(i => Rc(genome.Substring(i + 220, 80))).ToArray());
    }

    private static AbyssPeResult Library(string[] r1, string[] r2, AbyssPeOptions options) => SequenceAssembler.AbyssPe(r1.Zip(r2).ToList(), options);

    [Test]
    public void AbyssPe_BloomParameters_AreForwarded()
    {
        var (r1, r2) = Reads();
        string seed = new string('1', 10) + new string('0', 5) + new string('1', 10);
        var tool = AlignmentTools.AbyssPe(r1, r2, 25, s: 100, n: 2, bloomSize: "1M", bloomHashes: 3, spacedSeed: seed, allFiles: true);
        var library = Library(r1, r2, new AbyssPeOptions(25) { S = 100, N = 2, BloomSize = 1 << 20, BloomHashes = 3, SpacedSeed = seed });

        Assert.That(tool.Files!.ToDictionary(f => f.Name, f => f.Content), Is.EquivalentTo(library.Files));
        Assert.That(tool.Files!.Select(f => f.Name), Does.Contain("abyss-1-rr.fa").And.Not.Contain("coverage.hist"));
    }

    [Test]
    public void AbyssPe_SingleKmerAlignerColourSpaceAndContigsOnly_AreForwarded()
    {
        var (r1, r2) = Reads();
        var tool = AlignmentTools.AbyssPe(r1, r2, 25, s: 100, n: 2, singleKmer: 12, aligner: "kaligner", cs: true, contigsOnly: true, allFiles: true);
        var library = Library(r1, r2, new AbyssPeOptions(25) { S = 100, N = 2, SingleKmer = 12, Aligner = AbyssPeAligner.KAligner, Cs = true, ContigsOnly = true });

        Assert.That(tool.Files!.ToDictionary(f => f.Name, f => f.Content), Is.EquivalentTo(library.Files));
        Assert.That(tool.Scaffolds, Is.Empty);
        Assert.That(tool.Files!.Select(f => f.Name), Does.Contain("abyss-cs.fa").And.Not.Contain("abyss-5.fa"));
    }

    [Test]
    public void AbyssPe_UnknownAlignerOrByteSize_IsRejected()
    {
        var (r1, r2) = Reads();
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssPe(r1, r2, 25, aligner: "dida"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AbyssPe(r1, r2, 25, bloomSize: "1X"));
    }
}
