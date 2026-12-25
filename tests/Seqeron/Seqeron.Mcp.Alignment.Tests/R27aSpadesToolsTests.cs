using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>MCP binding of B10 R27a: assemble_de_bruijn_spades careful = the mismatch corrector; single-read libraries (--s1 --s2) and pairedSeparateSingleReads delegate to <c>SequenceAssembler</c>.</summary>
[TestFixture]
public class R27aSpadesToolsTests
{
    private static string[] Reads(int seed)
    {
        var rng = new Random(seed);
        string repeat = Rand(rng, 40), genome = Rand(rng, 200) + repeat + Rand(rng, 200) + repeat + Rand(rng, 200);
        var reads = new List<string>();
        for (int p = 0; p + 100 <= genome.Length; p += 3) reads.Add(genome.Substring(p, 100));
        return reads.ToArray();
    }

    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    [Test]
    public void SingleReadLibrariesOnly_NeedNoPairedInsertSize_AndEqualTheLibraryCall()
    {
        var reads = Reads(1);
        int half = reads.Length / 2;
        int[] first = Enumerable.Range(0, half).ToArray(), second = Enumerable.Range(half, reads.Length - half).ToArray();

        var viaTool = AlignmentTools.AssembleDeBruijnSpades(reads, [21], additionalLibraries: [new SpadesLibraryInput(ReadIndices: first, Type: "single"), new SpadesLibraryInput(ReadIndices: second, Type: "single")]);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [21],
            additionalPairedLibraries: [global::Seqeron.Genomics.Alignment.SpadesPairedLibrary.Unpaired(first), global::Seqeron.Genomics.Alignment.SpadesPairedLibrary.Unpaired(second)]);

        Assert.That(viaTool.Contigs, Is.EqualTo(core.Contigs));
    }

    [Test]
    public void Careful_RunsTheCorrector_LikeTheLibraryCall()
    {
        var reads = Reads(2);
        var viaTool = AlignmentTools.AssembleDeBruijnSpades(reads, [21], careful: true);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [21], careful: true);

        Assert.That(viaTool.Contigs, Is.EqualTo(core.Contigs));
    }

    [Test]
    public void SingleLibraryWithoutReadIndices_IsRejected()
        => Assert.That(() => AlignmentTools.AssembleDeBruijnSpades(Reads(3), [21], additionalLibraries: [new SpadesLibraryInput(Type: "single")]), Throws.ArgumentException);
}
