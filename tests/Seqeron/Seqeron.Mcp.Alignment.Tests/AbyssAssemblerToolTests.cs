using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// ASSEMBLY-DBG-001 R19e (F1740-F1779): <c>assemble_de_bruijn</c> with <c>engine = "abyss"</c> delegates to
/// <c>SequenceAssembler.AssembleAbyss</c>; the expected contig is the output of the real apt abyss 2.3.7 <c>ABYSS</c> binary.
/// </summary>
[TestFixture]
public class AbyssAssemblerToolTests
{
    private const string Genome = "ACGTTGCAAGGCTTAACCGGTATCGATCGGCTAAGCTTGCATGCCGATAGGCTAACGTTAGCCTAGGATCCGATTAGC";

    private static string[] Reads()
    {
        var reads = new List<string>();
        for (int i = 0; i + 40 <= Genome.Length; i += 3) reads.Add(Genome.Substring(i, 40));
        return reads.ToArray();
    }

    [Test]
    public void AssembleDeBruijn_EngineAbyss_MatchesRealBinary()
    {
        // real: ABYSS -k21 -e0 -E0 -t0 -c0 -b0 -> one 76-base contig
        var r = AlignmentTools.AssembleDeBruijn(Reads(), 21, engine: "abyss", abyssErode: 0, abyssErodeStrand: 0, abyssTrimLength: 0, abyssCoverage: 0, abyssBubbleLength: 0);
        Assert.That(r.Contigs, Has.Length.EqualTo(1));
        Assert.That(r.Contigs[0], Is.EqualTo(Genome[..76]).Or.EqualTo(new string(Genome[..76].Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray())));
        Assert.That(r.LongestContig, Is.EqualTo(76));
        Assert.That(r.TotalReads, Is.EqualTo(Reads().Length));
    }

    [Test]
    public void AssembleDeBruijn_EngineAbyss_DefaultsErodeTheEndsOfLowCoverageData()
    {
        // real: `ABYSS -k21` with the histogram-derived defaults removes every contig of this single-coverage data set: no contigs
        var r = AlignmentTools.AssembleDeBruijn(Reads(), 21, engine: "abyss");
        Assert.That(r.Contigs, Is.Empty);
        Assert.That(r.TotalReads, Is.EqualTo(Reads().Length));
    }

    [Test]
    public void AssembleDeBruijn_Engine_RejectsUnknownValue()
        => Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijn(Reads(), 21, engine: "megahit"));
}
