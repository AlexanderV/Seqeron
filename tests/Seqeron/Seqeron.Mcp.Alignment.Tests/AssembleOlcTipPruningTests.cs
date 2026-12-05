using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>ASSEMBLY-OLC-001 (R4-WP11b, A21-42): assemble_olc pruneTips / minTipLength / tipRounds delegate to SequenceAssembler.AssembleOLC.</summary>
[TestFixture]
public class AssembleOlcTipPruningTests
{
    private static readonly string[] Reads = { "AAAAACCCCC", "CCCCCGGGGG" };

    [Test]
    public void AssembleOlc_PruneTipsOff_IsDefaultAndKeepsShortChains()
    {
        var r = AlignmentTools.AssembleOlc(Reads, 5, 0.9, 4, 5);
        Assert.That(r.Contigs, Is.EqualTo(new[] { "AAAAACCCCCGGGGG" }));
    }

    [Test]
    public void AssembleOlc_PruneTips_RemovesShortDeadEndUnit_AndMatchesLibrary()
    {
        // The whole 2-read chain is a 15-base unit with dead ends: shorter than the SGA default 300 -> removed.
        var pruned = AlignmentTools.AssembleOlc(Reads, 5, 0.9, 4, 5, pruneTips: true);
        Assert.That(pruned.Contigs, Is.Empty);
        // minTipLength 15 keeps it (length >= threshold is not a tip).
        var kept = AlignmentTools.AssembleOlc(Reads, 5, 0.9, 4, 5, pruneTips: true, minTipLength: 15);
        Assert.That(kept.Contigs, Is.EqualTo(new[] { "AAAAACCCCCGGGGG" }));
        var lib = Seqeron.Genomics.Alignment.SequenceAssembler.AssembleOLC(Reads,
            new Seqeron.Genomics.Alignment.SequenceAssembler.AssemblyParameters(5, 0.9, 4, 5), false, false, null, true, 300, 10);
        Assert.That(pruned.Contigs, Is.EqualTo(lib.Contigs));
    }

    [Test]
    public void AssembleOlc_PruneTips_InvalidLengthThrows()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleOlc(Reads, 5, 0.9, 4, 5, pruneTips: true, minTipLength: 0));
    }
}
