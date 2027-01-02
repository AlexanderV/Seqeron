using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// B10 audit p43 (MCP/library option parity): <c>align_read_pair</c> takes the Bowtie 2 scoring / DP options of <c>align_read</c>
/// (--rdg --rfg --ma --score-min --gbar --dpad --no-exact-upfront --no-1mm-upfront). Differential against bowtie2:
/// tools/review/oracles/B10/bowtie2_paired_scoring_mcp_oracle.py.
/// </summary>
[TestFixture]
public class AlignReadPairScoringOptionsToolsTests
{
    private static (string Reference, string Read1, string Read2) Pair()
    {
        var rng = new Random(11);
        string reference = new(Enumerable.Range(0, 800).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string r1 = string.Concat(reference.AsSpan(100, 40), reference.AsSpan(142, 40)); // 2-base deletion
        string r2 = new Seqeron.Genomics.Core.DnaSequence(reference.Substring(350, 80)).ReverseComplement().Sequence;
        return (reference, r1, r2);
    }

    [Test]
    public void ReadGapPenalties_ChangeTheScoreByTheGapCost()
    {
        var (reference, r1, r2) = Pair();
        var defaults = AlignmentTools.AlignReadPair(reference, r1, r2);
        var cheap = AlignmentTools.AlignReadPair(reference, r1, r2, readGapOpen: 1, readGapExtend: 1);
        Assert.Multiple(() =>
        {
            Assert.That(defaults.Mate1!.Cigar, Is.EqualTo("40M2D40M"));
            Assert.That(defaults.Mate1.Score, Is.EqualTo(-11)); // 5 + 2 * 3
            Assert.That(cheap.Mate1!.Score, Is.EqualTo(-3)); // 1 + 2 * 1
        });
    }

    [Test]
    public void MatchBonusAndScoreMin_AreApplied()
    {
        var (reference, r1, r2) = Pair();
        var local = AlignmentTools.AlignReadPair(reference, r1, r2, placementMode: "local", matchBonus: 3);
        var strict = AlignmentTools.AlignReadPair(reference, r1, r2, scoreMin: "C,-1,0");
        Assert.Multiple(() =>
        {
            Assert.That(local.Mate2!.Score, Is.EqualTo(240));
            Assert.That(strict.Mate1, Is.Null); // score -11 is below the minimum
            Assert.That(strict.Mate2, Is.Not.Null);
        });
    }
}
