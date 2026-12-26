using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>Hand-derived cases of the DELLY consensus-alignment kernels (msa.h, needle.h, split.h).</summary>
[TestFixture]
public class SplitReadConsensusAlignment_Tests
{
    private const string Left = "ACGGTCATTGCAGGATCCAGTTACGCATGC";
    private const string Middle = "TTGACCGTAAGCTTGGCACTGGCCGTCGTTTTAC";
    private const string Right = "GAGCTCGAATTCGTAATCATGGTCATAGCT";

    [Test]
    public void MsaConsensus_KeepsColumnsCoveredByAtLeastTwoSequencesAndOutvotesAnError()
    {
        string reference = Left + Right;
        string error = reference[..40] + (reference[40] == 'A' ? 'C' : 'A') + reference[41..];

        // Offsets 0, 4 and 8: the first four and the last four bases are covered by one sequence only.
        string consensus = SplitReadConsensusAlignment.MsaConsensus(
            new[] { reference[..52], error[4..56], reference[8..] }, minCliqueSize: 2);

        Assert.That(consensus, Is.EqualTo(reference[4..56]));
    }

    [Test]
    public void SplitNeedle_DeletionPutsOneReferenceGapBetweenTheFlanks()
    {
        var rows = SplitReadConsensusAlignment.SplitNeedle(
            Left + Right, Left + Middle + Right, DnaSequence.GetReverseComplementString);

        Assert.That(rows, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(new string(rows!.Value.Reference), Is.EqualTo(Left + Middle + Right));
            Assert.That(new string(rows.Value.Consensus).Replace("-", ""), Is.EqualTo(Left + Right));
            Assert.That(rows.Value.Consensus.Count(c => c == '-'), Is.EqualTo(Middle.Length));
        });
    }

    [Test]
    public void SplitNeedle_NoSplitNeeded_ReturnsNull() =>
        Assert.That(SplitReadConsensusAlignment.SplitNeedle(Left, Left, DnaSequence.GetReverseComplementString), Is.Null);

    [Test]
    public void SplitInsertion_PutsTheInsertOutsideTheReference()
    {
        var rows = SplitReadConsensusAlignment.SplitInsertion(
            Left + Middle + Right, Left + Right, DnaSequence.GetReverseComplementString);

        Assert.That(rows, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(new string(rows!.Value.Consensus), Is.EqualTo(Left + Middle + Right));
            Assert.That(new string(rows.Value.Reference).Replace("-", ""), Is.EqualTo(Left + Right));
            Assert.That(rows.Value.Reference.Count(c => c == '-'), Is.EqualTo(Middle.Length));
        });
    }

    [TestCase("ACGTAC", "ACGTAC", 0)] // the end of s1 is reached: DELLY returns 0
    [TestCase("ACGTAAAAAA", "ACGTCCCCCC", 5)] // one mismatch is allowed, the second ends the homology
    [TestCase("GGGG", "TTTT", 1)]
    public void LongestHomology_FollowsDellyBandedEditDistance(string s1, string s2, int expected) =>
        Assert.That(SplitReadConsensusAlignment.LongestHomology(s1, s2), Is.EqualTo(expected));
}
