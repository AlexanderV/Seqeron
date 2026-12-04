using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// Tests for <c>find_tandem_repeats</c>. GenomeAssemblyAnalyzer.FindTandemRepeats runs Tandem Repeats Finder
/// (Benson 1999) and reports consensus unit, copy number and purity (match fraction between adjacent copies).
/// A pure "CAG" x 30 array is one repeat of unit "CAG", 30 copies.
/// </summary>
[TestFixture]
public class FindTandemRepeatsTests
{
    private static string Rep(string u, int n) => string.Concat(Enumerable.Repeat(u, n));

    [Test]
    public void FindTandemRepeats_Schema_ValidatesCorrectly()
    {
        var seqs = new List<NamedSequence> { new("s", Rep("CAG", 30)) };
        Assert.DoesNotThrow(() => ChromosomeTools.FindTandemRepeats(seqs));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindTandemRepeats(null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindTandemRepeats(seqs, minUnitLength: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindTandemRepeats(seqs, minUnitLength: 5, maxUnitLength: 2));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindTandemRepeats(seqs, minCopies: -1));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindTandemRepeats(seqs, minScore: 0));
    }

    [Test]
    public void FindTandemRepeats_Binding_InvokesSuccessfully()
    {
        // 30 tandem copies of "CAG" (90 bp), purity 1.0.
        var result = ChromosomeTools.FindTandemRepeats(new List<NamedSequence> { new("s", Rep("CAG", 30)) }, 2, 50, 3);

        Assert.That(result.Items, Has.Count.EqualTo(1));
        var r = result.Items[0];
        Assert.Multiple(() =>
        {
            Assert.That(r.SequenceId, Is.EqualTo("s"));
            Assert.That(r.Unit, Is.EqualTo("CAG"));
            Assert.That(r.Copies, Is.EqualTo(30));
            Assert.That(r.Start, Is.EqualTo(0));
            Assert.That(r.End, Is.EqualTo(89));
            Assert.That(r.Purity, Is.EqualTo(1.0).Within(1e-9));
        });
    }

    [Test]
    public void FindTandemRepeats_SubstitutedArray_ReportsTrfFractionalPurityAndMinScore()
    {
        // (ATG)x7 · ATC · (ATG)x7: TRF score 81, 40 of 42 adjacent-copy columns match.
        string seq = Rep("ATG", 7) + "ATC" + Rep("ATG", 7);
        var seqs = new List<NamedSequence> { new("s", seq) };

        var r = ChromosomeTools.FindTandemRepeats(seqs, 2, 50, 3).Items.Single();
        Assert.Multiple(() =>
        {
            Assert.That((r.Start, r.End, r.Unit), Is.EqualTo((0, 44, "ATG")));
            Assert.That(r.Copies, Is.EqualTo(15.0).Within(1e-9));
            Assert.That(r.Purity, Is.EqualTo(40.0 / 42.0).Within(1e-9));
        });

        // Minscore above the alignment score (81) rejects it.
        Assert.That(ChromosomeTools.FindTandemRepeats(seqs, 2, 50, 3, minScore: 82).Items, Is.Empty);
    }

    [Test]
    public void FindTandemRepeats_Defaults_AreTrfs_Period1To500_NoCopyFilter()
    {
        // A20-6: defaults delegate to the library's TRF defaults (minUnitLength 1, maxUnitLength 500, minCopies 0).
        var seqs = new List<NamedSequence> { new("s", "GATTACAGATTACA" + Rep("ACGTTGA", 14) + "TTGCAGGCATC" + Rep("A", 40) + "GCTAGCTTGACCAGTTGCA") };
        var expected = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.FindTandemRepeats(
            seqs.Select(x => (x.Id, x.Sequence)), 1, 500, 0)
            .Select(r => (r.SequenceId, r.Start, r.End, r.Unit, r.Copies)).ToList();
        var got = ChromosomeTools.FindTandemRepeats(seqs).Items.Select(r => (r.SequenceId, r.Start, r.End, r.Unit, r.Copies)).ToList();
        Assert.That(expected.Any(r => r.Unit.Length == 1), Is.True);
        Assert.That(got, Is.EqualTo(expected));
    }

    [Test]
    public void FindTandemRepeats_TrfParameters_AreForwarded()
    {
        var seqs = new List<NamedSequence> { new("s", "GATTACAGGT" + string.Concat(Enumerable.Repeat("ACGTTGCAAT", 3)) + "ACG" + string.Concat(Enumerable.Repeat("ACGTTGCAAT", 4)) + "TTGAC") };
        var expected = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.FindTandemRepeats(
            seqs.Select(x => (x.Id, x.Sequence)), 2, 100, 0, 30,
            new Seqeron.Genomics.Analysis.TandemRepeatsFinderParameters { MatchWeight = 2, MismatchPenalty = 3, IndelPenalty = 3, MatchProbability = 75, IndelProbability = 20, MinScore = 30, MaxPeriod = 100 })
            .Select(r => (r.SequenceId, r.Start, r.End, r.Unit)).ToList();

        var got = ChromosomeTools.FindTandemRepeats(seqs, 2, 100, 0, 30, match: 2, mismatch: 3, indel: 3, matchProbability: 75, indelProbability: 20).Items
            .Select(r => (r.SequenceId, r.Start, r.End, r.Unit)).ToList();

        Assert.That(expected, Is.Not.Empty);
        Assert.That(got, Is.EqualTo(expected));
    }

    [Test]
    public void FindTandemRepeats_InvalidTrfParameters_Throw()
    {
        var seqs = new List<NamedSequence> { new("s", "ACGT") };
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindTandemRepeats(seqs, match: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindTandemRepeats(seqs, mismatch: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindTandemRepeats(seqs, indel: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindTandemRepeats(seqs, matchProbability: 70));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindTandemRepeats(seqs, indelProbability: 101));
    }
}
