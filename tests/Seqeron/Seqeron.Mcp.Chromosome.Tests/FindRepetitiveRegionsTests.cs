using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// Tests for <c>find_repetitive_regions</c>. GenomeAssemblyAnalyzer.FindRepetitiveRegions flags spans
/// runs the NCBI WindowMasker k-mer-count model. A pure 8-bp periodic sequence collapses to one region.
/// </summary>
[TestFixture]
public class FindRepetitiveRegionsTests
{
    private static string Rep(string u, int n) => string.Concat(Enumerable.Repeat(u, n));

    // F4710: windowmasker -dust / -dust_level
    [Test]
    public void FindRepetitiveRegions_Dust_MasksLowComplexityBeyondWindowMasker()
    {
        var seqs = new List<NamedSequence> { new("s", new string('A', 10)) };
        var dusted = ChromosomeTools.FindRepetitiveRegions(seqs, dust: true).Items;

        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeTools.FindRepetitiveRegions(seqs).Items, Is.Empty);
            Assert.That(dusted.Select(r => (r.Start, r.End, r.Copies)), Is.EqualTo(new[] { (0, 9, 0) }));
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, dust: true, dustLevel: 65));
        });
    }

    // F5702: windowmasker -t_extend 0, and the all-zero table of a genome without a countable unit
    [Test]
    public void FindRepetitiveRegions_ExtendZeroAndEmptyCountsTable_BehaveAsWindowMasker()
    {
        var seqs = new List<NamedSequence> { new("s", Rep("ACGTACGT", 100)) };
        var table = ChromosomeTools.WindowMaskerCounts([new("g", "ACGTA")], unitSize: 8, format: "binary");
        var ascii = ChromosomeTools.WindowMaskerCounts([new("g", "ACGTA")], unitSize: 8);

        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeTools.FindRepetitiveRegions(seqs, extendCopies: 0).Items, Is.EqualTo(ChromosomeTools.FindRepetitiveRegions(seqs).Items));
            Assert.That((table.TLow, table.TExtend, table.TThreshold, table.THigh), Is.EqualTo((0, 0, 0, 0)));
            // binary table: every window scores >= t_threshold 0, the whole sequence is masked; ascii table: "bad parameter value"
            Assert.That(ChromosomeTools.FindRepetitiveRegions(seqs, countsBase64: table.Base64).Items.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (0, 799) }));
            Assert.Throws<InvalidDataException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, countsText: ascii.Text));
        });
    }

    [Test]
    public void FindRepetitiveRegions_Schema_ValidatesCorrectly()
    {
        var seqs = new List<NamedSequence> { new("s", Rep("ACGTACGT", 100)) };
        Assert.DoesNotThrow(() => ChromosomeTools.FindRepetitiveRegions(seqs));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindRepetitiveRegions(null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, kmerSize: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, minCopies: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, windowSize: 0));
    }

    [Test]
    public void FindRepetitiveRegions_DefaultThresholds_AreWindowMaskerPercentileSet()
    {
        // A21-11: omitted minCopies / options = WindowMaskerOptions.NcbiDefaults (-th 90,99,99.5,99.8); minCopies = explicit count mode.
        var rng = new Random(20261205);
        string Rnd(int n) => new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var fam = Rnd(80);
        var raw = Enumerable.Range(0, 12).Select(i => ($"s{i}", Rnd(150) + fam + Rnd(120) + fam + Rnd(150))).ToList();
        var seqs = raw.Select(r => new NamedSequence(r.Item1, r.Item2)).ToList();
        var byDefault = ChromosomeTools.FindRepetitiveRegions(seqs, kmerSize: 8).Items.Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToList();
        var expected = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.FindRepetitiveRegions(
            raw, 8, options: Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.WindowMaskerOptions.NcbiDefaults)
            .Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToList();
        var countMode = ChromosomeTools.FindRepetitiveRegions(seqs, kmerSize: 8, minCopies: 3).Items.Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToList();
        Assert.That(expected, Is.Not.Empty);
        Assert.That(byDefault, Is.EqualTo(expected));
        Assert.That(countMode, Is.Not.EqualTo(byDefault));
    }

    [Test]
    public void FindRepetitiveRegions_DefaultWindow_IsUnitSpanPlus4()
    {
        // A20-7: omitted windowSize = unit span + 4 (NCBI seq_masker.cpp:119), same as the library.
        string seq = string.Concat(Enumerable.Repeat("CAG", 200)) + "TTGACCATGGTCAAGT" + string.Concat(Enumerable.Repeat("CAG", 120));
        var seqs = new List<NamedSequence> { new("s", seq) };
        var expected = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.FindRepetitiveRegions(new[] { ("s", seq) }, 6, 3, 10)
            .Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToList();
        var got = ChromosomeTools.FindRepetitiveRegions(seqs, kmerSize: 6, minCopies: 3).Items.Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToList();
        Assert.That(expected, Is.Not.Empty);
        Assert.That(got, Is.EqualTo(expected));
    }

    [Test]
    public void FindRepetitiveRegions_Binding_InvokesSuccessfully()
    {
        // "ACGTACGT" x 100 = 800 bp: one WindowMasker region [0, 799]. ACGTACGT is its own reverse complement and
        // occurs 199 times per strand, so its both-strand unit count (win_mask_gen_counts.cpp) is 398.
        var result = ChromosomeTools.FindRepetitiveRegions(
            new List<NamedSequence> { new("s", Rep("ACGTACGT", 100)) }, 8, 3, 50);

        Assert.That(result.Items, Has.Count.EqualTo(1));
        var r = result.Items[0];
        Assert.Multiple(() =>
        {
            Assert.That(r.SequenceId, Is.EqualTo("s"));
            Assert.That(r.Start, Is.EqualTo(0));
            Assert.That(r.End, Is.EqualTo(799));
            Assert.That(r.Copies, Is.EqualTo(398));
        });
    }

    [Test]
    public void FindRepetitiveRegions_StrandAndExtendOptions_AreForwarded()
    {
        // k = W = 5: ACGTG twice forward + once as its reverse complement CACGT.
        var seqs = new List<NamedSequence> { new("a", "ACGTG"), new("b", "ACGTG"), new("c", "CACGT") };

        Assert.That(ChromosomeTools.FindRepetitiveRegions(seqs, 5, 3, 5, bothStrands: false).Items, Is.Empty);
        var both = ChromosomeTools.FindRepetitiveRegions(seqs, 5, 3, 5, bothStrands: true).Items;
        Assert.That(both.Select(r => (r.SequenceId, r.Start, r.End, r.Copies)),
            Is.EqualTo(new[] { ("a", 0, 4, 3), ("b", 0, 4, 3), ("c", 0, 4, 3) }));

        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, 5, 3, 5, true, extendCopies: 4));
    }

    [Test]
    public void FindRepetitiveRegions_PercentileAndClampOptions_AreForwarded()
    {
        // (CAG)x200, k 6: six distinct units (counts 199, 199, 198 x4); percentiles 10..40 resolve to 198.
        var seqs = new List<NamedSequence> { new("s", Rep("CAG", 200)) };

        var byPercentile = ChromosomeTools.FindRepetitiveRegions(seqs, 6, 1000, 60, thresholdPercentile: 30, extendPercentile: 20).Items;
        Assert.That(byPercentile.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (0, 599) }));

        // T_high 5 clamps every unit (count ~199) to useMaxCount: 5 >= T_threshold 3 -> Copies 5; 2 < 3 -> nothing.
        var clamped = ChromosomeTools.FindRepetitiveRegions(seqs, 6, 3, 60, highCount: 5).Items;
        Assert.That(clamped.Select(r => (r.Start, r.End, r.Copies)), Is.EqualTo(new[] { (0, 599, 5) }));
        Assert.That(ChromosomeTools.FindRepetitiveRegions(seqs, 6, 3, 60, highCount: 5, useMaxCount: 2).Items, Is.Empty);

        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, 6, 3, 60, lowCount: 2, lowPercentile: 90));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, 6, 3, 60, thresholdPercentile: 101));
    }

    [Test]
    public void FindRepetitiveRegions_MergePassOptions_AreForwarded()
    {
        // Oracle row (repeat_windowmasker_merge_oracle.py, NCBI defaults 50/8/50/1): merging joins [46,81] and [88,168].
        const string seq = "CCACCACCAAGCACTCCAATTTACTGTTAGCGnTACGnTTTCTTAGGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCCCTAGAGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCCTCGACGCCACCGACGCCACCGACGCCACCGACGCCACCGACGCCACC";
        var seqs = new List<NamedSequence> { new("s0", seq) };

        var plain = ChromosomeTools.FindRepetitiveRegions(seqs, 8, 4, 8, true, 2).Items;
        var merged = ChromosomeTools.FindRepetitiveRegions(seqs, 8, 4, 8, true, 2, mergePass: true).Items;

        Assert.That(plain.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (46, 81), (88, 168), (171, 216) }));
        Assert.That(merged.Select(r => (r.Start, r.End, r.Copies)), Is.EqualTo(new[] { (46, 168, 18), (171, 216, 18) }));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, 8, 4, 8, true, 2, mergePass: true, mergeUnitStep: 0));
    }

    [Test]
    public void FindRepetitiveRegions_DiscontiguousPattern_IsForwarded()
    {
        // Pattern 1101 keeps bases 0, 1, 3 of each 4-base span: ACGT, ACTT and ACAT are all the unit ACT (count 3);
        // the contiguous 4-mers are all distinct (hand-computed in GenomeAssemblyAnalyzer_WindowMaskerPattern_Tests).
        var seqs = new List<NamedSequence> { new("s", "ACGTACTTACAT") };

        var spaced = ChromosomeTools.FindRepetitiveRegions(seqs, 15, 3, 4, bothStrands: false, pattern: "1101").Items;
        Assert.That(spaced.Select(r => (r.SequenceId, r.Start, r.End, r.Copies)), Is.EqualTo(new[] { ("s", 0, 11, 3) }));
        Assert.That(ChromosomeTools.FindRepetitiveRegions(seqs, 4, 3, 4, bothStrands: false).Items, Is.Empty);

        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, 15, 3, 4, pattern: "000"));
        // A16-2: with a pattern kmerSize is ignored by the core, so the wrapper no longer rejects kmerSize <= 0 then.
        Assert.That(ChromosomeTools.FindRepetitiveRegions(seqs, 0, 3, 4, bothStrands: false, pattern: "1101").Items,
            Is.EqualTo(spaced));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, 15, 3, 4, pattern: "11a1"));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindRepetitiveRegions(seqs, 15, 3, 3, pattern: "1101"));
    }
}
