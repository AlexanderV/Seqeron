// ASSEMBLY-STRINGGRAPH-001 R10 (F816) — SGA aln_stdaln (Thirdparty/stdaln.c, Heng Li): banded global alignment with aln_param_blast, the alignment SGSmoothingVisitor
// compares the interiors of two bubble walks with and whose CIGAR it logs in -variants.fa.
// Source: jts/sga master src/Thirdparty/stdaln.c (aln_stdaln_aux, aln_global_core, aln_path2cigar32, aln_param_blast), src/StringGraph/SGVisitors.cpp (the readers of outm / cigar32), read as text.
// Oracle: tools/review/oracles/B10/sga_stdaln_oracle.py (independent full-matrix transcription with a band mask); sga_stdaln_oracle.jsonl: 410 pairs (identical, point mutations, indels
//         up to and beyond the band, N, lower case, random pairs of 1-400 bases).

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaStdAln_Tests
{
    [Test]
    public void SgaStdAlnGlobal_MatchesOracle_410Pairs()
    {
        int cases = 0, withGaps = 0, withMismatch = 0, beyondBand = 0;
        foreach (var c in SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("sga_stdaln_oracle.jsonl"))
        {
            string s1 = c.GetProperty("s1").GetString()!, s2 = c.GetProperty("s2").GetString()!;
            var a = SgaStdAlnGlobal(s1, s2);
            Assert.That(a.Score, Is.EqualTo(c.GetProperty("score").GetInt32()), $"case {cases} score");
            Assert.That(a.Cigar, Is.EqualTo(c.GetProperty("cigar").GetString()), $"case {cases} cigar");
            Assert.That(a.Columns, Is.EqualTo(c.GetProperty("columns").GetInt32()), $"case {cases} columns");
            Assert.That(a.Differences, Is.EqualTo(c.GetProperty("diff").GetInt32()), $"case {cases} differences");
            Assert.That(a.GapLength, Is.EqualTo(c.GetProperty("gap").GetInt32()), $"case {cases} gap length");
            Assert.That(a.MaxGapLength, Is.EqualTo(c.GetProperty("maxgap").GetInt32()), $"case {cases} max gap length");
            Assert.That(a.AlignedFirst, Is.EqualTo(c.GetProperty("a1").GetString()), $"case {cases} first");
            Assert.That(a.AlignedSecond, Is.EqualTo(c.GetProperty("a2").GetString()), $"case {cases} second");
            if (a.GapLength > 0) withGaps++;
            if (a.Differences > a.GapLength) withMismatch++;
            if (Math.Abs(s1.Length - s2.Length) > 50) beyondBand++;
            cases++;
        }

        Assert.That(cases, Is.EqualTo(410));
        Assert.That(withGaps, Is.GreaterThan(250));
        Assert.That(withMismatch, Is.GreaterThan(150));
        Assert.That(beyondBand, Is.GreaterThan(20), "pairs whose length difference exceeds the band width of 50");
    }

    [TestCase("ACGT", "ACGT", "4M", 4, 0, 0)]
    [TestCase("A", "C", "1M", 1, 1, 0)]
    [TestCase("ACGTACGT", "ACGACGT", "3M1D4M", 8, 1, 1)]
    [TestCase("ACGTACGTACGT", "ACGTACCGTACGT", "5M1I7M", 13, 1, 1)]
    [TestCase("A", "ACGT", "1M3I", 4, 3, 3)]
    [TestCase("ACGT", "A", "1M3D", 4, 3, 3)]
    [TestCase("AAAAACCCCC", "CCCCCAAAAA", "5D5M5I", 15, 10, 10)]
    public void SgaStdAlnGlobal_HandComputed_CigarColumnsDifferencesAndGaps(string s1, string s2, string cigar, int columns, int diff, int gaps)
    {
        // stdaln: I = gap in the first sequence (the column consumes the second), D = gap in the second; gap_open 5 + 2 per base, match +1, mismatch -3.
        // "AAAAACCCCC" vs "CCCCCAAAAA": the two gap runs of 5 (5D + 5I: -2 x 15) plus 5 matches (+5) = -25 beat the ten mismatches of the diagonal (-30).
        var a = SgaStdAlnGlobal(s1, s2);
        Assert.That(a.Cigar, Is.EqualTo(cigar));
        Assert.That(a.Columns, Is.EqualTo(columns));
        Assert.That(a.Differences, Is.EqualTo(diff));
        Assert.That(a.GapLength, Is.EqualTo(gaps));
    }

    [Test]
    public void SgaStdAlnGlobal_ScoreFollowsBlastDnaParameters()
    {
        // match +1, mismatch -3, any N -2, gap of length k = -(5 + 2k)
        Assert.That(SgaStdAlnGlobal("ACGT", "ACGT").Score, Is.EqualTo(4));
        Assert.That(SgaStdAlnGlobal("ACGTACGT", "ACGACGT").Score, Is.EqualTo(7 - 7), "7 matches and one deletion of length 1 (-7)");
        Assert.That(SgaStdAlnGlobal("A", "C").Score, Is.EqualTo(-3));
        Assert.That(SgaStdAlnGlobal("ACNGT", "ACNGT").Score, Is.EqualTo(4 - 2), "N against N scores -2 but is still printed as a match column ('|')");
        Assert.That(SgaStdAlnGlobal("ACNGT", "ACNGT").Differences, Is.EqualTo(0));
        Assert.That(SgaStdAlnGlobal("acgt", "ACGT").Cigar, Is.EqualTo("4M"), "aln_nt4_table folds both cases");
    }

    [Test]
    public void SgaStdAlnGlobal_RejectsEmptyAndNull()
    {
        Assert.Throws<ArgumentException>(() => SgaStdAlnGlobal("", "ACGT"));
        Assert.Throws<ArgumentException>(() => SgaStdAlnGlobal("ACGT", ""));
        Assert.Throws<ArgumentNullException>(() => SgaStdAlnGlobal(null!, "ACGT"));
    }

    [Test]
    public void SgaStdAlnGlobal_BandedAlignmentStillSpansLengthDifferenceBeyondTheBand()
    {
        // length difference 80 > band 50: the band is widened by the difference (b2 = len2 - len1 + 50), the alignment must still exist and consume both sequences
        var rng = new Random(7);
        string s1 = new(Enumerable.Range(0, 60).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string s2 = s1[..30] + new string(Enumerable.Range(0, 80).Select(_ => "ACGT"[rng.Next(4)]).ToArray()) + s1[30..];
        var a = SgaStdAlnGlobal(s1, s2);
        Assert.That(a.AlignedFirst.Replace("-", ""), Is.EqualTo(s1));
        Assert.That(a.AlignedSecond.Replace("-", ""), Is.EqualTo(s2));
        Assert.That(a.GapLength, Is.GreaterThanOrEqualTo(80));
    }

    [Test]
    public void BubbleBranchWithinLimits_UsesTheStdAlnAlignment()
    {
        // 100 columns, one deletion: diff and gap fraction 0.01 > (double)0.01f (see the SGA float-literal test); a SNP in 100 columns is 0.01 differences, allowed by 0.05
        var rng = new Random(11);
        string kept = new(Enumerable.Range(0, 100).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string snp = kept[..40] + (kept[40] == 'A' ? 'C' : 'A') + kept[41..];
        Assert.That(BubbleBranchWithinLimits(kept, snp, new StringGraphOptions()), Is.True);
        var st = CompareBubbleInteriors(kept, snp);
        Assert.That((st.Columns, st.Differences, st.GapLength, st.MaxGapLength, st.Cigar), Is.EqualTo((100, 1, 0, 0, "100M")));
        var empty = CompareBubbleInteriors(kept, "");
        Assert.That((empty.Columns, empty.Differences, empty.GapLength, empty.MaxGapLength, empty.Cigar), Is.EqualTo((100, 100, 100, 0, "")),
            "SGA: an empty interior is not aligned; matchLen = totalDiff = gapLength = the other length, maxGapLength stays 0");
    }
}
