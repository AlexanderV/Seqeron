// QUALITY-STATS-001 — reference parity (B20 review, F60-F66)
// Oracles: Trimmomatic 0.39 (SLIDINGWINDOW, LEADING/TRAILING), FastQC 0.12.1 (--nogroup),
// Biopython 1.89 gc_fraction(seq, "remove"), bedtools-style union of low windows.
// Evidence: docs/Evidence/QUALITY-STATS-001-Evidence.md

using System;
using System.Linq;
using NUnit.Framework;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests;

[TestFixture]
public class QualityStats_ReferenceParity_Tests
{
    private static string Q(params int[] scores) => new(scores.Select(s => (char)(s + 33)).ToArray());

    private static int[] Rep(int value, int count) => Enumerable.Repeat(value, count).ToArray();

    private static FastqRecord Rec(string seq, string qual, QualityEncoding encoding = QualityEncoding.Phred33)
        => FastqRecord.FromQualityString("r", "", seq, qual, encoding);

    #region F60 — SLIDINGWINDOW (Trimmomatic 0.39 -phred33 SLIDINGWINDOW:4:20)

    [Test]
    public void SlidingWindowTrim_CutsAtFirstFailingWindowFromFivePrimeEnd()
    {
        string qual = Q(Rep(30, 6).Concat(Rep(2, 4)).Concat(Rep(30, 6)).ToArray());

        var r = QualityScoreAnalyzer.SlidingWindowTrim("ACGTACGTACGTACGT", qual, 4, 20);

        Assert.That(r.Sequence, Is.EqualTo("ACGTAC"));
        Assert.That(r.QualityString, Is.EqualTo("??????"));
        Assert.That(r.TrimmedFromEnd, Is.EqualTo(10));
    }

    [TestCase("ACGTACGT", "####IIII", TestName = "SlidingWindowTrim_FirstWindowFails_ReadDropped")]
    [TestCase("ACG", "III", TestName = "SlidingWindowTrim_ReadShorterThanWindow_Dropped")]
    public void SlidingWindowTrim_DroppedReads(string seq, string qual)
    {
        var r = QualityScoreAnalyzer.SlidingWindowTrim(seq, qual, 4, 20);

        Assert.That(r.FinalLength, Is.Zero);
        Assert.That(r.Sequence, Is.Empty);
        Assert.That(r.TrimmedFromStart, Is.EqualTo(seq.Length));
    }

    [TestCase("ACGTNNNNNACGT", "IIIIIIIIIIIII", "ACGT", TestName = "SlidingWindowTrim_NCountsAsQualityZero")]
    [TestCase("AAAAAAAAAA", "?????:44?&", "AAAAAAAAA", TestName = "SlidingWindowTrim_TrailingBaseRemoved")]
    public void SlidingWindowTrim_MatchesTrimmomatic(string seq, string qual, string expected)
        => Assert.That(QualityScoreAnalyzer.SlidingWindowTrim(seq, qual, 4, 20).Sequence, Is.EqualTo(expected));

    [Test]
    public void SlidingWindowTrim_WindowSizeBelowOne_Throws()
        => Assert.Throws<ArgumentOutOfRangeException>(() => QualityScoreAnalyzer.SlidingWindowTrim("A", "I", 0));

    #endregion

    #region F61 — N is quality 0 in LEADING/TRAILING (Trimmomatic getQualityAsInteger(zeroNs: true))

    [Test]
    public void QualityTrim_EndNs_AreTrimmed()
    {
        var r = QualityScoreAnalyzer.QualityTrim("NACGTNACGTN", "IIIIIIIIIII", 20);

        Assert.That(r.Sequence, Is.EqualTo("ACGTNACGT"));
        Assert.That((r.TrimmedFromStart, r.TrimmedFromEnd), Is.EqualTo((1, 1)));
        Assert.That(FastqParser.TrimByQuality(Rec("NACGTNACGTN", "IIIIIIIIIII")).Sequence, Is.EqualTo("ACGTNACGT"));
    }

    #endregion

    #region F62 — sequence/quality length mismatch

    [Test]
    public void TrimAndMask_LengthMismatch_Throws()
    {
        Assert.Throws<ArgumentException>(() => QualityScoreAnalyzer.MaskLowQualityBases("ACGT", "II"));
        Assert.Throws<ArgumentException>(() => QualityScoreAnalyzer.MaskLowQualityBases("ACGT", ""));
        Assert.Throws<ArgumentException>(() => QualityScoreAnalyzer.QualityTrim("ACGT", "II"));
        Assert.Throws<ArgumentException>(() => QualityScoreAnalyzer.SlidingWindowTrim("AC", "IIII"));
    }

    [Test]
    public void FilterReads_EmptyRead_HasMeanQualityZero()
    {
        var empty = Rec("", "");

        Assert.That(QualityScoreAnalyzer.FilterReads(new[] { empty }, minMeanQuality: 20), Is.Empty);
        Assert.That(QualityScoreAnalyzer.FilterReads(new[] { empty }).Count(), Is.EqualTo(1));
    }

    #endregion

    #region F63 — low-quality regions are the union of low windows

    [Test]
    public void FindLowQualityRegions_OverlappingLowWindows_AreMerged()
    {
        // w=3, max 15 (sum <= 45).
        // Scores 2,2,40,2,2 -> sums 44 (i=0), 44 (i=1), 44 (i=2), all <= 45 -> one region 0..4.
        var regions = QualityScoreAnalyzer.FindLowQualityRegions(Q(2, 2, 40, 2, 2), 3, 15).ToList();

        Assert.That(regions, Is.EqualTo(new[] { (0, 4, 9.6) }));
    }

    [Test]
    public void FindLowQualityRegions_EndAndMeanCoverOnlyLowWindows()
    {
        // Low windows (w=2, max 15) start at 0 and 1 -> bases 0..2; base 3 (Q30) is in no low window.
        var regions = QualityScoreAnalyzer.FindLowQualityRegions(Q(10, 10, 20, 30, 30), 2, 15).ToList();

        Assert.That(regions, Has.Count.EqualTo(1));
        Assert.That((regions[0].start, regions[0].end), Is.EqualTo((0, 2)));
        Assert.That(regions[0].meanQuality, Is.EqualTo(40.0 / 3).Within(1e-12));
        Assert.Throws<ArgumentOutOfRangeException>(() => QualityScoreAnalyzer.FindLowQualityRegions("II", 0));
    }

    #endregion

    #region F64 — Auto encoding is one decision per read set

    [Test]
    public void MultiReadStatistics_Auto_UsesOneEncodingForAllReads()
    {
        // "hh" proves (by inference) Phred+64 for the set; "@B" alone would be read as Phred+33 (Q31, Q33).
        var stats = QualityScoreAnalyzer.CalculateStatistics(new[] { "hh", "@B" }, QualityEncoding.Auto);

        Assert.That((stats.MinQuality, stats.MaxQuality), Is.EqualTo((0, 40)));
        Assert.That(stats.MeanQuality, Is.EqualTo(20.5));
    }

    [Test]
    public void FilterReads_Auto_UsesOneEncodingForAllReads()
    {
        var reads = new[] { Rec("AC", "hh", QualityEncoding.Phred64), Rec("AC", "@B", QualityEncoding.Phred64) };

        var kept = QualityScoreAnalyzer.FilterReads(reads, minMeanQuality: 20, encoding: QualityEncoding.Auto);

        Assert.That(kept.Select(r => r.QualityString), Is.EqualTo(new[] { "hh" }));
    }

    [Test]
    public void ConsensusQuality_Solexa_KeepsHighestSolexaScore()
    {
        // Solexa -3 ('=') must not round-trip through a rounded Phred score (which gives -2, '>').
        Assert.That(QualityScoreAnalyzer.CalculateConsensusQuality(new[] { "=", ";" }, QualityEncoding.Solexa64),
            Is.EqualTo("="));
    }

    #endregion

    #region F65 — FastQ statistics GC content excludes N

    [Test]
    public void FastqStatistics_GcContent_ExcludesNonNucleotides()
    {
        // Biopython gc_fraction("GCATNNNN", "remove") = 0.5 (was 2/8 with N in the denominator).
        var stats = FastqParser.CalculateStatistics(new[] { Rec("GCATNNNN", "IIIIIIII") });

        Assert.That(stats.GcContent, Is.EqualTo(0.5));
        Assert.That(stats.TotalBases, Is.EqualTo(8));
    }

    #endregion

    #region F66 — per-position distribution (FastQC 0.12.1 "Per base sequence quality", --nogroup)

    [Test]
    public void PerPositionDistribution_MatchesFastQc()
    {
        var quals = Enumerable.Range(0, 150).Select(k => Q(k * 7 % 41, k * k % 42));

        var d = QualityScoreAnalyzer.CalculatePerPositionQualityDistribution(quals);

        Assert.That(d, Has.Count.EqualTo(2));
        Assert.That(d[0].Mean, Is.EqualTo(19.66).Within(1e-12));
        Assert.That((d[0].Median, d[0].LowerQuartile, d[0].UpperQuartile, d[0].Percentile10, d[0].Percentile90),
            Is.EqualTo((19, 9, 30, 3, 36)));
        Assert.That(d[1].Mean, Is.EqualTo(19.166666666666668).Within(1e-12));
        Assert.That((d[1].Median, d[1].LowerQuartile, d[1].UpperQuartile, d[1].Percentile10, d[1].Percentile90),
            Is.EqualTo((21, 7, 28, 1, 37)));
    }

    [Test]
    public void PerPositionDistribution_UnequalLengthsAndSingleRead()
    {
        var d = QualityScoreAnalyzer.CalculatePerPositionQualityDistribution(new[] { Q(30, 10), Q(20) });

        Assert.That(d.Select(p => (p.Position, p.Count)), Is.EqualTo(new[] { (1, 2), (2, 1) }));
        Assert.That((d[1].Median, d[1].Percentile10, d[1].Percentile90), Is.EqualTo((10, 10, 10)));
        Assert.That(QualityScoreAnalyzer.CalculatePerPositionQualityDistribution(Array.Empty<string>()), Is.Empty);
    }

    #endregion
}
