using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-REPEAT-001 R1-WP9 (A12-1, A12-5): WindowMasker percentile thresholds (<c>win_mask_gen_counts.cpp</c>),
/// T_low / T_high unit-score cut-offs (<c>CSeqMaskerIstatAscii::at</c>) and RepeatMasker's class-overlap rule
/// (<c>ProcessRepeats</c> sort + coverage). Oracles: <c>tools/review/oracles/B10/repeat_windowmasker_pct_oracle.py</c>
/// (15 000/15 000 random cases identical, seeds 1-5) and <c>repeat_content_oracle.py</c> (9000/9000).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_WindowMaskerPercentiles_Tests
{
    private static string Rep(string u, int n) => string.Concat(Enumerable.Repeat(u, n));

    // seqs, k, W, percentiles (low, extend, threshold, high), clamp (T_low/T_high active), use_min, use_max,
    // expected (t_low, t_extend, t_threshold, t_high), expected regions — Python oracle seed 11.
    private static readonly object[][] PercentileOracle =
    {
        new object[] { new[] { "tccccccgcggcccacccagtattcctaacggagcataaatcccacccgaactaagtttgtcgaaccttggtccaagatcgggactcggtcnccaggtaagacgggctcattcataaacgttactaaggggtataatcttctatttgtgggtgggaacacttagtagacttgcaatccaatt", "TCTTGTGCGCCTAGGGGCGCCCCAAAGGTAAACGAACCGTTGCGGTCAATCTTGTCGCGGCTGATGAATNTGAAGCAGTGGCCGGGAGTGTGTGCTCAGGAGTTCGTCCCATG" }, 15, 16, new double[] { 10.0, 95.0, 99.8, 100.0 }, true, -1, 3, new[] { 1, 1, 1, 1 }, new (string, int, int, int)[] { ("s0", 0, 90, 1), ("s0", 92, 181, 1), ("s1", 0, 68, 1), ("s1", 70, 112, 1) } },
        new object[] { new[] { "gagcgatattatccaatagatggtgcctctcgcagtctggatagatgattgtggaaagggggcttggacaattagattttacggtgtaccgcgccatactagggaagctccccgtggtggtccggccaaagattacttaggttggggcgcctcgccctgccatcggtgtt" }, 3, 5, new double[] { 10.0, 90.0, 95.0, 99.5 }, true, 2, -1, new[] { 2, 9, 9, 11 }, new (string, int, int, int)[] { ("s0", 10, 14, 11), ("s0", 37, 41, 11), ("s0", 57, 62, 9), ("s0", 91, 95, 11), ("s0", 123, 127, 11), ("s0", 142, 147, 11) } },
        new object[] { new[] { "GCGGTTGCAAAACGTGCCGTCAGAACGTGCCGTCAGAGAGCnAACAACAACAACTCCCAGCATGAGCGGCCTAATGATGCCAGCACACTTCGAGTGCTGGTTCRCCTGGTAGATTGGGAGACGTAACGTGYCNTCAGAAACCTGAGACAAGG" }, 8, 9, new double[] { 1.0, 99.0, 99.0, 100.0 }, true, 2, 3, new[] { 1, 2, 2, 2 }, new (string, int, int, int)[] { ("s0", 10, 36, 2), ("s0", 42, 53, 2) } },
        new object[] { new[] { "ccaagcgcctcactgctctgttcaatcgagcgagcgcgtt", "atttgacaaacgtcrcagtctctgcctaattcctgcctaattcctgcctaattcctgcctaattcctgcctaattcctgcctaattcgcgacgacgaattaggcaggaattaggcaggaattaggcagggctgcctaattctggcgaaattctcatctragcattgtcagacttatactcctctcagctg" }, 3, 7, new double[] { 1.0, 10.0, 50.0, 95.0 }, true, 1, 3, new[] { 1, 1, 6, 20 }, new (string, int, int, int)[] { ("s0", 1, 39, 20), ("s1", 15, 155, 20), ("s1", 159, 189, 20) } },
        new object[] { new[] { "TCAAAACCGGCGATATAATCGGTANAACACCTCCTTCGCGCGCTRAATATGTATGGTACATAYCTGAAACCACATCTANAATGCTGT", "AGGCCCTACTAATCGTGNAGAGACAAGNGCACCATTGTCGAAAACAGGGGGATTTAGAAGTGCCCCGTGCCCCGTGCCCCGTGCCCCGTCCATGATTGAGCTGTCGGGTGTACTTTAAATTCC" }, 4, 30, new double[] { 90.0, 95.0, 95.0, 99.8 }, false, -1, -1, new[] { 4, 4, 4, 6 }, new (string, int, int, int)[] { ("s1", 52, 94, 6) } },
        new object[] { new[] { "ACGTTATCCACCAAGCGGCACCAAGCGGGAGATGTTTCTACAGACTGAAGCTCGTTGAGCACCAAGCGGCACCAAGCGGCACCAAGCGGCACCAAGCGGCACCAAGCGGCACCAAGCGGCGATTCTGACCACCAAGCGGCACCAAGCGGCACCAAGCGGCACCAAGCGGCACCAAGCGGCACCAAGCGGGAGCATCCCCTTTCCGGC" }, 5, 10, new double[] { 75.0, 90.0, 99.5, 99.5 }, true, 1, 3, new[] { 1, 12, 14, 14 }, new (string, int, int, int)[] { ("s0", 8, 27, 14), ("s0", 59, 118, 14), ("s0", 129, 188, 14) } },
        new object[] { new[] { "GGCTCAGGGTCATAGGTGATCCACCTAGGAGACTAACTTCTAGAGCGAA" }, 15, 17, new double[] { 90.0, 99.0, 99.5, 99.8 }, false, 2, 10, new[] { 1, 1, 1, 1 }, new (string, int, int, int)[] { ("s0", 0, 48, 1) } },
        new object[] { new[] { "GTCTCCCCACATATTTGAAACGGCCTATATCTAGGGCCGTTATATCTAGGGCCGTTATATCTAGGGCCGTCTAGATATAACGGCCCTAGATATACATATGGTATCGGGCGGTTCTCTTGAGGAGGTA" }, 4, 33, new double[] { 10.0, 50.0, 95.0, 100.0 }, true, 2, 3, new[] { 1, 1, 6, 14 }, new (string, int, int, int)[] { ("s0", 17, 100, 14) } },
    };

    [TestCaseSource(nameof(PercentileOracle))]
    public void PercentileThresholds_AndScoreClamping_MatchWindowMaskerOracle(
        string[] seqs, int k, int w, double[] p, bool clamp, int useMin, int useMax, int[] expectedIndex,
        (string, int, int, int)[] expected)
    {
        var named = seqs.Select((s, i) => ($"s{i}", s)).ToList();

        var th = ComputeWindowMaskerThresholds(named, k, p[0], p[1], p[2], p[3]);
        Assert.That(new[] { th.TLow, th.TExtend, th.TThreshold, th.THigh }, Is.EqualTo(expectedIndex));

        var options = new WindowMaskerOptions
        {
            LowPercentile = clamp ? p[0] : null,
            ExtendPercentile = p[1],
            ThresholdPercentile = p[2],
            HighPercentile = clamp ? p[3] : null,
            UseMinCount = clamp && useMin >= 0 ? useMin : null,
            UseMaxCount = clamp && useMax >= 0 ? useMax : null,
        };
        var got = FindRepetitiveRegions(named, k, 1, w, true, null, options)
            .Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToArray();

        Assert.That(got, Is.EqualTo(expected));
    }

    [Test]
    public void Thresholds_FromHistogram_FollowGenCountsPercentileRule()
    {
        // 100 entries: 90 with count 1, 5 with count 2, 5 with count 5. Cumulative % at 1 / 2 / 5 = 90 / 95 / 100;
        // index[j] = first i with previous < th[j] <= current  ⇒ t_low 1 (90 % reached at 1), t_extend 5 (99), 5, 5.
        var h = new Dictionary<int, long> { [1] = 90, [2] = 5, [5] = 5 };
        Assert.That(ComputeWindowMaskerThresholds(h), Is.EqualTo(new WindowMaskerThresholds(1, 5, 5, 5)));
        // 95th percentile is reached exactly at count 2 (current 95 >= 95).
        Assert.That(ComputeWindowMaskerThresholds(h, 50, 95, 96, 100), Is.EqualTo(new WindowMaskerThresholds(1, 2, 5, 5)));
    }

    [Test]
    public void Thresholds_CountsFrom500Upwards_ShareTheLastBin()
    {
        // max_count = 500: a count of 700 lands in bin 500, so the percentiles that exceed the count-1 share give 500.
        var h = new Dictionary<int, long> { [1] = 1, [700] = 1 };
        Assert.That(ComputeWindowMaskerThresholds(h), Is.EqualTo(new WindowMaskerThresholds(500, 500, 500, 500)));
        Assert.That(ComputeWindowMaskerThresholds(h, 50, 50, 50, 50), Is.EqualTo(new WindowMaskerThresholds(1, 1, 1, 1)));
    }

    [Test]
    public void Thresholds_FromSequences_WeighStrandsLikeEcodes()
    {
        // k = 4. AAAC and its reverse complement GTTT are two units of count 1; ACGT is its own reverse complement:
        // one unit counted twice (count 2). Histogram {1: 2, 2: 1} ⇒ cumulative 66.67 % at 1, 100 % at 2.
        var seqs = new[] { ("a", "AAAC"), ("b", "ACGT") };
        Assert.That(ComputeWindowMaskerThresholds(seqs, 4, 50, 60, 66, 70), Is.EqualTo(new WindowMaskerThresholds(1, 1, 1, 2)));
        Assert.That(ComputeWindowMaskerThresholds(seqs, 4), Is.EqualTo(new WindowMaskerThresholds(2, 2, 2, 2)));
    }

    [Test]
    public void ThresholdsFromPercentiles_ReplaceMinCopiesAndExtend()
    {
        // (CAG)x200, k = 6: the six distinct units (CAGCAG/CTGCTG count 199, the other four count 198) give the
        // cumulative percentages 66.7 % at 198 and 100 % at 199 ⇒ percentiles 10..40 all resolve to 198.
        var seqs = new[] { ("s", Rep("CAG", 200)) };
        var th = ComputeWindowMaskerThresholds(seqs, 6, 10, 20, 30, 40);
        Assert.That(th.TThreshold, Is.EqualTo(198));

        var region = FindRepetitiveRegions(seqs, 6, 1000, 60, true, null,
            new WindowMaskerOptions { ThresholdPercentile = 30, ExtendPercentile = 20 }).Single();
        Assert.That((region.Start, region.End), Is.EqualTo((0, 599)));
    }

    [Test]
    public void THigh_ClampsUnitScore_ToUseMaxCount()
    {
        var seqs = new[] { ("s", Rep("CAG", 200)) };
        // Every 6-mer count is ~199 > T_high 5 ⇒ unit score = use_max_count. Default use_max = T_high = 5 ≥ T_threshold 3.
        var r = FindRepetitiveRegions(seqs, 6, 3, 60, true, null, new WindowMaskerOptions { THigh = 5 }).Single();
        Assert.That((r.Start, r.End, r.Copies), Is.EqualTo((0, 599, 5)));
        // use_max_count 2 < T_threshold 3 ⇒ no window triggers.
        Assert.That(FindRepetitiveRegions(seqs, 6, 3, 60, true, null, new WindowMaskerOptions { THigh = 5, UseMaxCount = 2 }), Is.Empty);
    }

    [Test]
    public void TLow_RareUnits_ScoreUseMinCount()
    {
        // k = W = 5: a window is one unit. ACGTG x2 + CACGT (its reverse complement) ⇒ count 3 on both strands.
        var seqs = new[] { ("a", "ACGTG"), ("b", "ACGTG"), ("c", "CACGT") };
        Assert.That(FindRepetitiveRegions(seqs, 5, 3, 5).Count(), Is.EqualTo(3));
        // T_low 4 > 3 ⇒ the unit scores use_min_count (4+1)/2 = 2 < T_threshold 3 ⇒ nothing is masked.
        Assert.That(FindRepetitiveRegions(seqs, 5, 3, 5, true, null, new WindowMaskerOptions { TLow = 4 }), Is.Empty);
        // an explicit use_min_count 3 re-triggers.
        Assert.That(FindRepetitiveRegions(seqs, 5, 3, 5, true, null, new WindowMaskerOptions { TLow = 4, UseMinCount = 3 }).Count(), Is.EqualTo(3));
    }

    [Test]
    public void NoOptions_IsIdenticalToCountThresholds()
    {
        var seqs = new[] { ("s", Rep("CAG", 200)) };
        Assert.That(FindRepetitiveRegions(seqs, 6, 3, 60, true, null, new WindowMaskerOptions()),
            Is.EqualTo(FindRepetitiveRegions(seqs, 6, 3, 60)));
    }

    [Test]
    public void NcbiDefaults_AreTheWindowMaskerThPercentiles()
    {
        var o = WindowMaskerOptions.NcbiDefaults;
        Assert.That((o.LowPercentile, o.ExtendPercentile, o.ThresholdPercentile, o.HighPercentile), Is.EqualTo((90.0, 99.0, 99.5, 99.8)));
    }

    [Test]
    public void InvalidOptions_Throw()
    {
        var seqs = new[] { ("s", Rep("CAG", 40)) };
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, 6, 3, 30, true, null, new WindowMaskerOptions { ThresholdPercentile = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, 6, 3, 30, true, null, new WindowMaskerOptions { HighPercentile = 100.5 }));
        Assert.Throws<ArgumentException>(() => FindRepetitiveRegions(seqs, 6, 3, 30, true, null, new WindowMaskerOptions { TLow = 2, LowPercentile = 90 }));
        Assert.Throws<ArgumentException>(() => FindRepetitiveRegions(seqs, 6, 3, 30, true, null, new WindowMaskerOptions { THigh = 9, HighPercentile = 90 }));
        Assert.Throws<ArgumentException>(() => FindRepetitiveRegions(seqs, 6, 3, 30, true, null, new WindowMaskerOptions { ExtendPercentile = 99, ThresholdPercentile = 50 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, 6, 3, 30, true, null, new WindowMaskerOptions { TLow = 0 }));
        Assert.Throws<ArgumentException>(() => ComputeWindowMaskerThresholds(seqs, 6, 99, 50, 60, 70));
        Assert.Throws<ArgumentOutOfRangeException>(() => ComputeWindowMaskerThresholds(seqs, 6, 0, 50, 60, 70));
        // F5702: residues without a countable unit give the all-zero thresholds windowmasker -mk_counts writes; no residue at all is an error
        Assert.That(ComputeWindowMaskerThresholds(new[] { ("s", "NNNN") }, 3), Is.EqualTo(new WindowMaskerThresholds(0, 0, 0, 0)));
        Assert.Throws<InvalidOperationException>(() => ComputeWindowMaskerThresholds(new[] { ("s", "") }, 3));
        Assert.Throws<ArgumentNullException>(() => ComputeWindowMaskerThresholds((IEnumerable<(string, string)>)null!));
        Assert.Throws<InvalidOperationException>(() => ComputeWindowMaskerThresholds(new Dictionary<int, long>()));
        // no countable k-mer ⇒ nothing to mask, nothing to derive
        Assert.That(FindRepetitiveRegions(new[] { ("s", "NNNNNNNN") }, 3, 3, 5, true, null, WindowMaskerOptions.NcbiDefaults), Is.Empty);
    }

    #region RepeatMasker class-overlap rule (A12-5)

    private static RepeatAnnotation Ann(string seq, int s, int e, string cls) => new(seq, s, e, cls, cls, 0, '+');

    [Test]
    public void CalculateRepeatContent_EqualStarts_LongerAnnotationIsCredited()
    {
        // ProcessRepeats sorts name, start asc, END DESC: SINE 0–99 is walked first and gets 100 bases; LINE 0–9
        // (listed first in the input) is contained and gets 0 — not the input-order result LINE 10 / SINE 90.
        var (total, _, classes) = CalculateRepeatContent(new[] { Ann("s", 0, 9, "LINE"), Ann("s", 0, 99, "SINE") }, 1000);
        Assert.That(total, Is.EqualTo(100));
        Assert.That(classes["SINE"], Is.EqualTo(100));
        Assert.That(classes["LINE"], Is.EqualTo(0));
    }

    [Test]
    public void CalculateRepeatContent_EarlierStartKeepsTheOverlap_AndFullTiesFollowInputOrder()
    {
        var (_, _, a) = CalculateRepeatContent(new[] { Ann("s", 50, 149, "SINE"), Ann("s", 0, 99, "LINE") }, 1000);
        Assert.That((a["LINE"], a["SINE"]), Is.EqualTo((100L, 50L)));
        var (_, _, b) = CalculateRepeatContent(new[] { Ann("s", 0, 49, "X"), Ann("s", 0, 49, "Y") }, 1000);
        Assert.That((b["X"], b["Y"]), Is.EqualTo((50L, 0L)));
    }

    [Test]
    public void CalculateRepeatContent_UncertainClassSuffix_IsGroupedOnRequest()
    {
        var anns = new[] { Ann("s", 0, 9, "LINE"), Ann("s", 20, 24, "LINE?") };
        var verbatim = CalculateRepeatContent(anns, 100).RepeatClassLengths;
        Assert.That((verbatim["LINE"], verbatim["LINE?"]), Is.EqualTo((10L, 5L)));
        var grouped = CalculateRepeatContent(anns, 100, groupUncertainClasses: true).RepeatClassLengths;
        Assert.That(grouped.Keys, Is.EqualTo(new[] { "LINE" }));
        Assert.That(grouped["LINE"], Is.EqualTo(15));
    }

    #endregion
}
