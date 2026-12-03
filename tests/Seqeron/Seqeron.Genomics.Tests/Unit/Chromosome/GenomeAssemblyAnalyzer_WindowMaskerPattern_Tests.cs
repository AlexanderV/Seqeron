using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-REPEAT-001 R1-WP11 (A12-3): WindowMasker discontiguous units (<c>CSeqMaskerWindowPattern</c>,
/// <c>CSeqMaskerWindowPatternAmbig</c>, <c>CSeqMasker::DoMask</c> unit_size = UnitSize() + BitCount(pattern);
/// NCBI C++ Toolkit <c>src/algo/winmask</c>). Oracle: <c>tools/review/oracles/B10/repeat_windowmasker_pattern_oracle.py</c>
/// (literal transcription; 5200 random cases (13 seeds x 400) incl. percentile thresholds, T_low/T_high clamps, N/R/Y, lower
/// case and the merge pass identical, among them the cases where the toolkit's pattern merge window never terminates =
/// InvalidOperationException).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_WindowMaskerPattern_Tests
{
    // seqs, pattern ('1' used / '0' skipped), W, T_threshold, T_extend, both strands, expected — Python oracle seed 2026.
    private static readonly object[][] PlainOracle =
    {
        new object[] { new[] { "CGCGGAGTGGCCCGGAGAGGCCGTTCAGAAATTGTCCCAATTAGTATGAGGGCTATCGGAGAGGCCCGGAGAGGCCCGAAGTGGCCCGGAGAGGCC" }, "1101011100", 10, 3, 3, false, new (string, int, int, int)[] { ("s0", 3, 23, 4), ("s0", 56, 95, 4) } },
        new object[] { new[] { "accctaggcagcccaagcagttctaaagggccatacttccatccccaggcagcccaggcagcccaggcagcccaggcagcgctggcagcccaggcagcccaggcag" }, "010100111", 9, 2, 2, true, new (string, int, int, int)[] { ("s0", 0, 19, 8), ("s0", 40, 105, 10) } },
        new object[] { new[] { "TTGCCCTTACCTATGTCTTTTAGACAGAGCGTGGCACGGTGGCACGGTGGCACGGTCGCACGGTGGCACAAAGAGCTGTGGCATCATGTACTGGTGGCACGGTYGCAC" }, "01111", 7, 2, 2, true, new (string, int, int, int)[] { ("s0", 0, 6, 7), ("s0", 11, 84, 7), ("s0", 89, 102, 7) } },
        new object[] { new[] { "TCTCACCAGATCCCAAGCCGGATACGTCCYCGGCCATGATTGACGTCATGATTGACGTCATGAnTGACGTGGTTTCACGTCAATRATGACGTCAATCAnGACGTCAATCATG" }, "1110111", 13, 3, 1, true, new (string, int, int, int)[] { ("s0", 32, 62, 7), ("s0", 85, 97, 7), ("s0", 99, 111, 7) } },
    };

    [TestCaseSource(nameof(PlainOracle))]
    public void FindRepetitiveRegions_DiscontiguousUnits_MatchWindowMaskerOracle(
        string[] seqs, string pattern, int w, int t, int e, bool both, (string, int, int, int)[] expected)
    {
        var named = seqs.Select((s, i) => ($"s{i}", s)).ToList();
        var got = FindRepetitiveRegions(named, 15, t, w, both, e, new WindowMaskerOptions { Pattern = pattern })
            .Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToArray();
        Assert.That(got, Is.EqualTo(expected));
    }

    // seqs, pattern, W, percentiles (low, extend, threshold, high), clamp, use_min, use_max, expected thresholds, expected regions.
    private static readonly object[][] PercentileOracle =
    {
        new object[] { new[] { "ATTTTNACGYTGGTAGACAGTTAGCATTCCTCACAATGTGTCAAGTNATCTTCCCGTCTACCTGT" }, "111110", 10, new double[] { 1.0, 75.0, 90.0, 100.0 }, true, -1, -1, new[] { 1, 1, 1, 2 }, new (string, int, int, int)[] { ("s0", 10, 64, 2) } },
        new object[] { new[] { "CCGAAGATCTAAAnGCTGCAGTNCGCTGCGCTGTTGACCTCGTGTCCYTCACAACYGCTGCGCTGCGCTGCGCTGCGCTN" }, "00111", 7, new double[] { 1.0, 10.0, 25.0, 99.8 }, true, 2, -1, new[] { 1, 1, 1, 11 }, new (string, int, int, int)[] { ("s0", 0, 78, 11) } },
        new object[] { new[] { "TTGAGATCAGTTACGTATCCACCAGCAAGCTCGCCGTTATTGACAAGTTGAGTCGAGTCGCGTTTGCGACTTTTTTGGTCATAAGTGTCGGCTCGACTCG" }, "11101", 6, new double[] { 10.0, 95.0, 95.0, 99.5 }, true, 2, -1, new[] { 1, 4, 4, 6 }, new (string, int, int, int)[] { ("s0", 49, 59, 6), ("s0", 65, 70, 6), ("s0", 90, 98, 6) } },
        new object[] { new[] { "TTCCGCAGTGGAAACCCGCGGACATATGGGGAGAATCGCCGAGAAGGAATGTAAGCAATGTAAGGAATGTAATGAGTCGGGCAACATTCCTTACATTCCTT" }, "1111101", 7, new double[] { 1.0, 95.0, 99.5, 99.8 }, true, 2, 3, new[] { 1, 4, 5, 5 }, new (string, int, int, int)[] { ("s0", 83, 98, 5) } },
    };

    [TestCaseSource(nameof(PercentileOracle))]
    public void DiscontiguousUnits_PercentileThresholds_MatchWindowMaskerOracle(
        string[] seqs, string pattern, int w, double[] p, bool clamp, int useMin, int useMax, int[] expectedIndex,
        (string, int, int, int)[] expected)
    {
        var named = seqs.Select((s, i) => ($"s{i}", s)).ToList();
        var th = ComputeWindowMaskerThresholds(named, 15, p[0], p[1], p[2], p[3], pattern);
        Assert.That(new[] { th.TLow, th.TExtend, th.TThreshold, th.THigh }, Is.EqualTo(expectedIndex));

        var options = new WindowMaskerOptions
        {
            Pattern = pattern,
            LowPercentile = clamp ? p[0] : null,
            ExtendPercentile = p[1],
            ThresholdPercentile = p[2],
            HighPercentile = clamp ? p[3] : null,
            UseMinCount = clamp && useMin >= 0 ? useMin : null,
            UseMaxCount = clamp && useMax >= 0 ? useMax : null,
        };
        var got = FindRepetitiveRegions(named, 15, 1, w, true, null, options)
            .Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToArray();
        Assert.That(got, Is.EqualTo(expected));
    }

    // seqs, pattern, W, T_threshold, T_extend, both, merge_cutoff_score, abs_merge_cutoff_dist, mean_merge_cutoff_dist,
    // merge_unit_step, expected (the merge pass changes the result in every row).
    private static readonly object[][] MergeOracle =
    {
        new object[] { new[] { "TCTCACCAGATCCCAAGCCGGATACGTCCYCGGCCATGATTGACGTCATGATTGACGTCATGAnTGACGTGGTTTCACGTCAATRATGACGTCAATCAnGACGTCAATCATG" }, "1110111", 13, 3, 1, true, 50, 4, 50, 3, new (string, int, int, int)[] { ("s0", 32, 62, 7), ("s0", 85, 111, 7) } },
        new object[] { new[] { "CCTGACGAAAACTGACGAAAACTGACGAAAACTGACGAAAACTGACGAAAACTGACGAAAACCTCAGCTCGTCACTTATTCTGGTCTGAACCGCCGCCGTTTTCGTCAGTTTTCGTCA" }, "1110", 5, 3, 3, false, 1, 0, 50, 1, new (string, int, int, int)[] { ("s0", 0, 117, 12) } },
        new object[] { new[] { "GCGGCATCGGTCTCTGACTCCCCTGACTCCCCTGACTCCCTTATGAACTGCAGCTGACTCCCCTGACTCCCCTGACTCCCCTGACTCCCCTGACTCCCCTGACTCCCCTGACNCCCCTGACTCCC" }, "11011", 8, 6, 3, true, 2, 20, 10, 1, new (string, int, int, int)[] { ("s0", 11, 124, 20) } },
        new object[] { new[] { "atacatrgccccagatagggcattagccccagatagggcattagctttgatctcgtgtggtgctaatgccctatctggggctaatgccctatctggggctaatgccctatctggggctaatgccctanctggg" }, "1001011000", 14, 6, 4, true, 2, 1, 120, 1, new (string, int, int, int)[] { ("s0", 8, 129, 11) } },
        new object[] { new[] { "ACTCTTTCGTGGCTTCACCAAGTAAGTTACGTCGCAGTAGCGGCACAGTAGCGGCATAGTAGCGGCACAGTAACGGCATCGTGACACTAATGATGATAGATGGGCTGATTTTCAGTAGCGGCACAGTAGCGGCA" }, "01001011", 10, 6, 5, true, 1, 1, 50, 1, new (string, int, int, int)[] { ("s0", 35, 133, 7) } },
    };

    [TestCaseSource(nameof(MergeOracle))]
    public void DiscontiguousUnits_MergePass_MatchesWindowMaskerOracle(
        string[] seqs, string pattern, int w, int t, int e, bool both, int cutoff, int abs, int mean, int step,
        (string, int, int, int)[] expected)
    {
        var named = seqs.Select((s, i) => ($"s{i}", s)).ToList();
        var options = new WindowMaskerOptions
        {
            Pattern = pattern, MergePass = true, MergeCutoffScore = cutoff, AbsMergeCutoffDistance = abs,
            MeanMergeCutoffDistance = mean, MergeUnitStep = step,
        };
        var merged = FindRepetitiveRegions(named, 15, t, w, both, e, options)
            .Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToArray();
        var plain = FindRepetitiveRegions(named, 15, t, w, both, e, new WindowMaskerOptions { Pattern = pattern })
            .Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToArray();
        Assert.That(merged, Is.EqualTo(expected));
        Assert.That(merged, Is.Not.EqualTo(plain), "the merge pass must matter in these oracle rows");
    }

    // Rows where CSeqMaskerWindowPatternAmbig (merge_unit_step > 1) cannot advance past the end of the data: the toolkit
    // loops forever, the port throws.
    private static readonly object[][] NonTerminatingOracle =
    {
        new object[] { new[] { "CTGAGCCCTGTCTGAGCCCTGTCTGAGCCCTGTGTAAATACATCGTCAGGGCCCTTATCAGTGGTAGTATTnACTAGATGCTAACGCAGAGTGTCAAGGACAGGGCTCAGACAGGGCTCAG" }, "001111", 9, 2, 2, true, 10, 4, 50, 3 },
        new object[] { new[] { "ACCATATGCACTGACTTTTGCGACACACGCAGCGTGGATGTTTTGGAAGTTTTAGGGATCGCCATTTCGTGGTTGCAAACTTCCAAAACTTCCAAAACTTCCAAAACTTCCAAAACTTCCAAAACTTCCA" }, "1111011", 13, 6, 4, true, 10, 1, 50, 3 },
    };

    [TestCaseSource(nameof(NonTerminatingOracle))]
    public void DiscontiguousUnits_MergeStepAbove1_ThatNeverTerminatesInTheToolkit_Throws(
        string[] seqs, string pattern, int w, int t, int e, bool both, int cutoff, int abs, int mean, int step)
    {
        var named = seqs.Select((s, i) => ($"s{i}", s)).ToList();
        var options = new WindowMaskerOptions
        {
            Pattern = pattern, MergePass = true, MergeCutoffScore = cutoff, AbsMergeCutoffDistance = abs,
            MeanMergeCutoffDistance = mean, MergeUnitStep = step,
        };
        Assert.Throws<InvalidOperationException>(() => FindRepetitiveRegions(named, 15, t, w, both, e, options).ToList());
        Assert.DoesNotThrow(() => FindRepetitiveRegions(named, 15, t, w, both, e, options with { MergeUnitStep = 1 }).ToList());
    }

    [Test]
    public void SpacedUnit_IgnoresSubstitutionsAtSkippedPositions_HandComputed()
    {
        // Pattern 1101: a unit is bases 0, 1, 3 of a 4-base span. ACGT, ACTT and ACAT all give the unit ACT, so with W = 4
        // (one unit per window) the three copies each score 3 although the contiguous 4-mers are all distinct.
        // Windows 0..8 hold units ACT, CGA, GTC, TAT, ACT, CTA, TTC, TAA, ACT; forward counts ACT = 3, the others 1.
        // T_threshold 3: window 0 opens [0,3], windows 1-3 (score 1 < T_extend 3, start <= cend) keep it,
        // window 4 (start 4 <= cend + 1) extends to 7, window 8 (8 <= 7 + 1) extends to 11 => one region [0, 11], copies 3.
        var seqs = new[] { ("s", "ACGTACTTACAT") };
        var spaced = FindRepetitiveRegions(seqs, 15, 3, 4, false, null, new WindowMaskerOptions { Pattern = "1101" }).ToList();
        Assert.That(spaced, Is.EqualTo(new[] { ("s", 0, 11, 3) }));

        var contiguous = FindRepetitiveRegions(seqs, 4, 3, 4, false).ToList();
        Assert.That(contiguous, Is.Empty, "every contiguous 4-mer is unique");
    }

    [Test]
    public void SpacedUnit_CountsBothStrands_HandComputed()
    {
        // Pattern 101 on ACT (span 3, W = 3, one window): the forward unit keeps bases 0 and 2 = AT; the reverse-complement
        // strand AGT gives the unit AT as well. Pooling both strands counts AT twice (>= T_threshold 2), one strand once.
        var seqs = new[] { ("s", "ACT") };
        var both = FindRepetitiveRegions(seqs, 15, 2, 3, true, null, new WindowMaskerOptions { Pattern = "101" }).ToList();
        Assert.That(both, Is.EqualTo(new[] { ("s", 0, 2, 2) }));
        var forward = FindRepetitiveRegions(seqs, 15, 2, 3, false, null, new WindowMaskerOptions { Pattern = "101" }).ToList();
        Assert.That(forward, Is.Empty);
    }

    [Test]
    public void AllOnesPattern_IsTheContiguousUnit_ForRegionsAndThresholds()
    {
        var rng = new Random(7);
        string Rand(int n) => new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string motif = Rand(9);
        var seqs = new List<(string, string)>
        {
            ("a", Rand(40) + string.Concat(Enumerable.Repeat(motif, 6)) + Rand(30)),
            ("b", Rand(25) + string.Concat(Enumerable.Repeat(motif, 4)) + Rand(10)),
        };
        foreach (bool both in new[] { true, false })
        {
            var viaPattern = FindRepetitiveRegions(seqs, 15, 3, 14, both, 2,
                new WindowMaskerOptions { Pattern = "11111", MergePass = true }).ToList();
            var contiguous = FindRepetitiveRegions(seqs, 5, 3, 14, both, 2, new WindowMaskerOptions { MergePass = true }).ToList();
            Assert.That(viaPattern, Is.EqualTo(contiguous));
            Assert.That(viaPattern, Is.Not.Empty);
        }

        Assert.That(ComputeWindowMaskerThresholds(seqs, 15, 50, 90, 95, 99, "11111"),
            Is.EqualTo(ComputeWindowMaskerThresholds(seqs, 5, 50, 90, 95, 99)));
    }

    [Test]
    public void FromNcbiPattern_MapsSkipBitsToTheMask()
    {
        // bit i set = position i skipped; span = UnitSize + BitCount.
        Assert.That(WindowMaskerOptions.FromNcbiPattern(0b0100u, 3), Is.EqualTo("1101"));
        Assert.That(WindowMaskerOptions.FromNcbiPattern(0u, 5), Is.EqualTo("11111"));
        Assert.That(WindowMaskerOptions.FromNcbiPattern(0b1001u, 2), Is.EqualTo("0110"));
        Assert.Throws<ArgumentException>(() => WindowMaskerOptions.FromNcbiPattern(0b1000u, 1), "bit 3 lies beyond span 2");
        Assert.Throws<ArgumentOutOfRangeException>(() => WindowMaskerOptions.FromNcbiPattern(1u, 0));
    }

    [Test]
    public void Pattern_ReplacesKmerSize_AndIsValidated()
    {
        var seqs = new[] { ("s", "ACGTACGTACGTACGTACGT") };
        // kmerSize is ignored (and not validated) with a pattern.
        Assert.DoesNotThrow(() => FindRepetitiveRegions(seqs, 0, 3, 8, true, null, new WindowMaskerOptions { Pattern = "1011" }).ToList());
        foreach (var bad in new[] { "", "000", "10x1", "1 01" })
            Assert.Throws<ArgumentException>(() => FindRepetitiveRegions(seqs, 4, 3, 8, true, null, new WindowMaskerOptions { Pattern = bad }), bad);
        // The window must hold at least one whole unit span.
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            FindRepetitiveRegions(seqs, 4, 3, 3, true, null, new WindowMaskerOptions { Pattern = "1011" }));
        Assert.Throws<ArgumentException>(() => ComputeWindowMaskerThresholds(seqs, 4, pattern: "0000"));
    }
}
