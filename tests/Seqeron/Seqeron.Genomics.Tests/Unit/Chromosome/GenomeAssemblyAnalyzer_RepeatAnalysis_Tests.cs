using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-REPEAT-001 (B10 sweep U3): <see cref="FindRepetitiveRegions"/> (NCBI WindowMasker model),
/// <see cref="FindTandemRepeats"/> (Tandem Repeats Finder, Benson 1999) and <see cref="CalculateRepeatContent"/>
/// (RepeatMasker "bases masked"), plus the canonical linguistic complexity behind <see cref="CalculateLocalQuality"/>.
/// Oracles: a literal Python port of WindowMasker (3000/3000 random cases identical); an independent cyclic
/// wraparound-DP scorer for TRF (346/348 scores identical; the two others are patterns &gt; 20, TRF's narrow band);
/// a Python linguistic-complexity implementation (300/300).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_RepeatAnalysis_Tests
{
    private const double Tol = 1e-9;

    private static string Rep(string u, int n) => string.Concat(Enumerable.Repeat(u, n));

    #region FindRepetitiveRegions (WindowMasker)

    // seqs, k, T_threshold, window, T_extend, bothStrands, expected (id, start, end, copies) — from the Python port of
    // CSeqMasker::DoMask (seq_masker.cpp) with CSeqMaskerWindow / CSeqMaskerScoreMean and win_mask_gen_counts counting.
    private static readonly object[][] WindowMaskerOracle =
    {
        new object[] { new[] { "CARTTCTCATGTAGCCAGAAGGCTGCAACTCATCGACTCTATGTAGTGACCGCGTCGATGTCAAACCCCGTCGAGCTACTTCGAGCTACTCGAGCTACTCGAGCTACTCGAGCTACTCGAGCTACTCGAGCTACCGAGCTACTCGAGCTACTCGAGCTACGGGGGAGCTCAGATATCCGATACAGGGATGAAGAAATAACCTCATCCCATT" }, 4, 1, 5, 1, true, new (string, int, int, int)[] { ("s0", 3, 210, 22) } },
        new object[] { new[] { "ACTAACGCCGCCGGGTCGTTACTCGAAAAGCAGGTGGAATTGGTGTATTCATCTTTCGTCTCNTTAnGATCTTTCGTCTCATTANGAGCTTGCTCGATTTGATCGATCTGCAAGGTGCTGTCTAGATAGATACCATGGCCCGGAAGTACGGG" }, 6, 1, 18, 1, false, new (string, int, int, int)[] { ("s0", 0, 61, 2), ("s0", 85, 151, 2) } },
        new object[] { new[] { "CATGCATGAAACAGATACATCGCTTGGGCCACGTAACAAAATGTGCTCCAACAAAATGTGCTCCAACAAAATGTGCTCCAGTCTAGAGCACACTAAATGGAGCACATTTTGTTGAGACATCTTAGAGGAGATAGGCGTAGATCCGGTRTGGAGCACATTTTGTTGGAGCACATTTTGTAnTAGCCGTGATGRAAGGTGGGNGAACGGGA" }, 6, 2, 19, 2, false, new (string, int, int, int)[] { ("s0", 27, 86, 3), ("s0", 89, 119, 4), ("s0", 148, 178, 4) } },
        new object[] { new[] { "TATCAATACTGAATAGGCTTTGGGGTTAAATTGGGGTTAAATTGGGGTTAAAACYTATGTTATACTCCYTGGGGTTAAAGTGTCGTAAGGATGAnGGCTCCTTGGGGTTAAATTGGGGTTAAATTGGGGTTAAATTGGGGTTAAATTGGGGTTAAAGC", "CCTCAGCCGTTGACCGCAACACCGTGAAGCACGGGTAAGTTGGGGTTAAATTGGGGTTAAATTGGGGTTAAATTGGGGTTAAAGCAGCAGTTGGGGTTAAATTGGGGTTAAAAAAGGCGAGAACTGCAGGAGAGCGTATTTGCGCAACCCTGAGGGTCTAGAGAGTCCACCT" }, 8, 3, 20, 2, false, new (string, int, int, int)[] { ("s0", 8, 53, 15), ("s0", 69, 89, 15), ("s0", 95, 157, 15), ("s1", 28, 122, 15) } },
        new object[] { new[] { "TCTCGGCAGCCCTTAACTCCGCGGATTTGGTTGGCCCCCTTGGCCCCCCCCCCTTGGCCCCCTTGGCCCCCTTGGCCCCCTTGGCCCCCTTGGCCCCCTTGGCCCCCTATCCCAGAGCAAATGATTGCTGG" }, 7, 5, 13, 2, true, new (string, int, int, int)[] { ("s0", 28, 109, 8) } },
        new object[] { new[] { "acgtcatatgcttggtaraacgtccctattatagttattagagggacaattatagttattaragggacaattatagttattattatagttattagagggacaattatagttattagagggacaattatagttattagagggacaagagggacaattatagttattaragggacaattatygttattagagggacaaaggggggttattatagttattagagggacattggtcctggttagtgtctctccgagcttggcatgagtttatgtcgcctaagcttctcactgg" }, 15, 5, 16, 1, false, new (string, int, int, int)[] { ("s0", 27, 60, 6), ("s0", 62, 165, 6), ("s0", 180, 225, 6) } },
        new object[] { new[] { "atgactactatccaaaagagttattgtttctttaggcgaacaaggacttattataaccttgcgccccccacttgttatctgagactgctggaagttgttttaatgcaagactacctacgtgccagttgcagtccccgagctgcttaggcactcgtcggg", "AAATGCAACCCATCCNGATGGCACATTCGAGnGTGARAGCAGCAAAGCAGTTGACCGAGCGCTTTGACCACAGG" }, 3, 3, 3, 2, true, new (string, int, int, int)[] { ("s0", 0, 158, 15), ("s1", 0, 14, 15), ("s1", 16, 30, 15), ("s1", 32, 35, 6), ("s1", 37, 73, 15) } },
        new object[] { new[] { "CATATCTGTCACCTTTGGAGATTCCGATATTATAACGTGGGCTCCTACCCGCACTAGGGTCGTACTCGGATTTGATTCGAGTCGTGTACCACGGCCTGGACTGGTGGTAAAGGCTCCGATTGGAGCGGCATAGCGGCATAGCGGCATTATC" }, 4, 1, 10, 1, false, new (string, int, int, int)[] { ("s0", 0, 150, 4) } },
        new object[] { new[] { "CCTATTAAGTGTATGTACGGCACGTGGGTCCTCAACAAATACGCCTATAACTTCCTGTATGGTCTTCCTGTATGGTCTTCCTGTATGGTCTTCCTGTATGGTCTTCCTGTATGGTTGTCGCCTG", "GTCTCGACCTCATGTTCACCATACCATACAGGAAGACCATACAGGAAGACCATACAGGAAGACCATACAGGAAGACAGGAAGACCATACCTTCCTGTATGGTCTTCCTGTATGGTCTTCCTGTATGGTAGGAAGACCATACAGGAAGACCATACAGGAAGCAACTCTGTAAAGCCTGTGCTTAACGTG" }, 6, 4, 7, 4, true, new (string, int, int, int)[] { ("s0", 8, 15, 15), ("s0", 49, 115, 16), ("s1", 16, 160, 16) } },
        new object[] { new[] { "AGATCCCGTGGAGCCCTGTTCCCAAGGACGTCAAGGACGTCAAGGACGTCAAGGACGTTCGCCCGAACAGACTTAAACTTGCCTCCGTTGCCACCAGCAGTCCGCCCTCCCAGCTTGCYAAAGTAAGGGCCGCCGGGGAA", "GTAGNATTGTCGCAGATATATCTGACCNGCGGATGATATAACCATTCACCTGGACCACGCAAGGACGTCAAGGACGTCAAGGACGTCAACGTCCTTGAGGYCGTCAAGRACGTCAAGGACGTGGTGTGCATCGAGCGGGCGGGTATCTCCGTTAAGCTAGCGGTTCGCCTGA" }, 6, 1, 7, 1, true, new (string, int, int, int)[] { ("s0", 0, 117, 12), ("s0", 119, 139, 1), ("s1", 5, 26, 3), ("s1", 28, 99, 12), ("s1", 101, 107, 8), ("s1", 109, 171, 9) } },
        new object[] { new[] { "ccctcaattgtgaaaacctcaagaccgcgccattcatgaacaaccttcgctgaacaaccttcgctgaacgcgaaggttgttcagcgaaggttgttcaaaccttcgctctcgcggatgcgaaggttgttcagcgaaggttgttcagcgaaggttgttcagcgaaggttgttcagcgaaggttgttcagcgaaggttgttcac", "tttntctccatgctagaatactttgactagtggttcggcgagatggaagttcaggaggcattgggtcgattgtaanttagccataacaaaatttgt" }, 8, 4, 9, 1, true, new (string, int, int, int)[] { ("s0", 35, 200, 11) } },
        new object[] { new[] { "tgaagtacgcaaatactcgtaaaagccttcgatacagcttagacagcaaacgattcaagagactggggtgaggtaacaacttgcaccagctatgagaccatgtccgaggatcgtgacgttgaccgcttgtgtgacgttgaccgcttgtgtgacgttgaccgcttgtgtgacgttgaccgcttgttgggtcagtggcgataatgtgacgttgaccgcttgtgtgacgttgaccgcttgtgtgacgttgaccgcttgtgtgacgttgaccgcttgtgtgacgttgaccgcttgttc" }, 15, 4, 15, 4, true, new (string, int, int, int)[] { ("s0", 112, 183, 9), ("s0", 201, 291, 9) } },
        new object[] { new[] { "TTCTGGGGACGAGGCCACTTTGGATCAAACAGAGTNCTTCAAACAGAGTACTTCAAACAGAGTACTTCAAACAGAGTACTTCAAACAGAGTACTTNAAACAGAGTACTTGAAGTACTCTGTTTGGATCTCGCTGCATGGGTCACT" }, 3, 6, 4, 3, true, new (string, int, int, int)[] { ("s0", 0, 34, 15), ("s0", 36, 94, 15), ("s0", 96, 144, 15) } },
        new object[] { new[] { "ACCTGCCCGCACTATGATGTGCCAAATCTAGGAAATTGTTCGCTCTGCCTACAAATGGACGACAAATTCGACGACAAATTCCCCGTGACCAGTGACGACAAACTGGTCACGGGGAATTTGTCGTCACTGGTCACGGGGAATTTGTCGTCATTCCCCGTGACCAGTGACGACAAATTCCCCGTGACCAGTCCCGTGACCAGTGACGACAAATTCCCCGTGACCAGTGACGACAAATTCCCCGTGACCAGTCGGAACTGCACCCTTTGGACAATTGGAAGCCGGAGAGACnCCGAGTTGTGnCGCT" }, 15, 5, 53, 4, true, new (string, int, int, int)[] { ("s0", 97, 153, 7), ("s0", 188, 252, 7) } },
    };

    [TestCaseSource(nameof(WindowMaskerOracle))]
    public void FindRepetitiveRegions_MatchesWindowMaskerOracle(
        string[] seqs, int k, int t, int w, int e, bool both, (string, int, int, int)[] expected)
    {
        var named = seqs.Select((s, i) => ($"s{i}", s)).ToList();

        var got = FindRepetitiveRegions(named, k, t, w, both, e)
            .Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToArray();

        Assert.That(got, Is.EqualTo(expected));
    }

    [Test]
    public void FindRepetitiveRegions_TandemArray_OneRegionWithMaxUnitCount()
    {
        // (CAG)×200: 6-mers CAGCAG/AGCAGC/GCAGCA occur 199/198/198 times ⇒ [0, 599], Copies 199.
        var r = FindRepetitiveRegions(new[] { ("s", Rep("CAG", 200)) }, 6, 3, 60).Single();

        Assert.That((r.Start, r.End, r.Copies), Is.EqualTo((0, 599, 199)));
    }

    [Test]
    public void FindRepetitiveRegions_UniqueSequence_NoRegion()
    {
        // de Bruijn-like unique 8-mers: every unit count is 1 < T_threshold 3.
        const string seq = "ACGTTGCAAGCTTCGATCCGGATAGCTAGGCTTAACCGGTTAGCCATGCAAT";
        Assert.That(FindRepetitiveRegions(new[] { ("s", seq) }, 8, 3, 20), Is.Empty);
    }

    [Test]
    public void FindRepetitiveRegions_CountsArePooledOverSequencesAndBothStrands()
    {
        // k = W = 5: a window is one unit and its score is the unit count. ACGTG ×2 on the forward strand and its
        // reverse complement CACGT once: forward-only counts are 2 (< 3, nothing); both strands count 3 each.
        var seqs = new[] { ("a", "ACGTG"), ("b", "ACGTG"), ("c", "CACGT") };

        Assert.That(FindRepetitiveRegions(seqs, 5, 3, 5, bothStrands: false), Is.Empty);

        var both = FindRepetitiveRegions(seqs, 5, 3, 5, bothStrands: true).ToList();
        Assert.That(both.Select(r => (r.SequenceId, r.Start, r.End, r.Copies)),
            Is.EqualTo(new[] { ("a", 0, 4, 3), ("b", 0, 4, 3), ("c", 0, 4, 3) }));
    }

    [Test]
    public void FindRepetitiveRegions_KmersWithAnyNonAcgtSymbolAreNotCounted()
    {
        // Three identical 5-mer units, each in its own sequence, but the third carries an IUPAC R: its unit is
        // skipped (Jellyfish / WindowMasker ambig rule) so the count of ACGTG stays 2 (< 3).
        var seqs = new[] { ("a", "ACGTG"), ("b", "ACGTG"), ("c", "ACRTG") };
        Assert.That(FindRepetitiveRegions(seqs, 5, 3, 5, bothStrands: false), Is.Empty);
    }

    [Test]
    public void FindRepetitiveRegions_IsCaseInsensitive()
    {
        string seq = Rep("CAG", 200);
        var upper = FindRepetitiveRegions(new[] { ("s", seq) }, 6, 3, 60).ToList();
        var lower = FindRepetitiveRegions(new[] { ("s", seq.ToLowerInvariant()) }, 6, 3, 60).ToList();
        Assert.That(lower, Is.EqualTo(upper));
    }

    [Test]
    public void FindRepetitiveRegions_DefaultWindow_IsUnitSpanPlus4()
    {
        // A20-7: NCBI seq_masker.cpp:119 `if( window_size == 0 ) window_size = ustat->UnitSize() + 4;`
        // (k = 6 -> 10 bases; contiguous k = 15 -> 19; discontiguous pattern 1101 (span 4) -> 8).
        var seqs = new[] { ("s", Rep("CAG", 200) + "TTGACCATGGTCAAGT" + Rep("CAG", 120)) };
        Assert.That(WindowMaskerDefaultWindowExtra, Is.EqualTo(4));
        Assert.That(FindRepetitiveRegions(seqs, 6, 3).ToList(), Is.EqualTo(FindRepetitiveRegions(seqs, 6, 3, 10).ToList()));
        Assert.That(FindRepetitiveRegions(seqs, 6, 3).ToList(), Is.Not.EqualTo(FindRepetitiveRegions(seqs, 6, 3, 100).ToList()));
        Assert.That(FindRepetitiveRegions(seqs, minCopies: 3).ToList(), Is.EqualTo(FindRepetitiveRegions(seqs, 15, 3, 19).ToList()));
        var pat = new WindowMaskerOptions { Pattern = "1101" };
        Assert.That(FindRepetitiveRegions(seqs, minCopies: 3, options: pat).ToList(), Is.EqualTo(FindRepetitiveRegions(seqs, 15, 3, 8, options: pat).ToList()));
        // a window shorter than the unit span is still rejected
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, 6, 3, 5));
    }

    private static (string, string)[] WindowMaskerCorpus()
    {
        // 12 random 500-base sequences sharing two mutated 80-base repeat families (deterministic).
        var rng = new Random(20261205);
        string Rnd(int n) => new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var fams = new[] { Rnd(80), Rnd(80) };
        string Mut(string f) => new string(f.Select(c => rng.NextDouble() < 0.04 ? "ACGT"[rng.Next(4)] : c).ToArray());
        return Enumerable.Range(0, 12).Select(i => ($"s{i}", Rnd(150) + Mut(fams[i % 2]) + Rnd(120) + Mut(fams[(i + 1) % 2]) + Rnd(150))).ToArray();
    }

    [Test]
    public void FindRepetitiveRegions_DefaultThresholds_AreWindowMaskerPercentileSet()
    {
        // A21-11: null minCopies / options = WindowMaskerOptions.NcbiDefaults (-th 90,99,99.5,99.8, win_mask_config.cpp);
        // the count mode (minCopies / extendCopies given) is the explicit former behaviour (T_threshold 3, raw counts).
        var seqs = WindowMaskerCorpus();
        var byDefault = FindRepetitiveRegions(seqs, 8).ToList();
        var explicitNcbi = FindRepetitiveRegions(seqs, 8, options: WindowMaskerOptions.NcbiDefaults).ToList();
        var countMode = FindRepetitiveRegions(seqs, 8, minCopies: 3).ToList();
        var thresholds = ComputeWindowMaskerThresholds(seqs, 8);

        Assert.Multiple(() =>
        {
            Assert.That(byDefault, Is.EqualTo(explicitNcbi));
            Assert.That(byDefault, Is.Not.Empty);
            Assert.That(byDefault, Is.Not.EqualTo(countMode), "the percentile set is not the unsourced count 3");
            // the percentile thresholds drive the call: the same call with those counts and T_low / T_high is identical
            Assert.That(FindRepetitiveRegions(seqs, 8, thresholds.TThreshold, null, true, thresholds.TExtend,
                new WindowMaskerOptions { TLow = thresholds.TLow, THigh = thresholds.THigh }).ToList(), Is.EqualTo(byDefault));
            // extendCopies alone also selects count mode (T_threshold falls back to 3)
            Assert.That(FindRepetitiveRegions(seqs, 8, extendCopies: 2).ToList(), Is.EqualTo(FindRepetitiveRegions(seqs, 8, 3, null, true, 2).ToList()));
            // options that set no threshold (merge pass only) are completed with the NCBI percentile set
            Assert.That(FindRepetitiveRegions(seqs, 8, options: new WindowMaskerOptions { MergePass = true }).ToList(),
                Is.EqualTo(FindRepetitiveRegions(seqs, 8, options: WindowMaskerOptions.NcbiDefaults with { MergePass = true }).ToList()));
            // options that shape a threshold keep the rest unset: T_threshold = the count 3
            Assert.That(FindRepetitiveRegions(seqs, 8, options: new WindowMaskerOptions { TLow = 2 }).ToList(),
                Is.EqualTo(FindRepetitiveRegions(seqs, 8, 3, options: new WindowMaskerOptions { TLow = 2 }).ToList()));
        });
    }

    [Test]
    public void FindRepetitiveRegions_InvalidArguments_ThrowEagerly()
    {
        var seqs = new[] { ("s", "ACGT") };
        Assert.Throws<ArgumentNullException>(() => FindRepetitiveRegions(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, kmerSize: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, minCopies: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, kmerSize: 15, windowSize: 14));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, minCopies: 3, extendCopies: 4));
        // F5702: windowmasker accepts -t_extend 0 (= not given) and rejects negative values
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, extendCopies: -1));
    }

    [Test]
    public void FindRepetitiveRegions_ShortOrEmptySequences_YieldNothing()
    {
        Assert.That(FindRepetitiveRegions(new[] { ("s", "ACGT"), ("e", "") }, 5, 1, 10), Is.Empty);
    }

    #endregion

    #region FindRepetitiveRegions merge pass (CSeqMasker::DoMask merge_pass)

    // seq, k, T_threshold, window, T_extend, bothStrands, merge_cutoff_score, abs_merge_cutoff_dist,
    // mean_merge_cutoff_dist, merge_unit_step, expected with the merge pass, expected without it — from
    // tools/review/oracles/B10/repeat_windowmasker_merge_oracle.py (literal port of seq_masker.cpp DoMask merge block,
    // MergeAvg/Merge/mitem, CSeqMaskerScoreMeanGlob, CSeqMaskerWindowAmbig; 1800/1800 random cases identical to the C#,
    // 7860 regions). The first three rows use the win_mask_config.cpp defaults (50 / 8 / 50 / 1).
    private static readonly object[][] WindowMaskerMergeOracle =
    {
        new object[] { "CCACCACCAAGCACTCCAATTTACTGTTAGCGnTACGnTTTCTTAGGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCCCTAGAGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCGGTGGCGTCCTCGACGCCACCGACGCCACCGACGCCACCGACGCCACCGACGCCACC", 8, 4, 8, 2, true, 50, 8, 50, 1, new (string, int, int, int)[] { ("s0", 46, 168, 18), ("s0", 171, 216, 18) }, new (string, int, int, int)[] { ("s0", 46, 81, 18), ("s0", 88, 168, 18), ("s0", 171, 216, 18) } },
        new object[] { "CGGGGGAGCAAAGCCGGAACATCAAGTAGTGTAGAAGGCCAAAGCCAAAGTGCATGTAGCCAAAGCCNAAGCCAAAGCCAAAGCCAAAGCCAAAGCCAAA", 6, 6, 6, 1, true, 50, 8, 50, 1, new (string, int, int, int)[] { ("s0", 8, 99, 8) }, new (string, int, int, int)[] { ("s0", 8, 66, 8), ("s0", 68, 99, 8) } },
        new object[] { "GAATTGCTGGTCGAGGGTAAACACGTAGGTGACACCATAGAAGGAGCGTGAGAGGGTTGGGTTGGGTTGGGTTGGGTTGGGTTGGGTTTCGCCAATTTTTCCATGGACTCCTGGTCCGGGTTGGGTTGGGTTGGGTTGGGTTGGGTTGGGTTGGGTTGGGTTGAGATCTCCTCAATCGGGTTGGGTTGGGTT", 3, 2, 4, 2, false, 50, 8, 50, 1, new (string, int, int, int)[] { ("s0", 0, 191, 23) }, new (string, int, int, int)[] { ("s0", 0, 18, 23), ("s0", 20, 191, 23) } },
        new object[] { "CTCCACCCCTAGAGTGTCTTGACGCTTTTAGAGACGAGTGATAGTCTGGGGTCACGNTAGTCTGGGGTCACGNGCAAAATGCGGACCTYGCACGTGACCCCAGACTAACGTGACCCCAGACTAACGTGACCCCAGACTAACGnGACCCCAGACTAACGTGACCCCAGACTATCGGAACGTGACCCCAGACTAACGTGANCCCAGACTAACGTGACCCCAGACTACTACGTGACCCCAGACTAACGTGACCCCAGACTA", 8, 3, 11, 2, true, 1, 4, 0, 2, new (string, int, int, int)[] { ("s0", 38, 71, 12), ("s0", 89, 197, 12), ("s0", 199, 257, 12) }, new (string, int, int, int)[] { ("s0", 38, 55, 12), ("s0", 57, 71, 12), ("s0", 89, 141, 12), ("s0", 143, 197, 12), ("s0", 199, 257, 12) } },
        new object[] { "CACTCGGACGAACCGCCACCACCGCCACCACCGCCACCAnCGCCACCACCGCCACCACCGCCACCACCGCCACCTGAAGACCGCCACCACCGCCACCACCGCCACCACCGCCACCACCGCCACCACCGCCACCACCGCCACCACCGCCACCGCCTTCGAGATTACCGCCACCACCGCCACCACCGCCACCACCGCCACCACCGCCACCACCGCCACCACCGCCACCACCGCCACCACCGCCACC", 8, 8, 11, 1, true, 10, 4, 10, 3, new (string, int, int, int)[] { ("s0", 9, 243, 23) }, new (string, int, int, int)[] { ("s0", 9, 38, 23), ("s0", 40, 243, 23) } },
        new object[] { "GTGACACTTACGTCGAATCGTAGCCATGAAGAGACGGGAAACATAAATGAGAGCTTGGACAAGAGTACTGGCTGGCTGGCTGGCTCAGCCAGNCTGGATCCGCAAAGCCAGCCAGCCAGCCAGCCAGCCAGCCAGCCAGCCAGCCGGCTGGCTGGCT", 3, 8, 5, 1, true, 5, 1, 10, 1, new (string, int, int, int)[] { ("s0", 19, 156, 21) }, new (string, int, int, int)[] { ("s0", 19, 91, 21), ("s0", 93, 156, 21) } },
    };

    [TestCaseSource(nameof(WindowMaskerMergeOracle))]
    public void FindRepetitiveRegions_MergePass_MatchesWindowMaskerOracle(
        string seq, int k, int t, int w, int e, bool both, int mergeCutoff, int absDist, int meanDist, int unitStep,
        (string, int, int, int)[] merged, (string, int, int, int)[] plain)
    {
        var input = new[] { ("s0", seq) };
        var options = new WindowMaskerOptions
        {
            MergePass = true, MergeCutoffScore = mergeCutoff, AbsMergeCutoffDistance = absDist,
            MeanMergeCutoffDistance = meanDist, MergeUnitStep = unitStep,
        };

        var withMerge = FindRepetitiveRegions(input, k, t, w, both, e, options)
            .Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToArray();
        var withoutMerge = FindRepetitiveRegions(input, k, t, w, both, e)
            .Select(r => (r.SequenceId, r.Start, r.End, r.Copies)).ToArray();

        Assert.That(withMerge, Is.EqualTo(merged));
        Assert.That(withoutMerge, Is.EqualTo(plain), "merge pass is opt-in (win_mask_config.cpp merge_pass false)");
    }

    [Test]
    public void FindRepetitiveRegions_MergePassDefaults_AreWinMaskConfigValues()
    {
        var o = new WindowMaskerOptions();
        Assert.Multiple(() =>
        {
            Assert.That(o.MergePass, Is.False);
            Assert.That(o.MergeCutoffScore, Is.EqualTo(50));
            Assert.That(o.AbsMergeCutoffDistance, Is.EqualTo(8));
            Assert.That(o.MeanMergeCutoffDistance, Is.EqualTo(50));
            Assert.That(o.MergeUnitStep, Is.EqualTo(1));
        });
    }

    [Test]
    public void FindRepetitiveRegions_MergePass_InvalidOptions_Throw()
    {
        var seqs = new[] { ("s", Rep("ACGTTGCA", 10)) };
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, 4, 2, 8, true, 2, new WindowMaskerOptions { MergePass = true, MergeUnitStep = 0 }).ToList());
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, 4, 2, 8, true, 2, new WindowMaskerOptions { MergePass = true, MergeUnitStep = 256 }).ToList());
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, 4, 2, 8, true, 2, new WindowMaskerOptions { MergePass = true, MergeCutoffScore = -1 }).ToList());
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, 4, 2, 8, true, 2, new WindowMaskerOptions { MergePass = true, AbsMergeCutoffDistance = -1 }).ToList());
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveRegions(seqs, 4, 2, 8, true, 2, new WindowMaskerOptions { MergePass = true, MeanMergeCutoffDistance = -1 }).ToList());
    }

    #endregion

    #region FindTandemRepeats TRF parameters (trf file Match Mismatch Delta PM PI Minscore MaxPeriod)

    // Oracle: repeat_trf_wdp_oracle.py (cyclic wraparound DP, parameter sets 2/3/3, 2/5/5, 1/3/3, 3/7/7, 2/7/7, 2/4/6):
    // 237/237 reported intervals (consensus <= 20) have the oracle's WDP score under the same parameters.
    [Test]
    public void FindTandemRepeats_TrfParameters_MatchRepeatFinderWithSameParameters()
    {
        string seq = "GATTACAGGT" + Rep("ACGTTGCAAT", 3) + "ACG" + Rep("ACGTTGCAAT", 4) + "TTGAC" + Rep("CAG", 12) + "ATCGGATC";
        foreach (var (m, x, d, pm, pi, ms, mp) in new[]
                 { (2, 7, 7, 80, 10, 50, 500), (2, 3, 3, 80, 10, 40, 100), (1, 3, 3, 75, 20, 30, 60), (3, 7, 7, 80, 10, 80, 500) })
        {
            var p = new TandemRepeatsFinderParameters
            {
                MatchWeight = m, MismatchPenalty = x, IndelPenalty = d, MatchProbability = pm, IndelProbability = pi,
                MinScore = ms, MaxPeriod = mp,
            };
            var expected = RepeatFinder.FindApproximateTandemRepeats(seq, p, 1)
                .Select(r => (r.Start, r.Start + r.SpanLength - 1, r.Consensus, r.CopyNumber)).ToList();

            var got = FindTandemRepeats(new[] { ("s", seq) }, 1, 50, 0, 50, p)
                .Select(r => (r.Start, r.End, r.Unit, r.Copies)).ToList();

            Assert.That(got, Is.EqualTo(expected), $"{m} {x} {d} {pm} {pi} {ms} {mp}");
        }
    }

    [Test]
    public void FindTandemRepeats_TrfParameters_ChangeTheResult()
    {
        string seq = Rep("ACGTTGCAAT", 3) + "ACG" + Rep("ACGTTGCAAT", 4);
        var strict = new TandemRepeatsFinderParameters { MismatchPenalty = 7, IndelPenalty = 7, MinScore = 50 };
        var lenient = new TandemRepeatsFinderParameters { MismatchPenalty = 3, IndelPenalty = 3, MinScore = 50 };

        var a = FindTandemRepeats(new[] { ("s", seq) }, 2, 50, 0, 50, strict).ToList();
        var b = FindTandemRepeats(new[] { ("s", seq) }, 2, 50, 0, 50, lenient).ToList();

        Assert.That(a, Is.Not.Empty);
        Assert.That(b, Is.Not.EqualTo(a), "Mismatch/Delta penalties reach the TRF alignment");
    }

    [Test]
    public void FindTandemRepeats_MinCopiesZeroOrOne_IsTrfOwnOutput()
    {
        // TRF reports arrays down to ~1.9 copies; minCopies 3 (Seqeron default) removes them, 0 and 1 do not.
        string seq = "GATTACAGGTCCA" + Rep("ACGTTGCAATGCC", 2) + "TTGACCTAGGA";
        var trf = new TandemRepeatsFinderParameters { MinScore = 30 };
        var all = FindTandemRepeats(new[] { ("s", seq) }, 2, 50, 0, 30, trf).ToList();
        var one = FindTandemRepeats(new[] { ("s", seq) }, 2, 50, 1, 30, trf).ToList();
        var def = FindTandemRepeats(new[] { ("s", seq) }, 2, 50, 3, 30, trf).ToList();

        Assert.That(all, Is.Not.Empty);
        Assert.That(one, Is.EqualTo(all));
        Assert.That(all.Min(r => r.Copies), Is.LessThan(3));
        Assert.That(def, Is.Empty);
    }

    [Test]
    public void FindTandemRepeats_InvalidTrfParameters_Throw()
    {
        var seqs = new[] { ("s", "ACGT") };
        Assert.Throws<ArgumentOutOfRangeException>(() => FindTandemRepeats(seqs, 2, 50, 3, 50, new TandemRepeatsFinderParameters { MatchProbability = 70 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindTandemRepeats(seqs, 2, 50, 3, 50, new TandemRepeatsFinderParameters { MatchWeight = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindTandemRepeats(seqs, 2, 50, 3, 50, new TandemRepeatsFinderParameters { IndelProbability = 101 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindTandemRepeats(seqs, 2, 50, 3, 50, new TandemRepeatsFinderParameters { MaxPeriod = 1 }));
    }

    #endregion

    #region FindTandemRepeats (TRF)

    [Test]
    public void FindTandemRepeats_PerfectArray_TrfValues()
    {
        // (CAG)×30: TRF period 3, 30 copies, 100 % matches, score 2·90 = 180.
        var r = FindTandemRepeats(new[] { ("s", Rep("CAG", 30)) }).Single();

        Assert.That((r.Start, r.End, r.Unit), Is.EqualTo((0, 89, "CAG")));
        Assert.That(r.Copies, Is.EqualTo(30.0).Within(Tol));
        Assert.That(r.Purity, Is.EqualTo(1.0).Within(Tol));
    }

    [Test]
    public void FindTandemRepeats_FlankedArray_FractionalCopyNumberAndPhase()
    {
        // ACGTGCATTG · (CAG)×9 · TGCATC: the G before the array extends it by one base, so TRF reports
        // [9, 36] (28 bp, score 56), consensus GCA (phase of the first repeat base), 28/3 copies.
        var r = FindTandemRepeats(
            new[] { ("s", "ACGTGCATTG" + Rep("CAG", 9) + "TGCATC") }, 3, 5, 5).Single();

        Assert.That((r.Start, r.End, r.Unit), Is.EqualTo((9, 36, "GCA")));
        Assert.That(r.Copies, Is.EqualTo(28.0 / 3.0).Within(Tol));
        Assert.That(r.Purity, Is.EqualTo(1.0).Within(Tol));
    }

    [Test]
    public void FindTandemRepeats_MatchesRepeatFinderTrfRows()
    {
        // The method is the TRF finder (RepeatFinder.FindApproximateTandemRepeats, recommended parameters
        // 2 7 7 80 10 50) with period / copy / score filters, not a second implementation.
        string seq = "GATTACAGATTACA" + Rep("ACGTTGA", 14) + "TTGCAGGCATC";
        var parameters = new TandemRepeatsFinderParameters { MaxPeriod = 50, MinScore = 50 };
        var expected = RepeatFinder.FindApproximateTandemRepeats(seq, parameters, 2)
            .Where(r => r.CopyNumber >= 3)
            .Select(r => ("s", r.Start, r.Start + r.SpanLength - 1, r.Consensus, r.CopyNumber, r.PercentMatches / 100.0))
            .ToList();

        var got = FindTandemRepeats(new[] { ("s", seq) }, 2, 50, 3).ToList();

        Assert.That(got, Is.Not.Empty);
        Assert.That(got, Is.EqualTo(expected));
    }

    [Test]
    public void FindTandemRepeats_DefaultsAreTrf_Period1To500_NoCopyFilter()
    {
        // A20-6: TRF 4.10 has no built-in defaults (trf.c usage lines 36-45; MaxPeriod 1..2000, lines 254-257); the README
        // (line 213) recommends "2 7 7 80 10 50 500", and TRF reports every alignment scoring >= Minscore (copies down to ~1.9),
        // so the defaults are period 1..500, Minscore 50 and no copy-number filter = RepeatFinder's TRF output, row for row.
        string seq = "GATTACAGATTACA" + Rep("ACGTTGA", 14) + "TTGCAGGCATC" + Rep("A", 40) + "GCTAGCTTGACCAGTTGCA";
        var trf = new TandemRepeatsFinderParameters { MaxPeriod = 500, MinScore = 50 };
        var expected = RepeatFinder.FindApproximateTandemRepeats(seq, trf, 1)
            .Select(r => ("s", r.Start, r.Start + r.SpanLength - 1, r.Consensus, r.CopyNumber, r.PercentMatches / 100.0))
            .ToList();

        var byDefault = FindTandemRepeats(new[] { ("s", seq) }).ToList();

        Assert.That(byDefault, Is.EqualTo(expected));
        Assert.That(byDefault.Any(r => r.Unit.Length == 1), Is.True, "mononucleotide period 1 is reported (default minUnitLength 1)");
        Assert.That(byDefault, Is.EqualTo(FindTandemRepeats(new[] { ("s", seq) }, 1, 500, 0, 50)));
        // the old defaults (period 2..50, >= 3 copies) are an explicit, narrower mode
        Assert.That(FindTandemRepeats(new[] { ("s", seq) }, 2, 50, 3).All(r => r.Unit.Length >= 2 && r.Copies >= 3), Is.True);
    }

    [Test]
    public void FindTandemRepeats_DefaultMaxPeriod500_ReportsLongUnit()
    {
        // A 120-bp unit repeated 4 times: only found when the period bound reaches 120 (old default 50 could not).
        var rnd = new Random(77);
        string unit = new(Enumerable.Range(0, 120).Select(_ => "ACGT"[rnd.Next(4)]).ToArray());
        var seqs = new[] { ("s", string.Concat(Enumerable.Repeat(unit, 4))) };
        Assert.That(FindTandemRepeats(seqs).Any(r => r.Unit.Length == 120), Is.True);
        Assert.That(FindTandemRepeats(seqs, 2, 50, 0).Any(r => r.Unit.Length == 120), Is.False);
    }

    [Test]
    public void FindTandemRepeats_BelowMinScore_NotReported()
    {
        // (AT)×4 scores 2·8 = 16 < Minscore 50; lowering Minscore to 16 reports it.
        var seq = new[] { ("s", "GCGCTAGGAC" + "ATATATAT" + "CCTAGGGTCA") };
        Assert.That(FindTandemRepeats(seq, 2, 50, 3), Is.Empty);
        Assert.That(FindTandemRepeats(seq, 2, 50, 3, minScore: 16).Any(r => r.Unit.Length == 2), Is.True);
    }

    [Test]
    public void FindTandemRepeats_MinCopiesAndPeriodRange_Filter()
    {
        var seq = new[] { ("s", Rep("ACGTT", 20)) };
        Assert.That(FindTandemRepeats(seq, 2, 50, 21), Is.Empty);               // 20 copies < 21
        Assert.That(FindTandemRepeats(seq, 6, 50, 3), Is.Empty);                // period 5 < minUnitLength 6
        Assert.That(FindTandemRepeats(seq, 2, 4, 3), Is.Empty);                 // period 5 > MaxPeriod 4
        Assert.That(FindTandemRepeats(seq, 2, 50, 3).Single().Unit.Length, Is.EqualTo(5));
    }

    [Test]
    public void FindTandemRepeats_NNeverMatches()
    {
        // N never matches in TRF (every N column costs −7): a 12-N run (−84) is bridged by the 2·45 = 90
        // gain of the second array (one repeat spanning it), a 40-N run (−280) is not: two separate arrays.
        string bridged = Rep("CAG", 15) + new string('N', 12) + Rep("CAG", 15);
        var one = FindTandemRepeats(new[] { ("s", bridged) }).ToList();
        Assert.That(one, Has.Count.EqualTo(1));
        Assert.That((one[0].Start, one[0].End), Is.EqualTo((0, bridged.Length - 1)));

        string split = Rep("CAG", 15) + new string('N', 40) + Rep("CAG", 15);
        var two = FindTandemRepeats(new[] { ("s", split) }).ToList();
        Assert.That(two.Select(x => (x.Start, x.End)), Is.EqualTo(new[] { (0, 44), (85, 129) }));
    }

    [Test]
    public void FindTandemRepeats_NoRepeat_Empty()
    {
        Assert.That(FindTandemRepeats(new[] { ("s", "ACGTGCATACGTGCATACGT") }), Is.Empty);
        Assert.That(FindTandemRepeats(new[] { ("s", "") }), Is.Empty);
    }

    [Test]
    public void FindTandemRepeats_InvalidArguments_ThrowEagerly()
    {
        var seqs = new[] { ("s", "ACGT") };
        Assert.Throws<ArgumentNullException>(() => FindTandemRepeats(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindTandemRepeats(seqs, minUnitLength: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindTandemRepeats(seqs, minUnitLength: 5, maxUnitLength: 4));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindTandemRepeats(seqs, maxUnitLength: 2001));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindTandemRepeats(seqs, minCopies: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindTandemRepeats(seqs, minScore: 0));
    }

    #endregion

    #region CalculateRepeatContent (RepeatMasker bases masked)

    private static RepeatAnnotation Ann(string seq, int s, int e, string cls) => new(seq, s, e, cls, cls, 0, '+');

    [Test]
    public void CalculateRepeatContent_OverlappingAnnotations_AreCountedOnce()
    {
        // LINE 0–99, SINE 50–149 (overlap 50), SINE 120–130 (contained), same sequence: union 0–149 = 150 bases.
        // The overlap goes to the annotation that starts first (ProcessRepeats order): LINE 100, SINE 50.
        var (total, pct, classes) = CalculateRepeatContent(
            new[] { Ann("s", 0, 99, "LINE"), Ann("s", 50, 149, "SINE"), Ann("s", 120, 130, "SINE") }, 1000);

        Assert.That(total, Is.EqualTo(150));
        Assert.That(pct, Is.EqualTo(15.0).Within(Tol));
        Assert.That(classes["LINE"], Is.EqualTo(100));
        Assert.That(classes["SINE"], Is.EqualTo(50));
        Assert.That(classes.Values.Sum(), Is.EqualTo(total));
    }

    [Test]
    public void CalculateRepeatContent_SameCoordinatesOnDifferentSequences_AreSeparate()
    {
        var (total, _, _) = CalculateRepeatContent(new[] { Ann("a", 0, 99, "LINE"), Ann("b", 0, 99, "LINE") }, 1000);
        Assert.That(total, Is.EqualTo(200));
    }

    [Test]
    public void CalculateRepeatContent_AdjacentAnnotations_AddUp_AndInputOrderIsIrrelevantForTotal()
    {
        var (total, _, classes) = CalculateRepeatContent(new[] { Ann("s", 100, 149, "SINE"), Ann("s", 0, 99, "LINE") }, 1000);
        Assert.That(total, Is.EqualTo(150));
        Assert.That(classes["LINE"], Is.EqualTo(100));
        Assert.That(classes["SINE"], Is.EqualTo(50));
    }

    [Test]
    public void CalculateRepeatContent_RandomAnnotations_MatchPerBaseOracle()
    {
        var rng = new Random(20261125);
        for (int trial = 0; trial < 2000; trial++)
        {
            int nSeq = rng.Next(1, 4);
            var anns = new List<RepeatAnnotation>();
            int count = rng.Next(0, 12);
            for (int i = 0; i < count; i++)
            {
                int s = rng.Next(0, 80), e = s + rng.Next(0, 30);
                anns.Add(Ann("q" + rng.Next(nSeq), s, e, "C" + rng.Next(3)));
            }

            // Naive oracle: mark every base once, attribute it to the first annotation in RepeatMasker's order
            // (start asc, end desc — ProcessRepeats _sortByNameBeginEndrevSWrev — then input order).
            var owner = new Dictionary<(string, int), string>();
            foreach (var (a, _) in anns.Select((a, i) => (a, i)).OrderBy(x => x.a.Start).ThenByDescending(x => x.a.End).ThenBy(x => x.i))
                for (int p = a.Start; p <= a.End; p++)
                    owner.TryAdd((a.SequenceId, p), a.RepeatClass);

            var (total, pct, classes) = CalculateRepeatContent(anns, 100_000);

            Assert.That(total, Is.EqualTo(owner.Count));
            Assert.That(pct, Is.EqualTo(owner.Count * 100.0 / 100_000).Within(Tol));
            foreach (var g in owner.GroupBy(kv => kv.Value))
                Assert.That(classes[g.Key], Is.EqualTo(g.Count()));
            Assert.That(classes.Values.Sum(), Is.EqualTo(total));
        }
    }

    [Test]
    public void CalculateRepeatContent_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => CalculateRepeatContent(null!, 100));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateRepeatContent(Array.Empty<RepeatAnnotation>(), -1));
        Assert.Throws<ArgumentException>(() => CalculateRepeatContent(new[] { Ann("s", 10, 5, "X") }, 100));
        Assert.Throws<ArgumentException>(() => CalculateRepeatContent(new[] { Ann("s", -1, 5, "X") }, 100));
        // more masked bases than genome bases is impossible
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateRepeatContent(new[] { Ann("s", 0, 199, "X") }, 100));
    }

    #endregion

    #region Linguistic complexity (canonical) in CalculateLocalQuality

    [Test]
    public void CalculateLocalQuality_Complexity_IsCanonicalLinguisticComplexity()
    {
        // Window values: Python Troyanskaya LC oracle (m = 10, alphabet 4 extended by N) 300/300 identical.
        string[] windows = { "ACGTACGT", Rep("A", 50), "ACGTNNACGTTGCA", "ACGATCGATTAGCCGATAGGCTA" };
        foreach (var w in windows)
        {
            var q = CalculateLocalQuality(new[] { ("s", w) }).Single();
            Assert.That(q.Complexity, Is.EqualTo(SequenceComplexity.CalculateLinguisticComplexity(w)).Within(Tol), w);
        }
    }

    [Test]
    public void CalculateLocalQuality_Complexity_CountsWordsContainingN()
    {
        // Canonical LC keeps N as a fifth symbol (Orlov & Potapov 2004): "ACNGT" has V = 5,4,3,2,1 and
        // a = 5 ⇒ Σmin(5^i, 6−i) = 5+4+3+2+1: LC = 15/15 = 1 (the old private routine skipped N-words, ≠ 1 here).
        Assert.That(CalculateLocalQuality(new[] { ("s", "ACNGT") }).Single().Complexity, Is.EqualTo(1.0).Within(Tol));
    }

    #endregion
}
