// ASSEMBLY-CORRECT-001 — R1-WP8 (A9-3 automatic cut-off, A9-5 MusketExact)
// Evidence: docs/Evidence/ASSEMBLY-CORRECT-001-Evidence.md
// TestSpec: tests/TestSpecs/ASSEMBLY-CORRECT-001.md
// Source: musket-1.1 main.cpp findWatershed (+ thread.cpp excludeunique, kseq.cpp, option.cpp, paracorrect.cpp);
//         Liu, Schmidt & Maskell (2013), Bioinformatics 29(3):308-315.
// Oracle: tools/review/oracles/B10/musket_cutoff_oracle.py (line-by-line transcription; every expected value below
//         is the oracle's output; 2000 random cases histogram / cut-off / corrected reads 2000/2000 vs this code).

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ErrorCorrectReads_AutoCutoff_Tests
{
    // ---- A9-3: findWatershed on a histogram (index = multiplicity) -------------------------------------------------

    // Rows computed by musket_cutoff_oracle.find_watershed. The estimate is the first rise after the error slope
    // (scan starts at 2, +1 after the plateau), moved to the lowest bin (>= 100 k-mers) before the highest later peak.
    [TestCase(new long[] { 0, 0, 500, 200, 80, 30, 60, 150, 300, 150, 60, 20, 5, 0 }, 6, TestName = "Histogram_FirstRiseIsTheValley")]
    [TestCase(new long[] { 0, 0, 900, 700, 400, 250, 160, 130, 180, 400, 700, 450, 200, 90, 30 }, 8, TestName = "Histogram_RiseAfterErrorSlope")]
    [TestCase(new long[] { 0, 0, 900, 700, 400, 250, 300, 150, 120, 200, 500, 900 }, 8, TestName = "Histogram_ValleyMovesToLowestBinAboveBound")]
    [TestCase(new long[] { 0, 0, 900, 700, 400, 250, 300, 150, 90, 60, 200, 500, 900 }, 7, TestName = "Histogram_BinsBelow100AreIgnored")]
    [TestCase(new long[] { 0, 0, 5, 4, 3, 2, 6, 1 }, 6, TestName = "Histogram_SmallRiseAtSix")]
    // No rise: Musket's scan leaves its vector (bins past the end read 0): the estimate is the histogram length, >= 3.
    [TestCase(new long[] { 0, 0, 50, 30, 10, 5, 2 }, 7, TestName = "Histogram_NoRise_FallsOffTheEnd")]
    [TestCase(new long[] { 0, 0, 3, 3, 3, 3 }, 6, TestName = "Histogram_Flat_FallsOffTheEnd")]
    [TestCase(new long[] { 0, 0, 7 }, 3, TestName = "Histogram_ShorterThanFour_IsThree")]
    [TestCase(new long[] { 0 }, 3, TestName = "Histogram_SingleBin_IsThree")]
    [TestCase(new long[0], 3, TestName = "Histogram_Empty_IsThree")]
    public void EstimateKmerCutoff_Histogram_MatchesMusketFindWatershed(long[] histogram, int expected)
    {
        Assert.That(SequenceAssembler.EstimateKmerCutoff(histogram), Is.EqualTo(expected));
    }

    // ---- A9-3: Musket's histogram (singletons not tabulated, top multiplicity bin dropped, canonical grouping) -----

    [Test]
    public void BuildKmerMultiplicityHistogram_CanonicalMergesStrands_ForwardDoesNot()
    {
        string[] reads = { "ACGTAC", "GTACGT", "AAAAAT", "ATTTTT" };

        Assert.Multiple(() =>
        {
            // k=3, canonical: ACG/CGT, GTA/TAC, AAA/TTT, AAT/ATT groups; length 6 = max multiplicity (6), bin 6 dropped
            Assert.That(SequenceAssembler.BuildKmerMultiplicityHistogram(reads, 3, canonical: true),
                Is.EqualTo(new long[] { 0, 0, 1, 0, 2, 0 }));
            Assert.That(SequenceAssembler.BuildKmerMultiplicityHistogram(reads, 3, canonical: false),
                Is.EqualTo(new long[] { 0, 0, 4 }));
        });
    }

    [Test]
    public void BuildKmerMultiplicityHistogram_TopBinDropped_NonAcgtFoldedToA_PalindromeCountedOnce()
    {
        // AAAAAAAA x3 + ACGTNNAC (= ACGTAAAC): canonical k=2: AA/TT = 21 + 2 = 23 (the maximum, so its bin is dropped and
        // the length is 23); AC/GT = 3; CG and TA are palindromes seen once (singletons, not tabulated).
        string[] reads = { "AAAAAAAA", "AAAAAAAA", "AAAAAAAA", "ACGTNNAC" };
        var canonical = SequenceAssembler.BuildKmerMultiplicityHistogram(reads, 2, canonical: true);
        var forward = SequenceAssembler.BuildKmerMultiplicityHistogram(reads, 2, canonical: false);

        Assert.Multiple(() =>
        {
            Assert.That(canonical, Has.Count.EqualTo(23));
            Assert.That(canonical[3], Is.EqualTo(1));
            Assert.That(canonical.Sum(), Is.EqualTo(1), "only the AC/GT group lies below the maximum");
            Assert.That(forward, Has.Count.EqualTo(23));
            Assert.That(forward[2], Is.EqualTo(1), "forward: AC seen twice (AA 23 dropped)");
            Assert.That(forward.Sum(), Is.EqualTo(1));
        });
    }

    [Test]
    public void BuildKmerMultiplicityHistogram_NoRepeatedKmer_HasLengthOne()
    {
        // maxMulti starts at 1 in Musket (excludeunique) and the table is resized to it.
        Assert.That(SequenceAssembler.BuildKmerMultiplicityHistogram(new[] { "ACGGT" }, 3), Is.EqualTo(new long[1]));
        Assert.That(SequenceAssembler.BuildKmerMultiplicityHistogram(new[] { "ACGGT" }, 3, canonical: false), Is.EqualTo(new long[1]));
    }

    [Test]
    public void EstimateKmerCutoff_FromReads_IsTheEstimateOfTheirHistogram()
    {
        // ACGTACGTAC x4 + TTTTTGGGGG x2, k=4: oracle histogram [0,0,3,0,2,0,0,0,2,0,0,0], estimate 4 (first rise at 4).
        string[] reads = Enumerable.Repeat("ACGTACGTAC", 4).Concat(Enumerable.Repeat("TTTTTGGGGG", 2)).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.BuildKmerMultiplicityHistogram(reads, 4),
                Is.EqualTo(new long[] { 0, 0, 3, 0, 2, 0, 0, 0, 2, 0, 0, 0 }));
            Assert.That(SequenceAssembler.EstimateKmerCutoff(reads, 4), Is.EqualTo(4));
            Assert.That(SequenceAssembler.EstimateKmerCutoff(new[] { "ACGGT" }, 3), Is.EqualTo(3), "nothing repeats: no rise, floor 3");
        });
    }

    // ---- A9-3: null cut-off = automatic (Musket's default -minmulti -1) -------------------------------------------

    // 12 reads of a 40-mer genome, k=4 (oracle: estimate 5; cut-off 3 and the estimate correct differently).
    private static readonly string[] AutoReads =
    {
        "CCAAGTTGTGGAGTCTACCCACGTTTCGG", "AGTTATGGAGTCTACCCA", "CGCCAAGTTATGGAGTCTACA", "AGTTATGGAGTCTACCCACGTGTCGGTTCC",
        "CCAAGTTATGGAGTCTA", "GTTATGGGGTCTACCCACGTTTCGGT", "GACGCCAAGTTATGGAGTCTACC", "TATGGAGTCTACCCACGT",
        "CCAAGTTATGGAGTCTACCCACGTTTCGGT", "GGAGTCTACCCACGTTTCGGTTCC", "GCCAAGTTATGGAGTCTACCCA", "GGAGTCTACCCACGTTTCGGT",
    };

    private static readonly string[] AutoCutoff3Expected =
    {
        "CCAAGTTGTGGAGTCTACCCACGTTTCGG", "AGTTATGGAGTCTACCCA", "CGCCAAGTTATGGAGTCTACC", "AGTTATGGAGTCTACCCACGTGTCGGTACC",
        "CCAAGTTATGGAGTCTA", "GTTATGGGGTCTACCCACGTTTCGGT", "GACGCCAAGTTATGGAGTCTACC", "TATGGAGTCTACCCACGT",
        "CCAAGTTATGGAGTCTACCCACGTTTCGGT", "GGAGTCTACCCACGTTTCGGTACC", "GCCAAGTTATGGAGTCTACCCA", "GGAGTCTACCCACGTTTCGGT",
    };

    private static readonly string[] AutoCutoff5Expected =
    {
        "CCAAGTTGTGGAGTCTACCCACGTTTCGG", "AGTTATGGAGTCTACCCA", "CTCCAAGTTATGGAGTCTACC", "AGTTATGGAGTCTACCCACGTGTCGGTACC",
        "CCAAGTTATGGAGTCTA", "GTTATGGGGTCTACCCACGTTTCGGT", "GACTCCAAGTTATGGAGTCTACC", "TATGGAGTCTACCCACGT",
        "CCAAGTTATGGAGTCTACCCACGTTTCGGT", "GGAGTCTACCCACGTTTCGGTACC", "GCCAAGTTATGGAGTCTACCCA", "GGAGTCTACCCACGTTTCGGT",
    };

    [Test]
    public void ErrorCorrectReads_NullCutoff_UsesTheHistogramValley_NotTheConstantThree()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.EstimateKmerCutoff(AutoReads, 4), Is.EqualTo(5));
            var two = SequenceAssembler.ErrorCorrectionOptions.TwoSided; // the expected rows were sourced for stage 1 (explicit since R3-WP2)
            Assert.That(SequenceAssembler.ErrorCorrectReads(AutoReads, 4, 3, two), Is.EqualTo(AutoCutoff3Expected));
            Assert.That(SequenceAssembler.ErrorCorrectReads(AutoReads, 4, 5, two), Is.EqualTo(AutoCutoff5Expected));
            Assert.That(SequenceAssembler.ErrorCorrectReads(AutoReads, 4, null, two), Is.EqualTo(AutoCutoff5Expected), "default cut-off = auto");
            Assert.That(SequenceAssembler.ErrorCorrectReads(AutoReads, 4, null, two), Is.EqualTo(AutoCutoff5Expected));
            Assert.That(SequenceAssembler.ErrorCorrectReads(AutoReads, 4), Is.EqualTo(SequenceAssembler.ErrorCorrectReads(AutoReads, 4, 5, SequenceAssembler.ErrorCorrectionOptions.Musket)));
            Assert.That(SequenceAssembler.ErrorCorrectReads(AutoReads, 4, null, SequenceAssembler.ErrorCorrectionOptions.Musket),
                Is.EqualTo(SequenceAssembler.ErrorCorrectReads(AutoReads, 4, 5, SequenceAssembler.ErrorCorrectionOptions.Musket)));
        });
    }

    [Test]
    public void ErrorCorrectReads_NullCutoff_FollowsTheStrandOptionOfTheSpectrum()
    {
        // forward-only spectrum: the histogram is the forward one (here [0,0,4] -> 3), not the canonical estimate.
        string[] reads = { "ACGTAC", "GTACGT", "AAAAAT", "ATTTTT" };
        var forward = SequenceAssembler.ErrorCorrectionOptions.TwoSidedForwardStrand;

        Assert.That(SequenceAssembler.ErrorCorrectReads(reads, 3, null, forward),
            Is.EqualTo(SequenceAssembler.ErrorCorrectReads(reads, 3,
                SequenceAssembler.EstimateKmerCutoff(reads, 3, canonical: false), forward)));
    }

    // ---- A9-5: MusketExact --------------------------------------------------------------------------------------

    private static string Lcg(int length)
    {
        // portable generator mirrored by the oracle script: s = s * 1103515245 + 12345 mod 2^31, base = (s >> 16) & 3
        var sb = new System.Text.StringBuilder();
        long s = 12345;
        for (int i = 0; i < length; i++)
        {
            s = (s * 1103515245 + 12345) & 0x7fffffff;
            sb.Append("ACGT"[(int)((s >> 16) & 3)]);
        }

        return sb.ToString();
    }

    [Test]
    public void MusketExact_PresetIsMusketPlusVerbatim()
    {
        var exact = SequenceAssembler.ErrorCorrectionOptions.MusketExact;

        Assert.Multiple(() =>
        {
            Assert.That(exact.VerbatimMusket11, Is.True);
            Assert.That(exact with { VerbatimMusket11 = false }, Is.EqualTo(SequenceAssembler.ErrorCorrectionOptions.Musket));
            Assert.That(SequenceAssembler.ErrorCorrectionOptions.Musket.VerbatimMusket11, Is.False, "opt-in: default unchanged");
        });
    }

    // Defect (b) of musket-1.1: stage-2 left extension calls predecessor(seq, ipos - 1, ...) and skips base ipos - 1.
    // Oracle (fix_quirks=False vs True): CGCGT, ACCGT (k=3, cut-off 2): corrected rule keeps ACCGT, verbatim -> CGCGT.
    [Test]
    public void MusketExact_StageTwoPredecessorSkipsABase()
    {
        string[] reads = { "CGCGT", "ACCGT" };

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.ErrorCorrectReads(reads, 3, 2, SequenceAssembler.ErrorCorrectionOptions.Musket),
                Is.EqualTo(new[] { "CGCGT", "ACCGT" }));
            Assert.That(SequenceAssembler.ErrorCorrectReads(reads, 3, 2, SequenceAssembler.ErrorCorrectionOptions.MusketExact),
                Is.EqualTo(new[] { "CGCGT", "CGCGT" }));
        });
    }

    // Defect (a): stage 1 of a read shorter than 2k - 1 advances its left k-mer from the k-mer at 0 (spliced string).
    // Oracle: AGCG, CGCA, TTC, k=3, cut-off 2, canonical, maxiter 2, maxerr 0: corrected rule CGCG,CGCG,TTC; verbatim CGCG,CGCA,TTC.
    [Test]
    public void MusketExact_StageOneLeftKmerIsSplicedForShortReads()
    {
        string[] reads = { "AGCG", "CGCA", "TTC" };
        var twoSidedOnly = SequenceAssembler.ErrorCorrectionOptions.Musket with { MaxErrorsPerKmer = 0 };

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.ErrorCorrectReads(reads, 3, 2, twoSidedOnly),
                Is.EqualTo(new[] { "CGCG", "CGCG", "TTC" }));
            Assert.That(SequenceAssembler.ErrorCorrectReads(reads, 3, 2, twoSidedOnly with { VerbatimMusket11 = true }),
                Is.EqualTo(new[] { "CGCG", "CGCA", "TTC" }));
        });
    }

    // main.cpp stage 3 "Remove unique k-mers": a k-mer seen once is absent (multiplicity 0), so cut-off 1 acts as 2;
    // -minmulti 0 trusts every k-mer. Oracle (drop_singletons): TTTCCTCATG x2 + TCTCCTCATG, k=3, canonical, maxerr 0.
    [Test]
    public void MusketExact_SingletonKmersAreDropped_CutoffOneActsAsTwo_CutoffZeroTrustsEverything()
    {
        string[] reads = { "TTTCCTCATG", "TTTCCTCATG", "TCTCCTCATG" };
        var twoSided = SequenceAssembler.ErrorCorrectionOptions.Musket with { MaxErrorsPerKmer = 0 };
        var exact = twoSided with { VerbatimMusket11 = true };

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.ErrorCorrectReads(reads, 3, 1, twoSided), Is.EqualTo(reads),
                "library default honours cut-off 1: the singleton k-mers are trusted, nothing to correct");
            Assert.That(SequenceAssembler.ErrorCorrectReads(reads, 3, 1, exact),
                Is.EqualTo(new[] { "TTTCCTCATG", "TTTCCTCATG", "CCTCCTCATG" }));
            Assert.That(SequenceAssembler.ErrorCorrectReads(reads, 3, 0, exact), Is.EqualTo(reads),
                "cut-off 0: every k-mer (even absent) is trusted");
            Assert.That(SequenceAssembler.ErrorCorrectReads(reads, 3, 2, exact),
                Is.EqualTo(SequenceAssembler.ErrorCorrectReads(reads, 3, 2, twoSided)), "no effect from cut-off 2");
        });
    }

    [Test]
    public void MusketExact_CutoffValidation_ZeroOnlyWhenVerbatim()
    {
        string[] reads = { "ACGT" };

        Assert.Multiple(() =>
        {
            Assert.That(() => SequenceAssembler.ErrorCorrectReads(reads, 2, 0), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => SequenceAssembler.ErrorCorrectReads(reads, 2, 0, SequenceAssembler.ErrorCorrectionOptions.Musket),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => SequenceAssembler.ErrorCorrectReads(reads, 2, -1, SequenceAssembler.ErrorCorrectionOptions.MusketExact),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => SequenceAssembler.ErrorCorrectReads(reads, 2, 0, SequenceAssembler.ErrorCorrectionOptions.MusketExact),
                NUnit.Framework.Throws.Nothing);
        });
    }

    // option.h MAX_SEQ_LENGTH = 255: reads longer than 255 are neither counted nor corrected (main.cpp 269/370/654).
    // Oracle: P = Lcg(300), E = P with base 150 -> T, X = P[:50] with base 25 -> T; reads P,P,P,E,X; k=7, cut-off 2, Musket options.
    [Test]
    public void MusketExact_ReadsOverTwoFiftyFiveBases_AreNeitherCountedNorCorrected()
    {
        string p = Lcg(300);
        string e = p[..150] + "T" + p[151..];
        string x = p[..25] + "T" + p[26..50];
        string[] reads = { p, p, p, e, x };

        var plain = SequenceAssembler.ErrorCorrectReads(reads, 7, 2, SequenceAssembler.ErrorCorrectionOptions.Musket);
        var exact = SequenceAssembler.ErrorCorrectReads(reads, 7, 2, SequenceAssembler.ErrorCorrectionOptions.MusketExact);

        Assert.Multiple(() =>
        {
            Assert.That(p[150], Is.EqualTo('A'));
            Assert.That(plain[3], Is.EqualTo(p), "library default corrects a 300-base read");
            Assert.That(plain[4], Is.EqualTo(p[..50]));
            Assert.That(exact[3], Is.EqualTo(e), "300 > 255: returned as read (upper-cased)");
            Assert.That(exact.Take(3), Is.All.EqualTo(p));
            Assert.That(exact[4], Is.EqualTo(x), "the long copies do not supply trusted k-mers: the short read has none");
        });
    }

    // kseq.cpp upper-cases every read: Musket's output is upper-case, so the library's upper-casing is not a deviation.
    [Test]
    public void MusketExact_LowerCaseInput_IsUpperCased_AsMuskets_Reader()
    {
        var corrected = SequenceAssembler.ErrorCorrectReads(new[] { "acgtacgt", "acgtacgt" }, 3, 2,
            SequenceAssembler.ErrorCorrectionOptions.MusketExact);

        Assert.That(corrected, Is.All.EqualTo("ACGTACGT"));
    }
}
