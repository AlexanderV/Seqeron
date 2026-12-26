// SV-CNV-001 — Read-Depth Copy Number Variation Detection
// Evidence: docs/Evidence/SV-CNV-001-Evidence.md
// TestSpec: tests/TestSpecs/SV-CNV-001.md
// Source: Yoon S, Xuan Z, Makarov V, Ye K, Sebat J (2009). Genome Research 19(9):1586-1592,
//         doi:10.1101/gr.092981.109 (read depth proportional to copy number; windowed read counts);
//         CNVkit cnvlib/call.py (_log2_ratio_to_absolute_pure: n = r*2^v) and calling docs
//         (diploid: CN = 2 * 2^log2; log2(1/2)=-1.0, log2(3/2)=0.585), Talevich et al. (2016)
//         PLoS Comput Biol 12(4):e1004873, doi:10.1371/journal.pcbi.1004873.

using static Seqeron.Genomics.Annotation.StructuralVariantAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class StructuralVariantAnalyzer_DetectCNV_Tests
{
    // Reference (copy-number-neutral) read depth used as the log2 anchor throughout (Evidence dataset).
    private const double ReferenceDepth = 100.0;
    private const int Window = 4;

    private static int[] FlatWindow(int depth, int size = Window) =>
        Enumerable.Repeat(depth, size).ToArray();

    #region DetectCNV

    // M1 — Neutral: window mean RD == reference RD => log2 0 => CN 2 (CNVkit: round(2*2^0)=2; log2(2/2)=0). INV-01/INV-02.
    [Test]
    public void DetectCNV_NeutralWindow_CopyNumberTwo()
    {
        var depth = FlatWindow(100);

        var segments = DetectCNV(depth, Window, ReferenceDepth).ToList();

        Assert.That(segments, Has.Count.EqualTo(1), "One full window must yield exactly one segment.");
        Assert.Multiple(() =>
        {
            Assert.That(segments[0].LogRatio, Is.EqualTo(0.0).Within(1e-10),
                "Mean RD equal to the reference gives log2(100/100)=0 (CNVkit log2 ratio definition).");
            Assert.That(segments[0].CopyNumber, Is.EqualTo(2),
                "log2 0 maps to the diploid neutral copy number: round(2*2^0)=2 (CNVkit _log2_ratio_to_absolute_pure).");
        });
    }

    // M2 — Single-copy loss: mean RD 50, ref 100 => log2 -1.0 => CN 1 (CNVkit: "single-copy loss is log2(1/2) = -1.0"). INV-02.
    [Test]
    public void DetectCNV_HalfDepthWindow_CopyNumberOneDeletion()
    {
        var depth = FlatWindow(50);

        var segments = DetectCNV(depth, Window, ReferenceDepth).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(segments[0].LogRatio, Is.EqualTo(-1.0).Within(1e-10),
                "Half the reference depth gives log2(50/100)=log2(1/2)=-1.0 (CNVkit single-copy loss anchor).");
            Assert.That(segments[0].CopyNumber, Is.EqualTo(1),
                "log2 -1.0 maps to copy number 1: round(2*2^-1)=round(1)=1 (CNVkit), a single-copy deletion.");
        });
    }

    // M3 — Single-copy gain: mean RD 150, ref 100 => log2 0.585 => CN 3 (CNVkit: "single-copy gain ... log2(3/2)=0.585"). INV-02.
    [Test]
    public void DetectCNV_OnePointFiveDepthWindow_CopyNumberThreeDuplication()
    {
        var depth = FlatWindow(150);

        var segments = DetectCNV(depth, Window, ReferenceDepth).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(segments[0].LogRatio, Is.EqualTo(Math.Log2(1.5)).Within(1e-10),
                "1.5x the reference depth gives log2(150/100)=log2(3/2)=0.585 (CNVkit single-copy gain anchor).");
            Assert.That(segments[0].CopyNumber, Is.EqualTo(3),
                "log2 0.585 maps to copy number 3: round(2*2^0.585)=round(3.0)=3 (CNVkit), a single-copy duplication.");
        });
    }

    // M4 — Amplification: mean RD 200, ref 100 => log2 1.0 => CN 4 (CNVkit diploid: CN = 2*2^log2). INV-02.
    [Test]
    public void DetectCNV_DoubleDepthWindow_CopyNumberFour()
    {
        var depth = FlatWindow(200);

        var segments = DetectCNV(depth, Window, ReferenceDepth).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(segments[0].LogRatio, Is.EqualTo(1.0).Within(1e-10),
                "Double the reference depth gives log2(200/100)=log2(2)=1.0 (CNVkit log2 ratio definition).");
            Assert.That(segments[0].CopyNumber, Is.EqualTo(4),
                "log2 1.0 maps to copy number 4: round(2*2^1)=round(4)=4 (CNVkit diploid conversion).");
        });
    }

    // M5 — Windowing: 8 positions, window 4 => two non-overlapping windows; mean per window; ProbeCount = window size. INV-05.
    [Test]
    public void DetectCNV_EightPositionsWindowFour_TwoSegments()
    {
        // Window 0 mean = 100 (neutral), window 1 mean = 50 (loss).
        int[] depth = { 100, 100, 100, 100, 50, 50, 50, 50 };

        var segments = DetectCNV(depth, Window, ReferenceDepth).ToList();

        Assert.That(segments, Has.Count.EqualTo(2),
            "Eight positions with window size 4 form two non-overlapping full windows (Yoon et al. 2009 windowing).");
        Assert.Multiple(() =>
        {
            Assert.That(segments[0].Start, Is.EqualTo(0), "First window starts at position 0.");
            Assert.That(segments[0].End, Is.EqualTo(3), "First window is inclusive [0,3] for size 4.");
            Assert.That(segments[0].ProbeCount, Is.EqualTo(4), "ProbeCount equals the number of positions in the window.");
            Assert.That(segments[0].CopyNumber, Is.EqualTo(2), "First window (mean 100 == ref) is neutral CN 2.");
            Assert.That(segments[1].Start, Is.EqualTo(4), "Second window starts at position 4.");
            Assert.That(segments[1].CopyNumber, Is.EqualTo(1), "Second window (mean 50) is a single-copy loss CN 1.");
        });
    }

    // M6 — No baseline: reference RD defaults to the overall median of non-zero window means (Yoon overall median m). ASSUMPTION A1.
    [Test]
    public void DetectCNV_NoBaseline_UsesOverallMedianReference()
    {
        // Window means: 50, 100, 200. Overall median = 100 => median window is neutral CN 2.
        int[] depth =
        {
            50, 50, 50, 50,
            100, 100, 100, 100,
            200, 200, 200, 200,
        };

        var segments = DetectCNV(depth, Window /* referenceDepth: null */).ToList();

        Assert.That(segments, Has.Count.EqualTo(3), "Three full windows produce three segments.");
        Assert.Multiple(() =>
        {
            Assert.That(segments[1].LogRatio, Is.EqualTo(0.0).Within(1e-10),
                "With the overall median (100) as the reference, the median-depth window has log2 0 (Yoon overall-median baseline m).");
            Assert.That(segments[1].CopyNumber, Is.EqualTo(2),
                "The window at the median reference depth is copy-number neutral (CN 2).");
            Assert.That(segments[0].CopyNumber, Is.EqualTo(1),
                "The half-median window (mean 50) is a single-copy loss CN 1.");
            Assert.That(segments[2].CopyNumber, Is.EqualTo(4),
                "The double-median window (mean 200) is an amplification CN 4.");
        });
    }

    // M7 — A window without reads has copy number 0 (read count ∝ copy number); CNVkit gives it log2 = -20. INV-06.
    [Test]
    public void DetectCNV_ZeroDepthWindow_CopyNumberZero()
    {
        int[] depth = { 100, 100, 100, 100, 0, 0, 0, 0 };

        var segments = DetectCNV(depth, Window, ReferenceDepth).ToList();

        Assert.That(segments.Select(s => (s.Start, s.CopyNumber, s.LogRatio)),
            Is.EqualTo(new[] { (0, 2, 0.0), (4, 0, -20.0) }));
    }

    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    public void DetectCNV_NonFiniteReference_Throws(double reference)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => DetectCNV(new[] { 1, 1, 1, 1 }, Window, reference));
    }

    // Yoon et al. 2009: r' = r·m/m_GC. Depths 100 (GC 0 %) and 200 (GC 100 %), one window of the GC 0 % class at 50.
    // m = median{100,100,50,200,200,200} = 150; class medians 100 and 200 -> corrected 150,150,75,150,150,150.
    [Test]
    public void DetectCNV_ReferenceSequence_CorrectsGcBias()
    {
        int[] depth = new[] { 100, 100, 50, 200, 200, 200 }.SelectMany(d => Enumerable.Repeat(d, Window)).ToArray();
        string reference = new string('A', 3 * Window) + new string('g', 3 * Window);

        var segments = DetectCNV(depth, Window, referenceSequence: reference).ToList();

        Assert.That(segments.Select(s => s.CopyNumber), Is.EqualTo(new[] { 2, 2, 1, 2, 2, 2 }));
        Assert.That(segments[2].LogRatio, Is.EqualTo(-1.0).Within(1e-12));
    }

    [Test]
    public void DetectCNV_ReferenceSequenceUninformativeOrWrongLength()
    {
        int[] depth = { 100, 100, 100, 100, 50, 50, 50, 50 };

        var unchanged = DetectCNV(depth, Window, 100.0, referenceSequence: "NNNNNNNN").ToList();

        Assert.That(unchanged.Select(s => s.CopyNumber), Is.EqualTo(new[] { 2, 1 }));
        Assert.Throws<ArgumentException>(() => DetectCNV(depth, Window, referenceSequence: "ACGT"));
    }

    // S2 — Explicit baseline overrides the median: ref 50, window mean 50 => log2 0 => CN 2.
    [Test]
    public void DetectCNV_ExplicitBaseline_OverridesMedian()
    {
        var depth = FlatWindow(50);

        var segments = DetectCNV(depth, Window, referenceDepth: 50.0).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(segments[0].LogRatio, Is.EqualTo(0.0).Within(1e-10),
                "An explicit reference depth equal to the window mean gives log2 0, overriding the median default.");
            Assert.That(segments[0].CopyNumber, Is.EqualTo(2),
                "With the supplied reference the window is neutral CN 2 (CNVkit ratio-against-reference).");
        });
    }

    // S1 — Property: copy numbers are non-negative and non-decreasing as window mean RD increases. INV-03/INV-04.
    [Test]
    public void DetectCNV_NonNegativeDepths_CopyNumbersNonNegativeAndMonotone()
    {
        // Strictly increasing window means 25, 50, 100, 200, 400 against reference 100.
        int[] depth =
        {
            25, 25, 25, 25,
            50, 50, 50, 50,
            100, 100, 100, 100,
            200, 200, 200, 200,
            400, 400, 400, 400,
        };

        var copyNumbers = DetectCNV(depth, Window, ReferenceDepth)
            .Select(s => s.CopyNumber)
            .ToList();

        // Exact sourced copy numbers (CNVkit CN = round(2*2^log2(meanRD/100)), away-from-zero):
        //   25  -> log2(0.25)=-2 -> round(2*0.25)=round(0.5)=0
        //   50  -> log2(0.5)=-1  -> round(2*0.5)=round(1.0)=1
        //   100 -> log2(1)=0     -> round(2*1)=2
        //   200 -> log2(2)=1     -> round(2*2)=4
        //   400 -> log2(4)=2     -> round(2*4)=8
        // These exact values are stronger than (and imply) the INV-03 non-negativity and
        // INV-04 monotonicity invariants; a merely monotone-but-wrong implementation would fail here.
        Assert.That(copyNumbers, Is.EqualTo(new[] { 0, 1, 2, 4, 8 }),
            "CN = round(2*2^log2) gives exactly [0,1,2,4,8] for window means [25,50,100,200,400] vs reference 100 (CNVkit _log2_ratio_to_absolute_pure).");
        Assert.That(copyNumbers, Has.All.GreaterThanOrEqualTo(0),
            "Copy number is physically non-negative (CNVkit clamps max(0,n)). [INV-03]");
        for (int i = 1; i < copyNumbers.Count; i++)
        {
            Assert.That(copyNumbers[i], Is.GreaterThanOrEqualTo(copyNumbers[i - 1]),
                "CN = round(2*2^log2) is non-decreasing as window mean read depth increases (Yoon linear coverage<->CN). [INV-04]");
        }
    }

    // C1 — Empty input yields empty output (defined trivial behavior).
    [Test]
    public void DetectCNV_EmptyInput_ReturnsEmpty()
    {
        var segments = DetectCNV(Array.Empty<int>(), Window, ReferenceDepth).ToList();

        Assert.That(segments, Is.Empty, "No depth data means no window can be formed and no CNV can be called.");
    }

    // C2 — Null input throws ArgumentNullException (input-validation contract).
    [Test]
    public void DetectCNV_NullInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(
            () => DetectCNV(null!, Window, ReferenceDepth).ToList(),
            "Null depth input violates the precondition and must throw ArgumentNullException.");
    }

    // C3 — Window larger than the data forms no full window => empty output. INV-05.
    [Test]
    public void DetectCNV_WindowLargerThanData_ReturnsEmpty()
    {
        int[] depth = { 100, 100, 100 }; // 3 positions, window 4 => no full window.

        var segments = DetectCNV(depth, windowSize: 4, ReferenceDepth).ToList();

        Assert.That(segments, Is.Empty,
            "A trailing partial window (3 positions < window size 4) is dropped, so no segment is emitted. [INV-05]");
    }

    // C4 — All-zero depth with no baseline: overall-median reference is 0 => no callable window => empty. INV-06.
    [Test]
    public void DetectCNV_AllZeroDepthNoBaseline_ReturnsEmpty()
    {
        int[] depth = { 0, 0, 0, 0, 0, 0, 0, 0 };

        var segments = DetectCNV(depth, Window /* referenceDepth: null */).ToList();

        Assert.That(segments, Is.Empty,
            "When every window is zero-depth the overall-median reference is 0 and no finite copy number can be called. [INV-06]");
    }

    // C2b — Non-positive window size throws ArgumentOutOfRangeException (input-validation contract).
    [Test]
    public void DetectCNV_NonPositiveWindow_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => DetectCNV(new[] { 100 }, windowSize: 0, ReferenceDepth).ToList(),
            "A window must have positive size; windowSize 0 must throw ArgumentOutOfRangeException.");
    }

    #endregion

    #region SegmentCopyNumber (delegate / segmentation variant)

    // M8 — log2 ratios [0,0,-1,-1] => two merged segments: CN 2 (len 2) then CN 1 (len 2). Same conversion as DetectCNV.
    [Test]
    public void SegmentCopyNumber_LogRatios_MergesAdjacentEqualCopyNumber()
    {
        double[] logRatios = { 0.0, 0.0, -1.0, -1.0 };

        var segments = SegmentCopyNumber(logRatios).ToList();

        Assert.That(segments, Has.Count.EqualTo(2),
            "Adjacent windows of equal copy number merge: a CN-2 run then a CN-1 run.");
        Assert.Multiple(() =>
        {
            Assert.That(segments[0].CopyNumber, Is.EqualTo(2), "log2 0 maps to CN 2 (CNVkit round(2*2^0)=2).");
            Assert.That(segments[0].ProbeCount, Is.EqualTo(2), "The neutral run merges its two windows.");
            Assert.That(segments[0].Start, Is.EqualTo(0), "First merged run starts at window index 0.");
            Assert.That(segments[0].End, Is.EqualTo(1), "First merged run ends at window index 1.");
            Assert.That(segments[1].CopyNumber, Is.EqualTo(1), "log2 -1.0 maps to CN 1 (CNVkit round(2*2^-1)=1).");
            Assert.That(segments[1].ProbeCount, Is.EqualTo(2), "The loss run merges its two windows.");
        });
    }

    // M8b — A NaN log2 ratio is a no-call: it breaks the current run and is not emitted as a segment.
    [Test]
    public void SegmentCopyNumber_NaNLogRatio_BreaksRunAndIsNotEmitted()
    {
        // CN-2 run, then a NaN no-call, then a CN-1 run.
        double[] logRatios = { 0.0, 0.0, double.NaN, -1.0, -1.0 };

        var segments = SegmentCopyNumber(logRatios).ToList();

        Assert.That(segments, Has.Count.EqualTo(2),
            "A NaN log2 ratio is a no-call window; it terminates the neutral run and starts a fresh loss run, yielding two segments.");
        Assert.Multiple(() =>
        {
            Assert.That(segments[0].CopyNumber, Is.EqualTo(2), "First run is the CN-2 neutral run before the no-call.");
            Assert.That(segments[0].End, Is.EqualTo(1), "The neutral run ends at index 1, before the NaN at index 2.");
            Assert.That(segments[1].CopyNumber, Is.EqualTo(1), "Second run is the CN-1 loss run after the no-call.");
            Assert.That(segments[1].Start, Is.EqualTo(3), "The loss run starts at index 3, after the NaN at index 2.");
        });
    }

    // M8c — Half-integer copy numbers round half-to-even, matching CNVkit do_call's NumPy ndarray.round()
    // (numpy.round: 0.5->0, 1.5->2, 2.5->2, 3.5->4). The log2 ratio is derived from the exact target
    // copies as log2(targetCopies/2), so the implementation's 2*2^log2 reconstructs the midpoint exactly.
    // A single log2 ratio per call avoids run-merging.
    [TestCase(0.5, 0)]   // 0.5 -> even 0
    [TestCase(1.5, 2)]   // 1.5 -> even 2
    [TestCase(2.5, 2)]   // 2.5 -> even 2
    [TestCase(3.5, 4)]   // 3.5 -> even 4
    public void SegmentCopyNumber_HalfIntegerCopyNumber_RoundsHalfToEven(double targetCopies, int expectedCopyNumber)
    {
        double log2Ratio = Math.Log2(targetCopies / 2.0);

        var segments = SegmentCopyNumber(new[] { log2Ratio }).ToList();

        Assert.That(segments, Has.Count.EqualTo(1));
        Assert.That(segments[0].CopyNumber, Is.EqualTo(expectedCopyNumber),
            "CN = round(2*2^log2) uses round-half-to-even to match CNVkit/NumPy at exact half-integer copy numbers.");
    }

    // C2c — Null log2 ratios throws ArgumentNullException (delegate smoke / input-validation).
    [Test]
    public void SegmentCopyNumber_NullInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(
            () => SegmentCopyNumber((System.Collections.Generic.IEnumerable<double>)null!).ToList(),
            "Null log2-ratio input violates the precondition and must throw ArgumentNullException.");
    }

    #endregion

    #region SegmentCopyNumber — circular binary segmentation of probes

    // DNAcopy 1.88.0, set.seed(0xA5EED): 40 probes at 0, 30 at -1, 40 at 0 (± 0.01 alternating) give 40 | 30 | 40.
    private static List<(string, int, double, double)> StepProbes() =>
        Enumerable.Range(0, 110)
            .Select(i => ("chr1", (i + 1) * 100,
                (i is >= 40 and < 70 ? -1.0 : 0.0) + (i % 2 == 0 ? 0.01 : -0.01),
                i is >= 40 and < 70 ? (i % 2 == 0 ? 0.2 : 0.8) : 0.5))
            .ToList();

    [Test]
    public void SegmentCopyNumber_Probes_SegmentsAtChangePointsWithMirroredBaf()
    {
        var probes = StepProbes();
        probes.Reverse(); // ordered by position before segmentation

        var segments = SegmentCopyNumber(probes).ToList();

        Assert.That(segments.Select(s => (s.Start, s.End, s.ProbeCount, s.CopyNumber)),
            Is.EqualTo(new[] { (100, 4000, 40, 2), (4100, 7000, 30, 1), (7100, 11000, 40, 2) }));
        Assert.Multiple(() =>
        {
            Assert.That(segments[1].LogRatio, Is.EqualTo(-1.0).Within(1e-12));
            // CNVkit _mirrored_baf: {0.2, 0.8} mirror to one side of 0.5 (median 0.5 -> below) -> 0.2,
            // where the arithmetic mean would report a balanced 0.5.
            Assert.That(segments[1].BAlleleFrequency, Is.EqualTo(0.2).Within(1e-12));
            Assert.That(segments[0].BAlleleFrequency, Is.EqualTo(0.5));
        });
    }

    [Test]
    public void SegmentCopyNumber_Probes_NonFiniteRatioIgnoredAndCopyNumberNotCapped()
    {
        var probes = Enumerable.Range(0, 20)
            .Select(i => ("chr2", i, i == 5 ? double.NaN : 4.0, double.NaN))
            .Append(("chr10", 0, double.NegativeInfinity, double.NaN))
            .ToList();

        var segment = SegmentCopyNumber(probes).Single();

        Assert.Multiple(() =>
        {
            Assert.That(segment.ProbeCount, Is.EqualTo(19));
            Assert.That(segment.CopyNumber, Is.EqualTo(32), "round(2 * 2^4); no cap at 10");
            Assert.That(segment.BAlleleFrequency, Is.NaN);
        });
    }

    [Test]
    public void SegmentCopyNumber_Probes_WeightsFollowTheirProbes()
    {
        var probes = new[] { ("chr1", 200, 1.0, double.NaN), ("chr1", 100, 0.0, double.NaN) };

        var segment = SegmentCopyNumber(probes, weights: new[] { 3.0, 1.0 }).Single();

        Assert.That(segment.LogRatio, Is.EqualTo(0.75));
        Assert.Throws<ArgumentException>(() => SegmentCopyNumber(probes, weights: new[] { 1.0 }));
    }

    #endregion

    #region Mappability and GC correction (B21 WP22, F73)

    private static double[] PerWindow(params double[] values) =>
        values.SelectMany(v => Enumerable.Repeat(v, Window)).ToArray();

    // Expected corrected depths "10 10 NA 20 0 NA 24" are the output of ReadDepth doMapCorrect (github
    // chrisamiller/readDepth 090b3bc) on these windows with minMapability 0.25.
    [Test]
    public void DetectCNV_Mappability_MatchesReadDepthMapCorrect()
    {
        int[] depth = new[] { 10, 5, 2, 15, 0, 9, 6 }.SelectMany(d => FlatWindow(d)).ToArray();
        double[] map = PerWindow(1, 0.5, 0.2, 0.75, 1, double.NaN, 0.25);
        map[13] = double.NaN; // one unknown position of window 3 is skipped in the mean

        var segments = DetectCNV(depth, Window, referenceDepth: 10, mappability: map).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(segments.Select(s => s.Start / Window), Is.EqualTo(new[] { 0, 1, 3, 4, 6 }));
            Assert.That(segments.Select(s => s.LogRatio),
                Is.EqualTo(new[] { 0.0, 0.0, 1.0, -20.0, Math.Log2(2.4) }).Within(1e-12));
            Assert.That(segments.Select(s => s.CopyNumber), Is.EqualTo(new[] { 2, 2, 4, 0, 5 }));
        });
    }

    [Test]
    public void DetectCNV_Mappability_FilteredWindowsDoNotEnterTheReferenceMedian()
    {
        int[] depth = new[] { 8, 1, 1, 4 }.SelectMany(d => FlatWindow(d)).ToArray();
        double[] map = PerWindow(1, 0.1, 0.1, 0.5); // corrected 8, excluded, excluded, 8

        var segments = DetectCNV(depth, Window, mappability: map).ToList();

        Assert.That(segments.Select(s => (s.Start, s.CopyNumber)), Is.EqualTo(new[] { (0, 2), (12, 2) }));
    }

    [Test]
    public void DetectCNV_Mappability_ThresholdIsInclusiveAndZeroIsNeverCorrected()
    {
        var depth = FlatWindow(6);

        Assert.Multiple(() =>
        {
            Assert.That(DetectCNV(depth, Window, 8, mappability: PerWindow(0.75), minMappability: 0.75).Single().CopyNumber,
                Is.EqualTo(2));
            Assert.That(DetectCNV(depth, Window, 8, mappability: PerWindow(0.74), minMappability: 0.75), Is.Empty);
            Assert.That(DetectCNV(depth, Window, 8, mappability: PerWindow(0), minMappability: 0), Is.Empty);
        });
    }

    [Test]
    public void DetectCNV_Mappability_RunsBeforeGcCorrection()
    {
        // Mappability-corrected depths 20, 20, 40 in one G+C class: median 20, factors 1.
        int[] depth = new[] { 10, 20, 40 }.SelectMany(d => FlatWindow(d)).ToArray();
        string sequence = string.Concat(Enumerable.Repeat("GCAT", 3));

        var segments = DetectCNV(depth, Window, 20, referenceSequence: sequence, mappability: PerWindow(0.5, 1, 1)).ToList();

        Assert.That(segments.Select(s => s.LogRatio), Is.EqualTo(new[] { 0.0, 0.0, 1.0 }).Within(1e-12));
    }

    [Test]
    public void DetectCNV_Mappability_RejectsInvalidInput()
    {
        var depth = FlatWindow(6);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => DetectCNV(depth, Window, mappability: new[] { 1.0 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => DetectCNV(depth, Window, mappability: PerWindow(1.1)));
            Assert.Throws<ArgumentOutOfRangeException>(() => DetectCNV(depth, Window, mappability: PerWindow(-0.1)));
            Assert.Throws<ArgumentOutOfRangeException>(() => DetectCNV(depth, Window, minMappability: double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(() => DetectCNV(depth, Window, minMappability: 1.5));
        });
    }

    // 200 bp windows with 88, 89 (44.5 %) and 90 G+C bases. CNVnator HisMaker::correctGC (abyzovlab/CNVnator df36b5c),
    // compiled unmodified, puts 44.5 % into the 45 % class and returns 30, 22.5, 37.5 for global average 30 (each class
    // here has mean = median). Rounding half to even put it into the 44 % class (15, 45, 30).
    [Test]
    public void DetectCNV_GcClasses_RoundHalfUpAsCnvnator()
    {
        int[] depth = new[] { 10, 30, 50 }.SelectMany(d => FlatWindow(d, 200)).ToArray();
        string sequence = string.Concat(new[] { 88, 89, 90 }.Select(gc => new string('G', gc) + new string('A', 200 - gc)));

        var segments = DetectCNV(depth, 200, referenceDepth: 30, referenceSequence: sequence).ToList();

        Assert.That(segments.Select(s => Math.Pow(2, s.LogRatio) * 30), Is.EqualTo(new[] { 30.0, 22.5, 37.5 }).Within(1e-9));
    }

    #endregion

    #region IdentifyCNVs

    // CNVkit export vcf: copy number below the expected -> DEL, above -> DUP. Closed coordinates.
    [Test]
    public void IdentifyCNVs_ClosedIntervalLengthAndProbeSupport()
    {
        var segments = new[]
        {
            new CopyNumberSegment("chr1", 1, 100, -1.0, 1, double.NaN, 7),
            new CopyNumberSegment("chr1", 101, 199, 1.0, 4, double.NaN, 3),
        };

        var cnv = IdentifyCNVs(segments, minLength: 100).Single();

        Assert.That((cnv.Type, cnv.Length, cnv.SupportingReads, cnv.Quality),
            Is.EqualTo((SVType.Deletion, 100, 7, 7.0)));
    }

    #endregion
}
