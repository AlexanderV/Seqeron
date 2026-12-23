// PROTMOTIF-LC-001 — Low-Complexity Region Detection (SEG, Wootton & Federhen 1993/1996)
// Evidence: docs/Evidence/PROTMOTIF-LC-001-Evidence.md
// TestSpec: tests/TestSpecs/PROTMOTIF-LC-001.md
// Source:   NCBI blast_seg.c (segmasker 2.12.0) and the original seg.c (ncbi-seg 0.0.20000620), both run by
//           tools/review/oracles/B14/low_complexity_seg_oracle.py; expected regions are the program output.

using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// Canonical tests for PROTMOTIF-LC-001. Regions are those of <c>segmasker</c> / <c>ncbi-seg</c> (converted to 0-based
/// inclusive); complexities are the Shannon entropy of the region composition, which <c>ncbi-seg -l</c> prints.
/// </summary>
[TestFixture]
[Category("PROTMOTIF-LC-001")]
public class ProteinMotifFinder_FindLowComplexityRegions_Tests
{
    private const string Flank = "ACDEFGHIKLMN";        // 12 distinct residues
    private const string ReverseFlank = "NMLKIHGFEDCA";

    // Human major prion protein precursor, the worked example of seg.doc.
    private const string PrionHuman =
        "MANLGCWMLVLFVATWSDLGLCKKRPKPGGWNTGGSRYPGQGSPGGNRYPPQGGGGWGQPHGGGWGQPHGGGWGQPHGGGWGQPHGGGWGQGGGTHSQWN"
        + "KPSKPKTNMKHMAGAAAAGAVVGGLGGYMLGSAMSRPIIHFGSDYEDRYYRENMHRYPNQVYYRPMDEYSNQNNFVHDCVNITIKQHTVTTTTKGENFTE"
        + "TDVKMMERVVEQMCITQYERESQAYYQRGSSMVLFSSPPVILLISFLIFLIVG";

    private static void AssertRegions(
        IEnumerable<(int Start, int End, double Complexity)> actual, params (int Start, int End, double Complexity)[] expected)
    {
        var regions = actual.ToList();
        Assert.That(regions.Select(r => (r.Start, r.End)), Is.EqualTo(expected.Select(e => (e.Start, e.End))));
        Assert.Multiple(() =>
        {
            for (int i = 0; i < expected.Length; i++)
                Assert.That(regions[i].Complexity, Is.EqualTo(expected[i].Complexity).Within(1e-10), $"complexity of region {i}");
        });
    }

    #region Regions of the reference programs

    // M1 — published example (seg.doc, "EXAMPLES", 1-based): 50-94, 113-135, 188-201, 237-252; ncbi-seg -l prints
    // complexity 1.92, 2.47, 2.26, 2.50.
    [Test]
    public void FindLowComplexityRegions_HumanPrion_MatchesSegManual()
    {
        AssertRegions(ProteinMotifFinder.FindLowComplexityRegions(PrionHuman),
            (49, 93, 1.921446640765),
            (112, 134, 2.466911133935),
            (187, 200, 2.260820318172),
            (236, 251, 2.5));
    }

    // M2 — the optimisation stage cuts the raw segment (6..37 for poly-Q) back to the homopolymer.
    [TestCase('Q', 20, 31)]
    [TestCase('A', 12, 23)]
    [TestCase('P', 20, 31)]
    public void FindLowComplexityRegions_HomopolymerInDiverseFlanks_IsTrimmedToTheTract(char residue, int length, int end)
    {
        string sequence = Flank + new string(residue, length) + ReverseFlank;

        AssertRegions(ProteinMotifFinder.FindLowComplexityRegions(sequence), (12, end, 0.0));
    }

    // M3 — the raw segments 0..20 and 20..39 share residue 20; optimisation separates them.
    [Test]
    public void FindLowComplexityRegions_TwoTractsWithDiverseSpacer_ReturnsTheTwoTracts()
    {
        string sequence = new string('G', 14) + Flank + new string('S', 14);

        AssertRegions(ProteinMotifFinder.FindLowComplexityRegions(sequence), (0, 13, 0.0), (26, 39, 0.0));
    }

    // M4 — a mixed region: 1 N, 10 A, 2 W, 14 N; ncbi-seg prints 1.28.
    [Test]
    public void FindLowComplexityRegions_MixedTracts_ReportsEntropyOfTheWholeRegion()
    {
        string sequence = Flank + new string('A', 10) + "WW" + new string('N', 14);

        AssertRegions(ProteinMotifFinder.FindLowComplexityRegions(sequence), (11, 37, 1.279974913904));
    }

    // M5 — one window: 11 A + C is trimmed to poly-A, 6 A + 6 C stays whole (1 bit).
    [Test]
    public void FindLowComplexityRegions_SingleWindow_IsOptimised()
    {
        AssertRegions(ProteinMotifFinder.FindLowComplexityRegions("AAAAAAAAAAAC"), (0, 10, 0.0));
        AssertRegions(ProteinMotifFinder.FindLowComplexityRegions("AAAAAACCCCCC"), (0, 11, 1.0));
    }

    // M6 — a window between K1 and K2 (counts 3,3,2,2,2: 2.2925 bits) extends but does not trigger.
    [Test]
    public void FindLowComplexityRegions_WindowAboveK1WithinK2_NotTriggered_ReturnsEmpty()
    {
        Assert.That(ProteinMotifFinder.FindLowComplexityRegions("AAACCCDDEEFF"), Is.Empty);
    }

    // M7 — all 20 residues once: every window has log2(12) = 3.585 bits > K2.
    [Test]
    public void FindLowComplexityRegions_DiverseProtein_ReturnsNoRegions()
    {
        Assert.That(ProteinMotifFinder.FindLowComplexityRegions("ACDEFGHIKLMNPQRSTVWY"), Is.Empty);
    }

    // M8 — the defaults are W = 12, K1 = 2.2, K2 = 2.5 (seg.doc, blast_seg.c).
    [Test]
    public void FindLowComplexityRegions_DefaultParameters_AreTheSegDefaults()
    {
        Assert.That(ProteinMotifFinder.FindLowComplexityRegions(PrionHuman),
            Is.EqualTo(ProteinMotifFinder.FindLowComplexityRegions(PrionHuman, 12, 2.2, 2.5)));
    }

    // M9 — the cut-offs are inclusive: "AACCDEFG" has exactly 2.5 bits (2,2,1,1,1,1 of 8).
    [Test]
    public void FindLowComplexityRegions_WindowExactlyAtK1_Triggers()
    {
        AssertRegions(ProteinMotifFinder.FindLowComplexityRegions("AACCDEFG", 8, 2.5, 2.5), (0, 3, 1.0));
        Assert.That(ProteinMotifFinder.FindLowComplexityRegions("AACCDEFG", 8, 2.49, 2.5), Is.Empty);
    }

    // M10 — "homopolymer analysis" parameters of seg.doc (seg sequence 7 0 0).
    [Test]
    public void FindLowComplexityRegions_ZeroCutoffs_FindHomopolymersOnly()
    {
        AssertRegions(ProteinMotifFinder.FindLowComplexityRegions("MKLASSSSSSSSSDEFGHIK", 7, 0, 0), (4, 12, 0.0));
    }

    // M11 — a segment in the left trim is kept. The recursion returns two segments here; blast_seg.c overwrites the link
    // to the rest of that list, so segmasker prints 15-24 and 25-44 only. The original seg.c prints all three.
    [Test]
    public void FindLowComplexityRegions_SeveralSegmentsInLeftTrim_AreAllKept()
    {
        AssertRegions(ProteinMotifFinder.FindLowComplexityRegions("PPQQQQPQPQQIYIIGKGKGMKKKGLLLLLLLLLLLLLLLLLLLL"),
            (0, 10, 0.945660304601),
            (15, 24, 1.360964047444),
            (25, 44, 0.0));
    }

    #endregion

    #region Non-standard residues

    // N1 — maxbogus = 2 (blast_seg.c): a window with three X is not evaluated; X does not enter the composition.
    [Test]
    public void FindLowComplexityRegions_NonStandardResidues_LimitTwoPerWindow()
    {
        AssertRegions(ProteinMotifFinder.FindLowComplexityRegions("QQQQQXXQQQQQ"), (0, 11, 0.0));
        Assert.Multiple(() =>
        {
            Assert.That(ProteinMotifFinder.FindLowComplexityRegions("QQQQXXXQQQQQ"), Is.Empty);
            Assert.That(ProteinMotifFinder.FindLowComplexityRegions(new string('X', 20)), Is.Empty);
        });
    }

    #endregion

    #region Options of seg and segmasker (oracle mode "options")

    private const string LongRawSegment =
        "TRTETETRTKRNRTNEEEERRTNTKRNKNTNTEEERRNKRKEKKKLKLKLKLCLKKKCKDSSSDDSDSDSSDDSDSSDDSDDDDDSSDSDSDDDDDSSSDDSSD";

    private static (int Start, int End)[] Spans(string sequence, SegOptions options) =>
        [.. ProteinMotifFinder.FindLowComplexityRegions(sequence, options).Select(r => (r.Start, r.End))];

    // O1 — SegOptions defaults are those of the parameter overload; the published example also holds for the seg program.
    [Test]
    public void Options_Defaults_EqualTheParameterOverload()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ProteinMotifFinder.FindLowComplexityRegions(PrionHuman, new SegOptions()),
                Is.EqualTo(ProteinMotifFinder.FindLowComplexityRegions(PrionHuman)));
            Assert.That(Spans(PrionHuman, SegOptions.NcbiSeg), Is.EqualTo(new[] { (49, 93), (112, 134), (187, 200), (236, 251) }));
        });
    }

    // O2 — seg -m: high-complexity segments of 18, 52 and 35 residues lie between the prion regions, 1 residue follows the last.
    // ncbi-seg -m 31 -l prints 50-135 (3.17), 188-201 (2.26), 237-253 (2.68); -m 36 also joins the last two (3.92).
    [Test]
    public void Options_MinHighComplexityLength_MergesShortHighComplexitySegments()
    {
        var m31 = ProteinMotifFinder.FindLowComplexityRegions(PrionHuman, SegOptions.NcbiSeg with { MinHighComplexityLength = 31 }).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(m31.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (49, 134), (187, 200), (236, 252) }));
            Assert.That(m31.Select(r => Math.Round(r.Complexity, 2)), Is.EqualTo(new[] { 3.17, 2.26, 2.68 }));
            Assert.That(Spans(PrionHuman, SegOptions.NcbiSeg with { MinHighComplexityLength = 36 }),
                Is.EqualTo(new[] { (49, 134), (187, 252) }));
            Assert.That(Spans(PrionHuman, new SegOptions { MinHighComplexityLength = 36 }), Is.EqualTo(new[] { (49, 134), (187, 252) }));
        });
    }

    // O3 — the limit is exclusive and also holds at the sequence ends: the 12-residue flanks stay at -m 12 and go at -m 13.
    [TestCase(12, 12, 31)]
    [TestCase(13, 0, 43)]
    public void Options_MinHighComplexityLength_AppliesToTheSequenceEnds(int minimum, int start, int end)
    {
        string sequence = Flank + new string('Q', 20) + ReverseFlank;

        Assert.That(Spans(sequence, new SegOptions { MinHighComplexityLength = minimum }), Is.EqualTo(new[] { (start, end) }));
    }

    // O4 — seg -o (and the list that segmasker prints): 187-192 lies inside 187-200; -m has no effect together with -o.
    [Test]
    public void Options_MergeOverlapsOff_ReturnsEverySegment()
    {
        (int, int)[] expected = [(49, 93), (112, 134), (187, 192), (187, 200), (236, 251)];

        Assert.Multiple(() =>
        {
            Assert.That(Spans(PrionHuman, SegOptions.NcbiSeg with { MergeOverlaps = false }), Is.EquivalentTo(expected));
            Assert.That(Spans(PrionHuman, new SegOptions { MergeOverlaps = false, Compatibility = SegCompatibility.BlastPlus }),
                Is.EquivalentTo(expected));
            Assert.That(Spans(PrionHuman, SegOptions.NcbiSeg with { MergeOverlaps = false, MinHighComplexityLength = 36 }),
                Is.EquivalentTo(expected));
        });
    }

    // O5 — trim limit of a 104-residue raw segment: seg (-t 100) cuts elsewhere than BLAST+ (50); -t 0 keeps the raw segment.
    [Test]
    public void Options_MaxTrim_LimitsTheTrimmingOfLongRawSegments()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Spans(LongRawSegment, new SegOptions()), Is.EqualTo(new[] { (0, 41), (42, 103) }));
            Assert.That(Spans(LongRawSegment, new SegOptions { MaxTrim = 100 }), Is.EqualTo(new[] { (0, 58), (59, 103) }));
            Assert.That(Spans(LongRawSegment, SegOptions.NcbiSeg), Is.EqualTo(new[] { (0, 58), (59, 103) }));
            Assert.That(Spans(LongRawSegment, SegOptions.NcbiSeg with { MaxTrim = 0 }), Is.EqualTo(new[] { (0, 103) }));
        });
    }

    // O6 — seg.c has no limit on X, but does not evaluate a window with '-'.
    [Test]
    public void Options_NcbiSeg_NonStandardResidues()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Spans("QQQQXXXQQQQQ", SegOptions.NcbiSeg), Is.EqualTo(new[] { (0, 11) }));
            Assert.That(Spans("QQQQXXXQQQQQ", new SegOptions { MaxNonStandardResidues = null }), Is.EqualTo(new[] { (0, 11) }));
            Assert.That(Spans("QQQQXXXQQQQQ", new SegOptions { MaxNonStandardResidues = 3 }), Is.EqualTo(new[] { (0, 11) }));
            Assert.That(Spans("QQQQQQ-QQQQQ", SegOptions.NcbiSeg), Is.Empty);
            Assert.That(Spans("QQQQQQ-QQQQQ", new SegOptions()), Is.EqualTo(new[] { (0, 11) }));
        });
    }

    // O6b — ncbi-seg does not raise a negative cut-off to 0: `seg <fa> 12 " -1" 2.5` finds nothing, `12 0 " -1"` finds 13-32
    // (the extension cut-off is raised to the trigger); blast_seg.c raises both. The B15 entry point shares the core.
    [Test]
    public void Options_NcbiSeg_NegativeCutoffs()
    {
        string sequence = Flank + new string('Q', 20) + ReverseFlank;
        byte[] codes = BlastCompositionAdjustment.Encode(sequence);

        Assert.Multiple(() =>
        {
            Assert.That(Spans(sequence, SegOptions.NcbiSeg with { Locut = -1 }), Is.Empty);
            Assert.That(BlastSeg.FindSegmentsNcbiSeg(codes, locut: -1), Is.Empty);
            Assert.That(Spans(sequence, SegOptions.NcbiSeg with { Locut = 0, Hicut = -1 }), Is.EqualTo(new[] { (12, 31) }));
            Assert.That(BlastSeg.FindSegmentsNcbiSeg(codes, locut: 0, hicut: -1), Is.EqualTo(new[] { (12, 31) }));
            Assert.That(Spans(sequence, new SegOptions { Locut = -1, Hicut = -1 }), Is.EqualTo(new[] { (12, 31) }));
        });
    }

    // O7 — a window at the cut-off: with W = 10 blast_seg.c uses a log table of 7 digits (5 A + 5 C = 1.0000009 bits), seg.c does not.
    [Test]
    public void Options_NcbiSeg_UsesTheEntropyArithmeticOfSeg()
    {
        var options = SegOptions.NcbiSeg with { Window = 10, Locut = 1.0, Hicut = 1.0 };

        Assert.Multiple(() =>
        {
            Assert.That(Spans("AAAAACCCCC", options), Is.EqualTo(new[] { (0, 9) }));
            Assert.That(Spans("AAAAACCCCC", options with { Compatibility = SegCompatibility.BlastPlus }), Is.Empty);
        });
    }

    // O8 — segments 5-6 and 2-38 (ncbi-seg -o; found in this order): seg.c keeps the begin of the first and the end of the second.
    [Test]
    public void Options_NcbiSeg_MergeRule()
    {
        var options = SegOptions.NcbiSeg with { Window = 7 };

        Assert.Multiple(() =>
        {
            Assert.That(Spans("IFQLGIICIFGILCCCKFFFILILFFKLQCLFLIIKQQF", options), Is.EqualTo(new[] { (5, 38) }));
            Assert.That(Spans("IFQLGIICIFGILCCCKFFFILILFFKLQCLFLIIKQQF", options with { Compatibility = SegCompatibility.None }),
                Is.EqualTo(new[] { (2, 38) }));
        });
    }

    // O9 — left trim with several segments: segmasker loses all but the last one, seg keeps them, and so does the default.
    [TestCase("PPQQQQPQPQQIYIIGKGKGMKKKGLLLLLLLLLLLLLLLLLLLL", 12, 2.2, 2.5, 15, 24, 25, 44)]
    [TestCase("WSQQSSSWWSSEMMMEEMFFFFMEEFEFERRRRVVRVVVVVVVVRVRRVRVVVVRVVVRVVV", 10, 1.8, 2.1, 11, 28, 29, 61)]
    public void Options_BlastPlus_KeepsOnlyTheLastLeftTrimSegment(
        string sequence, int window, double locut, double hicut, int start1, int end1, int start2, int end2)
    {
        var options = new SegOptions { Window = window, Locut = locut, Hicut = hicut };

        Assert.Multiple(() =>
        {
            Assert.That(Spans(sequence, options with { Compatibility = SegCompatibility.BlastPlus }),
                Is.EqualTo(new[] { (start1, end1), (start2, end2) }));
            Assert.That(Spans(sequence, options), Is.EqualTo(new[] { (0, 10), (start1, end1), (start2, end2) }));
            Assert.That(Spans(sequence, SegOptions.NcbiSeg with { Window = window, Locut = locut, Hicut = hicut }),
                Is.EqualTo(new[] { (0, 10), (start1, end1), (start2, end2) }));
        });
    }

    // O10 — the subject filter of tblastn ("S 10 1.8 2.1") on the same sequence: BLAST+ leaves 0-10 unmasked.
    [Test]
    public void MaskSequence_BlastPlus_MasksWhatSegmaskerMasks()
    {
        byte[] plain = BlastCompositionAdjustment.Encode("WSQQSSSWWSSEMMMEEMFFFFMEEFEFERRRRVVRVVVVVVVVRVRRVRVVVVRVVVRVVV");
        byte[] kept = [.. plain], blast = [.. plain];
        byte x = BlastCompositionAdjustment.Encode("X")[0];

        Assert.Multiple(() =>
        {
            Assert.That(BlastSeg.MaskSequence(kept, 0, kept.Length), Is.True);
            Assert.That(kept, Is.All.EqualTo(x));
            Assert.That(BlastSeg.MaskSequence(blast, 0, blast.Length, SegCompatibility.BlastPlus), Is.True);
            Assert.That(blast[..11], Is.EqualTo(plain[..11]));
            Assert.That(blast[11..], Is.All.EqualTo(x));
        });
    }

    [Test]
    public void Options_Invalid_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => ProteinMotifFinder.FindLowComplexityRegions(Flank, null!));
        SegOptions[] invalid =
        [
            new() { Window = 0 }, new() { Locut = double.NaN }, new() { Hicut = double.NaN }, new() { MaxTrim = -1 },
            new() { MaxNonStandardResidues = -1 }, new() { MinHighComplexityLength = -1 }, new() { Compatibility = (SegCompatibility)9 },
        ];
        Assert.Multiple(() =>
        {
            foreach (var options in invalid)
                Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.FindLowComplexityRegions(Flank, options), options.ToString());
        });
        Assert.That(ProteinMotifFinder.FindLowComplexityRegions(null!, new SegOptions { MinHighComplexityLength = 5 }), Is.Empty);
    }

    #endregion

    #region Edge cases and invariants

    [Test]
    public void FindLowComplexityRegions_NullEmptyOrShorterThanWindow_ReturnsEmpty()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ProteinMotifFinder.FindLowComplexityRegions(null!), Is.Empty);
            Assert.That(ProteinMotifFinder.FindLowComplexityRegions(string.Empty), Is.Empty);
            Assert.That(ProteinMotifFinder.FindLowComplexityRegions("AAAAAAAAAAA"), Is.Empty);
        });
    }

    // Arguments are checked at the call, before enumeration.
    [Test]
    public void FindLowComplexityRegions_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.FindLowComplexityRegions(Flank, windowSize: 0));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => ProteinMotifFinder.FindLowComplexityRegions(Flank, triggerComplexity: double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => ProteinMotifFinder.FindLowComplexityRegions(Flank, extensionComplexity: double.NaN));
        });
    }

    // SegParametersCheck: locut < 0 acts as 0; hicut < locut is raised to locut.
    [Test]
    public void FindLowComplexityRegions_OutOfOrderCutoffs_AreNormalisedAsInBlast()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ProteinMotifFinder.FindLowComplexityRegions("MKLASSSSSSSSSDEFGHIK", 7, -1, -1),
                Is.EqualTo(new[] { (4, 12, 0.0) }));
            Assert.That(ProteinMotifFinder.FindLowComplexityRegions(PrionHuman, 12, 2.2, 1.0),
                Is.EqualTo(ProteinMotifFinder.FindLowComplexityRegions(PrionHuman, 12, 2.2, 2.2)));
        });
    }

    [Test]
    public void FindLowComplexityRegions_LowercaseInput_DetectedCaseInsensitively()
    {
        Assert.That(ProteinMotifFinder.FindLowComplexityRegions(PrionHuman.ToLowerInvariant()),
            Is.EqualTo(ProteinMotifFinder.FindLowComplexityRegions(PrionHuman)));
    }

    #endregion
}
