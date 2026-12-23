// PROTMOTIF-LC-001 — Low-Complexity Region Detection (SEG, Wootton & Federhen 1993/1996)
// Evidence: docs/Evidence/PROTMOTIF-LC-001-Evidence.md
// TestSpec: tests/TestSpecs/PROTMOTIF-LC-001.md
// Source:   NCBI blast_seg.c (segmasker 2.12.0) and the original seg.c (ncbi-seg 0.0.20000620), both run by
//           tools/review/oracles/B14/low_complexity_seg_oracle.py; expected regions are the program output.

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
