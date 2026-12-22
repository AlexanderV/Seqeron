// ASSEMBLY-COVER-001 — Coverage (Depth) Calculation
// Evidence: docs/Evidence/ASSEMBLY-COVER-001-Evidence.md
// TestSpec: tests/TestSpecs/ASSEMBLY-COVER-001.md
// Source: Metagenomics Wiki, "SAMtools: get breadth of coverage" (per-base depth = number of
//         reads covering a position); Cook D.E., "Calculate Depth and Breadth of Coverage From a
//         bam File" (average depth = Sum of Depths / genome size; breadth = covered bases / size);
//         Illumina, "Sequencing Coverage for NGS Experiments" (C = LN/G).

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_CalculateCoverage_Tests
{
    #region CalculateCoverage

    // Worked dataset (Evidence §"Test Datasets"): reference ACGTTGCAAT with three 5-mer reads that
    // each match uniquely at positions 0, 3 and 5. Distinct substrings are used so each read's best
    // placement is unambiguous, isolating the source-defined depth-counting rule.
    private const string WorkedReference = "ACGTTGCAAT";              // length 10
    private static readonly string[] WorkedReads = { "ACGTT", "TTGCA", "GCAAT" }; // placed at 0, 3, 5

    // M1 — Per-base depth = number of reads spanning each position (Metagenomics Wiki).
    [Test]
    public void CalculateCoverage_WorkedDataset_ReturnsExpectedDepthArray()
    {
        // forward strand only: TTGCA also matches as its reverse complement TGCAA at 4 (a tie the Bowtie 2 default would draw; the documented placement is 3)
        int[] depth = SequenceAssembler.CalculateCoverage(WorkedReference, WorkedReads, 5, includeReverseComplement: false);

        Assert.That(depth, Is.EqualTo(new[] { 1, 1, 1, 2, 2, 2, 2, 2, 1, 1 }),
            "Reads cover [0,5),[3,8),[5,10); per-base depth = count of reads spanning each position (Metagenomics Wiki).");
    }

    // M2 — Output array length always equals reference length (INV-01).
    [Test]
    public void CalculateCoverage_AnyInput_ArrayLengthEqualsReferenceLength()
    {
        var reference = "ACGTACGTAC"; // length 10
        var reads = new[] { "ACGTA", "CGTAC" };

        int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: 5);

        Assert.That(depth.Length, Is.EqualTo(reference.Length),
            "One depth value is reported per reference position (INV-01; depth defined per reference base).");
    }

    // M3 — A single placed read of length L increments exactly the half-open interval [p, p+L) (INV-04).
    [Test]
    public void CalculateCoverage_SingleRead_IncrementsExactInterval()
    {
        var reference = "GGGGGAAAAAGGGGG"; // read AAAAA matches uniquely at position 5
        var reads = new[] { "AAAAA" };

        int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: 5);

        Assert.That(depth, Is.EqualTo(new[] { 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0 }),
            "Read placed at position 5 covers exactly [5,10); all other positions remain 0 (INV-04).");
    }

    // M4 — A read longer than the reference cannot be placed and contributes 0 (INV-04/INV-05 boundary).
    [Test]
    public void CalculateCoverage_ReadLongerThanReference_ContributesZero()
    {
        var reference = "AAAA";          // length 4
        var reads = new[] { "AAAAAA" };  // length 6, cannot fit

        int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: 4);

        Assert.That(depth, Is.EqualTo(new[] { 0, 0, 0, 0 }),
            "A read longer than the reference cannot be placed (best-match scan requires it to fit), so depth is all zero.");
    }

    // M5 — A read with fewer than minOverlap matching characters fails to place and adds 0 everywhere (INV-05).
    [Test]
    public void CalculateCoverage_UnmatchedRead_ContributesZero()
    {
        var reference = "AAAAAAAAAA";
        var reads = new[] { "GGGGG" }; // 0 matches vs an all-A reference < minOverlap 5

        int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: 5);

        Assert.That(depth, Is.EqualTo(new[] { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 }),
            "A read below the minOverlap match floor is not placed and contributes no depth (INV-05).");
    }

    // M6 — Empty reads list yields an all-zero array of reference length (no aligned reads → depth 0).
    [Test]
    public void CalculateCoverage_EmptyReads_ReturnsAllZeroArray()
    {
        var reference = "AAAAAAAAAA";
        var reads = Array.Empty<string>();

        int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: 5);

        Assert.Multiple(() =>
        {
            Assert.That(depth.Length, Is.EqualTo(10),
                "Array length tracks the reference length even with no reads (INV-01).");
            Assert.That(depth.All(d => d == 0), Is.True,
                "With no reads, every per-base depth is 0 (Cook; Metagenomics Wiki).");
        });
    }

    // M7 — Average depth = Sum of per-base depths / reference length = 15 / 10 = 1.5 (Cook).
    [Test]
    public void CalculateCoverage_WorkedDataset_AverageDepthIsOnePointFive()
    {
        int[] depth = SequenceAssembler.CalculateCoverage(WorkedReference, WorkedReads, minOverlap: 5);
        double average = depth.Sum() / (double)depth.Length;

        Assert.Multiple(() =>
        {
            Assert.That(depth.Sum(), Is.EqualTo(15),
                "Sum of per-base depths = total bases mapped = 3 reads x 5 bases = 15 (INV-03).");
            Assert.That(average, Is.EqualTo(1.5).Within(1e-10),
                "Average depth = Sum of Depths / genome size = 15 / 10 = 1.5 (Cook).");
        });
    }

    // M8 — Breadth of coverage = (#positions with depth >= 1) / reference length = 10 / 10 = 1.0 (Metagenomics Wiki).
    [Test]
    public void CalculateCoverage_WorkedDataset_BreadthIsOne()
    {
        int[] depth = SequenceAssembler.CalculateCoverage(WorkedReference, WorkedReads, minOverlap: 5);
        double breadth = depth.Count(d => d >= 1) / (double)depth.Length;

        Assert.That(breadth, Is.EqualTo(1.0).Within(1e-10),
            "Breadth = covered bases / reference length = 10 / 10 = 1.0; every position has >=1 read (Metagenomics Wiki).");
    }

    // S1 — Partial coverage: one read covering half the reference gives breadth 0.5 and average 0.5.
    [Test]
    public void CalculateCoverage_PartialCoverage_BreadthAndAverageAreHalf()
    {
        var reference = "ACGGTCATTG"; // length 10
        var reads = new[] { "ACGGT" };  // unique (also on the reverse strand), placed at position 0, covers [0,5)

        int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: 5);
        double breadth = depth.Count(d => d >= 1) / (double)depth.Length;
        double average = depth.Sum() / (double)depth.Length;

        Assert.Multiple(() =>
        {
            Assert.That(depth, Is.EqualTo(new[] { 1, 1, 1, 1, 1, 0, 0, 0, 0, 0 }),
                "Single read covers exactly the first 5 positions (INV-04).");
            Assert.That(breadth, Is.EqualTo(0.5).Within(1e-10),
                "Breadth = 5 covered / 10 = 0.5 (Metagenomics Wiki).");
            Assert.That(average, Is.EqualTo(0.5).Within(1e-10),
                "Average = 5 / 10 = 0.5 (Cook).");
        });
    }

    // S2 — Property/invariant: every per-base depth is non-negative (INV-02), and the sum equals
    // total bases mapped (INV-03) for the worked dataset.
    [Test]
    public void CalculateCoverage_WorkedDataset_AllDepthsNonNegative()
    {
        int[] depth = SequenceAssembler.CalculateCoverage(WorkedReference, WorkedReads, minOverlap: 5);

        Assert.Multiple(() =>
        {
            Assert.That(depth.All(d => d >= 0), Is.True,
                "Depth is a count of reads, so every element is non-negative (INV-02).");
            Assert.That(depth.Sum(), Is.EqualTo(3 * 5),
                "Sum of per-base depths equals total overlap of placed reads with the reference (INV-03).");
        });
    }

    // C1 — Case-insensitive placement: a lowercase read maps against an uppercase reference.
    [Test]
    public void CalculateCoverage_LowercaseRead_MapsCaseInsensitively()
    {
        var reference = "ACGGTCATTG"; // CGGTC occurs once (forward only; its reverse complement GACCG does not occur): the placement is unambiguous in any model
        var reads = new[] { "cggtc" }; // lowercase, placed at position 1

        int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: 5);

        Assert.That(depth, Is.EqualTo(new[] { 0, 1, 1, 1, 1, 1, 0, 0, 0, 0 }),
            "Matching is case-insensitive; the lowercase read places and increments [1,6) like its uppercase form.");
    }

    // Edge — Empty reference yields an empty depth array (one value per reference position; zero
    // positions → length-0 array). Per-base depth is defined per reference base (Metagenomics Wiki);
    // with no reference bases there are no depth values. (Description §3.3.)
    [Test]
    public void CalculateCoverage_EmptyReference_ReturnsEmptyArray()
    {
        var reads = new[] { "AAAAA" };

        int[] depth = SequenceAssembler.CalculateCoverage(string.Empty, reads, minOverlap: 5);

        Assert.That(depth, Is.Empty,
            "An empty reference has no positions, so the per-base depth array is empty (length 0).");
    }

    // Edge — null reference throws ArgumentNullException (input validation).
    [Test]
    public void CalculateCoverage_NullReference_ThrowsArgumentNullException()
    {
        var reads = new[] { "AAAAA" };

        Assert.Throws<ArgumentNullException>(
            () => SequenceAssembler.CalculateCoverage(null!, reads, minOverlap: 5),
            "Null reference is rejected with ArgumentNullException (sibling validation convention).");
    }

    // Edge — null reads throws ArgumentNullException (input validation).
    [Test]
    public void CalculateCoverage_NullReads_ThrowsArgumentNullException()
    {
        Assert.Throws<ArgumentNullException>(
            () => SequenceAssembler.CalculateCoverage("AAAAAAAAAA", null!, minOverlap: 5),
            "Null reads list is rejected with ArgumentNullException (sibling validation convention).");
    }

    #endregion

    #region Placement: strands, multi-mapping, validation (samtools depth oracle)

    // Expected arrays below are `samtools depth -a` (pysam 0.24.1) over SAM records produced by an
    // independent Python placement oracle (Bowtie 2 end-to-end ungapped placement, min Hamming,
    // leftmost, forward kept on ties; MAPQ 0 for equal-best multi-locus reads, filtered with
    // `-Q 2` per Bowtie 2 unique.h BowtieMapq2: bestdiff == 0 → MAPQ ≤ 1). Oracle code and the
    // 2014-case agreement run are recorded in the Evidence file.

    // Bowtie 2 MANUAL "--nofw/--norc ... Default: both strands enabled": a read sequenced from the
    // reverse strand aligns as its reverse complement and covers the same reference span.
    [Test]
    public void CalculateCoverage_ReverseStrandRead_PlacedOnlyWhenBothStrandsSearched()
    {
        const string reference = "ACGGTCAATGCC";
        var reads = new[] { "TTGACC" }; // reverse complement of GGTCAA at [2,8)

        Assert.Multiple(() =>
        {
            // A6-1 default flip: the 3-argument overload searches both strands (Bowtie 2 / BWA default).
            Assert.That(SequenceAssembler.CalculateCoverage(reference, reads, 6),
                Is.EqualTo(new[] { 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0 }), "both strands by default");
            Assert.That(SequenceAssembler.CalculateCoverage(reference, reads, 6, includeReverseComplement: false),
                Is.EqualTo(new int[12]), "explicit forward-only (Bowtie 2 --norc): no 6-match placement");
            Assert.That(SequenceAssembler.CalculateCoverage(reference, reads, 6, includeReverseComplement: true),
                Is.EqualTo(new[] { 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0 }));
            Assert.That(SequenceAssembler.CalculateCoverage(reference, new[] { "ttgacc", "GGTCAA" }, 6, includeReverseComplement: true),
                Is.EqualTo(new[] { 0, 0, 2, 2, 2, 2, 2, 2, 0, 0, 0, 0 }), "case-insensitive; both strands stack");
        });
    }

    // The reverse-strand placement wins only when strictly better: TTTCC is 2+ mismatches forward
    // but its reverse complement GGAAA is exact at position 1.
    [Test]
    public void CalculateCoverage_ReverseComplementStrictlyBetter_IsChosen()
    {
        Assert.That(SequenceAssembler.CalculateCoverage("GGGAAACCC", new[] { "TTTCC" }, 4,
                includeReverseComplement: true, excludeMultiMapped: true),
            Is.EqualTo(new[] { 0, 1, 1, 1, 1, 1, 0, 0, 0 }));
    }

    // Default mode reports one alignment per read (Bowtie 2 "report the best one"); ties at the
    // leftmost locus. With excludeMultiMapped the equal-best read is dropped (samtools depth -Q 2).
    [Test]
    public void CalculateCoverage_MultiMappedRead_CountedOnceOrExcluded()
    {
        Assert.Multiple(() =>
        {
            // R21b: the leftmost tie rule belongs to the explicit exhaustive model; the default (Bowtie 2) draws among tied alignments from the read's
            // random stream, so the default is asserted through what every model shares: one placement of 5 columns, and exclusion of the tied read.
            var exhaustive = SequenceAssembler.ReadPlacementOptions.Exhaustive;
            Assert.That(SequenceAssembler.CalculateCoverage("ACGTACGTAC", new[] { "ACGTA", "GTACG" }, 5, true, placement: exhaustive),
                Is.EqualTo(new[] { 1, 1, 2, 2, 2, 1, 1, 0, 0, 0 }), "ACGTA (loci 0 and 4) counted once, leftmost");
            int[] byDefault = SequenceAssembler.CalculateCoverage("ACGTACGTAC", new[] { "ACGTA" }, 5);
            Assert.That(byDefault.Sum(), Is.EqualTo(5), "default: the tied read (loci 0 and 4 forward, 3 as its reverse complement TACGT) is placed once, wherever the draw falls");
            Assert.That(SequenceAssembler.CalculateCoverage("ACGTACGTAC", new[] { "ACGTA", "GTACG" }, 5,
                    includeReverseComplement: false, excludeMultiMapped: true),
                Is.EqualTo(new[] { 0, 0, 1, 1, 1, 1, 1, 0, 0, 0 }), "multi-mapped ACGTA skipped");
            Assert.That(SequenceAssembler.CalculateCoverage("AAAAAAAAAA", new[] { "AAAAA" }, 5, true, placement: exhaustive),
                Is.EqualTo(new[] { 1, 1, 1, 1, 1, 0, 0, 0, 0, 0 }));
            Assert.That(SequenceAssembler.CalculateCoverage("AAAAAAAAAA", new[] { "AAAAA" }, 5, false, true),
                Is.EqualTo(new int[10]));
            Assert.That(SequenceAssembler.CalculateCoverage("GATTACAGATTACA", new[] { "GATTAC" }, 6, true, true),
                Is.EqualTo(new int[14]));
        });
    }

    // A reverse-palindromic read (ACGT = revcomp(ACGT)) hits both strands at the same span: one locus.
    [Test]
    public void CalculateCoverage_ReversePalindrome_BothStrandsSameSpan_IsUnique()
    {
        // The exhaustive model counts the two strands over one span as one locus (explicit model).
        Assert.That(SequenceAssembler.CalculateCoverage("TTACGTTT", new[] { "ACGT" }, 4,
                includeReverseComplement: true, excludeMultiMapped: true, placement: SequenceAssembler.ReadPlacementOptions.Exhaustive),
            Is.EqualTo(new[] { 0, 0, 1, 1, 1, 1, 0, 0 }));
        // R21b: real bowtie2 2.5.2 reports this read at POS 3 with MAPQ 1 and XS:i:0 = AS:i:0 (a read equal to its reverse complement aligns twice, once per strand),
        // so the default model treats it as multi-mapped: placed once without exclusion, dropped with excludeMultiMapped.
        Assert.That(SequenceAssembler.CalculateCoverage("TTACGTTT", new[] { "ACGT" }, 4, includeReverseComplement: true, excludeMultiMapped: true),
            Is.EqualTo(new int[8]));
        Assert.That(SequenceAssembler.CalculateCoverage("TTACGTTT", new[] { "ACGT" }, 4, includeReverseComplement: true),
            Is.EqualTo(new[] { 0, 0, 1, 1, 1, 1, 0, 0 }));
    }

    // minOverlap counts matching characters of the ungapped placement (length − Hamming distance).
    [Test]
    public void CalculateCoverage_MismatchedRead_PlacedWhenMatchesReachMinOverlap()
    {
        const string reference = "CCCCAGGTCTTTT";
        Assert.Multiple(() =>
        {
            var ungapped = SequenceAssembler.ReadPlacementOptions.Ungapped;
            Assert.That(SequenceAssembler.CalculateCoverage(reference, new[] { "AGCTCT" }, 5, true, placement: ungapped),
                Is.EqualTo(new[] { 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0 }), "5 of 6 match at [4,10)");
            Assert.That(SequenceAssembler.CalculateCoverage(reference, new[] { "AGCTCT" }, 6, true, placement: ungapped),
                Is.EqualTo(new int[13]), "6 matches required");
        });
    }

    // Zero matching characters is not an alignment: minOverlap < 1 is rejected (previously a read with
    // no matching base was "placed" at position 0 when minOverlap was 0).
    [TestCase(0)]
    [TestCase(-3)]
    public void CalculateCoverage_MinOverlapBelowOne_Throws(int minOverlap)
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(
                () => SequenceAssembler.CalculateCoverage("AAAA", new[] { "GGGG" }, minOverlap));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => SequenceAssembler.CalculateCoverage("AAAA", new[] { "GGGG" }, minOverlap, true, true));
        });
    }

    [Test]
    public void CalculateCoverage_NullReadElement_ThrowsArgumentException()
    {
        Assert.Throws<ArgumentException>(
            () => SequenceAssembler.CalculateCoverage("ACGTACGT", new[] { "ACGT", null! }, 4));
    }

    #endregion

    // R3-WP2 (A20-5): the default placement is Bowtie 2's gapped end-to-end model (--rdg 5,3 --rfg 5,3, --score-min L,-0.6,-0.6),
    // as PlaceReadPairs; ReadPlacementOptions.Ungapped is the explicit Hamming placement. R21b (F1520): the default is the Bowtie 2
    // heuristic search, whose seeds (-L 22) need 22 bases on one side of a gap, so the hand-derived read is 90 bases long: one deleted
    // reference base costs 5 + 3 = 8 <= 54 (score floor -0.6 - 0.6*90 = -54.6 -> -54); real bowtie2 2.5.2 reports 45M1D45M, AS:i:-8
    // (tools/review/oracles/B10/bowtie2_default_flip_oracle.py). The 31-base form is left unaligned by the real tool, see
    // SequenceAssembler_DefaultPlacement_R21b_Tests; the explicit exhaustive model still places it.
    [Test]
    public void CalculateCoverage_DefaultPlacement_IsBowtie2GappedEndToEnd_UngappedStaysExplicit()
    {
        const string reference = "CAGTAGCTAACAGACATGGCAAGAGTCAGCGAAGAGTCTATGGCTCCGGACTAATGGTACTGAGTTCTGATTCTGGACTGTTAAATACTACCTTTCTTTTCCGCTTAAAGCGATTCCCCACGATGAGTATGGTTAATTCT";
        string read = reference[10..55] + reference[56..101]; // reference base 55 deleted from the read
        int[] byDefault = SequenceAssembler.CalculateCoverage(reference, new[] { read }, 20, false);
        int[] gapped = SequenceAssembler.CalculateCoverage(reference, new[] { read }, 20, false, placement: SequenceAssembler.ReadPlacementOptions.EndToEnd);
        int[] ungapped = SequenceAssembler.CalculateCoverage(reference, new[] { read }, 20, false, placement: SequenceAssembler.ReadPlacementOptions.Ungapped);
        int[] exhaustive = SequenceAssembler.CalculateCoverage(reference, new[] { read }, 20, false, placement: SequenceAssembler.ReadPlacementOptions.Exhaustive);
        Assert.Multiple(() =>
        {
            Assert.That(byDefault, Is.EqualTo(gapped));
            Assert.That(byDefault.Sum(), Is.EqualTo(90), "90 M columns, the deleted reference column is not counted");
            Assert.That(byDefault[55], Is.EqualTo(0));
            Assert.That(exhaustive, Is.EqualTo(byDefault), "both models place a seeded gapped read identically");
            Assert.That(ungapped, Is.Not.EqualTo(byDefault), "the explicit ungapped model cannot place the indel read with >= 20 matches");
            Assert.That(SequenceAssembler.CalculateCoverage(reference, new[] { read }, 20), Is.EqualTo(byDefault), "three-argument overload uses the default too");
        });
    }
}
