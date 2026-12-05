// ASSEMBLY-TRIM-001 — Quality Trimming (BWA / cutadapt running-sum)
// Evidence: docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md
// TestSpec: tests/TestSpecs/ASSEMBLY-TRIM-001.md
// Source: Cutadapt algorithm docs (quality trimming); Li H. BWA bwa_trim_read;
//         Cock et al. (2010) NAR 38(6):1767-1771 (Phred+33).

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_QualityTrimReads_Tests
{
    #region QualityTrimReads

    // R3-WP2 (A20-9): cutadapt defaults — `-q` (quality-cutoff, cli.py `default=None`) is off and `-m` (minimum-length,
    // `default=None`) keeps every read; the former 20 / 50 were unsourced. Hand-derived: with no cutoff nothing is trimmed and
    // nothing dropped (even an empty or 1-base read); the worked example read is cut to 4 bases only when the cutoff is given.
    [Test]
    public void QualityTrimReads_Defaults_AreCutadaptsOff_NoCutoffAndNoMinimumLength()
    {
        var reads = new List<(string, string)> { ("ACGTACGTAC", ExampleQuality), ("A", "!") };
        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.QualityTrimReads(reads), Is.EqualTo(new[] { "ACGTACGTAC", "A" }));
            Assert.That(SequenceAssembler.QualityTrimReads(reads, minQuality: 10), Is.EqualTo(new[] { "ACGT", "" }));
            Assert.That(SequenceAssembler.QualityTrimReads(reads, minQuality: 10, minLength: 50), Is.Empty, "the former 20/50 style filter stays explicit");
        });
    }

    // Phred+33 (Cock et al. 2010): char = Phred + 33.
    // Cutadapt worked example qualities 42,40,26,27,8,7,11,4,2,3 -> "KI;<)(,%#$".
    private const string ExampleQuality = "KI;<)(,%#$";

    // M1 — Cutadapt worked example: subtract cutoff 10, partial sums from end
    //      (70),(38),8,-8,-25,-23,-20,-21,-15,-7; minimum -25 at index 4 ->
    //      read trimmed to the first four bases. (Cutadapt algorithm docs.)
    [Test]
    public void QualityTrimReads_CutadaptWorkedExample_TrimsToFirstFourBases()
    {
        // Arrange
        var reads = new List<(string, string)> { ("ACGTACGTAC", ExampleQuality) };

        // Act
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, minQuality: 10, minLength: 1);

        // Assert
        Assert.That(result, Has.Count.EqualTo(1), "single read survives min-length 1");
        Assert.That(result[0], Is.EqualTo("ACGT"),
            "cutadapt example: minimum partial sum -25 at index 4 keeps the first four bases");
    }

    // M2 — All-high-quality read: every (q - cutoff) >= 0, partial sums never go
    //      below 0, minimum is at the end -> nothing trimmed.
    [Test]
    public void QualityTrimReads_AllHighQuality_ReturnsUnchanged()
    {
        // Arrange: 'I' = Phred 40; cutoff 20.
        var reads = new List<(string, string)> { ("ACGTAC", "IIIIII") };

        // Act
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, minQuality: 20, minLength: 1);

        // Assert
        Assert.That(result, Has.Count.EqualTo(1), "high-quality read is kept");
        Assert.That(result[0], Is.EqualTo("ACGTAC"),
            "all qualities above cutoff -> no bases removed");
    }

    // M3 — All-low-quality read: every (q - cutoff) < 0, both end passes consume the
    //      read, trimmed length 0 < minLength -> dropped.
    [Test]
    public void QualityTrimReads_AllLowQuality_DropsRead()
    {
        // Arrange: '!' = Phred 0; cutoff 20.
        var reads = new List<(string, string)> { ("ACGTAC", "!!!!!!") };

        // Act
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, minQuality: 20, minLength: 1);

        // Assert
        Assert.That(result, Is.Empty,
            "all qualities below cutoff -> read trimmed to length 0 and dropped");
    }

    // M4 — Threshold below 1 disables trimming (BWA bwa_trim_read: trim_qual < 1 -> 0).
    [Test]
    public void QualityTrimReads_ThresholdZero_ReturnsUnchanged()
    {
        // Arrange: mixed qualities that WOULD trim under a positive cutoff.
        var reads = new List<(string, string)> { ("ACGTACGTAC", ExampleQuality) };

        // Act
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, minQuality: 0, minLength: 1);

        // Assert
        Assert.That(result, Has.Count.EqualTo(1), "read kept");
        Assert.That(result[0], Is.EqualTo("ACGTACGTAC"),
            "cutoff < 1 disables trimming per BWA guard");
    }

    // M5 — Min-length filter: the cutadapt example trims to 4 bases; with minLength 5
    //      the survivor (length 4) is dropped.
    [Test]
    public void QualityTrimReads_TrimmedShorterThanMinLength_DropsRead()
    {
        // Arrange
        var reads = new List<(string, string)> { ("ACGTACGTAC", ExampleQuality) };

        // Act
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, minQuality: 10, minLength: 5);

        // Assert
        Assert.That(result, Is.Empty,
            "trimmed length 4 < minLength 5 -> read dropped");
    }

    // S1 — 5'-end trimming: low-quality prefix, high-quality suffix.
    //      Qualities 3,2,4,11,7,8,27,26,40,42 ("$#%,()<;IK"), cutoff 10.
    //      3' pass: partial sums from end never negative -> no 3' trim.
    //      5' pass: partial sums from start -7,-15,-21,-20,-23,-25,...; minimum -25 at
    //      index 5 -> cut after index 5 -> keep the last four bases.
    [Test]
    public void QualityTrimReads_LowQualityPrefix_TrimsFivePrimeEnd()
    {
        // Arrange
        var reads = new List<(string, string)> { ("ACGTACGTAC", "$#%,()<;IK") };

        // Act: both ends explicitly (cutadapt -q 10,10); the 3-argument overload is 3'-only (cutadapt -q 10).
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, cutoffFront: 10, cutoffBack: 10, minLength: 1);

        // Assert
        Assert.That(result, Has.Count.EqualTo(1), "read survives");
        Assert.That(result[0], Is.EqualTo("GTAC"),
            "5' running-sum minimum at index 5 keeps the last four (high-quality) bases");
    }

    // S1b — default flip (A8-1): a single cutoff C trims the 3' end only (cutadapt `-q C` = `-q 0,C`;
    //      BWA `aln -q C`), so the low-quality 5' prefix of the S1 read is kept. cutadapt 5.2
    //      quality_trim_index(q, 0, 10) = (0, 10) for these qualities.
    [Test]
    public void QualityTrimReads_SingleCutoff_TrimsThreePrimeEndOnly()
    {
        var reads = new List<(string, string)> { ("ACGTACGTAC", "$#%,()<;IK") };

        Assert.That(SequenceAssembler.QualityTrimReads(reads, minQuality: 10, minLength: 1),
            Is.EqualTo(new[] { "ACGTACGTAC" }), "5' prefix kept: single cutoff is 3'-only");
    }

    // S1c — a low-quality 3' tail is still trimmed by the single cutoff: qualities
    //      40,40,40,40,2,2 ("IIII##"), cutoff 10 -> cutadapt (0, 4).
    [Test]
    public void QualityTrimReads_SingleCutoff_TrimsLowQualityThreePrimeTail()
    {
        var reads = new List<(string, string)> { ("ACGTAC", "IIII##") };

        Assert.That(SequenceAssembler.QualityTrimReads(reads, minQuality: 10, minLength: 1),
            Is.EqualTo(new[] { "ACGT" }));
    }

    // S2 — Min-length boundary: trimmed length exactly equals minLength -> kept.
    [Test]
    public void QualityTrimReads_TrimmedEqualsMinLength_KeepsRead()
    {
        // Arrange: cutadapt example trims to 4; minLength 4.
        var reads = new List<(string, string)> { ("ACGTACGTAC", ExampleQuality) };

        // Act
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, minQuality: 10, minLength: 4);

        // Assert
        Assert.That(result, Has.Count.EqualTo(1), "trimmed length 4 == minLength 4 -> kept");
        Assert.That(result[0], Is.EqualTo("ACGT"),
            "boundary: length-4 survivor retained at minLength 4");
    }

    // S3 — Multiple reads trimmed independently: one trimmable, one droppable, one clean.
    [Test]
    public void QualityTrimReads_MultipleReads_TrimsEachIndependently()
    {
        // Arrange
        var reads = new List<(string, string)>
        {
            ("ACGTACGTAC", ExampleQuality), // -> "ACGT"
            ("ACGTAC", "!!!!!!"),           // all-low -> dropped
            ("ACGTAC", "IIIIII"),           // all-high -> unchanged
        };

        // Act
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, minQuality: 10, minLength: 1);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result, Has.Count.EqualTo(2), "the all-low read is dropped");
            Assert.That(result[0], Is.EqualTo("ACGT"), "first read trimmed to four bases");
            Assert.That(result[1], Is.EqualTo("ACGTAC"), "high-quality read unchanged, order preserved");
        });
    }

    // C4 — Refinement / s<0 early break: a high-quality base at the 3' end protects the
    //      bases to its 5' side from the 3' pass. Qualities 20,0,8,40 ("5!)I"), cutoff 10.
    //      cutadapt/BWA bwa_trim_read: the 3' pass accumulates (cutoff - q); at index 3 the
    //      sum is 10-40 = -30 < 0 so it breaks immediately (stop stays 4); the 5' pass breaks
    //      at index 0 (10-20 = -10 < 0, start stays 0). Result (0,4): NOTHING is trimmed.
    //      A global-minimum scan WITHOUT the early break would over-trim to the last base.
    //      Source: cutadapt quality_trim_index (qualtrim.pyx); BWA bwa_trim_read `if (s<0) break`.
    [Test]
    public void QualityTrimReads_GoodBaseAt3PrimeEnd_KeepsLowQualityInterior()
    {
        // Arrange: Phred 20,0,8,40 = ASCII "5!)I".
        var reads = new List<(string, string)> { ("ACGT", "5!)I") };

        // Act
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, minQuality: 10, minLength: 1);

        // Assert
        Assert.That(result, Has.Count.EqualTo(1), "read survives");
        Assert.That(result[0], Is.EqualTo("ACGT"),
            "high-quality 3' base triggers the s<0 break; no bases are trimmed (cutadapt/BWA)");
    }

    // C5 — "A few good-quality bases among the bad ones": qualities 2,2,40,2,2 ("##I##"),
    //      cutoff 10. 3' pass: i4 -> cutoff-q=8 (s=8,stop=4), i3 -> +8 (s=16,stop=3),
    //      i2 -> 10-40=-30 (s=-14<0) break => stop=3. 5' pass: i0 -> 8 (s=8,start=1),
    //      i1 -> 8 (s=16,start=2), i2 -> -30 (s=-14<0) break => start=2. Result (2,3):
    //      only the single isolated high-quality base is kept.
    //      Source: cutadapt algorithm docs ("allowing some good-quality bases among the bad ones").
    [Test]
    public void QualityTrimReads_IsolatedGoodBaseInBadRead_KeepsOnlyGoodBase()
    {
        // Arrange: Phred 2,2,40,2,2 = ASCII "##I##".
        var reads = new List<(string, string)> { ("ACGTA", "##I##") };

        // Act
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, cutoffFront: 10, cutoffBack: 10, minLength: 1);

        // Assert
        Assert.That(result, Has.Count.EqualTo(1), "the isolated good base survives");
        Assert.That(result[0], Is.EqualTo("G"),
            "both passes break at the high-quality base, keeping only index 2");
    }

    // C6 — start >= stop => empty good-quality segment (read dropped). cutadapt
    //      quality_trim_index final guard `if start >= stop: start, stop = 0, 0`.
    //      Qualities 20,5,5 ("5&&"), cutoff 20. 5' pass: i0 -> 20-20=0 (s=0, start stays 0),
    //      i1 -> 20-5=15 (s=15,start=2), i2 -> 15 (s=30,start=3) => start=3. 3' pass:
    //      i2 -> 15 (s=15,stop=2), i1 -> 15 (s=30,stop=1), i0 -> 0 (s=30) => stop=1.
    //      start(3) >= stop(1) -> (0,0) -> dropped.
    [Test]
    public void QualityTrimReads_WindowsCross_DropsRead()
    {
        // Arrange: Phred 20,5,5 = ASCII "5&&".
        var reads = new List<(string, string)> { ("ACG", "5&&") };

        // Act
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, cutoffFront: 20, cutoffBack: 20, minLength: 1);

        // Assert
        Assert.That(result, Is.Empty,
            "start >= stop after both passes -> empty good-quality segment -> read dropped");
    }

    // F-TRIM-1 — Quality decoding goes through the canonical Core FASTQ decoder (QualitySequence,
    //      Cock et al. 2010 / Biopython QualityIO): a quality string whose length differs from the
    //      sequence, or a character outside ['!', '~'], is malformed FASTQ. Previously a short quality
    //      string threw IndexOutOfRangeException and a long one was silently ignored; '\u001f' decoded to
    //      Phred -2. cutadapt/dnaio reject the length mismatch ("lengths differ").
    [TestCase("ACGT", "II")]
    [TestCase("ACGT", "IIIIII")]
    [TestCase("ACGT", "II\u001fI")]
    [TestCase("ACGT", "II\u007fI")]
    public void QualityTrimReads_MalformedQuality_ThrowsArgumentException(string sequence, string quality)
    {
        var reads = new List<(string, string)> { (sequence, quality) };

        Assert.That(() => SequenceAssembler.QualityTrimReads(reads, minQuality: 10, minLength: 1),
            NUnit.Framework.Throws.InstanceOf<ArgumentException>());
    }

    // F-TRIM-1 — a null sequence or quality inside the batch is rejected (was NullReferenceException).
    [Test]
    public void QualityTrimReads_NullSequenceOrQuality_ThrowsArgumentNullException()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => SequenceAssembler.QualityTrimReads(
                    new List<(string, string)> { (null!, "II") }, 10, 1),
                NUnit.Framework.Throws.InstanceOf<ArgumentNullException>());
            Assert.That(() => SequenceAssembler.QualityTrimReads(
                    new List<(string, string)> { ("AC", null!) }, 10, 1),
                NUnit.Framework.Throws.InstanceOf<ArgumentNullException>());
        });
    }

    // F-TRIM-2 / F-TRIM-3 — cutadapt quality_trim_index(qualities, cutoff_front, cutoff_back, base)
    //      (cutadapt 5.2, src/cutadapt/qualtrim.pyx), values produced by the installed cutadapt 5.2:
    //      separate 5'/3' cutoffs (`-q 5',3'`; a single `-q C` = (0, C), 3' only, as BWA) and
    //      Phred+64 (`--quality-base 64`). "jhZ[GFJCAB" is the cutadapt worked example in Phred+64.
    [TestCase("KI;<)(,%#$", 10, 10, 33, 0, 4)]
    [TestCase("KI;<)(,%#$", 0, 10, 33, 0, 4)]
    [TestCase("$#%,()<;IK", 10, 0, 33, 6, 10)]
    [TestCase("$#%,()<;IK", 0, 10, 33, 0, 10)]
    [TestCase("##I##", 10, 10, 33, 2, 3)]
    [TestCase("##I##", 0, 10, 33, 0, 3)]
    [TestCase("##I##", 10, 0, 33, 2, 5)]
    [TestCase("5!)I", 10, 10, 33, 0, 4)]
    [TestCase("5&&", 20, 20, 33, 0, 0)]
    [TestCase("jhZ[GFJCAB", 10, 10, 64, 0, 4)]
    [TestCase("jhZ[GFJCAB", 10, 0, 64, 0, 10)]
    [TestCase("", 10, 10, 33, 0, 0)]
    public void QualityTrimIndex_MatchesCutadaptQualityTrimIndex(
        string quality, int cutoffFront, int cutoffBack, int phredOffset, int expectedStart, int expectedStop)
    {
        var sequence = new string('A', quality.Length);
        var decoded = new QualitySequence(sequence, quality, phredOffset);

        var (start, stop) = SequenceAssembler.QualityTrimIndex(decoded.Qualities, cutoffFront, cutoffBack);
        IReadOnlyList<string> reads = SequenceAssembler.QualityTrimReads(
            new List<(string, string)> { (sequence, quality) }, cutoffFront, cutoffBack, minLength: 0, phredOffset);

        Assert.Multiple(() =>
        {
            Assert.That((start, stop), Is.EqualTo((expectedStart, expectedStop)), "cutadapt quality_trim_index");
            Assert.That(reads, Has.Count.EqualTo(1));
            Assert.That(reads[0], Has.Length.EqualTo(expectedStop - expectedStart));
        });
    }

    // F-TRIM-2 — the single-cutoff overload equals cutoffFront = 0 (cutadapt `-q C` = `-q 0,C`: "If only one
    //      cutoff is given, it is used for the 3' end only"; BWA `aln -q`), and both ends need both cutoffs.
    [Test]
    public void QualityTrimReads_SeparateCutoffs_ThreePrimeOnlyKeepsLowQualityPrefix()
    {
        var reads = new List<(string, string)> { ("ACGTACGTAC", "$#%,()<;IK") };

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.QualityTrimReads(reads, 10, 1),
                Is.EqualTo(SequenceAssembler.QualityTrimReads(reads, 0, 10, 1)));
            Assert.That(SequenceAssembler.QualityTrimReads(reads, cutoffFront: 0, cutoffBack: 10, minLength: 1),
                Is.EqualTo(new[] { "ACGTACGTAC" }), "3'-only (cutadapt -q 10): the low-quality 5' run is kept");
            Assert.That(SequenceAssembler.QualityTrimReads(reads, cutoffFront: 10, cutoffBack: 10, minLength: 1),
                Is.EqualTo(new[] { "GTAC" }), "both ends (cutadapt -q 10,10) trim the 5' prefix");
        });
    }

    // F-TRIM-3 — Phred+64: the cutadapt example "jhZ[GFJCAB" decodes to 42,40,26,27,8,7,11,4,2,3
    //      and trims to the first four bases, case of the input sequence preserved; under the default
    //      Phred+33 the same string decodes to 73..33 (all >= 10) and nothing is trimmed.
    [Test]
    public void QualityTrimReads_Phred64_DecodesWithOffset64()
    {
        var reads = new List<(string, string)> { ("acgtACGTac", "jhZ[GFJCAB") };

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.QualityTrimReads(reads, 10, 10, 1, phredOffset: 64),
                Is.EqualTo(new[] { "acgt" }));
            Assert.That(SequenceAssembler.QualityTrimReads(reads, 10, 1),
                Is.EqualTo(new[] { "acgtACGTac" }));
            Assert.That(() => SequenceAssembler.QualityTrimReads(
                    new List<(string, string)> { ("ACGT", "5555") }, 10, 10, 1, phredOffset: 64),
                NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "'5' (ASCII 53) is below the Phred+64 range");
        });
    }

    // C1 — Empty reads list -> empty result.
    [Test]
    public void QualityTrimReads_EmptyList_ReturnsEmpty()
    {
        // Arrange
        var reads = new List<(string, string)>();

        // Act
        IReadOnlyList<string> result = SequenceAssembler.QualityTrimReads(reads);

        // Assert
        Assert.That(result, Is.Empty, "no reads -> empty output");
    }

    // C2 — Empty sequence/quality read -> length 0 < minLength (default) -> dropped.
    [Test]
    public void QualityTrimReads_EmptySequence_DropsRead()
    {
        // Arrange
        var reads = new List<(string, string)> { (string.Empty, string.Empty) };

        // Act
        IReadOnlyList<string> result =
            SequenceAssembler.QualityTrimReads(reads, minQuality: 10, minLength: 1);

        // Assert
        Assert.That(result, Is.Empty, "empty read has length 0 < minLength -> dropped");
    }

    // C3 — Null reads argument -> ArgumentNullException.
    [Test]
    public void QualityTrimReads_NullReads_Throws()
    {
        // Act / Assert
        Assert.That(
            () => SequenceAssembler.QualityTrimReads(null!),
            NUnit.Framework.Throws.ArgumentNullException,
            "null reads collection is rejected");
    }

    // A8-2 — BWA bwa_trim_read (bwaseqio.c) scans `for (l = len - 1; l >= BWA_MIN_RDLEN; --l)` with
    // BWA_MIN_RDLEN = 35 (bwtaln.h), so it never trims below min(35, length) bases. Opt-in through bwaMinLength;
    // default 0 is cutadapt's unrestricted scan. Oracle: tools/review/oracles/B10/wp4_oracle.py bwa_trim_read
    // (verbatim transcription); 1500 random reads x 7 seeds (lengths 0..100, cutoffs 0..30) equal the C# kept
    // lengths.
    [Test]
    public void QualityTrimReads_BwaMinLength_KeepsAtLeast35Bases()
    {
        string quality = new string('I', 30) + new string('#', 20);          // Q40 x 30, Q2 x 20 (50 bases)
        var reads = new List<(string, string)> { (new string('A', 50), quality) };

        var cutadapt = SequenceAssembler.QualityTrimReads(reads, 0, 20, 0, 33);
        var bwa = SequenceAssembler.QualityTrimReads(reads, 0, 20, 0, 33, SequenceAssembler.BwaMinReadLength);

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.BwaMinReadLength, Is.EqualTo(35));
            Assert.That(cutadapt.Single(), Has.Length.EqualTo(30), "cutadapt quality_trim_index: unrestricted 3' scan");
            Assert.That(bwa.Single(), Has.Length.EqualTo(35), "bwa_trim_read: scan stops at index 35, so 35 bases remain");
        });
    }

    [Test]
    public void QualityTrimReads_BwaMinLength_ReadOfAtMost35BasesIsLeftWhole()
    {
        var reads = new List<(string, string)>
        {
            (new string('A', 20), new string('#', 20)),                      // all bad, 20 bases: BWA never scans
            (new string('C', 35), new string('#', 35)),                      // exactly 35
            (new string('G', 36), new string('#', 36)),                      // 36: only index 35 is scanned -> 35 kept
        };

        var bwa = SequenceAssembler.QualityTrimReads(reads, 0, 20, 0, 33, 35);
        var cutadapt = SequenceAssembler.QualityTrimReads(reads, 0, 20, 0, 33);

        Assert.Multiple(() =>
        {
            Assert.That(bwa.Select(r => r.Length), Is.EqualTo(new[] { 20, 35, 35 }));
            Assert.That(cutadapt.Select(r => r.Length), Is.EqualTo(new[] { 0, 0, 0 }), "(0, 0): nothing survives");
        });
    }

    // Oracle (bwa_trim_read): 40 x Q40, 3 x Q2, 2 x Q40, 10 x Q2 (55 bases), cutoff 20 -> length 40 (the two good bases
    // among bad ones do not pay for the 3 bad ones before them); a read of 35 good + 5 bad bases -> 35; trim_qual 0 -> whole.
    [TestCase(40, 3, 2, 10, 20, 40)]
    [TestCase(35, 5, 0, 0, 20, 35)]
    [TestCase(40, 0, 0, 0, 20, 40)]
    [TestCase(30, 20, 0, 0, 0, 50)]
    public void QualityTrimReads_BwaMinLength_MatchesBwaTrimReadOracle(int good1, int bad1, int good2, int bad2, int cutoff, int expectedLength)
    {
        string quality = new string('I', good1) + new string('#', bad1) + new string('I', good2) + new string('#', bad2);
        var reads = new List<(string, string)> { (new string('T', quality.Length), quality) };

        var bwa = SequenceAssembler.QualityTrimReads(reads, 0, cutoff, 0, 33, SequenceAssembler.BwaMinReadLength);

        Assert.That(bwa.Single(), Has.Length.EqualTo(expectedLength));
    }

    [Test]
    public void QualityTrimIndex_BwaMinLength_FloorsTheThreePrimeScanAndRejectsNegative()
    {
        var q = Enumerable.Repeat((byte)40, 30).Concat(Enumerable.Repeat((byte)2, 20)).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.QualityTrimIndex(q, 0, 20), Is.EqualTo((0, 30)));
            Assert.That(SequenceAssembler.QualityTrimIndex(q, 0, 20, 35), Is.EqualTo((0, 35)));
            Assert.That(() => SequenceAssembler.QualityTrimIndex(q, 0, 20, -1),
                NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => SequenceAssembler.QualityTrimReads(new List<(string, string)>(), 0, 20, 0, 33, -1),
                NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }

    #endregion
}
