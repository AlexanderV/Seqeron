using NUnit.Framework;
using Seqeron.Genomics.Core;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class QualityTrimReadsTests
{
    [Test]
    public void QualityTrimReads_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AlignmentTools.QualityTrimReads(
            new[] { new QualityReadInput("ACGT", "IIII") }, 20, 1, phredOffset: 33));
        // Sequence/quality length mismatch is rejected.
        Assert.Throws<ArgumentException>(() => AlignmentTools.QualityTrimReads(
            new[] { new QualityReadInput("ACGT", "II") }, 20, 1, phredOffset: 33));
    }

    // R3-WP2 (A20-9): defaults are cutadapt's (-q off, -m none).
    [Test]
    public void QualityTrimReads_Defaults_AreCutadaptsOff()
    {
        var r = AlignmentTools.QualityTrimReads(new[] { new QualityReadInput("ACGTACGTAC", "KI;<)(,%#$"), new QualityReadInput("A", "!") });
        Assert.That(r.Trimmed, Is.EqualTo(new[] { "ACGTACGTAC", "A" }));
        Assert.That(AlignmentTools.QualityTrimReads(new[] { new QualityReadInput("ACGTACGTAC", "KI;<)(,%#$") }, minQuality: 10).Trimmed, Is.EqualTo(new[] { "ACGT" }));
    }

    [Test]
    public void QualityTrimReads_Binding_InvokesSuccessfully()
    {
        // Phred+33: 'I' = 40 (>= cutoff 20), so a uniformly high-quality read is kept whole.
        var kept = AlignmentTools.QualityTrimReads(
            new[] { new QualityReadInput("ACGTACGTAC", "IIIIIIIIII") }, 20, 5, phredOffset: 33);
        Assert.Multiple(() =>
        {
            Assert.That(kept.Trimmed, Has.Length.EqualTo(1));
            Assert.That(kept.Trimmed[0], Is.EqualTo("ACGTACGTAC"));
        });

        // '!' = Phred 0 (< cutoff 20): the whole read is trimmed away, then dropped for
        // being below minLength.
        var dropped = AlignmentTools.QualityTrimReads(
            new[] { new QualityReadInput("ACGTACGTAC", "!!!!!!!!!!") }, 20, 5);
        Assert.That(dropped.Trimmed, Is.Empty);
    }
    // cutadapt 5.2 quality_trim_index on the cutadapt worked example (Phred 42,40,26,27,8,7,11,4,2,3):
    // Phred+33 "KI;<)(,%#$" -> (0,4); the same qualities in Phred+64 "jhZ[GFJCAB" -> (0,4);
    // reversed "$#%,()<;IK" with cutoffs (10,0) -> (6,10), with 3'-only (0,10) -> (0,10).
    [Test]
    public void QualityTrimReads_CutadaptOptions_DelegateToCore()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.QualityTrimReads(
                new[] { new QualityReadInput("ACGTACGTAC", "KI;<)(,%#$") }, 10, 1).Trimmed,
                Is.EqualTo(new[] { "ACGT" }));
            Assert.That(AlignmentTools.QualityTrimReads(
                new[] { new QualityReadInput("ACGTACGTAC", "jhZ[GFJCAB") }, 10, 1, phredOffset: 64).Trimmed,
                Is.EqualTo(new[] { "ACGT" }));
            Assert.That(AlignmentTools.QualityTrimReads(
                new[] { new QualityReadInput("ACGTACGTAC", "$#%,()<;IK") }, 10, 1, cutoffFront: 10, cutoffBack: 0).Trimmed,
                Is.EqualTo(new[] { "GTAC" }), "5' only (cutadapt -q 10,0)");
            // A8-1 default flip: a single cutoff is 3'-only (cutadapt -q 10 = -q 0,10; BWA aln -q 10).
            Assert.That(AlignmentTools.QualityTrimReads(
                new[] { new QualityReadInput("ACGTACGTAC", "$#%,()<;IK") }, 10, 1).Trimmed,
                Is.EqualTo(new[] { "ACGTACGTAC" }), "default keeps the low-quality 5' prefix");
            Assert.That(AlignmentTools.QualityTrimReads(
                new[] { new QualityReadInput("ACGTAC", "IIII##") }, 10, 1).Trimmed,
                Is.EqualTo(new[] { "ACGT" }), "default trims the 3' tail (cutadapt (0,4))");
            Assert.That(AlignmentTools.QualityTrimReads(
                new[] { new QualityReadInput("ACGTACGTAC", "$#%,()<;IK") }, 10, 1, cutoffFront: 10).Trimmed,
                Is.EqualTo(new[] { "GTAC" }), "-q 10,10 trims both ends");
            Assert.That(AlignmentTools.QualityTrimReads(
                new[] { new QualityReadInput("ACGTACGTAC", "$#%,()<;IK") }, 10, 1, cutoffFront: 0).Trimmed,
                Is.EqualTo(new[] { "ACGTACGTAC" }));
            // A character outside the Phred+33 range is malformed FASTQ.
            Assert.Throws<ArgumentException>(() => AlignmentTools.QualityTrimReads(
                new[] { new QualityReadInput("ACGT", "II\u001fI") }, 10, 1));
        });
    }

    [Test]
    public void QualityTrimReads_BwaMinLength_KeepsAtLeast35Bases()
    {
        // A8-2: 30 x Q40 + 20 x Q2 (50 bases), cutoff 20: cutadapt cuts to 30, BWA bwa_trim_read (BWA_MIN_RDLEN 35) to 35.
        var read = new QualityReadInput(new string('A', 50), new string('I', 30) + new string('#', 20));
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.QualityTrimReads(new[] { read }, 20, 1).Trimmed.Single(), Has.Length.EqualTo(30));
            Assert.That(AlignmentTools.QualityTrimReads(new[] { read }, 20, 1, bwaMinLength: 35).Trimmed.Single(), Has.Length.EqualTo(35));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.QualityTrimReads(new[] { read }, 20, 1, bwaMinLength: -1));
        });
    }

    // A8-4: phredOffset omitted -> IO canonical QualityScoreAnalyzer.DetectEncoding (Cock et al. 2010): a character
    // below ASCII 64 proves Phred+33; none below 64 and one above 'J'(74) infers Phred+64; ambiguous -> 33.
    [Test]
    public void QualityTrimReads_OffsetOmitted_DetectsPhred33And64()
    {
        var p33 = AlignmentTools.QualityTrimReads(new[] { new QualityReadInput("ACGTACGTAC", "KI;<)(,%#$") }, 10, 1);
        var p64 = AlignmentTools.QualityTrimReads(new[] { new QualityReadInput("ACGTACGTAC", "jhZ[GFJCAB") }, 10, 1);
        Assert.Multiple(() =>
        {
            Assert.That(p33.PhredOffset, Is.EqualTo(33));
            Assert.That(p33.Trimmed, Is.EqualTo(new[] { "ACGT" }));
            Assert.That(p64.PhredOffset, Is.EqualTo(64));
            Assert.That(p64.Trimmed, Is.EqualTo(new[] { "ACGT" }));
            // Without detection the Phred+64 read would be decoded as +33 (Q 'j'-33 = 73 ...) and nothing would be cut.
            Assert.That(AlignmentTools.QualityTrimReads(
                new[] { new QualityReadInput("ACGTACGTAC", "jhZ[GFJCAB") }, 10, 1, phredOffset: 33).Trimmed,
                Is.EqualTo(new[] { "ACGTACGTAC" }));
            // Explicit offset wins over detection; the offset used is reported.
            Assert.That(AlignmentTools.QualityTrimReads(
                new[] { new QualityReadInput("ACGTACGTAC", "KI;<)(,%#$") }, 10, 1, phredOffset: 33).PhredOffset, Is.EqualTo(33));
            // Overlap-only characters (ASCII 64-74) are information-theoretically ambiguous: the canonical detector's
            // PARSE-FASTQ-001 gate throws in Strict mode (pass phredOffset) and defaults to Phred+33 in Permissive mode.
            Assert.Throws<SeqeronLimitationException>(() => AlignmentTools.QualityTrimReads(
                new[] { new QualityReadInput("ACGT", "@ABC") }, 10, 1));
            using (LimitationPolicy.Use(LimitationMode.Permissive))
                Assert.That(AlignmentTools.QualityTrimReads(
                    new[] { new QualityReadInput("ACGT", "@ABC") }, 10, 1).PhredOffset, Is.EqualTo(33));
        });
    }

    // Detection is file-level: one read confined to ASCII 64-74 is resolved by another read of the same call.
    [Test]
    public void QualityTrimReads_OffsetOmitted_DetectionIsAcrossAllReads()
    {
        var res = AlignmentTools.QualityTrimReads(new[]
        {
            new QualityReadInput("ACGT", "@ABC"), new QualityReadInput("ACGT", "jhZ[")
        }, 10, 1);
        Assert.That(res.PhredOffset, Is.EqualTo(64));
    }

    // A8-5: qualities are returned trimmed identically; A8-3: nextseq / poly-A through the wrapper.
    [Test]
    public void QualityTrimReads_ReturnsTrimmedQualities_AndNextSeqPolyA()
    {
        var q = AlignmentTools.QualityTrimReads(
            new[] { new QualityReadInput("ACGTACGTAC", "KI;<)(,%#$") }, 10, 1);
        Assert.That(q.Qualities, Is.EqualTo(new[] { "KI;<" }));

        // cutadapt 5.2: nextseq_trim_index("ACGTACGTGGGGGG", Q40 x14, 20) = 8; poly_a_trim_index("ACGTAAAAAA") = 4.
        var ns = AlignmentTools.QualityTrimReads(
            new[] { new QualityReadInput("ACGTACGTGGGGGG", new string('I', 14)) }, 20, 1, phredOffset: 33, nextSeqCutoff: 20);
        Assert.That(ns.Trimmed, Is.EqualTo(new[] { "ACGTACGT" }));
        Assert.That(ns.Qualities[0], Has.Length.EqualTo(8));
        var pa = AlignmentTools.QualityTrimReads(
            new[] { new QualityReadInput("ACGTAAAAAA", new string('I', 10)) }, 20, 1, phredOffset: 33, polyA: true);
        Assert.That(pa.Trimmed, Is.EqualTo(new[] { "ACGT" }));
        var pt = AlignmentTools.QualityTrimReads(
            new[] { new QualityReadInput("TTTTACGT", new string('I', 8)) }, 20, 1, phredOffset: 33, polyTHead: true);
        Assert.That(pt.Trimmed, Is.EqualTo(new[] { "ACGT" }));
    }
}
