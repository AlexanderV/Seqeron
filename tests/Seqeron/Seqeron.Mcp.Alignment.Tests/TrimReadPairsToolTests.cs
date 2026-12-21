using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R19d (F1365, F1700-F1729) <c>trim_read_pairs</c> (cutadapt 4.4 pipeline for single-end / paired-end / interleaved reads) and the seqtk trimfq mode of
/// <c>quality_trim_reads</c>. Expected values are real runs: cutadapt 4.4 (<c>-a AGATCGGAAGAGC -A TTT -m 5 --pair-filter=both</c>) and seqtk 1.4 (<c>trimfq -l 3</c>).
/// The full comparison corpus is in Seqeron.Genomics.Tests (SequenceAssembler_CutadaptPairedReal_R19d_Tests).
/// </summary>
[TestFixture]
public class TrimReadPairsToolTests
{
    private static readonly SequencingReadDto[] R1 =
    {
        new("a/1", "ACGTACGTAGATCGGAAGAGC", new string('I', 21)),
        new("b/1", "NNNNACGTTTTT", new string('I', 12)),
    };

    private static readonly SequencingReadDto[] R2 =
    {
        new("a/2", "GGGTTTAAAC", new string('I', 10)),
        new("b/2", "ACGTACGTA", new string('I', 9)),
    };

    [Test]
    public void TrimReadPairs_Paired_EqualsRealCutadapt44()
    {
        var res = AlignmentTools.TrimReadPairs(R1, R2, adapters1: new[] { "-a AGATCGGAAGAGC" }, adapters2: new[] { "-A TTT" }, minLength: "5", pairFilter: "both");
        Assert.Multiple(() =>
        {
            Assert.That(res.Reads1.Select(r => r.Sequence), Is.EqualTo(new[] { "ACGTACGT", "NNNNACGTTTTT" }));
            Assert.That(res.Reads2!.Select(r => r.Sequence), Is.EqualTo(new[] { "GGG", "ACGTACGTA" }));
            Assert.That(res.Reads2![0].Quality, Is.EqualTo("III"));
            Assert.That(res.Counts.Input, Is.EqualTo(2));
            Assert.That(res.Counts.Output, Is.EqualTo(2));
            Assert.That(res.Counts.WithAdapter1, Is.EqualTo(1));
            Assert.That(res.Counts.WithAdapter2, Is.EqualTo(1));
            Assert.That(res.Counts.TooShort, Is.EqualTo(0));
        });
    }

    [Test]
    public void TrimReadPairs_Filters_CountEachReason()
    {
        // real cutadapt 4.4 on the same pairs with -a/-A, -m 5 and --max-n 0.2: pair a is too short (read 2 is 3 bases), pair b has too many N: output 0
        var res = AlignmentTools.TrimReadPairs(R1, R2, adapters1: new[] { "-a AGATCGGAAGAGC" }, adapters2: new[] { "-A TTT" }, minLength: "5", maxN: 0.2);
        Assert.That(res.Reads1, Is.Empty);
        Assert.That(res.Reads2, Is.Empty);
        Assert.That(res.Counts.TooShort, Is.EqualTo(1));
        Assert.That(res.Counts.TooManyN, Is.EqualTo(1));
    }

    [Test]
    public void TrimReadPairs_Interleaved_ReturnsInterleavedOutput()
    {
        var interleaved = new[] { R1[0], R2[0], R1[1], R2[1] };
        var res = AlignmentTools.TrimReadPairs(interleaved, interleaved: true, adapters1: new[] { "-a AGATCGGAAGAGC" }, adapters2: new[] { "-A TTT" }, minLength: "5", pairFilter: "both");
        Assert.That(res.Reads2, Is.Null);
        Assert.That(res.Reads1.Select(r => r.Name), Is.EqualTo(new[] { "a/1", "a/2", "b/1", "b/2" }));
        Assert.That(res.Reads1.Select(r => r.Sequence), Is.EqualTo(new[] { "ACGTACGT", "GGG", "NNNNACGTTTTT", "ACGTACGTA" }));
    }

    [Test]
    public void TrimReadPairs_SingleEnd_LeavesReads2Null()
    {
        var res = AlignmentTools.TrimReadPairs(R1, adapters1: new[] { "-a AGATCGGAAGAGC" }, discardUntrimmed: true);
        Assert.That(res.Reads2, Is.Null);
        Assert.That(res.Reads1.Single().Sequence, Is.EqualTo("ACGTACGT"));
        Assert.That(res.Counts.DiscardedUntrimmed, Is.EqualTo(1));
    }

    [Test]
    public void TrimReadPairs_InvalidInput_IsRejected()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimReadPairs(null!));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimReadPairs(R1, R2, interleaved: true));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimReadPairs(R1, R2, adapters1: new[] { "-A TTT" }));          // read 1 adapters are -a/-g/-b
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimReadPairs(R1, R2, adapters2: new[] { "-a TTT" }));          // read 2 adapters are -A/-G/-B
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimReadPairs(R1, R2, pairFilter: "some"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimReadPairs(R1, minLength: "5:3"));                              // two lengths for single-end data
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimReadPairs(R1, R2, pairAdapters: true, adapters1: new[] { "-a ACGTAC" }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimReadPairs(R1, R2, qualityCutoff1: "1,2,3"));
    }

    [Test]
    public void QualityTrimReads_SeqtkTrimfq_EqualsRealSeqtk()
    {
        // real seqtk 1.4: `trimfq -l 3 -q 0.05` on ACGTACGTAC / IIII####II -> ACGT / IIII (the maximum-scoring segment)
        var r = AlignmentTools.QualityTrimReads(new[] { new QualityReadInput("ACGTACGTAC", "IIII####II") }, method: "seqtk_trimfq", trimfqMinLength: 3, phredOffset: 33);
        Assert.That(r.Trimmed, Is.EqualTo(new[] { "ACGT" }));
        Assert.That(r.Qualities, Is.EqualTo(new[] { "IIII" }));
        var fixedCut = AlignmentTools.QualityTrimReads(new[] { new QualityReadInput("ACGTACGTAC", "IIII####II") }, method: "seqtk_trimfq", trimLeft: 2, trimRight: 3, retainLength: 4, phredOffset: 33);
        Assert.That(fixedCut.Trimmed, Is.EqualTo(new[] { "GTAC" }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.QualityTrimReads(new[] { new QualityReadInput("ACGT", "IIII") }, method: "other"));
    }
}
