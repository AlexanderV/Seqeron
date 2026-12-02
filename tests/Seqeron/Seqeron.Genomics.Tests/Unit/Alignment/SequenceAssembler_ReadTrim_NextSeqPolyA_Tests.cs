// ASSEMBLY-TRIM-001 (R1-WP7: A8-3, A8-5) — cutadapt --nextseq-trim, --poly-a, quality-preserving trimming
// Evidence: docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md
// TestSpec: tests/TestSpecs/ASSEMBLY-TRIM-001.md
// Oracle: cutadapt 5.2 qualtrim.nextseq_trim_index / poly_a_trim_index and the cli.py modifier order
//         (tools/review/oracles/B10/trim_nextseq_polya_oracle.py; corpus TestData/Trim/cutadapt_trim_pipeline.tsv).

using System.Reflection;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ReadTrim_NextSeqPolyA_Tests
{
    private static string Q(int phred, int n, int offset = 33) => new((char)(phred + offset), n);

    // Values below are cutadapt 5.2 outputs (nextseq_trim_index(SequenceRecord, cutoff, base)).
    [TestCase("ACGTACGTGGGGGG", 40, 20, 8)]   // Q40 G-run at the 3' end is a dark-cycle artefact -> cut
    [TestCase("ACGTACGTAAAAAA", 40, 20, 14)]  // same qualities without G -> nothing cut
    [TestCase("GGGG", 40, 20, 0)]
    [TestCase("gggg", 40, 20, 4)]             // cutadapt compares 'G' only (upper case)
    [TestCase("", 40, 20, 0)]
    public void NextSeqTrimIndex_MatchesCutadapt(string seq, int q, int cutoff, int expected)
    {
        var quals = Enumerable.Repeat((byte)q, seq.Length).ToArray();
        Assert.That(SequenceAssembler.NextSeqTrimIndex(seq, quals, cutoff), Is.EqualTo(expected));
    }

    [Test]
    public void NextSeqTrimIndex_GQualityCountedAsCutoffMinusOne_NotItsReportedQuality()
    {
        // Without the G rule the all-Q40 read is untouched (quality_trim_index: nothing below the cutoff).
        var quals = Enumerable.Repeat((byte)40, 14).ToArray();
        Assert.That(SequenceAssembler.QualityTrimIndex(quals, 0, 20), Is.EqualTo((0, 14)));
        Assert.That(SequenceAssembler.NextSeqTrimIndex("ACGTACGTGGGGGG", quals, 20), Is.EqualTo(8));
    }

    [Test]
    public void NextSeqTrimIndex_LengthMismatch_Throws()
        => Assert.Throws<ArgumentException>(() => SequenceAssembler.NextSeqTrimIndex("ACG", new byte[] { 1 }, 10));

    // cutadapt 5.2 poly_a_trim_index(s) / poly_a_trim_index(s, True).
    [TestCase("ACGTAAAAAA", 4, 0)]
    [TestCase("ACGTAA", 6, 0)]                 // tail shorter than 3 ignored
    [TestCase("AAA", 0, 0)]
    [TestCase("ACGTAAAAAAAAAACGAAAAA", 4, 0)]  // mismatches tolerated up to error rate 0.2
    [TestCase("CAAAAAAAAAAAAAAAAAAT", 1, 0)]
    [TestCase("aaaa", 4, 0)]                   // upper-case only
    [TestCase("TTTTACGT", 8, 4)]
    [TestCase("TTACGT", 6, 0)]                 // head shorter than 3 ignored
    [TestCase("TTTTTTTTTTGTTTTACGT", 19, 15)]
    [TestCase("", 0, 0)]
    public void PolyATrimIndex_MatchesCutadapt(string s, int tail, int head)
    {
        Assert.That(SequenceAssembler.PolyATrimIndex(s), Is.EqualTo(tail));
        Assert.That(SequenceAssembler.PolyATrimIndex(s, revcomp: true), Is.EqualTo(head));
    }

    [Test]
    public void TrimReads_ReturnsQualitiesTrimmedIdenticallyToSequences()
    {
        // 30 x Q40 then 20 x Q2, 3' cutoff 20 -> 30 bases and 30 quality characters.
        string seq = new string('A', 15) + new string('C', 15) + new string('G', 10) + new string('T', 10);
        string qual = Q(40, 30) + Q(2, 20);
        var res = SequenceAssembler.TrimReads(new[] { (seq, qual) },
            new SequenceAssembler.ReadTrimOptions { CutoffBack = 20 });

        Assert.That(res, Has.Count.EqualTo(1));
        Assert.That(res[0].Sequence, Is.EqualTo(seq[..30]));
        Assert.That(res[0].Quality, Is.EqualTo(qual[..30]));
    }

    [Test]
    public void TrimReads_FivePrimeTrim_KeepsQualityAligned()
    {
        // 5 x Q2, 20 x Q40: both ends with cutoff 10 -> start 5; distinct quality chars prove alignment.
        string seq = "ACGTACGTACGTACGTACGTACGTA";
        string qual = Q(2, 5) + string.Concat(Enumerable.Range(0, 20).Select(i => (char)(33 + 30 + i)));
        var res = SequenceAssembler.TrimReads(new[] { (seq, qual) },
            new SequenceAssembler.ReadTrimOptions { CutoffFront = 10, CutoffBack = 10 });
        Assert.That(res[0].Sequence, Is.EqualTo(seq[5..]));
        Assert.That(res[0].Quality, Is.EqualTo(qual[5..]));
    }

    [Test]
    public void TrimReads_Phred64Qualities_AreDecodedWithOffset()
    {
        string seq = new string('A', 10);
        string qual = Q(40, 6, 64) + Q(2, 4, 64);
        var res = SequenceAssembler.TrimReads(new[] { (seq, qual) },
            new SequenceAssembler.ReadTrimOptions { CutoffBack = 20, PhredOffset = 64 });
        Assert.That(res[0].Quality, Is.EqualTo(Q(40, 6, 64)));
    }

    [Test]
    public void TrimReads_MinLengthDropsShortReads()
    {
        var res = SequenceAssembler.TrimReads(new[] { ("ACGT", Q(40, 4)) },
            new SequenceAssembler.ReadTrimOptions { CutoffBack = 20, MinLength = 5 });
        Assert.That(res, Is.Empty);
    }

    [Test]
    public void TrimReads_NextSeqThenQualityThenPolyA_FollowsCutadaptOrder()
    {
        // ACGTCCCC AAAAAA GGGG: Q40 G-run -> cut by nextseq; then 3' Q2 tail; then poly-A.
        string seq = "ACGTCCCCCAAAAAAAGGGG";
        string qual = Q(40, 16) + Q(40, 4);
        var res = SequenceAssembler.TrimReads(new[] { (seq, qual) },
            new SequenceAssembler.ReadTrimOptions { NextSeqCutoff = 20, TrimPolyATail = true });
        Assert.That(res[0].Sequence, Is.EqualTo("ACGTCCCCC"));
        Assert.That(res[0].Quality, Has.Length.EqualTo(9));
    }

    [Test]
    public void QualityTrimReads_OptionsOverload_EqualsSequencesOfTrimReads()
    {
        var reads = new[] { ("ACGTACGTAAAAAA", Q(40, 14)), ("ACGT", Q(40, 4)) };
        var o = new SequenceAssembler.ReadTrimOptions { CutoffBack = 20, TrimPolyATail = true, MinLength = 3 };
        Assert.That(SequenceAssembler.QualityTrimReads(reads, o),
            Is.EqualTo(SequenceAssembler.TrimReads(reads, o).Select(r => r.Sequence)));
    }

    [Test]
    public void TrimReads_ExistingOverloadsUnaffected_DefaultOptionsIsThreePrimeCutadapt()
    {
        var reads = new[] { ("ACGTACGTAC", "KI;<)(,%#$") };
        var viaOptions = SequenceAssembler.QualityTrimReads(reads,
            new SequenceAssembler.ReadTrimOptions { CutoffBack = 10, MinLength = 1 });
        Assert.That(viaOptions, Is.EqualTo(SequenceAssembler.QualityTrimReads(reads, 10, 1)));
    }

    // 600 cutadapt 5.2 pipeline rows (nextseq -> quality -> poly-A tail -> poly-T head -> -m), both +33/+64.
    [Test]
    public void TrimReads_MatchesCutadaptPipelineOracle_600Reads()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("cutadapt_trim_pipeline.tsv", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        int rows = 0;
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            string[] f = line.Split('\t');
            var opt = new SequenceAssembler.ReadTrimOptions
            {
                NextSeqCutoff = f[2].Length == 0 ? null : int.Parse(f[2]),
                CutoffFront = int.Parse(f[3]),
                CutoffBack = int.Parse(f[4]),
                PhredOffset = int.Parse(f[5]),
                MinLength = int.Parse(f[6]),
                TrimPolyATail = f[7] == "1",
                TrimPolyTHead = f[8] == "1",
            };
            var res = SequenceAssembler.TrimReads(new[] { (f[0], f[1]) }, opt);
            if (f[9] == "DROP")
            {
                Assert.That(res, Is.Empty, line);
            }
            else
            {
                Assert.That(res, Has.Count.EqualTo(1), line);
                Assert.That(res[0].Sequence, Is.EqualTo(f[9]), line);
                Assert.That(res[0].Quality, Is.EqualTo(f[10]), line);
            }
            rows++;
        }
        Assert.That(rows, Is.EqualTo(600));
    }
}
