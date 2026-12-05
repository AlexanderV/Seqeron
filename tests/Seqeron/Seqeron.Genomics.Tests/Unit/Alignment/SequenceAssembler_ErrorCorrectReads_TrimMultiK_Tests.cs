// ASSEMBLY-CORRECT-001 — R1-WP21 (A9-4: Musket -maxtrim and -multik)
// Evidence: docs/Evidence/ASSEMBLY-CORRECT-001-Evidence.md
// TestSpec: tests/TestSpecs/ASSEMBLY-CORRECT-001.md
// Source: musket-1.1 main.cpp (per-read loop over opt.klist, then the isTrimmable step), voting.cpp isTrimmable,
//         option.cpp (-multik: every watershed -1; -maxtrim), paracorrect.cpp ParaCorrect; Liu, Schmidt & Maskell (2013).
// Oracle: tools/review/oracles/B10/wp21_musket_trim_multik_oracle.py (transcription run on musket_oracle.py); every
//         expected value below is its output; 3000 random cases (6 seeds x 500, ~1000 multi-k, ~1000 trimming) equal this code.

using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ErrorCorrectReads_TrimMultiK_Tests
{
    private static readonly SequenceAssembler.ErrorCorrectionOptions Musket = SequenceAssembler.ErrorCorrectionOptions.Musket;

    private static string[] Trim1Reads() =>
    [
        "GGTCGGATTAGTAGGAGACAACAT", "GGTCGGATTAGTAGGAGACAACAT", "GGTCGGATTAGTAGGAGACAACAT", "GGTCGGATTAGTAGGAGACAACAT",
        "GGTCGGATTAGTAGGAGGCATCAT",
    ];

    private static string[] Trim2Reads() =>
    [
        "GTCCCGAATAGGCTGTTACACCAT", "GTCCCGAATAGGCTGTTACACCAT", "GTCCCGAATAGGCTGTTACACCAT", "GTCCCGAATAGGCTGTTACACCAT",
        "GTCGCGGATAGGCTGTTACACCAT",
    ];

    // ---- -maxtrim --------------------------------------------------------------------------------------------------

    [Test]
    public void MaxTrim_Zero_IsTheDefault_AndKeepsReadLength()
    {
        // Oracle (k=4, cut-off 3, Musket defaults, -maxtrim 0): the residual error read keeps its length.
        IReadOnlyList<string> got = SequenceAssembler.ErrorCorrectReads(Trim1Reads(), 4, 3, Musket);
        Assert.That(got[4], Is.EqualTo("GGTCGGATTAGTAGGAGACATCCT"));
        Assert.That(Musket.MaxTrim, Is.EqualTo(0));
        Assert.That(Musket.MultiKmerSizes, Is.Null);
    }

    [Test]
    public void MaxTrim_CutsTheReadToItsLongestTrustedKmerRun()
    {
        // 3 bases removed (CCT): allowed by -maxtrim 40 ...
        IReadOnlyList<string> got = SequenceAssembler.ErrorCorrectReads(Trim1Reads(), 4, 3, Musket with { MaxTrim = 40 });
        Assert.That(got[4], Is.EqualTo("GGTCGGATTAGTAGGAGACAT"));
        Assert.That(got.Take(4), Is.All.EqualTo("GGTCGGATTAGTAGGAGACAACAT"));
    }

    [Test]
    public void MaxTrim_BelowTheRequiredCut_KeepsTheReadWhole()
    {
        // The cut would remove 3 bases; -maxtrim 1 forbids it (isTrimmable: seqLen - kept > maxTrim -> false).
        IReadOnlyList<string> got = SequenceAssembler.ErrorCorrectReads(Trim1Reads(), 4, 3, Musket with { MaxTrim = 1 });
        Assert.That(got[4], Is.EqualTo("GGTCGGATTAGTAGGAGACATCCT"));
    }

    [TestCase(4, "TTCGGGAATAGGCTGTTACACCAT", TestName = "MaxTrim_OneBelowTheCut_Keeps")]
    [TestCase(5, "GAATAGGCTGTTACACCAT", TestName = "MaxTrim_EqualToTheCut_Trims")]
    public void MaxTrim_Threshold_IsInclusive(int maxTrim, string expected)
    {
        // Oracle: removing exactly 5 bases (5' end) is allowed at -maxtrim 5, not at 4.
        string[] reads = Trim2Reads();
        IReadOnlyList<string> got = SequenceAssembler.ErrorCorrectReads(reads, 4, 3, Musket with { MaxTrim = maxTrim });
        Assert.That(got[4], Is.EqualTo(expected));
    }

    [Test]
    public void MaxTrim_Negative_IsRejected() =>
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            SequenceAssembler.ErrorCorrectReads(["ACGTACGT"], 4, 2, Musket with { MaxTrim = -1 }));

    // ---- -multik ---------------------------------------------------------------------------------------------------

    private static string[] MultiKReads()
    {
        const string good = "TGGGAGAACGTTTAGATTGAAGGG";
        return [good, good, good, good, good, "TGGGAGAACGTTTAGATCGGAGGG"];
    }

    [Test]
    public void MultiK_AppliesTheSizesInOrder_EachWithItsOwnEstimatedCutoff()
    {
        // Oracle: k=4 with cut-off 3 repairs only part of the read; k=4 then 6 (cut-off estimated per k, explicit cut-off
        // ignored as in Musket's multik mode) gives a result different from both single-k runs.
        const string good = "TGGGAGAACGTTTAGATTGAAGGG";
        IReadOnlyList<string> single4 = SequenceAssembler.ErrorCorrectReads(MultiKReads(), 4, 3, Musket);
        IReadOnlyList<string> multi = SequenceAssembler.ErrorCorrectReads(MultiKReads(), 21, 3, Musket with { MultiKmerSizes = [4, 6] });
        IReadOnlyList<string> single6 = SequenceAssembler.ErrorCorrectReads(MultiKReads(), 6, null, Musket);
        Assert.Multiple(() =>
        {
            Assert.That(single4[5], Is.EqualTo("TGGGAGAACGTTTAGATGGGAGGG"));
            Assert.That(multi[5], Is.EqualTo("TGGGAGAACGTTTAGATGGGAGAA"));
            Assert.That(multi.Take(5), Is.All.EqualTo(good));
            Assert.That(single6[5], Is.Not.EqualTo(multi[5]));
        });
    }

    [Test]
    public void MultiK_SingleSize_EqualsPlainCorrectionWithTheEstimatedCutoff()
    {
        IReadOnlyList<string> plain = SequenceAssembler.ErrorCorrectReads(MultiKReads(), 6, null, Musket);
        IReadOnlyList<string> multi = SequenceAssembler.ErrorCorrectReads(MultiKReads(), 21, null, Musket with { MultiKmerSizes = [6] });
        Assert.That(multi, Is.EqualTo(plain));
        Assert.That(plain[5], Is.EqualTo("TGGGAGAACGTTTAGATTGAAGGG"));
    }

    [Test]
    public void MultiK_InvalidSizes_AreRejected()
    {
        Assert.Throws<ArgumentException>(() => SequenceAssembler.ErrorCorrectReads(["ACGTACGT"], 4, 2, Musket with { MultiKmerSizes = [] }));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ErrorCorrectReads(["ACGTACGT"], 4, 2, Musket with { MultiKmerSizes = [4, 0] }));
    }

    [Test]
    public void MultiK_DuplicateSizes_AreIgnored()
    {
        Assert.That(
            SequenceAssembler.ErrorCorrectReads(MultiKReads(), 21, null, Musket with { MultiKmerSizes = [4, 6, 4] }),
            Is.EqualTo(SequenceAssembler.ErrorCorrectReads(MultiKReads(), 21, null, Musket with { MultiKmerSizes = [4, 6] })));
    }

    // ---- backward compatibility / oracle sweep ---------------------------------------------------------------------

    [Test]
    public void DefaultOptions_AreUnchanged_ByTheNewOptions()
    {
        IReadOnlyList<string> a = SequenceAssembler.ErrorCorrectReads(Trim1Reads(), 4, 3, Musket);
        IReadOnlyList<string> b = SequenceAssembler.ErrorCorrectReads(Trim1Reads(), 4, 3, Musket with { MaxTrim = 0, MultiKmerSizes = null });
        Assert.That(b, Is.EqualTo(a));
    }

    [Test]
    public void FullCorrector_StopsWhenNoUntrustedKmerHasATrustedAlternative()
    {
        // musket-1.1 voteErroneousRead returns 0 also when nothing has a trusted alternative; ParaCorrect then reports the
        // read error-free, so it is never trimmed (the junk read keeps its length even with a large -maxtrim).
        string[] reads = ["ACGTTGCAAC", "ACGTTGCAAC", "ACGTTGCAAC", "ACGTTGCAAC", "CCCCCCCCCC"];
        IReadOnlyList<string> got = SequenceAssembler.ErrorCorrectReads(reads, 4, 3, Musket with { MaxTrim = 40 });
        Assert.That(got[4], Is.EqualTo("CCCCCCCCCC"));
    }
}
