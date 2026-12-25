using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R3-WP5 <c>trim_adapters</c> (ASSEMBLY-TRIM-001): wrapper binding of the cutadapt adapter trimmer. Expected values are the worked
/// examples printed in cutadapt doc/guide.rst (adapter ADAPTER / reads mysequence..., run with -N, i.e. without IUPAC wildcards).
/// </summary>
[TestFixture]
public class TrimAdaptersToolTests
{
    /// <summary>
    /// R17-WP6 (F1362): real cutadapt 4.4 `-b GCACGAATGACACGTTCCTC -e 0.1 -O 1 -n 3 -N` on
    /// GCACGAATGACACGTTCCTCGAGCACGAATGACACGTTCCTC outputs "GA": the third round would match the read "GA" inside the adapter, which the
    /// k-mer pre-filter (default) does not search; kmerHeuristic=false is the plain aligner (empty read).
    /// </summary>
    [Test]
    public void TrimAdapters_KmerHeuristic_DefaultEqualsRealCutadapt44_FalseIsPlainAligner()
    {
        const string read = "GCACGAATGACACGTTCCTCGAGCACGAATGACACGTTCCTC";
        var adapter = new[] { new AdapterInput("GCACGAATGACACGTTCCTC", "anywhere") };
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.TrimAdapters(new[] { read }, adapter, minOverlap: 1, times: 3, adapterWildcards: false).Reads[0].Sequence, Is.EqualTo("GA"));
            Assert.That(AlignmentTools.TrimAdapters(new[] { read }, adapter, minOverlap: 1, times: 3, adapterWildcards: false, kmerHeuristic: false).Reads[0].Sequence, Is.EqualTo(""));
        });
    }

    [Test]
    public void TrimAdapters_GuideExamples_ThreePrimeFivePrimeAnchoredNonInternal()
    {
        Assert.Multiple(() =>
        {
            var back = AlignmentTools.TrimAdapters(
                new[] { "mysequen", "mysequenceADAP", "mysequenceADAPTER", "mysequenceADAPTERsomethingelse", "ADAPTERsomething" },
                new[] { new AdapterInput("ADAPTER") }, adapterWildcards: false);
            Assert.That(back.Reads.Select(r => r.Sequence), Is.EqualTo(new[] { "mysequen", "mysequence", "mysequence", "mysequence", "" }));
            Assert.That(back.ReadsWithAdapter, Is.EqualTo(4));

            var front = AlignmentTools.TrimAdapters(new[] { "TERmysequence", "somethingADAPTER" },
                new[] { new AdapterInput("ADAPTER", "front") }, adapterWildcards: false);
            Assert.That(front.Reads.Select(r => r.Sequence), Is.EqualTo(new[] { "mysequence", "" }));

            var anchored = AlignmentTools.TrimAdapters(new[] { "mysequenceADAP", "mysequenceADAPTER", "mysequenceADAPTERsomethingelse" },
                new[] { new AdapterInput("ADAPTER", "anchored_back") }, adapterWildcards: false);
            Assert.That(anchored.Reads.Select(r => r.Sequence), Is.EqualTo(new[] { "mysequenceADAP", "mysequence", "mysequenceADAPTERsomethingelse" }));

            var nonInternal = AlignmentTools.TrimAdapters(new[] { "APTERmysequence", "somethingelseADAPTERmysequence" },
                new[] { new AdapterInput("ADAPTER", "noninternal_front") }, adapterWildcards: false);
            Assert.That(nonInternal.Reads.Select(r => r.Sequence), Is.EqualTo(new[] { "mysequence", "somethingelseADAPTERmysequence" }));
        });
    }

    [Test]
    public void TrimAdapters_Times_AndMatchDetails()
    {
        var r = AlignmentTools.TrimAdapters(new[] { "ADAPTERADAPTERADAPTERmysequence" },
            new[] { new AdapterInput("ADAPTER", "anchored_front") }, times: 5, adapterWildcards: false);
        Assert.That(r.Reads[0].Sequence, Is.EqualTo("mysequence"));
        Assert.That(r.Reads[0].Matches, Has.Length.EqualTo(3));
        Assert.That(r.Reads[0].Matches[0], Is.EqualTo(new AdapterMatchDto(0, "AnchoredFront", true, 0, 7, 0, 7, 7, 0)));

        var none = AlignmentTools.TrimAdapters(new[] { "TTTTTACGTACGTAC" }, new[] { new AdapterInput("ACGTACGTAC") }, action: "none");
        Assert.That(none.Reads[0].Sequence, Is.EqualTo("TTTTTACGTACGTAC"));
        Assert.That(none.Reads[0].Matches.Single(), Is.EqualTo(new AdapterMatchDto(0, "Back", false, 5, 15, 0, 10, 10, 0)));
    }

    [Test]
    public void TrimAdapters_Validation()
    {
        var ok = new[] { new AdapterInput("ACGT") };
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimAdapters(null!, ok));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimAdapters(new[] { "ACGT" }, null!));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimAdapters(new[] { "ACGT" }, new[] { new AdapterInput("ACGT", "sideways") }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimAdapters(new[] { "ACGT" }, ok, action: "bogus"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimAdapters(new[] { "ACGT" }, ok, times: 2, action: "retain"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimAdapters(new[] { "ACGT" }, ok, cutadaptAdapters: new[] { "ACGT" }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimAdapters(new[] { "ACGT" }, ok, cutadaptAdapters: new[] { "-a file:missing.fa" }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimAdapters(new[] { "ACGT" }, ok, cutadaptAdapters: new[] { "-b AAAA...CCCC" }));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.TrimAdapters(new[] { "ACGT" }, ok, minOverlap: 0));
        Assert.That(AlignmentTools.TrimAdapters(Array.Empty<string>(), ok).Reads, Is.Empty);
    }

    [Test]
    public void TrimAdapters_LinkedAdapter_GuideExample_ViaCutadaptNotation()
    {
        // doc/guide.rst linked example (the guide's literal FIRST contains an I, which cutadapt turns into N; FARST is used)
        var r = AlignmentTools.TrimAdapters(new[] { "FARSTmysequenceSECONDextrabases", "FARSTmysequenceSEC", "FARSTmyseque", "anotherreadSECOND" },
            Array.Empty<AdapterInput>(), adapterWildcards: false, cutadaptAdapters: new[] { "-a ^FARST...SECOND" });
        Assert.That(r.Reads.Select(x => x.Sequence), Is.EqualTo(new[] { "mysequence", "mysequence", "myseque", "anotherreadSECOND" }));
        Assert.That(r.ReadsWithAdapter, Is.EqualTo(3));
        var first = r.Reads[0].Matches.Single();
        Assert.That(first.Type, Is.EqualTo("Linked"));
        Assert.That(first.Parts!.Select(p => p.Type), Is.EqualTo(new[] { "AnchoredFront", "Back" }));
    }

    [Test]
    public void TrimAdapters_ActionsRevcompAndFastaFile()
    {
        const string read = "mysequenceADAPTERsomething";
        string Run(string action) => AlignmentTools.TrimAdapters(new[] { read }, new[] { new AdapterInput("ADAPTER") }, adapterWildcards: false, action: action).Reads[0].Sequence;
        Assert.Multiple(() =>
        {
            Assert.That(Run("retain"), Is.EqualTo("mysequenceADAPTER"));
            Assert.That(Run("mask"), Is.EqualTo("mysequence" + new string('N', 16)));
            Assert.That(Run("lowercase"), Is.EqualTo("MYSEQUENCEadaptersomething"));
            Assert.That(Run("crop"), Is.EqualTo("ADAPTER"));
            Assert.That(Run("none"), Is.EqualTo(read));
        });
        // --revcomp: the adapter occurs reverse-complemented
        var rc = AlignmentTools.TrimAdapters(new[] { "AAAATTTTGGGGGGATCCATG" }, new[] { new AdapterInput("CCCCAAAATTTT") }, revcomp: true);
        Assert.That(rc.Reads[0].Sequence, Is.EqualTo("CATGGATCC"));
        Assert.That(rc.Reads[0].ReverseComplemented, Is.True);
        Assert.That(rc.ReverseComplementedReads, Is.EqualTo(1));
        // file: notation resolved against the supplied FASTA text; the best adapter (here the second record) is trimmed
        var f = AlignmentTools.TrimAdapters(new[] { "GGGGCCCCCCCCCCTTT" }, Array.Empty<AdapterInput>(),
            cutadaptAdapters: new[] { "-a file:ad.fa" }, adapterFiles: new[] { new AdapterFileInput("ad.fa", ">a\nAAAAAAAAAA\n>b\nCCCCCCCCCC\n") });
        Assert.That(f.Reads[0].Sequence, Is.EqualTo("GGGG"));
        Assert.That(f.Reads[0].Matches.Single().AdapterIndex, Is.EqualTo(1));
    }

    // cutadapt 4.4 finds the empty k-mer of an error count >= 1 (real 4.4 empties GTN with -a AC -e 2 -O 8); 5.x keeps the read.
    [Test]
    public void TrimAdapters_Cutadapt44Scoring_SelectsTheKmerFinderOfThatVersion()
    {
        var adapters = new[] { new AdapterInput("AC") };
        var standard = AlignmentTools.TrimAdapters(new[] { "GTN" }, adapters, errorRate: 2, minOverlap: 8);
        var legacy = AlignmentTools.TrimAdapters(new[] { "GTN" }, adapters, errorRate: 2, minOverlap: 8, cutadapt44Scoring: true);
        Assert.Multiple(() =>
        {
            Assert.That(standard.Reads[0].Sequence, Is.EqualTo("GTN"));
            Assert.That(legacy.Reads[0].Sequence, Is.EqualTo(""));
            Assert.That(AlignmentTools.FindAdapterMatch("GTN", adapters, errorRate: 2, minOverlap: 8, cutadapt44Scoring: true).Match, Is.Not.Null);
        });
    }
}
