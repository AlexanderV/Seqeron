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
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimAdapters(new[] { "ACGT" }, ok, action: "mask"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.TrimAdapters(new[] { "ACGT" }, ok, minOverlap: 0));
        Assert.That(AlignmentTools.TrimAdapters(Array.Empty<string>(), ok).Reads, Is.Empty);
    }
}
