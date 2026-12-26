using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R34d (F3600): <c>singletonFilter</c> of <c>correct_reads_bayes_hammer</c>.</summary>
[TestFixture]
public class BayesHammerSingletonFilterToolTests
{
    private static readonly string[] Reads = Enumerable.Repeat("ACGTTGCAGGCTTACGGATCCATGACCTGAAGTCGATTGCA", 4)
        .Append("TTGACCGTAGGCATTCAGGATCGATCGGCTAAGCTTAGGCA").ToArray();

    [TestCase(null)]
    [TestCase("cqf")]
    [TestCase("exact")]
    public void SingletonFilter_DropsAReadThatOccursOnce(string? filter)
    {
        // no fingerprint collision in so small a set: both filters index only the repeated read, both strands
        var all = AlignmentTools.CorrectReadsBayesHammer(reads: Reads);
        var filtered = AlignmentTools.CorrectReadsBayesHammer(reads: Reads, filterSingletons: true, singletonFilter: filter);
        Assert.Multiple(() =>
        {
            Assert.That((all.IndexedKmers, filtered.IndexedKmers), Is.EqualTo((84, 42)));
            Assert.That(filtered.SingleReads, Has.Length.EqualTo(4));
        });
    }

    [Test]
    public void SingletonFilter_UnknownName_Throws()
        => Assert.Throws<ArgumentException>(() => AlignmentTools.CorrectReadsBayesHammer(reads: Reads, filterSingletons: true, singletonFilter: "bloom"));
}
