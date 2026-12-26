using System.Reflection;
using SuffixTree.Esa.Tests.S3.Collections;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>
/// Work package S3.7, the orchestrator's verification: tests written from the survivors of the orchestrator's own mutants (<c>PROGRESS-S3.md</c>, "Orchestrator verification of S3.7"). Each test says which edge of the code it holds.
/// </summary>
[TestFixture]
public class CollectionVerificationTests
{
    private static readonly string[] Documents = ["ACGTACGT", "ACGTTTGA", "GGAATTCC", "TTGA", ""];

    [Test]
    public void TheStampEpoch_WhenItsCounterWraps_ClearsTheMarks_AndTheListingStaysComplete()
    {
        using MemoryCollection mc = MemoryCollection.Of(Documents, '#');
        var listed = new long[Documents.Length + 1];
        int first = mc.Index.ListDocuments("AC", StrandMode.Forward, StrandAlphabet.Dna, 0, listed);
        Assert.That(first, Is.EqualTo(2), "the pattern AC is in two documents");

        // the pooled stamp array of the instance: after 2^32 listings the epoch counter wraps to 0, and the array must be cleared then (a mark of 0 is the mark of a document that was never listed)
        FieldInfo pool = typeof(CollectionIndex).GetField("_stamps", BindingFlags.NonPublic | BindingFlags.Instance)!;
        object stack = pool.GetValue(mc.Index)!;
        object state = stack.GetType().GetMethod("Peek")!.Invoke(stack, null)!;
        Type stateType = state.GetType();
        FieldInfo epoch = stateType.GetField("_epoch", BindingFlags.NonPublic | BindingFlags.Instance)!;
        var marks = (uint[])stateType.GetField("Marks", BindingFlags.NonPublic | BindingFlags.Instance | BindingFlags.Public)!.GetValue(state)!;
        epoch.SetValue(state, uint.MaxValue);
        Array.Clear(marks);

        var again = new long[Documents.Length + 1];
        int got = mc.Index.ListDocuments("AC", StrandMode.Forward, StrandAlphabet.Dna, 0, again);
        Assert.That(got, Is.EqualTo(2), "the epoch wrapped: the listing is still complete");
        Assert.That(again.Take(got).OrderBy(x => x), Is.EqualTo(listed.Take(first).OrderBy(x => x)));
        Assert.That((uint)epoch.GetValue(state)!, Is.EqualTo(1u), "after the wrap the epoch restarts at 1");
    }

    [Test]
    public void TheCountingPass_IsAcceptedAtExactlyItsBytes_AndRefusedByNameOneByteBelow()
    {
        long n = CollectionsOf(Documents).Text.Length;
        long bytes = CollectionIndex.CountingBytes(n, Documents.Length);
        using (MemoryCollection exact = MemoryCollection.Of(Documents, '#', bytes))
        {
            Assert.DoesNotThrow(() => exact.Index.PrepareCounting(), "a budget equal to the bytes of the pass is enough");
            Assert.That(exact.Index.CountDocuments("AC", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(2));
        }

        using MemoryCollection below = MemoryCollection.Of(Documents, '#', bytes - 1);
        var refusal = Assert.Throws<NotSupportedException>(() => below.Index.PrepareCounting());
        Assert.That(refusal!.Message, Does.Contain(bytes.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain("ListDocuments"), "the refusal names the bytes and the way out");
    }

    [Test]
    public void TheKCommonPass_IsAcceptedAtExactlyItsBytes_AndRefusedByNameOneByteBelow()
    {
        long n = CollectionsOf(Documents).Text.Length;
        long r = Documents.Length;
        long bytes = StartsBitVector.BytesFor(n) + (3 * (r + 1) * 8);
        using (MemoryCollection exact = MemoryCollection.Of(Documents, '#', bytes))
        {
            KCommonSubstrings k = null!;
            Assert.DoesNotThrow(() => k = exact.Index.KCommon(), "a budget equal to the bytes of the pass is enough");
            Assert.That(k.Length(2), Is.GreaterThan(0));
        }

        using MemoryCollection below = MemoryCollection.Of(Documents, '#', bytes - 1);
        Assert.Throws<NotSupportedException>(() => below.Index.KCommon());
    }

    [Test]
    public void ADisposedTree_IsRefusedAsDisposed_BeforeTheLegacyRefusal_InEveryWalk()
    {
        MemoryCollection mc = MemoryCollection.Of(Documents, null);
        CollectionIndex index = mc.Index;
        mc.Dispose();
        StrandAlphabet dna = StrandAlphabet.Dna;
        Assert.Throws<ObjectDisposedException>(() => { var s = new NoMatches(); index.StreamMatchingStatistics("ACGT", StrandMode.Both, dna, ref s); });
        Assert.Throws<ObjectDisposedException>(() => { var s = new MatchListSink([]); index.FindMaximalExactMatches("ACGT", 2, StrandMode.Both, dna, ref s); });
        Assert.Throws<ObjectDisposedException>(() => { var s = new MatchListSink([]); index.FindMaximalUniqueMatches("ACGT", 2, StrandMode.Both, dna, MumUniqueness.Both, ref s); });
        Assert.Throws<ObjectDisposedException>(() => index.CreateSeedFinder(new SeedOptions(2)));
        Assert.Throws<ObjectDisposedException>(() => index.KCommon());
        Assert.Throws<ObjectDisposedException>(() => index.PrepareCounting());
    }

    private static CollectionLayout CollectionsOf(string[] documents) => CollectionsByDefinition.Build(documents, '#');

    private struct NoMatches : IStrandMatchingStatisticsSink
    {
        public void Add(in StrandMatchingStatistic value)
        {
        }
    }
}
