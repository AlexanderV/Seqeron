using SuffixTree.Esa.Tests.S3.Strands;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, registered rows R3 (G2) and R17: the chunked stream equals one call for every chunk size 1 .. 17 and for 23, 64, 100, 1,000 and 4,096, forward and reverse strand, on at least 600 cases per size, including cases whose match is longer than
/// the chunk; the state of the stream is the locus, so it keeps no query symbol between two calls, and what it holds is measured (the managed heap per stream, the bytes allocated by a <c>Feed</c>), not declared.
/// </summary>
[TestFixture]
public class MsStreamTests
{
    private const int CasesPerSize = 600;

    private static readonly int[] Sizes = [.. Enumerable.Range(1, 17), 23, 64, 100, 1000, 4096];

    [Test]
    public void ChunkedStream_EqualsOneCall_ForChunkSizes1To17()
    {
        var tallies = new MsTallies();
        foreach (int size in Sizes)
        {
            Tally forward = tallies.Of($"chunk-{size}-forward");
            Tally reverse = tallies.Of($"chunk-{size}-reverse");
            foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, CasesPerSize, 100, 150))
            {
                using EsaSuffixTree tree = MsRun.Memory(c.Text);
                List<MsEvent> one = MsRun.Events(tree, c.Query, MsVariant.Public);
                forward.Count(1, 1, one.Count);
                List<MsEvent> chunked = MsRun.Chunked(tree, c.Query, size);
                if (!one.SequenceEqual(chunked)) forward.Differ($"{c} chunk {size}: {Describe(one, chunked)}");
            }

            foreach (StrandCase c in StrandSupport.Cases(false, S3Seeds.Default, 2 * CasesPerSize).Where(c => StrandSupport.FirstRefused(c.Alphabet, c.Query) < 0).Take(CasesPerSize))
            {
                using EsaSuffixTree tree = MsRun.Memory(c.Text);
                var sink = new MsStrandListSink([]);
                MatchingStatistics.Stream(tree, c.Query, StrandMode.Reverse, StrandAlphabet.Dna, ref sink);
                List<MsEvent> one = [.. sink.List.Select(e => new MsEvent(e.QueryStart, e.Length, e.Lo, e.Hi))];
                reverse.Count(1, 1, one.Count);
                List<MsEvent> chunked = MsRun.Chunked(tree, c.Query, size, Strand.Reverse, StrandAlphabet.Dna);
                if (!one.SequenceEqual(chunked)) reverse.Differ($"{c} chunk {size}: {Describe(one, chunked)}");
            }
        }

        tallies.Report("default", "memory");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        foreach (int size in Sizes)
        {
            Assert.That(tallies.Of($"chunk-{size}-forward").Cases, Is.GreaterThanOrEqualTo(CasesPerSize), $"chunk size {size}");
            Assert.That(tallies.Of($"chunk-{size}-reverse").Cases, Is.GreaterThanOrEqualTo(CasesPerSize), $"chunk size {size}, reverse strand");
        }
    }

    private static string Describe(List<MsEvent> one, List<MsEvent> chunked)
    {
        if (one.Count != chunked.Count) return $"{chunked.Count} events against {one.Count}";
        int i = one.Zip(chunked, (a, b) => a == b).TakeWhile(same => same).Count();
        return $"event {i}: {chunked[i]} against {one[i]}";
    }

    /// <summary>A match longer than the chunk: the text itself, <c>a^n</c> and the periodic texts, in chunks of 1, 3, 17 and 64 (the match in flight spans many chunks).</summary>
    [Test]
    public void ChunkedStream_MatchLongerThanTheChunk_EqualsOneCall()
    {
        string[] texts = [new('A', 300), string.Concat(Enumerable.Repeat("AC", 150)), string.Concat(Enumerable.Repeat("AAC", 100)), TextGenerator.Make(TextFamily.Fibonacci, new SplitMix64(3), 400).Replace('a', 'A').Replace('b', 'C'), TextGenerator.Make(TextFamily.Random4, new SplitMix64(4), 400)];
        foreach (string text in texts)
        {
            using EsaSuffixTree tree = MsRun.Memory(text);
            foreach (string query in new[] { text, text + text[..10], "G" + text, text[100..] + "T" + text[..200] })
            {
                List<MsEvent> one = MsRun.Events(tree, query, MsVariant.Public);
                Assert.That(one.Max(e => e.Length), Is.GreaterThan(10), "the query matches long");
                foreach (int size in new[] { 1, 3, 17, 64 })
                {
                    Assert.That(MsRun.Chunked(tree, query, size), Is.EqualTo(one), $"chunk {size}, text of {text.Length}, query of {query.Length}");
                    Assert.That(MsRun.Chunked(tree, query, size, Strand.Reverse, StrandAlphabet.Dna).Count, Is.EqualTo(one.Count));
                }
            }
        }
    }

    /// <summary>Chunks of length 0 between the others change nothing; <c>Finish</c> with nothing fed gives no event.</summary>
    [Test]
    public void EmptyChunks_ChangeNothing()
    {
        using EsaSuffixTree tree = MsRun.Memory("banana");
        List<MsEvent> one = MsRun.Events(tree, "bandana", MsVariant.Public);
        using MatchingStatisticsStream stream = MatchingStatisticsStream.Create(tree);
        var sink = new MsListSink([]);
        stream.Feed(ReadOnlySpan<char>.Empty, ref sink);
        stream.Feed("ban", ref sink);
        stream.Feed(ReadOnlySpan<char>.Empty, ref sink);
        stream.Feed("dana", ref sink);
        stream.Feed(ReadOnlySpan<char>.Empty, ref sink);
        stream.Finish(ref sink);
        Assert.That(sink.List, Is.EqualTo(one));
        Assert.That(stream.Consumed, Is.EqualTo(7));
        using MatchingStatisticsStream none = MatchingStatisticsStream.Create(tree);
        var empty = new MsListSink([]);
        none.Finish(ref empty);
        Assert.That(empty.List, Is.Empty);
    }

    /// <summary>The events that a chunk decides are handed over by the call that decides them: a start whose match reaches the end of the chunk waits for the next symbol (and is decided by <c>Finish</c> at the latest).</summary>
    [Test]
    public void AStartWhoseMatchReachesTheEndOfTheChunk_IsDecidedByTheNextCall()
    {
        using EsaSuffixTree tree = MsRun.Memory("abcabcabc");
        using MatchingStatisticsStream stream = MatchingStatisticsStream.Create(tree);
        var sink = new MsListSink([]);
        stream.Feed("abcab", ref sink);
        Assert.That(sink.List.Count, Is.LessThan(5), "the starts whose match touches the end are undecided");
        int before = sink.List.Count;
        stream.Feed("cx", ref sink);
        Assert.That(sink.List.Count, Is.GreaterThan(before));
        stream.Finish(ref sink);
        Assert.That(sink.List, Is.EqualTo(MsRun.Events(tree, "abcabcx", MsVariant.Public)));
    }

    /// <summary>
    /// R17 (i): what one stream retains, measured and not declared: the bytes that <c>Create</c> allocates (the object graph of the stream: everything it keeps is allocated there) and the bytes that every <c>Feed</c> of a match in flight of 10^3, 10^6 and 10^7
    /// symbols allocates (none), for chunks of 1, 4,096 and 2^20 symbols; the same figure whatever the chunk and the match; the managed heap delta of 400 streams is printed beside (it carries the noise of the collector).
    /// </summary>
    [Test]
    public void StreamRetainedState_IsMeasured()
    {
        using EsaSuffixTree tree = MsRun.Memory(new string('a', 10_000_100));
        var warm = new MsSumSink();
        using (MatchingStatisticsStream w = MatchingStatisticsStream.Create(tree)) w.Feed(new string('a', 5000), ref warm);
        var created = new List<long>();
        foreach (int match in new[] { 1_000, 1_000_000, 10_000_000 })
        {
            foreach (int chunk in new[] { 1, 4096, 1 << 20 })
            {
                char[] buffer = new char[Math.Min(chunk, match)];
                Array.Fill(buffer, 'a');
                var sink = new MsSumSink();
                long before = GC.GetAllocatedBytesForCurrentThread();
                MatchingStatisticsStream stream = MatchingStatisticsStream.Create(tree);
                long createBytes = GC.GetAllocatedBytesForCurrentThread() - before;
                before = GC.GetAllocatedBytesForCurrentThread();
                for (int fed = 0; fed < match; fed += buffer.Length) stream.Feed(buffer.AsSpan(0, Math.Min(buffer.Length, match - fed)), ref sink);
                long feedBytes = GC.GetAllocatedBytesForCurrentThread() - before;
                Assert.That(stream.Consumed, Is.EqualTo(match));
                Assert.That(sink.Starts, Is.Zero, "every start is still undecided: the match in flight reaches the end of what was fed");
                Assert.That(feedBytes, Is.Zero, $"feeding {match} symbols in chunks of {chunk}: no allocation");
                TestContext.Out.WriteLine($"S34-REPORT definition=stream-retained chunk={chunk} matchInFlight={match} createBytes={createBytes} feedBytes={feedBytes}");
                created.Add(createBytes);
                GC.KeepAlive(buffer);
                stream.Dispose();
            }
        }

        Assert.That(created.Max(), Is.EqualTo(created.Min()), "the object graph of a stream is the same whatever the chunk size and the match in flight");
        Assert.That(created.Max(), Is.LessThan(1024), "and it is a few hundred bytes, not a window of the query");
        // The heap delta is the whole test host's: whatever else it keeps between the two readings (48 KB seen on CI) is divided by the number of streams.
        const int count = 400;
        var streams = new MatchingStatisticsStream[count];
        long heapBefore = global::SuffixTree.Esa.Tests.External.HostMemory.SettledHeapBytes();
        for (int i = 0; i < count; i++)
        {
            streams[i] = MatchingStatisticsStream.Create(tree);
            streams[i].Feed(new string('a', 100_000), ref warm);
        }

        double perStream = (global::SuffixTree.Esa.Tests.External.HostMemory.SettledHeapBytes() - heapBefore) / (double)count;
        TestContext.Out.WriteLine($"S34-REPORT definition=stream-retained-heap streams={count} matchInFlight=100000 bytesPerStream={perStream:F0}");
        GC.KeepAlive(streams);
        Assert.That(perStream, Is.LessThan(1024));
        Assert.That(typeof(MatchingStatisticsStream).GetProperties().Select(p => p.Name), Does.Not.Contain("RetainedSymbols"), "a constant is not offered as a property");
    }

    /// <summary>R17 (ii): a <c>Feed</c> in steady state allocates nothing.</summary>
    [Test]
    public void Feed_AllocatesNothing_InSteadyState()
    {
        using EsaSuffixTree tree = MsRun.Memory(TextGenerator.Make(TextFamily.Random4, new SplitMix64(11), 5000));
        char[] chunk = QueryGenerator.Make(QueryKind.Window1Percent, tree.Index.Text, new SplitMix64(12), 2000).ToCharArray();
        using MatchingStatisticsStream stream = MatchingStatisticsStream.Create(tree);
        var sink = new MsSumSink();
        for (int i = 0; i < 2000; i++) stream.Feed(chunk, ref sink);
        var samples = new List<long>();
        for (int w = 0; w < 5; w++)
        {
            long before = GC.GetAllocatedBytesForCurrentThread();
            for (int i = 0; i < 2000; i++) stream.Feed(chunk, ref sink);
            samples.Add(GC.GetAllocatedBytesForCurrentThread() - before);
        }

        samples.Sort();
        TestContext.Out.WriteLine($"S34-REPORT definition=feed-allocation bytesPer2000Feeds={string.Join(',', samples)}");
        Assert.That(samples[2], Is.Zero, "the median window of 2,000 Feeds allocates 0 bytes");
    }
}
