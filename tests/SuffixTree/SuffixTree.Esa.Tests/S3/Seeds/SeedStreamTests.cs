using SuffixTree.Esa.Tests.S3.Ms;
using SuffixTree.Esa.Tests.S3.Strands;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>S3.5, rows R4 and R15: the chunked stream of seeds equals one call (with and without re-seeding, both strands), and what a stream retains is measured.</summary>
[TestFixture]
public class SeedStreamTests
{
    private const int CasesPerSize = 600;

    private static readonly int[] Sizes = [.. Enumerable.Range(1, 17), 23, 64, 100, 1000, 4096];

    /// <summary>The options of a chunk case: re-seeding off and on in turn, with a second occurrence bound every now and then.</summary>
    private static SeedOptions Options(int index, int minLength) => new(1 + (minLength / 3))
    {
        ReseedFactor = index % 2 == 0 ? 0 : 1.5,
        MinOccurrences = index % 9 == 4 ? 2 : 1,
        MaxOccurrences = index % 5 == 3 ? 1 : long.MaxValue,
    };

    [Test]
    public void ChunkedStream_EqualsOneCall_ForChunkSizes1To17()
    {
        var forwardCases = new List<(QueryCase Case, SeedOptions Options)>();
        int n = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, CasesPerSize, 100, 150)) forwardCases.Add((c, Options(n++, c.MinLength)));
        foreach (QueryCase c in LongMatches()) forwardCases.Add((c, Options(n++, c.MinLength)));
        var reverseCases = new List<(StrandCase Case, SeedOptions Options)>();
        foreach (StrandCase c in StrandSupport.Cases(false, S3Seeds.Default, 2 * CasesPerSize).Where(c => StrandSupport.FirstRefused(c.Alphabet, c.Query) < 0).Take(CasesPerSize))
            reverseCases.Add((c, Options(n++, c.MinLength)));

        var forward = forwardCases.Select(x =>
        {
            using EsaSuffixTree tree = MsRun.Memory(x.Case.Text);
            return SeedRun.Find(tree, x.Case.Query, x.Options);
        }).ToList();
        var reverse = reverseCases.Select(x =>
        {
            using EsaSuffixTree tree = MsRun.Memory(x.Case.Text);
            return SeedRun.Strands(tree, x.Case.Query, x.Options, StrandMode.Reverse, StrandAlphabet.Dna);
        }).ToList();
        EsaSuffixTree[] forwardTrees = [.. forwardCases.Select(x => MsRun.Memory(x.Case.Text))];
        EsaSuffixTree[] reverseTrees = [.. reverseCases.Select(x => MsRun.Memory(x.Case.Text))];
        var failures = new List<string>();
        long longerThanTheChunk = 0, reseeds = forward.Concat(reverse).Sum(l => (long)l.Count(s => s.IsReseed));
        foreach (int size in Sizes)
        {
            var forwardTally = new Tally();
            var reverseTally = new Tally();
            for (int i = 0; i < forwardCases.Count; i++)
            {
                (QueryCase c, SeedOptions options) = forwardCases[i];
                List<Seed> chunked = SeedRun.Chunked(forwardTrees[i], c.Query, options, size);
                forwardTally.Count(1, 1, chunked.Count);
                longerThanTheChunk += chunked.Count(s => s.Length > size);
                if (!chunked.SequenceEqual(forward[i])) forwardTally.Differ($"{c} {options} chunk {size}: [{SeedRun.Show(chunked)}] against [{SeedRun.Show(forward[i])}]");
            }

            for (int i = 0; i < reverseCases.Count; i++)
            {
                (StrandCase c, SeedOptions options) = reverseCases[i];
                List<Seed> chunked = SeedRun.Chunked(reverseTrees[i], c.Query, options, size, Strand.Reverse, StrandAlphabet.Dna);
                reverseTally.Count(1, 1, chunked.Count);
                if (!chunked.SequenceEqual(reverse[i])) reverseTally.Differ($"{c} {options} chunk {size}: [{SeedRun.Show(chunked)}] against [{SeedRun.Show(reverse[i])}]");
            }

            SeedRun.Report($"chunk-{size}-forward", "default", "memory", forwardTally);
            SeedRun.Report($"chunk-{size}-reverse", "default", "memory", reverseTally);
            if (forwardTally.First is not null) failures.Add(forwardTally.First);
            if (reverseTally.First is not null) failures.Add(reverseTally.First);
            Assert.That(forwardTally.Cases, Is.GreaterThanOrEqualTo(CasesPerSize), $"chunk size {size}");
            Assert.That(reverseTally.Cases, Is.GreaterThanOrEqualTo(CasesPerSize), $"chunk size {size}, reverse strand");
        }

        foreach (EsaSuffixTree tree in forwardTrees.Concat(reverseTrees)) tree.Dispose();
        TestContext.Out.WriteLine($"S35-REPORT definition=chunk-properties stage=default seedsLongerThanTheChunk={longerThanTheChunk} reseedsInTheOneCalls={reseeds}");
        Assert.That(failures, Is.Empty);
        Assert.That(longerThanTheChunk, Is.GreaterThan(1000), "matches longer than the chunk occur");
        Assert.That(reseeds, Is.GreaterThan(100), "re-seeds occur");
    }

    /// <summary>Queries whose matches are much longer than a chunk: the text itself, <c>a^n</c>, periodic texts, a text with a repeated block (so that long seeds are re-seeded across many chunks).</summary>
    private static IEnumerable<QueryCase> LongMatches()
    {
        var rng = new SplitMix64(3535);
        long index = 0;
        string block = S3Random.Word(rng, "ACGT", 40);
        string twice = block + "G" + S3Random.Word(rng, "ACGT", 60) + block + "T" + S3Random.Word(rng, "ACGT", 30);
        foreach (string text in new[] { new string('a', 300), string.Concat(Enumerable.Repeat("ab", 150)), twice, TextGenerator.Make(TextFamily.RepeatRich, new SplitMix64(99), 500), TextGenerator.Make(TextFamily.Fibonacci, rng, 400) })
        {
            foreach (string query in new[] { text, text[10..], text + text[..Math.Min(100, text.Length)], text[..(text.Length / 2)] + "c" + text[(text.Length / 2)..] })
            {
                foreach (int min in new[] { 1, 8, 24 }) yield return new QueryCase("long-match", index++, text, query, min);
            }
        }
    }

    [Test]
    public void ChunksOfLengthZero_AndAQueryOffset_ChangeNothingButTheStarts()
    {
        using EsaSuffixTree tree = MsRun.Memory("abracadabra_abracadabra");
        const string query = "xxcadabra_abraczzabra";
        var options = new SeedOptions(3) { ReseedFactor = 1.5 };
        List<Seed> one = SeedRun.Find(tree, query, options);
        using SeedStream stream = SeedStream.Create(tree, options, queryOffset: 1000);
        var sink = new SeedListSink([]);
        stream.Feed([], ref sink);
        foreach (char c in query)
        {
            stream.Feed([c], ref sink);
            stream.Feed([], ref sink);
        }

        stream.Finish(ref sink);
        Assert.That(one, Is.Not.Empty);
        Assert.That(one.Any(s => s.IsReseed), Is.True);
        Assert.That(sink.List, Is.EqualTo(one.Select(s => s with { QueryStart = s.QueryStart + 1000 })));
    }

    /// <summary>
    /// R15: the bytes of <c>Create</c>, the bytes a <c>Feed</c> allocates in steady state (re-seeding off: none) and the managed heap that live streams hold with a match in flight of 10^3 and 10^6 symbols, in chunks of 1, 4,096 and
    /// 2^20 symbols. No property of the stream states a constant.
    /// </summary>
    [Test]
    public void StreamRetainedState_IsMeasured()
    {
        using EsaSuffixTree tree = MsRun.Memory(new string('a', 1_000_100));
        var options = new SeedOptions(19);
        var warm = new SeedSumSink();
        using (SeedStream w = SeedStream.Create(tree, options)) w.Feed(new string('a', 5000), ref warm);
        var created = new List<long>();
        foreach (int match in new[] { 1_000, 1_000_000 })
        {
            foreach (int chunk in new[] { 1, 4096, 1 << 20 })
            {
                char[] buffer = new char[Math.Min(chunk, match)];
                Array.Fill(buffer, 'a');
                // three fresh streams, the least figure of each kind: a window can carry a one-off allocation of the tiered JIT on this thread (a per-call allocation would be in all three)
                long createBytes = long.MaxValue, feedBytes = long.MaxValue;
                for (int repeat = 0; repeat < 3; repeat++)
                {
                    var sink = new SeedSumSink();
                    long before = GC.GetAllocatedBytesForCurrentThread();
                    SeedStream stream = SeedStream.Create(tree, options);
                    createBytes = Math.Min(createBytes, GC.GetAllocatedBytesForCurrentThread() - before);
                    before = GC.GetAllocatedBytesForCurrentThread();
                    for (int fed = 0; fed < match; fed += buffer.Length) stream.Feed(buffer.AsSpan(0, Math.Min(buffer.Length, match - fed)), ref sink);
                    feedBytes = Math.Min(feedBytes, GC.GetAllocatedBytesForCurrentThread() - before);
                    Assert.That(stream.Consumed, Is.EqualTo(match));
                    Assert.That(sink.Seeds, Is.Zero, "every start is still undecided: the match in flight reaches the end of what was fed");
                    stream.Dispose();
                }

                Assert.That(feedBytes, Is.Zero, $"feeding {match} symbols in chunks of {chunk}: no allocation");
                TestContext.Out.WriteLine($"S35-REPORT definition=stream-retained reseed=0 chunk={chunk} matchInFlight={match} createBytes={createBytes} feedBytes={feedBytes}");
                created.Add(createBytes);
                GC.KeepAlive(buffer);
            }
        }

        Assert.That(created.Max(), Is.EqualTo(created.Min()), "the object graph of a stream is the same whatever the chunk size and the match in flight");
        Assert.That(created.Max(), Is.LessThan(1024), "and it is a few hundred bytes, not a window of the query");
        foreach (double reseed in new[] { 0.0, 1.5 })
        {
            const int count = 200;
            var streams = new SeedStream[count];
            var retained = options with { ReseedFactor = reseed };
            long heapBefore = global::SuffixTree.Esa.Tests.External.HostMemory.SettledHeapBytes();
            for (int i = 0; i < count; i++)
            {
                streams[i] = SeedStream.Create(tree, retained);
                streams[i].Feed(new string('a', 100_000), ref warm);
            }

            double perStream = (global::SuffixTree.Esa.Tests.External.HostMemory.SettledHeapBytes() - heapBefore) / (double)count;
            TestContext.Out.WriteLine($"S35-REPORT definition=stream-retained-heap reseed={reseed} streams={count} matchInFlight=100000 bytesPerStream={perStream:F0}");
            GC.KeepAlive(streams);
            // the heap delta carries the noise of the collector (a few KB over the streams); a kept window of the query would be 200,000 bytes a stream
            Assert.That(perStream, Is.LessThan(8192));
        }

        // with re-seeding, the state is what waits for its middle: every start of a^m against a^L X is a long seed; after L + L / 4 symbols about L / 4 of them are decided and none has had its middle decided, so all of them are pending
        foreach (int repeat in new[] { 200, 2_000, 20_000 })
        {
            using EsaSuffixTree repeats = MsRun.Memory(new string('a', repeat) + "X");
            const int count = 20;
            var streams = new SeedStream[count];
            string query = new('a', repeat + (repeat / 4));
            long heapBefore = global::SuffixTree.Esa.Tests.External.HostMemory.SettledHeapBytes();
            for (int i = 0; i < count; i++)
            {
                streams[i] = SeedStream.Create(repeats, new SeedOptions(19) { ReseedFactor = 1.5 });
                var seeds = new SeedSumSink();
                streams[i].Feed(query, ref seeds);
            }

            double perStream = (global::SuffixTree.Esa.Tests.External.HostMemory.SettledHeapBytes() - heapBefore) / (double)count;
            TestContext.Out.WriteLine($"S35-REPORT definition=stream-retained-pending repeat={repeat} streams={count} bytesPerStream={perStream:F0}");
            GC.KeepAlive(streams);
            Assert.That(perStream, Is.LessThan(8192 + (128.0 * repeat)), "at most one entry of 64 bytes per long seed that waits for its middle, in a ring that doubles");
        }

        Assert.That(typeof(SeedStream).GetProperties().Select(p => p.Name), Is.EquivalentTo(new[] { "Consumed" }), "no property states a constant retained size");
    }

    [Test]
    public void Feed_AllocatesNothing_InSteadyState_WhenReseedingIsOff()
    {
        using EsaSuffixTree tree = MsRun.Memory(TextGenerator.Make(TextFamily.Random4, new SplitMix64(11), 5000));
        char[] chunk = QueryGenerator.Make(QueryKind.Window1Percent, tree.Index.Text, new SplitMix64(12), 2000).ToCharArray();
        using SeedStream stream = SeedStream.Create(tree, new SeedOptions(8));
        var sink = new SeedSumSink();
        for (int i = 0; i < 2000; i++) stream.Feed(chunk, ref sink);
        var samples = new List<long>();
        for (int w = 0; w < 5; w++)
        {
            long before = GC.GetAllocatedBytesForCurrentThread();
            for (int i = 0; i < 2000; i++) stream.Feed(chunk, ref sink);
            samples.Add(GC.GetAllocatedBytesForCurrentThread() - before);
        }

        samples.Sort();
        TestContext.Out.WriteLine($"S35-REPORT definition=feed-allocation bytesPer2000Feeds={string.Join(',', samples)} seeds={sink.Seeds}");
        Assert.That(samples[2], Is.Zero, "the median window of 2,000 Feeds allocates 0 bytes");
        Assert.That(sink.Seeds, Is.GreaterThan(0));
    }

    /// <summary>
    /// A call of a finder allocates nothing, over a tree in memory and over a container (the navigator of the walk is made once, by the constructor), with re-seeding too while at most two middles wait; reads of a text with repeats, so that
    /// re-seeds happen.
    /// </summary>
    [TestCase(0.0)]
    [TestCase(1.5)]
    public void Find_AllocatesNothingPerCall_InMemoryAndOverAContainer(double reseed)
    {
        var rng = new SplitMix64(13);
        string block = S3Random.Word(rng, "ACGT", 400);
        // the block twice (a seed of a window of it occurs twice) and pieces of it a third time (so that the re-seed of the middle of a long seed finds something)
        string third = string.Concat(Enumerable.Range(0, 9).Select(i => string.Concat(block.AsSpan((40 * i) + 10, 24), S3Random.Word(rng, "ACGT", 7))));
        string text = block + S3Random.Word(rng, "ACGT", 4000) + block + third;
        string[] queries = [.. Enumerable.Range(0, 20).Select(i => QueryGenerator.Make(QueryKind.Window1Percent, block, new SplitMix64(100 + (ulong)i), 150))];
        using EsaSuffixTree memory = MsRun.Memory(text);
        using EsaSuffixTree mapped = StrandSupport.Container(text)!;
        foreach ((string backing, EsaSuffixTree tree) in new[] { ("memory", memory), ("container", mapped) })
        {
            var finder = new SeedFinder(tree, new SeedOptions(12) { ReseedFactor = reseed });
            SeedSumSink Sweep()
            {
                var sink = new SeedSumSink();
                for (int i = 0; i < 1000; i++) finder.Find(queries[i % queries.Length], ref sink);
                return sink;
            }

            SeedSumSink first = Sweep();
            var samples = new List<long>();
            for (int w = 0; w < 5; w++)
            {
                long before = GC.GetAllocatedBytesForCurrentThread();
                SeedSumSink again = Sweep();
                samples.Add(GC.GetAllocatedBytesForCurrentThread() - before);
                Assert.That(again.Seeds, Is.EqualTo(first.Seeds));
            }

            samples.Sort();
            var reseeds = new SeedListSink([]);
            foreach (string q in queries) finder.Find(q, ref reseeds);
            TestContext.Out.WriteLine($"S35-REPORT definition=find-allocation backing={backing} reseed={reseed} bytesPer1000Calls={string.Join(',', samples)} reseedsIn20Queries={reseeds.List.Count(s => s.IsReseed)}");
            Assert.That(samples[2], Is.Zero, $"{backing}: the median window of 1,000 calls allocates 0 bytes");
            Assert.That(first.Seeds, Is.GreaterThan(0));
            if (reseed > 0) Assert.That(reseeds.List.Count(s => s.IsReseed), Is.GreaterThan(0), "re-seeds occur in the queries");
        }
    }

    /// <summary>One finder shared by four threads gives each the answer of one thread.</summary>
    [Test]
    public void AFinderSharedByFourThreads_GivesTheAnswersOfOne()
    {
        var rng = new SplitMix64(17);
        string block = S3Random.Word(rng, "ACGT", 300);
        string text = block + S3Random.Word(rng, "ACGT", 3000) + block;
        string[] queries = [.. Enumerable.Range(0, 200).Select(i => QueryGenerator.Make(QueryKind.Window1Percent, text, new SplitMix64(500 + (ulong)i), 150))];
        using EsaSuffixTree memory = MsRun.Memory(text);
        using EsaSuffixTree mapped = StrandSupport.Container(text)!;
        foreach (EsaSuffixTree tree in new[] { memory, mapped })
        {
            var finder = new SeedFinder(tree, new SeedOptions(10) { ReseedFactor = 1.5 });
            List<Seed>[] one = [.. queries.Select(q =>
            {
                var sink = new SeedListSink([]);
                finder.Find(q, StrandMode.Both, StrandAlphabet.Dna, ref sink);
                return sink.List;
            })];
            int differences = 0;
            var threads = new Thread[4];
            for (int t = 0; t < threads.Length; t++)
            {
                threads[t] = new Thread(() =>
                {
                    for (int round = 0; round < 5; round++)
                    {
                        for (int i = 0; i < queries.Length; i++)
                        {
                            var sink = new SeedListSink([]);
                            finder.Find(queries[i], StrandMode.Both, StrandAlphabet.Dna, ref sink);
                            if (!sink.List.SequenceEqual(one[i])) Interlocked.Increment(ref differences);
                        }
                    }
                });
                threads[t].Start();
            }

            foreach (Thread thread in threads) thread.Join();
            Assert.That(differences, Is.Zero);
        }
    }
}
