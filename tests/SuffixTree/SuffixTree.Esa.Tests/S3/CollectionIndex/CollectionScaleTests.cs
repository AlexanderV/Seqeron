using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.S3.Ms;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>
/// Work package S3.7, row R9 (the survivors of the mutation audit): two behaviours that the small oracle cases of the package never reach, each on an input that is small for the machine but large for the code: an answer of more than 1,024 strings of the k-common pass (the
/// candidate buffers grow and are compacted), and a page of more than 2^20 hits (the pages of the locate calls are taken in chunks of 2^20, the hits widened in place).
/// </summary>
[TestFixture]
public class CollectionScaleTests
{
    [Test]
    public void KCommon_WithAnAnswerOfMoreThanThe1024FirstCandidates_IsTheSetOfTheBlocks()
    {
        var rng = new SplitMix64(0x5337_2001UL);
        var blocks = new SortedSet<string>(StringComparer.Ordinal);
        while (blocks.Count < 2048)
        {
            var letters = new char[11];
            for (int i = 0; i < letters.Length; i++) letters[i] = rng.NextInt(2) == 0 ? 'A' : 'G';
            blocks.Add(new string(letters));
        }

        string[] ordered = [.. blocks];
        string first = string.Join('T', ordered);
        string[] shuffled = [.. ordered.OrderBy(_ => rng.Next())];
        string second = string.Join('C', shuffled);
        string[] documents = [first, second];
        using MemoryCollection c = MemoryCollection.Of(documents, '#');
        KCommonSubstrings k = c.Index.KCommon();
        Assert.That(k.Length(2), Is.EqualTo(11), "a run of A and G is a block: T and C are in one document each");
        Assert.That(k.Substrings(2), Is.EqualTo(ordered), "the 2,048 blocks, sorted ordinally");
        Assert.That(k.Length(1), Is.EqualTo(first.Length));
        Assert.That(k.Substrings(1), Is.EqualTo(new[] { first, second }.Order(StringComparer.Ordinal).ToArray()), "both documents are the longest");
        Assert.That(k.Substrings(2), Is.EqualTo(global::SuffixTree.SuffixTree.FindLongestCommonSubstrings(documents, 2)), "the longest common substrings of Core");
    }

    [Test]
    public void APageOfMoreThanOneChunkOfHits_IsEveryHitOnce_ForALocateCallAndForTheOccurrencesOfAnEvent()
    {
        const int PerDocument = 530_000;
        using MemoryCollection c = MemoryCollection.Of([new string('A', PerDocument), new string('A', PerDocument)], '#');
        long total = 2L * PerDocument;
        Assert.That(c.Index.LongCount("A", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(total));
        var hits = new CollectionHit[total];
        Assert.That(c.Index.Locate("A", StrandMode.Forward, StrandAlphabet.Dna, 0, hits), Is.EqualTo(total), "one page of 1,200,000 hits: two chunks");
        AssertEveryOffsetOnce(hits, PerDocument);

        var page = new CollectionHit[1_000];
        long skip = (1L << 20) - 400;
        Assert.That(c.Index.Locate("A", StrandMode.Forward, StrandAlphabet.Dna, skip, page), Is.EqualTo(page.Length), "a page across the end of the first chunk");
        var whole = new CollectionHit[total];
        Assert.That(c.Index.Locate("A", StrandMode.Forward, StrandAlphabet.Dna, 0, whole), Is.EqualTo(total));
        Assert.That(page, Is.EqualTo(whole.AsSpan((int)skip, page.Length).ToArray()), "the same hits as the same range of the whole page");

        var events = new List<StrandMatchingStatistic>();
        var sink = new MsStrandListSink(events);
        c.Index.StreamMatchingStatistics("A", StrandMode.Forward, StrandAlphabet.Dna, ref sink);
        StrandMatchingStatistic statistic = events.Single(e => e.Length == 1);
        var occurrences = new CollectionHit[total];
        Assert.That(c.Index.Locate(statistic, 0, occurrences), Is.EqualTo(total), "the occurrences of an event, in two chunks");
        AssertEveryOffsetOnce(occurrences, PerDocument);
        var tail = new CollectionHit[1_000];
        Assert.That(c.Index.Locate(statistic, skip, tail), Is.EqualTo(tail.Length));
        Assert.That(tail, Is.EqualTo(occurrences.AsSpan((int)skip, tail.Length).ToArray()), "the same hits as the same range of the whole page");
    }

    [Test]
    public void ALegacyCount_OverASliceOfMillionsOfOccurrences_ReadsTheBorderZones_NotTheSlice()
    {
        // two documents of 2,000,000 equal letters, nothing between them: the slice of "AA" holds 3,999,999 occurrences, one of them across the border. The count reads the
        // m - 1 = 1 position of the zone of the one border and subtracts the occurrences that cross it; scanning the slice would read 4 million positions (about 100 ms on the machine
        // of the measurements). No hook in the product counts the reads, so the proxy is the clock, with a margin of three orders of magnitude: the median of 7 calls.
        const int Length = 2_000_000;
        using MemoryCollection legacy = MemoryCollection.Of([new string('A', Length), new string('A', Length)], null);
        Assert.That(legacy.Index.LongCount("AA", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(2L * (Length - 1)), "the occurrence across the border is not a hit");
        Assert.That(legacy.Index.LongCount("AAA", StrandMode.Both, StrandAlphabet.Dna), Is.EqualTo(2L * (Length - 2)), "Both counts the strands: the reverse complement of AAA is TTT, which is not in the text");
        var times = new double[7];
        for (int i = 0; i < times.Length; i++)
        {
            long t0 = System.Diagnostics.Stopwatch.GetTimestamp();
            long count = legacy.Index.LongCount("AAAAA", StrandMode.Forward, StrandAlphabet.Dna);
            times[i] = System.Diagnostics.Stopwatch.GetElapsedTime(t0).TotalMilliseconds;
            Assert.That(count, Is.EqualTo(2L * (Length - 4)));
        }

        Array.Sort(times);
        TestContext.Out.WriteLine(string.Create(System.Globalization.CultureInfo.InvariantCulture, $"S37-REPORT definition=LegacyCountOverASlice slice=3999996 median_ms={times[3]:F3} max_ms={times[6]:F3}"));
        Assert.That(times[3], Is.LessThan(30.0), "a count that reads the border zones takes microseconds; a scan of the slice takes tens of milliseconds more");
    }

    [Test]
    public void TheCountingPassAndTheKCommonPass_AreRight_AtTheEdgesOfTheBlocksOf512Ranks()
    {
        // the passes read the suffix array in blocks of 512 ranks, the last block carrying the sentinel: a text of 1, 4, 511 .. 514, 1025 and 1537 letters (separators counted) ends just before, on and after a block
        var rng = new SplitMix64(0x5337_2002UL);
        var tally = new Tally();
        foreach (int n in new[] { 1, 4, 511, 512, 513, 514, 1025, 1537 })
        {
            foreach (int documents in n % 512 == 1 ? new[] { 1, 3 } : new[] { 1 })
            {
                int letters = n - (documents - 1);
                if (letters < documents - 1) continue;
                var lengths = new int[documents];
                for (int d = 0; d < documents; d++) lengths[d] = letters / documents;
                lengths[0] += letters - lengths.Sum();
                string[] docs = [.. lengths.Select(l => S3Random.Word(rng, "ACGT", l))];
                using MemoryCollection mc = MemoryCollection.Of(docs, '#');
                Assert.That(mc.Layout.Text.Length, Is.EqualTo(n));
                var patterns = new List<string>();
                foreach (string d in docs)
                {
                    for (int at = 0; at < d.Length && patterns.Count < 24; at += 7 + rng.NextInt(60))
                    {
                        for (int len = 1; len <= 4 && at + len <= d.Length; len++) patterns.Add(d.Substring(at, len));
                    }
                }

                patterns.AddRange(["A", "C", "G", "T", "AC", "GT", "CA", "TT"]);
                CollectionChecks.ListingAndCounting(tally, mc.Index, mc.Layout, patterns, 0, $"n = {n}, {documents} documents");
                CollectionChecks.KCommon(tally, mc.Index, docs, againstCore: true, $"n = {n}, {documents} documents");
            }
        }

        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThan(16));
    }

    private static void AssertEveryOffsetOnce(CollectionHit[] hits, int perDocument)
    {
        var seen = new bool[2 * perDocument];
        foreach (CollectionHit hit in hits)
        {
            Assert.That(hit.Length, Is.EqualTo(1));
            Assert.That(hit.Strand, Is.EqualTo(Strand.Forward));
            Assert.That(hit.Offset, Is.InRange(0L, perDocument - 1L));
            int at = (int)((hit.Document * perDocument) + hit.Offset);
            Assert.That(seen[at], Is.False, $"the hit ({hit.Document}, {hit.Offset}) is given twice");
            seen[at] = true;
        }

        Assert.That(seen, Is.All.True, "every letter of both documents is a hit");
    }
}
