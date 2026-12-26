using ProductMatch = SuffixTree.Esa.StrandMatch;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>A strand match sink that counts: what the walks of the strand layer produce, with no allocation of its own.</summary>
internal struct StrandMatchCountSink : IStrandMatchSink
{
    internal long Matches;

    public void Add(in ProductMatch match) => Matches += match.Length;
}

/// <summary>
/// Work package S3.7, row R8: <c>LongCount</c>, <c>Locate</c> and <c>ListDocuments</c> into spans of the caller and <c>CountDocuments</c> after the pass allocate 0 bytes per call after the first call (<c>GC.GetAllocatedBytesForCurrentThread</c>, the median of windows
/// in a no-GC region, as the strand layer's test), on a separated and on a legacy container (mapped) and in memory, all three strand modes, patterns of 1 to 300 letters; and the walks add nothing to the members that they call (row R18).
/// </summary>
[TestFixture]
public class CollectionAllocationTests
{
    private static readonly int[] Lengths = [1, 4, 8, 20, 64, 255, 256, 257, 300];
    private static readonly int[] LongLengths = [8, 12, 20, 64, 255, 256, 257, 300];

    private static AllocationReading Median(Action<int> body, int calls, int windows)
    {
        body(2_000);                                                                               // warm-up: the pool, the stamp state, the cached starts, the tiers
        AllocationReading[] readings = [.. Enumerable.Range(0, windows).Select(_ => AllocationMeter.Measure(() => body(calls)))];
        return readings.OrderBy(r => r.Bytes).ElementAt(windows / 2);
    }

    private static string RandomText(int length, ulong seed)
    {
        var rng = new SplitMix64(seed);
        return new string([.. Enumerable.Range(0, length).Select(_ => "ACGT"[rng.NextInt(4)])]);
    }

    private static string[] Cut(string text, int documents)
    {
        int size = text.Length / documents;
        return [.. Enumerable.Range(0, documents).Select(k => text.Substring(k * size, size))];
    }

    private static void AssertZero(CollectionIndex index, string text, string cell, int calls, int windows, bool count, bool allModes, params string[] extraPatterns)
    {
        var rng = new SplitMix64(0x5337_2001UL);
        string[] patterns = [.. (allModes ? Lengths : LongLengths).Select(m => text.AsSpan(rng.NextInt(text.Length - m), m).ToString()).Where(p => !p.Contains('#')), .. extraPatterns];
        var hits = new CollectionHit[40];
        var documents = new long[index.Documents.Count + 1];
        if (count) index.PrepareCounting();
        StrandMode[] modes = allModes ? CollectionChecks.Modes : [StrandMode.Both];
        long sink = 0;
        // one window holds the four members on the modes: the no-GC region of a window costs a collection, and a reading above zero is traced to its member by the Exhaustive twin
        Median(n =>
        {
            for (int i = 0; i < n; i++)
            {
                string pattern = patterns[i % patterns.Length];
                StrandMode mode = modes[i % modes.Length];
                sink += index.LongCount(pattern, mode, StrandAlphabet.Dna);
                sink += index.Locate(pattern, mode, StrandAlphabet.Dna, i & 7, hits);
                sink += index.ListDocuments(pattern, mode, StrandAlphabet.Dna, i & 3, documents);
                if (count) sink += index.CountDocuments(pattern, mode, StrandAlphabet.Dna);
            }
        }, calls, windows).AssertLessThan(1, $"{cell}: LongCount, Locate, ListDocuments{(count ? ", CountDocuments" : string.Empty)}");
        Assert.That(sink, Is.GreaterThan(0), "the calls found something");
    }

    internal static void Run(int calls, int windows, bool allModes)
    {
        string text = RandomText(12_000, 0x5337_2002UL);
        string[] docs = Cut(text, 40);
        using MemoryCollection separated = MemoryCollection.Of(docs, '#');
        using MemoryCollection legacy = MemoryCollection.Of(docs, null);
        using var dir = new TempDir();
        using ContainerCollection container = ContainerCollection.Of(dir, docs, '#', 3, "alloc-sep");
        using ContainerCollection legacyContainer = ContainerCollection.Of(dir, docs, null, 4, "alloc-leg");
        using MemoryCollection letterSeparated = MemoryCollection.Of(docs, 'R');
        using ContainerCollection letterContainer = ContainerCollection.Of(dir, docs, 'Y', 5, "alloc-letter");
        AssertZero(separated.Index, text, "separated, in memory", calls, windows, count: true, allModes);
        AssertZero(legacy.Index, text, "legacy, in memory", calls, windows, count: false, allModes);
        AssertZero(container.Index, text, "separated container", calls, windows, count: true, allModes);
        AssertZero(legacyContainer.Index, text, "legacy container", calls, windows, count: false, allModes);
        // the separator is a letter of the complement table: the patterns whose reverse complement holds it (Y for R, R for Y) are not searched on the reverse strand, and that costs no allocation
        AssertZero(letterSeparated.Index, text, "separated by R, in memory", calls, windows, count: true, allModes, "Y", "AY", "YC", "GYT");
        AssertZero(letterContainer.Index, text, "separated by Y, container", calls, windows, count: true, allModes, "R", "AR", "RC", "GRT");
    }

    [Test]
    public void CountLocateListingAndCounting_Allocate_0_BytesPerCall_AfterTheFirstCall() => Run(1_800, 1, allModes: false);

    [Test]
    public void TheWalks_AddNothingToTheMembersThatTheyCall()
    {
        string text = RandomText(20_000, 0x5337_2003UL);
        using MemoryCollection mc = MemoryCollection.Of(Cut(text, 40), '#');
        string query = string.Concat(text.AsSpan(5_000, 60), "ACGTACGT", text.AsSpan(9_000, 60));
        const int minLength = 12;
        const int calls = 300;
        long Per(Action body)
        {
            body();
            body();
            AllocationReading r = AllocationMeter.Measure(() => { for (int i = 0; i < calls; i++) body(); });
            if (!r.GcFree) Assert.Inconclusive("a collection ran in the window of the allocation reading");
            return r.Bytes / calls;
        }

        long memMember = Per(() => { var s = new StrandMatchCountSink(); mc.Tree.FindMaximalExactMatches(query, minLength, StrandMode.Both, StrandAlphabet.Dna, ref s); });
        long mem = Per(() => { var s = new MatchCountSink(); mc.Index.FindMaximalExactMatches(query, minLength, StrandMode.Both, StrandAlphabet.Dna, ref s); });
        long mumMember = Per(() => { var s = new StrandMatchCountSink(); mc.Tree.FindMaximalUniqueMatches(query, minLength, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Both, ref s); });
        long mum = Per(() => { var s = new MatchCountSink(); mc.Index.FindMaximalUniqueMatches(query, minLength, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Both, ref s); });
        long msMember = Per(() => { var t = new MsCountSink(); MatchingStatistics.Stream(mc.Tree, query, StrandMode.Both, StrandAlphabet.Dna, ref t); });
        long ms = Per(() => { var t = new MsCountSink(); mc.Index.StreamMatchingStatistics(query, StrandMode.Both, StrandAlphabet.Dna, ref t); });
        TestContext.Out.WriteLine($"S37-REPORT definition=WalkAllocation memMember={memMember} mem={mem} mumMember={mumMember} mum={mum} msMember={msMember} ms={ms} bytesPerCall");
        Assert.That(mem - memMember, Is.Zero, "the MEM walk of the collection adds nothing to the strand member");
        Assert.That(mum - mumMember, Is.Zero, "the MUM walk of the collection adds nothing to the strand member");
        Assert.That(ms - msMember, Is.Zero, "the matching statistics of the collection add nothing to the stream");
    }
}

/// <summary>A strand statistic sink that counts.</summary>
internal struct MsCountSink : IStrandMatchingStatisticsSink
{
    internal long Starts;

    public void Add(in StrandMatchingStatistic value) => Starts += value.Length;
}
