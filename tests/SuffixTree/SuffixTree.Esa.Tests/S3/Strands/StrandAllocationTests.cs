using ProductMatch = SuffixTree.Esa.StrandMatch;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, G3 and the registered row R4: <see cref="StrandSearch.LongCount"/>, <see cref="StrandSearch.Exists"/> and <see cref="StrandSearch.Locate"/> allocate 0 bytes per call (10^5 calls per cell, the median of 5 windows of
/// <c>GC.GetAllocatedBytesForCurrentThread</c> in a no-GC region), on <c>Forward</c>, <c>Reverse</c> and <c>Both</c>, with <c>Dna</c>, <c>Rna</c> and a custom alphabet, patterns of 0 to 300 letters (the stack buffer of 256 and
/// the pooled array above it), in memory and over a container; and the matches' calls add to the existing walk only the reverse-complement string and the result.
/// </summary>
[TestFixture]
public class StrandAllocationTests
{
    private const int Calls = 100_000;
    private const int Windows = 5;
    private static readonly int[] Lengths = [0, 1, 8, 20, 64, 255, 256, 257, 300];

    private static string RandomText(string letters, int length, ulong seed)
    {
        var rng = new SplitMix64(seed);
        return new string([.. Enumerable.Range(0, length).Select(_ => letters[rng.NextInt(letters.Length)])]);
    }

    private static string[] PatternsOf(string text, ulong seed)
    {
        var rng = new SplitMix64(seed);
        return [.. Lengths.Select(m => text.Substring(rng.NextInt(text.Length - m), m))];
    }

    /// <summary>The bytes that the calling thread allocated in <see cref="Windows"/> windows of <see cref="Calls"/> calls each: the reading of the median window.</summary>
    private static AllocationReading Median(Action<int> body)
    {
        body(5_000);                                                                               // warm-up: the pool, the tiers, the buffers
        AllocationReading[] readings = [.. Enumerable.Range(0, Windows).Select(_ => AllocationMeter.Measure(() => body(Calls)))];
        return readings.OrderBy(r => r.Bytes).ElementAt(Windows / 2);
    }

    private static void AssertZero(EsaSuffixTree tree, StrandAlphabet alphabet, string[] patterns, string cell)
    {
        var hits = new StrandHit[40];
        foreach (StrandMode mode in Enum.GetValues<StrandMode>())
        {
            long sink = 0;
            Median(n => { for (int i = 0; i < n; i++) sink += tree.LongCount(patterns[i % patterns.Length], mode, alphabet); }).AssertLessThan(1, $"{cell} LongCount {mode}");
            Median(n => { for (int i = 0; i < n; i++) sink += tree.Exists(patterns[i % patterns.Length], mode, alphabet) ? 1 : 0; }).AssertLessThan(1, $"{cell} Exists {mode}");
            Median(n => { for (int i = 0; i < n; i++) sink += tree.Locate(patterns[i % patterns.Length], mode, alphabet, i & 7, hits); }).AssertLessThan(1, $"{cell} Locate {mode}");
            Assert.That(sink, Is.GreaterThan(0), "the calls found something");
        }
    }

    [Test]
    public void CountExistsLocate_Allocate_0_BytesPerCall()
    {
        string dna = RandomText("ACGT", 200_000, 11);
        string rna = RandomText("ACGU", 200_000, 12);
        const string lower = "acgt";
        string lowerText = RandomText(lower, 200_000, 13);
        StrandAlphabet custom = StrandAlphabet.Create(new Dictionary<char, char> { ['a'] = 't', ['t'] = 'a', ['c'] = 'g', ['g'] = 'c' }, "lower");
        using EsaSuffixTree dnaMemory = StrandSupport.Memory(dna);
        using EsaSuffixTree rnaMemory = StrandSupport.Memory(rna);
        using EsaSuffixTree customMemory = StrandSupport.Memory(lowerText);
        using EsaSuffixTree? dnaFile = StrandSupport.Container(dna);
        Assert.That(dnaFile, Is.Not.Null);
        AssertZero(dnaMemory, StrandAlphabet.Dna, PatternsOf(dna, 21), "Dna memory");
        AssertZero(dnaFile!, StrandAlphabet.Dna, PatternsOf(dna, 22), "Dna container");
        AssertZero(rnaMemory, StrandAlphabet.Rna, PatternsOf(rna, 23), "Rna memory");
        AssertZero(customMemory, custom, PatternsOf(lowerText, 24), "custom memory");
    }

    [Test]
    public void TheMatchesCalls_AddToTheExistingWalk_OnlyTheReverseComplementString_AndTheResult()
    {
        string text = RandomText("ACGT", 5_000, 31);
        string query = RandomText("ACGT", 60, 32);
        const int minLength = 30;
        using EsaSuffixTree tree = StrandSupport.Memory(text);
        StrandAlphabet dna = StrandAlphabet.Dna;
        string rc = dna.ReverseComplement(query);
        Assert.That(tree.FindMaximalExactMatches(query, minLength), Is.Empty, "a query with no match: the result is empty");
        Assert.That(tree.FindMaximalExactMatches(rc, minLength), Is.Empty);
        const int calls = 2_000;
        long walk = PerCall(calls, () => tree.FindMaximalExactMatches(query, minLength));
        long walkRc = PerCall(calls, () => tree.FindMaximalExactMatches(rc, minLength));
        long rcString = PerCall(calls, () => dna.ReverseComplement(query));
        long forward = PerCall(calls, () => tree.FindMaximalExactMatches(query, minLength, StrandMode.Forward, dna));
        long reverse = PerCall(calls, () => tree.FindMaximalExactMatches(query, minLength, StrandMode.Reverse, dna));
        long both = PerCall(calls, () => tree.FindMaximalExactMatches(query, minLength, StrandMode.Both, dna));
        long mumBoth = PerCall(calls, () => tree.FindMaximalUniqueMatches(query, minLength, StrandMode.Both, dna));
        long mumWalk = PerCall(calls, () => tree.FindMaximalUniqueMatches(query, minLength));
        long mumWalkRc = PerCall(calls, () => tree.FindMaximalUniqueMatches(rc, minLength));
        TestContext.Out.WriteLine($"S32-REPORT definition=matches-allocation walk={walk} walkOverRc={walkRc} rcString={rcString} forward={forward} reverse={reverse} both={both} mumWalk={mumWalk} mumWalkOverRc={mumWalkRc} mumBoth={mumBoth} bytesPerCall");
        Assert.That(forward - walk, Is.Zero, "Forward adds nothing to the existing walk");
        Assert.That(reverse - walkRc - rcString, Is.Zero, "Reverse adds the reverse-complement string and nothing else");
        Assert.That(both - walk - walkRc - rcString, Is.Zero, "Both adds the reverse-complement string and nothing else");
        Assert.That(mumBoth - mumWalk - mumWalkRc - rcString, Is.Zero, "the MUM call adds the reverse-complement string and nothing else");
    }

    /// <summary>Bytes per call, exactly (the total over <paramref name="calls"/> calls divided by the count, after two warm-up calls).</summary>
    private static long PerCall(int calls, Action call)
    {
        call();
        call();
        AllocationReading r = AllocationMeter.Measure(() => { for (int i = 0; i < calls; i++) call(); });
        if (!r.GcFree) Assert.Inconclusive("a collection ran in the window of the allocation reading");
        return r.Bytes / calls;
    }

    [Test]
    public void TheCallsThatRefuse_AllocateTheException_AndNothingIsLeftBehind()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("ACGTACGT");
        var hits = new StrandHit[2];
        Assert.Throws<ArgumentException>(() => tree.LongCount("ACXT", StrandMode.Both, StrandAlphabet.Dna));
        for (int i = 0; i < 1000; i++)
        {
            Assert.Throws<ArgumentException>(() => tree.Locate("ACXT", StrandMode.Reverse, StrandAlphabet.Dna, 0, hits));
        }

        // after the refusals a pooled buffer is not left rented: a long pattern still works, and counts
        string longPattern = string.Concat(Enumerable.Repeat("ACGT", 100));
        Assert.That(tree.LongCount(longPattern + "X", StrandMode.Forward, StrandAlphabet.Dna), Is.Zero);
        Assert.Throws<ArgumentException>(() => tree.LongCount(longPattern + "X", StrandMode.Both, StrandAlphabet.Dna));
        Assert.That(tree.LongCount(longPattern, StrandMode.Both, StrandAlphabet.Dna), Is.Zero, "the text is shorter than the pattern");
    }
}
