using System.Reflection;
using SuffixTree.Persistent;
using SuffixTree.Esa.Tests.Facade;
using SuffixTree.Esa.Tests.TestSupport;
using UkkonenTree = global::SuffixTree.SuffixTree;

namespace SuffixTree.Esa.Tests.Packed;

/// <summary>
/// Work package S2.9, part 1: the in-memory index built from a <see cref="PackedDnaText"/> (no managed string, no <see cref="PreparedText"/> of one byte per symbol) against the index of the string path. The suffix array, the LCP array
/// (kind, escapes, every entry), every child-table layout (the raw cells) and the statistics must be identical; the answers of the tree built on top (<see cref="EsaSuffixTreeFactory.Create(PackedDnaText)"/>) equal the definitions and the oracles
/// on every member of <see cref="ISuffixTree"/>.
/// </summary>
[TestFixture]
public class PackedIndexTests
{
    private static readonly ChildLayoutKind[] Layouts = [ChildLayoutKind.Tagged, ChildLayoutKind.Packed, ChildLayoutKind.Reference3];

    /// <summary>Texts of at most eight letters: hand-made, the adversarial families, a repeat that gives LCP values above 255 and above 65,535, and text with N.</summary>
    public static IEnumerable<(string Name, string Text)> Corpus()
    {
        foreach (string text in new[]
        {
            "", "A", "AA", "AC", "CA", "ACGT", "TGCA", "ACGTACGT", "AAAAAAAA", "ACACACAC", "GATTACA", "TTTTTTTTTT", "ACGTNNNNACGT", "NNNN", "ACGTRYKM", "banana", "mississippi", "abracadabra",
            "aababbab", "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA", "TGCATGCATGCATGCATTGCATGCATGCATGCA",
        })
            yield return ($"hand '{text}'", text);

        foreach (int n in new[] { 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65, 100, 255, 256, 257, 1000, 4097, 20_000 })
        {
            yield return ($"dna n={n}", StringFamilies.RandomDna(n, (ulong)n));
            yield return ($"dna+N n={n}", WithN(StringFamilies.RandomDna(n, (ulong)n + 1)));
            yield return ($"two letters n={n}", StringFamilies.Random(n, 2, (ulong)n + 2));
            yield return ($"three letters n={n}", StringFamilies.Random(n, 3, (ulong)n + 3));
        }

        foreach (var (name, text) in StringFamilies.Adversarial(1200, 5).Concat(StringFamilies.Adversarial(70, 6)).Concat(StringFamilies.Adversarial(9, 7)))
            if (text.Distinct().Count() <= PackedDnaText.MaxLetters) yield return ($"{name} n={text.Length}", text);

        string block = StringFamilies.RandomDna(400, 99);
        yield return ("repeat 400 x 5, LCP above 255", block + block + block + block + block + "ACGT");
        yield return ("a^70000, LCP above 65535", new string('a', 70_000));
        yield return ("(ab)^35000", string.Concat(Enumerable.Repeat("ab", 35_000)));
        string big = StringFamilies.RandomDna(40_000, 4242);
        yield return ("a block of 40000 twice, LCP 40000", big + big);
    }

    private static string WithN(string dna)
    {
        char[] c = dna.ToCharArray();
        for (int i = 3; i < c.Length; i += 7) c[i] = 'N';
        return new string(c);
    }

    public static IEnumerable<TestCaseData> CorpusCases() => Corpus().Select(c => new TestCaseData(c.Text).SetName("Corpus_" + c.Name));

    /// <summary>The raw arrays of the child table's layout (the fields are private).</summary>
    internal static List<Array> ChildArrays(ChildTable table)
    {
        object layout = table.Kind switch
        {
            ChildLayoutKind.Tagged => table.Tagged,
            ChildLayoutKind.Packed => table.Packed,
            _ => table.Reference3,
        };
        var arrays = new List<Array>();
        foreach (FieldInfo f in layout.GetType().GetFields(BindingFlags.NonPublic | BindingFlags.Instance).OrderBy(f => f.Name, StringComparer.Ordinal))
            if (f.GetValue(layout) is Array a) arrays.Add(a);
        return arrays;
    }

    private static void AssertSameIndex(EsaIndex expected, EsaIndex actual, string context)
    {
        Assert.That(actual.TextLength, Is.EqualTo(expected.TextLength), context);
        Assert.That(actual.SuffixArray, Is.EqualTo(expected.SuffixArray), $"SA: {context}");
        Assert.That(actual.Lcp.Kind, Is.EqualTo(expected.Lcp.Kind), $"LCP kind: {context}");
        Assert.That(actual.Lcp.OverflowCount, Is.EqualTo(expected.Lcp.OverflowCount), $"LCP escapes: {context}");
        Assert.That(actual.Lcp.ToArray(), Is.EqualTo(expected.Lcp.ToArray()), $"LCP: {context}");
        Assert.That(actual.Child.Kind, Is.EqualTo(expected.Child.Kind), context);
        List<Array> a = ChildArrays(actual.Child), e = ChildArrays(expected.Child);
        Assert.That(a, Has.Count.EqualTo(e.Count), context);
        for (int i = 0; i < e.Count; i++) Assert.That(a[i], Is.EqualTo(e[i]), $"CHILD array {i} ({expected.Child.Kind}): {context}");
        Assert.That(actual.Statistics, Is.EqualTo(expected.Statistics), $"statistics: {context}");
        Assert.That(actual.IsMapped, Is.False, "an index in memory");
    }

    [TestCaseSource(nameof(CorpusCases))]
    public void Build_FromAPackedText_EqualsTheStringPath_SaLcpChildAndStatistics(string text)
    {
        using PackedDnaText packed = PackedDnaText.Pack(text);
        foreach (ChildLayoutKind layout in Layouts)
            AssertSameIndex(EsaIndex.Build(text, layout), EsaIndex.Build(packed, layout), $"layout {layout}, n = {text.Length}");
        AssertSameIndex(EsaIndex.Build(text), EsaIndex.Build(packed), "the default layout");
    }

    [Test]
    public void Build_FromAGeneratedText_EqualsTheStringPath()
    {
        string text = StringFamilies.RandomDna(50_000, 17) + "N" + StringFamilies.RandomDna(100, 18);
        using PackedDnaText packed = PackedDnaText.Create(text.Length, (span, start) => text.AsSpan((int)start, span.Length).CopyTo(span));
        AssertSameIndex(EsaIndex.Build(text), EsaIndex.Build(packed), "a generated text");
    }

    [Test]
    public void TheIndexOfAPackedText_HasNoString_AndNoPreparedText()
    {
        using PackedDnaText packed = PackedDnaText.Pack("ACGTACGT");
        EsaIndex index = EsaIndex.Build(packed);
        Assert.Throws<NotSupportedException>(() => _ = index.Text);
        Assert.Throws<NotSupportedException>(() => _ = index.Prepared);
        Assert.That(index.TextView.IsPacked, Is.True, "the text view reads the packed memory");
        Assert.That(index.TextView.Length, Is.EqualTo(8));
        Assert.That(new string(Enumerable.Range(0, 8).Select(i => index.TextView[i]).ToArray()), Is.EqualTo("ACGTACGT"));
    }

    [Test]
    public void WithLayout_OnAnIndexOfAPackedText_GivesTheLayoutOfTheStringPath()
    {
        string text = StringFamilies.RandomDna(3000, 5);
        using PackedDnaText packed = PackedDnaText.Pack(text);
        EsaIndex index = EsaIndex.Build(packed, ChildLayoutKind.Tagged);
        foreach (ChildLayoutKind layout in Layouts)
            AssertSameIndex(EsaIndex.Build(text, layout), index.WithLayout(layout), $"WithLayout {layout}");
    }

    // ------------------------------------------------------------------ the answers

    [TestCaseSource(nameof(CorpusCases))]
    public void Search_OnTheIndex_EqualsTheStringPath_IncludingLettersThatAreNotInTheText(string text)
    {
        using PackedDnaText packed = PackedDnaText.Pack(text);
        EsaIndex reference = EsaIndex.Build(text);
        EsaIndex index = EsaIndex.Build(packed);
        var patterns = new List<string>(FacadeChecks.Patterns(text, 5)) { "", "Z", text + "Z", "Z" + text, "￿", "AZ", "ZA" };
        if (text.Length > 0) patterns.Add(text);
        if (text.Length > 1) patterns.Add(text[1..] + text[0]);
        foreach (string pattern in patterns)
        {
            Assert.That(index.Contains(pattern), Is.EqualTo(reference.Contains(pattern)), $"Contains '{pattern}'");
            Assert.That(index.CountOccurrences(pattern), Is.EqualTo(reference.CountOccurrences(pattern)), $"Count '{pattern}'");
            Assert.That(index.LongCount(pattern), Is.EqualTo(reference.LongCount(pattern)), $"LongCount '{pattern}'");
            Assert.That(index.FindAllOccurrences(pattern), Is.EqualTo(reference.FindAllOccurrences(pattern)), $"FindAll '{pattern}'");
            if (pattern.Length == 0) continue; // the empty pattern has no interval
            bool found = index.TryMatch(pattern.AsSpan(), out long lo, out long hi);
            bool expectedFound = reference.TryMatch(pattern.AsSpan(), out long elo, out long ehi);
            Assert.That(found, Is.EqualTo(expectedFound), $"TryMatch '{pattern}'");
            if (expectedFound) Assert.That((lo, hi), Is.EqualTo((elo, ehi)), $"interval of '{pattern}'");
        }
    }

    private static bool Fits(string text) => text.Distinct().Count() <= PackedDnaText.MaxLetters;

    private static EsaSuffixTree PackedTree(string text) => PackedTrees.Of(text);

    public static IEnumerable<TestCaseData> FacadeCases()
    {
        foreach (string text in new[]
        {
            "", "a", "aa", "ab", "ba", "aba", "abab", "banana", "mississippi", "abracadabra", "aaaaaaaaaa", "abababababab", "abcabxabcd", "xabxac", "GATTACAGATTACA", "ACGTACGTTACGT", "ACGTNNACGTNN", "a$b$",
            "\uD800a\uD800", "\0￿\0", "aabaabaaabaabaaab",
        })
            yield return new TestCaseData(text).SetName("Named_" + FacadeChecks.Short(text).Replace('\0', '0'));
        foreach (var (name, text) in StringFamilies.Adversarial(150, 3).Where(t => Fits(t.Text)))
            yield return new TestCaseData(text).SetName("Family_" + name);
        foreach (int n in new[] { 1, 2, 3, 4, 5, 8, 13 })
            foreach (var (name, text) in StringFamilies.Adversarial(n, 11).Where(t => Fits(t.Text)))
                yield return new TestCaseData(text).SetName($"Small_{name}_{n}");
    }

    [TestCaseSource(nameof(FacadeCases))]
    public void TheTree_OfAPackedText_AnswersEveryMemberOfTheContractAsTheOraclesDo(string text)
    {
        using EsaSuffixTree tree = PackedTree(text);
        using var v6 = PersistentSuffixTreeFactory.CreatePersistent(new StringTextSource(text));
        FacadeChecks.CheckEverything(tree, UkkonenTree.Build(text), v6, text, 5, "[packed text]", 5);
    }

    [Test]
    public void TheTree_OfRandomPackedTexts_EqualsTheTreeOfTheString_OnEveryMember()
    {
        var rng = new SplitMix64(31337);
        for (int i = 0; i < 40; i++)
        {
            int n = rng.NextInt(300);
            string text = i % 3 == 0 ? WithN(StringFamilies.RandomDna(n, rng.Next())) : StringFamilies.Random(n, new[] { 1, 2, 3, 4, 4, 8 }[rng.NextInt(6)], rng.Next());
            using EsaSuffixTree tree = PackedTree(text);
            using EsaSuffixTree reference = EsaSuffixTree.Build(text);
            FacadeChecks.CheckAgainstTree(tree, reference, "string path", text, $"random {i} n={n}");
        }
    }

    [Test]
    public void TheTreeOfALargerPackedText_EqualsTheStringTree_OnTheTraverseEventStream()
    {
        string text = StringFamilies.RandomDna(30_000, 8) + StringFamilies.RandomDna(2000, 9);
        using EsaSuffixTree tree = PackedTree(text);
        using EsaSuffixTree reference = EsaSuffixTree.Build(text);
        FacadeChecks.CheckAgainstTree(tree, reference, "string path", text, "30 kbp");
        Assert.That(tree.NodeCount, Is.EqualTo(reference.NodeCount));
        Assert.That(tree.LongestRepeatedSubstring(), Is.EqualTo(reference.LongestRepeatedSubstring()));
        Assert.That(tree.Text.ToString(), Is.EqualTo(text));
    }

    // ------------------------------------------------------------------ memory

    [Test]
    public void Build_FromAPackedText_AllocatesNoPreparedText_AndOnlyTheIndexOnTheManagedHeap()
    {
        const int n = 2_000_000;
        string text = StringFamilies.RandomDna(n, 3);
        using PackedDnaText packed = PackedDnaText.Pack(text);
        _ = EsaIndex.Build(packed); // JIT and caches
        _ = EsaIndex.Build(text);
        long before = GC.GetAllocatedBytesForCurrentThread();
        EsaIndex fromPacked = EsaIndex.Build(packed);
        long packedBytes = GC.GetAllocatedBytesForCurrentThread() - before;
        before = GC.GetAllocatedBytesForCurrentThread();
        EsaIndex fromString = EsaIndex.Build(text);
        long stringBytes = GC.GetAllocatedBytesForCurrentThread() - before;
        GC.KeepAlive(fromPacked);
        GC.KeepAlive(fromString);
        // SA 4 + LCP 1 + CHILD 4 per symbol: 9 B/char; the string path adds the PreparedText, one byte per symbol
        Assert.That(packedBytes, Is.LessThan((long)(9.05 * n)), $"{packedBytes / (double)n:F3} B/char on the managed heap from a packed text");
        Assert.That(stringBytes, Is.GreaterThan((long)(9.9 * n)), $"{stringBytes / (double)n:F3} B/char from the string: the control of this test");
        Assert.That(stringBytes - packedBytes, Is.GreaterThan((long)(0.9 * n)).And.LessThan((long)(1.1 * n)), "the difference is the PreparedText of one byte per symbol");
    }

    private static PackedDnaText PackedOf(int n) => PackedDnaText.Pack(StringFamilies.RandomDna(n, 4));

    /// <summary>Builds in a frame of its own, so that the slot holds the only reference to the index; returns the bytes of the native text.</summary>
    [System.Runtime.CompilerServices.MethodImpl(System.Runtime.CompilerServices.MethodImplOptions.NoInlining)]
    private static long BuildOverPackedText(int n, EsaIndex?[] slot)
    {
        PackedDnaText packed = PackedOf(n);
        EsaIndex index = EsaIndex.Build(packed);
        packed.Dispose(); // the index keeps its own lease on the native text
        slot[0] = index;
        return index.TextView.Reader.Length * index.TextView.Reader.Bits / 8 + 64;
    }

    [Test]
    public void TheIndexOfAPackedText_RetainsNineAndAQuarterBytesPerSymbol_WithTheSourceReleased()
    {
        const int n = 1_000_000;
        // What the heaps lose when an index is let go, its arrays and its small objects, by the collector's own record: the running total (GC.GetTotalMemory) also
        // moves with what other threads of the test host allocate between the readings, by more than the margin of either bound. The median of five indexes,
        // because one difference can still meet objects that such a thread creates or drops between the two collections.
        var samples = new long[5];
        long nativeText = 0;
        for (int round = 0; round < samples.Length; round++)
        {
            int blocks = LiveBlockCount.Settled();
            var slot = new EsaIndex?[1];
            nativeText = BuildOverPackedText(n, slot);
            Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(blocks + 1), "the text is still alive, owned by the index");
            long held = global::SuffixTree.Esa.Tests.External.HostMemory.SettledRecordedBytes();
            slot[0] = null;
            samples[round] = held - global::SuffixTree.Esa.Tests.External.HostMemory.SettledRecordedBytes();
        }

        Array.Sort(samples);
        long retained = samples[samples.Length / 2];
        Assert.That(retained, Is.InRange((long)(8.99 * n), (long)(9.03 * n)), $"managed bytes retained: {retained / (double)n:F3} B/char (SA 4 + LCP 1 + CHILD 4); samples {string.Join(' ', samples)}");
        Assert.That(nativeText, Is.InRange((long)(0.25 * n), (long)(0.25 * n) + 64));
        Assert.That(retained + nativeText, Is.LessThan((long)(9.26 * n) + 64), "9.25 B/char with the text");
    }

    // ------------------------------------------------------------------ the lifetime of the text under a tree

    [Test]
    public void TheTree_KeepsItsText_WhenTheCallerDisposesTheirs_AndFreesItWithTheTree()
    {
        int baseline = LiveBlockCount.Settled();
        PackedDnaText packed = PackedDnaText.Pack("ACGTACGTAC");
        EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(packed);
        packed.Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1), "the tree holds the block");
        Assert.That(tree.CountOccurrences("ACG"), Is.EqualTo(2));
        Assert.That(tree.Text.ToString(), Is.EqualTo("ACGTACGTAC"));
        tree.Dispose();
        tree.Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline), "freed when the last owner let go");
        Assert.Throws<ObjectDisposedException>(() => tree.CountOccurrences("A"));
        Assert.Throws<ObjectDisposedException>(() => _ = tree.Text);
    }

    [Test]
    public void TheTree_KeepsItsShare_WhenTheCallerDisposesTheirTextMoreThanOnce_AndANewTreeOfADisposedTextIsRefused()
    {
        int baseline = LiveBlockCount.Settled();
        PackedDnaText packed = PackedDnaText.Pack("ACGTACGTAC");
        EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(packed);
        packed.Dispose();
        packed.Dispose();
        packed.Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1), "three disposals of the handle give back one share, the tree's is still there");
        Assert.That(tree.CountOccurrences("ACG"), Is.EqualTo(2));
        // the memory is alive (the tree holds it), but the handle is disposed: no new tree, no lease
        Assert.Throws<ObjectDisposedException>(() => EsaSuffixTreeFactory.CreateEsa(packed));
        Assert.Throws<ObjectDisposedException>(() => EsaIndex.Build(packed));
        Assert.That(tree.CountOccurrences("ACG"), Is.EqualTo(2), "a refused lease took no share");
        tree.Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline));
    }

    [Test]
    public void TheTree_FreesTheTextAtItsDisposal_EvenWhenTheCallerStillHoldsTheirs()
    {
        int baseline = LiveBlockCount.Settled();
        using PackedDnaText packed = PackedDnaText.Pack("ACGTACGTAC");
        EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(packed);
        tree.Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1), "the caller's handle still owns the block");
        Assert.That(packed[0], Is.EqualTo('A'), "the caller's text is intact after the tree went");
    }

    [Test]
    public void ManyTreesOverOneText_ShareIt_AndEachReleasesItsShare()
    {
        int baseline = LiveBlockCount.Settled();
        var trees = new List<EsaSuffixTree>();
        PackedDnaText packed = PackedDnaText.Pack(StringFamilies.RandomDna(500, 1));
        for (int i = 0; i < 5; i++) trees.Add(EsaSuffixTreeFactory.CreateEsa(packed));
        packed.Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1), "one block for six owners");
        for (int i = 0; i < 4; i++) trees[i].Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1));
        Assert.That(trees[4].LeafCount, Is.EqualTo(500));
        trees[4].Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline));
    }

    [Test]
    public void ADisposeThatArrivesInsideACall_LetsTheCallComplete_AndNoCallReadsFreedMemory()
    {
        string text = StringFamilies.RandomDna(20_000, 11);
        int baseline = LiveBlockCount.Settled();
        for (int round = 0; round < 20; round++)
        {
            EsaSuffixTree tree = PackedTree(text);
            var failures = new List<Exception>();
            using var start = new ManualResetEventSlim();
            Thread[] readers = [.. Enumerable.Range(0, 3).Select(t => new Thread(() =>
            {
                start.Wait();
                try
                {
                    for (int i = 0; i < 400; i++) _ = tree.CountOccurrences(text.AsSpan((i * 31 + t) % 19_000, 12).ToString());
                }
                catch (ObjectDisposedException)
                {
                    // the tree went: a call that starts after the disposal says so; a call in flight completed with its answer
                }
                catch (Exception ex)
                {
                    lock (failures) failures.Add(ex);
                }
            }))];
            foreach (Thread t in readers) t.Start();
            start.Set();
            for (int spin = 0; spin < round * 40; spin++) Thread.Yield();
            tree.Dispose();
            foreach (Thread t in readers) t.Join();
            Assert.That(failures, Is.Empty, $"round {round}");
        }
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline));
    }

    [Test]
    public void ConcurrentReaders_OfOnePackedTree_AgreeWithTheStringTree()
    {
        string text = StringFamilies.RandomDna(60_000, 13);
        using EsaSuffixTree tree = PackedTree(text);
        using EsaSuffixTree reference = EsaSuffixTree.Build(text);
        var errors = new List<string>();
        Parallel.For(0, 4, t =>
        {
            for (int i = 0; i < 1500; i++)
            {
                string p = text.AsSpan((i * 97 + t * 1013) % 59_000, 4 + (i % 9)).ToString();
                int a = tree.CountOccurrences(p), b = reference.CountOccurrences(p);
                if (a != b) lock (errors) errors.Add($"'{p}': {a} against {b}");
            }
        });
        Assert.That(errors, Is.Empty);
    }

    // ------------------------------------------------------------------ the limits of the in-memory build

    [Test]
    public void Build_RefusesAPackedTextAboveTheInMemoryLimit_WithTheTextOfTheTable_BeforeAnyAllocation()
    {
        using PackedDnaText tooLong = PackedDnaText.Zeroed(IndexLimits.MaxInMemoryText + 1, "a");
        long before = GC.GetAllocatedBytesForCurrentThread();
        NotSupportedException? ex = Assert.Throws<NotSupportedException>(() => EsaIndex.Build(tooLong));
        Assert.That(ex!.Message, Does.Contain($"MaxInMemoryText = {IndexLimits.MaxInMemoryText}"));
        Assert.That(GC.GetAllocatedBytesForCurrentThread() - before, Is.LessThan(1 << 20), "refused before the suffix array is allocated");
        Assert.Throws<NotSupportedException>(() => EsaSuffixTreeFactory.Create(tooLong));
    }

    [Test]
    public void ThePackedGuard_OfTheInMemoryBuild_PassesExactlyTheLimit()
    {
        long before = GC.GetAllocatedBytesForCurrentThread();
        EsaIndex.CheckPackedLength(IndexLimits.MaxInMemoryText);
        Assert.That(GC.GetAllocatedBytesForCurrentThread() - before, Is.LessThan(4096));
        Assert.Throws<NotSupportedException>(() => EsaIndex.CheckPackedLength(IndexLimits.MaxInMemoryText + 1));
    }

    // ------------------------------------------------------------------ the closing tests of the audit (S2.9 closing): the guards and the shares of EsaIndex, read at the level of the index

    /// <summary>
    /// The refusal of a packed text above the limit is a <see cref="NotSupportedException"/> of the table of limits whatever the length: SA-IS repeats the check, so a length that still fits an <c>int</c> cannot tell the guard of <see cref="EsaIndex.Build(PackedDnaText, ChildLayoutKind?)"/> from
    /// the guard of the kernel, but a length above 2^31 can: without the guard the cast to <c>int</c> of the build is the first thing to refuse it, with an <see cref="OverflowException"/> that no caller is told about. Zero pages only (nothing of the text is touched).
    /// </summary>
    [TestCase(2_147_483_591L)] // MaxInMemoryText + 1
    [TestCase(2_147_483_648L)] // int.MaxValue + 1
    [TestCase(4_294_967_296L)] // 2^32
    public void Build_AboveTheInMemoryLimit_IsNotSupported_AtAnyLengthAndNeverAnOverflow(long length)
    {
        Assert.That(length, Is.GreaterThan(IndexLimits.MaxInMemoryText));
        int baseline = LiveBlockCount.Settled();
        PackedDnaText tooLong = PackedDnaText.Zeroed(length, "a");
        long before = GC.GetAllocatedBytesForCurrentThread();
        NotSupportedException? ex = Assert.Throws<NotSupportedException>(() => EsaIndex.Build(tooLong));
        Assert.That(ex!.Message, Does.Contain($"MaxInMemoryText = {IndexLimits.MaxInMemoryText}").And.Contain(length.ToString(System.Globalization.CultureInfo.InvariantCulture)));
        Assert.That(GC.GetAllocatedBytesForCurrentThread() - before, Is.LessThan(1 << 20), "refused before anything that grows with the text is allocated");
        Assert.Throws<NotSupportedException>(() => EsaSuffixTreeFactory.CreateEsa(tooLong));
        tooLong.Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline));
    }

    /// <summary>A build that is refused (or fails) gives the lease back: the caller's disposal then frees the block at once, not when the collector finds the leaked share.</summary>
    [Test]
    public void ARefusedBuild_GivesItsLeaseBack_SoTheCallersDisposalFreesTheBlockAtOnce()
    {
        int baseline = LiveBlockCount.Settled();
        PackedDnaText tooLong = PackedDnaText.Zeroed(IndexLimits.MaxInMemoryText + 1, "a");
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1));
        for (int i = 0; i < 3; i++)
        {
            Assert.Throws<NotSupportedException>(() => EsaIndex.Build(tooLong));
            Assert.Throws<NotSupportedException>(() => EsaSuffixTreeFactory.CreateEsa(tooLong));
        }
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1), "the handle still owns the block");
        tooLong.Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline), "six refused builds took no share that is still held: the block is gone with the handle, without a collection");
        GC.KeepAlive(tooLong);
    }

    /// <summary><see cref="EsaIndex.ReleasePackedText"/> gives back one share, once, however often it is called (the tree calls it when its last reader has left, and a second call must not take the share of the handle or of another tree).</summary>
    [Test]
    public void ReleasePackedText_GivesBackOneShare_WhateverTheNumberOfCalls()
    {
        int baseline = LiveBlockCount.Settled();
        PackedDnaText packed = PackedDnaText.Pack("ACGTACGTAC");
        EsaIndex first = EsaIndex.Build(packed);
        EsaIndex second = EsaIndex.Build(packed);
        first.ReleasePackedText();
        first.ReleasePackedText();
        first.ReleasePackedText();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1), "the handle and the second index still hold the block");
        Assert.That(packed[3], Is.EqualTo('T'), "the caller's text is intact");
        Assert.That(second.TextView.Reader.Symbol(3), Is.EqualTo(3u), "the second index reads its text");
        packed.Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1), "the second index holds the last share");
        Assert.That(second.TextView.Reader.Symbol(3), Is.EqualTo(3u));
        second.ReleasePackedText();
        second.ReleasePackedText();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline), "freed once, by the last share");
    }

    [Test]
    public void HoldsPackedText_IsTrueUntilTheShareIsGivenBack_AndFalseForAnIndexThatNeverHeldOne()
    {
        int baseline = LiveBlockCount.Settled();
        using PackedDnaText packed = PackedDnaText.Pack("ACGTACGTAC");
        EsaIndex index = EsaIndex.Build(packed);
        Assert.That(index.HoldsPackedText, Is.True);
        index.ReleasePackedText();
        Assert.That(index.HoldsPackedText, Is.False, "the share has gone back");
        index.ReleasePackedText();
        Assert.That(index.HoldsPackedText, Is.False);
        EsaIndex ofString = EsaIndex.Build("ACGTACGTAC");
        Assert.That(ofString.HoldsPackedText, Is.False, "the index of a string has no packed text");
        ofString.ReleasePackedText(); // nothing to give back
        Assert.That(ofString.HoldsPackedText, Is.False);
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1), "the caller's handle");
    }

    /// <summary>The index that <see cref="EsaIndex.WithLayout"/> makes shares the arrays and the text: it takes a share of the text of its own (so that it outlives the index it was made from), and the share of a text that is gone cannot be taken.</summary>
    [Test]
    public void WithLayout_HoldsAShareOfItsOwn_AndRefusesAnIndexWhoseTextIsGone()
    {
        int baseline = LiveBlockCount.Settled();
        string text = StringFamilies.RandomDna(500, 8);
        PackedDnaText packed = PackedDnaText.Pack(text);
        EsaIndex original = EsaIndex.Build(packed);
        EsaIndex relaid = original.WithLayout(original.Child.Kind == ChildLayoutKind.Reference3 ? ChildLayoutKind.Tagged : ChildLayoutKind.Reference3);
        Assert.That(relaid.HoldsPackedText, Is.True);
        Assert.That(relaid.SuffixArray, Is.SameAs(original.SuffixArray), "the arrays are shared");
        packed.Dispose();
        original.ReleasePackedText();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1), "the relaid index holds the block on its own");
        for (int i = 0; i < text.Length; i += 37) Assert.That(relaid.TextView.Reader.Symbol(i), Is.EqualTo((uint)"ACGT".IndexOf(text[i])), "the relaid index reads its text after the original index and the handle have let go");
        EsaIndex second = relaid.WithLayout(ChildLayoutKind.Packed);
        relaid.ReleasePackedText();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1), "and so does the one made from it");
        second.ReleasePackedText();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline), "freed by the last share");
        ObjectDisposedException? ex = Assert.Throws<ObjectDisposedException>(() => original.WithLayout(ChildLayoutKind.Tagged));
        Assert.That(ex!.Message, Does.Contain("released"), "an index whose text is gone is not given a new layout");
        Assert.Throws<ObjectDisposedException>(() => relaid.WithLayout(ChildLayoutKind.Tagged));
    }
}

/// <summary>The tree of a text through its packed text (the engine "esa-packed-text" of the conformance suites).</summary>
internal static class PackedTrees
{
    /// <summary>The tree of <paramref name="text"/> (at most eight letters); the packed text is disposed here, the tree keeps its own lease on it.</summary>
    internal static EsaSuffixTree Of(string text)
    {
        using PackedDnaText packed = PackedDnaText.Pack(text);
        return EsaSuffixTreeFactory.CreateEsa(packed);
    }
}
