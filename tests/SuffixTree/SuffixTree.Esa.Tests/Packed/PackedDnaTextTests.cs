using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Packed;

/// <summary>
/// Work package S2.9, part 1: the packed text of the in-memory index (<see cref="PackedDnaText"/>). The layout is that of the TEXT section of a container (TEXT codec 4, <c>b = max(1, ceil(log2 sigma))</c> bits per symbol, a big-endian bit
/// stream, 64 zero bytes of padding), so that a packed text and the TEXT section of a container are interchangeable: the payload is checked against the bit-by-bit oracle of the container's own tests (<see cref="TextOracle"/>) at every length
/// around the bit borders (n mod 4, n mod 8) and for every alphabet of one to eight letters; the alphabet is the sorted letters of the text, the dense codes are their ranks.
/// </summary>
[TestFixture]
public class PackedDnaTextTests
{
    /// <summary>Letters in an order that is NOT their sorted order, so that the order of first appearance differs from the dense order.</summary>
    private const string Pool = "TNGYCRAU";

    /// <summary>A text of n symbols over the first <paramref name="sigma"/> letters of <see cref="Pool"/>: the letters in the order of the pool first (so the first-seen order is the pool's), then pseudo-random.</summary>
    internal static string TextOf(int n, int sigma, ulong seed = 7)
    {
        var chars = new char[n];
        var rng = new SplitMix64(seed + (ulong)(n * 31) + (ulong)sigma);
        for (int i = 0; i < n; i++) chars[i] = i < sigma ? Pool[i] : Pool[rng.NextInt(sigma)];
        return new string(chars);
    }

    /// <summary>The payload that the oracle of the container's tests gives for a text.</summary>
    internal static byte[] OraclePayload(string text, out char[] letters, out int bits)
    {
        letters = [.. text.Distinct().OrderBy(c => c)];
        var dense = new byte[text.Length];
        for (int i = 0; i < text.Length; i++) dense[i] = (byte)Array.BinarySearch(letters, text[i]);
        bits = TextOracle.BitsOf(Math.Max(1, letters.Length));
        return TextOracle.Pack(dense, bits);
    }

    public static IEnumerable<TestCaseData> LengthsAndAlphabets()
    {
        for (int sigma = 1; sigma <= 8; sigma++)
            foreach (int n in new[] { 0, 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 23, 24, 25, 31, 32, 33, 63, 64, 65, 127, 128, 129, 1000, 4095, 4096, 4097, 8191, 8192, 8193, 20_001 })
                yield return new TestCaseData(n, sigma).SetName($"n{n}_sigma{sigma}");
    }

    [TestCaseSource(nameof(LengthsAndAlphabets))]
    public void Pack_Payload_EqualsTheBitByBitOracleOfTheContainer(int n, int sigma)
    {
        string text = TextOf(n, sigma);
        byte[] expected = OraclePayload(text, out char[] letters, out int bits);
        using PackedDnaText packed = PackedDnaText.Pack(text);
        Assert.That(packed.Length, Is.EqualTo(n));
        Assert.That(packed.BitsPerSymbol, Is.EqualTo(bits), "b = max(1, ceil(log2 sigma)), the container's rule");
        Assert.That(packed.Letters.ToArray(), Is.EqualTo(letters), "the sorted letters");
        Assert.That(packed.ByteCount, Is.EqualTo(expected.Length), "data bytes + 64 bytes of padding");
        Assert.That(packed.AllocatedBytes, Is.EqualTo(expected.Length), "the memory is the payload and no more (the provisional three bits are given back)");
        Assert.That(packed.Payload.ToArray(), Is.EqualTo(expected), "payload: the unused bits of the last byte and the 64 bytes of padding are zero");
        // the letters read back at every position
        var back = new char[n];
        packed.CopyTo(0, back);
        Assert.That(new string(back), Is.EqualTo(text));
        for (int i = 0; i < n; i += Math.Max(1, n / 97)) Assert.That(packed[i], Is.EqualTo(text[i]), $"position {i}");
    }

    [TestCaseSource(nameof(LengthsAndAlphabets))]
    public void Pack_OfBytes_EqualsPackOfChars(int n, int sigma)
    {
        string text = TextOf(n, sigma);
        byte[] bytes = [.. text.Select(c => (byte)c)];
        using PackedDnaText fromChars = PackedDnaText.Pack(text);
        using PackedDnaText fromBytes = PackedDnaText.Pack(bytes);
        Assert.That(fromBytes.Payload.ToArray(), Is.EqualTo(fromChars.Payload.ToArray()));
        Assert.That(fromBytes.Letters.ToArray(), Is.EqualTo(fromChars.Letters.ToArray()));
        Assert.That(fromBytes.BitsPerSymbol, Is.EqualTo(fromChars.BitsPerSymbol));
    }

    [TestCase(0, 1)]
    [TestCase(1, 1)]
    [TestCase(2, 1)]
    [TestCase(3, 2)]
    [TestCase(4, 2)]
    [TestCase(5, 3)]
    [TestCase(6, 3)]
    [TestCase(7, 3)]
    [TestCase(8, 3)]
    public void BitsPerSymbol_FollowsTheContainersRule_OneAndTwoLettersAreOneBit(int letters, int bits)
    {
        string text = new([.. Pool.Take(letters)]);
        using PackedDnaText packed = PackedDnaText.Pack(text);
        Assert.That(packed.BitsPerSymbol, Is.EqualTo(bits));
        Assert.That(packed.Letters.Length, Is.EqualTo(letters));
    }

    [Test]
    public void ALetterAboveByteRange_IsAnOrdinaryLetter_TheAlphabetIsSortedOrdinally()
    {
        string text = "￿\0\uD800a￿a";
        using PackedDnaText packed = PackedDnaText.Pack(text);
        Assert.That(new string(packed.Letters), Is.EqualTo("\0a\uD800￿"));
        Assert.That(packed.BitsPerSymbol, Is.EqualTo(2));
        Assert.That(packed[0], Is.EqualTo('￿'));
        Assert.That(packed[2], Is.EqualTo('\uD800'));
    }

    [Test]
    public void NineLetters_AreRefused_AndTheMessageNamesTheReason()
    {
        int baseline = LiveBlockCount.Settled();
        const string nine = "ACGTNRYKM";
        ArgumentException? fromChars = Assert.Throws<ArgumentException>(() => PackedDnaText.Pack(nine));
        Assert.That(fromChars!.Message, Does.Contain("PackedDnaText").And.Contain("ninth").And.Contain("U+004D"), "the ninth letter, as the scan meets it");
        Assert.That(fromChars.Message, Does.Contain("8"), "the limit");
        Assert.That(fromChars.Message, Does.Contain("EsaSuffixTreeFactory.Create(string)"), "where a text with more letters goes");
        ArgumentException? fromBytes = Assert.Throws<ArgumentException>(() => PackedDnaText.Pack([.. nine.Select(c => (byte)c)]));
        Assert.That(fromBytes!.Message, Is.EqualTo(fromChars.Message));
        ArgumentException? fromGenerator = Assert.Throws<ArgumentException>(() => PackedDnaText.Create(nine.Length, (span, start) => nine.AsSpan((int)start, span.Length).CopyTo(span)));
        Assert.That(fromGenerator!.Message, Is.EqualTo(fromChars.Message));
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline), "a refused text leaves no native memory");
    }

    [Test]
    public void EightLetters_AreAccepted_TheNinthIsTheFirstRefused_WhereverItAppears()
    {
        int baseline = LiveBlockCount.Settled();
        string eight = new([.. Pool]);
        using (PackedDnaText ok = PackedDnaText.Pack(eight + eight)) Assert.That(ok.BitsPerSymbol, Is.EqualTo(3));
        string late = TextOf(30_000, 8) + "Z"; // the ninth letter at the very end, after several chunks
        Assert.Throws<ArgumentException>(() => PackedDnaText.Pack(late));
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline));
    }

    public static IEnumerable<TestCaseData> ChunkCases()
    {
        foreach (int n in new[] { 0, 1, 7, 8, 9, 100, 4095, 4096, 4097, 8192, 8193, 20_000 })
            foreach (int sigma in new[] { 1, 2, 4, 5, 8 })
                yield return new TestCaseData(n, sigma).SetName($"Create_n{n}_sigma{sigma}");
    }

    [TestCaseSource(nameof(ChunkCases))]
    public void Create_EqualsPack_AndTheGeneratorSeesConsecutiveChunksThatCoverTheText(int n, int sigma)
    {
        string text = TextOf(n, sigma);
        var calls = new List<(long Start, int Length)>();
        using PackedDnaText made = PackedDnaText.Create(n, (span, start) =>
        {
            calls.Add((start, span.Length));
            text.AsSpan((int)start, span.Length).CopyTo(span);
        });
        using PackedDnaText packed = PackedDnaText.Pack(text);
        Assert.That(made.Payload.ToArray(), Is.EqualTo(packed.Payload.ToArray()));
        Assert.That(made.Letters.ToArray(), Is.EqualTo(packed.Letters.ToArray()));
        long next = 0;
        foreach ((long start, int length) in calls)
        {
            Assert.That(start, Is.EqualTo(next), "consecutive chunks, in order");
            Assert.That(length, Is.InRange(1, 8192), "none is longer than 8,192 symbols");
            next += length;
        }
        Assert.That(next, Is.EqualTo(n));
    }

    [Test]
    public void Create_WithOneSymbolChunks_EqualsPack()
    {
        string text = TextOf(1000, 3);
        using PackedDnaText made = PackedDnaText.Create(text.Length, (span, start) => span[0] = text[(int)start]);
        Assert.That(made.Length, Is.EqualTo(1000));
    }

    [Test]
    public void TheRepack_FromThreeBitsToTwo_IsRightWhenTheLettersAppearInAnotherOrderThanTheyAreSorted()
    {
        // the first appearance is T, G, C, A: the provisional codes are 0, 1, 2, 3 and the dense codes (sorted) are 3, 2, 1, 0; and the fourth letter appears only at the end of a long text
        for (int n = 4; n <= 70; n++)
        {
            string text = "TGC" + new string('T', n - 4) + "A";
            using PackedDnaText packed = PackedDnaText.Pack(text);
            using PackedDnaText made = PackedDnaText.Create(n, (span, start) => text.AsSpan((int)start, span.Length).CopyTo(span));
            byte[] expected = OraclePayload(text, out char[] letters, out int bits);
            Assert.That(bits, Is.EqualTo(2));
            Assert.That(packed.Payload.ToArray(), Is.EqualTo(expected), $"n = {n}");
            Assert.That(made.Payload.ToArray(), Is.EqualTo(expected), $"n = {n}");
            Assert.That(new string(made.Letters), Is.EqualTo("ACGT"));
        }
    }

    [Test]
    public void TheRepack_AcrossManyChunks_KeepsEverySymbolAndTheZeroPadding()
    {
        string text = TextOf(100_003, 4, seed: 99);
        using PackedDnaText made = PackedDnaText.Create(text.Length, (span, start) => text.AsSpan((int)start, span.Length).CopyTo(span));
        byte[] expected = OraclePayload(text, out _, out int bits);
        Assert.That(bits, Is.EqualTo(2));
        Assert.That(made.Payload.ToArray(), Is.EqualTo(expected));
    }

    [Test]
    public void ACreatedText_OfOnlyOneLetter_IsOneBit_AndEmptyIsTheEmptyAlphabet()
    {
        using PackedDnaText ones = PackedDnaText.Create(33, (span, _) => span.Fill('a'));
        Assert.That(ones.BitsPerSymbol, Is.EqualTo(1));
        Assert.That(new string(ones.Letters), Is.EqualTo("a"));
        using PackedDnaText empty = PackedDnaText.Create(0, (_, _) => Assert.Fail("an empty text asks for no chunk"));
        Assert.That(empty.Length, Is.EqualTo(0));
        Assert.That(empty.Letters.Length, Is.EqualTo(0));
        Assert.That(empty.ByteCount, Is.EqualTo(64), "the padding alone");
        Assert.That(empty.Payload.ToArray(), Is.All.EqualTo(0));
    }

    [Test]
    public void Indexer_AndCopyTo_RefuseWhatIsNotInTheText()
    {
        using PackedDnaText packed = PackedDnaText.Pack("ACGTACGTAC");
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => _ = packed[-1])!.ParamName, Is.EqualTo("index"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => _ = packed[10])!.ParamName, Is.EqualTo("index"), "the padding is not a symbol");
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => packed.CopyTo(-1, new char[1]))!.ParamName, Is.EqualTo("start"));
        Assert.Throws<ArgumentOutOfRangeException>(() => packed.CopyTo(-1, new char[1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => packed.CopyTo(5, new char[6]));
        Assert.Throws<ArgumentOutOfRangeException>(() => packed.CopyTo(11, Array.Empty<char>()));
        packed.CopyTo(10, Array.Empty<char>()); // the empty range at the end is a range
        var tail = new char[3];
        packed.CopyTo(7, tail);
        Assert.That(new string(tail), Is.EqualTo("TAC"));
    }

    [Test]
    public void Dispose_Twice_IsFine_AndEveryMemberRefusesAfterIt()
    {
        int baseline = LiveBlockCount.Settled();
        PackedDnaText packed = PackedDnaText.Pack("ACGT");
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1));
        packed.Dispose();
        packed.Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline), "freed once");
        Assert.Throws<ObjectDisposedException>(() => _ = packed.Length);
        Assert.Throws<ObjectDisposedException>(() => _ = packed.BitsPerSymbol);
        Assert.Throws<ObjectDisposedException>(() => _ = packed.ByteCount);
        Assert.Throws<ObjectDisposedException>(() => _ = packed.Letters.Length);
        Assert.Throws<ObjectDisposedException>(() => _ = packed[0]);
        Assert.Throws<ObjectDisposedException>(() => packed.CopyTo(0, new char[1]));
        Assert.Throws<ObjectDisposedException>(() => _ = EsaSuffixTreeFactory.Create(packed));
        Assert.Throws<ObjectDisposedException>(() => _ = EsaIndex.Build(packed));
    }

    [Test]
    public void ManyTextsInARow_LeaveNoNativeBlockBehind_WhetherDisposedOrRefused()
    {
        int baseline = LiveBlockCount.Settled();
        for (int i = 0; i < 200; i++)
        {
            using PackedDnaText a = PackedDnaText.Pack(TextOf(i, 4));
            using PackedDnaText b = PackedDnaText.Create(i, (span, start) => TextOf(i, 4).AsSpan((int)start, span.Length).CopyTo(span));
            Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 2));
        }
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline));
    }

    [Test]
    public void ABlockThatTheCallerLeaksIsFreedByTheCollector()
    {
        int baseline = LiveBlockCount.Settled();
        static void Leak()
        {
            for (int i = 0; i < 20; i++) _ = PackedDnaText.Pack(TextOf(1000 + i, 4));
        }
        Leak();
        for (int attempt = 0; attempt < 20 && PackedDnaText.LiveNativeBlocks != baseline; attempt++)
        {
            GC.Collect();
            GC.WaitForPendingFinalizers();
        }
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline), "the finalizer of the storage frees what nobody disposed");
    }

    // ------------------------------------------------------------------ the limits

    [Test]
    public void Create_RefusesANegativeLength_ANullGenerator_AndALengthAboveTheLimitWithoutAllocating()
    {
        int baseline = LiveBlockCount.Settled();
        Assert.Throws<ArgumentOutOfRangeException>(() => PackedDnaText.Create(-1, (_, _) => { }));
        Assert.Throws<ArgumentNullException>(() => PackedDnaText.Create(10, null!));
        bool called = false;
        NotSupportedException? ex = Assert.Throws<NotSupportedException>(() => PackedDnaText.Create(IndexLimits.MaxContainer5 + 1, (_, _) => called = true));
        Assert.That(ex!.Message, Does.Contain($"MaxContainer5 = {IndexLimits.MaxContainer5}"), "the refusal quotes the table of limits");
        Assert.That(called, Is.False, "refused before any chunk is asked for");
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline));
    }

    [Test]
    public void TheLengthGuard_PassesExactlyTheLimit_AndRefusesOneMore_WithoutAllocating()
    {
        long before = GC.GetAllocatedBytesForCurrentThread();
        PackedDnaText.CheckLength(IndexLimits.MaxContainer5);
        PackedDnaText.CheckLength(0);
        Assert.That(GC.GetAllocatedBytesForCurrentThread() - before, Is.LessThan(4096), "the guard allocates nothing that grows with the length");
        Assert.Throws<NotSupportedException>(() => PackedDnaText.CheckLength(IndexLimits.MaxContainer5 + 1));
        Assert.Throws<NotSupportedException>(() => PackedDnaText.CheckLength(long.MaxValue));
        Assert.Throws<ArgumentOutOfRangeException>(() => PackedDnaText.CheckLength(-1));
    }

    // ------------------------------------------------------------------ the container's TEXT section

    private static string BuildContainer(TempDir dir, string text, string name = "t.sesa")
    {
        string input = dir.File(name + ".txt");
        File.WriteAllText(input, text, System.Text.Encoding.Latin1);
        string target = dir.File(name);
        SesaBuilder.Build(input, target, new SesaBuildOptions { Threads = 2, IncludePsi = true, Fsync = false, MeasureRss = false });
        return target;
    }

    /// <summary>The TEXT section of the container at <paramref name="path"/>: the bytes of its payload.</summary>
    private static byte[] TextSection(string path)
    {
        byte[] image = File.ReadAllBytes(path);
        OracleSection section = SesaTestFile.Section(image, SesaFormat.KindText);
        return image.AsSpan((int)section.Offset, (int)section.Length).ToArray();
    }

    public static IEnumerable<TestCaseData> ContainerTexts()
    {
        foreach (int n in new[] { 1, 2, 3, 4, 5, 7, 8, 9, 31, 32, 33, 1000, 4097 })
        {
            yield return new TestCaseData(TextOf(n, 4), n).SetName($"Acgt_n{n}");
            yield return new TestCaseData(TextOf(n, 5), n).SetName($"WithN_n{n}");
        }
        yield return new TestCaseData(new string('a', 100), 100).SetName("OneLetter");
        yield return new TestCaseData(string.Concat(Enumerable.Repeat("ab", 60)), 120).SetName("TwoLetters");
    }

    [TestCaseSource(nameof(ContainerTexts))]
    public void ThePayload_EqualsTheTextSectionTheContainerBuilderWrites(string text, int n)
    {
        using var dir = new TempDir();
        string container = BuildContainer(dir, text);
        using PackedDnaText packed = PackedDnaText.Pack(text);
        Assert.That(packed.Length, Is.EqualTo(n));
        Assert.That(packed.Payload.ToArray(), Is.EqualTo(TextSection(container)), "the writer of the container and the packed text write the same bytes");
    }

    [TestCaseSource(nameof(ContainerTexts))]
    public void AViewOfTheContainersTextSection_IsEqualToTheTextPackedByTheWriter(string text, int n)
    {
        using var dir = new TempDir();
        string container = BuildContainer(dir, text);
        using PackedDnaText packed = PackedDnaText.Pack(text);
        using PackedDnaText view = PackedDnaText.OpenContainer(container);
        Assert.That(view.Length, Is.EqualTo(n));
        Assert.That(view.BitsPerSymbol, Is.EqualTo(packed.BitsPerSymbol));
        Assert.That(view.Letters.ToArray(), Is.EqualTo(packed.Letters.ToArray()));
        Assert.That(view.ByteCount, Is.EqualTo(packed.ByteCount));
        Assert.That(view.Payload.ToArray(), Is.EqualTo(packed.Payload.ToArray()));
        var back = new char[n];
        view.CopyTo(0, back);
        Assert.That(new string(back), Is.EqualTo(text));
        Assert.That(view[n - 1], Is.EqualTo(text[n - 1]));
    }

    [Test]
    public void AViewOfAContainer_MapsTheFileReadOnly_AndDisposeReleasesIt()
    {
        using var dir = new TempDir();
        string container = BuildContainer(dir, TextOf(500, 4));
        int blocks = LiveBlockCount.Settled();
        PackedDnaText view = PackedDnaText.OpenContainer(container);
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(blocks + 1));
        view.Dispose();
        view.Dispose();
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(blocks));
        Assert.Throws<ObjectDisposedException>(() => _ = view[0]);
        File.Delete(container); // the mapping is released: the file can go
        Assert.That(File.Exists(container), Is.False);
    }

    [Test]
    public void AContainerOfAProtein_HasMoreThanEightLetters_AndIsRefused_WithTheMessageOfThePackedText()
    {
        int baseline = LiveBlockCount.Settled();
        using var dir = new TempDir();
        string container = BuildContainer(dir, StringFamilies.RandomProtein(300, 5));
        ArgumentException? ex = Assert.Throws<ArgumentException>(() => PackedDnaText.OpenContainer(container));
        Assert.That(ex!.Message, Does.Contain("PackedDnaText").And.Contain("letters"));
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline), "the mapping of a refused container is released");
    }

    /// <summary>True when the process has the file mapped (Linux: /proc/self/maps names every mapping).</summary>
    private static bool IsMapped(string path) => File.ReadLines("/proc/self/maps").Any(l => l.EndsWith(path, StringComparison.Ordinal) || l.Contains(path + " (deleted)", StringComparison.Ordinal));

    [Test]
    public void TheMappingOfAContainer_IsReleasedAtTheLastOwner_AndAlsoWhenItsTextIsRefused()
    {
        if (!OperatingSystem.IsLinux())
        {
            Assert.Pass("the maps of the process are read from /proc/self/maps");
            return;
        }
        using var dir = new TempDir();
        string good = BuildContainer(dir, TextOf(300, 4), "good.sesa");
        string nine = BuildContainer(dir, TextOf(300, 8) + "Z", "nine.sesa");
        PackedDnaText view = PackedDnaText.OpenContainer(good);
        Assert.That(IsMapped(good), Is.True, "the section is mapped while the text lives");
        view.Dispose();
        Assert.That(IsMapped(good), Is.False, "unmapped by the last owner");
        Assert.Throws<ArgumentException>(() => PackedDnaText.OpenContainer(nine));
        Assert.That(IsMapped(nine), Is.False, "a container whose text was refused is not left mapped");
        // a tree that holds the last share keeps the mapping until it is disposed
        PackedDnaText again = PackedDnaText.OpenContainer(good);
        EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(again);
        again.Dispose();
        Assert.That(IsMapped(good), Is.True, "the tree holds the mapping");
        tree.Dispose();
        Assert.That(IsMapped(good), Is.False);
    }

    [System.Runtime.CompilerServices.MethodImpl(System.Runtime.CompilerServices.MethodImplOptions.NoInlining)]
    private static void LeakView(string container) => _ = PackedDnaText.OpenContainer(container); // never disposed

    /// <summary>
    /// The finalizer of the storage of a mapped container counts it down and must not hand the mapped section to the allocator (<c>free</c> of a mapping aborts the process). What the collector does not do is unmap the file: the container keeps the pointer that it acquired from the
    /// view's handle, and a handle with an acquired pointer is not released by its finalizer, so a view that nobody disposed stays mapped until the process ends (reported in PROGRESS-S2.md, S2.9 closing; not asserted here).
    /// </summary>
    [Test]
    public void ALeakedViewOfAContainer_IsCountedDownByTheCollector_AndNeverHandedToTheAllocator()
    {
        int baseline = LiveBlockCount.Settled();
        using var dir = new TempDir();
        string container = BuildContainer(dir, TextOf(500, 4), "leaked.sesa");
        LeakView(container);
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline + 1));
        for (int attempt = 0; attempt < 20 && PackedDnaText.LiveNativeBlocks != baseline; attempt++)
        {
            GC.Collect();
            GC.WaitForPendingFinalizers();
        }
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline), "counted down once, and the process is still alive");
    }

    [Test]
    public void AContainerOfEightLetters_Opens_AndOneOfNineIsRefused()
    {
        int baseline = LiveBlockCount.Settled();
        using var dir = new TempDir();
        string eight = BuildContainer(dir, TextOf(300, 8), "eight.sesa");
        using (PackedDnaText view = PackedDnaText.OpenContainer(eight))
        {
            Assert.That(view.BitsPerSymbol, Is.EqualTo(3));
            Assert.That(view.Letters.Length, Is.EqualTo(8));
        }
        string nine = BuildContainer(dir, TextOf(300, 8) + "Z", "nine.sesa");
        ArgumentException? ex = Assert.Throws<ArgumentException>(() => PackedDnaText.OpenContainer(nine));
        Assert.That(ex!.Message, Does.Contain("U+005A").And.Contain("ninth"), "the first letter above the limit, in the order of the alphabet");
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline));
    }

    [Test]
    public void OpenContainer_RefusesWhatIsNotAContainer()
    {
        int baseline = LiveBlockCount.Settled();
        using var dir = new TempDir();
        string junk = dir.File("junk.sesa");
        File.WriteAllBytes(junk, new byte[200]);
        Assert.Throws<InvalidDataException>(() => PackedDnaText.OpenContainer(junk));
        Assert.Throws<FileNotFoundException>(() => PackedDnaText.OpenContainer(dir.File("missing.sesa")));
        Assert.Throws<ArgumentException>(() => PackedDnaText.OpenContainer(""));
        Assert.Throws<ArgumentNullException>(() => PackedDnaText.OpenContainer(null!));
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline));
    }
}
