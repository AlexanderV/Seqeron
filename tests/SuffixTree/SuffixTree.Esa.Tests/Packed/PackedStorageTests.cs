using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Packed;

/// <summary>
/// The memory of a packed text (<see cref="PackedStorage"/>: owners, the last one frees, the finalizer frees what nobody released and never frees twice), the builder that makes it (<see cref="PackedTextBuilder"/>: the counts that it checks), and the readers of the
/// payload at the largest text that the in-memory index builds, where the bit offset of a symbol (<c>index * b</c>) is above 2^31: the zero pages of a block of 800 MB cost nothing until a byte of them is written (work package S2.9).
/// </summary>
/// <summary>
/// The count of live native blocks as a test may compare it: the other tests of the process leave blocks behind that nobody disposed (a tree of a conformance run), and the finalizer thread frees them at any moment, which would change a count between its reading and its comparison.
/// <see cref="Settled"/> runs the collector until the finalizers of every block that is already unreachable have run, so what is read is the blocks that are really alive and what a test creates itself.
/// </summary>
internal static class LiveBlockCount
{
    internal static int Settled()
    {
        for (int attempt = 0; attempt < 3; attempt++)
        {
            GC.Collect();
            GC.WaitForPendingFinalizers();
        }
        return PackedStorage.LiveBlocks;
    }
}

[TestFixture]
public class PackedStorageTests
{
    [Test]
    public void TheLastRelease_FreesTheBlock_AndNoOwnerCanBeAddedAfterIt()
    {
        int baseline = LiveBlockCount.Settled();
        PackedStorage storage = PackedStorage.Zeroed(100, ['a', 'b']);
        Assert.That(PackedStorage.LiveBlocks, Is.EqualTo(baseline + 1));
        Assert.That(storage.TryAddRef(), Is.True);
        storage.Release();
        Assert.That(PackedStorage.LiveBlocks, Is.EqualTo(baseline + 1), "one owner is left");
        Assert.That(storage.Reader.Symbol(3), Is.EqualTo(0u), "readable while owned");
        storage.Release();
        Assert.That(PackedStorage.LiveBlocks, Is.EqualTo(baseline), "freed by the last owner");
        Assert.That(storage.TryAddRef(), Is.False, "no new owner of a freed block");
        Assert.Throws<ObjectDisposedException>(() => storage.Reader.Symbol(0), "a read of the text after its block is freed is an exception, never a read of freed memory");
        Assert.That(PackedStorage.LiveBlocks, Is.EqualTo(baseline));
    }

    [Test]
    public void AReleasedBlock_IsNotFreedAgainByTheFinalizer()
    {
        int baseline = LiveBlockCount.Settled();
        Make(200);
        for (int attempt = 0; attempt < 5; attempt++)
        {
            GC.Collect();
            GC.WaitForPendingFinalizers();
        }
        Assert.That(PackedStorage.LiveBlocks, Is.EqualTo(baseline), "freed once: neither left alive nor counted down twice");
    }

    private static void Make(int count)
    {
        for (int i = 0; i < count; i++) PackedStorage.Zeroed(1000 + i, ['a', 'b', 'c']).Release();
    }

    /// <summary>The virtual size of the process in KiB (Linux: <c>VmSize</c> of <c>/proc/self/status</c>).</summary>
    internal static long VirtualKilobytes()
    {
        string line = File.ReadLines("/proc/self/status").First(l => l.StartsWith("VmSize:", StringComparison.Ordinal));
        return long.Parse(line["VmSize:".Length..].Replace("kB", "", StringComparison.Ordinal).Trim(), System.Globalization.CultureInfo.InvariantCulture);
    }

    [System.Runtime.CompilerServices.MethodImpl(System.Runtime.CompilerServices.MethodImplOptions.NoInlining)]
    private static void LeakBlocks(int count, long symbols)
    {
        for (int i = 0; i < count; i++) PackedStorage.Zeroed(symbols, ['a']); // never released
    }

    /// <summary>
    /// The counter cannot tell a free from a decrement, so the finalizer is read where a free shows: in the virtual size of the process. Eight blocks of 128 MiB of zero pages (one bit a symbol, nothing is touched, so the resident size does not move) are leaked; the collector
    /// must give the blocks back to the system (a block of this size is mapped by the allocator and unmapped by <c>free</c>), not only count them down.
    /// </summary>
    [Test]
    public void ALeakedOwnedBlock_IsReallyFreedByTheFinalizer_NotOnlyCountedDown()
    {
        if (!OperatingSystem.IsLinux())
        {
            Assert.Pass("the virtual size of the process is read from /proc/self/status");
            return;
        }
        const int blocks = 8;
        const long symbols = 1L << 30;
        int baseline = LiveBlockCount.Settled();
        long before = VirtualKilobytes();
        LeakBlocks(blocks, symbols);
        long leaked = VirtualKilobytes() - before;
        Assert.That(PackedStorage.LiveBlocks, Is.EqualTo(baseline + blocks));
        Assert.That(leaked, Is.GreaterThan(blocks * 120L * 1024), "premise: the blocks are mapped, the leak is visible in the virtual size");
        for (int attempt = 0; attempt < 20 && PackedStorage.LiveBlocks != baseline; attempt++)
        {
            GC.Collect();
            GC.WaitForPendingFinalizers();
        }
        Assert.That(PackedStorage.LiveBlocks, Is.EqualTo(baseline));
        long after = VirtualKilobytes() - before;
        Assert.That(after, Is.LessThan(blocks * 32L * 1024), $"the finalizer gave the memory back to the system ({leaked / 1024} MiB were leaked, {after / 1024} MiB are still mapped)");
    }

    [Test]
    public void ABlockThatNobodyReleased_IsFreedByTheFinalizer_Once()
    {
        int baseline = LiveBlockCount.Settled();
        for (int i = 0; i < 50; i++) PackedStorage.Zeroed(1000 + i, ['a', 'b', 'c']); // never released
        for (int attempt = 0; attempt < 20 && PackedStorage.LiveBlocks != baseline; attempt++)
        {
            GC.Collect();
            GC.WaitForPendingFinalizers();
        }
        Assert.That(PackedStorage.LiveBlocks, Is.EqualTo(baseline));
    }

    [Test]
    public void TheOwners_AreCountedAcrossThreads()
    {
        PackedStorage storage = PackedStorage.Zeroed(10, ['a']);
        Parallel.For(0, 8, _ =>
        {
            for (int i = 0; i < 2000; i++)
            {
                Assert.That(storage.TryAddRef(), Is.True);
                storage.Release();
            }
        });
        Assert.That(storage.TryAddRef(), Is.True, "still owned by the original owner");
        storage.Release();
        storage.Release();
        Assert.That(storage.TryAddRef(), Is.False);
    }

    [Test]
    public void ATextOfAnAlphabetOfThreeOrFourLetters_GivesBackTheThirdBitItProvisionallyTook()
    {
        int baseline = LiveBlockCount.Settled();
        for (int sigma = 1; sigma <= 8; sigma++)
        {
            using PackedDnaText packed = PackedDnaText.Pack(PackedDnaTextTests.TextOf(70_000, sigma));
            int bits = TextOracle.BitsOf(sigma);
            Assert.That(packed.ByteCount, Is.EqualTo(PackedTextFormat.TotalBytes(70_000, bits)), $"sigma {sigma}");
            Assert.That(packed.AllocatedBytes, Is.EqualTo(packed.ByteCount), $"sigma {sigma}: the memory is the payload and no more");
        }
        Assert.That(PackedStorage.LiveBlocks, Is.EqualTo(baseline));
    }

    [Test]
    public void ABlockThatFailsTheLayoutCheck_IsFreedAndNotCounted()
    {
        int baseline = LiveBlockCount.Settled();
        unsafe
        {
            long total = PackedTextFormat.TotalBytes(10, 2);
            byte* block = PackedStorage.AllocateBlock(total);
            block[total - 1] = 7; // a padding byte that is not zero: the layout check of the reader refuses it
            Assert.Throws<InvalidDataException>(() => PackedStorage.Adopt(block, 10, 2, ['a', 'b', 'c'], total));
        }
        Assert.That(PackedStorage.LiveBlocks, Is.EqualTo(baseline), "the refused block was freed once");
    }

    [Test]
    public void TheZeroedHook_OwnsExactlyThePayload()
    {
        using PackedDnaText zeroed = PackedDnaText.Zeroed(1000, "ab");
        Assert.That(zeroed.AllocatedBytes, Is.EqualTo(PackedTextFormat.TotalBytes(1000, 1)));
        Assert.That(zeroed.AllocatedBytes, Is.EqualTo(zeroed.ByteCount));
        Assert.That(zeroed[999], Is.EqualTo('a'), "every symbol is the first letter");
    }

    // ------------------------------------------------------------------ the builder

    [Test]
    public void TheBuilder_RefusesFewerAndMoreSymbolsThanItWasToldAndAppendsAfterTheEnd()
    {
        int baseline = LiveBlockCount.Settled();
        using (var fewer = new PackedTextBuilder(10))
        {
            fewer.Append("ACGT".AsSpan());
            InvalidOperationException? ex = Assert.Throws<InvalidOperationException>(() => fewer.Complete());
            Assert.That(ex!.Message, Does.Contain("4").And.Contain("10"));
        }
        using (var more = new PackedTextBuilder(4))
        {
            more.Append("ACG".AsSpan());
            Assert.Throws<ArgumentException>(() => more.Append("TA".AsSpan()));
            more.Append("T".AsSpan()); // exactly the rest is accepted
            using PackedDnaText done = more.Complete();
            Assert.That(done.Length, Is.EqualTo(4));
            Assert.Throws<InvalidOperationException>(() => more.Append("A".AsSpan()), "the text is complete");
            Assert.Throws<InvalidOperationException>(() => more.Complete(), "complete once");
        }
        using (var bytes = new PackedTextBuilder(3))
        {
            Assert.Throws<ArgumentException>(() => bytes.Append("ACGT"u8));
        }
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline));
    }

    [Test]
    public void TheBuilder_TakesNoMemoryForALengthItRefuses()
    {
        int baseline = LiveBlockCount.Settled();
        Assert.Throws<NotSupportedException>(() => _ = new PackedTextBuilder(IndexLimits.MaxContainer5 + 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => _ = new PackedTextBuilder(-1));
        Assert.That(PackedDnaText.LiveNativeBlocks, Is.EqualTo(baseline));
    }

    // ------------------------------------------------------------------ the readers where index * b overflows 32 bits

    /// <summary>The symbol at <paramref name="index"/> of a payload, from the definition (a big-endian bit stream).</summary>
    private static int OracleSymbol(ReadOnlySpan<byte> payload, long index, int bits)
    {
        int value = 0;
        for (int k = 0; k < bits; k++)
        {
            long position = (index * bits) + k;
            value = (value << 1) | ((payload[(int)(position >> 3)] >> (7 - (int)(position & 7))) & 1);
        }
        return value;
    }

    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    public unsafe void TheReaders_ReadTheLastSymbolsOfTheLongestInMemoryText(int bits)
    {
        long n = IndexLimits.MaxInMemoryText;
        long total = PackedTextFormat.TotalBytes(n, bits);
        byte* block = PackedStorage.AllocateBlock(total); // zero pages: only the last page is ever touched
        try
        {
            var rng = new SplitMix64((ulong)bits);
            long dataBytes = PackedTextFormat.DataBytes(n, bits);
            for (long at = dataBytes - 64; at < dataBytes; at++) block[at] = (byte)rng.NextInt(256);
            int unused = (int)((dataBytes * 8) - (n * bits));
            if (unused > 0) block[dataBytes - 1] &= (byte)~((1 << unused) - 1); // the unused bits of the last byte are zero in the layout
            var payload = new ReadOnlySpan<byte>(block, checked((int)total));
            var buffer = new Buf<byte>(block, (int)total, "the longest text");
            var pointer = new PackedPtrText(buffer, (int)n, bits);
            var lcp = new PackedLcpText(buffer, (int)n, bits);
            var safe = new PackedTextSymbols(payload, (int)n, bits);
            for (long i = n - 80; i < n; i++)
            {
                int expected = OracleSymbol(payload, i, bits);
                Assert.That(pointer[(int)i], Is.EqualTo(expected), $"pointer reader at {i}, bits {bits}");
                Assert.That(safe[(int)i], Is.EqualTo(expected), $"safe reader at {i}, bits {bits}");
                Assert.That(lcp.Same((int)i, (int)i), Is.True);
            }
            // two windows at the end: the same text twice, one symbol apart where the text allows; the common prefix of a suffix with itself is its length
            int last = (int)n - lcp.Width;
            Assert.That(lcp.EqualPrefix(last, last), Is.EqualTo(lcp.Width));
            Assert.That(lcp.CommonPrefix(last, last, lcp.Width), Is.EqualTo(lcp.Width));
            long x = n - 41;
            int e1 = OracleSymbol(payload, x, bits);
            int shifted = 0;
            while (shifted < 40 && OracleSymbol(payload, x + shifted, bits) == OracleSymbol(payload, x + 1 + shifted, bits)) shifted++;
            Assert.That(lcp.CommonPrefix((int)x, (int)x + 1, 39), Is.EqualTo(Math.Min(shifted, 39)), $"bits {bits}, first symbol {e1}");
            pointer.Prefetch((int)n - 1);
            lcp.Prefetch((int)n - 1);
        }
        finally
        {
            PackedStorage.FreeBlock(block);
        }
    }

    [Test]
    public void TheTypedForm_IsChosenForAPackedTextOfFewLetters_AndForAByteTextBelowItsLimit_AndForNothingElse()
    {
        Assert.That(SaisKernel.UsesPackedBytes<PackedPtrText>(8), Is.True);
        Assert.That(SaisKernel.UsesPackedBytes<PackedPtrText>(1), Is.True);
        Assert.That(SaisKernel.UsesPackedBytes<BytePtrText>(PackedBytes.Limit - 1), Is.True);
        Assert.That(SaisKernel.UsesPackedBytes<BytePtrText>(PackedBytes.Limit), Is.False, "128 symbols do not fit in 7 bits");
        Assert.That(SaisKernel.UsesPackedBytes<PackedPtrText>(PackedBytes.Limit), Is.False);
        Assert.That(SaisKernel.UsesPackedBytes<UShortPtrText>(10), Is.False);
        Assert.That(SaisKernel.UsesPackedBytes<IntPtrText>(10), Is.False);
    }

    [Test]
    public void TheKernels_RefuseAPackedTextAboveTheInMemoryLimit_AndTheLcpKernelPassesTheLimitItself()
    {
        using PackedDnaText tooLong = PackedDnaText.Zeroed(IndexLimits.MaxInMemoryText + 1, "a");
        using PackedDnaText atLimit = PackedDnaText.Zeroed(IndexLimits.MaxInMemoryText, "a");
        PackedStorage over = tooLong.Lease();
        PackedStorage exactly = atLimit.Lease();
        try
        {
            using var arena = new NativeArena();
            long before = GC.GetAllocatedBytesForCurrentThread();
            Assert.That(Assert.Throws<NotSupportedException>(() => SaisKernel.Build(over))!.Message, Does.Contain($"MaxInMemoryText = {IndexLimits.MaxInMemoryText}"));
            Assert.That(Assert.Throws<NotSupportedException>(() => LcpKernel.Build(over, new int[1], arena))!.Message, Does.Contain("MaxInMemoryText"));
            // exactly the limit passes the guard of the LCP kernel (the next check, the length of the suffix array, refuses the one-entry array without any allocation)
            Assert.Throws<ArgumentException>(() => LcpKernel.Build(exactly, new int[1], arena));
            Assert.That(GC.GetAllocatedBytesForCurrentThread() - before, Is.LessThan(1 << 20), "nothing that grows with the text is allocated");
        }
        finally
        {
            over.Release();
            exactly.Release();
        }
    }

    [Test]
    public void TheLcpKernelOfAPackedStorage_RefusesASuffixArrayOfAnotherLength_AndScansInSuffixArrayOrderByDefault()
    {
        string text = StringFamilies.RandomDna(20_000, 4);
        using PackedDnaText packed = PackedDnaText.Pack(text);
        PackedStorage storage = packed.Lease();
        try
        {
            int[] sa = SaisKernel.Build(storage);
            using var arena = new NativeArena();
            // the length is checked on its own: a suffix array that is too short or too long is refused by the length (an array of zeros would be refused by its first entry anyway)
            var tooShort = Assert.Throws<ArgumentException>(() => LcpKernel.Build(storage, new int[3], arena));
            Assert.That(tooShort!.Message, Does.Contain("n + 1 = 20001").And.Contain("got 3"));
            var oneShort = Assert.Throws<ArgumentException>(() => LcpKernel.Build(storage, sa.AsSpan(1), arena), "n entries are not n + 1");
            Assert.That(oneShort!.Message, Does.Contain("got 20000"));
            int[] oneLong = new int[sa.Length + 1];
            sa.CopyTo(oneLong, 0);
            var tooLong = Assert.Throws<ArgumentException>(() => LcpKernel.Build(storage, oneLong, arena), "n + 2 entries with a valid head are not n + 1");
            Assert.That(tooLong!.Message, Does.Contain("got 20002"));
            // the scan of suffix-array order does no Phi pass; the three-pass kernel does
            var direct = new LcpTrace();
            CompactLcp byScan = LcpKernel.Build(storage, sa, arena, direct);
            var threePass = new LcpTrace();
            CompactLcp byPasses = LcpKernel.Build(storage, sa, arena, threePass, direct: false);
            Assert.That(direct.PhiTicks, Is.EqualTo(0), "random DNA does not make the scan give up");
            Assert.That(threePass.PhiTicks, Is.GreaterThan(0));
            Assert.That(byScan.ToArray(), Is.EqualTo(byPasses.ToArray()));
        }
        finally
        {
            storage.Release();
        }
    }

    [Test]
    public void TheKernelOfAPackedStorage_ReportsTheAlphabetAsSigma_AndTheLevelsOfTheReference()
    {
        foreach (string text in new[] { "ACGTACGTTGCA", "ACGTNACGTNN", "aabbaabb", "ababab", "aaaaaa" })
        {
            using PackedDnaText packed = PackedDnaText.Pack(text);
            PackedStorage storage = packed.Lease();
            try
            {
                var trace = new SaisTrace();
                int[] sa = SaisKernel.Build(storage, trace);
                var reference = new SaisTrace();
                int[] expected = SaisKernel.Build(SaisKernelKind.Reference, TextPreparation.Prepare(text), reference);
                Assert.That(sa, Is.EqualTo(expected));
                Assert.That(trace.Levels[0].AlphabetSize, Is.EqualTo(packed.Letters.Length), "level 0 has the letters of the alphabet");
                Assert.That(trace.Levels, Is.EqualTo(reference.Levels));
            }
            finally
            {
                storage.Release();
            }
        }
    }
}
