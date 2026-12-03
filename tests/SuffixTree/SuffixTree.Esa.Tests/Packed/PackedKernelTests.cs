using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Kernels;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Packed;

/// <summary>
/// The engines that read a packed text, registered the way <see cref="KernelRegistry"/> registers the byte kernels (work package S2.9): the same harness (<see cref="KernelHarness"/>: bit-identical SA and LCP with the reference and the
/// independent oracles, equal recursion trace, equal intermediate states, canaries of a guarded arena intact, the same result for four poison patterns in the uninitialised workspace) over every text of the default corpus that has at most
/// eight letters. The packed bytes of an engine are made by the independent bit-by-bit oracle of the container's tests, never by the code under test.
/// </summary>
internal static class PackedEngines
{
    internal static Buf<byte> PackedText(NativeArena arena, PreparedText prepared, out int bits)
    {
        bits = TextOracle.BitsOf(Math.Max(1, prepared.AlphabetSize));
        byte[] payload = TextOracle.Pack(prepared.Bytes, bits);
        Buf<byte> buffer = arena.Allocate<byte>(payload.Length, zero: false, "packed text");
        payload.CopyTo(buffer.AsSpan(payload.Length));
        return buffer;
    }

    internal static SaisRun RunSais(PreparedText prepared, NativeArena arena, bool withStates)
    {
        int n = prepared.Length;
        Buf<byte> text = PackedText(arena, prepared, out int bits);
        Buf<int> sa = arena.Allocate<int>(n + 1, zero: false, "sa");
        var trace = new SaisTrace();
        var recorder = new SaisStateRecorder();
        if (withStates) SaisKernel.BuildPacked(text, n, bits, prepared.AlphabetSize, sa, arena, new RecordingSaisProbe(recorder), trace);
        else SaisKernel.BuildPacked(text, n, bits, prepared.AlphabetSize, sa, arena, default(NoProbe), trace);
        return new SaisRun(sa.AsSpan(n + 1).ToArray(), trace.Levels, withStates && n > 0 ? recorder.ToStates() : null);
    }

    internal static LcpRun RunLcp(PreparedText prepared, int[] original, NativeArena arena, int mode)
    {
        int n = prepared.Length;
        Buf<byte> data = PackedText(arena, prepared, out int bits);
        Buf<int> sa = arena.Allocate<int>(original.Length, zero: false, "sa");
        original.CopyTo(sa.AsSpan(original.Length));
        var text = new PackedLcpText(data, n, bits);
        CompactLcp lcp;
        int[]? plcp = null;
        switch (mode)
        {
            case 0:
                lcp = LcpKernel.Build(text, n, sa, arena);
                plcp = LcpKernel.ComputePlcp(text, n, sa, arena, out _, out _).AsSpan(n).ToArray();
                break;
            case 1:
                lcp = LcpKernel.BuildDirect(text, n, sa, arena);
                break;
            default:
                lcp = LcpKernel.BuildDirect(text, n, sa, arena, report: new DirectReport { ForceTextOrder = true });
                break;
        }
        if (!sa.AsSpan(n + 1).SequenceEqual(original)) throw new InvalidOperationException("the LCP kernel modified its suffix array");
        return new LcpRun(lcp, plcp);
    }

    internal static readonly SaisEngine Sais = new("SaisKernel.Packed", (p, a) => RunSais(p, a, withStates: false));

    internal static readonly SaisEngine SaisWithStates = new("SaisKernel.Packed+states", (p, a) => RunSais(p, a, withStates: true), InHeavyTests: false);

    internal static readonly LcpEngine ThreePass = new("LcpKernel.Packed.Pointer", (p, sa, a) => RunLcp(p, sa, a, 0));

    internal static readonly LcpEngine Direct = new("LcpKernel.Packed.Direct", (p, sa, a) => RunLcp(p, sa, a, 1));

    internal static readonly LcpEngine DirectTextOrder = new("LcpKernel.Packed.DirectTextOrder", (p, sa, a) => RunLcp(p, sa, a, 2));

    internal static bool Fits(string text) => text.Distinct().Count() <= PackedDnaText.MaxLetters;
}

[TestFixture]
public class PackedKernelTests
{
    public static IEnumerable<TestCaseData> SaisEngines() => new[] { PackedEngines.Sais, PackedEngines.SaisWithStates }.Select(e => new TestCaseData(e.Name).SetName("Sais_" + e.Name));

    public static IEnumerable<TestCaseData> LcpEngines() => new[] { PackedEngines.ThreePass, PackedEngines.Direct, PackedEngines.DirectTextOrder }.Select(e => new TestCaseData(e.Name).SetName("Lcp_" + e.Name));

    [TestCaseSource(nameof(SaisEngines))]
    public void EveryPackedSaisEngine_EqualsTheReference_OnTheDefaultCorpusOfAtMostEightLetters(string engineName)
    {
        SaisEngine engine = new[] { PackedEngines.Sais, PackedEngines.SaisWithStates }.Single(e => e.Name == engineName);
        int count = 0;
        foreach (var (name, text) in KernelCorpus.Default().Where(c => PackedEngines.Fits(c.Text)))
        {
            string? failure = KernelHarness.CheckSais(engine, text, allPoisons: text.Length <= 2000);
            if (failure is not null) Assert.Fail($"{engine.Name} on {name} (n = {text.Length}): {failure}");
            count++;
        }
        Assert.That(count, Is.GreaterThan(6000), "the corpus was not filtered away");
    }

    [TestCaseSource(nameof(LcpEngines))]
    public void EveryPackedLcpEngine_EqualsTheReference_OnTheDefaultCorpusOfAtMostEightLetters(string engineName)
    {
        LcpEngine engine = new[] { PackedEngines.ThreePass, PackedEngines.Direct, PackedEngines.DirectTextOrder }.Single(e => e.Name == engineName);
        int count = 0;
        foreach (var (name, text) in KernelCorpus.Default().Where(c => PackedEngines.Fits(c.Text)))
        {
            string? failure = KernelHarness.CheckLcp(engine, text, allPoisons: text.Length <= 2000);
            if (failure is not null) Assert.Fail($"{engine.Name} on {name} (n = {text.Length}): {failure}");
            count++;
        }
        Assert.That(count, Is.GreaterThan(6000));
    }

    public static IEnumerable<TestCaseData> LongTexts()
    {
        string block = StringFamilies.RandomDna(900, 5);
        yield return new TestCaseData(new string('a', 70_000)).SetName("a^70000");
        yield return new TestCaseData(string.Concat(Enumerable.Repeat("ab", 40_000))).SetName("(ab)^40000");
        yield return new TestCaseData(block + block + block).SetName("repeat 900 x 3");
        yield return new TestCaseData(StringFamilies.RandomDna(30_000, 1) + "N" + StringFamilies.RandomDna(30_000, 1)).SetName("dna 30000 twice with N between");
        yield return new TestCaseData(StringFamilies.Fibonacci(30_000)).SetName("fibonacci 30000");
        yield return new TestCaseData(StringFamilies.ThueMorse(30_000)).SetName("thue-morse 30000");
        yield return new TestCaseData(StringFamilies.RandomDna(100_000, 77)).SetName("random dna 100000");
    }

    [TestCaseSource(nameof(LongTexts))]
    public void ThePackedEngines_EqualTheReference_OnLongRepeatsAndLongRandomTexts(string text)
    {
        KernelHarness.AssertSais(PackedEngines.Sais, text, allPoisons: false);
        KernelHarness.AssertLcp(PackedEngines.ThreePass, text, allPoisons: false);
        KernelHarness.AssertLcp(PackedEngines.Direct, text, allPoisons: false);
        KernelHarness.AssertLcp(PackedEngines.DirectTextOrder, text, allPoisons: false);
    }

    /// <summary>
    /// A long rank is resolved window by window from the width of the vector; the shorter suffix of the pair ends at the end of the text, and a window that crosses the end reads the zero padding of the layout, which equals the first letter of the alphabet. The kernels must stop at
    /// <c>n - max(a, b)</c>: here the shorter suffix IS a prefix of the longer one (<c>u filler u</c> with the filler made of the letter of code 0), at every length of the tail from one width to two (more long ranks than a quarter of the text make the scan give up), for each of the widths (1, 2 and 3 bits: 64, 32 and 21 symbols a window).
    /// </summary>
    [TestCase(2, 64)]
    [TestCase(4, 32)]
    [TestCase(6, 21)]
    public void TheResolutionOfALongRank_StopsAtTheEndOfTheText_WhateverTheLengthOfTheTailAndTheWidth(int sigma, int width)
    {
        string letters = new string(Enumerable.Range(0, sigma).Select(i => (char)('a' + i)).ToArray()); // every letter occurs, 'a' has the code 0
        int checkedTexts = 0;
        for (int tail = width; tail <= 2 * width; tail++)
        {
            string u = StringFamilies.Random(tail, sigma, (ulong)(1000 * sigma + tail));
            string text = letters + u + new string('a', width) + u; // few long ranks: a filler of more makes the scan give up and the three-pass kernel answer
            KernelHarness.AssertLcp(PackedEngines.Direct, text, allPoisons: false);
            KernelHarness.AssertLcp(PackedEngines.DirectTextOrder, text, allPoisons: false);
            KernelHarness.AssertLcp(PackedEngines.ThreePass, text, allPoisons: false);
            checkedTexts++;
            AssertTheLongRankIsResolvedNotGivenUp(text, forceTextOrder: false);
            AssertTheLongRankIsResolvedNotGivenUp(text, forceTextOrder: true);
        }
        Assert.That(checkedTexts, Is.EqualTo(width + 1));
    }

    /// <summary>The direct kernel of the packed text must resolve the long rank itself (per rank, or in text order when forced), not give up to the three-pass kernel: otherwise the test above would not reach the code it is written for.</summary>
    private static void AssertTheLongRankIsResolvedNotGivenUp(string text, bool forceTextOrder)
    {
        PreparedText prepared = TextPreparation.Prepare(text);
        int n = prepared.Length;
        using var arena = new NativeArena();
        Buf<byte> data = PackedEngines.PackedText(arena, prepared, out int bits);
        int[] reference = SaisKernel.Build(SaisKernelKind.Reference, prepared);
        Buf<int> sa = arena.Allocate<int>(reference.Length, zero: false, "sa");
        reference.CopyTo(sa.AsSpan(reference.Length));
        var report = new DirectReport { ForceTextOrder = forceTextOrder };
        CompactLcp? lcp = LcpKernel.TryDirect(new PackedLcpText(data, n, bits), n, sa, arena, report: report);
        Assert.That(lcp, Is.Not.Null, "the scan gave up");
        Assert.That(report.LongRanks, Is.GreaterThanOrEqualTo(1));
        Assert.That(report.Outcome, Is.EqualTo(forceTextOrder ? DirectOutcome.ResolvedInTextOrder : DirectOutcome.ResolvedPerRank));
    }

    // ------------------------------------------------------------------ the readers

    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    public void ThePointerReader_ReadsEverySymbol_AtEveryBitBorder(int bits)
    {
        for (int n = 0; n <= 140; n++)
        {
            byte[] symbols = TextOracle.Random(n, 1 << bits, (ulong)(n + bits), 0);
            byte[] payload = TextOracle.Pack(symbols, bits);
            using var arena = new NativeArena(ArenaOptions.Guarded());
            Buf<byte> buffer = arena.Allocate<byte>(payload.Length, zero: false, "packed");
            payload.CopyTo(buffer.AsSpan(payload.Length));
            var reader = new PackedPtrText(buffer, n, bits);
            Assert.That(reader.Length, Is.EqualTo(n));
            for (int i = 0; i < n; i++) Assert.That(reader[i], Is.EqualTo(symbols[i]), $"bits {bits}, n {n}, position {i}");
            reader.Prefetch(-5);
            reader.Prefetch(n + 1000); // a hint is never an access
            arena.VerifyCanaries();
        }
    }

    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    public void TheSafeReader_ReadsEverySymbol_AndRefusesWhatIsOutside(int bits)
    {
        for (int n = 0; n <= 140; n++)
        {
            byte[] symbols = TextOracle.Random(n, 1 << bits, (ulong)(n * 3 + bits), 0);
            byte[] payload = TextOracle.Pack(symbols, bits);
            var reader = new PackedTextSymbols(payload, n, bits);
            Assert.That(reader.Length, Is.EqualTo(n));
            for (int i = 0; i < n; i++) Assert.That(reader[i], Is.EqualTo(symbols[i]), $"bits {bits}, n {n}, position {i}");
            Assert.Throws<IndexOutOfRangeException>(() => _ = new PackedTextSymbols(payload, n, bits)[n], "the padding is not a symbol");
            Assert.Throws<IndexOutOfRangeException>(() => _ = new PackedTextSymbols(payload, n, bits)[-1]);
        }
    }

    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    public void TheReferenceKernels_OverThePackedReader_EqualTheirResultOverTheBytes(int bits)
    {
        for (int n = 0; n <= 90; n++)
        {
            byte[] symbols = TextOracle.Random(n, 1 << bits, (ulong)(n * 5 + bits), 7);
            int sigma = symbols.Length == 0 ? 0 : symbols.Max() + 1;
            byte[] payload = TextOracle.Pack(symbols, bits);
            int[] expected = SaisReference.Build(new ByteSymbols(symbols), sigma);
            int[] actual = SaisReference.Build(new PackedTextSymbols(payload, n, bits), sigma);
            Assert.That(actual, Is.EqualTo(expected), $"SA, bits {bits}, n {n}");
            CompactLcp lcpExpected = LcpReference.Build(new ByteSymbols(symbols), expected);
            CompactLcp lcpActual = LcpReference.Build(new PackedTextSymbols(payload, n, bits), expected);
            Assert.That(lcpActual.ToArray(), Is.EqualTo(lcpExpected.ToArray()), $"LCP, bits {bits}, n {n}");
        }
    }

    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    public void ThePackedLcpText_ComparesLikeTheDefinition(int bits)
    {
        foreach (int period in new[] { 0, 3, 40 })
        {
            const int n = 500;
            byte[] symbols = TextOracle.Random(n, 1 << bits, (ulong)(bits * 11 + period), period);
            byte[] payload = TextOracle.Pack(symbols, bits);
            using var arena = new NativeArena(ArenaOptions.Guarded());
            Buf<byte> buffer = arena.Allocate<byte>(payload.Length, zero: false, "packed");
            payload.CopyTo(buffer.AsSpan(payload.Length));
            var text = new PackedLcpText(buffer, n, bits);
            Assert.That(text.Width, Is.EqualTo(64 / bits), "symbols per 64-bit window");
            var rng = new SplitMix64((ulong)(bits * 101 + period));
            for (int k = 0; k < 4000; k++)
            {
                int a = rng.NextInt(n), b = rng.NextInt(n);
                int common = 0;
                while (a + common < n && b + common < n && symbols[a + common] == symbols[b + common]) common++;
                Assert.That(text.Same(a, b), Is.EqualTo(symbols[a] == symbols[b]));
                int room = n - Math.Max(a, b);
                if (room >= text.Width) Assert.That(text.EqualPrefix(a, b), Is.EqualTo(Math.Min(common, text.Width)), $"EqualPrefix({a}, {b}), bits {bits}");
                int max = rng.NextInt(room + 1);
                Assert.That(text.CommonPrefix(a, b, max), Is.EqualTo(Math.Min(common, max)), $"CommonPrefix({a}, {b}, {max}), bits {bits}");
                text.Prefetch(a + 1_000_000);
            }
            arena.VerifyCanaries();
        }
    }
}
