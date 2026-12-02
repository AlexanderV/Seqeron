using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Kernels;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Packed;

/// <summary>
/// The experiment of work package S2.9, part 2 (the kernels of a text of at most four letters at 2 bits per symbol: <see cref="Packed2PtrText"/>, <see cref="PackedNibbles"/>, <see cref="Packed2LcpText"/>): the same harness as <see cref="PackedKernelTests"/> over every text of
/// the default corpus of at most four letters, and the readers against the definition. These tests exist to prove the byte identity that the pre-registered rule demands; they go with the code when the experiment is rejected.
/// </summary>
[TestFixture]
public class Packed2KernelTests
{
    private static SaisRun RunSais2(PreparedText prepared, NativeArena arena, bool withStates)
    {
        int n = prepared.Length;
        Buf<byte> text = PackedEngines.PackedText(arena, prepared, out int bits);
        if (bits != 2) throw new InvalidOperationException("two bits per symbol");
        Buf<int> sa = arena.Allocate<int>(n + 1, zero: false, "sa");
        var trace = new SaisTrace();
        var recorder = new SaisStateRecorder();
        if (withStates) SaisKernel.BuildPacked2(text, n, prepared.AlphabetSize, sa, arena, new RecordingSaisProbe(recorder), trace);
        else SaisKernel.BuildPacked2(text, n, prepared.AlphabetSize, sa, arena, default(NoProbe), trace);
        return new SaisRun(sa.AsSpan(n + 1).ToArray(), trace.Levels, withStates && n > 0 ? recorder.ToStates() : null);
    }

    private static LcpRun RunLcp2(PreparedText prepared, int[] original, NativeArena arena, int mode)
    {
        int n = prepared.Length;
        Buf<byte> data = PackedEngines.PackedText(arena, prepared, out _);
        Buf<int> sa = arena.Allocate<int>(original.Length, zero: false, "sa");
        original.CopyTo(sa.AsSpan(original.Length));
        var text = new Packed2LcpText(data);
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

    private static readonly SaisEngine Sais2 = new("SaisKernel.Packed2", (p, a) => RunSais2(p, a, false));
    private static readonly SaisEngine Sais2States = new("SaisKernel.Packed2+states", (p, a) => RunSais2(p, a, true), InHeavyTests: false);
    private static readonly LcpEngine Pointer2 = new("LcpKernel.Packed2.Pointer", (p, sa, a) => RunLcp2(p, sa, a, 0));
    private static readonly LcpEngine Direct2 = new("LcpKernel.Packed2.Direct", (p, sa, a) => RunLcp2(p, sa, a, 1));
    private static readonly LcpEngine TextOrder2 = new("LcpKernel.Packed2.DirectTextOrder", (p, sa, a) => RunLcp2(p, sa, a, 2));

    private static bool Fits(string text)
    {
        int letters = text.Distinct().Count();
        return letters is >= 3 and <= 4; // two bits per symbol: the container's rule gives b = 2 for three or four letters
    }

    [Test]
    public void ThePackedTwoBitSaisEngines_EqualTheReference_OnTheCorpusOfThreeAndFourLetters()
    {
        int count = 0;
        foreach (var (name, text) in KernelCorpus.Default().Where(c => Fits(c.Text)))
        {
            foreach (SaisEngine engine in new[] { Sais2, Sais2States })
            {
                string? failure = KernelHarness.CheckSais(engine, text, allPoisons: text.Length <= 2000);
                if (failure is not null) Assert.Fail($"{engine.Name} on {name} (n = {text.Length}): {failure}");
            }
            count++;
        }
        Assert.That(count, Is.GreaterThan(2000));
    }

    [Test]
    public void ThePackedTwoBitLcpEngines_EqualTheReference_OnTheCorpusOfThreeAndFourLetters()
    {
        int count = 0;
        foreach (var (name, text) in KernelCorpus.Default().Where(c => Fits(c.Text)))
        {
            foreach (LcpEngine engine in new[] { Pointer2, Direct2, TextOrder2 })
            {
                string? failure = KernelHarness.CheckLcp(engine, text, allPoisons: text.Length <= 2000);
                if (failure is not null) Assert.Fail($"{engine.Name} on {name} (n = {text.Length}): {failure}");
            }
            count++;
        }
        Assert.That(count, Is.GreaterThan(2000));
    }

    public static IEnumerable<TestCaseData> LongTexts()
    {
        string block = StringFamilies.RandomDna(900, 5);
        yield return new TestCaseData(new string('a', 70_000) + "bcd").SetName("a^70000 bcd");
        yield return new TestCaseData(block + block + block).SetName("repeat 900 x 3");
        yield return new TestCaseData(StringFamilies.RandomDna(100_000, 77)).SetName("random dna 100000");
        yield return new TestCaseData(StringFamilies.Fibonacci(30_000) + "c").SetName("fibonacci 30000 c");
    }

    [TestCaseSource(nameof(LongTexts))]
    public void ThePackedTwoBitEngines_EqualTheReference_OnLongRepeatsAndLongRandomTexts(string text)
    {
        KernelHarness.AssertSais(Sais2, text, allPoisons: false);
        KernelHarness.AssertLcp(Pointer2, text, allPoisons: false);
        KernelHarness.AssertLcp(Direct2, text, allPoisons: false);
        KernelHarness.AssertLcp(TextOrder2, text, allPoisons: false);
    }

    [Test]
    public void TheTwoBitReaders_EqualTheGenericOnes_AtEveryOffset()
    {
        for (int n = 0; n <= 150; n++)
        {
            byte[] symbols = TextOracle.Random(n, 4, (ulong)(n + 9), n % 3 == 0 ? 7 : 0);
            byte[] payload = TextOracle.Pack(symbols, 2);
            using var arena = new NativeArena(ArenaOptions.Guarded());
            Buf<byte> buffer = arena.Allocate<byte>(payload.Length, zero: false, "packed");
            payload.CopyTo(buffer.AsSpan(payload.Length));
            var two = new Packed2PtrText(buffer, n);
            var generic = new PackedLcpText(buffer, n, 2);
            var twoLcp = new Packed2LcpText(buffer);
            Assert.That(two.Length, Is.EqualTo(n));
            for (int i = 0; i < n; i++) Assert.That(two[i], Is.EqualTo(symbols[i]), $"n {n}, position {i}");
            Assert.That(twoLcp.Width, Is.EqualTo(32));
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b += 3)
                {
                    Assert.That(twoLcp.Same(a, b), Is.EqualTo(generic.Same(a, b)));
                    int room = n - Math.Max(a, b);
                    if (room >= 32) Assert.That(twoLcp.EqualPrefix(a, b), Is.EqualTo(generic.EqualPrefix(a, b)), $"EqualPrefix({a}, {b})");
                    for (int max = 0; max <= Math.Min(room, 70); max += 7) Assert.That(twoLcp.CommonPrefix(a, b, max), Is.EqualTo(generic.CommonPrefix(a, b, max)), $"CommonPrefix({a}, {b}, {max})");
                }
            two.Prefetch(n + 100);
            twoLcp.Prefetch(-7);
            arena.VerifyCanaries();
        }
    }

    [Test]
    public void TheNibbles_HoldSymbolAndType_AndTheSinkKeepsTheNeighbour()
    {
        using var arena = new NativeArena(ArenaOptions.Guarded());
        const int n = 41;
        Buf<byte> nibbles = arena.Allocate<byte>((n >> 1) + 1, zero: false, "nibbles");
        var sink = new NibbleSink(nibbles);
        var rng = new SplitMix64(5);
        var symbols = new int[n];
        var types = new int[n];
        sink.SetSentinel(n);
        for (int i = n - 1; i >= 0; i--)
        {
            symbols[i] = rng.NextInt(4);
            types[i] = rng.NextInt(2);
            sink.Set(i, symbols[i], types[i]);
        }
        var typed = new PackedNibbles(nibbles);
        for (int i = 0; i < n; i++)
        {
            typed.Get(i, out int symbol, out int isS);
            Assert.That((symbol, isS), Is.EqualTo((symbols[i], types[i])), $"position {i}");
            Assert.That(typed.Symbol(i), Is.EqualTo(symbols[i]));
            Assert.That(typed.IsS(i), Is.EqualTo(types[i]));
            for (int j = 0; j < n; j++) Assert.That(typed.Same(i, j), Is.EqualTo(symbols[i] == symbols[j] && types[i] == types[j]), $"Same({i}, {j})");
        }
        typed.Get(n, out int sentinelSymbol, out int sentinelType);
        Assert.That((sentinelSymbol, sentinelType), Is.EqualTo((0, 1)), "the virtual sentinel is S-type");
        typed.Prefetch(5);
        arena.VerifyCanaries();
    }
}
