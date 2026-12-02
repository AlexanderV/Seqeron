using System.Diagnostics;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Large;

/// <summary>
/// Work package S2.8, the stages of the structure pass above 2^32 symbols (category <c>LargeAudit</c>, explicit, NOT part of <c>Category=Large</c>: each runs minutes over 4.3 x 10^9 generated entries). What can and cannot be run on this machine (15 GB of memory,
/// about 50 GB of disk): the pass needs scratch of 12 bytes per symbol (14 above 2^32 - 4) for the distribution of the suffix array, so a text of 2^32 + 10 symbols needs 60 GB and does not fit, and the stack of the child-table scan of <c>a^n</c> has n levels (32 bytes
/// each). So (1) the <b>stages that need neither</b> run end to end over the generated sections of a^n at 2^32 + 10 symbols (the text, the permutation and the order of the suffix array with the 537 MB bitmap, the RMQ levels), and (2) the <b>child-table scan</b> and the
/// header statistics run end to end over <c>(a^k b)*</c> with a long period (a stack of tens of thousands of levels, not of billions). The sparse shells of every size around the borders of the widths are in <see cref="StructureShellLargeTests"/> (category <c>Large</c>);
/// the whole pass, scratch included, over generated sections at 2^31 + 10 symbols is <see cref="StructureScratchLargeTests"/> (category <c>LargeScratch</c>, 26 GB of scratch). What none of these proves: the speed and the memory of the pass over a real container above
/// 2^32 symbols (the owner's run of the hand-off), and the distribution of the Phi pass at positions above 2^32 (its 40-bit tuple is tested as a value; the stage runs at width 5 over containers of up to 10^6 symbols).
/// </summary>
[TestFixture]
[Category("LargeAudit")]
[Explicit("Heavy: minutes per test over 4.3 x 10^9 generated entries; run with --filter Category=LargeAudit (see tests/SuffixTree/SuffixTree.Esa.Tests/Large/README.md)")]
public class StructureStagesLargeTests : LargeFixtureBase
{
    private const long TwoTo31 = 1L << 31;
    private const long TwoTo32 = 1L << 32;

    private static string ScratchRoot => Path.Combine(Directory, "structure-scratch");

    [Test]
    public void TheTextStage_OfPowerOfA_At2To32Plus10_RecountsEverySymbol()
    {
        using GeneratedText text = GeneratedText.Of(new PowerOfA(TwoTo32 + 10));
        StructureInput<PosGen<W5>> input = GeneratedStructure.Width5(text);
        StructurePass.CheckText(input);
        Assert.That(input.N, Is.EqualTo(TwoTo32 + 10));
    }

    [Test]
    public void TheSuffixArrayStage_OfPowerOfA_At2To32Plus10_IsAPermutationInOrder_WithABitmapOf537Mb()
    {
        var f = new PowerOfA(TwoTo32 + 10);
        using GeneratedText text = GeneratedText.Of(f);
        StructureInput<PosGen<W5>> input = GeneratedStructure.Width5(text);
        var bits = new ulong[StructurePass.BitmapWords(f.Length)];
        long scans = 0;
        var clock = Stopwatch.StartNew();
        StructurePass.CheckSuffixArray(input, bits, ref scans);
        TestContext.Out.WriteLine($"STAGE suffix-array n={f.Length} seconds={clock.Elapsed.TotalSeconds:F1}");
        Assert.That(scans, Is.EqualTo(1));
        Assert.That(bits.All(w => w == ulong.MaxValue || w == (1UL << (int)((f.Length + 1) & 63)) - 1), Is.True, "every one of the n + 1 bits is set, and no bit beyond them");
    }

    [Test]
    public void TheSuffixArrayStage_RefusesTheSwapOfTwoEntriesAbove2To32()
    {
        var f = new PowerOfA(TwoTo32 + 10);
        using GeneratedText text = GeneratedText.Of(f);
        StructureInput<PosGen<W5>> good = GeneratedStructure.Width5(text);
        long rank = TwoTo32 + 5;
        // the entry at the rank above 2^32 is changed to the position of its neighbour: a repeated position, found at the second of the two
        PatchedReader<PosGen<W5>> patched = Patch.At(good.Sa, rank, good.Sa.Get(rank - 1));
        StructureInput<PatchedReader<PosGen<W5>>> input = GeneratedStructure.Make(text, good.Lcp, patched, Patch.None(good.Child), Patch.None(good.Psi), true, true, null);
        var bits = new ulong[StructurePass.BitmapWords(f.Length)];
        long scans = 0;
        Assert.That(() => StructurePass.CheckSuffixArray(input, bits, ref scans), Throws.TypeOf<InvalidDataException>().With.Message.Contains($"second time at rank {rank}"));
    }

    [Test]
    public void TheRmqStage_OfPowerOfA_At2To32Plus10_ComparesEveryLevelWithItsLcpBlocks()
    {
        var f = new PowerOfA(TwoTo32 + 10);
        using GeneratedText text = GeneratedText.Of(f);
        StructureInput<PosGen<W5>> input = GeneratedStructure.Width5(text);
        Assert.That(input.RmqEntry, Is.Not.Null);
        StructurePass.CheckRmqValues(input);
    }

    /// <summary>The child table, the header statistics and the node count of <c>(a^k b)*</c>, k = 2^16 - 1, at 2^32 + 10 symbols: the scan runs over 4.3 x 10^9 generated LCP values with a stack of about 10^5 levels.</summary>
    [Test]
    public void TheChildStage_OfAPeriodicText_At2To32Plus10_RecomputesTheCellsAndTheStatistics()
    {
        var f = new PeriodicAkB(TwoTo32 + 10, (1 << 16) - 1);
        using GeneratedText text = GeneratedText.Of(f);
        StructureInput<PosGen<W5>> input = GeneratedStructure.Width5(text);
        var written = new ulong[StructurePass.BitmapWords(f.Length)];
        var clock = Stopwatch.StartNew();
        using var scratch = new StructurePass.ScratchDirectory(EnsureScratch());
        long stack = StructureChildCheck.Run(input, written, scratch);
        TestContext.Out.WriteLine($"STAGE child n={f.Length} seconds={clock.Elapsed.TotalSeconds:F1} stack_bytes={stack}");
        Assert.That(stack, Is.LessThan(64L << 20), "the stack of this text is a few ten thousand levels");
    }

    private static string EnsureScratch()
    {
        System.IO.Directory.CreateDirectory(ScratchRoot);
        return ScratchRoot;
    }
}
