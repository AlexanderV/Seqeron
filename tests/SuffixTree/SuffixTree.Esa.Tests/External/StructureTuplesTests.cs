using System.Runtime.CompilerServices;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.8: the tuples of the distribution of the structure pass and the cut of the keys into chunks, at the values that a text above 2^32 symbols has (a 40-bit position, rank or LCP value) and at the borders of the two tuples. No text of that size is made
/// here: the tuple and the cut are values and arithmetic, and they are tested at every border of their range.
/// </summary>
[TestFixture]
public class StructureTuplesTests
{
    private static readonly ulong[] Narrow = [0, 1, 2, 255, 256, 65_535, 65_536, (1UL << 31) - 1, 1UL << 31, (1UL << 32) - 5, (1UL << 32) - 4, (1UL << 32) - 3, (1UL << 32) - 2, (1UL << 32) - 1];

    private static readonly ulong[] Wide = [.. Narrow, 1UL << 32, (1UL << 32) + 1, (1UL << 32) + 10, (1UL << 33) + 7, 1UL << 39, (1UL << 40) - 5, (1UL << 40) - 4, (1UL << 40) - 3, (1UL << 40) - 1];

    [Test]
    public void TheTuples_TakeTwelveAndFourteenBytes_TheBytesPerSymbolOfTheScratch()
    {
        Assert.That(Unsafe.SizeOf<PassTuple4>(), Is.EqualTo(12));
        Assert.That(Unsafe.SizeOf<PassTuple5>(), Is.EqualTo(14));
    }

    [Test]
    public void TheNarrowTuple_HoldsEveryNumberOfAFourByteText_AndTheLimitsAreTheTablesOwn()
    {
        Assert.That(PassTuple4.MaxText, Is.EqualTo(IndexLimits.MaxContainer4));
        Assert.That(PassTuple5.MaxText, Is.EqualTo(IndexLimits.MaxContainer5));
        foreach (ulong a in Narrow)
        {
            foreach (ulong b in Narrow)
            {
                PassTuple4 t = PassTuple4.Make(0x7FFF_FFFF, a, b);
                Assert.That((t.Low, t.A, t.B), Is.EqualTo((0x7FFF_FFFFu, a, b)), $"{a} {b}");
            }
        }
    }

    [Test]
    public void TheNarrowTuple_RefusesANumberAboveTwoToThe32_AndNeverWraps()
    {
        Assert.That(() => PassTuple4.Make(0, 1UL << 32, 0), Throws.TypeOf<OverflowException>());
        Assert.That(() => PassTuple4.Make(0, 0, (1UL << 32) + 5), Throws.TypeOf<OverflowException>());
        Assert.That(() => PassTuple4.Make(0, ulong.MaxValue, 0), Throws.TypeOf<OverflowException>());
    }

    [Test]
    public void TheWideTuple_HoldsEveryNumberOfAFiveByteText_AtEveryBorderOfItsRange()
    {
        foreach (ulong a in Wide)
        {
            foreach (ulong b in Wide)
            {
                PassTuple5 t = PassTuple5.Make(uint.MaxValue, a, b);
                Assert.That((t.Low, t.A, t.B), Is.EqualTo((uint.MaxValue, a, b)), $"{a} {b}");
            }
        }
    }

    [Test]
    public void TheWideTuple_KeepsItsTwoNumbersApart_TheHighByteOfOneIsNotTheOther()
    {
        PassTuple5 t = PassTuple5.Make(5, 0xAB_CDEF_0123UL, 0x12_3456_789AUL);
        Assert.That((t.A, t.B), Is.EqualTo((0xAB_CDEF_0123UL, 0x12_3456_789AUL)));
        PassTuple5 u = PassTuple5.Make(5, 0xFF_0000_0000UL, 1);
        Assert.That((u.A, u.B), Is.EqualTo((0xFF_0000_0000UL, 1UL)));
        PassTuple5 v = PassTuple5.Make(5, 1, 0xFF_0000_0000UL);
        Assert.That((v.A, v.B), Is.EqualTo((1UL, 0xFF_0000_0000UL)));
    }

    [Test]
    public void TheWideTuple_RefusesANumberAboveTwoToThe40_AndNeverWraps()
    {
        Assert.That(() => PassTuple5.Make(0, 1UL << 40, 0), Throws.TypeOf<OverflowException>());
        Assert.That(() => PassTuple5.Make(0, 0, (1UL << 40) + 3), Throws.TypeOf<OverflowException>());
        Assert.That(() => PassTuple5.Make(0, 0, ulong.MaxValue), Throws.TypeOf<OverflowException>());
    }

    [Test]
    public void TheTupleOfATextIsChosenByItsLength_TheNarrowOneUpToTheLimitOfFourBytePositions()
    {
        Assert.That(StructureLcpStage.UsesWideTuple(0), Is.False);
        Assert.That(StructureLcpStage.UsesWideTuple(int.MaxValue), Is.False);
        Assert.That(StructureLcpStage.UsesWideTuple(IndexLimits.MaxContainer4 - 1), Is.False);
        Assert.That(StructureLcpStage.UsesWideTuple(IndexLimits.MaxContainer4), Is.False, "the longest text of 4-byte positions takes the narrow tuple");
        Assert.That(StructureLcpStage.UsesWideTuple(IndexLimits.MaxContainer4 + 1), Is.True, "one more needs the 40-bit numbers");
        Assert.That(StructureLcpStage.UsesWideTuple(IndexLimits.MaxContainer5), Is.True);
    }

    [Test]
    public void TheCutOfTheKeys_IsKeyDividedByTheChunkLength_ForEveryKeyOfEveryText()
    {
        var random = new Random(20261203);
        foreach (long largest in new[] { 0L, 1L, 1000L, (1L << 31) + 10, uint.MaxValue - 3L, uint.MaxValue, 1L << 32, (1L << 32) + 10, 1L << 36, IndexLimits.MaxContainer5 })
        {
            foreach (long chunk in new[] { 1L, 2L, 3L, 7L, 64L, 4_194_304L, 8_000_000L, (1L << 31) - 1 })
            {
                var map = new ChunkMap(largest, chunk);
                var keys = new List<long> { 0, largest, Math.Max(0, largest - 1), chunk - 1, chunk, chunk + 1, 2 * chunk, (largest / chunk * chunk) - 1, largest / chunk * chunk };
                for (int i = 0; i < 200; i++) keys.Add(largest == 0 ? 0 : random.NextInt64(largest + 1));
                foreach (long key in keys.Where(k => k >= 0 && k <= largest))
                    Assert.That(map.ChunkOf(key), Is.EqualTo(key / chunk), $"n = {largest}, chunk = {chunk}, key = {key}");
            }
        }
    }

    [Test]
    public void TheCutOfTheKeys_RefusesANegativeLargestKey_AndAChunkLengthBelowOne()
    {
        Assert.That(() => new ChunkMap(-1, 4), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => new ChunkMap(10, 0), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => new ChunkMap(10, -3), Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    [TestCase(0L, 1UL)]
    [TestCase(1L, 2UL)]
    [TestCase(63L, 1UL << 63)]
    [TestCase(64L, 1UL)]
    [TestCase(65L, 2UL)]
    [TestCase((1L << 32) + 5, 1UL << 5)]
    [TestCase((1L << 40) + 63, 1UL << 63)]
    public void TheBitOfAnIndex_IsOneShiftedByItsPlaceInTheWord(long index, ulong expected)
    {
        Assert.That(StructureTuples.Bit(index), Is.EqualTo(expected));
    }
}
