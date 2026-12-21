using SuffixTree.Esa.Tests.Large;

namespace SuffixTree.Esa.Tests.Views;

/// <summary>
/// Work package S2.18: the bulk minimum over a range of the suffix array (<c>SaView.MinOf</c>, <c>PosSource.MinOf</c>), which the 64-bit traversal uses to find the leftmost occurrence of an interval without a table: the smallest entry and a rank at which it
/// lies, at every stored form (an array, 4-byte entries, 5-byte entries above 2^32), the range always checked, an entry above the limit (a position outside the text) damage, whether it is the minimum or not.
/// </summary>
[TestFixture]
public unsafe class SaViewMinOfTests
{
    private static readonly int[] Entries = [5, 3, 9, 1, 7, 4, 1_000_000, 8];

    private static (long Min, long Rank) Of(SaView view, long lo, long hi, long limit)
    {
        long min = view.MinOf(lo, hi, limit, out long rank);
        return (min, rank);
    }

    private static void AssertEveryRange(Func<long, long, long, (long Min, long Rank)> minOf, long[] values, string form)
    {
        for (int lo = 0; lo < values.Length; lo++)
            for (int hi = lo; hi < values.Length; hi++)
            {
                long expected = long.MaxValue;
                int at = lo;
                for (int i = lo; i <= hi; i++) if (values[i] < expected) { expected = values[i]; at = i; }
                Assert.That(minOf(lo, hi, long.MaxValue), Is.EqualTo((expected, (long)at)), $"{form}: [{lo}..{hi}]");
            }
    }

    [Test]
    public void TheMinimumAndItsRank_OfEveryRange_AtEveryStoredForm()
    {
        long[] values = [.. Entries.Select(x => (long)x)];
        AssertEveryRange((lo, hi, limit) => Of(new SaView(Entries), lo, hi, limit), values, "an array");
        byte[] four = new byte[4 * Entries.Length];
        for (int i = 0; i < Entries.Length; i++) BitConverter.TryWriteBytes(four.AsSpan(4 * i), (uint)Entries[i]);
        fixed (byte* p = four)
        {
            SaView view = SaView.FromMapped(p, Entries.Length, 4, isChecked: true);
            AssertEveryRange((lo, hi, limit) => Of(view, lo, hi, limit), values, "4-byte entries");
        }

        long[] big = [5_000_000_000, 4_294_967_297, 9, 6_000_000_000, 12_345_678_901, 3, 3_000_000_000];
        byte[] five = new byte[8 + (5 * big.Length)];
        for (int i = 0; i < big.Length; i++) BitConverter.TryWriteBytes(five.AsSpan(5 * i), (ulong)big[i]);
        fixed (byte* p = five)
        {
            SaView view = SaView.FromMapped(p, big.Length, 5, isChecked: true);
            AssertEveryRange((lo, hi, limit) => Of(view, lo, hi, limit), big, "5-byte entries");
        }
    }

    [Test]
    public void TheFirstRankOfAMinimumThatRepeats_IsReturned()
    {
        Assert.That(Of(new SaView([4, 2, 2, 5]), 0, 3, 10), Is.EqualTo((2L, 1L)));
        Assert.That(Of(new SaView([2, 2, 2]), 0, 2, 10), Is.EqualTo((2L, 0L)));
    }

    [Test]
    public void TheFirstRankOfAMinimumThatRepeats_AndTheLimit_AreRightAtEveryStoredForm()
    {
        // the minimum repeats (a damaged array): the first rank is returned; the largest entry is the one that the limit is compared with, wherever it lies
        byte[] four = new byte[4 * 5];
        uint[] fourValues = [9, 4, 2, 2, 7];
        for (int i = 0; i < fourValues.Length; i++) BitConverter.TryWriteBytes(four.AsSpan(4 * i), fourValues[i]);
        fixed (byte* p = four)
        {
            SaView view = SaView.FromMapped(p, 5, 4, isChecked: true);
            Assert.That(Of(view, 0, 4, 9), Is.EqualTo((2L, 2L)), "4-byte entries: the first of two equal minima");
            Assert.That(() => view.MinOf(0, 4, 8, out _), Throws.TypeOf<InvalidDataException>(), "4-byte entries: 9 is above 8, whatever the entries after it hold");
            Assert.That(() => view.MinOf(1, 4, 6, out _), Throws.TypeOf<InvalidDataException>(), "4-byte entries: the largest entry of the range, the last one, is above 6");
            Assert.That(Of(view, 1, 3, 4), Is.EqualTo((2L, 2L)));
        }

        long[] fiveValues = [9, 4, 2, 2, 7];
        byte[] five = new byte[8 + (5 * fiveValues.Length)];
        for (int i = 0; i < fiveValues.Length; i++) BitConverter.TryWriteBytes(five.AsSpan(5 * i), (ulong)fiveValues[i]);
        fixed (byte* p = five)
        {
            SaView view = SaView.FromMapped(p, 5, 5, isChecked: true);
            Assert.That(Of(view, 0, 4, 9), Is.EqualTo((2L, 2L)), "5-byte entries: the first of two equal minima");
            Assert.That(() => view.MinOf(0, 4, 8, out _), Throws.TypeOf<InvalidDataException>(), "5-byte entries: 9 is above 8");
            Assert.That(() => view.MinOf(1, 4, 6, out _), Throws.TypeOf<InvalidDataException>(), "5-byte entries: the largest entry of the range is above 6");
        }

        Assert.That(() => new SaView([9, 4, 2, 2, 7]).MinOf(1, 4, 6, out _), Throws.TypeOf<InvalidDataException>(), "an array: the largest entry of the range is above 6");
    }

    [Test]
    public void ARangeOutsideTheSection_IsInvalidData_AtAnyForm()
    {
        var view = new SaView(Entries);
        foreach ((long lo, long hi) in new[] { (-1L, 2L), (0L, 8L), (0L, 100L), (3L, 2L), (8L, 8L), (-5L, -1L) })
            Assert.That(() => view.MinOf(lo, hi, long.MaxValue, out _), Throws.TypeOf<InvalidDataException>(), $"[{lo}..{hi}] of {Entries.Length} entries");
        Assert.That(view.MinOf(7, 7, long.MaxValue, out long rank), Is.EqualTo(8));
        Assert.That(rank, Is.EqualTo(7));
        byte[] four = new byte[16];
        fixed (byte* p = four)
        {
            SaView mapped = SaView.FromMapped(p, 4, 4, isChecked: true);
            Assert.That(() => mapped.MinOf(0, 4, long.MaxValue, out _), Throws.TypeOf<InvalidDataException>());
            Assert.That(() => mapped.MinOf(0, 3, long.MaxValue, out _), Throws.Nothing);
        }
    }

    [Test]
    public void AnEntryAboveTheLimit_IsDamage_WhetherItIsTheMinimumOrNot()
    {
        Assert.That(new SaView([0, 0]).MinOf(0, 1, 0, out long rankOfZero), Is.Zero, "the position 0 under the limit 0 is no damage");
        Assert.That(rankOfZero, Is.Zero);
        var view = new SaView([5, 3, 9, 1, 7]);
        Assert.That(view.MinOf(0, 4, 9, out _), Is.EqualTo(1), "an entry equal to the limit is a position");
        Assert.That(() => view.MinOf(0, 4, 8, out _), Throws.TypeOf<InvalidDataException>(), "9 is above 8: the minimum is 1, the damage is the largest entry");
        Assert.That(() => new SaView([40, 50, 60]).MinOf(0, 2, 30, out _), Throws.TypeOf<InvalidDataException>().With.Message.Contain("60"), "the minimum itself is above the limit: the message names the largest entry");
        Assert.That(view.MinOf(1, 1, 4, out long r2), Is.EqualTo(3), "a range that does not reach the entries above the limit is no damage");
        Assert.That(r2, Is.EqualTo(1));
        Assert.That(() => view.MinOf(1, 2, 4, out _), Throws.TypeOf<InvalidDataException>(), "the range reaches 9");
    }

    [Test]
    public void TheGenericSource_ReadsOneByOne_AndAgrees()
    {
        // SA of a^n (n = 10): SA[r] = n - r, the minimum of any range is its last entry
        PosSource sa = PosSource.Of(new PowerReaders.Sa(10));
        Assert.That(sa.MinOf(0, 10, 10, out long rank), Is.Zero);
        Assert.That(rank, Is.EqualTo(10));
        Assert.That(sa.MinOf(2, 5, 10, out rank), Is.EqualTo(5));
        Assert.That(rank, Is.EqualTo(5));
        Assert.That(() => sa.MinOf(0, 10, 9, out _), Throws.TypeOf<InvalidDataException>(), "SA[0] = 10 is above the limit 9");
        Assert.That(sa.MinOf(1, 10, 9, out rank), Is.Zero, "the range that does not reach the entry above the limit is no damage");
        Assert.That(() => sa.MinOf(0, 11, 100, out _), Throws.TypeOf<InvalidDataException>(), "a rank outside the section is damage (a checked reader)");
        PosSource viaView = PosSource.Of(new SaView([5, 3, 9, 1, 7]));
        Assert.That(viaView.MinOf(0, 4, 100, out rank), Is.EqualTo(1));
        Assert.That(rank, Is.EqualTo(3));
    }
}
