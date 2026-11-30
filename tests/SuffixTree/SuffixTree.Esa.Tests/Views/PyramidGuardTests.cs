using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Views;

/// <summary>
/// Work package S2.5c, the pyramids of the navigation pack at the limits of their guards (mutants W03, W04, W05, W09, W28, W41, L01, L02, L05, L09, L10 of <c>make_s25_mutants.py</c>, which survived the first stage of the audit of S2.5):
/// the number of entries of a persisted section that does not match the levels (one more, one fewer), the last rank, the walk into a block that a lowered level sends the descent to (the extra read of one block that the loop of
/// <c>LeftmostBelow</c> would make is a read of the next group), the count of levels that does not fit an array (at exactly one above the limit, without allocating), the persisted levels of the 64-bit pyramid, and a bound that is the
/// largest 32-bit number. W28 and L09 are equivalent mutants (their argument is the test that pins the behaviour at the length).
/// </summary>
[TestFixture]
public unsafe class PyramidGuardTests
{
    private sealed class LongSource(long[] values) : PosSource
    {
        internal override long Count => values.Length;

        internal override long this[long index] => values[index];
    }

    /// <summary>The levels of the pyramid of <paramref name="lcp"/> at <paramref name="fanout"/>, level 0 first, by the definition.</summary>
    private static long[] LevelsOf(long[] lcp, int fanout)
    {
        var all = new List<long>();
        long[] current = lcp;
        while (current.Length > 1)
        {
            int blocks = (current.Length + fanout - 1) / fanout;
            var next = new long[blocks];
            for (int b = 0; b < blocks; b++)
            {
                long min = long.MaxValue;
                for (int j = b * fanout; j < Math.Min(current.Length, (b + 1) * fanout); j++) min = Math.Min(min, current[j]);
                next[b] = min;
            }
            all.AddRange(next);
            current = next;
        }
        return [.. all];
    }

    private static long[] Random(int n, int sigma, ulong seed)
    {
        var rng = new SplitMix64(seed);
        var v = new long[n];
        for (int i = 0; i < n; i++) v[i] = rng.NextInt(sigma);
        v[0] = 0;
        return v;
    }

    private static CompactLcp Dense(long[] v) => CompactLcp.FromDense([.. v.Select(x => (int)x)]);

    // ------------------------------------------------------------------------------------------ the persisted levels of the 64-bit pyramid

    [TestCase(2)]
    [TestCase(4)]
    [TestCase(32)]
    public void ThePersistedLevels_OfTheWrongCount_AreRefused_OneMoreAndOneFewer(int fanout)
    {
        long[] lcp = Random(300, 6, 5);
        long[] levels = LevelsOf(lcp, fanout);
        CompactLcp c = Dense(lcp);
        using WideLcpPyramid good = WideLcpPyramid.FromLevels(c, fanout, new LongSource(levels));
        using WideLcpPyramid built = WideLcpPyramid.Build(c, fanout);
        for (long pos = 0; pos < lcp.Length; pos += 7)
        {
            Assert.That(good.NextLess(pos, 2), Is.EqualTo(built.NextLess(pos, 2)));
            Assert.That(good.PrevLess(pos, 2), Is.EqualTo(built.PrevLess(pos, 2)));
        }
        Assert.That(good.LevelBytes, Is.Zero, "the levels are read where they lie");
        Assert.That(() => WideLcpPyramid.FromLevels(c, fanout, new LongSource([.. levels, 0])), Throws.TypeOf<InvalidDataException>(), "one entry more");
        Assert.That(() => WideLcpPyramid.FromLevels(c, fanout, new LongSource(levels[..^1])), Throws.TypeOf<InvalidDataException>(), "one entry fewer");
        Assert.That(() => WideLcpPyramid.FromLevels(c, fanout, new LongSource([])), Throws.TypeOf<InvalidDataException>(), "none");
    }

    [Test]
    public void TheValueAtEveryRank_IncludingTheLastOne_IsTheEntryOfTheArray()
    {
        long[] lcp = Random(70, 9, 6);
        using WideLcpPyramid pyramid = WideLcpPyramid.Build(Dense(lcp), 4);
        for (int rank = 0; rank < lcp.Length; rank++) Assert.That(pyramid.ValueAt(rank), Is.EqualTo(lcp[rank]), $"rank {rank}");
        Assert.That(() => pyramid.ValueAt(lcp.Length), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => pyramid.ValueAt(-1), Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(pyramid.Min(lcp.Length - 1, lcp.Length - 1), Is.EqualTo(lcp[^1]), "a range that ends at the last rank");
        Assert.That(pyramid.PrevLess(lcp.Length - 1, long.MaxValue), Is.EqualTo(lcp.Length - 1), "a search that starts at the last rank");
    }

    [Test]
    public void TheNextLess_OfAPositionAtOrBeyondTheLength_IsTheLength_Whatever_TheBound()
    {
        // the guard of NextLess at the length (the comparison >= or >) is an equivalent mutant: the walk of the levels from a position at the length finds no block and returns the length as well; the behaviour is pinned here
        long[] lcp = Random(100, 5, 7);
        foreach (int fanout in new[] { 2, 4, 32 })
        {
            using WideLcpPyramid wide = WideLcpPyramid.Build(Dense(lcp), fanout);
            using LcpPyramid narrow = LcpPyramid.Build(Dense(lcp), fanout);
            foreach (long pos in new long[] { lcp.Length, lcp.Length + 1, lcp.Length + 31, 10_000 })
            {
                foreach (long bound in new long[] { 0, 1, 3, long.MaxValue })
                {
                    Assert.That(wide.NextLess(pos, bound), Is.EqualTo(lcp.Length), $"wide, fanout {fanout}, pos {pos}, bound {bound}");
                    Assert.That(((ILcpRanges)narrow).NextLess(pos, bound), Is.EqualTo(lcp.Length), $"narrow, fanout {fanout}, pos {pos}, bound {bound}");
                }
            }
        }
    }

    [Test]
    public void ALoweredLevelEntry_SendsTheDescentIntoABlockWithoutAnEntryBelowTheBound_AndIsRefused_NotHealedByTheNextGroup()
    {
        // fanout 2, 12 entries: level 0 holds the minima of pairs, level 1 of pairs of those, ...; the entry of level 1 for entries 4..7 is lowered from 9 to 0, so the descent goes into the group of
        // level-0 blocks 2 and 3 (entries 4..7: all 9), finds no block below the bound and must say so; the first block behind that group (entries 8..9, minimum 0) is a true answer that a loop which
        // reads one block too far would find and return
        long[] lcp = [9, 9, 9, 9, 9, 9, 9, 9, 0, 0, 0, 0];
        long[] levels = LevelsOf(lcp, 2);
        Assert.That(levels, Is.EqualTo(new long[] { 9, 9, 9, 9, 0, 0, 9, 9, 0, 9, 0, 0 }));
        using WideLcpPyramid control = WideLcpPyramid.FromLevels(Dense(lcp), 2, new LongSource(levels));
        Assert.That(control.NextLess(0, 3), Is.EqualTo(8), "the answer of the pyramid that tells the truth");
        long[] lowered = (long[])levels.Clone();
        lowered[6 + 1] = 0; // level 1 starts at 6; its entry 1 describes entries 4..7
        using WideLcpPyramid damaged = WideLcpPyramid.FromLevels(Dense(lcp), 2, new LongSource(lowered));
        Assert.That(() => damaged.NextLess(0, 3), Throws.TypeOf<InvalidOperationException>(), "an entry that the level says exists and the array does not hold");
        // the same from the right: PrevLess walks down into the group the other way
        long[] mirror = [0, 0, 0, 0, 9, 9, 9, 9, 9, 9, 9, 9];
        long[] mirrorLevels = LevelsOf(mirror, 2);
        using WideLcpPyramid mirrorControl = WideLcpPyramid.FromLevels(Dense(mirror), 2, new LongSource(mirrorLevels));
        Assert.That(mirrorControl.PrevLess(11, 3), Is.EqualTo(3));
        long[] mirrorLowered = (long[])mirrorLevels.Clone();
        int level1 = 6; // 12 entries: level 0 has 6, level 1 has 3
        mirrorLowered[level1 + 1] = 0; // entries 4..7
        using WideLcpPyramid mirrorDamaged = WideLcpPyramid.FromLevels(Dense(mirror), 2, new LongSource(mirrorLowered));
        Assert.That(() => mirrorDamaged.PrevLess(11, 3), Throws.TypeOf<InvalidOperationException>());
    }

    [Test]
    public void ALoweredLevelEntry_NeverGivesAnAnswerThatIsNotTheTruth_ItIsRefusedOrRight()
    {
        // every entry of every level lowered to 0, every position, every bound: the answer is the true one or the pyramid refuses (never a different position)
        foreach (int fanout in new[] { 2, 4 })
        {
            for (ulong seed = 0; seed < 6; seed++)
            {
                long[] lcp = Random(26, 5, 100 + seed);
                long[] levels = LevelsOf(lcp, fanout);
                for (int entry = 0; entry < levels.Length; entry++)
                {
                    long[] lowered = (long[])levels.Clone();
                    lowered[entry] = 0;
                    using WideLcpPyramid p = WideLcpPyramid.FromLevels(Dense(lcp), fanout, new LongSource(lowered));
                    for (long pos = 0; pos < lcp.Length; pos++)
                    {
                        for (long bound = 1; bound <= 5; bound++)
                        {
                            long expectedNext = lcp.Length;
                            for (long j = pos; j < lcp.Length; j++)
                            {
                                if (lcp[j] < bound)
                                {
                                    expectedNext = j;
                                    break;
                                }
                            }
                            long expectedPrev = -1;
                            for (long j = pos; j >= 0; j--)
                            {
                                if (lcp[j] < bound)
                                {
                                    expectedPrev = j;
                                    break;
                                }
                            }
                            AssertRightOrRefused(() => p.NextLess(pos, bound), expectedNext, $"fanout {fanout} seed {seed} entry {entry} NextLess({pos}, {bound})");
                            AssertRightOrRefused(() => p.PrevLess(pos, bound), expectedPrev, $"fanout {fanout} seed {seed} entry {entry} PrevLess({pos}, {bound})");
                        }
                    }
                }
            }
        }
    }

    private static void AssertRightOrRefused(Func<long> query, long expected, string label)
    {
        try
        {
            Assert.That(query(), Is.EqualTo(expected), label);
        }
        catch (InvalidOperationException)
        {
            // refused: the level says that a block holds an entry below the bound and the array does not
        }
    }

    [Test]
    public void TheLevelsOfAnArrayOfAnyLength_ThatNeedMoreThanAnArrayHolds_AreRefusedAtOneAboveTheLimit_WithoutAllocating()
    {
        // fanout 4: 6,442,450,765 entries have 2,147,483,592 = Array.MaxLength + 1 block minima, one more than an array holds (the guard is "more than Array.MaxLength"; one entry fewer would pass it and allocate 16 GB, the one case that cannot be run)
        long entries = 6_442_450_765;
        CompactLcp lcp = GenDescent.Lcp64(new PowerOfA(entries - 1));
        Assert.That(lcp.Length, Is.EqualTo(entries));
        long total = 0;
        for (long size = entries; size > 1;)
        {
            size = (size + 3) / 4;
            total += size;
        }
        Assert.That(total, Is.EqualTo((long)Array.MaxLength + 1), "the arithmetic of the case");
        Assert.That(() => WideLcpPyramid.Build(lcp, 4), Throws.TypeOf<NotSupportedException>().With.Message.Contains("block minima"));
    }

    // ------------------------------------------------------------------------------------------ the 32-bit pyramid over the section of a container, the 64-bit one over the section of a wide container

    [TestCase(32)]
    [TestCase(4)]
    public void ThePersistedLevelsOfAMappedArray_OfTheWrongCount_AreRefused_OneMoreOneFewerAndNone(int fanout)
    {
        long[] lcp = Random(500, 20, 8);
        var bytes = GC.AllocateUninitializedArray<byte>(lcp.Length, pinned: true);
        for (int i = 0; i < lcp.Length; i++) bytes[i] = (byte)lcp[i];
        long[] levels = LevelsOf(lcp, fanout);
        int[] words = GC.AllocateUninitializedArray<int>(levels.Length + 2, pinned: true);
        for (int i = 0; i < levels.Length; i++) words[i] = (int)levels[i];
        fixed (byte* lcpBytes = bytes)
        fixed (int* section = words)
        {
            nint sectionAddress = (nint)section;
            CompactLcp mapped = CompactLcp.FromMapped(LcpKind.U8, lcp.Length, lcpBytes, null, 0, isChecked: true);
            using (LcpPyramid ok = LcpPyramid.FromLevels(mapped, fanout, section, levels.Length))
            {
                Assert.That(ok.LevelBytes, Is.Zero);
                Assert.That(ok.NextLess(0, 1), Is.EqualTo(Array.FindIndex(lcp, v => v < 1)));
            }
            Assert.That(() => LcpPyramid.FromLevels(mapped, fanout, (int*)sectionAddress, levels.Length + 1), Throws.TypeOf<InvalidDataException>(), "one entry more");
            Assert.That(() => LcpPyramid.FromLevels(mapped, fanout, (int*)sectionAddress, levels.Length - 1), Throws.TypeOf<InvalidDataException>(), "one entry fewer");
            Assert.That(() => LcpPyramid.FromLevels(mapped, fanout, (int*)sectionAddress, 0), Throws.TypeOf<InvalidDataException>(), "none");
        }
    }

    [Test]
    public void ThePersistedLevelsOfAWideArray_AreTheOnesThatAreRead_NotBuilt_AndTheWrongCountIsRefused()
    {
        long n = 500;
        CompactLcp lcp = GenDescent.Lcp64(new PowerOfA(n));
        Assert.That(lcp.IsWide, Is.True);
        long[] values = new long[lcp.Length];
        for (long i = 0; i < values.Length; i++) values[i] = lcp[i];
        long[] levels = LevelsOf(values, 32);
        using (ILcpRanges persisted = LcpPyramid.Create(lcp, 32, new LongSource(levels)))
        {
            Assert.That(persisted.LevelBytes, Is.Zero, "the levels of the section are read where they lie");
            using ILcpRanges built = LcpPyramid.Create(lcp, 32);
            Assert.That(built.LevelBytes, Is.GreaterThan(0), "without the section the levels are built in memory");
            for (long pos = 0; pos < values.Length; pos += 11)
            {
                Assert.That(persisted.NextLess(pos, 100), Is.EqualTo(built.NextLess(pos, 100)));
                Assert.That(persisted.Min(pos, values.Length - 1), Is.EqualTo(built.Min(pos, values.Length - 1)));
            }
        }
        Assert.That(() => LcpPyramid.Create(lcp, 32, new LongSource([.. levels, 0])), Throws.TypeOf<InvalidDataException>());
        Assert.That(() => LcpPyramid.Create(lcp, 32, new LongSource(levels[..^1])), Throws.TypeOf<InvalidDataException>());
    }

    [Test]
    public void ABoundThatIsTheLargestInt32_IsNotClampedBelowAnEntryThatIsOneLess()
    {
        // the 64-bit members of the 32-bit pyramid clamp a bound to the int range; int.MaxValue is a valid bound and an entry of int.MaxValue - 1 is below it
        CompactLcp lcp = CompactLcp.FromDense([0, int.MaxValue - 1, 3, 0, 5]);
        using LcpPyramid pyramid = LcpPyramid.Build(lcp, 2);
        ILcpRanges ranges = pyramid;
        Assert.That(ranges.PrevLess(1, int.MaxValue), Is.EqualTo(1));
        Assert.That(ranges.NextLess(1, int.MaxValue), Is.EqualTo(1));
        Assert.That(ranges.PrevLess(1, (long)int.MaxValue + 100), Is.EqualTo(1), "a bound above the int range is the largest int");
        Assert.That(ranges.PrevLess(1, int.MaxValue - 1), Is.EqualTo(0), "an entry equal to the bound is not below it");
    }
}
