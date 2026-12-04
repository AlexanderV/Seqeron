using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.14b, the second source of the slope above 5 x 10^8 symbols: the write buffers of the position writers of PH3 (a 64 KB array for each of the up to 64 children of a partition step, for each of four workers) came from the shared array
/// pool of the runtime, which keeps 32 arrays of a size per core and dropped the rest to the garbage; above 10^9 symbols a partition step has 4 x 45 of them. What these tests pin is counted from the pool of the sort (<see cref="PositionBuffers"/>):
/// the arrays are made once and used again, the number that is ever made is the number that was in use at one time (not a function of n or of the number of steps), nothing is outstanding when a sort ends or fails, and the pool is empty then; and the
/// allocation of four workers' steps at the production buffer size, which is what the head did not bound.
/// </summary>
[TestFixture]
[HangLimit(120)]
public class PositionBuffersTests
{
    // ------------------------------------------------------------------------------------------------ the pool

    [TestCase(0, 16)]
    [TestCase(1, 16)]
    [TestCase(16, 16)]
    [TestCase(17, 32)]
    [TestCase(1000, 1024)]
    [TestCase(16_384, 16_384)]
    [TestCase(16_385, 32_768)]
    [TestCase(1 << 22, 1 << 22)]
    public void Rent_GivesTheNextPowerOfTwo_AtLeastSixteen(int wanted, int length)
        => Assert.That(new PositionBuffers().Rent(wanted), Has.Length.EqualTo(length));

    [Test]
    public void TheConstants_AreThoseOfTheDesign_AndAnArrayOfTheLimitIsKept()
    {
        Assert.That(PositionBuffers.MinLength, Is.EqualTo(16), "the shortest length of ArrayPool, which the growth steps of the writers were written for");
        Assert.That(PositionBuffers.MaxPooledLength, Is.EqualTo(1 << 22), "4 Mi positions, 16 MB: far above the 16 K positions of a write buffer");
        var pool = new PositionBuffers();
        uint[] a = pool.Rent(PositionBuffers.MaxPooledLength);
        Assert.That(a, Has.Length.EqualTo(PositionBuffers.MaxPooledLength));
        pool.Return(a);
        Assert.That(pool.Retained, Is.EqualTo(1), "the longest array that is kept is kept");
        Assert.That(pool.Rent(PositionBuffers.MaxPooledLength), Is.SameAs(a));
    }

    [Test]
    public void EverySize_HasItsOwnStack_AReturnedArrayIsNeverGivenForALongerRequest()
    {
        var pool = new PositionBuffers();
        for (int p = 4; p <= 22; p++)
        {
            uint[] a = pool.Rent(1 << p);
            Assert.That(a, Has.Length.EqualTo(1 << p));
            pool.Return(a);
        }
        for (int p = 4; p <= 22; p++)
        {
            uint[] again = pool.Rent(1 << p);
            Assert.That(again, Has.Length.EqualTo(1 << p), $"2^{p}: the array that was returned for this size, not that of another");
            Assert.That(pool.Created, Is.EqualTo(19), "nineteen sizes, one array each, made once");
        }
    }

    [Test]
    public void Rent_OfANegativeLength_Throws()
        => Assert.Throws<ArgumentOutOfRangeException>(() => new PositionBuffers().Rent(-1));

    [Test]
    public void AReturnedArray_IsHandedOutAgain_ForTheSameSize_AndNotForAnother()
    {
        var pool = new PositionBuffers();
        uint[] a = pool.Rent(100); // 128
        pool.Return(a);
        Assert.That(pool.Rent(70), Is.SameAs(a), "70 and 100 are both the size 128");
        Assert.That(pool.Created, Is.EqualTo(1));
        uint[] b = pool.Rent(129); // 256: another size
        Assert.That(b, Is.Not.SameAs(a));
        Assert.That(pool.Created, Is.EqualTo(2));
    }

    [Test]
    public void TheCounters_FollowAScriptedUse()
    {
        var pool = new PositionBuffers();
        uint[] a = pool.Rent(100);
        uint[] b = pool.Rent(100);
        uint[] c = pool.Rent(5_000);
        Assert.That((pool.Created, pool.Rented, pool.Outstanding, pool.PeakOutstanding, pool.Retained), Is.EqualTo((3L, 3L, 3L, 3L, 0L)));
        pool.Return(a);
        pool.Return(c);
        Assert.That((pool.Created, pool.Rented, pool.Outstanding, pool.PeakOutstanding, pool.Retained), Is.EqualTo((3L, 3L, 1L, 3L, 2L)));
        uint[] d = pool.Rent(100); // a again
        Assert.That(d, Is.SameAs(a));
        Assert.That((pool.Created, pool.Rented, pool.Outstanding, pool.PeakOutstanding, pool.Retained), Is.EqualTo((3L, 4L, 2L, 3L, 1L)));
        pool.Return(b);
        pool.Return(d);
        Assert.That((pool.Created, pool.Rented, pool.Outstanding, pool.PeakOutstanding, pool.Retained), Is.EqualTo((3L, 4L, 0L, 3L, 3L)));
    }

    [Test]
    public void TheArraysThatAreMade_AreThoseInUseAtOneTime_NotThoseOfEveryRound()
    {
        // a partition step: 64 children rent their buffers and give them back, again and again: 64 arrays are made, not 64 x the number of steps
        var pool = new PositionBuffers();
        var held = new uint[64][];
        for (int step = 0; step < 1_000; step++)
        {
            for (int i = 0; i < held.Length; i++) held[i] = pool.Rent(16_384);
            for (int i = 0; i < held.Length; i++) pool.Return(held[i]);
        }
        Assert.That(pool.Created, Is.EqualTo(64));
        Assert.That(pool.Rented, Is.EqualTo(64_000));
        Assert.That(pool.PeakOutstanding, Is.EqualTo(64));
        Assert.That(pool.Outstanding, Is.Zero);
        Assert.That(pool.Retained, Is.EqualTo(64));
    }

    [Test]
    public void MoreThanTheSharedPoolKeeps_AreKept_300ArraysAtOnce_AreMadeOnce()
    {
        // the shared pool of the runtime keeps 32 arrays of a size per core: 4 workers x 45 children (180) and more overflow it, and the head dropped the surplus to the garbage in every step
        var pool = new PositionBuffers();
        var held = new uint[300][];
        for (int round = 0; round < 20; round++)
        {
            for (int i = 0; i < held.Length; i++) held[i] = pool.Rent(16_384);
            for (int i = 0; i < held.Length; i++) pool.Return(held[i]);
        }
        Assert.That(pool.Created, Is.EqualTo(300), "made in the first round and used again in the nineteen that follow");
        Assert.That(pool.Retained, Is.EqualTo(300));
    }

    [Test]
    public void Clear_GivesUpEveryArray_AndTheNextRentMakesANewOne()
    {
        var pool = new PositionBuffers();
        uint[] a = pool.Rent(100);
        pool.Return(a);
        Assert.That(pool.Retained, Is.EqualTo(1));
        pool.Clear();
        Assert.That(pool.Retained, Is.Zero);
        Assert.That(pool.Rent(100), Is.Not.SameAs(a));
        Assert.That(pool.Created, Is.EqualTo(2));
    }

    [Test]
    public void AnArrayAboveTheLimit_IsMadeExactly_AndNeverKept()
    {
        var pool = new PositionBuffers();
        uint[] big = pool.Rent(PositionBuffers.MaxPooledLength + 1);
        Assert.That(big, Has.Length.EqualTo(PositionBuffers.MaxPooledLength + 1), "exactly what was asked for");
        pool.Return(big);
        Assert.That(pool.Retained, Is.Zero, "too long to keep");
        Assert.That(pool.Outstanding, Is.Zero);
        Assert.That(pool.Created, Is.EqualTo(1));
    }

    [Test]
    public void AnArrayOfALengthThatIsNotAPoolSize_IsNotKept()
    {
        var pool = new PositionBuffers();
        pool.Rent(10); // one outstanding, to be balanced by the return below
        pool.Return(new uint[100]);
        pool.Return(new uint[8]);
        Assert.That(pool.Retained, Is.Zero);
    }

    [Test]
    public void FourThreadsThatRentAndReturn_NeverGetTheSameArrayTwice_AndMakeAsFewAsTheyHoldAtOnce()
    {
        var pool = new PositionBuffers();
        const int Threads = 4;
        const int Held = 40;
        long clashes = 0;
        using var start = new Barrier(Threads);
        Parallel.For(0, Threads, new ParallelOptions { MaxDegreeOfParallelism = Threads }, t =>
        {
            var mine = new uint[Held][];
            start.SignalAndWait();
            for (int round = 0; round < 2_000; round++)
            {
                for (int i = 0; i < Held; i++)
                {
                    mine[i] = pool.Rent(1_000);
                    mine[i][0] = (uint)t;
                }
                for (int i = 0; i < Held; i++)
                {
                    if (mine[i][0] != (uint)t) Interlocked.Increment(ref clashes); // another thread wrote into an array that this one holds
                    pool.Return(mine[i]);
                }
            }
        });
        Assert.That(clashes, Is.Zero);
        Assert.That(pool.Outstanding, Is.Zero);
        Assert.That(pool.Created, Is.LessThanOrEqualTo(Threads * Held), "never more arrays than the threads held at one time");
        Assert.That(pool.PeakOutstanding, Is.LessThanOrEqualTo(Threads * Held));
        Assert.That(pool.Retained, Is.EqualTo(pool.Created));
    }

    // ------------------------------------------------------------------------------------------------ the writers of a sort

    /// <summary>Four workers, each with the children of a partition step (45: the figure of a text of 1.5 x 10^9 symbols), the production write buffer of 64 KB (a bucket that has 16 K positions and more), twenty steps.</summary>
    private static (long Allocated, PositionBuffers Buffers) FourWorkersTwentySteps()
    {
        using var dir = new TempDir();
        var files = new PositionFiles(dir.Path, "p", new ScratchLedger(null), null);
        const int Workers = 4;
        const int Children = 45;
        const int Steps = 20;
        using var start = new Barrier(Workers);
        GC.Collect();
        long before = GC.GetTotalAllocatedBytes(true);
        Parallel.For(0, Workers, new ParallelOptions { MaxDegreeOfParallelism = Workers }, _ =>
        {
            for (int step = 0; step < Steps; step++)
            {
                start.SignalAndWait(); // every worker holds all its buffers at the same moment, as the workers of a step that takes seconds do
                var writers = new PosWriter[Children];
                for (int c = 0; c < Children; c++) writers[c] = new PosWriter(files, 64 * 1024, 1 << 16);
                start.SignalAndWait();
                foreach (PosWriter w in writers) w.Dispose();
            }
        });
        long allocated = GC.GetTotalAllocatedBytes(true) - before;
        TestContext.Out.WriteLine($"twenty steps of {Workers} workers with {Children} writers: {allocated / 1e6:F1} MB allocated");
        return (allocated, files.Buffers);
    }

    [Test]
    public void TheWritersOfFourWorkers_AtTheProductionBufferSize_MakeTheirBuffersOnce()
    {
        // 4 x 45 buffers of 64 KB are 11.8 MB; the head made 3 MB of garbage in every step on top of them (the shared pool keeps 32 per core), 60 MB in twenty steps
        (long allocated, PositionBuffers pool) = FourWorkersTwentySteps();
        Assert.That(pool.Created, Is.EqualTo(4 * 45), "180 buffers are made, in the first step, and used again in the nineteen that follow");
        Assert.That(pool.Outstanding, Is.Zero);
        Assert.That(allocated, Is.LessThan(24_000_000), $"{allocated / 1e6:F1} MB allocated by twenty steps of four workers with 45 writers each: the head allocated more than 60");
    }

    [Test]
    public void ABucketThatGrows_GivesEveryBufferThatItOutgrewBack()
    {
        using var dir = new TempDir();
        var files = new PositionFiles(dir.Path, "g", new ScratchLedger(null), null);
        PositionBuffers pool = files.Buffers;
        var writer = new PosWriter(files, 1 << 20, 16); // a first buffer of 16 positions, a capacity of 262,144
        for (uint p = 0; p < 1_000; p++) writer.Append(p);
        Assert.That(pool.Created, Is.EqualTo(7), "16, 32, 64, 128, 256, 512 and 1,024 positions");
        Assert.That(pool.Outstanding, Is.EqualTo(1), "the writer holds the last of them");
        Assert.That(pool.Retained, Is.EqualTo(6), "the six that it outgrew went back to the pool");
        using (IPosSource source = writer.Complete())
        {
            Assert.That(source, Is.TypeOf<MemoryPositions>());
            Assert.That(pool.Outstanding, Is.EqualTo(1), "the bucket in memory holds it now");
        }
        Assert.That(pool.Outstanding, Is.Zero, "and gives it back when it is disposed");
        Assert.That(pool.Retained, Is.EqualTo(7));
    }

    // ------------------------------------------------------------------------------------------------ a whole sort

    private (PositionBuffers Pool, SortStats Stats, uint[] Sa) SortWithPool(TempDir dir, SaCase c, int threads, long leaf, int fan, int spillBytes, Action<string>? trace = null, string tag = "")
    {
        DifferenceCover cover = DifferenceCover.Create(13);
        string textPath = SaRun.WriteText(dir, c, tag);
        using MappedTextReader reader = MappedTextReader.Open(textPath, c.N, c.Bits);
        using RankTable ranks = RankTable.Open(SaInputs.WriteRankFile(dir, c, cover, $"r{tag}.bin"), cover, c.N);
        var sink = new MemorySaSink(c.N + 1);
        var pool = new PositionBuffers();
        SortOptions o = SaTiny.Sort(dir.Sub("scratch" + tag), 2, threads) with { Buffers = pool, LeafCapacity = leaf, FanOut = fan, SpillBytes = spillBytes, Trace = trace, ArenaGuards = null };
        SortStats stats = BucketSorter.Run(reader, o, sink, ranks);
        return (pool, stats, sink.Data);
    }

    [TestCase(40_000, 3)]
    [TestCase(160_000, 3)]
    public void ASort_MakesItsBuffersOnce_UsesThemAgain_ReturnsThemAll_AndEmptiesThePool(int n, int threads)
    {
        using var dir = new TempDir();
        SaCase c = SaCase.Of(StringFamilies.RandomDna(n, 7));
        const int Fan = 16;
        (PositionBuffers pool, SortStats stats, uint[] sa) = SortWithPool(dir, c, threads, leaf: 400, fan: Fan, spillBytes: 256);
        Assert.That(sa[0], Is.EqualTo((uint)n), "the sentinel suffix first");
        Assert.That(pool.Created, Is.GreaterThan(0), "the writers rent from the pool of the sort");
        Assert.That(pool.Outstanding, Is.Zero, "every buffer was given back");
        Assert.That(pool.Retained, Is.Zero, "and the pool is empty when the sort ends");
        Assert.That(pool.Rented, Is.GreaterThanOrEqualTo(4 * pool.Created), $"{stats.Partitions} partition steps used {pool.Created} buffers {pool.Rented} times");
        // the buffers that are ever made are those that were in use at one time: the children of a step for each worker, the buckets that wait in memory for their leaf (at most a step of children for each level of the depth) and the chunk of a scan
        long bound = (threads + stats.MaxDepth + 2L) * (Fan + 1);
        Assert.That(pool.Created, Is.LessThanOrEqualTo(bound), $"n = {n}: {pool.Created} buffers made, bound {bound} (depth {stats.MaxDepth})");
    }

    [Test]
    public void TheBuffersThatAreMade_DoNotGrowWithN_ForTheSameDepth()
    {
        // twice the text, the same depth of the partition (two levels, the children of a step 16): the same buffers
        long[] created = new long[2];
        int[] depth = new int[2];
        int[] sizes = [150_000, 300_000];
        for (int i = 0; i < 2; i++)
        {
            using var dir = new TempDir();
            SaCase c = SaCase.Of(StringFamilies.RandomDna(sizes[i], 3));
            (PositionBuffers pool, SortStats stats, _) = SortWithPool(dir, c, 1, leaf: 1_300, fan: 16, spillBytes: 256);
            created[i] = pool.Created;
            depth[i] = stats.MaxDepth;
        }
        Assert.That(depth[1], Is.EqualTo(depth[0]), "the same depth");
        Assert.That(created[1], Is.LessThanOrEqualTo(created[0] + 16), $"made: {created[0]} at 150,000, {created[1]} at 300,000");
    }

    [Test]
    public void AFailedSort_LeavesNothingOutstanding_AndAnEmptyPool()
    {
        // the buckets are small enough for the write buffer (64 KB) to stay in memory, so that when the sort fails in the fifth scan, with eleven children of the root waiting in the queue, their arrays are outstanding unless the failure disposes them
        using var dir = new TempDir();
        SaCase c = SaCase.Of(StringFamilies.RandomDna(40_000, 5));
        var pool = new PositionBuffers();
        DifferenceCover cover = DifferenceCover.Create(13);
        string textPath = SaRun.WriteText(dir, c);
        using MappedTextReader reader = MappedTextReader.Open(textPath, c.N, c.Bits);
        using RankTable ranks = RankTable.Open(SaInputs.WriteRankFile(dir, c, cover), cover, c.N);
        int scans = 0;
        SortOptions o = SaTiny.Sort(dir.Sub("scratch"), 2, 1) with { Buffers = pool, LeafCapacity = 400, FanOut = 16, SpillBytes = 64 * 1024, ArenaGuards = null, Trace = step => { if (step == "scan" && ++scans == 5) throw new FormatException("scan"); } };
        Assert.Throws<FormatException>(() => BucketSorter.Run(reader, o, new MemorySaSink(c.N + 1), ranks));
        Assert.That(scans, Is.EqualTo(5));
        Assert.That(pool.Created, Is.GreaterThanOrEqualTo(17), "the root's sixteen children and the chunk were rented before the failure");
        Assert.That(pool.Outstanding, Is.Zero, "the writers of the step that failed and the buckets that nobody sorted gave theirs back");
        Assert.That(pool.Retained, Is.Zero);
    }
}
