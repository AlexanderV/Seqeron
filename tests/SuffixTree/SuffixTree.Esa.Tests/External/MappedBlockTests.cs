using System.Runtime.InteropServices;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.14b (the RssAnon of the builder above 5 x 10^8 symbols, requirement A1 of ADR-005). The C library keeps what a phase frees when the block was below its mapping threshold (the 8 and 4 MiB blocks of the leaf sorters of PH3 are
/// served from the arenas of their threads once PH1 has freed bigger mapped blocks, and stay there: 96 MB of the 243 MB of the peak of PH4 at 5 x 10^8 symbols and 127 MB of the 278 MB at 10^9); a block of more than 32 MiB is a mapping of its own that
/// <c>free</c> returns. <see cref="BlockBacking"/> pads a block of 128 KiB up to the floor to such a block (the pages behind the payload are never touched). What these tests pin is counted from the budget of the arenas, the arena's own counters (exact,
/// not a process-wide counter): which block is padded and which is not, that the cap and the content do not change, that nothing is live when a phase ends or fails, that the number of padded blocks does not depend on n; and, on the system whose
/// allocator is the cause, the RssAnon that the blocks leave behind at the production block sizes.
/// </summary>
[TestFixture]
[HangLimit(120)]
public class MappedBlockTests
{
    private const long Floor = (32L << 20) + (64L << 10);

    private TempDir _dir = null!;

    [SetUp]
    public void SetUp() => _dir = new TempDir();

    [TearDown]
    public void TearDown() => _dir.Dispose();

    // ------------------------------------------------------------------------------------------------ the rule

    [Test]
    public void TheProductionRule_IsPinned_TheFloorIsAboveTheLargestThresholdOfTheCLibrary()
    {
        BlockBacking p = BlockBacking.Production;
        Assert.That(p.MappedFloorBytes, Is.EqualTo(Floor));
        Assert.That(p.MappedFloorBytes, Is.GreaterThan(32L << 20), "glibc raises its mapping threshold to the size of a freed mapped block, up to 32 MiB (DEFAULT_MMAP_THRESHOLD_MAX): a request above that is always a mapping");
        Assert.That(p.MappedFromPayloadBytes, Is.EqualTo(128L << 10), "the initial mapping threshold of the C library");
        Assert.That(new ArenaBudget(100).Backing, Is.EqualTo(p), "the default of every budget of the builder");
        Assert.That(BlockBacking.Off.Applies(1L << 20), Is.False);
        Assert.That(BlockBacking.Off.Applies(long.MaxValue), Is.False);
    }

    [TestCase(0L, false)]
    [TestCase(1L, false)]
    [TestCase((128L << 10) - 1, false)]
    [TestCase(128L << 10, true)]
    [TestCase(1L << 20, true)]
    [TestCase(8L << 20, true)]
    [TestCase(32_000_000L, true)] // the Phi and rank arrays of PH4 at R = 8 M: 32,000,000 bytes, below the largest threshold of the C library
    [TestCase(Floor - 1, true)]
    [TestCase(Floor, false)]
    [TestCase(Floor + 1, false)]
    [TestCase(100L << 20, false)]
    public void TheRule_PadsFromTheMinimumUpToTheFloor_AndNeverAMappingThatIsLargeEnoughAlready(long payload, bool padded)
        => Assert.That(BlockBacking.Production.Applies(payload), Is.EqualTo(padded), $"{payload} bytes");

    // ------------------------------------------------------------------------------------------------ the arena

    [TestCase(128 << 10)]
    [TestCase(1 << 20)]
    [TestCase(8 << 20)]
    [TestCase(32_000_000)]
    [TestCase((int)(Floor - 1))]
    public void ABlockFromTheMinimum_IsBackedByAMappingSizedBlock_AndTheCapIsChargedThePayload(int payload)
    {
        var budget = new ArenaBudget(long.MaxValue);
        using var arena = new BudgetedArena(budget);
        Buf<byte> block = arena.Allocate<byte>(payload, zero: false, "m");
        Assert.That(budget.PhysicalLiveBytes, Is.GreaterThanOrEqualTo(Floor), "a mapping of at least 32 MiB behind it");
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(Floor));
        Assert.That(budget.MappedBlocksLive, Is.EqualTo(1));
        Assert.That(budget.LiveBytes, Is.EqualTo(payload), "the cap is charged the payload, not the backing");
        Assert.That(arena.LiveBytes, Is.EqualTo(payload));
        Assert.That(budget.PeakBytes, Is.EqualTo(payload));
        block[payload - 1] = 7; // the last element is inside the block
        Assert.That(block[payload - 1], Is.EqualTo((byte)7));
    }

    [TestCase(0)]
    [TestCase(1)]
    [TestCase(4096)]
    [TestCase((128 << 10) - 1)]
    public void ASmallBlock_IsNotPadded(int payload)
    {
        var budget = new ArenaBudget(long.MaxValue);
        using var arena = new BudgetedArena(budget);
        arena.Allocate<byte>(payload, zero: false, "s");
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(payload));
        Assert.That(budget.MappedBlocksLive, Is.Zero);
        Assert.That(budget.MappedBlocksEver, Is.Zero);
    }

    [TestCase(Floor)]
    [TestCase(Floor + (1 << 20))]
    [TestCase(48L << 20)]
    public void ABlockOfTheFloorOrMore_IsAMappingOfItsOwn_NotCarvedAndNotPadded(long payload)
    {
        var budget = new ArenaBudget(long.MaxValue);
        using var arena = new BudgetedArena(budget);
        arena.Allocate<byte>((int)payload, zero: false, "big");
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(payload));
        Assert.That(budget.MappedBlocksLive, Is.Zero, "it needs no padding: it is above every threshold already");
        Assert.That(budget.MappedBlocksEver, Is.Zero);
    }

    [Test]
    public void TheElementSizeDoesNotMatter_ABlockOfUlongsAndOfUintsIsBackedByTheSameFloor()
    {
        var budget = new ArenaBudget(long.MaxValue);
        using var arena = new BudgetedArena(budget);
        arena.Allocate<ulong>(1 << 20, zero: false, "keys"); // 8 MiB
        arena.Allocate<uint>(1 << 20, zero: false, "pos"); // 4 MiB
        arena.Allocate<byte>(200_000, zero: false, "bytes");
        Assert.That(budget.MappedBlocksLive, Is.EqualTo(3));
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(3 * Floor));
        Assert.That(budget.LiveBytes, Is.EqualTo((8L << 20) + (4L << 20) + 200_000));
    }

    [Test]
    public void AnElementSizeThatDoesNotDivideTheFloor_StillGivesAtLeastTheFloor()
    {
        // the tuples of PH4 are 12 bytes: the floor of a test policy that is not a multiple of 12 is rounded up to a whole element, never down
        var budget = new ArenaBudget(long.MaxValue, new BlockBacking(MappedFloorBytes: 1 << 20, MappedFromPayloadBytes: 1 << 10));
        using var arena = new BudgetedArena(budget);
        arena.Allocate<PhiTuple>(1000, zero: false, "tuples"); // 12,000 bytes
        Assert.That(budget.MappedBlocksLive, Is.EqualTo(1));
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(1_048_584), "87,382 elements of 12 bytes: the smallest whole number of elements that is at least 1 MiB");
    }

    [Test]
    public void TheCap_IsChargedThePayloadOnly_AndARefusedBlockIsNeverAllocated()
    {
        var budget = new ArenaBudget(3L << 20);
        using var arena = new BudgetedArena(budget);
        arena.Allocate<byte>(2 << 20, zero: false, "a");
        arena.Allocate<byte>(1 << 20, zero: false, "b"); // exactly the cap: two padded blocks of 32 MiB each behind 3 MiB
        Assert.That(budget.LiveBytes, Is.EqualTo(3L << 20));
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(2 * Floor));
        ArenaBudgetExceededException e = Assert.Throws<ArenaBudgetExceededException>(() => arena.Allocate<byte>(1, zero: false, "c"))!;
        Assert.That(e.Message, Does.Contain("'c'"));
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(2 * Floor), "the refused block has no backing");
        Assert.That(budget.MappedBlocksEver, Is.EqualTo(2));
        Assert.That(budget.PeakBytes, Is.EqualTo(3L << 20));
        Assert.That(budget.PhysicalPeakBytes, Is.EqualTo(2 * Floor));
    }

    [Test]
    public void AZeroedMappedBlock_IsZeroOverItsWholePayload_AndNeighboursDoNotOverlap()
    {
        var budget = new ArenaBudget(long.MaxValue);
        using var arena = new BudgetedArena(budget);
        const int Length = 3 << 20;
        Buf<byte> a = arena.Allocate<byte>(Length, zero: true, "a");
        Buf<byte> b = arena.Allocate<byte>(Length, zero: true, "b");
        Assert.That(budget.MappedBlocksLive, Is.EqualTo(2));
        Assert.That(a.AsSpan(Length).ToArray().Any(x => x != 0) || b.AsSpan(Length).ToArray().Any(x => x != 0), Is.False, "zero: true is zero, as the allocator gave the pages");
        a.Fill(0xA5, Length);
        b.Fill(0x5A, Length);
        Assert.That(a.AsSpan(Length).ToArray().All(x => x == 0xA5), Is.True);
        Assert.That(b.AsSpan(Length).ToArray().All(x => x == 0x5A), Is.True);
    }

    [Test]
    public void ReleaseTo_FreesTheNewestBlocksFirst_AndGivesTheBackingBack()
    {
        var budget = new ArenaBudget(long.MaxValue);
        using var arena = new BudgetedArena(budget);
        arena.Allocate<byte>(1000, zero: false, "keep"); // small
        int mark = arena.Mark();
        arena.Allocate<byte>(1 << 20, zero: false, "m1");
        arena.Allocate<byte>(100, zero: false, "tiny");
        arena.Allocate<byte>(5 << 20, zero: false, "m2");
        Assert.That(budget.MappedBlocksLive, Is.EqualTo(2));
        long peak = budget.PhysicalPeakBytes;
        arena.ReleaseTo(mark);
        Assert.That(budget.MappedBlocksLive, Is.Zero);
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(1000), "only the block before the mark is left");
        Assert.That(budget.LiveBytes, Is.EqualTo(1000));
        Assert.That(budget.MappedBlocksEver, Is.EqualTo(2), "the history stays");
        Assert.That(budget.PhysicalPeakBytes, Is.EqualTo(peak));
        Assert.That(budget.PhysicalEverBytes, Is.EqualTo(1000 + (2 * Floor) + 100));
        arena.Allocate<byte>(1 << 20, zero: false, "m3"); // one block again: the live backing is lower than it was, and the peak stays where it was
        Assert.That(budget.PhysicalPeakBytes, Is.EqualTo(peak));
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(1000 + Floor));
        Assert.That(budget.MappedBlocksEver, Is.EqualTo(3));
    }

    [Test]
    public void Dispose_GivesEverythingBack_AlsoAfterAFailedAllocation()
    {
        var budget = new ArenaBudget(10L << 20);
        var arena = new BudgetedArena(budget);
        arena.Allocate<byte>(4 << 20, zero: false, "a");
        arena.Allocate<byte>(4 << 20, zero: false, "b");
        Assert.Throws<ArenaBudgetExceededException>(() => arena.Allocate<byte>(4 << 20, zero: false, "c"));
        Assert.That(budget.MappedBlocksLive, Is.EqualTo(2));
        arena.Dispose();
        arena.Dispose(); // twice is the same
        Assert.That(budget.MappedBlocksLive, Is.Zero);
        Assert.That(budget.PhysicalLiveBytes, Is.Zero);
        Assert.That(budget.LiveBytes, Is.Zero);
        Assert.That(budget.MappedBlocksEver, Is.EqualTo(2));
    }

    [Test]
    public void TwoArenasThatShareABudget_CountTheirBlocksTogether_AndEachReturnsItsOwn()
    {
        var budget = new ArenaBudget(long.MaxValue);
        using var one = new BudgetedArena(budget);
        var two = new BudgetedArena(budget);
        one.Allocate<byte>(1 << 20, zero: false, "x");
        two.Allocate<byte>(1 << 20, zero: false, "y");
        two.Allocate<byte>(2 << 20, zero: false, "z");
        Assert.That(budget.MappedBlocksLive, Is.EqualTo(3));
        two.Dispose();
        Assert.That(budget.MappedBlocksLive, Is.EqualTo(1));
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(Floor));
    }

    [Test]
    public void AGuardedArena_KeepsExactBlocks_AndItsCanaryStandsAtTheEndOfThePayload()
    {
        // a guarded arena is a test arena: its canary must stand right behind the payload, so it is not padded
        var budget = new ArenaBudget(long.MaxValue);
        using var arena = new BudgetedArena(budget, ArenaOptions.Guarded());
        const int Length = 1 << 18; // 1 MiB of ints
        Buf<int> b = arena.Allocate<int>(Length, zero: true, "victim");
        Assert.That(budget.MappedBlocksLive, Is.Zero);
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(4L * Length));
        Assert.Throws<EsaMemoryViolationException>(() =>
        {
            b[Length] = 0x13579BDF; // the checked build throws here, the release build writes into the canary
            arena.VerifyCanaries();
        });
    }

    [Test]
    public void APaddedBlock_IsBoundedByItsPayload_InTheCheckedBuild()
    {
        // the view of a padded block is its payload, not its backing: the checked build throws one element behind it; the release build is a bare pointer and the write lands in the backing (nothing else is there)
        var budget = new ArenaBudget(long.MaxValue);
        using var arena = new BudgetedArena(budget);
        const int Length = 1 << 20;
        Buf<byte> b = arena.Allocate<byte>(Length, zero: true, "padded");
        Assert.That(budget.MappedBlocksLive, Is.EqualTo(1));
        b[Length - 1] = 1;
        if (EsaBuild.BoundsChecked) Assert.Throws<EsaMemoryViolationException>(() => b[Length] = 1);
        else Assert.DoesNotThrow(() => b[Length] = 1);
    }

    [Test]
    public unsafe void AGuardedArena_ThatFindsADamagedCanary_StillGivesTheBookkeepingBack()
    {
        var budget = new ArenaBudget(long.MaxValue);
        var arena = new BudgetedArena(budget, ArenaOptions.Guarded());
        Buf<int> b = arena.Allocate<int>(1 << 18, zero: true, "victim");
        b.Pointer[1 << 18] = 0x13579BDF; // one element behind the payload: into the guard band (through the pointer: the checked build would refuse the access)
        Assert.Throws<EsaMemoryViolationException>(() => arena.ReleaseTo(0));
        Assert.That(budget.PhysicalLiveBytes, Is.Zero, "the block was freed and its backing given back although the arena threw");
        Assert.That(budget.LiveBytes, Is.Zero);
        arena.Dispose();
    }

    [Test]
    public void ATestPolicy_IsApplied_ByEveryArenaOfTheBudget()
    {
        var budget = new ArenaBudget(long.MaxValue, new BlockBacking(MappedFloorBytes: 64 << 10, MappedFromPayloadBytes: 4 << 10));
        using var arena = new BudgetedArena(budget);
        arena.Allocate<byte>((4 << 10) - 1, zero: false, "below");
        arena.Allocate<byte>(4 << 10, zero: false, "at");
        arena.Allocate<byte>((64 << 10) - 1, zero: false, "top");
        arena.Allocate<byte>(64 << 10, zero: false, "floor");
        Assert.That(budget.MappedBlocksLive, Is.EqualTo(2));
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo((4 << 10) - 1 + (64 << 10) + (64 << 10) + (64 << 10)));
    }

    [Test]
    public void AnOffBudget_IsTheHead_EveryBlockIsItsPayload()
    {
        var budget = new ArenaBudget(long.MaxValue, BlockBacking.Off);
        using var arena = new BudgetedArena(budget);
        arena.Allocate<byte>(8 << 20, zero: false, "a");
        arena.Allocate<byte>(1 << 20, zero: false, "b");
        Assert.That(budget.PhysicalLiveBytes, Is.EqualTo(9L << 20));
        Assert.That(budget.MappedBlocksEver, Is.Zero);
    }

    // ------------------------------------------------------------------------------------------------ the phases of the builder at a small geometry

    private static readonly BlockBacking SmallPolicy = new(MappedFloorBytes: 1 << 20, MappedFromPayloadBytes: 1 << 10);

    private (SortStatsView Stats, uint[] Sa) Sort(SaCase c, ArenaBudget budget, int threads, long leaf, Action<string>? trace = null, string tag = "")
    {
        DifferenceCover cover = DifferenceCover.Create(13);
        string textPath = SaRun.WriteText(_dir, c, tag);
        using MappedTextReader reader = MappedTextReader.Open(textPath, c.N, c.Bits);
        using RankTable ranks = RankTable.Open(SaInputs.WriteRankFile(_dir, c, cover, $"r{tag}.bin"), cover, c.N);
        var sink = new MemorySaSink(c.N + 1);
        SortOptions o = SaTiny.Sort(_dir.Sub("scratch" + tag), 2, threads) with { Budget = budget, LeafCapacity = leaf, ArenaGuards = null, Trace = trace };
        SortStats stats = BucketSorter.Run(reader, o, sink, ranks);
        return (new SortStatsView(stats.Leaves, stats.Partitions), sink.Data);
    }

    private readonly record struct SortStatsView(long Leaves, long Partitions);

    [Test]
    public void Ph3_PadsTheBlocksOfItsLeafSorters_ReturnsThemAtTheEnd_AndTheSuffixArrayIsTheSame()
    {
        SaCase c = SaCase.Of(StringFamilies.RandomDna(6000, 11));
        var off = new ArenaBudget(long.MaxValue, BlockBacking.Off);
        var on = new ArenaBudget(long.MaxValue, SmallPolicy);
        (SortStatsView s0, uint[] sa0) = Sort(c, off, 1, 256, tag: "a");
        (SortStatsView s1, uint[] sa1) = Sort(c, on, 1, 256, tag: "b");
        Assert.That(sa1, Is.EqualTo(sa0), "the output does not depend on the backing");
        Assert.That(s1.Leaves, Is.EqualTo(s0.Leaves));
        Assert.That(on.MappedBlocksEver, Is.EqualTo(4), "one leaf sorter of four blocks (keys, keys2, pos, pos2) for the one worker: the number of blocks is the sorter's, not a count of the buckets (" + s1.Leaves + " leaves)");
        Assert.That(on.PhysicalEverBytes, Is.EqualTo(4L << 20));
        Assert.That(on.PeakBytes, Is.EqualTo(off.PeakBytes), "the cap sees the same payload");
        Assert.That(on.MappedBlocksLive, Is.Zero, "nothing is live when the phase is done");
        Assert.That(on.PhysicalLiveBytes, Is.Zero);
        Assert.That(off.MappedBlocksEver, Is.Zero);
    }

    [TestCase(3000, 3)]
    [TestCase(12000, 3)]
    [TestCase(48000, 3)]
    public void Ph3_TheNumberOfPaddedBlocksIsBoundedByTheWorkers_WhateverN(int n, int threads)
    {
        SaCase c = SaCase.Of(StringFamilies.RandomDna(n, 5));
        var budget = new ArenaBudget(long.MaxValue, SmallPolicy);
        Sort(c, budget, threads, 256);
        Assert.That(budget.MappedBlocksEver, Is.InRange(4, 4 * threads), $"n = {n}: a leaf sorter of four blocks per worker that ran a leaf");
        Assert.That(budget.PhysicalEverBytes, Is.EqualTo(budget.MappedBlocksEver << 20));
        Assert.That(budget.PhysicalPeakBytes, Is.LessThanOrEqualTo((long)4 * threads << 20));
        Assert.That(budget.MappedBlocksLive, Is.Zero);
        Assert.That(budget.PhysicalLiveBytes, Is.Zero);
    }

    [Test]
    public void Ph3_AFailedPhase_LeavesNothingLive()
    {
        SaCase c = SaCase.Of(StringFamilies.RandomDna(6000, 3));
        var budget = new ArenaBudget(long.MaxValue, SmallPolicy);
        int leaves = 0;
        Assert.Throws<FormatException>(() => Sort(c, budget, 3, 256, step => { if (step == "leaf" && Interlocked.Increment(ref leaves) == 6) throw new FormatException("leaf"); }));
        Assert.That(budget.MappedBlocksEver, Is.GreaterThanOrEqualTo(4), "the leaf sorters were made before the failure");
        Assert.That(budget.MappedBlocksLive, Is.Zero, "and every one of them was returned");
        Assert.That(budget.PhysicalLiveBytes, Is.Zero);
        Assert.That(budget.LiveBytes, Is.Zero);
    }

    [Test]
    public void Ph4_PadsTheBlocksOfItsTasks_ReturnsThemAtTheEnd_AndTheLcpIsTheSame()
    {
        LcpChildCase c = LcpChildCase.Of(StringFamilies.RandomDna(3000, 9));
        (string sa, string textPath) = LcpChildRun.WriteInputs(_dir, c);
        string[] hashes = new string[2];
        ArenaBudget[] budgets = [new ArenaBudget(long.MaxValue, BlockBacking.Off), new ArenaBudget(long.MaxValue, SmallPolicy)];
        for (int i = 0; i < 2; i++)
        {
            using MappedTextReader text = MappedTextReader.Open(textPath, c.N, c.Bits);
            var o = new ExtLcpOptions
            {
                ScratchDir = _dir.Sub("p4" + i),
                ChunkPositions = 600,
                Threads = 1,
                Workers = 1,
                ReadBufferBytes = 2048,
                TupleBufferBytes = 2048,
                WindowBytes = 4096,
                Budget = budgets[i],
            };
            string b = _dir.File($"l{i}.base"), v = _dir.File($"l{i}.ovf");
            ExternalLcp.Build(sa, text, b, v, o);
            hashes[i] = SaRun.Sha(b) + SaRun.Sha(v);
        }
        Assert.That(hashes[1], Is.EqualTo(hashes[0]), "the LCP does not depend on the backing");
        ArenaBudget on = budgets[1];
        Assert.That(on.MappedBlocksEver, Is.GreaterThanOrEqualTo(8), "the arrays of the tasks (Phi, rank, the permutation bits, the read and write buffers) are all above the minimum of the policy");
        Assert.That(on.PeakBytes, Is.EqualTo(budgets[0].PeakBytes), "the cap counts the payload");
        Assert.That(on.MappedBlocksLive, Is.Zero);
        Assert.That(on.PhysicalLiveBytes, Is.Zero);
        Assert.That(on.LiveBytes, Is.Zero);
    }
}

/// <summary>
/// The effect that S2.14b is for, at the block sizes of the production builder and with the allocator that is the cause (glibc; on any other system the head does not leave the memory behind and the test is green for it as well): after PH1 has freed
/// blocks of 8 and 16 MiB the threshold of the C library is above the 8 and 4 MiB blocks of the leaf sorters of PH3, which then come from the arena of their thread and stay in it. Four threads, as the builder has by default, make the sorter's four blocks
/// (24 MiB) each in two successive phases and touch every page; what RssAnon holds afterwards, with the heap of the runtime collected, is what the allocator kept. The head keeps about 96 MB of it (measured: 99 MB at the end of PH3 of a build of
/// 5 x 10^8 symbols), the padded blocks keep none.
/// </summary>
[TestFixture]
[HangLimit(120)]
public class MappedBlockRssTests
{
    private const int Threads = 4;

    private static void Touch<T>(Buf<T> block, int length)
        where T : unmanaged
        => block.Clear(length);

    private static void OnThreads(Action<int> body)
    {
        using var start = new Barrier(Threads);
        var threads = new Thread[Threads];
        Exception? failure = null;
        for (int t = 0; t < Threads; t++)
        {
            int id = t;
            threads[t] = new Thread(() =>
            {
                try
                {
                    start.SignalAndWait();
                    body(id);
                }
#pragma warning disable CA1031 // recorded and thrown on the test's thread
                catch (Exception e)
                {
                    failure = e;
                }
#pragma warning restore CA1031
            });
            threads[t].Start();
        }
        foreach (Thread th in threads) th.Join();
        if (failure is not null) throw new InvalidOperationException("a worker failed", failure);
    }

    /// <summary>One phase of the builder's shape: every worker has an arena, makes the four blocks of a leaf sorter at the production capacity (2^20 records) and touches them, and gives them all back; worker 0 also makes a window of 16 MiB first.</summary>
    private static void Phase(ArenaBudget budget, bool window)
    {
        OnThreads(id =>
        {
            using var arena = new BudgetedArena(budget);
            if (window && id == 0)
            {
                int mark = arena.Mark();
                Touch(arena.Allocate<uint>(4 << 20, zero: false, "merge.window"), 4 << 20);
                arena.ReleaseTo(mark);
            }
            Touch(arena.Allocate<ulong>(1 << 20, zero: false, "leaf.keys"), 1 << 20);
            Touch(arena.Allocate<ulong>(1 << 20, zero: false, "leaf.keys2"), 1 << 20);
            Touch(arena.Allocate<uint>(1 << 20, zero: false, "leaf.pos"), 1 << 20);
            Touch(arena.Allocate<uint>(1 << 20, zero: false, "leaf.pos2"), 1 << 20);
        });
    }

    [Test]
    public unsafe void TheBlocksOfTwoSuccessivePhases_AtTheProductionSizes_LeaveNoRssAnonBehind()
    {
        GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true);
        GC.WaitForPendingFinalizers();
        GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true);
        var reader = new RssReader();
        RssSnapshot before = reader.Read();
        // the state of the builder after PH1: a mapped block of about 30 MiB has been freed, so that the threshold of the C library stands above the blocks that follow (nothing is touched: no page of it is resident)
        NativeMemory.Free(NativeMemory.Alloc(30 << 20));
        var budget = new ArenaBudget(long.MaxValue);
        Phase(budget, window: true);
        Phase(budget, window: false);
        GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true);
        RssSnapshot after = reader.Read();
        Assert.That(budget.MappedBlocksLive, Is.Zero);
        if (!before.Available || !after.Available) return; // no /proc/self/status: nothing to measure
        double kept = (after.RssAnonKb - before.RssAnonKb) * 1024.0 / 1e6;
        Assert.That(kept, Is.LessThan(24), $"RssAnon is {kept:F1} MB higher after two phases that have freed all their blocks (the head: about 96 MB stay in the arenas of the C library)");
    }
}
