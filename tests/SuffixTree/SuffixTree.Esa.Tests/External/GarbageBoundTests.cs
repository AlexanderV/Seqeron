using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.14 (the RssAnon bound, requirement A1 of ADR-005 O11). The builder (PH4) and the Structure level distribute every tuple into the files of P chunks through a write buffer per chunk; a full buffer is appended to the file of its chunk. The buffers
/// are bounded by construction (32 KB per chunk and task, n / R chunks, native memory made once per task); what grew with n was the garbage of the append: the head opened a file for every flush and built two path strings, a <c>CountedFile</c> and a
/// <c>SafeFileHandle</c> for it, 320 bytes a flush (0.2 bytes a symbol in PH4 at 10^8, 100 MB in all at 5 x 10^8; the Structure level the same, twice). The runtime's generation 0 budget of this machine class is 250 MB, so none of it was collected and RssAnon grew
/// with n (342 MB at 5 x 10^8 against 251 MB at 10^8). What these tests pin is the allocation of the hot path, counted per thread (exact, not a sampler): none while the chunks fit the handle cache, one handle while they do not, and at no number of chunks any
/// string; and the RssAnon of the Structure level at a scaled geometry.
/// </summary>
[TestFixture]
[HangLimit(120)]
public class GarbageBoundTests
{
    [TearDown]
    public void RestoreTuning() => SesaVerifierTuning.Reset();

    /// <summary>The bytes this thread allocates while <paramref name="work"/> runs (the work is run once before, so that the first-call costs of the JIT are not counted).</summary>
    private static long Allocated(Action warm, Action work)
    {
        warm();
        long before = GC.GetAllocatedBytesForCurrentThread();
        work();
        return GC.GetAllocatedBytesForCurrentThread() - before;
    }

    // ------------------------------------------------------------------------------------------------ the append of the distribution

    [TestCase(1)]
    [TestCase(16)]
    [TestCase(63)]
    [TestCase(64)]
    public void TheAppendOfAFlush_AllocatesNothing_WhileTheChunksFitTheHandleCache(int chunks)
    {
        // 63 is the number of chunks of a text of 5 x 10^8 symbols at R = 8 M, the figure of the gate; 64 is the last number that the cache holds
        using var dir = new TempDir();
        using var scratch = new DistScratch<uint>(dir.Path, "g", chunks);
        uint[] items = new uint[100];
        const int Flushes = 4_000;
        long allocated = Allocated(() => { for (int c = 0; c < chunks; c++) scratch.Append(c, items); }, () => { for (int i = 0; i < Flushes; i++) scratch.Append(i % chunks, items); });
        Assert.That(allocated, Is.LessThan(16_384), $"{Flushes} flushes over {chunks} chunks allocated {allocated:N0} bytes ({allocated / (double)Flushes:F1} bytes a flush; a few KB are the runtime's own once in a while, a wrapper or a string a flush is 160 KB)");
    }

    [Test]
    public void TheAppendOfAFlush_AllocatesAtMostTheHandle_At375Chunks_TheChunkCountOf3x10e9AtTheDefaultR()
    {
        // 375 chunks (3 x 10^9 / 8 M) exceed any cache of open files that a process can count on (the default limit of a shell on macOS is 256): a flush may open its file, which costs the handle, and nothing else: no path string, no wrapper
        using var dir = new TempDir();
        using var scratch = new DistScratch<uint>(dir.Path, "g", 375);
        uint[] items = new uint[100];
        const int Flushes = 4_000;
        long allocated = Allocated(() => { for (int c = 0; c < 375; c++) scratch.Append(c, items); }, () => { for (int i = 0; i < Flushes; i++) scratch.Append((i * 7919) % 375, items); });
        Assert.That(allocated / (double)Flushes, Is.LessThan(128), $"{allocated:N0} bytes for {Flushes} flushes: {allocated / (double)Flushes:F0} bytes a flush (the head: 320)");
    }

    [Test]
    public void TheRead_OfTheChunksThatAreAppended_IsWhatWasAppended_AlsoWhenTheHandlesWereClosedAndOpenedAgain()
    {
        // 300 chunks and 5 appends each in an order that makes every chunk lose its handle between two of its appends (a cache of 64 holds the last 64 chunks only)
        using var dir = new TempDir();
        var counters = new IoCounters();
        using var scratch = new DistScratch<uint>(dir.Path, "e", 300, counters);
        var expected = new List<uint>[300];
        for (int c = 0; c < 300; c++) expected[c] = [];
        uint next = 1;
        for (int round = 0; round < 5; round++)
        {
            for (int k = 0; k < 300; k++)
            {
                int c = (k * 97 + round * 31) % 300;
                uint[] items = [next++, next++, next++];
                scratch.Append(c, items);
                expected[c].AddRange(items);
            }
        }
        for (int c = 0; c < 300; c++)
        {
            Assert.That(scratch.Entries(c), Is.EqualTo(expected[c].Count), $"entries of chunk {c}");
            var got = new List<uint>();
            using (DistReader<uint> r = scratch.OpenReader(c))
            {
                var buf = new uint[4];
                int n;
                while ((n = r.Read(buf)) > 0) got.AddRange(buf.AsSpan(0, n).ToArray());
            }
            Assert.That(got, Is.EqualTo(expected[c]), $"content of chunk {c}");
        }
        Assert.That(counters.WriteBytes, Is.EqualTo(300L * 5 * 3 * 4), "the counted write bytes are those of the flushes, as before");
        Assert.That(counters.ScratchLiveBytes, Is.EqualTo(300L * 5 * 3 * 4));
    }

    [Test]
    public void ADeletedChunk_CanBeWrittenAgain_AndTheFileOfItIsNew()
    {
        using var dir = new TempDir();
        var counters = new IoCounters();
        using var scratch = new DistScratch<uint>(dir.Path, "d", 3, counters);
        scratch.Append(1, [1, 2, 3]);
        scratch.Append(1, [4]);
        scratch.Delete(1);
        Assert.That(File.Exists(scratch.PathOf(1)), Is.False, "the file of a consumed chunk is removed");
        Assert.That(counters.ScratchLiveBytes, Is.Zero);
        scratch.Append(1, [9, 8]);
        Assert.That(new FileInfo(scratch.PathOf(1)).Length, Is.EqualTo(8), "the chunk starts again at its first byte: a handle of the deleted file is not written to");
        using DistReader<uint> r = scratch.OpenReader(1);
        var buf = new uint[4];
        Assert.That(r.Read(buf), Is.EqualTo(2));
        Assert.That((buf[0], buf[1]), Is.EqualTo((9u, 8u)));
    }

    [Test]
    public void TheWriteHandlesOpen_AtThe375Chunks_AreFewerThanTheCap_AndAreClosedWhenTheScratchIsDisposed()
    {
        // the limit of open files of a shell on macOS is 256: the files of 375 chunks (and 375 of the second distribution) cannot be held open
        if (!OperatingSystem.IsLinux()) Assert.Pass("the open files of the process are counted through /proc/self/fd");
        using var dir = new TempDir();
        int peak = 0;
        using (var scratch = new DistScratch<uint>(dir.Path, "h", 375))
        {
            uint[] items = new uint[10];
            for (int round = 0; round < 3; round++)
            {
                for (int k = 0; k < 375; k++)
                {
                    scratch.Append((k * 7) % 375, items);
                    if (k % 25 == 0) peak = Math.Max(peak, OpenFilesUnder(dir.Path));
                }
            }
            Assert.That(OpenFilesUnder(dir.Path), Is.EqualTo(64), "files of the scratch held open by the process after the appends: the cache is full, and not more");
        }
        Assert.That(OpenFilesUnder(dir.Path), Is.Zero, "the disposal of the scratch closes the files that it kept open");
        Assert.That(peak, Is.EqualTo(64));
    }

    [Test]
    public void TheHandleThatHasBeenOpenLongest_IsTheOneThatIsClosed()
    {
        if (!OperatingSystem.IsLinux()) Assert.Pass("the open files of the process are counted through /proc/self/fd");
        using var dir = new TempDir();
        using var scratch = new DistScratch<uint>(dir.Path, "f", 200);
        for (int c = 0; c < 64; c++) scratch.Append(c, [1]);
        Assert.That(OpenChunks(dir.Path), Is.EqualTo(Enumerable.Range(0, 64)), "the cache is full");
        scratch.Append(64, [1]);
        Assert.That(OpenChunks(dir.Path), Is.EqualTo(Enumerable.Range(1, 64)), "the first to be opened was the first to be closed");
        for (int c = 65; c < 200; c++) scratch.Append(c, [1]);
        Assert.That(OpenChunks(dir.Path), Is.EqualTo(Enumerable.Range(136, 64)), "after more than a round of the ring: the 64 last");
        scratch.Append(140, [1]); // a chunk that has a handle is a hit: nothing is opened or closed
        Assert.That(OpenChunks(dir.Path), Is.EqualTo(Enumerable.Range(136, 64)));
    }

    private static int[] OpenChunks(string directory)
    {
        var chunks = new List<int>();
        foreach (string fd in Directory.EnumerateFileSystemEntries("/proc/self/fd"))
        {
            string? target = new FileInfo(fd).LinkTarget;
            if (target is not null && target.StartsWith(directory, StringComparison.Ordinal)) chunks.Add(int.Parse(Path.GetFileNameWithoutExtension(target).Split('-')[1]));
        }
        chunks.Sort();
        return [.. chunks];
    }

    private static int OpenFilesUnder(string directory)
    {
        int count = 0;
        foreach (string fd in Directory.EnumerateFileSystemEntries("/proc/self/fd"))
        {
            string? target = new FileInfo(fd).LinkTarget;
            if (target is not null && target.StartsWith(directory, StringComparison.Ordinal)) count++;
        }
        return count;
    }


    [Test]
    public void TheConstants_OfTheHandleCacheAndOfTheBound_AreThoseOfTheDesign()
    {
        Assert.That(DistScratch<uint>.MaxOpenWriters, Is.EqualTo(64), "64 + 64 files of the two distributions: far below the 256 open files that a shell on macOS allows");
        Assert.That(GarbageBound.CollectEveryBytes, Is.EqualTo(2L << 20), "2 MB of managed allocation between two collections: the garbage that is in the resident pages when the next one runs");
    }

    [Test]
    public void TheBuffersOfTheStructureLevel_AreThoseOfTheDesign_AtTheDefaults()
    {
        // a chunk of 4 Mi positions (50 MB of slots), a write buffer of 32 KB for each chunk, a read buffer of 1 MiB: the live memory of the pass above its bitmap, which does not depend on n
        SesaVerifierTuning.Reset();
        Assert.That(SesaVerifierTuning.ChunkSymbols, Is.EqualTo(1 << 22));
        Assert.That(SesaVerifierTuning.DefaultChunkSymbols, Is.EqualTo(1 << 22));
        Assert.That(SesaVerifierTuning.TupleBufferBytes, Is.EqualTo(32 * 1024));
        Assert.That(SesaVerifierTuning.DefaultTupleBufferBytes, Is.EqualTo(32 * 1024));
        Assert.That(StructureLcpStage.ReadBufferBytes, Is.EqualTo(1 << 20));
        Assert.That(SesaVerifierTuning.StackEntries, Is.EqualTo(1 << 22));
    }

    [Test]
    public void PathOf_OfAChunkOutsideTheRange_IsTheNameOfThatChunk_NotAnException()
    {
        using var dir = new TempDir();
        using var scratch = new DistScratch<uint>(dir.Path, "p", 3);
        Assert.That(Path.GetFileName(scratch.PathOf(3)), Is.EqualTo("p-00000003.bin"), "the first chunk past the range");
        Assert.That(Path.GetFileName(scratch.PathOf(100)), Is.EqualTo("p-00000100.bin"));
        Assert.That(Path.GetFileName(scratch.PathOf(2)), Is.EqualTo("p-00000002.bin"));
        string first = scratch.PathOf(2);
        Assert.That(scratch.PathOf(2), Is.SameAs(first), "made once");
    }

    [Test]
    public void AnAppendAfterTheHandlesWereClosed_OpensItsChunkAgain_AndTheOldContentIsKept()
    {
        using var dir = new TempDir();
        using var scratch = new DistScratch<uint>(dir.Path, "c", 200);
        for (int c = 0; c < 200; c++) scratch.Append(c, [(uint)c]);
        scratch.CloseWriters();
        if (OperatingSystem.IsLinux()) Assert.That(OpenFilesUnder(dir.Path), Is.Zero, "every handle is closed");
        for (int c = 0; c < 200; c++) scratch.Append((c * 3) % 200, [(uint)(1000 + c)]);
        for (int c = 0; c < 200; c++)
        {
            using DistReader<uint> r = scratch.OpenReader(c);
            var buf = new uint[4];
            Assert.That(r.Read(buf), Is.EqualTo(2), $"chunk {c}");
            Assert.That(buf[0], Is.EqualTo((uint)c), $"chunk {c}: what was written before the close is kept");
        }
        if (OperatingSystem.IsLinux()) Assert.That(OpenFilesUnder(dir.Path), Is.EqualTo(64), "the cache fills again, and not past its cap");
    }

    [Test]
    public void DeletingChunks_BetweenAppends_KeepsTheCacheConsistent()
    {
        // the chunks 0 .. 99 are filled and deleted in turn while 100 .. 299 keep being written: the ring of the open handles must forget the deleted chunks
        using var dir = new TempDir();
        var counters = new IoCounters();
        using var scratch = new DistScratch<uint>(dir.Path, "x", 300, counters);
        var expected = new Dictionary<int, List<uint>>();
        uint next = 1;
        for (int round = 0; round < 4; round++)
        {
            for (int c = 0; c < 300; c++)
            {
                if (round == 3 && c < 100) continue;
                uint[] items = [next++, next++];
                scratch.Append(c, items);
                if (!expected.TryGetValue(c, out List<uint>? list)) expected[c] = list = [];
                list.AddRange(items);
                if (c < 100 && round == 1)
                {
                    scratch.Delete(c);
                    expected.Remove(c);
                }
            }
        }
        for (int c = 0; c < 300; c++)
        {
            if (!expected.TryGetValue(c, out List<uint>? want)) want = [];
            var got = new List<uint>();
            using (DistReader<uint> r = scratch.OpenReader(c))
            {
                var buf = new uint[8];
                int n;
                while ((n = r.Read(buf)) > 0) got.AddRange(buf.AsSpan(0, n).ToArray());
            }
            Assert.That(got, Is.EqualTo(want), $"chunk {c}");
        }
        if (OperatingSystem.IsLinux()) Assert.That(OpenFilesUnder(dir.Path), Is.LessThanOrEqualTo(64));
        long expectedBytes = expected.Values.Sum(l => l.Count) * 4L;
        Assert.That(counters.ScratchLiveBytes, Is.EqualTo(expectedBytes));
    }

    [Test]
    public void FourTasksThatOpenTheSameChunkAtOnce_KeepOneHandleEach_AndLoseNoEntry()
    {
        // the file of a chunk is opened outside the lock: when several tasks meet a chunk without a handle, one handle is kept and the others are closed again
        using var dir = new TempDir();
        using var scratch = new DistScratch<uint>(dir.Path, "r", 64);
        using var barrier = new Barrier(4);
        var failures = new List<Exception>();
        Thread[] threads = [.. Enumerable.Range(0, 4).Select(t => new Thread(() =>
        {
            try
            {
                for (int c = 0; c < 64; c++)
                {
                    barrier.SignalAndWait();
                    scratch.Append(c, [(uint)(c * 10 + t)]);
                }
            }
            catch (Exception e)
            {
                lock (failures) failures.Add(e);
            }
        }))];
        foreach (Thread t in threads) t.Start();
        foreach (Thread t in threads) t.Join();
        Assert.That(failures, Is.Empty, string.Join("; ", failures.Select(f => f.Message)));
        if (OperatingSystem.IsLinux()) Assert.That(OpenFilesUnder(dir.Path), Is.EqualTo(64), "one handle for each of the 64 chunks: the handles that lost the race were closed");
        for (int c = 0; c < 64; c++)
        {
            using DistReader<uint> r = scratch.OpenReader(c);
            var buf = new uint[8];
            Assert.That(r.Read(buf), Is.EqualTo(4), $"chunk {c}");
            Assert.That(buf.Take(4).OrderBy(x => x), Is.EqualTo(Enumerable.Range(0, 4).Select(t => (uint)(c * 10 + t))), $"chunk {c}: the four entries of the four tasks");
        }
    }


    [Test]
    public void ManyTasksAppendingAtRandomToMoreChunksThanTheCache_LoseNoEntry_AndNeverUseAClosedHandle()
    {
        // the handles of 300 chunks come and go while four tasks append: a handle that is closed under a task that has borrowed it would be an ObjectDisposedException, a file written twice or not at all a wrong count
        using var dir = new TempDir();
        var counters = new IoCounters();
        using var scratch = new DistScratch<uint>(dir.Path, "s", 300, counters);
        const int Tasks = 4, Appends = 6_000;
        var failures = new List<Exception>();
        Thread[] threads = [.. Enumerable.Range(0, Tasks).Select(t => new Thread(() =>
        {
            try
            {
                var rng = new Random(1000 + t);
                for (int i = 0; i < Appends; i++) scratch.Append(rng.Next(300), [(uint)((t << 24) | i), (uint)i]);
            }
            catch (Exception e)
            {
                lock (failures) failures.Add(e);
            }
        }))];
        foreach (Thread t in threads) t.Start();
        foreach (Thread t in threads) t.Join();
        Assert.That(failures, Is.Empty, string.Join("; ", failures.Select(f => f.ToString())));
        long total = 0;
        var seen = new HashSet<uint>();
        for (int c = 0; c < 300; c++)
        {
            using DistReader<uint> r = scratch.OpenReader(c);
            total += r.Count;
            var buf = new uint[64];
            int n;
            while ((n = r.Read(buf)) > 0)
            {
                for (int k = 0; k < n; k += 2) Assert.That(seen.Add(buf[k]), Is.True, "an entry written twice, or one entry over another");
            }
        }
        Assert.That(total, Is.EqualTo(2L * Tasks * Appends), "every entry of every append is in its chunk");
        Assert.That(seen, Has.Count.EqualTo(Tasks * Appends));
        Assert.That(counters.WriteBytes, Is.EqualTo(8L * Tasks * Appends));
        if (OperatingSystem.IsLinux()) Assert.That(OpenFilesUnder(dir.Path), Is.LessThanOrEqualTo(64));
    }

    [Test]
    public void TheBytesOfOneTaskOfPh4_AtTheReferenceGeometry_AreTheSumOfItsBuffers()
    {
        // 3 x 10^9 symbols, R = 8 M (375 chunks, 376 rank chunks): the Phi and the rank arrays of R entries, the bitmap of R bits, a read buffer of 1 MiB and a write buffer of 32 KB for each of the 376 rank chunks
        var o = new ExtLcpOptions { ScratchDir = "s", ChunkPositions = 8_000_000 };
        long phiAndRank = 2 * 4 * 8_000_000L;
        long seen = 8_000_000 / 64 * 8;
        long read = (1_048_576 / 12) * 12L;
        long tuples = (32_768 / 8) * 8L * 376;
        Assert.That(ExternalLcp.WorkerBytes(3_000_000_000, o), Is.EqualTo(phiAndRank + seen + read + tuples).And.EqualTo(78_369_340));
        // a text shorter than a chunk holds one chunk of its own length and one rank chunk
        Assert.That(ExternalLcp.WorkerBytes(1_000, o), Is.EqualTo((8 * 1_000L) + ((1_000 + 63) / 64 * 8) + read + ((32_768 / 8) * 8L)));
    }

    [Test]
    public void ThePeakOfTheArenas_OfPh4WithOneTask_IsTheBytesOfThatTask_AtAnyNumberOfChunks()
    {
        // the buffers of the tasks are made once, for the chunks of the whole text, not once per chunk: the live native memory of PH4 is the bytes of the tasks, and a task at 20 chunks and at 200 chunks holds what WorkerBytes says
        using var dir = new TempDir();
        (LcpChildCase c, string sa, string textPath) = Inputs(dir, 20_000, 24);
        foreach (long r in new long[] { 1_000, 100 })
        {
            var budget = new ArenaBudget(long.MaxValue);
            using MappedTextReader text = MappedTextReader.Open(textPath, c.N, c.Bits);
            var o = new ExtLcpOptions { ScratchDir = dir.Sub($"p{r}"), ChunkPositions = r, Threads = 1, Workers = 1, ReadBufferBytes = 64, TupleBufferBytes = 64, Budget = budget };
            ExternalLcp.Build(sa, text, dir.File($"o{r}.base"), dir.File($"o{r}.ovf"), o);
            Assert.That(budget.PeakBytes, Is.EqualTo(ExternalLcp.WorkerBytes(c.N, o)), $"R = {r}: {20_000 / r} chunks");
            Assert.That(budget.LiveBytes, Is.Zero, "everything is given back");
        }
    }

    // ------------------------------------------------------------------------------------------------ the owners close the handles when their distribution is done

    [Test]
    public void Ph4_ClosesTheWriteHandlesOfAStep_WhenItEnds()
    {
        if (!OperatingSystem.IsLinux()) Assert.Pass("the open files of the process are counted through /proc/self/fd");
        using var dir = new TempDir();
        (LcpChildCase c, string sa, string textPath) = Inputs(dir, 20_000, 23);
        using MappedTextReader text = MappedTextReader.Open(textPath, c.N, c.Bits);
        var open = new Dictionary<string, int>();
        string scratch = dir.Sub("scratch");
        var o = new ExtLcpOptions { ScratchDir = scratch, ChunkPositions = 200, Threads = 2, Workers = 2, TupleBufferBytes = 64, Trace = step => open[step] = OpenFilesUnder(scratch) };
        ExternalLcp.Build(sa, text, dir.File("o.base"), dir.File("o.ovf"), o);
        Assert.That(open.Keys, Is.SupersetOf(new[] { "b1", "b2", "b3" }));
        Assert.That(open["b2"], Is.Zero, "the Phi chunks are only read from B2 on: their write handles are closed");
        Assert.That(open["b3"], Is.Zero, "the rank chunks are only read in B3: no write handle of the scratch is open");
    }

    [Test]
    public void TheStructureLevel_ClosesTheWriteHandlesOfAStep_WhenItEnds()
    {
        if (!OperatingSystem.IsLinux()) Assert.Pass("the open files of the process are counted through /proc/self/fd");
        using var dir = new TempDir();
        string path = ContainerOf(dir, 20_000, 4);
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = 200;
        SesaVerifierTuning.TupleBufferBytes = 48;
        var open = new Dictionary<string, int>();
        SesaVerifierTuning.Trace = step => open[step] = OpenFilesUnder(work);
        OpenAtStructure(path, work);
        Assert.That(open.Keys, Is.SupersetOf(new[] { "b1", "b2", "b3", "end" }));
        Assert.That(open["b2"], Is.Zero, "the Phi chunks are only read from B2 on");
        Assert.That(open["b3"], Is.Zero, "the rank chunks are only read in B3");
        Assert.That(open["end"], Is.Zero);
    }

    // ------------------------------------------------------------------------------------------------ PH4 at a scaled geometry

    private static (LcpChildCase Case, string Sa, string Text) Inputs(TempDir dir, int n, ulong seed)
    {
        LcpChildCase c = LcpChildCase.Of(StringFamilies.RandomDna(n, seed));
        (string sa, string text) = LcpChildRun.WriteInputs(dir, c);
        return (c, sa, text);
    }

    private static long Ph4Allocation(TempDir dir, LcpChildCase c, string sa, string textPath, long chunkPositions, int tupleBufferBytes, string tag)
    {
        using MappedTextReader text = MappedTextReader.Open(textPath, c.N, c.Bits);
        ExtLcpOptions Options(string t) => new()
        {
            ScratchDir = dir.Sub("scratch-" + t),
            ChunkPositions = chunkPositions,
            Threads = 1,
            Workers = 1,
            TupleBufferBytes = tupleBufferBytes,
        };
        return Allocated(() => ExternalLcp.Build(sa, text, dir.File($"w-{tag}.base"), dir.File($"w-{tag}.ovf"), Options("w" + tag)), () => ExternalLcp.Build(sa, text, dir.File($"m-{tag}.base"), dir.File($"m-{tag}.ovf"), Options("m" + tag)));
    }

    [Test]
    public void Ph4_AtAScaledGeometryOf60Chunks_AllocatesNothingPerFlush()
    {
        // 60,000 symbols in 60 chunks (R = 1,000), a buffer of 64 bytes (5 Phi tuples, 8 rank tuples): about 20,000 flushes, which allocated 6 MB at the head; the build allocates its tables once
        using var dir = new TempDir();
        (LcpChildCase c, string sa, string text) = Inputs(dir, 60_000, 21);
        long allocated = Ph4Allocation(dir, c, sa, text, 1_000, 64, "a");
        Assert.That(allocated, Is.LessThan(256 << 10), $"PH4 of {c.N} symbols in 60 chunks allocated {allocated:N0} bytes (the head: 6.8 MB)");
    }

    [Test]
    public void Ph4_AtAScaledGeometryOf375Chunks_AllocatesAtMostTheHandleOfAFlush()
    {
        // the chunk count of 3 x 10^9 symbols: 60,000 symbols with R = 160; about 20,000 flushes
        using var dir = new TempDir();
        (LcpChildCase c, string sa, string text) = Inputs(dir, 60_000, 22);
        long allocated = Ph4Allocation(dir, c, sa, text, 160, 64, "b");
        Assert.That(allocated, Is.LessThan(2_500_000), $"PH4 of {c.N} symbols in 375 chunks allocated {allocated:N0} bytes (the head: 7.2 MB)");
    }

    // ------------------------------------------------------------------------------------------------ the Structure level at a scaled geometry

    private static string ContainerOf(TempDir dir, int symbols, int width)
    {
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(StringFamilies.Random(symbols, 4, 31)), psi: true, codec: ChildCodec.Packed);
        if (width == 5) image = Sesa5Encoder.Encode(image);
        string path = dir.File($"c{symbols}-{width}.sesa");
        File.WriteAllBytes(path, image);
        return path;
    }

    private static void OpenAtStructure(string path, string work)
    {
        using SesaFile file = SesaFile.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, WorkDirectory = work });
        Assert.That(file.Report.SaScans, Is.EqualTo(2));
    }

    [TestCase(4, 1_000)]
    [TestCase(5, 1_000)]
    [TestCase(4, 80)]
    public void TheStructureLevel_AtAScaledGeometry_AllocatesNothingPerFlush(int width, int chunkSymbols)
    {
        // 30,000 symbols in 30 (or 375) chunks with a buffer of four tuples: about 15,000 flushes of the two distributions, which allocated 6 MB above the opening at the default tuning at the head; the pass allocates its tables once
        using var dir = new TempDir();
        string path = ContainerOf(dir, 30_000, width);
        string work = dir.Sub("work");
        long defaults = Allocated(() => OpenAtStructure(path, work), () => OpenAtStructure(path, work));
        Assert.That(defaults, Is.LessThan(1_900_000), $"the opening at the default tuning allocates the tables of 30,000 symbols (the stack of the child check 0.96 MB, the slots 0.36 MB, the read buffer 0.36 MB, the text block 64 KB: 1.76 MB), not a buffer of the size of the tuning: {defaults:N0} bytes");
        SesaVerifierTuning.ChunkSymbols = chunkSymbols;
        SesaVerifierTuning.TupleBufferBytes = 48;
        long scaled = Allocated(() => OpenAtStructure(path, work), () => OpenAtStructure(path, work));
        long above = scaled - defaults;
        Assert.That(above, Is.LessThan(chunkSymbols == 80 ? 2L << 20 : 256 << 10), $"the Structure level of 30,000 symbols in {30_000 / chunkSymbols} chunks allocated {above:N0} bytes more than at the default tuning ({defaults:N0})");
    }

    // ------------------------------------------------------------------------------------------------ RssAnon

    /// <summary>The peak of RssAnon above its value before the work, in MB (10^6 bytes), sampled every 2 ms; the heap is collected first, so that the garbage of the tests before this one is not in the figure.</summary>
    private static double RssAnonRise(Action work)
    {
        GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true); // also gives the free regions of the heap back: the work then has to touch new pages for its garbage, as a build in a fresh process does
        GC.WaitForPendingFinalizers();
        GC.Collect(2, GCCollectionMode.Aggressive, blocking: true, compacting: true);
        var reader = new RssReader();
        RssSnapshot before = reader.Read();
        if (!before.Available)
        {
            work(); // no /proc/self/status (not Linux): the work runs and the rise is not measured
            return 0;
        }
        using var sampler = new RssSampler(reader, 2);
        sampler.Start();
        work();
        RssStats stats = sampler.Stop();
        return (stats.MaxRssAnonKb - before.RssAnonKb) * 1024.0 / 1e6;
    }

    [Test]
    public void TheRssAnonOfTheStructureLevel_AtAScaledGeometry_DoesNotGrowWithTheNumberOfFlushes()
    {
        // 300,000 symbols in 600 chunks of 500 with a buffer of four tuples: 150,000 flushes, 48 MB of garbage at the head that the 250 MB generation 0 budget of this class of machine leaves in place; the tables of the pass are 4 MB
        using var dir = new TempDir();
        string path = ContainerOf(dir, 300_000, 4);
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = 500;
        SesaVerifierTuning.TupleBufferBytes = 48;
        OpenAtStructure(path, work); // the first opening compiles the generic instances
        double rise = RssAnonRise(() => OpenAtStructure(path, work));
        Assert.That(rise, Is.LessThan(24), $"the RssAnon of the Structure level rose by {rise:F1} MB over 150,000 flushes");
    }

    // ------------------------------------------------------------------------------------------------ the bound on the garbage of a miss

    /// <summary>A <see cref="GarbageBound"/> over counters that the test moves: nothing of the real collector is involved.</summary>
    private sealed class Fake
    {
        internal long Allocated;
        internal int Collections;
        internal int Collected;

        internal GarbageBound Bound() => new(() => Volatile.Read(ref Allocated), () => Volatile.Read(ref Collections), () => { Interlocked.Increment(ref Collected); Thread.Sleep(5); Interlocked.Increment(ref Collections); }); // a collection takes time: tasks that poll meanwhile must wait for it, not collect again
    }

    [Test]
    public void TheBound_CollectsOnlyOnceTheLimitIsAllocatedSinceTheLastCollection_AndAtExactlyTheLimit()
    {
        var f = new Fake { Allocated = 1_000_000 };
        GarbageBound bound = f.Bound();
        bound.Poll(); // the first call only sets the baseline
        Assert.That(f.Collected, Is.Zero);
        f.Allocated += GarbageBound.CollectEveryBytes - 1;
        bound.Poll();
        Assert.That(f.Collected, Is.Zero, "one byte below the limit");
        f.Allocated += 1;
        bound.Poll();
        Assert.That(f.Collected, Is.EqualTo(1), "exactly the limit");
        Assert.That(bound.Forced, Is.EqualTo(1));
        f.Allocated += GarbageBound.CollectEveryBytes - 1;
        bound.Poll();
        Assert.That(f.Collected, Is.EqualTo(1), "the baseline moved with the collection: one byte below the limit again");
        f.Allocated += 1;
        bound.Poll();
        Assert.That((f.Collected, bound.Forced), Is.EqualTo((2, 2L)), "exactly the limit again");
    }

    [Test]
    public void TheBound_ForcesNothing_WhereTheRuntimeCollectedByItself()
    {
        var f = new Fake { Allocated = 5 };
        GarbageBound bound = f.Bound();
        bound.Poll();
        f.Allocated += 10 * GarbageBound.CollectEveryBytes;
        f.Collections++; // the runtime collected in between (a small budget)
        bound.Poll();
        Assert.That(f.Collected, Is.Zero, "the garbage was collected: the baseline moves, nothing is forced");
        f.Allocated += GarbageBound.CollectEveryBytes - 1;
        bound.Poll();
        Assert.That(f.Collected, Is.Zero);
        f.Allocated += 1;
        bound.Poll();
        Assert.That(f.Collected, Is.EqualTo(1));
    }

    [Test]
    public void TheBound_OfAnyNumberOfConcurrentTasks_ForcesOneCollectionPerLimit()
    {
        var f = new Fake { Allocated = 0 };
        GarbageBound bound = f.Bound();
        bound.Poll();
        f.Allocated += 3 * GarbageBound.CollectEveryBytes;
        using var barrier = new Barrier(4);
        var tasks = Enumerable.Range(0, 4).Select(_ => Task.Run(() => { barrier.SignalAndWait(); for (int i = 0; i < 1000; i++) bound.Poll(); })).ToArray();
        Task.WaitAll(tasks);
        Assert.That(f.Collected, Is.EqualTo(1), "the first task to see the allocation collects and moves the baseline; the others see a collection that was made after theirs");
    }

    [Test]
    public void TheMissesOfTheHandleCache_AreCountedByTheBound_AndTheHitsAreNot()
    {
        // every miss is a handle that is made and later dropped: the bound polls for it; a hit makes none and does not poll. Counters of the test, so that no collector of the process is involved
        var f = new Fake { Allocated = 0 };
        GarbageBound bound = f.Bound();
        using var dir = new TempDir();
        using var scratch = new DistScratch<uint>(dir.Path, "m", 100, null, bound);
        for (int c = 0; c < 100; c++)
        {
            f.Allocated += GarbageBound.CollectEveryBytes; // exactly the limit between two polls
            scratch.Append(c, [1]);
        }
        Assert.That(f.Collected, Is.EqualTo(99), "100 misses: the first sets the baseline of the bound, each of the 99 others collects");
        int collected = f.Collected;
        for (int c = 36; c < 100; c++)
        {
            f.Allocated += GarbageBound.CollectEveryBytes;
            scratch.Append(c, [2]); // the 64 chunks that were appended to last still have their handles
        }
        Assert.That(f.Collected, Is.EqualTo(collected), "a hit is not a miss: no poll");
        f.Allocated += GarbageBound.CollectEveryBytes;
        scratch.Append(0, [3]); // the first chunk lost its handle long ago
        Assert.That(f.Collected, Is.EqualTo(collected + 1));
    }

    [Test]
    public void TheSharedBound_ForcesTheCollectionThatDecommits_AfterTwoMegabytes()
    {
        // the instance that the builder and the Structure level use is wired to the collection that decommits; its own counter of forced collections moves, and so does the count of generation 2 (a collection by the runtime only adds to it)
        GarbageBound shared = GarbageBound.Shared;
        bool forced = false;
        for (int round = 0; round < 5 && !forced; round++)
        {
            shared.Poll(); // sets the baseline when the runtime collected since the last poll
            long before = shared.Forced;
            int gen2 = GC.CollectionCount(2);
            MakeGarbage(60_000); // 3.8 MB, above the 2 MB
            shared.Poll();
            if (shared.Forced > before)
            {
                forced = true;
                Assert.That(GC.CollectionCount(2), Is.GreaterThan(gen2), "the collection that the shared bound forced is of the whole heap");
            }
        }
        Assert.That(forced, Is.True, "the shared bound collected once 2 MB had been allocated since its baseline");
    }

    [MethodImpl(MethodImplOptions.NoInlining)]
    private static void MakeGarbage(int objects)
    {
        var keep = new List<byte[]>(objects);
        for (int i = 0; i < objects; i++) keep.Add(new byte[64]);
        GC.KeepAlive(keep);
    }

    [Test]
    public void TheCollectionThatTheBoundForces_IsOfTheWholeHeap_AndGivesTheFreeRegionsBack()
    {
        // S2.14b: a collection of generation 0 leaves the regions that it empties committed, and the committed heap of a build above 5 x 10^8 symbols stood 26 MB above its live data for the whole of PH4 (34.5 MB committed for a 10 MB heap at 10^9 symbols);
        // the collection that the bound forces is a blocking, compacting collection of every generation that also decommits (GCCollectionMode.Aggressive). The counts are those of the whole process: a collection by the runtime can only add to them, so
        // "a collection of generation 2 ran" is safe to assert, and the committed memory that follows it is read from that collection's own record.
        MakeGarbage(800_000); // 51 MB of small objects, dropped at once: the regions that held them are free
        int gen2 = GC.CollectionCount(2);
        GarbageBound.CollectAndDecommit();
        Assert.That(GC.CollectionCount(2), Is.GreaterThan(gen2), "a collection of the whole heap ran");
        GCMemoryInfo info = GC.GetGCMemoryInfo(GCKind.FullBlocking);
        TestContext.Out.WriteLine($"after the forced collection: committed {info.TotalCommittedBytes / 1e6:F1} MB, heap {info.HeapSizeBytes / 1e6:F1} MB, index {info.Index}");
        Assert.That(info.TotalCommittedBytes - info.HeapSizeBytes, Is.LessThan(16_000_000), "the regions that the garbage left are decommitted, not kept");
    }

    // ------------------------------------------------------------------------------------------------ the arrays that a kernel abandons (S2.16b)

    /// <summary>
    /// Work package S2.16b (row H12 of S2.16): the builder's RssAnon on genome-like text rose to 313 - 318 MB between 4 x 10^8 and 5.2 x 10^8 symbols and fell to 160 MB from 5.21 x 10^8. The cause (measured, not the handles of PH4): the base case of PH1 sorts the reduced
    /// string in RAM when it has at most N_base = 16 Mi symbols (n up to 5.206 x 10^8 at the period 993), by the reference SA-IS, whose arrays are managed and live in the large object heap: the types (1 byte a symbol), the counts and the bucket heads (4 bytes each
    /// per symbol of the alphabet, which is as large as the string where the names are almost all distinct): 9 bytes a symbol, 145 MB at 16 M symbols. They are dead when the call returns, but no allocation of the rest of the build pushes the collector to a collection of generation 2,
    /// so they stay resident to the end of the build: through the allocation of the next buffers of PH1 (the peak of PH1: 303 - 314 MB against a plateau of 279 - 290 MB) and through PH2 / PH3, PH4 / PH5 (the peak of the build: 305 - 318 MB) and the seal (168 MB). A text whose names are unique
    /// (random dna) never runs the base case: 152 - 168 MB throughout. What these tests pin: the bound counts what a caller abandons and collects at the limit whatever the runtime did meanwhile, and the base case abandons what its kernel allocated.
    /// </summary>
    private sealed class Counted
    {
        internal int Collected;

        internal GarbageBound Bound(Func<long>? allocated = null, Func<int>? collections = null) => new(allocated ?? (() => 0L), collections ?? (() => 0), () => Interlocked.Increment(ref Collected));
    }

    [Test]
    public void TheAbandonedBytes_CollectOnceTheLimitIsReached_AndAtExactlyTheLimit()
    {
        var f = new Counted();
        GarbageBound bound = f.Bound();
        bound.Abandon(GarbageBound.CollectAfterAbandonedBytes - 1);
        Assert.That((f.Collected, bound.Forced), Is.EqualTo((0, 0L)), "one byte below the limit");
        bound.Abandon(1);
        Assert.That((f.Collected, bound.Forced), Is.EqualTo((1, 1L)), "exactly the limit");
        bound.Abandon(GarbageBound.CollectAfterAbandonedBytes - 1);
        Assert.That(f.Collected, Is.EqualTo(1), "the count went back to zero with the collection: one byte below the limit again");
        bound.Abandon(1);
        Assert.That((f.Collected, bound.Forced), Is.EqualTo((2, 2L)), "exactly the limit again");
    }

    [Test]
    public void TheAbandonedBytes_OfSeveralCalls_AreAddedUp()
    {
        var f = new Counted();
        GarbageBound bound = f.Bound();
        long step = GarbageBound.CollectAfterAbandonedBytes / 4;
        for (int i = 1; i <= 3; i++)
        {
            bound.Abandon(step);
            Assert.That(f.Collected, Is.Zero, $"{i} quarters of the limit");
        }
        bound.Abandon(step);
        Assert.That(f.Collected, Is.EqualTo(1), "the fourth quarter reaches the limit");
        bound.Abandon(5 * GarbageBound.CollectAfterAbandonedBytes);
        Assert.That(f.Collected, Is.EqualTo(2), "one collection for any size of what is abandoned in one call (the garbage is gone after it)");
    }

    [TestCase(0L)]
    [TestCase(-1L)]
    [TestCase(long.MinValue)]
    public void TheAbandonedBytes_OfNothingOrLess_AreIgnored(long bytes)
    {
        var f = new Counted();
        GarbageBound bound = f.Bound();
        bound.Abandon(GarbageBound.CollectAfterAbandonedBytes - 1);
        bound.Abandon(bytes);
        bound.Abandon(0);
        Assert.That(f.Collected, Is.Zero, "no number of bytes that is not positive adds to the count or takes from it");
        bound.Abandon(1);
        Assert.That(f.Collected, Is.EqualTo(1), "the count that was there is still there");
    }

    [Test]
    public void TheAbandonedBytes_AreCountedWhateverTheRuntimeDid_ItsCollectionsAreNotAnAnswer()
    {
        // what Poll does with a collection of the runtime (the baseline moves, nothing is forced) is wrong for the arrays of a kernel: the runtime collects generation 2 while the arrays are alive (the large object heap budget) and not after they are dead
        long allocated = 0;
        int collections = 0;
        var f = new Counted();
        GarbageBound bound = f.Bound(() => Volatile.Read(ref allocated), () => Volatile.Read(ref collections));
        bound.Abandon(GarbageBound.CollectAfterAbandonedBytes - 1);
        allocated += 10 * GarbageBound.CollectAfterAbandonedBytes;
        collections += 3; // the runtime collected in between
        bound.Abandon(1);
        Assert.That(f.Collected, Is.EqualTo(1), "the collections of the runtime do not take bytes off the count");
        allocated += 1;
        bound.Abandon(GarbageBound.CollectAfterAbandonedBytes);
        Assert.That(f.Collected, Is.EqualTo(2), "and the allocation of the process is not what is counted: the call says what was dropped");
    }

    [Test]
    public void ACollectionThatThePollForces_TakesTheAbandonedBytesOffTheCount_BecauseTheHeapWasCollected()
    {
        long allocated = 0;
        int collections = 0;
        GarbageBound bound = new(() => Volatile.Read(ref allocated), () => Volatile.Read(ref collections), () => Interlocked.Increment(ref collections));
        bound.Abandon(GarbageBound.CollectAfterAbandonedBytes - 1);
        bound.Poll(); // the first poll sets the baseline
        allocated += GarbageBound.CollectEveryBytes;
        bound.Poll();
        Assert.That(bound.Forced, Is.EqualTo(1), "the poll collected");
        bound.Abandon(1);
        Assert.That(bound.Forced, Is.EqualTo(1), "what was abandoned before the collection is gone with it: one byte is not the limit");
        bound.Abandon(GarbageBound.CollectAfterAbandonedBytes - 1);
        Assert.That(bound.Forced, Is.EqualTo(2));
    }

    [Test]
    public void ACollectionThatAbandonForces_MovesTheBaselineOfThePoll_SoThatThePollDoesNotCollectAgainAtOnce()
    {
        long allocated = 5;
        int collections = 0;
        var f = new Counted();
        GarbageBound bound = f.Bound(() => Volatile.Read(ref allocated), () => Volatile.Read(ref collections));
        bound.Poll();
        allocated += GarbageBound.CollectEveryBytes - 1;
        bound.Abandon(GarbageBound.CollectAfterAbandonedBytes);
        Assert.That(f.Collected, Is.EqualTo(1));
        allocated += 1; // the poll's limit is reached from its old baseline, not from the collection that abandon made
        bound.Poll();
        Assert.That(f.Collected, Is.EqualTo(1), "the heap was just collected");
        allocated += GarbageBound.CollectEveryBytes;
        bound.Poll();
        Assert.That(f.Collected, Is.EqualTo(2), "and a poll that is a limit away from that collection collects");
    }

    [Test]
    public void TheAbandonedBytes_OfAnyNumberOfThreads_CollectOncePerLimit_NoneLostNoneCountedTwice()
    {
        var f = new Counted();
        GarbageBound bound = f.Bound();
        const int Threads = 4, Calls = 1_000;
        long each = GarbageBound.CollectAfterAbandonedBytes / 8;
        using var barrier = new Barrier(Threads);
        Task[] tasks = [.. Enumerable.Range(0, Threads).Select(_ => Task.Run(() => { barrier.SignalAndWait(); for (int i = 0; i < Calls; i++) bound.Abandon(each); }))];
        Task.WaitAll(tasks);
        Assert.That(f.Collected, Is.EqualTo(Threads * Calls / 8), "4,000 eighths of the limit make 500 collections, whatever the order of the threads");
        Assert.That(bound.Forced, Is.EqualTo(f.Collected));
    }

    /// <summary>
    /// S2.17 (the carried item of S2.16b, row B12): the lock of <see cref="GarbageBound.Abandon"/> shown without a race. The collection that the first thread forces is held open (its delegate waits on an event) while a second thread abandons; with the lock the second
    /// call cannot enter until the collection is over, so the second thread is still blocked on the lock when the first one is released and its bytes are counted AFTER the collection has put the count back to zero; without the lock the second call runs through the
    /// collection (it adds its bytes to the count that the first thread is about to reset, and collects again, or is wiped out by the reset). No sleep and no clock: the test waits for events and for the state of the second thread, which is either blocked on the lock
    /// or has completed, in both worlds, and the assertion reads which one.
    /// </summary>
    [Test]
    public void ASecondAbandon_WaitsForTheCollectionThatTheFirstOneForces_AndItsBytesAreCountedAfterIt()
    {
        long limit = GarbageBound.CollectAfterAbandonedBytes;
        long second = limit / 4;
        int collections = 0;
        using var inside = new ManualResetEventSlim(false);
        using var release = new ManualResetEventSlim(false);
        using var secondStarted = new ManualResetEventSlim(false);
        var bound = new GarbageBound(() => 0L, () => 0, () =>
        {
            // the first collection holds; a collection that a second call forces (the world without the lock) goes through at once
            if (Interlocked.Increment(ref collections) != 1) return;
            inside.Set();
            release.Wait();
        });
        bool secondDone = false;
        var first = new Thread(() => bound.Abandon(limit)) { IsBackground = true };
        var other = new Thread(() =>
        {
            secondStarted.Set();
            bound.Abandon(second);
            Volatile.Write(ref secondDone, true);
        }) { IsBackground = true };
        first.Start();
        inside.Wait(); // the first thread is inside the collection, under the lock
        other.Start();
        secondStarted.Wait();
        while (!Volatile.Read(ref secondDone) && (other.ThreadState & ThreadState.WaitSleepJoin) == 0) Thread.Yield(); // blocked on the lock, or through
        bool ranThroughTheCollection = Volatile.Read(ref secondDone);
        release.Set();
        first.Join();
        other.Join();
        Assert.That(ranThroughTheCollection, Is.False, "the second abandon must wait on the lock while the first thread is inside its collection");
        Assert.That((collections, bound.Forced), Is.EqualTo((1, 1L)), "one collection, the first thread's: the second thread's bytes are below the limit");
        bound.Abandon(limit - second - 1);
        Assert.That(bound.Forced, Is.EqualTo(1L), "the second thread's bytes are counted, once: the limit minus one byte is not yet reached");
        bound.Abandon(1);
        Assert.That(bound.Forced, Is.EqualTo(2L), "and the count is exactly the second thread's bytes (neither lost to the reset of the first collection nor counted twice)");
    }

    [Test]
    public void TheLimitOfTheAbandonedBytes_IsEightMegabytes()
    {
        Assert.That(GarbageBound.CollectAfterAbandonedBytes, Is.EqualTo(8L << 20), "8 MB: far below the 25 MB of margin that the gate wants, far above what a small text abandons (no collection for a text of the tests)");
    }

    [Test]
    public void TheSharedBound_ForcesTheCollectionThatDecommits_WhenEightMegabytesAreAbandoned()
    {
        // the instance that the builder uses is wired to the collection of the whole heap (the counts are those of the process: a collection by the runtime can only add to them)
        GarbageBound shared = GarbageBound.Shared;
        long before = shared.Forced;
        int gen2 = GC.CollectionCount(2);
        shared.Abandon(GarbageBound.CollectAfterAbandonedBytes);
        Assert.That(shared.Forced, Is.EqualTo(before + 1));
        Assert.That(GC.CollectionCount(2), Is.GreaterThan(gen2), "the collection that the shared bound forced is of the whole heap");
    }

    /// <summary>The managed bytes that this thread allocates in a call of the kernel that PH1 uses for the reduced string, for a string of n distinct names (the case of a text whose sample names are almost all distinct).</summary>
    private static long KernelAllocation(int n)
    {
        var text = new int[n];
        for (int i = 0; i < n; i++) text[i] = (int)((i * 7919L % n) + 1); // a permutation of 1..n: every name unique, the alphabet as large as the string
        var sa = new int[n + 1];
        var warm = new int[1_000];
        for (int i = 0; i < warm.Length; i++) warm[i] = (i * 7 % 1_000) + 1;
        SaisReference.Build(new IntSymbols(warm), 1_001, new int[1_001]); // warm: the first call compiles
        long before = GC.GetAllocatedBytesForCurrentThread();
        SaisReference.Build(new IntSymbols(text), n + 1, sa);
        return GC.GetAllocatedBytesForCurrentThread() - before;
    }

    [Test]
    public void TheKernelOfTheBaseCase_AllocatesNineBytesASymbol_WhenTheAlphabetIsAsLargeAsTheString()
    {
        // the cause of H12, as a number: 1 byte of types + 4 + 4 bytes of counts and bucket heads per symbol of the alphabet; 145 MB for the 16.1 M symbols of a text of 5 x 10^8 symbols. If a later version of the kernel allocates less (or the base case calls another), this test says so and the call that abandons them is reviewed
        const int N = 1_000_000;
        long allocated = KernelAllocation(N);
        Assert.That(allocated, Is.InRange(9L * N, (9L * N) + 65_536), $"{allocated:N0} bytes for {N:N0} symbols = {allocated / (double)N:F2} bytes a symbol");
    }

    [Test]
    public void TheCliffOfH12_IsTheLargestTextWhoseReducedStringHasSixteenMiSymbols_AtThePeriod993()
    {
        // where the builder's RssAnon on repeat-rich text fell from 318 to 160 MB: up to n = 520,616,991 symbols the reduced string of PH1 (one symbol for each of the 32 residues of a sample position, one separator for each class) has at most N_base = 16 Mi
        // symbols and is sorted in RAM (with the managed arrays that this commit collects); a symbol more and it goes through the external levels (85 - 109 MB in PH1). The text of the grid at 5.2 x 10^8 is below it, the one at 5.21 x 10^8 above.
        DifferenceCover cover = DifferenceCover.Create(993);
        long baseCase = new ExtDcsOptions { ScratchDir = "x" }.BaseCase;
        Assert.That(baseCase, Is.EqualTo(16L << 20), "N_base of the production options");
        Assert.That(new SampleGeometry(520_616_991, cover).RedLength, Is.EqualTo(baseCase), "the last text whose reduced string is sorted in RAM");
        Assert.That(new SampleGeometry(520_616_992, cover).RedLength, Is.EqualTo(baseCase + 1), "one symbol more: the external levels");
        Assert.That(new SampleGeometry(520_000_000, cover).RedLength, Is.LessThan(baseCase), "5.2 x 10^8: in RAM");
        Assert.That(new SampleGeometry(521_000_000, cover).RedLength, Is.GreaterThan(baseCase), "5.21 x 10^8: external");
    }

    /// <summary>A random text of 2-bit symbols with a segment that is repeated (so that the names of its sample positions are shared and PH1 does not stop at unique names), written as a packed file.</summary>
    private static string RepeatedRandomText(TempDir dir, int n)
    {
        var symbols = new byte[n];
        var rng = new Random(20_261_215);
        rng.NextBytes(symbols);
        for (int i = 0; i < n; i++) symbols[i] &= 3;
        Array.Copy(symbols, n / 5, symbols, (3 * n) / 5, 20_000); // 20,000 symbols twice: about 4,000 sample positions with a shared name
        return TextOracle.WriteFile(dir, "t.pk", symbols, 2);
    }

    private static ExtDcsStats RunPh1(TempDir dir, string textPath, int n, int period)
    {
        using MappedTextReader reader = MappedTextReader.Open(textPath, n, 2);
        var options = new ExtDcsOptions { ScratchDir = dir.Sub("scratch"), Threads = 1 };
        return ExternalDcs.BuildRankFile(reader, DifferenceCover.Create(period), dir.File("rank.bin"), options);
    }

    [Test]
    public void TheBaseCaseOfPh1_AbandonsTheArraysOfItsKernel_AndTheSharedBoundCollectsThem()
    {
        // 5 x 10^6 symbols at the period 21 (a Singer period: 5 residues): a sample of 1.19 M positions, a reduced string of that length in RAM (N_base is 16 Mi), 9 bytes a symbol of managed arrays = 10.7 MB, above the 8 MB
        using var dir = new TempDir();
        const int N = 5_000_000;
        string text = RepeatedRandomText(dir, N);
        long before = GarbageBound.Shared.Forced;
        ExtDcsStats stats = RunPh1(dir, text, N, 21);
        Assert.That(stats.Levels[0].BaseCase, Is.True, "the names are shared and the reduced string is below N_base: the base case ran");
        Assert.That(stats.Levels[0].DistinctNames * 9L, Is.GreaterThan(GarbageBound.CollectAfterAbandonedBytes), $"{stats.Levels[0].DistinctNames:N0} names: the arrays of the kernel are above the limit");
        Assert.That(GarbageBound.Shared.Forced - before, Is.EqualTo(1), "one collection, made right after the kernel returned (its arrays are dead there)");
    }

    [Test]
    public void TheBaseCaseOfPh1_OfASmallText_CollectsNothing_ItsArraysAreBelowTheLimit()
    {
        using var dir = new TempDir();
        const int N = 400_000; // 9 bytes a symbol of 95,000 sample positions: 0.9 MB
        string text = RepeatedRandomText(dir, N);
        long before = GarbageBound.Shared.Forced;
        ExtDcsStats stats = RunPh1(dir, text, N, 21);
        Assert.That(stats.Levels[0].BaseCase, Is.True);
        Assert.That(GarbageBound.Shared.Forced, Is.EqualTo(before), "a text of the tests abandons less than 8 MB: no forced collection");
    }
}
