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
    public void TheAppendOfAFlush_AllocatesNothing_WhileTheChunksFitTheHandleCache(int chunks)
    {
        // 63 is the number of chunks of a text of 5 x 10^8 symbols at R = 8 M, the figure of the gate
        using var dir = new TempDir();
        using var scratch = new DistScratch<uint>(dir.Path, "g", chunks);
        uint[] items = new uint[100];
        const int Flushes = 4_000;
        long allocated = Allocated(() => { for (int c = 0; c < chunks; c++) scratch.Append(c, items); }, () => { for (int i = 0; i < Flushes; i++) scratch.Append(i % chunks, items); });
        Assert.That(allocated, Is.LessThan(2_048), $"{Flushes} flushes over {chunks} chunks allocated {allocated:N0} bytes ({allocated / (double)Flushes:F0} bytes a flush)");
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
            Assert.That(OpenFilesUnder(dir.Path), Is.LessThanOrEqualTo(64), "files of the scratch held open by the process after the appends");
        }
        Assert.That(OpenFilesUnder(dir.Path), Is.Zero, "the disposal of the scratch closes the files that it kept open");
        Assert.That(peak, Is.LessThanOrEqualTo(64));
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
        Assert.That(allocated, Is.LessThan(1L << 20), $"PH4 of {c.N} symbols in 60 chunks allocated {allocated:N0} bytes");
    }

    [Test]
    public void Ph4_AtAScaledGeometryOf375Chunks_AllocatesAtMostTheHandleOfAFlush()
    {
        // the chunk count of 3 x 10^9 symbols: 60,000 symbols with R = 160; about 20,000 flushes
        using var dir = new TempDir();
        (LcpChildCase c, string sa, string text) = Inputs(dir, 60_000, 22);
        long allocated = Ph4Allocation(dir, c, sa, text, 160, 64, "b");
        Assert.That(allocated, Is.LessThan(3L << 20), $"PH4 of {c.N} symbols in 375 chunks allocated {allocated:N0} bytes (the head: 7 MB)");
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
        // 30,000 symbols in 30 (or 375) chunks with a buffer of four tuples: about 15,000 flushes of the two distributions, which allocated 5 MB at the head; the pass allocates its slots and tables once
        using var dir = new TempDir();
        string path = ContainerOf(dir, 30_000, width);
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = chunkSymbols;
        SesaVerifierTuning.TupleBufferBytes = 48;
        long allocated = Allocated(() => OpenAtStructure(path, work), () => OpenAtStructure(path, work));
        Assert.That(allocated, Is.LessThan(chunkSymbols == 80 ? 3L << 20 : 1L << 20), $"the Structure level of 30,000 symbols in {30_000 / chunkSymbols} chunks allocated {allocated:N0} bytes");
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
        TestContext.Out.WriteLine($"RISE {rise:F1} MB gc0={GC.CollectionCount(0)}");
        Assert.That(rise, Is.LessThan(24), $"the RssAnon of the Structure level rose by {rise:F1} MB over 150,000 flushes");
    }
}
