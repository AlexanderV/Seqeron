using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// A thread that watches the counters of a build and makes the request of cancellation when the number of counted operations (reads, writes, flushes and windows: the operations that the first version of these tests counted through a hook in <c>IoCounters</c>) reaches a
/// number. The request falls at a place of the work that the number of operations fixes, give or take the few operations that the build makes while the watcher notices (the watcher spins, it does not sleep); the operations that follow the request are counted from the figure that
/// the watcher read just before it cancelled. Production code has no part in it: the counters are the counters of the build and the thread is the test's.
/// </summary>
internal sealed class OperationRequest : IDisposable
{
    private readonly IoCounters _counters;
    private readonly CancellationTokenSource _source;
    private readonly long _at;
    private readonly Thread _thread;
    private volatile bool _stop;
    private long _operationsAtRequest = -1;
    private long _readsAtRequest = -1;

    internal OperationRequest(IoCounters counters, long at, CancellationTokenSource source)
    {
        _counters = counters;
        _at = at;
        _source = source;
        _thread = new Thread(Watch) { IsBackground = true, Name = "operation-request" };
        _thread.Start();
    }

    /// <summary>The counted operations: a read, a write, a flush, a window.</summary>
    internal static long Operations(IoCounters k) => k.ReadCalls + k.WriteCalls + k.Flushes + k.MappedWindows;

    /// <summary>True when the request was made.</summary>
    internal bool Requested => Interlocked.Read(ref _operationsAtRequest) >= 0;

    /// <summary>The operations counted from the moment of the request to now.</summary>
    internal long OperationsAfter => Operations(_counters) - Interlocked.Read(ref _operationsAtRequest);

    /// <summary>The reads counted from the moment of the request to now.</summary>
    internal long ReadsAfter => _counters.ReadCalls - Interlocked.Read(ref _readsAtRequest);

    private void Watch()
    {
        while (!_stop)
        {
            long now = Operations(_counters);
            if (now >= _at)
            {
                Interlocked.Exchange(ref _readsAtRequest, _counters.ReadCalls);
                Interlocked.Exchange(ref _operationsAtRequest, now);
                _source.Cancel();
                return;
            }
            Thread.SpinWait(8);
        }
    }

    public void Dispose()
    {
        _stop = true;
        _thread.Join();
    }
}

/// <summary>
/// The latency of a cancel without a hook in production code (work package S2.12b, item 1a; the first version of the package counted the operations through <c>IoCounters.Tick</c>). The request is made by a watcher thread at the Nth counted operation of the build
/// (<see cref="OperationRequest"/>), so that it falls at a place of the work that does not depend on the speed of the machine, give or take the few operations that the build makes while the watcher notices; the operations that follow it are counted. After a request every worker
/// finishes the task or the chunk it is in and takes no other: a few reads (the loops read a block, a chunk or a bucket at a time) and, for the phases that write what they compute, the writes of one chunk. A stage that does not look at the token in its loop goes on to the end of
/// its phase: the figures are then of the size of the phase (thousands). What is pinned less sharply than before: the bounds have the slack of the watcher (about a hundred operations on a loaded machine instead of an exact count), and a loop whose chunk is shorter than that
/// slack cannot be told from a loop that looks (the texts below have chunks of thousands of blocks for that reason).
/// </summary>
[TestFixture]
public sealed class BuildCancellationLatencyTests
{
    private static readonly string s_text = BuilderSupport.Text;

    [TestCase(1, 0, 24, 400)]
    [TestCase(3, 0, 24, 400)]
    [TestCase(1, 60_000, 24, 1500)]
    [TestCase(1, -20_000, 24, 5500)]
    [HangLimit(900)]
    public void AfterARequestAtAnyOperationOfTheBuild_OnlyAFewMoreReadsAndWritesAreMade(int threads, int letters, int mostReads, int mostOperations)
    {
        // a negative number of letters: a text of that many letters whose PH4 has chunks of 8,000 positions that are read in blocks of two tuples, so that one chunk is thousands of blocks and a loop that does not look at the token between its blocks shows
        bool bigChunks = letters < 0;
        if (bigChunks) letters = -letters;
        string text = letters == 0 ? s_text : StringFamilies.RandomDna(letters, 31);
        SesaBuildOptions Options() => SesaRun.Tiny(3, threads) with { LcpTuning = bigChunks ? LcpChildRun.TinyTuning(3) with { LcpChunk = 8_000, LcpReadBytes = 16 } : LcpChildRun.TinyTuning(3) };
        long total;
        using (var dry = new ResumeCase(text))
        {
            var counters = new IoCounters();
            SesaBuilder.Build(dry.Input, dry.Target, Options() with { Counters = counters });
            total = OperationRequest.Operations(counters);
        }
        int points = text.Length >= 40_000 ? 12 : 24;
        var worst = new List<string>();
        long mostSeenReads = 0, mostSeenOperations = 0;
        for (int i = 1; i <= points; i++)
        {
            long at = Math.Max(1, total * i / (points + 1));
            using var c = new ResumeCase(text);
            using var cts = new CancellationTokenSource();
            var counters = new IoCounters();
            string phase = "?", step = "?";
            using var request = new OperationRequest(counters, at, cts);
            Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, Options() with { Counters = counters, Cancellation = cts.Token, Progress = (p, f) => phase = p.ToString(), LcpTrace = n => step = n, SaTrace = n => step = n }));
            Assert.That(request.Requested, Is.True, $"the request at operation {at} of {total} was made");
            Assert.That(e, Is.InstanceOf<OperationCanceledException>(), $"a request at operation {at} of {total}: {BuilderSupport.Describe(e)}");
            mostSeenReads = Math.Max(mostSeenReads, request.ReadsAfter);
            mostSeenOperations = Math.Max(mostSeenOperations, request.OperationsAfter);
            if (request.ReadsAfter > mostReads || request.OperationsAfter > mostOperations) worst.Add($"at operation {at} of {total} (phase {phase}, step {step}): {request.ReadsAfter} more reads and {request.OperationsAfter} more operations");
        }
        TestContext.Progress.WriteLine($"threads {threads}, {text.Length} letters, {total} operations: the most that followed a request was {mostSeenReads} reads and {mostSeenOperations} operations");
        Assert.That(worst, Is.Empty, $"after a request at most {mostReads} reads and {mostOperations} operations ({threads} threads, {text.Length} letters, {points} requests)");
    }

    [Test]
    [HangLimit(120)]
    public void ThePassOfDistOverItsSource_StopsAtTheBlockAfterTheRequest_AndNotAtTheEndOfThePass()
    {
        // 2,000,001 entries in blocks of 100 (the source is read in 20,001 blocks); the request comes at the 2,000th read, the pass has 18,000 reads left
        using var dir = new TempDir();
        const int n = 2_000_000;
        var permutation = new uint[n + 1];
        permutation[0] = n; // SA[0] = n, the rest is a shuffle of 0 .. n - 1 (the pass needs a permutation, not a suffix array of a text)
        for (int i = 1; i <= n; i++) permutation[i] = (uint)(i - 1);
        var random = new SplitMix64(41);
        for (int i = n; i > 1; i--)
        {
            int j = 1 + random.NextInt(i);
            (permutation[i], permutation[j]) = (permutation[j], permutation[i]);
        }
        File.WriteAllBytes(dir.File("sa.bin"), System.Runtime.InteropServices.MemoryMarshal.AsBytes(permutation.AsSpan()).ToArray());
        using var cts = new CancellationTokenSource();
        var counters = new IoCounters();
        using var request = new OperationRequest(counters, 2_000, cts);
        var options = new DistOptions { ScratchDir = dir.Sub("scratch"), ChunkEntries = 500_000, IoBufferBytes = 1 << 16, ReadBytes = 400, WindowBytes = 1 << 20, Counters = counters, Cancellation = cts.Token, Arena = ArenaOptions.Guarded(0xCD) };
        Assert.Throws<OperationCanceledException>(() => Dist.BuildIsa(dir.File("sa.bin"), n, dir.File("isa.bin"), options));
        Assert.That(request.Requested, Is.True, "the request was made inside the pass");
        TestContext.Progress.WriteLine($"the source of {n} entries: {request.ReadsAfter} reads after the request");
        Assert.That(request.ReadsAfter, Is.LessThanOrEqualTo(300), "a block that was in flight and the few that the watcher let pass, no more of the 18,000 that remain");
        Assert.That(Directory.Exists(dir.File("scratch")) ? Directory.GetFileSystemEntries(dir.File("scratch")) : [], Is.Empty, "the chunk files are removed");
    }
}
