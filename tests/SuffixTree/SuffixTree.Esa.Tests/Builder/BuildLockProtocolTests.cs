using System.Collections.Concurrent;
using System.Diagnostics;
using System.IO.MemoryMappedFiles;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>What the parties of a stress found: the cycles that took the lock and what a holder saw that a second holder would have broken.</summary>
internal sealed class LockTally
{
    private readonly ConcurrentQueue<string> _notes = new();
    private long _cycles;
    private long _violations;

    internal long Cycles => Interlocked.Read(ref _cycles);

    internal long Violations => Interlocked.Read(ref _violations);

    internal string[] Notes => [.. _notes.Take(8)];

    internal void Cycle() => Interlocked.Increment(ref _cycles);

    internal void Violation(string note)
    {
        Interlocked.Increment(ref _violations);
        _notes.Enqueue(note);
    }
}

/// <summary>
/// Three counters in one page of a file that every party maps (the threads of this process and a child process alike): how many holders are inside, how many times the lock was taken, and how many parties are still running. The updates are atomic on the shared page.
/// </summary>
internal sealed unsafe class SharedCounters : IDisposable
{
    private readonly MemoryMappedFile _file;
    private readonly MemoryMappedViewAccessor _view;
    private readonly long* _p;

    private SharedCounters(MemoryMappedFile file)
    {
        _file = file;
        _view = file.CreateViewAccessor(0, 4096);
        byte* pointer = null;
        _view.SafeMemoryMappedViewHandle.AcquirePointer(ref pointer);
        _p = (long*)pointer;
    }

    /// <summary>Makes the page (zeroed) at <paramref name="path"/> and maps it.</summary>
    internal static SharedCounters Create(string path)
    {
        File.WriteAllBytes(path, new byte[4096]);
        return Open(path);
    }

    /// <summary>Maps the page that another party made.</summary>
    internal static SharedCounters Open(string path) => new(MemoryMappedFile.CreateFromFile(path, FileMode.Open, null, 4096, MemoryMappedFileAccess.ReadWrite));

    /// <summary>Holders inside now.</summary>
    internal long Inside => Volatile.Read(ref _p[0]);

    /// <summary>A holder came in: the number of holders inside, itself included.</summary>
    internal long Enter() => Interlocked.Increment(ref _p[0]);

    internal void Leave() => Interlocked.Decrement(ref _p[0]);

    /// <summary>The number of times the lock was taken so far.</summary>
    internal long Acquisitions => Volatile.Read(ref _p[1]);

    /// <summary>The lock was taken: the number of acquisitions, this one included.</summary>
    internal long Acquired() => Interlocked.Increment(ref _p[1]);

    /// <summary>Parties (threads and processes) that are still running their loops.</summary>
    internal long Active => Volatile.Read(ref _p[2]);

    internal void Begin() => Interlocked.Increment(ref _p[2]);

    internal void End() => Interlocked.Decrement(ref _p[2]);

    public void Dispose()
    {
        _view.SafeMemoryMappedViewHandle.ReleasePointer();
        _view.Dispose();
        _file.Dispose();
    }
}

/// <summary>
/// The mutual-exclusion stress of the lock protocol (work package S2.12b, item 1b: it replaces the two seams that S2.12 put into <c>SesaBuildLock</c>). Parties take one lock file and give it up in a loop; every party that holds it checks what a second holder would break:
/// (1) a counter in memory that all parties map, the number of holders inside, which must be one; (2) a token written into the lock file (its modification time, set and read back through the NAME, calls that need no open of the locked file): the name must still name the
/// file that the holder holds, and must still be there. The protocol (the holder removes the name while it still holds the lock; the next builder asks after its open whether the name is still there and takes the lock again if not) is what keeps both true.
/// <para>The residual window that ADR-004 section 5a "1b.9e" documents is not closed by managed code: a THIRD party that creates the name between the holder's removal of it and the next builder's question gives that builder a lock on a file that has no name, and two holders follow.
/// The measurement of this package found that the window is not microseconds when a thread is preempted (a stress with a think time of 60 to 200 microseconds saw it in about one cycle in 150). The stress therefore never lets a third party come near: at most two parties
/// are at the file, and the party that has just given the lock up does not touch the file again until the other party has taken it (the hand-off below), so that the only party that can create the name in the window is the straddling builder itself, which asks after its open. Many threads
/// take part; they take turns in the places.</para>
/// </summary>
internal static class LockStress
{
    private static readonly DateTime s_epoch = new(2001, 1, 1, 0, 0, 0, DateTimeKind.Utc);

    /// <summary>
    /// Takes the lock, spinning while another party holds it (the refusal of a build is an <see cref="IOException"/>). S2.12c, round 2: what a build is refused with is the ordinary refusal that names the lock ("another build holds the lock"); the runtime's own sentence
    /// ("The process cannot access the file ... because it is being used by another process"), which an open that fails in the instant in which the holder has removed the name used to let through, and any refusal that does not say that the lock is held (the one for an open that failed again and again while the name was gone, round 3: nothing
    /// in a stress does that) are violations: a builder that races the release takes the lock instead.
    /// </summary>
    internal static SesaBuildLock Take(string lockPath, long deadline, LockTally? tally = null, string who = "")
    {
        var spin = new SpinWait();
        while (true)
        {
            try
            {
                return SesaBuildLock.Acquire(lockPath);
            }
            catch (IOException e)
            {
                bool ordinary = e.Message.Contains("holds the lock", StringComparison.Ordinal);
                if (!ordinary) tally?.Violation($"{who}: a refusal that is not the ordinary refusal of a lock that is held: {e.Message}");
                if (Stopwatch.GetTimestamp() > deadline) throw;
                spin.SpinOnce(-1);
            }
        }
    }

    /// <summary>Busy wait of about <paramref name="microseconds"/> (the holders do not sleep: a sleep would give the other party a long, quiet field).</summary>
    internal static void Spin(int microseconds)
    {
        long end = Stopwatch.GetTimestamp() + (microseconds * Stopwatch.Frequency / 1_000_000);
        while (Stopwatch.GetTimestamp() < end) Thread.SpinWait(20);
    }

    /// <summary>One cycle of one party: take the lock, check, hold, check, give it up, and wait until another party has taken it (or none is left).</summary>
    /// <param name="lockPath">The lock file.</param>
    /// <param name="shared">The counters of all parties.</param>
    /// <param name="who">A name that is unique among all parties and cycles.</param>
    /// <param name="ticket">A number that is unique among all parties and cycles (the token).</param>
    /// <param name="holdMicroseconds">How long the holder stays inside.</param>
    /// <param name="tally">Where the cycle and a violation are written.</param>
    /// <param name="deadline">The timestamp after which a refusal is not retried.</param>
    /// <param name="handOff">Wait after the release until another party has taken the lock (the S2.12b form of the stress, which never let a third party near the file); false: take the next cycle at once, so that every party is at the file all the time (S2.12c).</param>
    internal static void Cycle(string lockPath, SharedCounters shared, string who, long ticket, int holdMicroseconds, LockTally tally, long deadline, bool handOff = true)
    {
        long seq;
        SesaBuildLock held = Take(lockPath, deadline, tally, who);
        try
        {
            tally.Cycle();
            seq = shared.Acquired();
            long inside = shared.Enter();
            DateTime token = s_epoch.AddMilliseconds(ticket);
            DateTime written = default;
            try
            {
                File.SetLastWriteTimeUtc(lockPath, token); // through the name: the file that the name names is the one that gets the token
                written = File.GetLastWriteTimeUtc(lockPath);
            }
            catch (FileNotFoundException)
            {
                tally.Violation($"{who}: the name of the lock file is gone while the lock is held");
            }
            Spin(holdMicroseconds);
            DateTime after = File.GetLastWriteTimeUtc(lockPath);
            if (inside != 1) tally.Violation($"{who}: {inside} holders inside at once");
            if (shared.Inside != 1) tally.Violation($"{who}: {shared.Inside} holders inside at once (looked at the end of the hold)");
            if (after != written) tally.Violation($"{who}: the file at the name is not the file that holds this holder's token ({written:O} became {after:O})");
            if (!File.Exists(lockPath)) tally.Violation($"{who}: the name is gone before the holder gave it up");
            shared.Leave();
        }
        finally
        {
            held.Dispose();
        }
        if (!handOff) return;
        // the hand-off: nobody but the straddling builder may touch the name until another party has taken the lock (or no other party runs)
        long limit = Stopwatch.GetTimestamp() + (Stopwatch.Frequency / 20);
        var wait = new SpinWait();
        while (shared.Acquisitions <= seq && shared.Active > 1 && Stopwatch.GetTimestamp() < limit) wait.SpinOnce(-1);
    }
}

/// <summary>
/// The protocol of <see cref="SesaBuildLock"/> as a mutual-exclusion property (work package S2.12b, item 1b). The seams that the first version of the tests used (a call before the removal of the name, a call after the open) are gone from the production class: what they
/// pinned is pinned here by the property that they were there to serve, with threads and with a second process, and every single-site mutant of the protocol (the question after the open, the removal after the release, the retry) is killed by it.
/// </summary>
[TestFixture]
public sealed class BuildLockProtocolTests
{
    private const int HoldMicroseconds = 150;

    [Test]
    [HangLimit(120)]
    public void EightThreads_TakingAndGivingUpOneLockFileInALoop_NeverHoldItTogether()
    {
        const int threads = 8, cyclesPerThread = 400;
        using var dir = new TempDir();
        string lockPath = dir.File("x.sesa.lock");
        using SharedCounters shared = SharedCounters.Create(dir.File("shared.bin"));
        var tally = new LockTally();
        using var places = new SemaphoreSlim(2); // two parties at a time are at the file; the threads take turns
        long deadline = Stopwatch.GetTimestamp() + (60 * Stopwatch.Frequency);
        for (int t = 0; t < threads; t++) shared.Begin();
        var workers = new List<Task>();
        for (int t = 0; t < threads; t++)
        {
            int id = t;
            workers.Add(Task.Factory.StartNew(() =>
            {
                try
                {
                    for (int i = 0; i < cyclesPerThread; i++)
                    {
                        places.Wait();
                        try
                        {
                            LockStress.Cycle(lockPath, shared, $"t{id}-{i}", (id * 100_000L) + i, HoldMicroseconds, tally, deadline);
                        }
                        finally
                        {
                            places.Release();
                        }
                    }
                }
                finally
                {
                    shared.End();
                }
            }, TaskCreationOptions.LongRunning));
        }
        Assert.That(Task.WaitAll([.. workers], TimeSpan.FromSeconds(100)), Is.True, "the threads ended");
        Assert.That(tally.Cycles, Is.EqualTo(threads * cyclesPerThread), "every cycle of every thread took the lock");
        Assert.That(tally.Violations, Is.Zero, string.Join("\n", tally.Notes));
        Assert.That(shared.Inside, Is.Zero);
        Assert.That(File.Exists(lockPath), Is.False, "the last holder removed the name");
    }

    [Test]
    [HangLimit(180)]
    public void ThreadsAndAChildProcess_TakingAndGivingUpOneLockFileInALoop_NeverHoldItTogether()
    {
        const int cycles = 800, threads = 4;
        using var dir = new TempDir();
        string lockPath = dir.File("x.sesa.lock");
        using SharedCounters shared = SharedCounters.Create(dir.File("shared.bin"));
        shared.Begin(); // the child process is a party from now on: it ends when it has made its cycles
        using LockChild child = LockChild.Start(dir, lockPath, dir.File("shared.bin"), cycles);
        Assert.That(child.WaitForFile("started", TimeSpan.FromSeconds(120)), Is.True, "the child process began its loop\n" + child.Output);
        var tally = new LockTally();
        long deadline = Stopwatch.GetTimestamp() + (100 * Stopwatch.Frequency);
        using var places = new SemaphoreSlim(1); // the threads of this process take turns: with the child process, two parties at a time are at the file
        for (int t = 0; t < threads; t++) shared.Begin();
        var workers = new List<Task>();
        for (int t = 0; t < threads; t++)
        {
            int id = t;
            workers.Add(Task.Factory.StartNew(() =>
            {
                try
                {
                    for (int i = 0; i < cycles / threads; i++)
                    {
                        places.Wait();
                        try
                        {
                            LockStress.Cycle(lockPath, shared, $"p-t{id}-{i}", (id * 100_000L) + (2 * i), HoldMicroseconds, tally, deadline);
                        }
                        finally
                        {
                            places.Release();
                        }
                    }
                }
                finally
                {
                    shared.End();
                }
            }, TaskCreationOptions.LongRunning));
        }
        Assert.That(Task.WaitAll([.. workers], TimeSpan.FromSeconds(150)), Is.True, "the threads ended");
        child.AssertFinished(TimeSpan.FromSeconds(150), cycles);
        Assert.That(tally.Cycles, Is.EqualTo(cycles / threads * threads));
        Assert.That(tally.Violations, Is.Zero, string.Join("\n", tally.Notes));
        Assert.That(shared.Inside, Is.Zero);
        Assert.That(File.Exists(lockPath), Is.False, "the last holder removed the name");
    }

    [Test]
    [HangLimit(120)]
    public void SixThreadsAllAtTheFileAtOnce_TakingAndGivingUpOneLockFileInALoop_NeverHoldItTogether_ThePartyThatCreatesTheNameInTheWindowIsCaught()
    {
        // S2.12c: the stress of S2.12b kept two parties at the file because three of them found the residual window of the protocol (a third party creates the name between the holder's removal of it and the next builder's question: about one cycle in 150) and
        // the consequence of it, two builds of one target at once, is a crash of the process (a build writes through a mapping of a file that another build has truncated). The protocol asks after its open whether the name still names the file that it holds, by a token that it
        // sets through its handle and reads through the name, so that a name that a third party made is not taken for its own: here every party is at the file all the time, no hand-off, no place to wait for.
        const int threads = 6, cyclesPerThread = 2500;
        using var dir = new TempDir();
        string lockPath = dir.File("x.sesa.lock");
        using SharedCounters shared = SharedCounters.Create(dir.File("shared.bin"));
        var tally = new LockTally();
        long deadline = Stopwatch.GetTimestamp() + (90 * Stopwatch.Frequency);
        for (int t = 0; t < threads; t++) shared.Begin();
        using var start = new Barrier(threads);
        var workers = new List<Task>();
        for (int t = 0; t < threads; t++)
        {
            int id = t;
            workers.Add(Task.Factory.StartNew(() =>
            {
                try
                {
                    start.SignalAndWait();
                    for (int i = 0; i < cyclesPerThread; i++) LockStress.Cycle(lockPath, shared, $"t{id}-{i}", (id * 100_000L) + i, 0, tally, deadline, handOff: false);
                }
                finally
                {
                    shared.End();
                }
            }, TaskCreationOptions.LongRunning));
        }
        Assert.That(Task.WaitAll([.. workers], TimeSpan.FromSeconds(110)), Is.True, "the threads ended");
        TestContext.Out.WriteLine($"LOCK-STRESS-HOT cycles {tally.Cycles}, violations {tally.Violations}");
        Assert.That(tally.Cycles, Is.EqualTo(threads * cyclesPerThread), "every cycle of every thread took the lock");
        Assert.That(tally.Violations, Is.Zero, string.Join("\n", tally.Notes));
        Assert.That(shared.Inside, Is.Zero);
        Assert.That(File.Exists(lockPath), Is.False, "the last holder removed the name");
    }

    [Test]
    [HangLimit(60)]
    public void OnLinux_AnOpenThatFailsAgainAndAgainWhileTheNameIsGone_IsRefusedHonestly_NotAsALockThatSomeoneHolds_ReturnsWithoutAssertingElsewhere()
    {
        // S2.12c, round 3: a lock path that runs through two symbolic links that name each other: the open fails with a plain IOException ("Too many levels of symbolic links") and File.Exists is false, every time. That is
        // the one real case, on this machine, of an open that fails with the name gone again and again (a file that cannot be made at all looks the same: no room, no free descriptors). The retry of an open that failed with
        // the name gone has a bound of its own, 1,000 attempts (the longest chain that six threads in a hot loop made in 3.6 million takes was 74), and ends with a refusal that is honest about what happened: it names the target
        // and the lock file, says that the open failed and the name was gone after each of the attempts, keeps the original exception, and does NOT say that another build holds the lock (nobody does).
        using var dir = new TempDir();
        string a = dir.Sub("a"), b = dir.Sub("b");
        if (!OperatingSystem.IsLinux())
        {
            Assert.That(Directory.Exists(dir.Path), Is.True, "the loop of links is a Linux case: nothing to compare here");
            return;
        }
        Directory.CreateSymbolicLink(a, b);
        Directory.CreateSymbolicLink(b, a);
        string lockPath = Path.Combine(a, "x.sesa.lock");
        Assert.That(File.Exists(lockPath), Is.False, "the name is gone for every question");
        var watch = Stopwatch.StartNew();
        IOException? e = Assert.Throws<IOException>(() => SesaBuildLock.Acquire(lockPath, "/some/where/x.sesa"));
        Assert.That(watch.Elapsed, Is.LessThan(TimeSpan.FromSeconds(30)), "the retry ends: it has a bound");
        Assert.That(e!.GetType(), Is.EqualTo(typeof(IOException)), "an IOException of its own, not the DirectoryNotFoundException of a directory that is not there");
        Assert.That(e.Message, Does.Contain(lockPath).And.Contain("/some/where/x.sesa").And.Contain("after each of 1000 attempts"), "it names the lock file and the target and says how many attempts were made");
        Assert.That(e.Message, Does.Not.Contain("holds the lock"), "and it does not say that another build holds the lock: nobody does");
        Assert.That(e.InnerException, Is.InstanceOf<IOException>(), "the exception of the open is kept");
    }

    [Test]
    [HangLimit(60)]
    public void AFileThatCannotBeMadeBecauseItsParentIsAFileOrIsGone_IsNotRetriedAndNotReportedAsALockThatSomeoneHolds()
    {
        using var dir = new TempDir();
        string plain = dir.File("plain.txt");
        File.WriteAllText(plain, "x");
        foreach (string lockPath in new[] { Path.Combine(plain, "x.sesa.lock"), Path.Combine(dir.Sub("missing"), "x.sesa.lock") })
        {
            var watch = Stopwatch.StartNew();
            IOException? e = Assert.Throws<DirectoryNotFoundException>(() => SesaBuildLock.Acquire(lockPath, "/some/where/x.sesa"), lockPath);
            Assert.That(watch.Elapsed, Is.LessThan(TimeSpan.FromSeconds(5)), "not retried: it ends at once");
            Assert.That(e!.Message, Does.Not.Contain("holds the lock"), lockPath);
        }
    }

    [Test]
    [HangLimit(60)]
    public void AHostileThreadThatRemovesTheNameInALoop_DoesNotKeepABuildFromTakingTheLock()
    {
        // the retry is bounded (four attempts, then the lock is kept as it is): a name that keeps going away is not a reason to wait for ever. The bound itself is not observable without a seam; what is pinned is that the call ends
        using var dir = new TempDir();
        string lockPath = dir.File("x.sesa.lock");
        using var stop = new CancellationTokenSource();
        Task hostile = Task.Run(() =>
        {
            while (!stop.IsCancellationRequested)
            {
                try
                {
                    File.Delete(lockPath);
                }
                catch (IOException)
                {
                    // a platform that does not delete an open file
                }
            }
        });
        try
        {
            for (int i = 0; i < 200; i++)
            {
                var watch = Stopwatch.StartNew();
                using SesaBuildLock taken = SesaBuildLock.Acquire(lockPath);
                Assert.That(watch.Elapsed, Is.LessThan(TimeSpan.FromSeconds(5)), $"take {i}");
            }
        }
        finally
        {
            stop.Cancel();
            hostile.Wait();
        }
    }
}

/// <summary>The other party of the stress across processes: <c>dotnet test</c> on the explicit class <see cref="BuildLockStressChildTests"/> of this assembly, which takes and gives up the lock file in a loop as the job file says.</summary>
internal sealed class LockChild : IDisposable
{
    internal const string Category = "BuildLockStressChild";
    internal const string JobVariable = "ESA_BUILD_LOCK_STRESS_JOB";

    private readonly Process _process;
    private readonly Task<string> _stdout;
    private readonly Task<string> _stderr;
    private readonly string _directory;

    private LockChild(Process process, string directory)
    {
        _process = process;
        _directory = directory;
        _stdout = process.StandardOutput.ReadToEndAsync();
        _stderr = process.StandardError.ReadToEndAsync();
    }

    internal string Output => _process.HasExited ? _stdout.Result + _stderr.Result : "(still running)";

    internal static LockChild Start(TempDir talk, string lockPath, string sharedPath, int cycles)
    {
        File.WriteAllLines(talk.File("job.txt"), [$"lock={lockPath}", $"shared={sharedPath}", $"cycles={cycles}", $"dir={talk.Path}"]);
        var start = new ProcessStartInfo(Environment.ProcessPath ?? "dotnet") { RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false };
        foreach (string arg in new[] { "test", typeof(LockChild).Assembly.Location, "--nologo", "--filter", "Category=" + Category }) start.ArgumentList.Add(arg);
        start.Environment[JobVariable] = talk.File("job.txt");
        return new LockChild(Process.Start(start) ?? throw new InvalidOperationException("the child process did not start"), talk.Path);
    }

    internal bool WaitForFile(string name, TimeSpan limit)
    {
        var watch = Stopwatch.StartNew();
        while (watch.Elapsed < limit)
        {
            if (File.Exists(System.IO.Path.Combine(_directory, name))) return true;
            if (_process.HasExited) return File.Exists(System.IO.Path.Combine(_directory, name));
            BuilderSupport.Pause(50);
        }
        return false;
    }

    internal void AssertFinished(TimeSpan limit, int cycles)
    {
        if (!_process.WaitForExit(limit))
        {
            _process.Kill(entireProcessTree: true);
            Assert.Fail("the child process did not finish in time");
        }
        string result = File.Exists(System.IO.Path.Combine(_directory, "result.txt")) ? File.ReadAllText(System.IO.Path.Combine(_directory, "result.txt")).Trim() : "(no result)";
        Assert.That(result, Is.EqualTo($"cycles={cycles} violations=0"), _stdout.Result + _stderr.Result);
    }

    public void Dispose()
    {
        if (!_process.HasExited) _process.Kill(entireProcessTree: true);
        _process.Dispose();
    }
}

/// <summary>The part of the stress that runs in the other process (explicit: the default run never starts it by itself).</summary>
[TestFixture]
[Explicit("child process of BuildLockProtocolTests; run with --filter Category=BuildLockStressChild")]
[Category(LockChild.Category)]
public sealed class BuildLockStressChildTests
{
    [Test]
    public void TheChildParty()
    {
        string job = Environment.GetEnvironmentVariable(LockChild.JobVariable) ?? throw new InvalidOperationException(LockChild.JobVariable + " is not set");
        Dictionary<string, string> values = File.ReadAllLines(job).Select(l => l.Split('=', 2)).ToDictionary(p => p[0], p => p[1]);
        int cycles = int.Parse(values["cycles"], System.Globalization.CultureInfo.InvariantCulture);
        string dir = values["dir"];
        var tally = new LockTally();
        long deadline = Stopwatch.GetTimestamp() + (140 * Stopwatch.Frequency);
        using SharedCounters shared = SharedCounters.Open(values["shared"]);
        File.WriteAllText(Path.Combine(dir, "started"), "x");
        try
        {
            for (int i = 0; i < cycles; i++) LockStress.Cycle(values["lock"], shared, $"c-{i}", 1 + (2L * i), 150, tally, deadline);
        }
        finally
        {
            shared.End();
        }
        File.WriteAllText(Path.Combine(dir, "result.txt"), $"cycles={tally.Cycles} violations={tally.Violations}" + (tally.Violations == 0 ? "" : " " + string.Join(" | ", tally.Notes)));
        Assert.That(tally.Violations, Is.Zero, string.Join("\n", tally.Notes));
    }
}
