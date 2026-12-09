using System.Diagnostics;
using System.IO.MemoryMappedFiles;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// What the parties of a contention of whole builds found (work package S2.12c, item 2): counters in one page of a file that every party maps (the threads of this process and a child process alike), updated atomically. A build ends in exactly one of: published (and the file at
/// the target was the reference container when it was read right after), refused by the lock, refused by the check of the file before the rename, another <see cref="IOException"/>, or something else; a wrong container is counted on its own.
/// </summary>
internal sealed unsafe class ContentionTally : IDisposable
{
    private const int Published = 0, Attempts = 1, LockRefused = 2, SameFileRefused = 3, OtherIo = 4, Other = 5, Wrong = 6, Notes = 7;

    private readonly MemoryMappedFile _file;
    private readonly MemoryMappedViewAccessor _view;
    private readonly long* _p;
    private readonly string _notesPath;

    private ContentionTally(MemoryMappedFile file, string notesPath)
    {
        _file = file;
        _notesPath = notesPath;
        _view = file.CreateViewAccessor(0, 4096);
        byte* pointer = null;
        _view.SafeMemoryMappedViewHandle.AcquirePointer(ref pointer);
        _p = (long*)pointer;
    }

    internal static ContentionTally Create(string path)
    {
        File.WriteAllBytes(path, new byte[4096]);
        return Open(path);
    }

    internal static ContentionTally Open(string path) => new(MemoryMappedFile.CreateFromFile(path, FileMode.Open, null, 4096, MemoryMappedFileAccess.ReadWrite), path + ".notes");

    internal long Count(int what) => Volatile.Read(ref _p[what]);

    internal long PublishedBuilds => Count(Published);

    internal long AttemptedBuilds => Count(Attempts);

    internal long RefusedByTheLock => Count(LockRefused);

    internal long RefusedByTheCheckOfTheFile => Count(SameFileRefused);

    internal long OtherIoExceptions => Count(OtherIo);

    internal long OtherExceptions => Count(Other);

    internal long WrongContainers => Count(Wrong);

    internal void Attempt() => Interlocked.Increment(ref _p[Attempts]);

    internal void Publish() => Interlocked.Increment(ref _p[Published]);

    internal void RefuseByLock() => Interlocked.Increment(ref _p[LockRefused]);

    internal void RefuseBySameFile() => Interlocked.Increment(ref _p[SameFileRefused]);

    internal void OtherIo_(string note) => Note(OtherIo, note);

    internal void Unexplained(string note) => Note(Other, note);

    internal void WrongContainer(string note) => Note(Wrong, note);

    private void Note(int counter, string note)
    {
        long n = Interlocked.Increment(ref _p[counter]);
        if (Interlocked.Increment(ref _p[Notes]) > 12) return;
        try
        {
            File.AppendAllText(_notesPath, note + "\n");
        }
        catch (IOException)
        {
            // the counters are the record; a note that cannot be written is only a note
        }
        _ = n;
    }

    /// <summary>The first notes that the parties wrote (what an unexpected outcome was).</summary>
    internal string[] NotesWritten => File.Exists(_notesPath) ? File.ReadAllLines(_notesPath) : [];

    internal string Describe() => $"builds {AttemptedBuilds}, published {PublishedBuilds}, refused by the lock {RefusedByTheLock}, refused by the check of the file {RefusedByTheCheckOfTheFile}, other IOException {OtherIoExceptions}, anything else {OtherExceptions}, wrong container {WrongContainers}";

    public void Dispose()
    {
        _view.SafeMemoryMappedViewHandle.ReleasePointer();
        _view.Dispose();
        _file.Dispose();
    }
}

/// <summary>One party of a contention: builds one target in a loop and judges every outcome.</summary>
internal static class ContentionParty
{
    /// <summary>
    /// The kind of an <see cref="IOException"/> of a build: "lock" (the refusal of the lock, the sentence of <c>SesaBuildLock</c> that names the target and the lock: "another build holds the lock ..."), "samefile" (the refusal of <c>SesaBuilder.CheckSameFile</c> before the rename),
    /// or "io" (anything else, the runtime's own sentence about the lock file included: since S2.12c round 2 a builder that opens the name in the instant in which the holder has removed it takes its next attempt and is never refused with it, so that such a sentence, or a
    /// refusal after the attempts were used up, is a failure of the test).
    /// </summary>
    internal static string Classify(IOException e)
    {
        if (e.Message.Contains("holds the lock", StringComparison.Ordinal)) return e.Message.Contains("attempts", StringComparison.Ordinal) ? "io" : "lock";
        bool temporary = e.Message.Contains("the temporary file", StringComparison.Ordinal);
        return temporary && (e.Message.Contains("is gone", StringComparison.Ordinal) || e.Message.Contains("not the file that this build created", StringComparison.Ordinal)) ? "samefile" : "io";
    }

    /// <summary>Builds until <paramref name="goal"/> builds have been published by all the parties together or the deadline passes.</summary>
    /// <param name="build">One build of the target, with the resume flag of this iteration; it throws what the builder throws.</param>
    /// <param name="who">The name of the party (for the notes).</param>
    /// <param name="target">The target that all parties build.</param>
    /// <param name="reference">The bytes that the container at the target must be, whenever a party reads it right after its own success.</param>
    internal static void Loop(Action<bool, int> build, string who, string target, byte[] reference, ContentionTally tally, long goal, long deadline)
    {
        int i = -1;
        while (tally.PublishedBuilds < goal && Stopwatch.GetTimestamp() < deadline)
        {
            i++;
            bool resume = (i & 1) == 1;
            tally.Attempt();
            try
            {
                build(resume, i);
            }
            catch (IOException e)
            {
                switch (Classify(e))
                {
                    case "lock":
                        tally.RefuseByLock();
                        break;
                    case "samefile":
                        tally.RefuseBySameFile();
                        break;
                    default:
                        tally.OtherIo_($"{who}: {e.GetType().Name}: {e.Message}");
                        break;
                }
                Thread.Yield();
                continue;
            }
#pragma warning disable CA1031 // the point of the test is that nothing but an IOException comes out of a build, and that whatever does is recorded with its type
            catch (Exception e)
#pragma warning restore CA1031
            {
                tally.Unexplained($"{who}: {e.GetType().Name}: {e.Message}");
                continue;
            }
            byte[] now = BuilderSupport.ReadAll(target); // right after the success, before the next build of any party can have replaced it (a replacement by an equal container is fine)
            if (now.AsSpan().SequenceEqual(reference)) tally.Publish();
            else tally.WrongContainer($"{who}: the file at the target is not the reference container right after a successful build ({now.Length} bytes against {reference.Length})");
        }
    }

    /// <summary>What may be on the disk when every party has ended: the target, and the leftovers that a resumable build that failed after it began leaves on purpose (its temporary container and its scratch); never a lock file, a spool or a file of another name.</summary>
    internal static void AssertNothingLeft(ResumeCase c, ContentionTally tally)
    {
        bool resumableLeftovers = tally.OtherIoExceptions + tally.RefusedByTheCheckOfTheFile + tally.OtherExceptions > 0;
        string[] allowed = resumableLeftovers ? [Path.GetFileName(c.Target), Path.GetFileName(c.Tmp), Path.GetFileName(c.Scratch)] : [Path.GetFileName(c.Target)];
        Assert.That(BuilderSupport.Names(c.OutDir), Is.SubsetOf(allowed), "nothing is left but the target (and what a resumable build that failed after it began keeps)");
        Assert.That(File.Exists(c.Lock), Is.False, "the last holder removed the name of the lock");
    }
}

/// <summary>
/// The residual window of the lock protocol, proved harmless at the level of whole builds (work package S2.12c, item 2; ADR-004 section 5a "1b.9e", ADR-005 7.3.2). The holder removes <c>&lt;target&gt;.lock</c> while it still holds it, so that a persistent lock file never makes the next
/// user of a shared directory fail with <see cref="UnauthorizedAccessException"/> (a 0644 file of another user); a builder that opens the name in the instant before the removal asks, after it took the lock, whether the name is still there and takes the lock again on the file that it creates;
/// what no managed code closes is a THIRD party that creates the name between the removal and that question (managed code has no identity of an open file against a name), which gives two builds of one target the lock at once. What makes that safe is the rest of the design (the handle that
/// created the temporary container is held to the end, and the file at the path is checked against the page that the build wrote before the rename publishes it), so the consequence is a clean failure of one build and never a wrong container. These tests are the contention itself: threads and a
/// child process build ONE target in a loop, and every outcome is judged.
/// </summary>
[TestFixture]
public sealed class BuildContentionTests
{
    /// <summary>About 2,000 letters: a random part and a run of one letter (the long LCP that needs the wider widths).</summary>
    private static readonly string s_text = StringFamilies.RandomDna(1_700, 31) + new string('A', 300);

    private static void AssertEveryOutcomeWasCleanAndTheTargetIsTheReference(ResumeCase c, ContentionTally tally, byte[] reference, long minimum)
    {
        TestContext.Out.WriteLine("BUILD-CONTENTION " + tally.Describe());
        foreach (string note in tally.NotesWritten) TestContext.Out.WriteLine("BUILD-CONTENTION-NOTE " + note);
        Assert.That(tally.WrongContainers, Is.Zero, "a container that is not the reference was published: " + string.Join(" | ", tally.NotesWritten));
        Assert.That(tally.OtherExceptions, Is.Zero, "a build ended with something that is not an IOException: " + string.Join(" | ", tally.NotesWritten));
        Assert.That(tally.OtherIoExceptions, Is.Zero, "a build ended with an IOException that is not the refusal of the lock (the runtime's sentence about the lock file is one: the builder takes its next attempt): " + string.Join(" | ", tally.NotesWritten));
        Assert.That(tally.RefusedByTheCheckOfTheFile, Is.Zero, "the check of the file before the rename refused a build: two builds of one target ran at once");
        Assert.That(tally.PublishedBuilds + tally.RefusedByTheLock + tally.RefusedByTheCheckOfTheFile + tally.OtherIoExceptions, Is.EqualTo(tally.AttemptedBuilds), "every build ended in exactly one way");
        Assert.That(tally.PublishedBuilds, Is.GreaterThanOrEqualTo(minimum), "the parties built (a slow machine builds fewer, never none)");
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(reference), "the target at the end is the reference container");
        ContentionParty.AssertNothingLeft(c, tally);
    }

    [Test]
    [HangLimit(120)]
    public void FiveThreads_BuildingOneTargetInALoopThroughThePublicBuilder_PublishOnlyTheReferenceContainer_AndFailOnlyWithAnIoException()
    {
        using var c = new ResumeCase(s_text);
        byte[] reference = BuilderSupport.Reference(s_text);
        using var talk = new TempDir();
        using ContentionTally tally = ContentionTally.Create(talk.File("tally.bin"));
        long deadline = Stopwatch.GetTimestamp() + (40 * Stopwatch.Frequency);
        const int threads = 5, goal = 120;
        using var start = new Barrier(threads);
        var tasks = new List<Task>();
        for (int t = 0; t < threads; t++)
        {
            int id = t;
            tasks.Add(Task.Factory.StartNew(() =>
            {
                start.SignalAndWait();
                ContentionParty.Loop((resume, i) => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = 1 + ((id + i) % 2), Fsync = false, Resume = resume }), $"t{id}", c.Target, reference, tally, goal, deadline);
            }, TaskCreationOptions.LongRunning));
        }
        Assert.That(Task.WaitAll([.. tasks], TimeSpan.FromSeconds(100)), Is.True, "the threads ended");
        AssertEveryOutcomeWasCleanAndTheTargetIsTheReference(c, tally, reference, 10);
    }

    [Test]
    [HangLimit(150)]
    public void FourThreadsAndAChildProcess_BuildingOneTargetInALoop_PublishOnlyTheReferenceContainer_AndFailOnlyWithAnIoException()
    {
        using var c = new ResumeCase(s_text);
        byte[] reference = BuilderSupport.Reference(s_text);
        using var talk = new TempDir();
        using ContentionTally tally = ContentionTally.Create(talk.File("tally.bin"));
        const int threads = 4, goal = 200, seconds = 35;
        using ContentionChild child = ContentionChild.Start(talk, c, goal, seconds);
        Assert.That(child.WaitForFile("started", TimeSpan.FromSeconds(120)), Is.True, "the child process is ready\n" + child.Output);
        long deadline = Stopwatch.GetTimestamp() + (seconds * Stopwatch.Frequency);
        using var start = new Barrier(threads);
        var tasks = new List<Task>();
        File.WriteAllText(talk.File("go"), "go");
        for (int t = 0; t < threads; t++)
        {
            int id = t;
            tasks.Add(Task.Factory.StartNew(() =>
            {
                start.SignalAndWait();
                ContentionParty.Loop((resume, i) => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = 1 + ((id + i) % 2), Fsync = false, Resume = resume }), $"t{id}", c.Target, reference, tally, goal, deadline);
            }, TaskCreationOptions.LongRunning));
        }
        Assert.That(Task.WaitAll([.. tasks], TimeSpan.FromSeconds(100)), Is.True, "the threads ended");
        child.AssertFinished(TimeSpan.FromSeconds(100));
        AssertEveryOutcomeWasCleanAndTheTargetIsTheReference(c, tally, reference, 10);
    }

    [Test]
    [HangLimit(120)]
    public void FourThreads_BuildingOneTargetInALoopThroughTheInternalBuilderAtTheTinyGeometry_PublishOnlyTheReferenceContainer_AndFailOnlyWithAnIoException()
    {
        using var c = new ResumeCase(s_text);
        byte[] reference = BuilderSupport.Reference(s_text);
        using var talk = new TempDir();
        using ContentionTally tally = ContentionTally.Create(talk.File("tally.bin"));
        long deadline = Stopwatch.GetTimestamp() + (25 * Stopwatch.Frequency);
        const int threads = 4, goal = 25;
        using var start = new Barrier(threads);
        var tasks = new List<Task>();
        for (int t = 0; t < threads; t++)
        {
            int id = t;
            tasks.Add(Task.Factory.StartNew(() =>
            {
                start.SignalAndWait();
                ContentionParty.Loop((resume, i) => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(id + i, 1 + ((id + i) % 2)) with { Resume = resume, MeasureRss = false, Fsync = false }), $"t{id}", c.Target, reference, tally, goal, deadline);
            }, TaskCreationOptions.LongRunning));
        }
        Assert.That(Task.WaitAll([.. tasks], TimeSpan.FromSeconds(100)), Is.True, "the threads ended");
        AssertEveryOutcomeWasCleanAndTheTargetIsTheReference(c, tally, reference, 3);
    }
}

/// <summary>
/// What is left after the window of the lock is closed (work package S2.12c, item 2): something that is not a build removes the NAME of a lock that is held, and a second build of the target runs while the first one is held at a phase boundary. No lock file survives that (two builds run at
/// once); this is the measured consequence at the ten phase boundaries of a build, with and without <c>Resume</c> on either side: the second build, which runs to its end during the pause (in the checked build the guard of the mapped files may stop it first), publishes the reference container; the first one then finishes or ends with an
/// <see cref="IOException"/> (a file or a directory of its own that the second build has taken away, or the refusal of the check of the file before the rename), never with another exception type and never with a container that is not the reference at the target. Two builds that write the same
/// files at the same moment are not this case (the contention above on the old protocol ended the process): the pause makes the overlap sequential.
/// </summary>
[TestFixture]
public sealed class BuildLockNameRemovedTests
{
    private static readonly string s_text = StringFamilies.RandomDna(1_700, 31) + new string('A', 300);

    [Test]
    [HangLimit(240)]
    public void WhenSomethingThatIsNotABuildRemovesTheNameOfTheHeldLock_ASecondBuildThatRunsToItsEndPublishesTheReference_AndTheFirstFinishesOrEndsWithAnIoException([Values] bool resumeFirst, [Values] bool resumeSecond)
    {
        byte[] reference = BuilderSupport.Reference(s_text);
        var outcomes = new List<string>();
        foreach (EsaBuildPhase phase in Enum.GetValues<EsaBuildPhase>().Where(p => p != EsaBuildPhase.Rmq))
        {
            using var c = new ResumeCase(s_text);
            bool fired = false;
            Exception? second = null;
            var pause = new RecordingProgress(report =>
            {
                if (fired || report.Phase != phase || report.Fraction != 0) return;
                fired = true;
                File.Delete(c.Lock); // the third party: the name of the lock that the first build holds
                second = Task.Run(() => BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = resumeSecond })))).GetAwaiter().GetResult();
            });
            Exception? first = BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = resumeFirst }), pause));
            string label = $"{phase} (resume {resumeFirst} / {resumeSecond})";
            Assert.That(fired, Is.True, $"{label}: the first build reported the start of the phase");
            // the checked build (-p:EsaBounds=true) keeps the list of the files that this process has mapped (MappedFileRegistry) and refuses, with an EsaMemoryViolationException, to create again a file that is mapped by the first build
            // (by its path, whether or not the name was removed first): there the second build is stopped by that guard before it touches anything; in the production build it runs to its end
            bool refusedByTheGuard = EsaBuild.BoundsChecked && second is EsaMemoryViolationException;
            Assert.That(second is null || refusedByTheGuard, Is.True, $"{label}: the second build ran to its end (or, in the checked build, was refused by the guard of the mapped files): {BuilderSupport.Describe(second)}");
            Assert.That(first is null || first is IOException, Is.True, $"{label}: the first build finished or ended with an IOException: {BuilderSupport.Describe(first)}");
            Assert.That(File.Exists(c.Target), Is.EqualTo(first is null || second is null), $"{label}: a container is at the target exactly when one of the two builds published");
            if (File.Exists(c.Target)) Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(reference), $"{label}: the target is the reference container");
            string[] allowed = resumeFirst || resumeSecond ? [Path.GetFileName(c.Target), Path.GetFileName(c.Tmp), Path.GetFileName(c.Scratch)] : [Path.GetFileName(c.Target)];
            Assert.That(BuilderSupport.Names(c.OutDir), Is.SubsetOf(allowed), $"{label}: nothing is left but the target (and what a resumable build that failed keeps)");
            Assert.That(File.Exists(c.Lock), Is.False, $"{label}: no lock file is left");
            outcomes.Add($"{phase}: {(first is null ? "finished" : first.GetType().Name)}");
        }
        TestContext.Out.WriteLine($"BUILD-NAME-REMOVED resume {resumeFirst} / {resumeSecond}: " + string.Join("; ", outcomes));
    }
}

/// <summary>The other party of the contention across processes: <c>dotnet test</c> on the explicit class <see cref="BuildContentionChildTests"/> of this assembly, which builds the target in a loop through the public builder as the job file says.</summary>
internal sealed class ContentionChild : IDisposable
{
    internal const string Category = "BuildContentionChild";
    internal const string JobVariable = "ESA_BUILD_CONTENTION_JOB";

    private readonly Process _process;
    private readonly Task<string> _stdout;
    private readonly Task<string> _stderr;
    private readonly string _directory;

    private ContentionChild(Process process, string directory)
    {
        _process = process;
        _directory = directory;
        _stdout = process.StandardOutput.ReadToEndAsync();
        _stderr = process.StandardError.ReadToEndAsync();
    }

    internal string Output => _process.HasExited ? _stdout.Result + _stderr.Result : "(still running)";

    internal static ContentionChild Start(TempDir talk, ResumeCase c, long goal, int seconds)
    {
        File.WriteAllBytes(talk.File("reference.bin"), BuilderSupport.Reference(c.Text));
        File.WriteAllLines(talk.File("job.txt"), [$"input={c.Input}", $"target={c.Target}", $"tally={talk.File("tally.bin")}", $"reference={talk.File("reference.bin")}", $"goal={goal}", $"seconds={seconds}", $"dir={talk.Path}"]);
        var start = new ProcessStartInfo(Environment.ProcessPath ?? "dotnet") { RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false };
        foreach (string arg in new[] { "test", typeof(ContentionChild).Assembly.Location, "--nologo", "--filter", "Category=" + Category }) start.ArgumentList.Add(arg);
        start.Environment[JobVariable] = talk.File("job.txt");
        return new ContentionChild(Process.Start(start) ?? throw new InvalidOperationException("the child process did not start"), talk.Path);
    }

    internal bool WaitForFile(string name, TimeSpan limit)
    {
        var watch = Stopwatch.StartNew();
        while (watch.Elapsed < limit)
        {
            if (File.Exists(Path.Combine(_directory, name))) return true;
            if (_process.HasExited) return File.Exists(Path.Combine(_directory, name));
            BuilderSupport.Pause(20);
        }
        return false;
    }

    internal void AssertFinished(TimeSpan limit)
    {
        if (!_process.WaitForExit(limit))
        {
            _process.Kill(entireProcessTree: true);
            Assert.Fail("the child process did not finish in time");
        }
        string result = File.Exists(Path.Combine(_directory, "result.txt")) ? File.ReadAllText(Path.Combine(_directory, "result.txt")).Trim() : "(no result)";
        Assert.That(result, Is.EqualTo("done"), _stdout.Result + _stderr.Result);
    }

    public void Dispose()
    {
        if (!_process.HasExited) _process.Kill(entireProcessTree: true);
        _process.Dispose();
    }
}

/// <summary>The part of the contention that runs in the other process (explicit: the default run never starts it by itself). Two threads build the target through the public builder, judge every outcome and count it in the page that the parent maps too.</summary>
[TestFixture]
[Explicit("child process of BuildContentionTests; run with --filter Category=BuildContentionChild")]
[Category(ContentionChild.Category)]
public sealed class BuildContentionChildTests
{
    [Test]
    public void TheChildParty()
    {
        string job = Environment.GetEnvironmentVariable(ContentionChild.JobVariable) ?? throw new InvalidOperationException(ContentionChild.JobVariable + " is not set");
        Dictionary<string, string> values = File.ReadAllLines(job).Select(l => l.Split('=', 2)).ToDictionary(p => p[0], p => p[1]);
        string dir = values["dir"], target = values["target"], input = values["input"];
        long goal = long.Parse(values["goal"], System.Globalization.CultureInfo.InvariantCulture);
        int seconds = int.Parse(values["seconds"], System.Globalization.CultureInfo.InvariantCulture);
        byte[] reference = File.ReadAllBytes(values["reference"]);
        using ContentionTally tally = ContentionTally.Open(values["tally"]);
        File.WriteAllText(Path.Combine(dir, "started"), "x");
        var wait = Stopwatch.StartNew();
        while (!File.Exists(Path.Combine(dir, "go")) && wait.Elapsed < TimeSpan.FromSeconds(120)) BuilderSupport.Pause(2);
        long deadline = Stopwatch.GetTimestamp() + (seconds * Stopwatch.Frequency);
        var tasks = new List<Task>();
        for (int t = 0; t < 2; t++)
        {
            int id = t;
            tasks.Add(Task.Factory.StartNew(() => ContentionParty.Loop((resume, i) => EsaIndexBuilder.Build(IIndexInput.FromTextFile(input), target, new EsaBuildOptions { Threads = 1 + ((id + i) % 2), Fsync = false, Resume = resume }), $"c{id}", target, reference, tally, goal, deadline), TaskCreationOptions.LongRunning));
        }
        Assert.That(Task.WaitAll([.. tasks], TimeSpan.FromSeconds(120)), Is.True, "the threads of the child ended");
        File.WriteAllText(Path.Combine(dir, "result.txt"), "done");
    }
}
