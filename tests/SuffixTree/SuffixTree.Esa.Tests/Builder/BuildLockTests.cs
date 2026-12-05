using System.Diagnostics;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// R02 (review of S1, ADR-005 section 7.3): the lock of a target is taken by EVERY build, with Resume and without; a second build of one target is refused before it creates, deletes or writes anything; the header and the magic are
/// written through the handle that created the temporary file; the lock is removed by the build that owns it, on every exit. The two-overlapping-builds test of the review is permanent here (hook <c>checksummed</c> holds build A for 4 s,
/// build B starts 1.2 s later), in-process and across two processes, with and without Resume on either side.
/// </summary>
[TestFixture]
public sealed class BuildLockTests
{
    private static readonly string s_text = BuilderSupport.Text;

    /// <summary>Everything under the directory with its length: the evidence that a refused build did not create, delete or write anything.</summary>
    private static string Snap(ResumeCase c) => BuilderSupport.Snapshot(c.OutDir);

    // ------------------------------------------------------------------ (a) the two overlapping builds of the review

    [Test]
    [HangLimit(120)]
    public void TheReviewsTwoOverlappingBuilds_HookChecksummedHoldsA_For4Seconds_BStarts1Point2SecondsLater_OneSucceedsTheOtherIsRefused()
    {
        using var c = new ResumeCase(s_text);
        using var reached = new ManualResetEventSlim();
        SesaBuildOptions a = SesaRun.Tiny(2, 2) with
        {
            Hook = name =>
            {
                if (name != SesaHooks.Checksummed) return;
                reached.Set();
                BuilderSupport.Pause(4000);
            },
        };
        Task<Exception?> first = Task.Run(() => BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, a)));
        Assert.That(reached.Wait(TimeSpan.FromSeconds(60)), Is.True, "build A reached the hook");
        BuilderSupport.Pause(1200);
        string before = Snap(c);
        Exception? refused = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(3, 2)));
        Assert.That(refused, Is.InstanceOf<IOException>(), BuilderSupport.Describe(refused));
        Assert.That(refused!.Message, Does.Contain($"the target {c.Target}").And.Contain(c.Lock), "the refusal names the target and the lock");
        Assert.That(Snap(c), Is.EqualTo(before), "the refused build created, deleted or wrote nothing");
        Assert.That(first.Wait(TimeSpan.FromSeconds(60)), Is.True);
        Assert.That(first.Result, Is.Null, BuilderSupport.Describe(first.Result));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)), "the target is A's complete container, byte for byte the container of a solo build");
        BuilderSupport.AssertNothingLeft("after both", c, targetMayExist: true);
    }

    [TestCase(false, false)]
    [TestCase(false, true)]
    [TestCase(true, false)]
    [TestCase(true, true)]
    [HangLimit(120)]
    public void TwoOverlappingBuilds_WithAndWithoutResumeOnEitherSide_OneSucceeds_TheOtherIsRefusedBeforeItTouchesAnything(bool resumeA, bool resumeB)
    {
        using var c = new ResumeCase(s_text);
        using var reached = new ManualResetEventSlim();
        using var release = new ManualResetEventSlim();
        SesaBuildOptions a = SesaRun.Tiny(2, 2) with
        {
            Resume = resumeA,
            Hook = name =>
            {
                if (name != SesaHooks.Checksummed) return;
                reached.Set();
                release.Wait(TimeSpan.FromSeconds(60));
            },
        };
        Task<Exception?> first = Task.Run(() => BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, a)));
        Assert.That(reached.Wait(TimeSpan.FromSeconds(60)), Is.True);
        string before = Snap(c);
        Exception? refused = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(3, 2) with { Resume = resumeB }));
        Assert.That(refused, Is.InstanceOf<IOException>(), BuilderSupport.Describe(refused));
        Assert.That(refused!.Message, Does.Contain($"the target {c.Target}").And.Contain(c.Lock));
        Assert.That(Snap(c), Is.EqualTo(before), "nothing of B was created, and nothing of A was deleted or written");
        release.Set();
        Assert.That(first.Wait(TimeSpan.FromSeconds(60)), Is.True);
        Assert.That(first.Result, Is.Null, BuilderSupport.Describe(first.Result));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        BuilderSupport.AssertNothingLeft("after both", c, targetMayExist: true);
    }

    [TestCase(false, false)]
    [TestCase(true, false)]
    [TestCase(false, true)]
    [HangLimit(120)]
    public void TwoOverlappingBuilds_ThroughThePublicBuilder_OneSucceeds_TheOtherIsRefused(bool resumeA, bool resumeB)
    {
        using var c = new ResumeCase(s_text);
        using var reached = new ManualResetEventSlim();
        using var release = new ManualResetEventSlim();
        var hold = new RecordingProgress(r =>
        {
            if (r is not { Phase: EsaBuildPhase.Checksums, Fraction: 0 }) return;
            reached.Set();
            release.Wait(TimeSpan.FromSeconds(60));
        });
        Task<Exception?> first = Task.Run(() => BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = resumeA }), hold)));
        Assert.That(reached.Wait(TimeSpan.FromSeconds(60)), Is.True);
        string before = Snap(c);
        Exception? refused = BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = resumeB })));
        Assert.That(refused, Is.InstanceOf<IOException>(), BuilderSupport.Describe(refused));
        Assert.That(refused!.Message, Does.Contain($"the target {c.Target}").And.Contain(c.Lock));
        Assert.That(Snap(c), Is.EqualTo(before));
        release.Set();
        Assert.That(first.Wait(TimeSpan.FromSeconds(60)), Is.True);
        Assert.That(first.Result, Is.Null, BuilderSupport.Describe(first.Result));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        BuilderSupport.AssertNothingLeft("after both", c, targetMayExist: true);
    }

    // ------------------------------------------------------------------ (a) across two processes

    [TestCase(false, false)]
    [TestCase(true, false)]
    [HangLimit(400)]
    public void AnotherProcessHoldsTheLock_TheBuildOfThisProcessIsRefused_AndTheOtherBuildIsComplete(bool childResume, bool parentResume)
    {
        using var c = new ResumeCase(s_text);
        using var talk = new TempDir();
        using BuildChild child = BuildChild.Start(talk, "holder", c, childResume);
        Assert.That(child.WaitForFile("reached", TimeSpan.FromSeconds(240)), Is.True, $"the other process never reached the hold\n{child.Output}");
        string before = Snap(c);
        Exception? refused = BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = parentResume })));
        Assert.That(refused, Is.InstanceOf<IOException>(), BuilderSupport.Describe(refused));
        Assert.That(refused!.Message, Does.Contain($"the target {c.Target}").And.Contain(c.Lock));
        Assert.That(Snap(c), Is.EqualTo(before), "this process created, deleted or wrote nothing while the other held the lock");
        File.WriteAllText(talk.File("release"), "go");
        child.AssertPassed(TimeSpan.FromSeconds(240));
        Assert.That(File.ReadAllText(talk.File("result.txt")), Does.StartWith("ok"));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        BuilderSupport.AssertNothingLeft("after both", c, targetMayExist: true);
    }

    [TestCase(false, true)]
    [TestCase(true, false)]
    [HangLimit(400)]
    public void ThisProcessHoldsTheLock_TheBuildOfAnotherProcessIsRefused_BeforeItTouchesAnything(bool parentResume, bool childResume)
    {
        using var c = new ResumeCase(s_text);
        using var talk = new TempDir();
        using var reached = new ManualResetEventSlim();
        using var release = new ManualResetEventSlim();
        SesaBuildOptions a = SesaRun.Tiny(2, 2) with
        {
            Resume = parentResume,
            Hook = name =>
            {
                if (name != SesaHooks.Checksummed) return;
                reached.Set();
                release.Wait(TimeSpan.FromSeconds(300));
            },
        };
        Task<Exception?> first = Task.Run(() => BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, a)));
        Assert.That(reached.Wait(TimeSpan.FromSeconds(60)), Is.True);
        string before = Snap(c);
        using BuildChild child = BuildChild.Start(talk, "contender", c, childResume);
        child.AssertPassed(TimeSpan.FromSeconds(300));
        string verdict = File.ReadAllText(talk.File("result.txt"));
        Assert.That(verdict, Does.StartWith("refused IOException").And.Contain($"the target {c.Target}").And.Contain(c.Lock), verdict);
        Assert.That(Snap(c), Is.EqualTo(before), "the other process created, deleted or wrote nothing");
        release.Set();
        Assert.That(first.Wait(TimeSpan.FromSeconds(60)), Is.True);
        Assert.That(first.Result, Is.Null, BuilderSupport.Describe(first.Result));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        BuilderSupport.AssertNothingLeft("after both", c, targetMayExist: true);
    }

    // ------------------------------------------------------------------ (b) many builds at once

    [TestCase(2)]
    [TestCase(4)]
    [TestCase(8)]
    [HangLimit(180)]
    public void BuildsOfOneTarget_StartedTogetherFromNThreads_ExactlyOneSucceeds_TheOthersAreIoExceptions_AndNothingIsLeft(int n)
    {
        using var c = new ResumeCase(s_text);
        int refused = 0;
        using var barrier = new Barrier(n);
        using var allRefused = new ManualResetEventSlim();
        var outcomes = new Exception?[n];
        var tasks = new Task[n];
        for (int i = 0; i < n; i++)
        {
            int index = i;
            tasks[i] = Task.Run(() =>
            {
                var hold = new RecordingProgress(r =>
                {
                    if (r is { Phase: EsaBuildPhase.Checksums, Fraction: 0 }) allRefused.Wait(TimeSpan.FromSeconds(120)); // only the holder of the lock gets here: it waits until every other build has been refused
                });
                barrier.SignalAndWait();
                outcomes[index] = BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = index % 2 == 1 }), hold));
                if (outcomes[index] is IOException && Interlocked.Increment(ref refused) == n - 1) allRefused.Set();
            });
        }
        Assert.That(Task.WaitAll(tasks, TimeSpan.FromSeconds(150)), Is.True, "the builds finished");
        Assert.That(outcomes.Count(e => e is null), Is.EqualTo(1), string.Join("; ", outcomes.Select(BuilderSupport.Describe)));
        Assert.That(outcomes.Count(e => e is IOException), Is.EqualTo(n - 1), string.Join("; ", outcomes.Select(BuilderSupport.Describe)));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        BuilderSupport.AssertNothingLeft($"{n} builds", c, targetMayExist: true);
    }

    [TestCase(4)]
    [TestCase(8)]
    [HangLimit(180)]
    public void BuildsOfNDifferentTargets_InOneDirectory_AndOneScratchDirectory_AllSucceed_WithTheirOwnContainers(int n)
    {
        using var dir = new TempDir();
        string input = SesaRun.WriteInput(dir, s_text);
        string outDir = dir.Sub("out");
        string scratch = dir.Sub("scratch");
        Directory.CreateDirectory(outDir);
        Directory.CreateDirectory(scratch);
        byte[] reference = BuilderSupport.Reference(s_text);
        using var barrier = new Barrier(n);
        var results = new (Exception? Error, string Target)[n];
        Task[] tasks = [.. Enumerable.Range(0, n).Select(i => Task.Run(() =>
        {
            string target = Path.Combine(outDir, $"t{i}.sesa");
            using var stream = new MemoryStream(System.Text.Encoding.Latin1.GetBytes(s_text));
            IIndexInput source = i % 2 == 0 ? IIndexInput.FromTextFile(input) : IIndexInput.FromStream(stream);
            barrier.SignalAndWait();
            results[i] = (BuilderSupport.Run(() => EsaIndexBuilder.Build(source, target, BuilderSupport.Quick(o => o with { ScratchDirectory = scratch, Resume = i % 4 == 0 }))), target);
        }))];
        Assert.That(Task.WaitAll(tasks, TimeSpan.FromSeconds(150)), Is.True);
        foreach ((Exception? error, string target) in results)
        {
            Assert.That(error, Is.Null, BuilderSupport.Describe(error));
            Assert.That(BuilderSupport.ReadAll(target), Is.EqualTo(reference), target);
        }
        Assert.That(BuilderSupport.Names(outDir), Is.EqualTo(Enumerable.Range(0, n).Select(i => $"t{i}.sesa").Order(StringComparer.Ordinal).ToArray()), "only the containers are left");
        Assert.That(Directory.GetFileSystemEntries(scratch), Is.Empty, "nothing is left in the scratch directory");
    }

    [Test]
    [HangLimit(120)]
    public void TwoTargetsWithOneFileName_InTwoDirectories_ThatShareAScratchDirectory_AreNotBuiltAtTheSameTime_TheSecondIsRefusedByName()
    {
        using var dir = new TempDir();
        string scratch = dir.Sub("scratch");
        Directory.CreateDirectory(scratch);
        string[] outs = [dir.Sub("a"), dir.Sub("b")];
        foreach (string o in outs) Directory.CreateDirectory(o);
        using var reached = new ManualResetEventSlim();
        using var release = new ManualResetEventSlim();
        var hold = new RecordingProgress(r =>
        {
            if (r is not { Phase: EsaBuildPhase.Checksums, Fraction: 0 }) return;
            reached.Set();
            release.Wait(TimeSpan.FromSeconds(60));
        });
        byte[] bytes = System.Text.Encoding.Latin1.GetBytes(s_text);
        string ta = Path.Combine(outs[0], "x.sesa"), tb = Path.Combine(outs[1], "x.sesa");
        Task<Exception?> first = Task.Run(() => BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromStream(new MemoryStream(bytes)), ta, BuilderSupport.Quick(o => o with { ScratchDirectory = scratch }), hold)));
        Assert.That(reached.Wait(TimeSpan.FromSeconds(60)), Is.True);
        Exception? refused = BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromStream(new MemoryStream(bytes)), tb, BuilderSupport.Quick(o => o with { ScratchDirectory = scratch })));
        Assert.That(refused, Is.InstanceOf<IOException>(), BuilderSupport.Describe(refused));
        Assert.That(refused!.Message, Does.Contain(scratch), "the refusal names the scratch directory that the two builds share");
        Assert.That(Directory.GetFileSystemEntries(outs[1]), Is.Empty, "the refused build made nothing beside its target");
        release.Set();
        Assert.That(first.Wait(TimeSpan.FromSeconds(60)), Is.True);
        Assert.That(first.Result, Is.Null, BuilderSupport.Describe(first.Result));
        EsaIndexBuilder.Build(IIndexInput.FromStream(new MemoryStream(bytes)), tb, BuilderSupport.Quick(o => o with { ScratchDirectory = scratch }));
        Assert.That(BuilderSupport.ReadAll(tb), Is.EqualTo(BuilderSupport.Reference(s_text)), "once the first is done the second builds");
        Assert.That(Directory.GetFileSystemEntries(scratch), Is.Empty);
    }

    // ------------------------------------------------------------------ (c) the lock file

    [TestCase(false)]
    [TestCase(true)]
    public void AStaleLockFile_NobodyHolds_DoesNotBlock_AndIsRemoved(bool resume)
    {
        using var c = new ResumeCase(s_text);
        File.WriteAllText(c.Lock, "left by a build that was killed");
        SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Resume = resume });
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        BuilderSupport.AssertNothingLeft("internal builder", c, targetMayExist: true);
        File.Delete(c.Target);
        File.WriteAllText(c.Lock, "left by a build that was killed");
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = resume }));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        BuilderSupport.AssertNothingLeft("public builder", c, targetMayExist: true);
    }

    [TestCase(false)]
    [TestCase(true)]
    public void ALockHeldByALiveHandle_BlocksTheBuild_NamesTheTargetAndTheLock_AndDeletesNothing_NotEvenTheStaleFilesOfAKilledBuild(bool resume)
    {
        using var c = new ResumeCase(s_text);
        // what a killed build leaves: the temporary file and the scratch directory
        File.WriteAllBytes(c.Tmp, [1, 2, 3, 4]);
        Directory.CreateDirectory(Path.Combine(c.Scratch, "ph3"));
        File.WriteAllText(Path.Combine(c.Scratch, "ph3", "x.bin"), "stale");
        File.WriteAllText(c.Target, "OLD CONTENT");
        string before = Snap(c);
        using (var holder = new FileStream(c.Lock, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None, 1))
        {
            string withLock = Snap(c);
            Exception? refused = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Resume = resume }));
            Assert.That(refused, Is.InstanceOf<IOException>(), BuilderSupport.Describe(refused));
            Assert.That(refused!.Message, Does.Contain($"the target {c.Target}").And.Contain(c.Lock));
            Assert.That(Snap(c), Is.EqualTo(withLock), "DeleteStale was skipped: not a file of the other build (or of the killed one) was deleted or written");
            Exception? refusedPublic = BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = resume })));
            Assert.That(refusedPublic, Is.InstanceOf<IOException>(), BuilderSupport.Describe(refusedPublic));
            Assert.That(Snap(c), Is.EqualTo(withLock));
            Assert.That(File.ReadAllText(c.Target), Is.EqualTo("OLD CONTENT"));
            GC.KeepAlive(holder);
        }
        File.Delete(c.Lock);
        Assert.That(Snap(c), Is.EqualTo(before));
        SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Resume = resume });
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)), "with nobody holding the lock the stale files are replaced");
        BuilderSupport.AssertNothingLeft("after the holder", c, targetMayExist: true);
    }

    [TestCase(false)]
    [TestCase(true)]
    public void TheLock_IsHeldFromBeforeTheFirstByteIsWritten_UntilAfterTheRename(bool resume)
    {
        using var c = new ResumeCase(s_text);
        var seen = new List<(string Point, bool Lock, bool Tmp)>();
        SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Resume = resume, Hook = p => seen.Add((p, File.Exists(c.Lock), File.Exists(c.Tmp))) });
        Assert.That(seen.Select(s => s.Point), Is.EqualTo(SesaHooks.All));
        Assert.That(seen.All(s => s.Lock), Is.True, "the lock file exists at every hook point, the first and the last included");
        Assert.That(seen[0].Tmp, Is.False, "at the first point nothing of the build is written yet: the lock was taken before");
        Assert.That(File.Exists(c.Lock), Is.False, "the lock is given up after the rename");
        Assert.That(File.Exists(c.Target), Is.True);

        // the same through the public builder: the first report is made with the lock held
        using var c2 = new ResumeCase(s_text);
        bool lockAtFirstReport = false, lockAtLastReport = false;
        var progress = new RecordingProgress(r =>
        {
            if (r is { Phase: EsaBuildPhase.Scan, Fraction: 0 }) lockAtFirstReport = File.Exists(c2.Lock);
            if (r is { Phase: EsaBuildPhase.Seal, Fraction: 1 }) lockAtLastReport = File.Exists(c2.Lock);
        });
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(c2.Input), c2.Target, BuilderSupport.Quick(o => o with { Resume = resume }), progress);
        Assert.That((lockAtFirstReport, lockAtLastReport), Is.EqualTo((true, true)));
        Assert.That(File.Exists(c2.Lock), Is.False);
    }

    [Test]
    public void TheLock_IsTakenBeforeAStreamIsSpooled()
    {
        using var c = new ResumeCase(s_text);
        string work = Directory.CreateTempSubdirectory("esa-work-").FullName;
        try
        {
            bool lockWhenRead = false;
            var stream = new ProbeStream(System.Text.Encoding.Latin1.GetBytes(s_text), () => lockWhenRead = File.Exists(c.Lock));
            SesaBuilder.Build(IIndexInput.FromStream(stream), c.Target, SesaRun.Tiny(2, 2) with { WorkDirectory = work });
            Assert.That(lockWhenRead, Is.True, "the first read of the stream (the first byte of the spool) is made with the lock held");
            Assert.That(Directory.GetFileSystemEntries(work), Is.Empty);
        }
        finally
        {
            Directory.Delete(work, true);
        }
    }

    [Test]
    [HangLimit(200)]
    public void TheLock_IsGone_AfterASuccess_AfterAFailureAtEveryHookPoint_WithAndWithoutResume()
    {
        foreach (bool resume in new[] { false, true })
        {
            foreach (string point in SesaHooks.All)
            {
                using var c = new ResumeCase(s_text);
                SesaBuildOptions options = SesaRun.Tiny(2, 2) with { Resume = resume, Hook = name => { if (name == point) throw new InjectedFailureException(point); } };
                Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, options));
                Assert.That(e, Is.InstanceOf<InjectedFailureException>(), $"{point}, resume {resume}: {BuilderSupport.Describe(e)}");
                Assert.That(File.Exists(c.Lock), Is.False, $"{point}, resume {resume}: the lock file is left");
                Assert.That(File.Exists(c.Target), Is.False, $"{point}, resume {resume}: a target was published");
                if (!resume) BuilderSupport.AssertNothingLeft($"{point}", c);
                // the lock is free again: a build of the target is not refused
                Assert.That(BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Resume = resume })), Is.Null, $"{point}, resume {resume}: the next build");
                Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)), $"{point}, resume {resume}");
                BuilderSupport.AssertNothingLeft($"{point} then success", c, targetMayExist: true);
            }
        }
    }

    // ------------------------------------------------------------------ the handle that created the temporary file

    [TestCase(false)]
    [TestCase(true)]
    public void TheHeaderAndTheMagic_AreWrittenThroughTheHandleThatCreatedTheFile_ARenameCannotPublishAnotherFile(bool resume)
    {
        using var c = new ResumeCase(s_text);
        string aside = c.Tmp + ".aside";
        byte[] decoy = new byte[8192];
        Array.Fill(decoy, (byte)0x55);
        SesaBuildOptions options = SesaRun.Tiny(2, 2) with
        {
            Resume = resume,
            Hook = name =>
            {
                if (name != SesaHooks.Checksummed) return;
                // somebody puts another file where the temporary file was; the build's file is the one that it created
                File.Move(c.Tmp, aside);
                File.WriteAllBytes(c.Tmp, decoy);
            },
        };
        Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, options));
        try
        {
            Assert.That(e, Is.InstanceOf<IOException>(), BuilderSupport.Describe(e));
            Assert.That(e!.Message, Does.Contain(c.Tmp), "the refusal names the temporary file");
            Assert.That(File.Exists(c.Target), Is.False, "the other file was not published as the container");
            byte[] mine = BuilderSupport.ReadAll(aside);
            Assert.That(mine.AsSpan(0, 8).ToArray(), Is.EqualTo(SesaFormat.Magic.ToArray()), "the magic was written to the file that the build created");
            SesaOracle.FromBytes(mine).AssertConforms("the file the build created", true);
            Assert.That(!File.Exists(c.Tmp) || Enumerable.SequenceEqual(BuilderSupport.ReadAll(c.Tmp), decoy), Is.True, "the decoy did not receive the header");
        }
        finally
        {
            File.Delete(aside);
        }
    }

    [TestCase("right header page, wrong length", false)]
    [TestCase("right length, wrong header page", false)]
    [TestCase("right header page, wrong length", true)]
    [TestCase("right length, wrong header page", true)]
    public void AFileThatMatchesTheBuildsFileOnlyInItsLength_OrOnlyInItsHeaderPage_IsNotPublished(string kind, bool resume)
    {
        using var c = new ResumeCase(s_text);
        string aside = c.Tmp + ".aside";
        SesaBuildOptions options = SesaRun.Tiny(2, 2) with
        {
            Resume = resume,
            Hook = name =>
            {
                if (name != SesaHooks.MagicWritten) return;
                // the header and the magic are in the file that the build created; somebody puts a file in its place that is like it in ONE of the two things that the build looks at before the rename
                File.Move(c.Tmp, aside);
                using var real = new FileStream(aside, FileMode.Open, FileAccess.Read, FileShare.ReadWrite | FileShare.Delete);
                if (kind.StartsWith("right header page", StringComparison.Ordinal))
                {
                    var page = new byte[SesaFormat.PageBytes];
                    real.ReadExactly(page);
                    File.WriteAllBytes(c.Tmp, page);
                }
                else
                {
                    using var fake = new FileStream(c.Tmp, FileMode.Create);
                    fake.SetLength(real.Length);
                }
            },
        };
        Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, options));
        try
        {
            Assert.That(e, Is.InstanceOf<IOException>(), BuilderSupport.Describe(e));
            Assert.That(e!.Message, Does.Contain(c.Tmp), "the refusal names the temporary file");
            Assert.That(File.Exists(c.Target), Is.False, $"{kind}: the other file was not published as the container");
        }
        finally
        {
            File.Delete(aside);
        }
    }

    [TestCase(false)]
    [TestCase(true)]
    public void ATemporaryFileThatIsGoneAtTheRename_IsNotPublished_AndTheRefusalSaysThatItIsGone(bool resume)
    {
        using var c = new ResumeCase(s_text);
        string aside = c.Tmp + ".aside";
        SesaBuildOptions options = SesaRun.Tiny(2, 2) with
        {
            Resume = resume,
            Hook = name =>
            {
                if (name == SesaHooks.MagicWritten) File.Move(c.Tmp, aside); // somebody takes the file away and puts nothing in its place
            },
        };
        Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, options));
        try
        {
            Assert.That(e, Is.InstanceOf<IOException>(), BuilderSupport.Describe(e));
            Assert.That(e!.Message, Does.Contain("is gone").And.Contain(c.Tmp));
            Assert.That(File.Exists(c.Target), Is.False, "nothing was published");
        }
        finally
        {
            File.Delete(aside);
        }
    }

    // ------------------------------------------------------------------ the lock itself

    [Test]
    public void TheLockClass_RefusalNamesTheTargetAndTheLockFile_AndIsNotTheMereExistenceOfTheFile()
    {
        using var dir = new TempDir();
        string lockPath = dir.File("x.sesa.lock");
        string target = dir.File("x.sesa");
        File.WriteAllText(lockPath, "exists, held by nobody");
        using (SesaBuildLock first = SesaBuildLock.Acquire(lockPath, target))
        {
            IOException? e = Assert.Throws<IOException>(() => SesaBuildLock.Acquire(lockPath, target));
            Assert.That(e!.Message, Does.Contain($"the target {target}").And.Contain(lockPath));
            Assert.That(first.Path, Is.EqualTo(lockPath));
        }
        Assert.That(File.Exists(lockPath), Is.False);
    }

    [Test]
    public void TheHolder_RemovesTheName_WhileItStillHoldsTheLock_AndGivesTheLockUpAfterwards()
    {
        using var dir = new TempDir();
        string lockPath = dir.File("x.sesa.lock");
        bool heldAtRemoval = false, nameThereAtRemoval = false;
        SesaBuildLock held = SesaBuildLock.Acquire(lockPath, beforeRemove: () =>
        {
            nameThereAtRemoval = File.Exists(lockPath);
            try
            {
                using var other = new FileStream(lockPath, FileMode.Open, FileAccess.ReadWrite, FileShare.None, 1);
            }
            catch (IOException)
            {
                heldAtRemoval = true; // nobody else can take it yet: a file that is removed after the lock is given up could be the one that the next holder has just made
            }
        });
        held.Dispose();
        Assert.That((nameThereAtRemoval, heldAtRemoval), Is.EqualTo((true, true)), "at the moment of the removal the file is there and the lock is held");
        Assert.That(File.Exists(lockPath), Is.False, "the name is gone");
        using SesaBuildLock next = SesaBuildLock.Acquire(lockPath);
        Assert.That(File.Exists(lockPath), Is.True, "and the lock is free for the next build");
    }

    [Test]
    public void ALockTakenOnAFileThatTheHolderBeforeRemoved_IsTakenAgainOnTheFileThatIsMadeNow()
    {
        // the holder before us deletes the name after we opened it and before we asked whether the name is still there: what we hold is a file that no other build can find
        using var dir = new TempDir();
        string lockPath = dir.File("x.sesa.lock");
        int calls = 0;
        using (SesaBuildLock taken = SesaBuildLock.Acquire(lockPath, dir.File("x.sesa"), afterOpen: () =>
        {
            if (calls++ == 0) File.Delete(lockPath);
        }))
        {
            Assert.That(calls, Is.EqualTo(2), "the lock was taken again");
            Assert.That(File.Exists(lockPath), Is.True, "the lock that is held is the file that has the name");
            IOException? e = Assert.Throws<IOException>(() => SesaBuildLock.Acquire(lockPath, dir.File("x.sesa")));
            Assert.That(e!.Message, Does.Contain(lockPath), "and a third build is refused by it");
            Assert.That(taken.Path, Is.EqualTo(lockPath));
        }
        Assert.That(File.Exists(lockPath), Is.False);
    }

    [Test]
    [HangLimit(30)]
    public void ALockWhoseNameKeepsGoingAway_IsTakenAgainAFewTimes_ThenKept()
    {
        using var dir = new TempDir();
        string lockPath = dir.File("x.sesa.lock");
        int calls = 0;
        using (SesaBuildLock.Acquire(lockPath, afterOpen: () =>
        {
            calls++;
            File.Delete(lockPath);
        }))
        {
            Assert.That(calls, Is.EqualTo(4), "four attempts, then the lock is kept as it is (a name that keeps going away is not a reason to wait for ever)");
        }
    }

    // ------------------------------------------------------------------ helpers

    private sealed class ProbeStream(byte[] bytes, Action onRead) : MemoryStream(bytes)
    {
        public override int Read(byte[] buffer, int offset, int count)
        {
            onRead();
            return base.Read(buffer, offset, count);
        }

        public override int Read(Span<byte> buffer)
        {
            onRead();
            return base.Read(buffer);
        }
    }
}

/// <summary>The child process of the two-process tests of the lock: <c>dotnet test</c> on the explicit class <see cref="BuildLockChildTests"/> of this assembly, which builds through the public builder as the job file says.</summary>
internal sealed class BuildChild : IDisposable
{
    internal const string Category = "BuildLockChild";
    internal const string JobVariable = "ESA_BUILD_LOCK_JOB";

    private readonly Process _process;
    private readonly Task<string> _stdout;
    private readonly Task<string> _stderr;

    private BuildChild(Process process, string directory)
    {
        _process = process;
        Directory = directory;
        _stdout = process.StandardOutput.ReadToEndAsync();
        _stderr = process.StandardError.ReadToEndAsync();
    }

    internal string Directory { get; }

    internal string Output => (_process.HasExited ? _stdout.Result + _stderr.Result : "(still running)");

    internal static BuildChild Start(TempDir talk, string role, ResumeCase c, bool resume)
    {
        File.WriteAllLines(talk.File("job.txt"), [$"role={role}", $"input={c.Input}", $"target={c.Target}", $"resume={(resume ? "true" : "false")}", $"dir={talk.Path}"]);
        var start = new ProcessStartInfo(Environment.ProcessPath ?? "dotnet") { RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false };
        foreach (string arg in new[] { "test", typeof(BuildChild).Assembly.Location, "--nologo", "--filter", "Category=" + Category }) start.ArgumentList.Add(arg);
        start.Environment[JobVariable] = talk.File("job.txt");
        return new BuildChild(Process.Start(start) ?? throw new InvalidOperationException("the child process did not start"), talk.Path);
    }

    internal bool WaitForFile(string name, TimeSpan limit)
    {
        var watch = Stopwatch.StartNew();
        while (watch.Elapsed < limit)
        {
            if (File.Exists(System.IO.Path.Combine(Directory, name))) return true;
            if (_process.HasExited) return File.Exists(System.IO.Path.Combine(Directory, name));
            BuilderSupport.Pause(50);
        }
        return false;
    }

    internal void AssertPassed(TimeSpan limit)
    {
        if (!_process.WaitForExit(limit))
        {
            _process.Kill(entireProcessTree: true);
            Assert.Fail("the child process did not finish in time");
        }
        string output = _stdout.Result + _stderr.Result;
        System.Text.RegularExpressions.Match passed = System.Text.RegularExpressions.Regex.Match(output, @"Passed:\s+(\d+)");
        System.Text.RegularExpressions.Match failed = System.Text.RegularExpressions.Regex.Match(output, @"Failed:\s+(\d+)");
        Assert.That(passed.Success && failed.Success, Is.True, $"no verdict from the child\n{output}");
        Assert.That((passed.Groups[1].Value, failed.Groups[1].Value), Is.EqualTo(("1", "0")), output);
        Assert.That(_process.ExitCode, Is.Zero, output);
    }

    public void Dispose()
    {
        if (!_process.HasExited) _process.Kill(entireProcessTree: true);
        _process.Dispose();
    }
}

/// <summary>The part of the two-process tests that runs in the other process (explicit: the default run never starts it by itself). The job file names the role: the holder builds and stays at the start of PH7 until the file <c>release</c> appears; the contender builds and says how it ended.</summary>
[TestFixture]
[Explicit("child process of BuildLockTests; run with --filter Category=BuildLockChild")]
[Category(BuildChild.Category)]
public sealed class BuildLockChildTests
{
    [Test]
    public void TheChildBuild()
    {
        string job = Environment.GetEnvironmentVariable(BuildChild.JobVariable) ?? throw new InvalidOperationException(BuildChild.JobVariable + " is not set");
        Dictionary<string, string> values = File.ReadAllLines(job).Select(l => l.Split('=', 2)).ToDictionary(p => p[0], p => p[1]);
        string dir = values["dir"];
        bool resume = values["resume"] == "true";
        var progress = new RecordingProgress(r =>
        {
            if (values["role"] != "holder" || r is not { Phase: EsaBuildPhase.Checksums, Fraction: 0 }) return;
            File.WriteAllText(Path.Combine(dir, "reached"), "x");
            for (int i = 0; i < 2400 && !File.Exists(Path.Combine(dir, "release")); i++) BuilderSupport.Pause(50);
        });
        try
        {
            EsaIndexBuilder.Build(IIndexInput.FromTextFile(values["input"]), values["target"], new EsaBuildOptions { Threads = 2, Fsync = false, Resume = resume }, progress);
            File.WriteAllText(Path.Combine(dir, "result.txt"), "ok");
        }
        catch (IOException e)
        {
            File.WriteAllText(Path.Combine(dir, "result.txt"), "refused IOException " + e.Message);
        }
        Assert.That(File.Exists(Path.Combine(dir, "result.txt")), Is.True);
    }
}
