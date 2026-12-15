using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// <c>ScratchDirectory</c> holds ALL the scratch of a build (work package S2.12b, item 3). The name promised it and the first version of the public builder kept only the files of the input there; the scratch of the phases that sort (about 12 bytes per letter at the peak)
/// and the state of a resumable build were beside the target, so that a caller with a fast local disk for scratch and a durable or network disk for the container could not say so. The rule: with a scratch directory named, everything but the temporary container is in
/// <c>&lt;scratch&gt;/&lt;target file name&gt;.tmp.d</c> (and the ingest in <c>.tmp.in</c>, as before); the temporary container <c>&lt;target&gt;.tmp</c> stays beside the target (the rename is atomic only inside one file system); without a scratch directory nothing changes; the container bytes
/// do not depend on it. These tests are the layout, the lock, the pre-flight per volume, failure and cancel, and Resume.
/// </summary>
[TestFixture]
public sealed class BuildScratchDirectoryTests
{
    private static readonly string s_text = BuilderSupport.Text;

    /// <summary>One target with a scratch directory of its own (a bystander file and a bystander directory in it: a scratch directory is shared, and only the names of the build may go).</summary>
    private sealed class ScratchCase : IDisposable
    {
        private readonly TempDir _dir = new();

        internal ScratchCase(string text, bool bystanders = true)
        {
            Case = new ResumeCase(text);
            Root = _dir.Sub("scratch");
            Directory.CreateDirectory(Root);
            if (!bystanders) return;
            File.WriteAllText(Path.Combine(Root, "bystander.txt"), "somebody else's file");
            Directory.CreateDirectory(Path.Combine(Root, "bystander-dir"));
            File.WriteAllText(Path.Combine(Root, "bystander-dir", "inner.bin"), "x");
        }

        internal ResumeCase Case { get; }

        /// <summary>The scratch directory that the caller names.</summary>
        internal string Root { get; }

        /// <summary>The directory of the scratch of the phases: <c>&lt;scratch&gt;/x.sesa.tmp.d</c>.</summary>
        internal string Sort => Path.Combine(Root, "x.sesa.tmp.d");

        internal string Ingest => Path.Combine(Root, "x.sesa.tmp.in");

        /// <summary>The lock of the scratch directory of the target (S2.12c: <c>.tmp.scratch.lock</c>; it guards the ingest and the phases, and was called <c>.tmp.in.lock</c> since S2.12).</summary>
        internal string ScratchLock => Path.Combine(Root, "x.sesa.tmp.scratch.lock");

        internal static string[] BystandersOnly => ["bystander-dir", "bystander.txt"];

        public void Dispose()
        {
            Case.Dispose();
            _dir.Dispose();
        }
    }

    private static SesaBuildOptions Tiny(ScratchCase s, int v = 3, int threads = 2, bool resume = false) => SesaRun.Tiny(v, threads) with { WorkDirectory = s.Root, Resume = resume, MeasureRss = false };

    /// <summary>At the hook point <paramref name="point"/>: cancels the token (<paramref name="cancel"/>) or fails the build.</summary>
    private static Action<string> InterruptAt(string point, bool cancel, CancellationTokenSource cts) => name =>
    {
        if (name != point) return;
        if (cancel) cts.Cancel();
        else throw new InjectedFailureException(point);
    };

    private static string[] Entries(string directory) => [.. Directory.GetFileSystemEntries(directory).Select(Path.GetFileName).Order(StringComparer.Ordinal)!];

    /// <summary>The files and the directories under a directory, relative, in order.</summary>
    private static string[] AllEntries(string directory) => Directory.Exists(directory) ? [.. Directory.GetFileSystemEntries(directory, "*", SearchOption.AllDirectories).Select(f => Path.GetRelativePath(directory, f).Replace('\\', '/')).Order(StringComparer.Ordinal)] : [];

    private static string[] AllFiles(string directory) => Directory.Exists(directory) ? [.. Directory.GetFiles(directory, "*", SearchOption.AllDirectories).Select(f => Path.GetRelativePath(directory, f).Replace('\\', '/')).Order(StringComparer.Ordinal)] : [];

    // ------------------------------------------------------------------ the layout

    [Test]
    [HangLimit(120)]
    public void WithAScratchDirectory_TheScratchOfEveryPhaseAndTheStateAreInIt_AndOnlyTheTemporaryContainerIsBesideTheTarget()
    {
        using var s = new ScratchCase(s_text);
        ResumeCase c = s.Case;
        var seen = new Dictionary<string, (string[] Out, string[] Sort)>();
        void Note(string point) => seen.TryAdd(point, (Entries(c.OutDir), AllEntries(s.Sort)));
        SesaBuildOptions o = Tiny(s, resume: true) with
        {
            SaTrace = n => { if (n is "naming" or "leaf" or "partition" or "ph23") Note("sa:" + n); },
            LcpTrace = n => Note("lcp:" + n),
            Hook = Note,
        };
        SesaBuilder.Build(c.Input, c.Target, o);
        Assert.That(seen.Keys, Does.Contain("sa:naming").And.Contain("sa:ph23").And.Contain("lcp:b1").And.Contain("lcp:b2").And.Contain("lcp:b3").And.Contain(SesaHooks.BwtBuilt), "the points at which each phase has files on the disk were reached");
        foreach ((string point, (string[] outside, string[] sort)) in seen)
        {
            Assert.That(outside, Is.SubsetOf(new[] { "x.sesa", "x.sesa.lock", "x.sesa.tmp" }), $"{point}: beside the target there is the container, its lock and nothing of the scratch ({string.Join(", ", outside)})");
            Assert.That(outside, Does.Not.Contain("x.sesa.tmp.d"), $"{point}: no scratch directory beside the target");
        }
        Assert.That(seen["sa:naming"].Sort, Does.Contain("ph1"), "PH1 works in <scratch>/x.sesa.tmp.d/ph1");
        Assert.That(seen["sa:ph23"].Sort, Does.Contain("ph3").And.Contain("ranks.bin"), "PH2 / PH3 work in <scratch>/x.sesa.tmp.d/ph3 and read the rank file there");
        Assert.That(seen["lcp:b2"].Sort, Does.Contain("ph4"), "PH4 works in <scratch>/x.sesa.tmp.d/ph4");
        Assert.That(seen["lcp:b3"].Sort, Does.Contain("ph5"), "and PH5 in <scratch>/x.sesa.tmp.d/ph5");
        Assert.That(seen[SesaHooks.BwtBuilt].Sort, Does.Contain("ph6").And.Contain("ph6/bwt.bin"), "the BWT of PH6 is a file in <scratch>/x.sesa.tmp.d/ph6");
        Assert.That(seen[SesaHooks.Packed].Sort, Does.Contain("state.json"), "the state of a resumable build is in it too");
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly), "nothing of the build is left in the scratch directory but what was there");
        Assert.That(Entries(c.OutDir), Is.EqualTo(new[] { "x.sesa" }), "nothing is left beside the target but the container");
    }

    [Test]
    [HangLimit(120)]
    public void WithoutAScratchDirectory_NothingChanges_TheScratchIsBesideTheTarget()
    {
        using var s = new ScratchCase(s_text);
        ResumeCase c = s.Case;
        var seen = new List<(string[] Out, string[] Elsewhere)>();
        SesaBuildOptions o = SesaRun.Tiny(3, 2) with { Resume = true, MeasureRss = false, LcpTrace = n => { if (n == "b2") seen.Add((Entries(c.OutDir), AllFiles(s.Root).Concat(Entries(s.Root)).ToArray())); } };
        SesaBuilder.Build(c.Input, c.Target, o);
        Assert.That(seen, Has.Count.EqualTo(1));
        Assert.That(seen[0].Out, Does.Contain("x.sesa.tmp.d").And.Contain("x.sesa.tmp"), "the scratch directory and the temporary container, beside the target, as before");
        Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly), "an unnamed scratch directory is not looked at");
    }

    [TestCase(false, 1)]
    [TestCase(false, 4)]
    [TestCase(true, 1)]
    [TestCase(true, 4)]
    [HangLimit(120)]
    public void TheContainer_ThroughThePublicBuilderAtTheDefaultTunings_IsTheSameWithAndWithoutAScratchDirectory(bool resume, int threads)
    {
        using var s = new ScratchCase(s_text);
        ResumeCase c = s.Case;
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = threads, Resume = resume, Fsync = false });
        byte[] without = BuilderSupport.ReadAll(c.Target);
        File.Delete(c.Target);
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = threads, Resume = resume, Fsync = false, ScratchDirectory = s.Root });
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(without), "the bytes do not depend on where the scratch is");
        Assert.That(without, Is.EqualTo(BuilderSupport.Reference(s_text)));
        Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly));
        Assert.That(Entries(c.OutDir), Is.EqualTo(new[] { "x.sesa" }));
    }

    [Test]
    [HangLimit(60)]
    public void TheScratchDirectoryOfTheTarget_IsInTheNameOfTheTargetFile_SoTwoTargetsShareADirectoryWithoutSharingAScratch()
    {
        using var s = new ScratchCase(s_text);
        using var other = new TempDir();
        string a = other.File("a.sesa"), b = other.File("b.sesa");
        var seen = new List<string>();
        SesaBuildOptions o = Tiny(s) with { LcpTrace = n => { if (n == "b2") seen.AddRange(Entries(s.Root)); } };
        SesaBuilder.Build(s.Case.Input, a, o);
        SesaBuilder.Build(s.Case.Input, b, o);
        Assert.That(seen, Does.Contain("a.sesa.tmp.d").And.Contain("b.sesa.tmp.d"), "each target has the scratch directory of its own name");
        Assert.That(File.ReadAllBytes(a), Is.EqualTo(File.ReadAllBytes(b)));
    }

    // ------------------------------------------------------------------ (a) the lock of the scratch directory guards the scratch of the phases

    private sealed class Hold : IDisposable
    {
        private readonly ManualResetEventSlim _reached = new(false);
        private readonly ManualResetEventSlim _release = new(false);

        internal void Wait()
        {
            _reached.Set();
            if (!_release.Wait(TimeSpan.FromSeconds(100))) throw new TimeoutException("the test did not release the build");
        }

        internal void AwaitReached() => Assert.That(_reached.Wait(TimeSpan.FromSeconds(100)), Is.True, "the first build reached the point at which it is held");

        internal void Let() => _release.Set();

        public void Dispose()
        {
            _release.Set();
            _reached.Dispose();
            _release.Dispose();
        }
    }

    private static string Tree(params string[] roots) => string.Join("--\n", roots.Select(r => r + "\n" + BuilderSupport.Snapshot(r)));

    /// <summary>The point of the first build at which it is held: a trace point inside a phase (PH1, PH2 / PH3, PH4).</summary>
    [TestCase("ph1", "naming", false)]
    [TestCase("ph2/ph3", "leaf", false)]
    [TestCase("ph4", "b2", false)]
    [TestCase("ph1", "naming", true)]
    [TestCase("ph2/ph3", "leaf", true)]
    [TestCase("ph4", "b2", true)]
    [HangLimit(150)]
    public void ARefusedBuild_LeavesTheWholeTreeAsItWas_WhileTheFirstBuildIsInsideAPhaseThatSortsOrScans_AndTheFirstCompletes(string phase, string trace, bool sameFileNameInAnotherDirectory)
    {
        using var s = new ScratchCase(s_text);
        ResumeCase c = s.Case;
        using var other = new TempDir();
        string secondTarget = sameFileNameInAnotherDirectory ? Path.Combine(other.Path, "x.sesa") : c.Target;
        using var hold = new Hold();
        int seen = 0;
        SesaBuildOptions o = Tiny(s, resume: false) with
        {
            SaTrace = n => { if (n == trace && Interlocked.Increment(ref seen) == 1) hold.Wait(); },
            LcpTrace = n => { if (n == trace && Interlocked.Increment(ref seen) == 1) hold.Wait(); },
        };
        Task<SesaBuildResult> first = Task.Run(() => SesaBuilder.Build(c.Input, c.Target, o));
        try
        {
            hold.AwaitReached();
            Assert.That(Directory.Exists(s.Sort), Is.True, $"{phase}: the first build has its scratch in the scratch directory");
            string[] files = AllFiles(s.Sort);
            string[] roots = sameFileNameInAnotherDirectory ? [s.Root, c.OutDir, other.Path] : [s.Root, c.OutDir];
            string before = Tree(roots);
            IOException? e = Assert.Throws<IOException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), secondTarget, new EsaBuildOptions { Threads = 2, Fsync = false, ScratchDirectory = s.Root }));
            Assert.That(e!.Message, Does.Contain(sameFileNameInAnotherDirectory ? s.Root : c.Lock), "the refusal names the lock or the scratch directory");
            Assert.That(Tree(roots), Is.EqualTo(before), $"{phase}: the refused build created, deleted and wrote nothing: the scratch of the phases of the build that holds the lock is as it was");
            Assert.That(AllFiles(s.Sort), Is.EqualTo(files), $"{phase}: every file of the first build's scratch is still there");
        }
        finally
        {
            hold.Let();
        }
        first.GetAwaiter().GetResult();
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)), "the first build completed with the reference container");
        Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly));
    }

    [Test]
    [HangLimit(120)]
    public void TheLockOfTheScratchDirectory_IsCalledAfterTheScratch_AndIsTheFileThatIsHeldWhileTheBuildRuns_InTheDirectoryOfTheScratch()
    {
        // S2.12c, item 3: the name that S2.12 gave it (<name>.tmp.in.lock) says "the ingest"; since S2.12b it guards the whole scratch of the target (<name>.tmp.in and <name>.tmp.d)
        using var s = new ScratchCase(s_text);
        ResumeCase c = s.Case;
        var seen = new Dictionary<string, (string[] Names, bool NewNameIsHeld, bool OldNameExists)>();
        void Look(string point)
        {
            bool held;
            try
            {
                using var probe = new FileStream(s.ScratchLock, FileMode.Open, FileAccess.ReadWrite, FileShare.None, 1);
                held = false;
            }
            catch (IOException)
            {
                held = true; // the file is there and somebody holds it
            }
            catch (UnauthorizedAccessException)
            {
                held = true;
            }
            seen.TryAdd(point, (Entries(s.Root), held, File.Exists(Path.Combine(s.Root, "x.sesa.tmp.in.lock"))));
        }
        SesaBuilder.Build(c.Input, c.Target, Tiny(s) with { Hook = Look, LcpTrace = n => { if (n == "b2") Look("lcp:b2"); } });
        Assert.That(seen.Keys, Does.Contain(SesaHooks.Scanned).And.Contain(SesaHooks.Packed).And.Contain("lcp:b2").And.Contain(SesaHooks.Checksummed));
        foreach ((string point, (string[] names, bool newNameIsHeld, bool oldNameExists)) in seen)
        {
            Assert.That(names, Does.Contain("x.sesa.tmp.scratch.lock"), $"{point}: the lock of the scratch directory is in the scratch directory, beside the scratch that it guards");
            Assert.That(newNameIsHeld, Is.True, $"{point}: the file x.sesa.tmp.scratch.lock is held by the build (an exclusive open of it is refused)");
            Assert.That(oldNameExists || names.Contains("x.sesa.tmp.in.lock"), Is.False, $"{point}: no file of the old name x.sesa.tmp.in.lock");
            Assert.That(names, Does.Contain("x.sesa.tmp.d").Or.Contain("x.sesa.tmp.in").Or.Contain("bystander.txt"), $"{point}: the scratch is in the same directory");
        }
        Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly), "a build leaves no file of either name");
    }

    // ------------------------------------------------------------------ (b) the free space, per volume

    /// <summary>A reservation source that says how much room there is in each directory (the longest prefix of the directory decides) and otherwise behaves like the system's.</summary>
    private sealed class PerDirectorySource(params (string Directory, long Free)[] rooms) : IReservationSource
    {
        internal List<string> Asked { get; } = [];

        public bool CanPreallocate => true;

        public FileStream CreatePreallocated(string path, long length) => SystemReservationSource.Instance.CreatePreallocated(path, length);

        public long AvailableFreeBytes(string directory)
        {
            lock (Asked) Asked.Add(Path.GetFullPath(directory));
            string full = Path.GetFullPath(directory);
            (string Directory, long Free)? best = null;
            foreach ((string d, long free) in rooms)
            {
                string root = Path.GetFullPath(d);
                if ((full == root || full.StartsWith(root + Path.DirectorySeparatorChar, StringComparison.Ordinal)) && (best is null || root.Length > Path.GetFullPath(best.Value.Directory).Length)) best = (d, free);
            }
            return best?.Free ?? -1;
        }
    }

    [Test]
    public void TheCheckOfTheFreeSpace_OnOneVolume_IsOneSum_OnTwoVolumes_ItIsTwoChecks()
    {
        var one = new FixedFreeSource(1_000);
        SesaBuilder.CheckFreeSpace(one, "/c", "/s", 600, 400, 0, 0);
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new FixedFreeSource(999), "/c", "/s", 600, 400, 0, 0), "the two directories report the same room: one volume, the sum 1,000 does not fit 999");
        SesaBuilder.CheckFreeSpace(new FixedFreeSource(999), "/c", "/s", 600, 399, 0, 0);
        SesaBuilder.CheckFreeSpace(new PerDirectorySource(("/c", 700), ("/s", 400)), "/c", "/s", 600, 400, 0, 0);
        IOException? c = Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new PerDirectorySource(("/c", 599), ("/s", 10_000)), "/c", "/s", 600, 400, 0, 0), "the container volume needs the container");
        Assert.That(c!.Message, Does.Contain("/c").And.Contain("600").And.Contain("container"));
        IOException? s = Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new PerDirectorySource(("/c", 10_000), ("/s", 399)), "/c", "/s", 600, 400, 0, 0), "the scratch volume needs the scratch");
        Assert.That(s!.Message, Does.Contain("/s").And.Contain("400").And.Contain("scratch"));
        SesaBuilder.CheckFreeSpace(new PerDirectorySource(("/c", 600), ("/s", 400)), "/c", "/s", 600, 400, 0, 0);
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new PerDirectorySource(("/c", 600), ("/s", 300)), "/c", "/s", 600, 400, 0, 99), "what a resume frees first counts for the scratch volume, and not for the container");
        SesaBuilder.CheckFreeSpace(new PerDirectorySource(("/c", 600), ("/s", 300)), "/c", "/s", 600, 400, 0, 100);
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new PerDirectorySource(("/c", 599), ("/s", 10_000)), "/c", "/s", 600, 400, 0, 50), "what a resume frees in the scratch directory is not room on the volume of the container");
        SesaBuilder.CheckFreeSpace(new PerDirectorySource(("/c", 599), ("/s", 10_000)), "/c", "/s", 600, 400, 1, 0);
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new PerDirectorySource(("/c", 10_000), ("/s", 399)), "/c", "/s", 600, 400, 50, 0), "and what it frees of the container is not room on the volume of the scratch");
        SesaBuilder.CheckFreeSpace(new PerDirectorySource(("/c", -1), ("/s", 400)), "/c", "/s", 600, 400, 0, 0);
        SesaBuilder.CheckFreeSpace(new PerDirectorySource(("/c", 600), ("/s", -1)), "/c", "/s", 600, 400, 0, 0);
        SesaBuilder.CheckFreeSpace(new FixedFreeSource(-1), "/c", "/s", 600, 400, 0, 0);
        SesaBuilder.CheckFreeSpace(new FixedFreeSource(1_000), "/c", "/c", 600, 400, 0, 0);
        Assert.Throws<IOException>(() => SesaBuilder.CheckFreeSpace(new FixedFreeSource(999), "/c", "/c", 600, 400, 0, 0), "one directory is one volume");
    }

    [Test]
    [HangLimit(60)]
    public void ABuildWithAScratchDirectory_ChecksTheContainerVolumeForTheContainer_AndTheScratchVolumeForTheScratch()
    {
        using var s = new ScratchCase(s_text);
        ResumeCase c = s.Case;
        PackedTextInfo info = PackedTextWriter.Scan(c.Input);
        SesaPlan plan = SesaLayout.Plan(info, true);
        long container = plan.ReservedLength, scratch = SesaBuilder.ScratchBytesPerChar * info.N;
        SesaBuildOptions With(long containerFree, long scratchFree) => Tiny(s) with { Files = new MappedFileOptions { Source = new PerDirectorySource((c.OutDir, containerFree), (s.Root, scratchFree)) } };
        string beforeOut = Tree(c.OutDir), beforeRoot = Tree(s.Root);
        IOException? scratchShort = Assert.Throws<IOException>(() => SesaBuilder.Build(c.Input, c.Target, With(container + 1_000_000, scratch - 1)));
        Assert.That(scratchShort!.Message, Does.Contain(s.Root), "the refusal names the scratch directory");
        IOException? containerShort = Assert.Throws<IOException>(() => SesaBuilder.Build(c.Input, c.Target, With(container - 1, scratch + 1_000_000)));
        Assert.That(containerShort!.Message, Does.Contain(c.OutDir), "the refusal names the directory of the target");
        Assert.That((Tree(c.OutDir), Tree(s.Root)), Is.EqualTo((beforeOut, beforeRoot)), "the pre-flight refuses before anything is made");
        SesaBuilder.Build(c.Input, c.Target, With(container, scratch));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)), "each volume has exactly what it needs: the build goes through");
    }

    /// <summary>A source that answers each directory with the next of a list of figures (the last one again and again): the room that a build sees at its pre-flight and the room that it sees later, at the placement of the LCP.</summary>
    private sealed class SequenceSource(Dictionary<string, long[]> answers) : IReservationSource
    {
        private readonly Dictionary<string, int> _asked = [];

        public bool CanPreallocate => true;

        public FileStream CreatePreallocated(string path, long length) => SystemReservationSource.Instance.CreatePreallocated(path, length);

        public long AvailableFreeBytes(string directory)
        {
            lock (_asked)
            {
                string full = Path.GetFullPath(directory);
                if (!answers.TryGetValue(full, out long[]? list)) return -1;
                int i = _asked.GetValueOrDefault(full);
                _asked[full] = i + 1;
                return list[Math.Min(i, list.Length - 1)];
            }
        }
    }

    [Test]
    [HangLimit(120)]
    public void TheGrowthOfTheContainerAndTheSpillOfPh5_AreCheckedOnTheirOwnVolumes_AtThePlacementOfTheLcp()
    {
        string text = StringFamilies.RandomDna(30_000, 5) + new string('A', 2_600); // an LCP of two bytes per entry: the container grows behind its reserved length
        long growth, spill;
        using (var probe = new ScratchCase(text))
        {
            SesaBuildResult r = SesaBuilder.Build(probe.Case.Input, probe.Case.Target, Tiny(probe) with { Threads = 2 });
            growth = r.GrownBytes;
            spill = SesaBuilder.SpillBytesPerEntry * (r.MaxLcp + 1);
        }
        Assert.That((growth, spill), Is.GreaterThan((0L, 0L)));
        const long ample = 1L << 40;
        foreach ((string which, long containerLater, long scratchLater, bool refused) in new[] { ("container short by one byte", growth - 1, ample, true), ("scratch short by one byte", ample, spill - 1, true), ("both exact", growth, spill, false) })
        {
            using var s = new ScratchCase(text);
            ResumeCase c = s.Case;
            var source = new SequenceSource(new Dictionary<string, long[]>
            {
                [Path.GetFullPath(c.OutDir)] = [ample, containerLater],
                [Path.GetFullPath(s.Root)] = [ample + 1, scratchLater],
            });
            SesaBuildOptions o = Tiny(s) with { Files = new MappedFileOptions { Source = source } };
            if (!refused)
            {
                SesaBuilder.Build(c.Input, c.Target, o);
                Assert.That(File.Exists(c.Target), Is.True, which);
                continue;
            }
            IOException? e = Assert.Throws<IOException>(() => SesaBuilder.Build(c.Input, c.Target, o), which);
            Assert.That(e!.Message, Does.Contain("LCP sections and the spill").And.Contain(which.StartsWith("container", StringComparison.Ordinal) ? c.OutDir : s.Root), $"{which}: the refusal names the directory of the volume that is short ({e.Message})");
            Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly), which);
            Assert.That(Entries(c.OutDir), Is.Empty, which);
        }
    }

    [Test]
    [HangLimit(60)]
    public void WithoutAScratchDirectory_TheContainerAndTheScratchAreOneSum_AsBefore()
    {
        using var s = new ScratchCase(s_text);
        ResumeCase c = s.Case;
        PackedTextInfo info = PackedTextWriter.Scan(c.Input);
        long need = SesaLayout.Plan(info, true).ReservedLength + (SesaBuilder.ScratchBytesPerChar * info.N);
        SesaBuildOptions o = SesaRun.Tiny(3, 2) with { MeasureRss = false };
        Assert.Throws<IOException>(() => SesaBuilder.Build(c.Input, c.Target, o with { Files = new MappedFileOptions { Source = new FixedFreeSource(need - 1) } }));
        SesaBuilder.Build(c.Input, c.Target, o with { Files = new MappedFileOptions { Source = new FixedFreeSource(need) } });
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
    }

    // ------------------------------------------------------------------ (c) failure and cancel without Resume

    [Test]
    [HangLimit(280)]
    public void AFailureOrACancelAtEveryHookPoint_WithoutResume_RemovesTheScratchOfTheTargetAndTheContainer_AndTouchesNothingElse()
    {
        byte[] old = BuilderSupport.Reference("mississippi" + s_text);
        foreach (bool cancel in new[] { false, true })
        {
            foreach (string point in SesaHooks.All)
            {
                using var s = new ScratchCase(s_text);
                ResumeCase c = s.Case;
                File.WriteAllBytes(c.Target, old);
                using var cts = new CancellationTokenSource();
                SesaBuildOptions o = Tiny(s) with { Cancellation = cts.Token, Hook = InterruptAt(point, cancel, cts) };
                Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, o));
                string label = $"{(cancel ? "cancel" : "failure")} at {point}";
                Assert.That(e, cancel ? Is.InstanceOf<OperationCanceledException>() : Is.InstanceOf<InjectedFailureException>(), $"{label}: {BuilderSupport.Describe(e)}");
                Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly), $"{label}: the scratch directory of the target, the ingest and the lock are gone; the bystanders are as they were");
                Assert.That(File.ReadAllText(Path.Combine(s.Root, "bystander.txt")), Is.EqualTo("somebody else's file"), label);
                Assert.That(File.Exists(Path.Combine(s.Root, "bystander-dir", "inner.bin")), Is.True, label);
                Assert.That(Entries(c.OutDir), Is.EqualTo(new[] { "x.sesa" }), $"{label}: the temporary container and the lock are gone");
                Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(old), $"{label}: the container at the target is untouched");
            }
        }
    }

    [Test]
    [HangLimit(280)]
    public void AFailureInsideAPhase_WithoutResume_RemovesTheScratchOfTheTarget_AtEveryTracePoint()
    {
        using var probe = new ScratchCase(s_text);
        var names = new List<string>();
        SesaBuilder.Build(probe.Case.Input, probe.Case.Target, Tiny(probe) with { SaTrace = names.Add, LcpTrace = names.Add });
        foreach (string point in names.Distinct())
        {
            foreach (bool inLcp in new[] { false, true })
            {
                using var s = new ScratchCase(s_text);
                Action<string> hook = name => { if (name == point) throw new InjectedFailureException(point); };
                Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(s.Case.Input, s.Case.Target, Tiny(s) with { SaTrace = inLcp ? null : hook, LcpTrace = inLcp ? hook : null }));
                if (e is null) continue; // the point belongs to the other stage
                Assert.That(e, Is.InstanceOf<InjectedFailureException>(), point);
                Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly), $"trace {point}");
                Assert.That(Entries(s.Case.OutDir), Is.Empty, $"trace {point}");
            }
        }
    }

    // ------------------------------------------------------------------ (d) Resume with the state in the scratch directory

    [Test]
    [HangLimit(280)]
    public void ABuildWithTheSameTargetAndTheSameScratchDirectory_ContinuesAfterAFailureOrACancel_AtEveryHookPoint()
    {
        foreach (bool cancel in new[] { false, true })
        {
            foreach (string point in SesaHooks.All)
            {
                using var s = new ScratchCase(s_text);
                ResumeCase c = s.Case;
                using var cts = new CancellationTokenSource();
                SesaBuildOptions o = Tiny(s, resume: true) with { Cancellation = cts.Token, Hook = InterruptAt(point, cancel, cts) };
                Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, o));
                string label = $"{(cancel ? "cancel" : "failure")} at {point}";
                Assert.That(e, cancel ? Is.InstanceOf<OperationCanceledException>() : Is.InstanceOf<InjectedFailureException>(), $"{label}: {BuilderSupport.Describe(e)}");
                Assert.That(Entries(c.OutDir), Does.Not.Contain("x.sesa.tmp.d"), $"{label}: the state is not beside the target");
                if (point != SesaHooks.Start && point != SesaHooks.Scanned && point != SesaHooks.Created) Assert.That(AllFiles(s.Sort), Does.Contain("state.json"), $"{label}: the state of the stages is in the scratch directory");
                Assert.That(File.Exists(c.Lock), Is.False, label);
                Assert.That(Directory.Exists(s.Ingest) || File.Exists(s.ScratchLock), Is.False, $"{label}: the ingest and the lock are gone");
                SesaBuildResult r = SesaBuilder.Build(c.Input, c.Target, Tiny(s, resume: true));
                Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)), $"{label}: the container of an uninterrupted build");
                bool expectResumed = point is not (SesaHooks.Start or SesaHooks.Scanned or SesaHooks.Created);
                Assert.That(r.Resume!.Accepted, Is.EqualTo(expectResumed), $"{label}: a build with the same scratch directory finds the state and continues");
                Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly), $"{label}: nothing is left in the scratch directory");
                Assert.That(Entries(c.OutDir), Is.EqualTo(new[] { "x.sesa" }), label);
            }
        }
    }

    [Test]
    [HangLimit(120)]
    public void ABuildWithAnotherScratchDirectory_FindsNoState_StartsClean_AndDoesNotTouchTheOldOne()
    {
        using var s = new ScratchCase(s_text);
        using var s2 = new ScratchCase(s_text);
        ResumeCase c = s.Case;
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(c.Input, c.Target, Tiny(s, resume: true) with { Hook = name => { if (name == SesaHooks.LcpChildBuilt) throw new InjectedFailureException(name); } }));
        string[] oldFiles = AllFiles(s.Sort);
        Assert.That(oldFiles, Does.Contain("state.json"));
        string oldTree = Tree(s.Root);
        SesaBuildResult r = SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(3, 2) with { WorkDirectory = s2.Root, Resume = true, MeasureRss = false });
        Assert.That(r.Resume!.StateFound, Is.False, "there is no state in the other scratch directory");
        Assert.That(r.Resume.Accepted, Is.False, "the build starts clean");
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        Assert.That(Tree(s.Root), Is.EqualTo(oldTree), "the leftovers of the other directory are the caller's: the build does not touch them");
        Assert.That(Entries(s2.Root), Is.EqualTo(ScratchCase.BystandersOnly));
    }

    [TestCase("cancel")]
    [TestCase("failure")]
    [HangLimit(120)]
    public void ABuildWithoutResume_RemovesWhatAFailedOrCancelledResumableBuildLeft_TheRecipeToDiscardIt(string how)
    {
        using var s = new ScratchCase(s_text);
        ResumeCase c = s.Case;
        using var cts = new CancellationTokenSource();
        SesaBuildOptions interrupted = Tiny(s, resume: true) with { Cancellation = cts.Token, Hook = InterruptAt(SesaHooks.LcpChildBuilt, how == "cancel", cts) };
        Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, interrupted));
        Assert.That(e, how == "cancel" ? Is.InstanceOf<OperationCanceledException>() : Is.InstanceOf<InjectedFailureException>(), BuilderSupport.Describe(e));
        Assert.That(File.Exists(c.Tmp), Is.True, "the temporary container of a resumable build that did not finish stays beside the target");
        Assert.That(AllFiles(s.Sort), Does.Contain("state.json"), "and its state in the scratch directory");
        // the recipe: a build of the same target without Resume (and, with a scratch directory, the same one) removes both and builds clean
        string[] atTheStart = [];
        SesaBuildResult r = SesaBuilder.Build(c.Input, c.Target, Tiny(s, resume: false) with { Hook = name => { if (name == SesaHooks.Created) atTheStart = AllEntries(s.Sort); } });
        Assert.That(atTheStart, Is.Empty, "the leftovers were removed before the build made anything of its own (a state of the old build that stayed until the end would be taken for a state of this one by a kill and a later Resume)");
        Assert.That(r.Resume, Is.Null);
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        Assert.That(Entries(c.OutDir), Is.EqualTo(new[] { "x.sesa" }), "nothing of the resumable build is left beside the target");
        Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly), "nothing of it is left in the scratch directory");
        // and the same through the public builder, which is what a caller has
        File.Delete(c.Target);
        using var cts2 = new CancellationTokenSource();
        var progress = new RecordingProgress(p => { if (p is { Phase: EsaBuildPhase.Psi, Fraction: 0 }) cts2.Cancel(); });
        Assert.Throws<OperationCanceledException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = 2, Fsync = false, Resume = true, ScratchDirectory = s.Root }, progress, cts2.Token));
        Assert.That(File.Exists(c.Tmp), Is.True);
        Assert.That(AllFiles(s.Sort), Does.Contain("state.json"));
        EsaBuildResult discarded = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = 2, Fsync = false, ScratchDirectory = s.Root });
        Assert.That(discarded.Resumed, Is.False);
        Assert.That(Entries(c.OutDir), Is.EqualTo(new[] { "x.sesa" }));
        Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly));
    }

    [Test]
    [HangLimit(120)]
    public void AResumableBuildThatIsCancelled_KeepsItsStateLikeAFailedOne_AndTheNextResumeContinues()
    {
        using var s = new ScratchCase(s_text);
        ResumeCase c = s.Case;
        using var cts = new CancellationTokenSource();
        Assert.Throws<OperationCanceledException>(() => SesaBuilder.Build(c.Input, c.Target, Tiny(s, resume: true) with { Cancellation = cts.Token, Hook = name => { if (name == SesaHooks.BwtBuilt) cts.Cancel(); } }));
        string[] kept = AllFiles(s.Sort);
        Assert.That(kept, Does.Contain("state.json").And.Contain("ph6/bwt.bin"), "the state and the BWT of the stages that are complete");
        SesaBuildResult r = SesaBuilder.Build(c.Input, c.Target, Tiny(s, resume: true));
        Assert.That(r.Resume!.Accepted, Is.True);
        Assert.That(r.Resume.Skipped, Is.EqualTo(new[] { "packed", "sa", "lcp", "bwt" }));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
    }

    // ------------------------------------------------------------------ the ingest and the scratch of the phases, one directory

    [TestCase("stream")]
    [TestCase("fasta")]
    [HangLimit(150)]
    public void AStreamAndAFastaFile_WithAScratchDirectory_KeepTheirIngestAndTheSortScratchInIt_AndLeaveNothingAfterEveryHookPoint(string kind)
    {
        foreach (string point in SesaHooks.All.Prepend("success"))
        {
            using var s = new ScratchCase(s_text);
            ResumeCase c = s.Case;
            string fa = Path.Combine(c.OutDir, "..", "in-" + Guid.NewGuid().ToString("N") + ".fa");
            File.WriteAllText(fa, ">a\n" + s_text[..700] + "\n>b\n" + s_text[700..] + "\n");
            try
            {
                IIndexInput input = kind == "stream" ? IIndexInput.FromStream(new MemoryStream(Encoding.Latin1.GetBytes(">a\n" + s_text[..700] + "\n>b\n" + s_text[700..] + "\n")), new FastaOptions()) : IIndexInput.FromFasta(fa);
                var during = new List<string>();
                SesaBuildOptions o = Tiny(s) with
                {
                    Hook = name =>
                    {
                        if (name == SesaHooks.Scanned) during.AddRange(Entries(s.Root));
                        if (name == point) throw new InjectedFailureException(point);
                    },
                };
                Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(input, c.Target, o));
                if (point != SesaHooks.Start) Assert.That(during, Does.Contain("x.sesa.tmp.in").And.Contain("x.sesa.tmp.scratch.lock").And.Not.Contain("x.sesa.tmp.in.lock"), $"{kind}: the ingest and the lock of the scratch directory (S2.12c: not the old name) are in the scratch directory while the input is scanned");
                Assert.That(Entries(s.Root), Is.EqualTo(ScratchCase.BystandersOnly), $"{kind} {point}: nothing of the ingest or of the sort scratch is left");
                Assert.That(Entries(c.OutDir), Is.EqualTo(point == "success" ? new[] { "x.sesa" } : []), $"{kind} {point}");
                Assert.That(e is null, Is.EqualTo(point == "success"), BuilderSupport.Describe(e));
            }
            finally
            {
                File.Delete(fa);
            }
        }
    }
}
