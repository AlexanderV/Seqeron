using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// The families of tests of the internal builder, run again through the public builder (work package S2.12, test (h), gate 5): the identity of the container for tiny geometries of every stage, the failure at every hook point, the resume after a kill at every hook point,
/// the stream spool and the FASTA input, the scratch directory and its ledger. The public call cannot name a hook or a tuning, and production code has no seam for them (work package S2.12b, item 1c: the seam of the first version is gone), so these tests run the internal builder
/// with the options that <c>EsaIndexBuilder.ToInternal</c> makes of the options of the caller (the function that <c>Build</c> itself calls: the mapping of every option, the token, the progress sink) and the tuning and the hooks of the test, and make the result with
/// <c>EsaIndexBuilder.ToResult</c> (<see cref="MappedBuild"/>). What these runs do not go through is the validation of the public call and its order, the lock aside (the internal builder takes it): the tests of the validation and the end-to-end tests of <c>Build</c> at the default
/// tunings (the options, the result, the progress, the cancellation, the lock, the five containers of the vectors) pin those. The original tests of the internal builder are unchanged.
/// </summary>
[TestFixture(false)]
[TestFixture(true)]
public sealed class FacadeFamiliesTests(bool inAScratchDirectory)
{
    private static readonly string s_text = BuilderSupport.Text;

    /// <summary>
    /// Work package S2.12b, item 3: the families run twice, as they were (the scratch beside the target) and with a scratch directory named (all the scratch of the build in it): the same containers, the same failures, the same files left, the same resume, and nothing left in the scratch directory.
    /// </summary>
    private string? _scratchDirectory;

    [SetUp]
    public void MakeTheScratchDirectory() => _scratchDirectory = inAScratchDirectory ? Directory.CreateTempSubdirectory("esa-families-scratch-").FullName : null;

    [TearDown]
    public void RemoveTheScratchDirectory()
    {
        if (_scratchDirectory is not null && Directory.Exists(_scratchDirectory)) Directory.Delete(_scratchDirectory, true);
    }

    /// <summary>The options of the test, with the scratch directory of the fixture when it has one (an option of the test that names its own wins).</summary>
    private EsaBuildOptions Scratched(EsaBuildOptions options) => options.ScratchDirectory is null && _scratchDirectory is not null ? options with { ScratchDirectory = _scratchDirectory } : options;

    /// <summary>The tiny geometry of <see cref="SesaRun.Tiny"/> with what the facade put in the options kept (the lock does not depend on it: the token, the reporter, Resume, the fsync, the work directory).</summary>
    private static Func<SesaBuildOptions, SesaBuildOptions> Tiny(int v, int threads, Action<string>? hook = null, IoCounters? counters = null) => o => SesaRun.Tiny(v, threads, o.IncludePsi) with
    {
        Resume = o.Resume,
        IncludeRmq = o.IncludeRmq,
        ChildCodec = o.ChildCodec,
        Cancellation = o.Cancellation,
        Progress = o.Progress,
        WorkDirectory = o.WorkDirectory,
        Fsync = o.Fsync,
        Hook = hook,
        Counters = counters,
    };

    private EsaBuildResult Build(ResumeCase c, EsaBuildOptions options, Func<SesaBuildOptions, SesaBuildOptions> experiment, IIndexInput? input = null, IProgress<EsaBuildProgress>? progress = null)
        => MappedBuild.Run(input ?? IIndexInput.FromTextFile(c.Input), c.Target, Scratched(options), progress, CancellationToken.None, experiment);

    // ------------------------------------------------------------------ the identity of the container

    [TestCase(0, true)]
    [TestCase(1, true)]
    [TestCase(2, false)]
    [TestCase(3, true)]
    [TestCase(4, false)]
    [TestCase(5, true)]
    [TestCase(6, true)]
    [TestCase(7, false)]
    [TestCase(8, true)]
    [TestCase(9, true)]
    [TestCase(10, false)]
    [TestCase(11, true)]
    public void TheContainer_ThroughTheFacade_WithTheTinyGeometryOfEveryStage_IsTheContainerOfTheDefaultSizes(int v, bool psi)
    {
        using var c = new ResumeCase(s_text);
        Build(c, BuilderSupport.Quick(o => o with { IncludePsi = psi, Threads = 1 + (v % 3) }), Tiny(v, 1 + (v % 3)));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text, psi)), $"geometry {v}, psi {psi}");
        BuilderSupport.AssertNothingLeft($"geometry {v}", c, targetMayExist: true, scratchDirectory: _scratchDirectory);
    }

    [TestCase("text file")]
    [TestCase("fasta")]
    [TestCase("stream")]
    [TestCase("memory")]
    public void EveryKindOfInput_ThroughTheFacade_GivesTheContainerOfTheCleanedText(string kind)
    {
        using var c = new ResumeCase(s_text);
        string work = Directory.CreateTempSubdirectory("esa-work-").FullName;
        try
        {
            string fa = Path.Combine(work, "in.fa");
            File.WriteAllText(fa, ">a\n" + s_text + "\n");
            IIndexInput input = kind switch
            {
                "text file" => IIndexInput.FromTextFile(c.Input),
                "fasta" => IIndexInput.FromFasta(fa, new FastaOptions { RecordTable = false }),
                "stream" => IIndexInput.FromStream(new MemoryStream(Encoding.Latin1.GetBytes(s_text))),
                _ => IIndexInput.FromMemory(Encoding.Latin1.GetBytes(s_text)),
            };
            Build(c, BuilderSupport.Quick(o => o with { ScratchDirectory = work }), Tiny(2, 2), input);
            Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)), kind);
            Assert.That(Directory.GetFileSystemEntries(work).Select(Path.GetFileName), Is.EqualTo(new[] { "in.fa" }), $"{kind}: the scratch directory is as it was");
        }
        finally
        {
            Directory.Delete(work, true);
        }
    }

    // ------------------------------------------------------------------ the failure at every hook point

    [Test]
    [HangLimit(240)]
    public void AFailureAtEveryHookPoint_ThroughTheFacade_LeavesNothing_AndKeepsTheTypeOfTheException()
    {
        foreach (int threads in new[] { 1, 3 })
        {
            foreach (string point in SesaHooks.All)
            {
                using var c = new ResumeCase(s_text);
                var counters = new IoCounters();
                Exception? e = BuilderSupport.Run(() => Build(c, BuilderSupport.Quick(o => o with { Threads = threads }), Tiny(threads, threads, name => { if (name == point) throw new InjectedFailureException(point); }, counters)));
                Assert.That(e, Is.InstanceOf<InjectedFailureException>(), $"{point}, {threads} threads: {BuilderSupport.Describe(e)}");
                BuilderSupport.AssertNothingLeft($"hook {point}, {threads} threads", c, scratchDirectory: _scratchDirectory);
                Assert.That(counters.ScratchLiveBytes, Is.Zero, $"{point}: scratch bytes are still on the account");
            }
        }
    }

    [Test]
    [HangLimit(240)]
    public void AFailureInsideAStage_ThroughTheFacade_LeavesNothing_AtEveryTracePoint()
    {
        using var probe = new ResumeCase(s_text);
        var names = new List<string>();
        SesaBuilder.Build(probe.Input, probe.Target, SesaRun.Tiny(3, 2) with { SaTrace = names.Add, LcpTrace = names.Add });
        foreach (string point in names.Distinct())
        {
            foreach (bool inLcp in new[] { false, true })
            {
                using var c = new ResumeCase(s_text);
                Action<string> hook = name => { if (name == point) throw new InjectedFailureException(point); };
                Exception? e = BuilderSupport.Run(() => Build(c, BuilderSupport.Quick(), o => Tiny(3, 2)(o) with { SaTrace = inLcp ? null : hook, LcpTrace = inLcp ? hook : null }));
                if (e is null) continue; // the point belongs to the other stage
                Assert.That(e, Is.InstanceOf<InjectedFailureException>(), $"{point}: {BuilderSupport.Describe(e)}");
                BuilderSupport.AssertNothingLeft($"trace {point}", c, scratchDirectory: _scratchDirectory);
            }
        }
    }

    [Test]
    public void AnExistingTarget_ThroughTheFacade_StaysUntouchedByAFailedBuild_AndIsReplacedByASuccessfulOne()
    {
        using var c = new ResumeCase(s_text);
        File.WriteAllText(c.Target, "OLD CONTENT");
        Assert.Throws<InjectedFailureException>(() => Build(c, BuilderSupport.Quick(), Tiny(2, 2, name => { if (name == SesaHooks.PsiBuilt) throw new InjectedFailureException(name); })));
        Assert.That(File.ReadAllText(c.Target), Is.EqualTo("OLD CONTENT"));
        BuilderSupport.AssertNothingLeft("old target", c, targetMayExist: true, scratchDirectory: _scratchDirectory);
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick());
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        BuilderSupport.AssertNothingLeft("replaced", c, targetMayExist: true, scratchDirectory: _scratchDirectory);
    }

    // ------------------------------------------------------------------ resume after a kill at every hook point

    [Test]
    [HangLimit(280)]
    public void ResumeAfterAFailureAtEveryHookPoint_ThroughTheFacade_GivesTheContainerOfAnUninterruptedBuild()
    {
        foreach (string point in SesaHooks.All)
        {
            using var c = new ResumeCase(s_text);
            using var twin = new ResumeCase(s_text);
            string? twinScratch = inAScratchDirectory ? Directory.CreateTempSubdirectory("esa-families-twin-").FullName : null;
            try
            {
                Assert.Throws<InjectedFailureException>(() => Build(c, BuilderSupport.Quick(o => o with { Resume = true }), Tiny(3, 2, name => { if (name == point) throw new InjectedFailureException(point); })), point);
                Assert.That(File.Exists(c.Lock), Is.False, $"{point}: the lock is gone");
                Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(twin.Input, twin.Target, SesaRun.Tiny(3, 2) with { Resume = true, WorkDirectory = twinScratch, Hook = name => { if (name == point) throw new InjectedFailureException(point); } }));
                Assert.That(BuilderSupport.Names(c.OutDir), Is.EqualTo(BuilderSupport.Names(twin.OutDir)), $"{point}: the facade keeps what the internal builder keeps");
                if (twinScratch is not null) Assert.That(BuilderSupport.Names(_scratchDirectory!), Is.EqualTo(BuilderSupport.Names(twinScratch)), $"{point}: and in the scratch directory too");
                EsaBuildResult r = Build(c, BuilderSupport.Quick(o => o with { Resume = true }), Tiny(3, 2));
                SesaBuildResult direct = SesaBuilder.Build(twin.Input, twin.Target, SesaRun.Tiny(3, 2) with { Resume = true, WorkDirectory = twinScratch });
                Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)), $"{point}: the resumed container");
                Assert.That(r.ResumedStages, Is.EqualTo(direct.Resume!.Skipped), $"{point}: the same stages were found done");
                Assert.That(r.Resumed, Is.EqualTo(direct.Resume.Accepted), point);
                BuilderSupport.AssertNothingLeft($"{point} resumed", c, targetMayExist: true, scratchDirectory: _scratchDirectory);
            }
            finally
            {
                if (twinScratch is not null) Directory.Delete(twinScratch, true);
            }
        }
    }

    [TestCase("lcp-child-built")]
    [TestCase("bwt-built")]
    public void AStateOfAnotherInput_IsNotTrusted_ThroughTheFacade(string point)
    {
        using var c = new ResumeCase(s_text);
        Assert.Throws<InjectedFailureException>(() => Build(c, BuilderSupport.Quick(o => o with { Resume = true }), Tiny(3, 2, name => { if (name == point) throw new InjectedFailureException(point); })));
        string other = s_text[..2000] + "G" + s_text[2001..];
        File.WriteAllBytes(c.Input, Encoding.Latin1.GetBytes(other));
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, Scratched(BuilderSupport.Quick(o => o with { Resume = true })));
        Assert.That(r.Resumed, Is.False, "nothing of a build of another text is used");
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(other)));
    }

    // ------------------------------------------------------------------ the stream spool, the FASTA input, the scratch directory and its ledger

    [TestCase("stream")]
    [TestCase("fasta")]
    [HangLimit(240)]
    public void TheSpoolAndTheScratchOfTheInput_ThroughTheFacade_AreGoneAfterASuccess_AndAfterAFailureAtEveryHookPoint(string kind)
    {
        using var c = new ResumeCase(s_text);
        string work = Directory.CreateTempSubdirectory("esa-work-").FullName;
        try
        {
            string fa = Path.Combine(c.OutDir, "..", "in-" + Guid.NewGuid().ToString("N") + ".fa");
            File.WriteAllText(fa, ">a\n" + s_text[..700] + "\n>b\n" + s_text[700..] + "\n");
            try
            {
                IIndexInput Make() => kind == "stream" ? IIndexInput.FromStream(new MemoryStream(Encoding.Latin1.GetBytes(">a\n" + s_text[..700] + "\n>b\n" + s_text[700..] + "\n")), new FastaOptions()) : IIndexInput.FromFasta(fa);
                var during = new List<string>();
                var counters = new IoCounters();
                Build(c, BuilderSupport.Quick(o => o with { ScratchDirectory = work }), Tiny(2, 2, name =>
                {
                    if (name == SesaHooks.Scanned) during.AddRange(Directory.GetFileSystemEntries(work, "*", SearchOption.AllDirectories).Select(p => Path.GetRelativePath(work, p)));
                }, counters), Make());
                Assert.That(during, Is.Not.Empty, $"{kind}: the scratch directory is used while the input is scanned");
                Assert.That(Directory.GetFileSystemEntries(work), Is.Empty, $"{kind}: nothing is left in the scratch directory");
                Assert.That(counters.ScratchLiveBytes, Is.Zero);
                File.Delete(c.Target);
                foreach (string point in SesaHooks.All)
                {
                    var failCounters = new IoCounters();
                    Exception? e = BuilderSupport.Run(() => Build(c, BuilderSupport.Quick(o => o with { ScratchDirectory = work }), Tiny(2, 2, name => { if (name == point) throw new InjectedFailureException(point); }, failCounters), Make()));
                    Assert.That(e, Is.InstanceOf<InjectedFailureException>(), $"{kind}, {point}: {BuilderSupport.Describe(e)}");
                    BuilderSupport.AssertNothingLeft($"{kind} {point}", c, scratchDirectory: work);
                    Assert.That(failCounters.ScratchLiveBytes, Is.Zero, $"{kind}, {point}: the ledger");
                }
            }
            finally
            {
                File.Delete(fa);
            }
        }
        finally
        {
            Directory.Delete(work, true);
        }
    }

    [Test]
    public void AFastaInputThatBreaksTheGrammar_ThroughTheFacade_IsAnInvalidDataException_AndLeavesNothing()
    {
        using var c = new ResumeCase(s_text);
        string fa = Path.Combine(c.OutDir, "..", "bad-" + Guid.NewGuid().ToString("N") + ".fa");
        try
        {
            File.WriteAllText(fa, ">a\nACGT\n;a comment is refused\nACGT\n");
            Assert.Throws<InvalidDataException>(() => EsaIndexBuilder.Build(IIndexInput.FromFasta(fa), c.Target, BuilderSupport.Quick()));
            BuilderSupport.AssertNothingLeft("grammar error", c, scratchDirectory: _scratchDirectory);
        }
        finally
        {
            File.Delete(fa);
        }
    }

    [Test]
    public void EveryOptionOfTheFacade_ReachesTheInternalOptions_ThroughTheMapping_AndTheDefaultsAreTheDefaultsOfTheBuilder()
    {
        long start = System.Diagnostics.Stopwatch.GetTimestamp();
        var options = new EsaBuildOptions { Threads = 3, Resume = false, Fsync = false, ScratchDirectory = "/some/scratch", IncludePsi = false, IncludeRmq = true, ChildCodec = EsaChildCodec.Packed };
        SesaBuildOptions seen = EsaIndexBuilder.ToInternal(options, null, start, CancellationToken.None);
        Assert.That((seen.Threads, seen.Resume, seen.Fsync, seen.WorkDirectory, seen.IncludePsi, seen.IncludeRmq, seen.ChildCodec), Is.EqualTo((3, false, false, "/some/scratch", false, true, (ChildCodec?)ChildCodec.Packed)));
        SesaBuildOptions again = EsaIndexBuilder.ToInternal(new EsaBuildOptions { Resume = true, ChildCodec = EsaChildCodec.Tagged }, null, start, CancellationToken.None);
        Assert.That((again.Threads, again.Resume, again.Fsync, again.WorkDirectory, again.IncludePsi, again.IncludeRmq, again.ChildCodec), Is.EqualTo((4, true, true, (string?)null, true, false, (ChildCodec?)ChildCodec.Tagged)), "the defaults of the options, and the other values");
        // one value at a time: a mapping that swapped two of the flags, or dropped one, shows
        Assert.That(EsaIndexBuilder.ToInternal(new EsaBuildOptions { Threads = 9 }, null, start, CancellationToken.None).Threads, Is.EqualTo(9));
        Assert.That(EsaIndexBuilder.ToInternal(new EsaBuildOptions { Resume = true }, null, start, CancellationToken.None), Has.Property(nameof(SesaBuildOptions.Resume)).True.And.Property(nameof(SesaBuildOptions.IncludeRmq)).False);
        Assert.That(EsaIndexBuilder.ToInternal(new EsaBuildOptions { Fsync = false }, null, start, CancellationToken.None).Fsync, Is.False);
        Assert.That(EsaIndexBuilder.ToInternal(new EsaBuildOptions { IncludePsi = false }, null, start, CancellationToken.None), Has.Property(nameof(SesaBuildOptions.IncludePsi)).False.And.Property(nameof(SesaBuildOptions.IncludeRmq)).False);
        Assert.That(EsaIndexBuilder.ToInternal(new EsaBuildOptions { IncludeRmq = true }, null, start, CancellationToken.None), Has.Property(nameof(SesaBuildOptions.IncludeRmq)).True.And.Property(nameof(SesaBuildOptions.IncludePsi)).True);
        Assert.That(EsaIndexBuilder.ToInternal(new EsaBuildOptions { ChildCodec = EsaChildCodec.Tagged }, null, start, CancellationToken.None).ChildCodec, Is.EqualTo(ChildCodec.Tagged));
        Assert.That(EsaIndexBuilder.ToInternal(new EsaBuildOptions { ChildCodec = EsaChildCodec.Packed }, null, start, CancellationToken.None).ChildCodec, Is.EqualTo(ChildCodec.Packed));
        Assert.That(EsaIndexBuilder.ToInternal(new EsaBuildOptions(), null, start, CancellationToken.None).ChildCodec, Is.Null, "no codec asked for: the builder chooses by the length");
        // and end to end: the options that change what the container holds reach the build (the container of the public call at the default tunings)
        using var c = new ResumeCase(s_text);
        string work = Directory.CreateTempSubdirectory("esa-work-").FullName;
        try
        {
            EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromMemory(Encoding.Latin1.GetBytes(s_text)), c.Target, new EsaBuildOptions { Threads = 3, Fsync = false, ScratchDirectory = work, IncludePsi = false, IncludeRmq = true, ChildCodec = EsaChildCodec.Packed });
            Assert.That((r.IncludesPsi, r.IncludesRmq), Is.EqualTo((false, true)));
            Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text, psi: false, rmq: true, ChildCodec.Packed)), "the container has what the options asked for, built as the internal builder builds it");
        }
        finally
        {
            Directory.Delete(work, true);
        }
    }
}
