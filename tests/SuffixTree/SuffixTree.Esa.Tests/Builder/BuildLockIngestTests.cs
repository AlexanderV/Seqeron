using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// R02, second round (work package S2.12): a build that is refused by a lock touches NOTHING of the build that holds it, and that includes the files of its ingest (the spool of a stream, the record table of a FASTA file, in <c>&lt;target&gt;.tmp.in</c> or in
/// <c>&lt;scratch&gt;/&lt;name&gt;.tmp.in</c>). The first round tested the refusal with the first build held at the report <c>(Checksums, 0)</c>, when the ingest is already released; here the first build is held INSIDE pass 1 of PH0 (a stream that blocks, the progress of the
/// pass) and between the two passes, when the spool and the table are on the disk, and the whole tree is compared before and after the refused call. The rule: no cleanup deletes a path before the lock that guards the path is held, and none after it is released (the order of
/// the ingest and the two locks is pinned with an input that records where it is made and where it is disposed).
/// </summary>
[TestFixture]
public sealed class BuildLockIngestTests
{
    private static readonly string s_text = BuilderSupport.Text;

    private static byte[] Latin1(string s) => Encoding.Latin1.GetBytes(s);

    /// <summary>A point of the first build at which it waits for the test (inside a pass, or between them).</summary>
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

    /// <summary>A stream that holds the build that reads it at its Nth read.</summary>
    private sealed class BlockingStream(byte[] bytes, int blockAtRead, Hold hold) : MemoryStream(bytes)
    {
        private int _reads;

        public override int Read(byte[] buffer, int offset, int count)
        {
            if (Interlocked.Increment(ref _reads) == blockAtRead) hold.Wait();
            return base.Read(buffer, offset, Math.Min(count, 64));
        }

        public override int Read(Span<byte> buffer)
        {
            if (Interlocked.Increment(ref _reads) == blockAtRead) hold.Wait();
            return base.Read(buffer[..Math.Min(buffer.Length, 64)]);
        }
    }

    /// <summary>Every file and directory under the roots, with its length: what the refused call may not change.</summary>
    private static string Tree(params string[] roots) => string.Join("--\n", roots.Select(r => r + "\n" + BuilderSupport.Snapshot(r)));

    /// <summary>The refused call: the exception, what it names, and the trees unchanged (nothing is left of the refused build either: its own lock and its own files are gone, the other build's are as they were).</summary>
    private static void AssertRefusedAndNothingTouched(string[] roots, Func<EsaBuildResult> refused, params string[] mustName)
    {
        string before = Tree(roots);
        IOException? e = Assert.Throws<IOException>(() => refused());
        foreach (string name in mustName) Assert.That(e!.Message, Does.Contain(name), "the refusal names the target and the lock, or the scratch directory");
        Assert.That(Tree(roots), Is.EqualTo(before), "the refused build created, deleted and wrote nothing: every file of the build that holds the lock, the spool and the scratch of its ingest included, is as it was");
    }

    private static string Fasta(string path)
    {
        File.WriteAllText(path, ">first\n" + s_text[..1000] + "\n>second record\n" + s_text[1000..] + "\n");
        return path;
    }

    /// <summary>The container of a solo build of the same input and options (the reference of the build that was held).</summary>
    private static byte[] Solo(IIndexInput input, EsaBuildOptions options)
    {
        using var dir = new TempDir();
        string target = dir.File("solo.sesa");
        EsaIndexBuilder.Build(input, target, options);
        return BuilderSupport.ReadAll(target);
    }

    // ------------------------------------------------------------------ (a) a stream, held inside pass 1

    [TestCase(1)]
    [TestCase(3)]
    [HangLimit(150)]
    public void ARefusedBuild_LeavesTheSpoolOfTheStreamThatHoldsTheLock_Alone_AndTheFirstCompletesWithTheReferenceContainer(int blockAtRead)
    {
        using var c = new ResumeCase(s_text);
        using var scratchDir = new TempDir();
        string scratch = scratchDir.Sub("scratch");
        using var hold = new Hold();
        Func<SesaBuildOptions, SesaBuildOptions> tune = o => o with { TextBlockSymbols = 64 };
        EsaBuildOptions options = BuilderSupport.Quick(o => o with { ScratchDirectory = scratch });
        Directory.CreateDirectory(scratch);
        Task<EsaBuildResult> first = Task.Run(() => MappedBuild.Run(IIndexInput.FromStream(new BlockingStream(Latin1(s_text), blockAtRead, hold)), c.Target, options, null, CancellationToken.None, tune));
        try
        {
            hold.AwaitReached();
            string spool = Path.Combine(scratch, "x.sesa.tmp.in", "spool.bin");
            Assert.That(File.Exists(spool), Is.True, "the first build is inside pass 1: its spool is on the disk");
            // S2.12c: the lock that guards the whole scratch of the target (the ingest and the phases) is called after the scratch: `<name>.tmp.scratch.lock` (it was `<name>.tmp.in.lock` since S2.12, a name that told a person who read the directory that it guarded the ingest only)
            Assert.That(File.Exists(Path.Combine(scratch, "x.sesa.tmp.scratch.lock")), Is.True, "and the lock of its scratch directory");
            AssertRefusedAndNothingTouched([scratch, c.OutDir], () => EsaIndexBuilder.Build(IIndexInput.FromStream(new MemoryStream(Latin1(s_text))), c.Target, options), c.Target, c.Lock);
            Assert.That(File.Exists(spool), Is.True, "the spool of the build that holds the lock is still there");
        }
        finally
        {
            hold.Let();
        }
        EsaBuildResult r = first.GetAwaiter().GetResult();
        Assert.That(r.TextLength, Is.EqualTo(s_text.Length));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)), "the first build completed, and its container is the reference");
        BuilderSupport.AssertNothingLeft("after both", c, targetMayExist: true, scratchDirectory: scratch);
    }

    // ------------------------------------------------------------------ (b) a FASTA file with a record table, held between the passes and inside pass 1, with and without a scratch directory

    [TestCase("between the passes", false)]
    [TestCase("between the passes", true)]
    [TestCase("inside pass 1", false)]
    [TestCase("inside pass 1", true)]
    [HangLimit(150)]
    public void ARefusedBuild_LeavesTheRecordTableOfTheFastaThatHoldsTheLock_Alone_AndTheFirstCompletesWithTheReferenceContainerIncludingDocmap(string at, bool withScratch)
    {
        using var c = new ResumeCase(s_text);
        using var scratchDir = new TempDir();
        string fa = Fasta(Path.Combine(c.OutDir, "..", "in-" + Guid.NewGuid().ToString("N") + ".fa"));
        string? scratch = withScratch ? scratchDir.Sub("scratch") : null;
        if (scratch is not null) Directory.CreateDirectory(scratch);
        EsaBuildOptions options = BuilderSupport.Quick(o => o with { ScratchDirectory = scratch });
        byte[] reference = Solo(IIndexInput.FromFasta(fa), BuilderSupport.Quick());
        using var hold = new Hold();
        int blocks = 0;
        Func<SesaBuildOptions, SesaBuildOptions> tune = o => o with
        {
            TextBlockSymbols = 64,
            BetweenPasses = at == "between the passes" ? hold.Wait : null,
            Progress = at == "inside pass 1" ? (phase, fraction) => { if (phase == EsaBuildPhase.Scan && fraction > 0 && fraction < 1 && Interlocked.Increment(ref blocks) == 3) hold.Wait(); } : null,
        };
        string ingest = Path.Combine(scratch ?? c.OutDir, "x.sesa.tmp.in");
        string[] roots = scratch is null ? [c.OutDir] : [scratch, c.OutDir];
        Task<EsaBuildResult> first = Task.Run(() => MappedBuild.Run(IIndexInput.FromFasta(fa), c.Target, options, null, CancellationToken.None, tune));
        try
        {
            hold.AwaitReached();
            Assert.That(Directory.Exists(ingest), Is.True, "the first build holds the record table of its FASTA file on the disk");
            string[] files = Directory.GetFiles(ingest).Select(Path.GetFileName).Order(StringComparer.Ordinal).ToArray()!;
            AssertRefusedAndNothingTouched(roots, () => EsaIndexBuilder.Build(IIndexInput.FromFasta(fa), c.Target, options), c.Target, c.Lock);
            Assert.That(Directory.GetFiles(ingest).Select(Path.GetFileName).Order(StringComparer.Ordinal), Is.EqualTo(files), "the files of the record table of the build that holds the lock are all there");
        }
        finally
        {
            hold.Let();
        }
        EsaBuildResult r = first.GetAwaiter().GetResult();
        Assert.That(r.RecordCount, Is.EqualTo(2));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(reference), "the container of the first build is the reference, the DOCMAP section included");
        BuilderSupport.AssertNothingLeft("after both", c, targetMayExist: true, scratchDirectory: scratch);
        File.Delete(fa);
    }

    // ------------------------------------------------------------------ (c) two targets of one file name in two directories that share a scratch directory

    [TestCase(false)]
    [TestCase(true)]
    [HangLimit(150)]
    public void ARefusedBuild_OfATargetThatSharesTheScratchDirectory_LeavesTheSpoolOfTheFirst_Alone_AndNamesTheScratchDirectory(bool secondIsAStream)
    {
        using var dir = new TempDir();
        string a = dir.Sub("a"), b = dir.Sub("b"), scratch = dir.Sub("scratch");
        Directory.CreateDirectory(a);
        Directory.CreateDirectory(b);
        Directory.CreateDirectory(scratch);
        string fa = Fasta(dir.File("in.fa"));
        string targetA = Path.Combine(a, "x.sesa"), targetB = Path.Combine(b, "x.sesa");
        EsaBuildOptions options = BuilderSupport.Quick(o => o with { ScratchDirectory = scratch });
        using var hold = new Hold();
        Func<SesaBuildOptions, SesaBuildOptions> tune = o => o with { TextBlockSymbols = 64 };
        Task<EsaBuildResult> first = Task.Run(() => MappedBuild.Run(IIndexInput.FromStream(new BlockingStream(Latin1(s_text), 2, hold)), targetA, options, null, CancellationToken.None, tune));
        try
        {
            hold.AwaitReached();
            string spool = Path.Combine(scratch, "x.sesa.tmp.in", "spool.bin");
            Assert.That(File.Exists(spool), Is.True);
            IIndexInput second = secondIsAStream ? IIndexInput.FromStream(new MemoryStream(Latin1(s_text))) : IIndexInput.FromFasta(fa);
            AssertRefusedAndNothingTouched([a, b, scratch], () => EsaIndexBuilder.Build(second, targetB, options), "the scratch directory " + scratch);
            Assert.That(File.Exists(spool), Is.True, "the spool of the first build is still there");
        }
        finally
        {
            hold.Let();
        }
        first.GetAwaiter().GetResult();
        Assert.That(BuilderSupport.ReadAll(targetA), Is.EqualTo(BuilderSupport.Reference(s_text)), "the first build completed with the reference container");
        Assert.That(Directory.GetFileSystemEntries(scratch), Is.Empty, "nothing is left in the scratch directory");
        Assert.That(File.Exists(targetB), Is.False);
    }

    // ------------------------------------------------------------------ (d) the order: the ingest is made and removed inside both locks

    /// <summary>An input whose source records where the build makes it and where it disposes of it: whether the lock of the target and the lock of the ingest directory are held at that moment.</summary>
    private sealed class OrderSpyInput(string path, string targetLock, string? ingestLock, List<string> events) : IndexInputBase
    {
        public override string Description => "a spy over a text file";

        private string Locks() => $"target lock {(File.Exists(targetLock) ? "held" : "NOT there")}, ingest lock {(ingestLock is null ? "none" : File.Exists(ingestLock) ? "held" : "NOT there")}";

        private void Note(string what) => events.Add(what + ": " + Locks());

        internal override PackedSource Open(IngestContext context)
        {
            Note("opened");
            return new Source(this, new TextFileSource(path));
        }

        private sealed class Source(OrderSpyInput owner, TextFileSource inner) : PackedSource
        {
            internal override PackedTextInfo Scan(PackedTextWriterOptions options) => inner.Scan(options);

            internal override void Pack(PackedTextInfo info, MappedWindowWriter target, PackedTextWriterOptions options) => inner.Pack(info, target, options);

            protected override void Dispose(bool disposing)
            {
                if (disposing) owner.Note("disposed");
                base.Dispose(disposing);
            }
        }
    }

    [TestCase(false, "success")]
    [TestCase(true, "success")]
    [TestCase(true, SesaHooks.Created)]
    [TestCase(false, SesaHooks.SaBuilt)]
    [HangLimit(60)]
    public void TheIngest_IsMade_AndDisposedOf_WhileBothLocksAreHeld_OnEveryExit(bool withScratch, string endsAt)
    {
        using var c = new ResumeCase(s_text);
        using var scratchDir = new TempDir();
        string? scratch = withScratch ? scratchDir.Sub("scratch") : null;
        if (scratch is not null) Directory.CreateDirectory(scratch);
        var events = new List<string>();
        var spy = new OrderSpyInput(c.Input, c.Lock, scratch is null ? null : Path.Combine(scratch, "x.sesa.tmp.scratch.lock"), events); // S2.12c: the lock of the scratch directory was called x.sesa.tmp.in.lock
        SesaBuildOptions options = SesaRun.Tiny(2, 2) with { WorkDirectory = scratch, Hook = name => { if (name == endsAt) throw new InjectedFailureException(name); } };
        Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(spy, c.Target, options));
        Assert.That(e is null, Is.EqualTo(endsAt == "success"), BuilderSupport.Describe(e));
        string held = scratch is null ? "opened: target lock held, ingest lock none" : "opened: target lock held, ingest lock held";
        Assert.That(events, Is.EqualTo(new[] { held, held.Replace("opened", "disposed") }), "the ingest is made after the locks are taken and disposed of before they are given up");
    }

    [Test]
    [HangLimit(60)]
    public void ABuildThatTheLockRefuses_NeverMakesItsIngest()
    {
        using var c = new ResumeCase(s_text);
        var events = new List<string>();
        using SesaBuildLock held = SesaBuildLock.Acquire(c.Lock, c.Target);
        var spy = new OrderSpyInput(c.Input, c.Lock, null, events);
        Assert.Throws<IOException>(() => SesaBuilder.Build(spy, c.Target, SesaRun.Tiny(2, 2)));
        Assert.That(events, Is.Empty, "the input was not made, so nothing that it would clean up could be cleaned up");
    }

    [Test]
    [HangLimit(60)]
    public void WhatTheInputNeeds_IsAskedBeforeTheLockIsTried_AStreamWithoutAScratchDirectory_AndAStreamWithResume_AreArgumentExceptions_EvenWhenAnotherBuildHoldsTheLock()
    {
        using var c = new ResumeCase(s_text);
        using var scratchDir = new TempDir();
        using SesaBuildLock held = SesaBuildLock.Acquire(c.Lock, c.Target);
        string before = Tree(c.OutDir);
        Assert.Throws<ArgumentException>(() => SesaBuilder.Build(IIndexInput.FromStream(new MemoryStream(Latin1(s_text))), c.Target, SesaRun.Tiny(2, 2)), "a stream without a scratch directory");
        ArgumentException? e = Assert.Throws<ArgumentException>(() => SesaBuilder.Build(IIndexInput.FromStream(new MemoryStream(Latin1(s_text))), c.Target, SesaRun.Tiny(2, 2) with { WorkDirectory = scratchDir.Path, Resume = true }), "a stream with Resume");
        Assert.That(e!.ParamName, Is.EqualTo("options"));
        Assert.That(Tree(c.OutDir), Is.EqualTo(before), "refused before the lock was tried: the holder's lock file is all that there is");
    }

    [Test]
    [HangLimit(60)]
    public void AStreamInputThatIsOpenedWithoutAScratchDirectory_IsRefusedByTheInputItself()
    {
        var context = new IngestContext("unused", HasWorkDirectory: false, Counters: null);
        Assert.Throws<ArgumentException>(() => ((IndexInputBase)IIndexInput.FromStream(new MemoryStream(Latin1(s_text)))).Open(context));
        Assert.That(((IndexInputBase)IIndexInput.FromStream(new MemoryStream(Latin1(s_text)))).Rereadable, Is.False);
        Assert.That(((IndexInputBase)IIndexInput.FromFasta("x.fa")).Rereadable, Is.True);
    }
}
