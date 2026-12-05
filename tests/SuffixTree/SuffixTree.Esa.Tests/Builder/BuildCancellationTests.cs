using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// Cancellation (work package S2.12, item 5): the token is checked at every phase boundary, at every block of PH0 (both passes and the spool) and inside the loops of PH1 to PH7; a cancelled build throws <see cref="OperationCanceledException"/> (of
/// the caller's token), leaves exactly the files that a failed build leaves (none; with Resume the temporary container, the scratch directory and the state), never publishes and never touches a complete container that is at the target; a token that
/// is cancelled before the call throws before anything is created.
/// </summary>
[TestFixture]
public sealed class BuildCancellationTests
{
    private static readonly string s_text = BuilderSupport.Text;

    private static string[] Left(ResumeCase c) => BuilderSupport.Names(c.OutDir);

    // ------------------------------------------------------------------ a token that is cancelled before the call

    [TestCase(false)]
    [TestCase(true)]
    public void ATokenCancelledBeforeTheCall_Throws_BeforeAnyFileIsCreated_AndBeforeAnyHookPoint(bool resume)
    {
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        bool hooked = false;
        string before = BuilderSupport.Snapshot(c.OutDir);
        OperationCanceledException? e = Assert.Throws<OperationCanceledException>(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Resume = resume, Cancellation = cts.Token, Hook = _ => hooked = true }));
        Assert.That(e!.CancellationToken, Is.EqualTo(cts.Token));
        Assert.That(hooked, Is.False, "no hook point was reached");
        Assert.That(BuilderSupport.Snapshot(c.OutDir), Is.EqualTo(before), "nothing was created");

        OperationCanceledException? facade = Assert.Throws<OperationCanceledException>(() => EsaBuilderForTests.Build(c, BuilderSupport.Quick(o => o with { Resume = resume }), cancellation: cts.Token, experiment: o => o with { Hook = _ => hooked = true }));
        Assert.That(facade!.CancellationToken, Is.EqualTo(cts.Token));
        Assert.That(hooked, Is.False);
        Assert.That(BuilderSupport.Snapshot(c.OutDir), Is.EqualTo(before));
        var reports = new RecordingProgress();
        Assert.Throws<OperationCanceledException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), reports, cts.Token));
        Assert.That(reports.Reports, Is.Empty, "no report was made");
        Assert.That(BuilderSupport.Snapshot(c.OutDir), Is.EqualTo(before));
    }

    // ------------------------------------------------------------------ at every hook point

    [Test]
    [HangLimit(280)]
    public void ACancelAtEveryHookPoint_IsAnOperationCanceledException_AndLeavesExactlyWhatAFailedBuildLeaves()
    {
        foreach (bool resume in new[] { false, true })
        {
            foreach (int threads in new[] { 1, 3 })
            {
                foreach (string point in SesaHooks.All)
                {
                    string label = $"{point}, resume {resume}, {threads} threads";
                    using var failed = new ResumeCase(s_text);
                    Exception? f = BuilderSupport.Run(() => SesaBuilder.Build(failed.Input, failed.Target, SesaRun.Tiny(threads, threads) with { Resume = resume, Hook = name => { if (name == point) throw new InjectedFailureException(point); } }));
                    Assert.That(f, Is.InstanceOf<InjectedFailureException>(), label);

                    using var cancelled = new ResumeCase(s_text);
                    using var cts = new CancellationTokenSource();
                    var counters = new IoCounters();
                    Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(cancelled.Input, cancelled.Target, SesaRun.Tiny(threads, threads) with { Resume = resume, Counters = counters, Cancellation = cts.Token, Hook = name => { if (name == point) cts.Cancel(); } }));
                    Assert.That(e, Is.InstanceOf<OperationCanceledException>(), $"{label}: {BuilderSupport.Describe(e)}");
                    Assert.That(((OperationCanceledException)e!).CancellationToken, Is.EqualTo(cts.Token), label);
                    Assert.That(File.Exists(cancelled.Target), Is.False, $"{label}: a target was published");
                    Assert.That(File.Exists(cancelled.Lock), Is.False, $"{label}: the lock is left");
                    Assert.That(Left(cancelled), Is.EqualTo(Left(failed)), $"{label}: the files of a cancelled build are the files of a failed build");
                    Assert.That(counters.ScratchLiveBytes, Is.Zero, $"{label}: scratch bytes are still on the account");
                    if (!resume) BuilderSupport.AssertNothingLeft(label, cancelled);

                    if (resume)
                    {
                        // the cancelled build is resumed: the container of an uninterrupted build
                        SesaBuilder.Build(cancelled.Input, cancelled.Target, SesaRun.Tiny(threads, threads) with { Resume = true });
                        Assert.That(BuilderSupport.ReadAll(cancelled.Target), Is.EqualTo(BuilderSupport.Reference(s_text)), $"{label}: resumed after the cancel");
                        BuilderSupport.AssertNothingLeft($"{label} resumed", cancelled, targetMayExist: true);
                    }
                }
            }
        }
    }

    [Test]
    [HangLimit(280)]
    public void AnExistingCompleteContainer_IsIntactByteForByte_AfterACancelledAndAfterAFailedRebuild_AtEveryHookPoint()
    {
        byte[] old = BuilderSupport.Reference("mississippi" + BuilderSupport.Text);
        foreach (bool resume in new[] { false, true })
        {
            using var c = new ResumeCase(s_text);
            File.WriteAllBytes(c.Target, old);
            foreach (string point in SesaHooks.All)
            {
                using var cts = new CancellationTokenSource();
                Exception? cancelled = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Resume = resume, Cancellation = cts.Token, Hook = name => { if (name == point) cts.Cancel(); } }));
                Assert.That(cancelled, Is.InstanceOf<OperationCanceledException>(), $"{point}: {BuilderSupport.Describe(cancelled)}");
                Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(old), $"{point}, resume {resume}: the container at the target was touched by a cancelled rebuild");
                Exception? failed = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Resume = resume, Hook = name => { if (name == point) throw new InjectedFailureException(point); } }));
                Assert.That(failed, Is.InstanceOf<InjectedFailureException>(), point);
                Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(old), $"{point}, resume {resume}: the container at the target was touched by a failed rebuild");
            }
            // the same build that is not interrupted replaces it
            SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Resume = resume });
            Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
            BuilderSupport.AssertNothingLeft("replaced", c, targetMayExist: true);
        }
    }

    // ------------------------------------------------------------------ inside the phases

    [Test]
    [HangLimit(280)]
    public void ACancelAtEveryTracePointOfPh1ToPh5_IsAnOperationCanceledException_AndLeavesNothing()
    {
        using var c = new ResumeCase(s_text);
        var names = new List<string>();
        SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(3, 2) with { SaTrace = names.Add, LcpTrace = names.Add });
        File.Delete(c.Target);
        Assert.That(names.Distinct().Count(), Is.GreaterThanOrEqualTo(8), "the stages' trace points");
        foreach (string point in names.Distinct())
        {
            foreach (bool inLcp in new[] { false, true })
            {
                using var cts = new CancellationTokenSource();
                var counters = new IoCounters();
                Action<string> hook = name => { if (name == point) cts.Cancel(); };
                Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(3, 2) with { Counters = counters, Cancellation = cts.Token, SaTrace = inLcp ? null : hook, LcpTrace = inLcp ? hook : null }));
                if (!cts.IsCancellationRequested)
                {
                    Assert.That(e, Is.Null, "the point belongs to the other stage");
                    File.Delete(c.Target);
                    continue;
                }
                Assert.That(e, Is.InstanceOf<OperationCanceledException>(), $"{point}: {BuilderSupport.Describe(e)}");
                BuilderSupport.AssertNothingLeft($"trace {point}", c);
                Assert.That(counters.ScratchLiveBytes, Is.Zero, point);
            }
        }
    }

    [TestCase("text file")]
    [TestCase("fasta file")]
    [HangLimit(120)]
    public void ACancelInsideTheBlocksOfThePassesOfPh0_IsAnOperationCanceledException_AndLeavesNothing(string kind)
    {
        foreach (EsaBuildPhase pass in new[] { EsaBuildPhase.Scan, EsaBuildPhase.Pack })
        {
            foreach (bool afterFirstBlock in new[] { false, true })
            {
                using var c = new ResumeCase(s_text);
                string fasta = Path.Combine(c.OutDir, "..", "in-" + Guid.NewGuid().ToString("N") + ".fa");
                IIndexInput input;
                if (kind == "text file")
                {
                    input = IIndexInput.FromTextFile(c.Input);
                }
                else
                {
                    File.WriteAllText(fasta, ">a\n" + string.Join('\n', Enumerable.Range(0, s_text.Length / 60 + 1).Select(i => s_text.Substring(i * 60, Math.Min(60, s_text.Length - (i * 60))))) + "\n");
                    input = IIndexInput.FromFasta(fasta, new FastaOptions { RecordTable = false });
                }
                try
                {
                    using var cts = new CancellationTokenSource();
                    int reports = 0;
                    int threshold = afterFirstBlock ? 3 : 0;
                    SesaBuildOptions options = SesaRun.Tiny(2, 2) with
                    {
                        TextBlockSymbols = 8,
                        Cancellation = cts.Token,
                        Progress = (phase, fraction) =>
                        {
                            if (phase != pass || fraction is not (> 0 and < 1)) return;
                            if (++reports > threshold) cts.Cancel();
                        },
                    };
                    Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(input, c.Target, options));
                    Assert.That(reports, Is.GreaterThan(threshold), $"{kind}, {pass}: the pass reported inside itself (a report per block) and the request was made");
                    Assert.That(reports, Is.EqualTo(threshold + 1), $"{kind}, {pass}: the pass stopped at the next block, it did not read on to its end");
                    Assert.That(e, Is.InstanceOf<OperationCanceledException>(), $"{kind}, {pass}: {BuilderSupport.Describe(e)}");
                    BuilderSupport.AssertNothingLeft($"{kind} {pass}", c);
                }
                finally
                {
                    File.Delete(fasta);
                }
            }
        }
    }

    [Test]
    [HangLimit(120)]
    public void ACancelWhileAStreamIsSpooled_OrAfterItIsPacked_RemovesTheSpoolAndTheScratch()
    {
        foreach (int cancelAtRead in new[] { 1, 3, 100, -1 })
        {
            using var c = new ResumeCase(s_text);
            string work = Directory.CreateTempSubdirectory("esa-work-").FullName;
            try
            {
                using var cts = new CancellationTokenSource();
                int reads = 0;
                var stream = new CancellingStream(Encoding.Latin1.GetBytes(">r1\n" + s_text + "\n"), () => { if (++reads == cancelAtRead) cts.Cancel(); });
                var counters = new IoCounters();
                SesaBuildOptions options = SesaRun.Tiny(2, 2) with { TextBlockSymbols = 8, WorkDirectory = work, Counters = counters, Cancellation = cts.Token };
                Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(IIndexInput.FromStream(stream, new FastaOptions()), c.Target, options));
                if (cancelAtRead < 0)
                {
                    Assert.That(e, Is.Null, "no request was made");
                    File.Delete(c.Target);
                }
                else
                {
                    Assert.That(e, Is.InstanceOf<OperationCanceledException>(), $"read {cancelAtRead}: {BuilderSupport.Describe(e)}");
                    Assert.That(reads, Is.LessThanOrEqualTo(cancelAtRead + 3), $"read {cancelAtRead}: the spool stopped at the next block (it did not read the stream to its end)");
                    BuilderSupport.AssertNothingLeft($"read {cancelAtRead}", c, scratchDirectory: work);
                    Assert.That(counters.ScratchLiveBytes, Is.Zero, "the spool is off the account");
                }
            }
            finally
            {
                Directory.Delete(work, true);
            }
        }
    }

    [TestCase(EsaBuildPhase.SampleRanks)]
    [TestCase(EsaBuildPhase.SuffixArray)]
    [TestCase(EsaBuildPhase.LcpChild)]
    [TestCase(EsaBuildPhase.Bwt)]
    [TestCase(EsaBuildPhase.Psi)]
    [TestCase(EsaBuildPhase.Rmq)]
    [TestCase(EsaBuildPhase.Checksums)]
    [HangLimit(120)]
    public void ACancelRequestedAtTheBeginningOfAPhase_IsHonouredInThatPhase(EsaBuildPhase phase)
    {
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        var counters = new IoCounters();
        EsaBuildPhase lastBegun = EsaBuildPhase.Scan;
        var ended = new List<EsaBuildPhase>();
        var steps = new List<string>();
        SesaBuildOptions options = SesaRun.Tiny(2, 2) with
        {
            IncludeRmq = phase == EsaBuildPhase.Rmq,
            LcpTrace = steps.Add,
            Counters = counters,
            Cancellation = cts.Token,
            Progress = (p, fraction) =>
            {
                if (fraction == 0) lastBegun = p;
                if (fraction == 1) ended.Add(p);
                if (p == phase && fraction == 0) cts.Cancel();
            },
        };
        OperationCanceledException? e = Assert.Throws<OperationCanceledException>(() => SesaBuilder.Build(c.Input, c.Target, options));
        Assert.That(e!.CancellationToken, Is.EqualTo(cts.Token));
        Assert.That(lastBegun, Is.EqualTo(phase), "no later phase began after the request");
        Assert.That(ended, Does.Not.Contain(phase), "the request is honoured INSIDE the phase: the phase did not run to its end (a stage that does not look at the token would end, and only the next boundary would see the request)");
        if (phase == EsaBuildPhase.LcpChild) Assert.That(steps, Is.EqualTo(new[] { "b1" }), "PH4 looked at the token in its first step: the second step (B2) was never begun (the hook of the placement of the LCP, which lies between B2 and B3, is not what honoured the request)");
        BuilderSupport.AssertNothingLeft(phase.ToString(), c);
        Assert.That(counters.ScratchLiveBytes, Is.Zero);
    }

    [TestCase("naming")]
    [TestCase("leaf")]
    [TestCase("partition")]
    [TestCase("scan")]
    [HangLimit(120)]
    public void AfterARequestInPh1OrPh2Ph3_NoMoreThanOneTaskPerWorkerIsStarted(string point)
    {
        const int threads = 3;
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        int seen = 0, after = 0;
        Action<string> trace = name =>
        {
            if (name != point) return;
            if (cts.IsCancellationRequested) Interlocked.Increment(ref after);
            else if (Interlocked.Increment(ref seen) == 1) cts.Cancel();
        };
        Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(3, threads) with { Cancellation = cts.Token, SaTrace = trace }));
        Assert.That(cts.IsCancellationRequested, Is.True, $"the point {point} was reached");
        Assert.That(e, Is.InstanceOf<OperationCanceledException>(), BuilderSupport.Describe(e));
        Assert.That(after, Is.LessThanOrEqualTo(threads), $"{point}: after the request every worker finished the task it had and took no other ({after} more)");
        BuilderSupport.AssertNothingLeft(point, c);
    }

    // ------------------------------------------------------------------ the stages look at the token themselves

    [Test]
    public void EveryStageThatLoopsOverTheDataStopsAtACancelledToken_InsideItsOwnLoop()
    {
        using var dir = new TempDir();
        string input = SesaRun.WriteInput(dir, s_text);
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        CancellationToken token = cts.Token;
        Assert.Throws<OperationCanceledException>(() => PackedTextWriter.Scan(input, new PackedTextWriterOptions { BlockSymbols = 8, Cancellation = token }), "PH0 pass 1");
        PackedTextInfo info = PackedTextWriter.Scan(input, new PackedTextWriterOptions { BlockSymbols = 8 });
        using MappedOutputFile file = MappedOutputFile.Create(dir.File("t.bin"), info.TotalBytes);
        using MappedWindowWriter writer = file.CreateWriter(0, info.TotalBytes, 1 << 10, null);
        Assert.Throws<OperationCanceledException>(() => PackedTextWriter.Pack(input, info, writer, new PackedTextWriterOptions { BlockSymbols = 8, Cancellation = token }), "PH0 pass 2");

        // the later stages are cancelled through the container build: every phase has a point at which a request is honoured inside it (the test above: a request at the start of each phase)
        using var c = new ResumeCase(s_text);
        Assert.Throws<OperationCanceledException>(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Cancellation = token }));
        BuilderSupport.AssertNothingLeft("pre-cancelled", c);
    }

    [Test]
    public void ThePh4WrapperThatTheTestsAndTheBenchmarksUse_AlsoStopsAtTheToken_AndLeavesNothing()
    {
        using var dir = new TempDir();
        var c = LcpChildCase.Of(s_text);
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        string scratch = dir.Sub("scratch");
        LcpChildOptions options = LcpChildRun.Options(scratch, LcpChildRun.TinyTuning(3), sigma: c.Sigma) with { Cancellation = cts.Token };
        Assert.Throws<OperationCanceledException>(() => LcpChildRun.Run(dir, c, options));
        Assert.That(Directory.Exists(scratch), Is.False, "the scratch directory is removed");
        Assert.That(Directory.GetFileSystemEntries(dir.Sub("out")), Is.Empty, "no output is left");
    }

    // ------------------------------------------------------------------ a token source cancelled from another thread, at random moments

    [TestCase(false)]
    [TestCase(true)]
    [HangLimit(280)]
    public void ARequestFromAnotherThread_AtRandomMoments_IsACancelOrACompleteContainer_NeverAnythingElse_AndNeverResidue(bool resume)
    {
        string text = StringFamilies.RandomDna(3_000, 21) + new string('C', 400) + StringFamilies.RandomDna(2_000, 22);
        byte[] reference = BuilderSupport.Reference(text);
        double solo;
        using (var probe = new ResumeCase(text))
        {
            long t0 = System.Diagnostics.Stopwatch.GetTimestamp();
            SesaBuilder.Build(probe.Input, probe.Target, SesaRun.Tiny(5, 3) with { Resume = resume });
            solo = (System.Diagnostics.Stopwatch.GetTimestamp() - t0) / (double)System.Diagnostics.Stopwatch.Frequency;
        }
        var random = new SplitMix64(0xC0FFEE ^ (resume ? 1UL : 2UL));
        int cancelled = 0, completed = 0;
        for (int attempt = 0; attempt < 40; attempt++)
        {
            using var c = new ResumeCase(text);
            using var cts = new CancellationTokenSource();
            int delayMs = (int)(random.NextInt(1000) / 1000.0 * 1.15 * solo * 1000);
            var counters = new IoCounters();
            Task canceller = Task.Run(() =>
            {
                BuilderSupport.Pause(delayMs);
                cts.Cancel();
            });
            Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(5, 3) with { Resume = resume, Counters = counters, Cancellation = cts.Token }));
            canceller.Wait();
            if (e is null)
            {
                completed++;
                Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(reference), $"attempt {attempt}: a build that was not cancelled gives the container");
                BuilderSupport.AssertNothingLeft($"attempt {attempt} done", c, targetMayExist: true);
                continue;
            }
            cancelled++;
            Assert.That(e, Is.InstanceOf<OperationCanceledException>(), $"attempt {attempt} (cancel after {delayMs} ms of {solo * 1000:F0}): {BuilderSupport.Describe(e)}");
            Assert.That(File.Exists(c.Target) || File.Exists(c.Lock), Is.False, $"attempt {attempt}: published, or the lock is left");
            Assert.That(counters.ScratchLiveBytes, Is.Zero, $"attempt {attempt}");
            if (!resume) BuilderSupport.AssertNothingLeft($"attempt {attempt}", c);
            else
            {
                SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(5, 3) with { Resume = true });
                Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(reference), $"attempt {attempt}: resumed after a cancel at a random moment");
                BuilderSupport.AssertNothingLeft($"attempt {attempt} resumed", c, targetMayExist: true);
            }
        }
        Assert.That(cancelled, Is.GreaterThan(5), $"the requests did land inside the build ({cancelled} cancelled, {completed} completed)");
    }

    // ------------------------------------------------------------------ through the public builder

    [Test]
    [HangLimit(120)]
    public void ThroughThePublicBuilder_ACancelInTheCallback_IsAnOperationCanceledException_OfTheCallersToken_AndLeavesNothing()
    {
        foreach (EsaBuildPhase phase in Enum.GetValues<EsaBuildPhase>().Where(p => p != EsaBuildPhase.Rmq))
        {
            using var c = new ResumeCase(s_text);
            using var cts = new CancellationTokenSource();
            var progress = new RecordingProgress(r =>
            {
                if (r.Phase == phase && r.Fraction == 0) cts.Cancel();
            });
            OperationCanceledException? e = Assert.Throws<OperationCanceledException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), progress, cts.Token), phase.ToString());
            Assert.That(e!.CancellationToken, Is.EqualTo(cts.Token));
            BuilderSupport.AssertNothingLeft($"public builder, {phase}", c);
        }
    }

    [Test]
    public void ACancelAtTheVeryEnd_AfterTheLastReport_IsTooLate_AndTheBuildReturns()
    {
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        var progress = new RecordingProgress(r =>
        {
            if (r is { Phase: EsaBuildPhase.Seal, Fraction: 1 }) cts.Cancel();
        });
        // the last report is made just before the publication; a request made by it is honoured (nothing is published) or, if the build is already past its last check, ignored: it is never a half-published container
        Exception? e = BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), progress, cts.Token));
        if (e is null) Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        else Assert.That((e is OperationCanceledException, File.Exists(c.Target)), Is.EqualTo((true, false)), BuilderSupport.Describe(e));
        BuilderSupport.AssertNothingLeft("at the end", c, targetMayExist: e is null);
    }

    private sealed class CancellingStream(byte[] bytes, Action onRead) : MemoryStream(bytes)
    {
        public override int Read(byte[] buffer, int offset, int count)
        {
            onRead();
            return base.Read(buffer, offset, Math.Min(count, 7));
        }

        public override int Read(Span<byte> buffer)
        {
            onRead();
            return base.Read(buffer[..Math.Min(buffer.Length, 7)]);
        }
    }
}

/// <summary>The public builder called with the case of a test and the internal experiment knobs (the seam that the tests of the facade families use).</summary>
internal static class EsaBuilderForTests
{
    internal static EsaBuildResult Build(ResumeCase c, EsaBuildOptions? options = null, IProgress<EsaBuildProgress>? progress = null, CancellationToken cancellation = default, Func<SesaBuildOptions, SesaBuildOptions>? experiment = null)
        => EsaIndexBuilder.BuildWith(IIndexInput.FromTextFile(c.Input), c.Target, options, progress, experiment is null ? null : new EsaBuildSeam { Experiment = experiment }, cancellation);
}
