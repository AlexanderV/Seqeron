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

    /// <summary>What the build has read and written so far (the bytes and the calls, the mapped writes, the fsyncs): a request that is honoured where it is made leaves this unchanged until the exception.</summary>
    private static (long, long, long, long, long, long) Mark(IoCounters k) => (k.ReadBytes, k.WriteBytes, k.ReadCalls, k.WriteCalls, k.MappedWriteBytes, k.Flushes);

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
                    (long, long, long, long, long, long) mark = default;
                    Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(cancelled.Input, cancelled.Target, SesaRun.Tiny(threads, threads) with { Resume = resume, Counters = counters, Cancellation = cts.Token, Hook = name => { if (name == point) { mark = Mark(counters); cts.Cancel(); } } }));
                    Assert.That(e, Is.InstanceOf<OperationCanceledException>(), $"{label}: {BuilderSupport.Describe(e)}");
                    Assert.That(Mark(counters), Is.EqualTo(mark), $"{label}: nothing was read or written after the request (it is honoured at the hook point, not at the next phase)");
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
        foreach ((bool fasta, int cancelAtRead) in new[] { (true, 1), (true, 3), (true, 100), (true, -1), (false, 1), (false, 3), (false, 100), (false, -1) })
        {
            using var c = new ResumeCase(s_text);
            string work = Directory.CreateTempSubdirectory("esa-work-").FullName;
            try
            {
                using var cts = new CancellationTokenSource();
                int reads = 0;
                var stream = new CancellingStream(Encoding.Latin1.GetBytes(fasta ? ">r1\n" + s_text + "\n" : s_text), () => { if (++reads == cancelAtRead) cts.Cancel(); });
                var counters = new IoCounters();
                SesaBuildOptions options = SesaRun.Tiny(2, 2) with { TextBlockSymbols = 8, WorkDirectory = work, Counters = counters, Cancellation = cts.Token };
                Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(fasta ? IIndexInput.FromStream(stream, new FastaOptions()) : IIndexInput.FromStream(stream), c.Target, options));
                if (cancelAtRead < 0)
                {
                    Assert.That(e, Is.Null, "no request was made");
                    File.Delete(c.Target);
                }
                else
                {
                    Assert.That(e, Is.InstanceOf<OperationCanceledException>(), $"{(fasta ? "FASTA" : "plain")} stream, read {cancelAtRead}: {BuilderSupport.Describe(e)}");
                    Assert.That(reads, Is.LessThanOrEqualTo(cancelAtRead + 3), $"{(fasta ? "FASTA" : "plain")} stream, read {cancelAtRead}: the spool stopped at the next block (it did not read the stream to its end)");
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

    [TestCase(EsaBuildPhase.Scan)]
    [TestCase(EsaBuildPhase.Create)]
    [TestCase(EsaBuildPhase.Pack)]
    [TestCase(EsaBuildPhase.SampleRanks)]
    [TestCase(EsaBuildPhase.SuffixArray)]
    [TestCase(EsaBuildPhase.LcpChild)]
    [TestCase(EsaBuildPhase.Bwt)]
    [TestCase(EsaBuildPhase.Psi)]
    [TestCase(EsaBuildPhase.Rmq)]
    [TestCase(EsaBuildPhase.Checksums)]
    [HangLimit(120)]
    public void ACancelRequestedByTheReportOfTheEndOfAPhase_IsHonouredThere_NothingIsReadOrWrittenAfterIt_AndNoLaterPhaseBegins(EsaBuildPhase phase)
    {
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        var counters = new IoCounters();
        (long, long, long, long, long, long) mark = default;
        var begun = new List<EsaBuildPhase>();
        var points = new List<string>();
        SesaBuildOptions options = SesaRun.Tiny(2, 2) with
        {
            IncludeRmq = phase == EsaBuildPhase.Rmq,
            Counters = counters,
            Cancellation = cts.Token,
            Hook = points.Add,
            Progress = (p, fraction) =>
            {
                if (fraction == 0) begun.Add(p);
                if (p == phase && fraction == 1)
                {
                    mark = Mark(counters);
                    points.Clear();
                    cts.Cancel();
                }
            },
        };
        Assert.Throws<OperationCanceledException>(() => SesaBuilder.Build(c.Input, c.Target, options));
        Assert.That(begun[^1], Is.EqualTo(phase), "no later phase began");
        Assert.That(Mark(counters), Is.EqualTo(mark), "nothing was read or written after the request");
        Assert.That(points, Is.Empty, "no hook point was reached after the request");
        BuilderSupport.AssertNothingLeft(phase.ToString(), c);
    }

    /// <summary>
    /// The latency of a request, counted in operations and not in seconds: the request is made BY the Nth counted operation of the build (a read, a write, a flush, a window: <see cref="IoCounters.Tick"/>), so that it falls at an exact place of the work whatever the speed
    /// of the machine, and the operations that follow it are counted. After a request every worker finishes the task or the chunk it is in and takes no other: a few reads (the loops read a block, a chunk or a bucket at a time) and, for the phases that write what they compute, the
    /// writes of one chunk. A stage that does not look at the token in its loop goes on to the end of its phase: the figures are then of the size of the phase (hundreds and thousands).
    /// </summary>
    [TestCase(1, 0, 24, 150)]
    [TestCase(3, 0, 24, 150)]
    [TestCase(1, 60_000, 24, 1000)]
    [TestCase(1, -20_000, 24, 5000)]
    [HangLimit(900)]
    public void AfterARequestAtAnyOperationOfTheBuild_OnlyAFewMoreReadsAndWritesAreMade(int threads, int letters, int mostReads, int mostOperations)
    {
        // a negative number of letters: a text of that many letters whose PH4 has chunks of 8,000 positions that are read in blocks of two tuples, so that one chunk is thousands of blocks and a loop that does not look at the token between its blocks shows
        bool bigChunks = letters < 0;
        if (bigChunks) letters = -letters;
        string text = letters == 0 ? s_text : TestSupport.StringFamilies.RandomDna(letters, 31);
        SesaBuildOptions Options() => SesaRun.Tiny(3, threads) with { LcpTuning = bigChunks ? LcpChildRun.TinyTuning(3) with { LcpChunk = 8_000, LcpReadBytes = 16 } : LcpChildRun.TinyTuning(3) };
        long total;
        using (var dry = new ResumeCase(text))
        {
            long counted = 0;
            var counters = new IoCounters { Tick = () => Interlocked.Increment(ref counted) };
            SesaBuilder.Build(dry.Input, dry.Target, Options() with { Counters = counters });
            total = Interlocked.Read(ref counted);
        }
        int points = text.Length >= 40_000 ? 12 : 24;
        var worst = new List<string>();
        long mostSeenReads = 0, mostSeenOperations = 0;
        for (int i = 1; i <= points; i++)
        {
            long at = Math.Max(1, total * i / (points + 1));
            using var c = new ResumeCase(text);
            using var cts = new CancellationTokenSource();
            long ops = 0, after = 0, readsAtRequest = 0;
            string phase = "?", step = "?";
            IoCounters? self = null;
            var counters = self = new IoCounters
            {
                Tick = () =>
                {
                    long k = Interlocked.Increment(ref ops);
                    if (k == at)
                    {
                        readsAtRequest = self!.ReadCalls;
                        cts.Cancel();
                    }
                    else if (k > at)
                    {
                        Interlocked.Increment(ref after);
                    }
                },
            };
            Exception? e = BuilderSupport.Run(() => SesaBuilder.Build(c.Input, c.Target, Options() with { Counters = counters, Cancellation = cts.Token, Progress = (p, f) => phase = p.ToString(), LcpTrace = n => step = n, SaTrace = n => step = n }));
            Assert.That(e, Is.InstanceOf<OperationCanceledException>(), $"a request at operation {at} of {total}: {BuilderSupport.Describe(e)}");
            long readsAfter = counters.ReadCalls - readsAtRequest;
            mostSeenReads = Math.Max(mostSeenReads, readsAfter);
            mostSeenOperations = Math.Max(mostSeenOperations, after);
            if (readsAfter > mostReads || after > mostOperations) worst.Add($"at operation {at} of {total} (phase {phase}, step {step}): {readsAfter} more reads and {after} more operations");
        }
        TestContext.Progress.WriteLine($"threads {threads}, {text.Length} letters, {total} operations: the most that followed a request was {mostSeenReads} reads and {mostSeenOperations} operations");
        Assert.That(worst, Is.Empty, $"after a request at most {mostReads} reads and {mostOperations} operations ({threads} threads, {text.Length} letters, {points} requests)");
    }

    [TestCase("naming", 0)]
    [TestCase("leaf", 0)]
    [TestCase("partition", 0)]
    [TestCase("scan", 0)]
    [TestCase("naming", 250_000)]
    [TestCase("leaf", 250_000)]
    [TestCase("partition", 250_000)]
    [TestCase("scan", 250_000)]
    [HangLimit(240)]
    public void AfterARequestInPh1OrPh2Ph3_NoMoreThanOneTaskPerWorkerIsStarted(string point, int letters)
    {
        const int threads = 3;
        string text = letters == 0 ? s_text : TestSupport.StringFamilies.RandomDna(letters, 21);
        using var c = new ResumeCase(text);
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
        string blob = dir.File("blob.bin");
        File.WriteAllBytes(blob, new byte[100]);
        Assert.Throws<OperationCanceledException>(() => SesaChecksums.Compute(blob, [(1, 0, 100)], 7, token), "the pass of the checksums (a view of 7 bytes: 15 looks)");
        Assert.That(SesaChecksums.Compute(blob, [(1, 0, 100)], 7, CancellationToken.None)[0].Crc, Is.EqualTo(SesaChecksums.Compute(blob, [(1, 0, 100)])[0].Crc), "the same pass with a token that is not cancelled");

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

    [TestCase(false)]
    [TestCase(true)]
    public void ACancelRequestedByTheLastReport_IsHonoured_ItIsTheLastPlaceBeforeThePublication(bool resume)
    {
        using var c = new ResumeCase(s_text);
        byte[] old = BuilderSupport.Reference("mississippi" + s_text);
        File.WriteAllBytes(c.Target, old);
        using var cts = new CancellationTokenSource();
        var steps = new List<string>();
        SesaBuildOptions options = SesaRun.Tiny(2, 2) with
        {
            Resume = resume,
            Cancellation = cts.Token,
            Hook = name => steps.Add(name),
            Progress = (p, fraction) =>
            {
                if (p == EsaBuildPhase.Seal && fraction == 1) cts.Cancel(); // the report that is made just before the rename
            },
        };
        OperationCanceledException? e = Assert.Throws<OperationCanceledException>(() => SesaBuilder.Build(c.Input, c.Target, options));
        Assert.That(e!.CancellationToken, Is.EqualTo(cts.Token));
        Assert.That(steps[^1], Is.EqualTo(SesaHooks.MagicWritten), "the build was complete but for the rename");
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(old), "nothing was published: the container at the target is the old one, byte for byte");
        Assert.That(BuilderSupport.Names(c.OutDir).Where(n => n.EndsWith(".lock", StringComparison.Ordinal)), Is.Empty, "the lock is gone");

        // through the public builder, with the callback of the caller
        using var cts2 = new CancellationTokenSource();
        var progress = new RecordingProgress(r =>
        {
            if (r is { Phase: EsaBuildPhase.Seal, Fraction: 1 }) cts2.Cancel();
        });
        Assert.Throws<OperationCanceledException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = resume }), progress, cts2.Token));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(old));
        File.Delete(c.Target);
        if (!resume) BuilderSupport.AssertNothingLeft("cancelled by the last report", c);
        else Assert.That(BuilderSupport.Names(c.OutDir).All(n => n.Contains(".tmp", StringComparison.Ordinal)), Is.True, $"a cancelled resumable build leaves its temporary container and its state, nothing else ({string.Join(", ", BuilderSupport.Names(c.OutDir))})");
    }

    [Test]
    public void ARequestMadeBetweenThePassesOfPh0_StopsTheBuildBeforeTheContainerIsCreated()
    {
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        var source = new CreationSpy();
        var points = new List<string>();
        SesaBuildOptions options = SesaRun.Tiny(2, 2) with
        {
            Cancellation = cts.Token,
            Files = new MappedFileOptions { Source = source },
            Hook = points.Add,
            BetweenPasses = cts.Cancel, // the pass that counted the letters is done; the next thing that the build does is to create the container
        };
        Assert.Throws<OperationCanceledException>(() => SesaBuilder.Build(c.Input, c.Target, options));
        Assert.That(source.Created, Is.False, "the temporary container was not created (the beginning of the phase looked at the token before it did anything)");
        Assert.That(points, Is.EqualTo(new[] { SesaHooks.Start, SesaHooks.Scanned }));
        BuilderSupport.AssertNothingLeft("between the passes", c);
    }

    [Test]
    public void TheSampleRanksOfPh1_ReportNothingAndReadNothing_WhenTheTokenIsCancelledBeforeThem()
    {
        using var dir = new TempDir();
        SaCase c = SaCase.Of(s_text);
        string textPath = SaRun.WriteText(dir, c, "-cancel");
        using MappedTextReader reader = MappedTextReader.Open(textPath, c.N, c.Bits);
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        string scratch = dir.Sub("scratch");
        var reports = new List<(EsaBuildPhase, double)>();
        SaBuildOptions options = SaTiny.Build(scratch, 1, 2) with { Cancellation = cts.Token, Progress = (p, f) => reports.Add((p, f)) };
        Assert.Throws<OperationCanceledException>(() => SaBuilder.Build(reader, dir.File("o.sa"), options));
        Assert.That(reports, Is.Empty, "no report of a phase that does not begin");
        Assert.That(Directory.Exists(scratch), Is.False, "the scratch directory is removed");
    }

    [Test]
    public void ThePassOfDistOverItsSource_StopsAtTheBlockAfterTheRequest_AndNotAtTheEndOfThePass()
    {
        using var dir = new TempDir();
        string text = TestSupport.StringFamilies.RandomDna(20_000, 41);
        uint[] sa = EsaIndex.Build(text, ChildLayoutKind.Tagged).SuffixArray.Select(x => (uint)x).ToArray();
        File.WriteAllBytes(dir.File("sa.bin"), System.Runtime.InteropServices.MemoryMarshal.AsBytes(sa.AsSpan()).ToArray());
        using var cts = new CancellationTokenSource();
        long reads = 0, afterRequest = 0;
        const long RequestAtRead = 5;
        var counters = new IoCounters
        {
            Tick = () =>
            {
                long k = Interlocked.Increment(ref reads);
                if (k == RequestAtRead) cts.Cancel();
                else if (k > RequestAtRead) Interlocked.Increment(ref afterRequest);
            },
        };
        // a block of the source is 100 entries: the pass reads 200 of them
        var options = new DistOptions { ScratchDir = dir.Sub("scratch"), ChunkEntries = 5_000, IoBufferBytes = 4096, ReadBytes = 400, WindowBytes = 1 << 20, Counters = counters, Cancellation = cts.Token, Arena = ArenaOptions.Guarded(0xCD) };
        Assert.Throws<OperationCanceledException>(() => Dist.BuildIsa(dir.File("sa.bin"), text.Length, dir.File("isa.bin"), options));
        Assert.That(afterRequest, Is.LessThanOrEqualTo(2), "a block that was in flight, no more of the 195 that remain");
        Assert.That(Directory.Exists(dir.File("scratch")) ? Directory.GetFileSystemEntries(dir.File("scratch")) : [], Is.Empty, "the chunk files are removed");
    }

    [Test]
    public void TheSampleRanksOfPh1_BeginNoLevel_WhenTheTokenIsCancelledBeforeThem_NoTaskIsStartedAndNothingIsLeft()
    {
        using var dir = new TempDir();
        SaCase c = SaCase.Of(TestSupport.StringFamilies.RandomDna(1500, 2) + new string('a', 500));
        string textPath = SaRun.WriteText(dir, c);
        using MappedTextReader reader = MappedTextReader.Open(textPath, c.N, c.Bits);
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        string scratch = dir.Sub("scratch");
        var steps = new List<string>();
        ExtDcsOptions o = SaTiny.Dcs(scratch, 2, 2) with { Cancellation = cts.Token, Trace = steps.Add };
        Assert.Throws<OperationCanceledException>(() => ExternalDcs.BuildRankFile(reader, DifferenceCover.Create(13), dir.File("r"), o));
        Assert.That(steps, Is.Empty, "no task of a level was started: the level looked at the token first");
        Assert.That(File.Exists(dir.File("r")), Is.False);
        Assert.That(Directory.Exists(scratch), Is.False, "the scratch directory is removed (or was never made)");
    }

    [Test]
    public void ARequestAtTheStartOfB2OfPh4_IsHonouredBeforeTheFirstChunkIsOpened_NothingIsReadAfterIt()
    {
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        var counters = new IoCounters();
        long readsAtRequest = -1, writesAtRequest = -1;
        SesaBuildOptions options = SesaRun.Tiny(3, 1) with
        {
            Counters = counters,
            Cancellation = cts.Token,
            LcpTrace = step =>
            {
                if (step != "b2") return;
                readsAtRequest = counters.ReadCalls;
                writesAtRequest = counters.WriteCalls;
                cts.Cancel();
            },
        };
        Assert.Throws<OperationCanceledException>(() => SesaBuilder.Build(c.Input, c.Target, options));
        Assert.That(readsAtRequest, Is.GreaterThanOrEqualTo(0), "B2 was reached");
        Assert.That((counters.ReadCalls, counters.WriteCalls), Is.EqualTo((readsAtRequest, writesAtRequest)), "the worker looked at the token before it took its first chunk: not a block was read and not a byte was written after the request");
        BuilderSupport.AssertNothingLeft("b2", c);
    }

    [Test]
    public void ARequestAtTheStartOfB3OfPh4_IsHonouredBeforeTheFirstChunkIsOpened_NoBlockIsReadAfterIt()
    {
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        var counters = new IoCounters();
        long readsAtRequest = -1;
        SesaBuildOptions options = SesaRun.Tiny(3, 1) with
        {
            Counters = counters,
            Cancellation = cts.Token,
            LcpTrace = step =>
            {
                if (step != "b3") return;
                readsAtRequest = counters.ReadCalls;
                cts.Cancel();
            },
        };
        Assert.Throws<OperationCanceledException>(() => SesaBuilder.Build(c.Input, c.Target, options));
        Assert.That(readsAtRequest, Is.GreaterThanOrEqualTo(0), "B3 was reached");
        Assert.That(counters.ReadCalls, Is.EqualTo(readsAtRequest), "the step looked at the token before it opened its first chunk: not a block was read after the request");
        BuilderSupport.AssertNothingLeft("b3", c);
    }

    [Test]
    public void ARequestAtTheStartOfTheMergeOfAnExternalLevel_IsHonouredBeforeTheFirstWindowIsWritten()
    {
        using var dir = new TempDir();
        SaCase c = SaCase.Of(TestSupport.StringFamilies.RandomDna(1500, 2) + new string('a', 500));
        string textPath = SaRun.WriteText(dir, c);
        using MappedTextReader reader = MappedTextReader.Open(textPath, c.N, c.Bits);
        using var cts = new CancellationTokenSource();
        var counters = new IoCounters();
        (long, long, long, long, long, long) mark = default;
        ExtDcsOptions o = SaTiny.Dcs(dir.Sub("scratch"), 2, 1) with
        {
            Counters = counters,
            Cancellation = cts.Token,
            Trace = step =>
            {
                if (step != "merge") return;
                mark = (counters.ReadBytes, counters.WriteBytes, counters.ReadCalls, counters.WriteCalls, counters.MappedWriteBytes, counters.MappedWindows);
                cts.Cancel();
            },
        };
        Assert.Throws<OperationCanceledException>(() => ExternalDcs.BuildRankFile(reader, DifferenceCover.Create(13), dir.File("r"), o));
        Assert.That(mark, Is.Not.EqualTo(default((long, long, long, long, long, long))), "the merge was reached");
        Assert.That((counters.ReadBytes, counters.WriteBytes, counters.ReadCalls, counters.WriteCalls, counters.MappedWriteBytes, counters.MappedWindows), Is.EqualTo(mark), "the merge looked at the token before its first window: nothing was read or written after the request");
        Assert.That(File.Exists(dir.File("r")), Is.False);
    }

    [Test]
    public void ARequestThatComesAfterThePublication_CannotBeMade_ByAnythingThatTheBuildCalls_SoTheBuildReturnsItsResult()
    {
        // the last report is the last call that leaves the builder; after the rename the build only removes its scratch and returns: a token that is cancelled by a thread that is not the build's, at any moment, gives a cancel or a complete container (the fuzz test above)
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), null, cts.Token);
        cts.Cancel(); // after the return: nothing to cancel
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        Assert.That(r.TextLength, Is.EqualTo(s_text.Length));
        BuilderSupport.AssertNothingLeft("returned", c, targetMayExist: true);
    }

    [Test]
    public void ATokenCancelledBeforeTheCall_WinsOverALockThatAnotherBuildHolds_BecauseItThrowsBeforeTheLockIsTried()
    {
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        using (SesaBuildLock held = SesaBuildLock.Acquire(c.Lock, c.Target))
        {
            Assert.Throws<OperationCanceledException>(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Cancellation = cts.Token }), "the internal builder");
            Assert.Throws<OperationCanceledException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), null, cts.Token), "the public builder");
            Assert.That(held.Path, Is.EqualTo(c.Lock));
            Assert.That(File.Exists(c.Lock), Is.True, "the other build's lock file is not touched");
        }
        Assert.That(File.Exists(c.Lock), Is.False);
    }

    [Test]
    public void ATokenCancelledBeforeTheCall_IsHonouredBeforeAnyFileIsLookedAt_AndAfterTheArgumentsThatAreWrongInThemselves()
    {
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        string before = BuilderSupport.Snapshot(c.OutDir);
        Assert.Throws<OperationCanceledException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(Path.Combine(c.OutDir, "nothing.txt")), c.Target, null, null, cts.Token), "an input file that is missing is not looked for");
        Assert.Throws<OperationCanceledException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), Path.Combine(c.OutDir, "no-such-dir", "x.sesa"), null, null, cts.Token), "a directory that is missing is not looked for");
        Assert.Throws<OperationCanceledException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { ScratchDirectory = Path.Combine(c.OutDir, "no-such-scratch") }, null, cts.Token), "a scratch directory that is missing is not looked for");
        Assert.Throws<ArgumentOutOfRangeException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = 0 }, null, cts.Token), "an argument that is wrong in itself is refused first");
        Assert.That(BuilderSupport.Snapshot(c.OutDir), Is.EqualTo(before));
    }

    [Test]
    public void TheInternalBuilder_RefusesRmqWithResume_BeforeAnyFileIsMade_AsThePathOfTheExperimentsNeedsIt()
    {
        using var c = new ResumeCase(s_text);
        string before = BuilderSupport.Snapshot(c.OutDir);
        ArgumentException? e = Assert.Throws<ArgumentException>(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Resume = true, IncludeRmq = true }));
        Assert.That(e!.ParamName, Is.EqualTo("options"));
        Assert.That(BuilderSupport.Snapshot(c.OutDir), Is.EqualTo(before));
    }

    /// <summary>The reservation source of the system that notes that a file was created through it (the temporary container of a build is).</summary>
    private sealed class CreationSpy : IReservationSource
    {
        internal volatile bool Created;

        public bool CanPreallocate => true;

        public FileStream CreatePreallocated(string path, long length)
        {
            Created = true;
            return SystemReservationSource.Instance.CreatePreallocated(path, length);
        }

        public long AvailableFreeBytes(string directory) => SystemReservationSource.Instance.AvailableFreeBytes(directory);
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
