using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>The progress contract of <see cref="EsaIndexBuilder.Build"/> (work package S2.12, item 4): the phases in order, the fraction never decreasing, the last report the end of the last phase, no report after the call returned, every report on the calling thread, an exception of the callback ends the build and leaves what a failed build leaves; a null callback costs nothing.</summary>
[TestFixture]
public sealed class BuildProgressTests
{
    private static readonly string s_text = BuilderSupport.Text;

    private static EsaBuildPhase[] Expected(bool psi, bool rmq)
    {
        var list = new List<EsaBuildPhase> { EsaBuildPhase.Scan, EsaBuildPhase.Create, EsaBuildPhase.Pack, EsaBuildPhase.SampleRanks, EsaBuildPhase.SuffixArray, EsaBuildPhase.LcpChild };
        if (psi)
        {
            list.Add(EsaBuildPhase.Bwt);
            list.Add(EsaBuildPhase.Psi);
        }
        if (rmq) list.Add(EsaBuildPhase.Rmq);
        list.Add(EsaBuildPhase.Checksums);
        list.Add(EsaBuildPhase.Seal);
        return [.. list];
    }

    private static void AssertWellFormed(IReadOnlyList<EsaBuildProgress> reports, EsaBuildPhase[] phases, string label)
    {
        Assert.That(reports, Is.Not.Empty, label);
        Assert.That(reports.Select(r => r.Phase).Distinct(), Is.EqualTo(phases), $"{label}: the phases in order, each once as a run");
        var run = reports.Select(r => r.Phase).ToList();
        Assert.That(run.SequenceEqual(run.OrderBy(p => p)), Is.True, $"{label}: the phases never go back");
        foreach (EsaBuildPhase phase in phases)
        {
            EsaBuildProgress[] of = [.. reports.Where(r => r.Phase == phase)];
            Assert.That(of[0].Fraction, Is.Zero, $"{label}: {phase} begins at 0");
            Assert.That(of[^1].Fraction, Is.EqualTo(1.0), $"{label}: {phase} ends at 1");
            Assert.That(of.Count(r => r.Fraction == 0), Is.EqualTo(1), $"{label}: {phase} is reported at 0 once (its beginning)");
            Assert.That(of.Count(r => r.Fraction == 1), Is.EqualTo(1), $"{label}: {phase} is reported at 1 once (its end, not the last block of a pass)");
            for (int i = 1; i < of.Length; i++) Assert.That(of[i].Fraction, Is.GreaterThanOrEqualTo(of[i - 1].Fraction), $"{label}: the fraction of {phase} never decreases");
            Assert.That(of.All(r => r.Fraction is >= 0 and <= 1), Is.True, $"{label}: {phase} stays in [0, 1]");
        }
        for (int i = 1; i < reports.Count; i++) Assert.That(reports[i].Elapsed, Is.GreaterThanOrEqualTo(reports[i - 1].Elapsed), $"{label}: the elapsed time never decreases");
        Assert.That((reports[^1].Phase, reports[^1].Fraction), Is.EqualTo((EsaBuildPhase.Seal, 1.0)), $"{label}: the last report is the end of the last phase");
    }

    [TestCase(true, false)]
    [TestCase(false, false)]
    [TestCase(true, true)]
    [TestCase(false, true)]
    public void ThePhasesAreReportedInOrder_EachFromZeroToOne_TheFractionNeverDecreases_TheLastReportIsTheEndOfTheLastPhase(bool psi, bool rmq)
    {
        using var c = new ResumeCase(s_text);
        var progress = new RecordingProgress();
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { IncludePsi = psi, IncludeRmq = rmq }), progress);
        AssertWellFormed(progress.Reports, Expected(psi, rmq), $"psi {psi}, rmq {rmq}");
        Assert.That(File.Exists(c.Target), Is.True);
    }

    [TestCase("text file")]
    [TestCase("fasta file")]
    [TestCase("stream")]
    [TestCase("memory")]
    public void EveryKindOfInput_ReportsTheSameContract(string kind)
    {
        using var c = new ResumeCase(s_text);
        string work = Directory.CreateTempSubdirectory("esa-work-").FullName;
        string fasta = Path.Combine(work, "in.fa");
        try
        {
            File.WriteAllText(fasta, ">r\n" + s_text + "\n");
            byte[] bytes = System.Text.Encoding.Latin1.GetBytes(s_text);
            IIndexInput input = kind switch
            {
                "text file" => IIndexInput.FromTextFile(c.Input),
                "fasta file" => IIndexInput.FromFasta(fasta),
                "stream" => IIndexInput.FromStream(new MemoryStream(bytes)),
                _ => IIndexInput.FromMemory(bytes),
            };
            var progress = new RecordingProgress();
            EsaIndexBuilder.Build(input, c.Target, BuilderSupport.Quick(o => o with { ScratchDirectory = kind == "stream" ? work : null }), progress);
            AssertWellFormed(progress.Reports, Expected(true, false), kind);
        }
        finally
        {
            Directory.Delete(work, true);
        }
    }

    [Test]
    [HangLimit(60)]
    public void NoReportIsMadeAfterBuildReturned_OrThrew_AndEveryReportIsOnTheCallingThread()
    {
        using var c = new ResumeCase(s_text);
        var ok = new RecordingProgress();
        int caller = Environment.CurrentManagedThreadId;
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), ok);
        int count = ok.Reports.Count;
        BuilderSupport.Pause(300);
        Assert.That(ok.Reports.Count, Is.EqualTo(count), "no report after Build returned");
        Assert.That(ok.Threads.Distinct(), Is.EqualTo(new[] { caller }), "every report is made on the thread that called Build, never from a worker");

        File.Delete(c.Target);
        var failing = new RecordingProgress(r =>
        {
            if (r.Phase == EsaBuildPhase.LcpChild && r.Fraction == 0) throw new InvalidOperationException("stop");
        });
        Assert.Throws<InvalidOperationException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), failing));
        int failedCount = failing.Reports.Count;
        BuilderSupport.Pause(300);
        Assert.That(failing.Reports.Count, Is.EqualTo(failedCount), "no report after Build threw");
        Assert.That(failing.Threads.Distinct(), Is.EqualTo(new[] { caller }));
    }

    [Test]
    public void ReportsAreMadeOnTheCallingThread_EvenWhenTheBuildRunsWorkerThreads()
    {
        using var c = new ResumeCase(Larger());
        var progress = new RecordingProgress();
        Exception? failure = null;
        var thread = new Thread(() =>
        {
            try
            {
                EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = 4, Fsync = false }, progress);
            }
            catch (Exception e) // a build that fails on this thread is a failure of the test, not a crash of the test host
            {
                failure = e;
            }
        });
        thread.Start();
        thread.Join();
        Assert.That(failure, Is.Null, failure?.ToString());
        Assert.That(progress.Threads.Distinct().Count(), Is.EqualTo(1));
        Assert.That(progress.Threads.Distinct().Single(), Is.EqualTo(thread.ManagedThreadId));
    }

    private static string Larger() => TestSupport.StringFamilies.RandomDna(30_000, 3);

    [Test]
    [HangLimit(240)]
    public void ACallbackThatThrows_AtAnyReport_EndsTheBuild_WithItsOwnException_AndLeavesNothing_AndTheContainerAtTheTargetIsIntact()
    {
        int total;
        using (var probe = new ResumeCase(s_text))
        {
            var all = new RecordingProgress();
            EsaIndexBuilder.Build(IIndexInput.FromTextFile(probe.Input), probe.Target, BuilderSupport.Quick(), all);
            total = all.Reports.Count;
        }
        Assert.That(total, Is.GreaterThanOrEqualTo(20));
        byte[] old = BuilderSupport.Reference("mississippi" + s_text);
        for (int k = 0; k < total; k++)
        {
            using var c = new ResumeCase(s_text);
            File.WriteAllBytes(c.Target, old);
            int seen = 0;
            var boom = new InvalidOperationException($"the callback fails at report {k}");
            var progress = new RecordingProgress(_ =>
            {
                if (seen++ == k) throw boom;
            });
            Exception? e = BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), progress));
            Assert.That(e, Is.SameAs(boom), $"report {k}: {BuilderSupport.Describe(e)}");
            Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(old), $"report {k}: the container at the target is intact");
            BuilderSupport.AssertNothingLeft($"report {k}", c, targetMayExist: true);
            Assert.That(progress.Reports.Count, Is.EqualTo(k + 1), $"report {k}: nothing was reported after the exception");
        }
    }

    [TestCase(3, false)]
    [TestCase(12, true)]
    [TestCase(16, true)]
    [HangLimit(120)]
    public void ACallbackThatThrows_InAResumableBuild_LeavesWhatAFailedBuildLeaves_AndTheNextCallContinues(int report, bool resumes)
    {
        using var c = new ResumeCase(s_text);
        int seen = 0;
        var boom = new InvalidOperationException("stop");
        var progress = new RecordingProgress(_ =>
        {
            if (seen++ == report) throw boom;
        });
        Exception? e = BuilderSupport.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = true }), progress));
        Assert.That(e, Is.SameAs(boom));
        Assert.That(File.Exists(c.Lock), Is.False);
        Assert.That(File.Exists(c.Target), Is.False);
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = true }));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        Assert.That(r.Resumed, Is.EqualTo(resumes), $"report {report}: the stages that were complete are used again");
        BuilderSupport.AssertNothingLeft("resumed", c, targetMayExist: true);
    }

    [Test]
    public void TheElapsedTimeOfAReport_IsTheTimeSinceTheCallOfBuild()
    {
        using var c = new ResumeCase(s_text);
        long t0 = System.Diagnostics.Stopwatch.GetTimestamp();
        // the callback holds the build for a quarter of a second at the end of the packing of the text (it runs on the builder's thread): the reports after that point carry at least that much, none carries more than the call took
        var held = new RecordingProgress(r =>
        {
            if (r is { Phase: EsaBuildPhase.Pack, Fraction: 1 }) BuilderSupport.Pause(250);
        });
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), held);
        TimeSpan call = System.Diagnostics.Stopwatch.GetElapsedTime(t0);
        IReadOnlyList<EsaBuildProgress> reports = held.Reports;
        Assert.That(reports[0].Elapsed, Is.LessThan(TimeSpan.FromMilliseconds(250)), "the first report is made soon after the call");
        Assert.That(reports[^1].Elapsed, Is.GreaterThanOrEqualTo(TimeSpan.FromMilliseconds(250)), "the last report carries the time that the build was held");
        Assert.That(reports.Max(r => r.Elapsed), Is.LessThanOrEqualTo(call), "no report carries more than the call took");
    }

    [Test]
    public void ANullCallback_PassesNothingDown_ANonNullOne_PassesAReporter()
    {
        // the mapping of the options is a pure function that EsaIndexBuilder.Build itself calls: the builder is given no reporter for a null callback
        long start = System.Diagnostics.Stopwatch.GetTimestamp();
        SesaBuildOptions seenNull = EsaIndexBuilder.ToInternal(BuilderSupport.Quick(), null, start, CancellationToken.None);
        SesaBuildOptions seenSet = EsaIndexBuilder.ToInternal(BuilderSupport.Quick(), new RecordingProgress(), start, CancellationToken.None);
        Assert.That(seenNull.Progress, Is.Null, "no callback: the builder is not given a reporter, so nothing is computed or allocated for one");
        Assert.That(seenSet.Progress, Is.Not.Null);
        Assert.That(seenNull.Cancellation.CanBeCanceled, Is.False, "a token that cannot be cancelled costs nothing: it is not threaded as a live one");
        using var cts = new CancellationTokenSource();
        Assert.That(EsaIndexBuilder.ToInternal(BuilderSupport.Quick(), null, start, cts.Token).Cancellation, Is.EqualTo(cts.Token), "the caller's token is the builder's");
    }

    [Test]
    public void TheSink_WithTheIntervalOfTheContract_PassesTheBoundariesAlways_AndTheReportsInsideAPhaseAtMostFourTimesASecond()
    {
        Assert.That(EsaIndexBuilder.ReportInterval, Is.EqualTo(TimeSpan.FromMilliseconds(250)), "four a second");
        var got = new RecordingProgress();
        long start = System.Diagnostics.Stopwatch.GetTimestamp();
        var sink = new EsaIndexBuilder.ProgressSink(got, start, EsaIndexBuilder.ReportInterval);
        long t0 = System.Diagnostics.Stopwatch.GetTimestamp();
        sink.Report(EsaBuildPhase.Scan, 0);
        for (int i = 1; i < 2000; i++) sink.Report(EsaBuildPhase.Scan, i / 2000.0); // a burst: the first report inside the phase has to wait for the interval after the boundary
        sink.Report(EsaBuildPhase.Scan, 1);
        double seconds = System.Diagnostics.Stopwatch.GetElapsedTime(t0).TotalSeconds;
        int inside = got.Reports.Count(r => r.Fraction is > 0 and < 1);
        Assert.That(got.Reports[0], Is.EqualTo(new EsaBuildProgress(EsaBuildPhase.Scan, 0, got.Reports[0].Elapsed)), "the beginning of the phase is passed");
        Assert.That(got.Reports[^1].Fraction, Is.EqualTo(1), "the end of the phase is passed");
        Assert.That(inside, Is.LessThanOrEqualTo((int)(seconds * 4) + 1), $"at most four reports a second inside a phase ({inside} in {seconds:F3} s)");
    }

    [Test]
    public void TheSink_WithAnIntervalOfZero_PassesEveryReport_ButNeverOneThatGoesBack()
    {
        var got = new RecordingProgress();
        var sink = new EsaIndexBuilder.ProgressSink(got, System.Diagnostics.Stopwatch.GetTimestamp(), TimeSpan.Zero);
        sink.Report(EsaBuildPhase.Pack, 0);
        sink.Report(EsaBuildPhase.Pack, 0.25);
        sink.Report(EsaBuildPhase.Pack, 0.5);
        sink.Report(EsaBuildPhase.Pack, 0.4); // goes back: dropped
        sink.Report(EsaBuildPhase.Pack, 0.75);
        sink.Report(EsaBuildPhase.Pack, 1);
        sink.Report(EsaBuildPhase.SampleRanks, 0); // a new phase begins at 0: not a step back
        Assert.That(got.Reports.Select(r => (r.Phase, r.Fraction)), Is.EqualTo(new[]
        {
            (EsaBuildPhase.Pack, 0.0), (EsaBuildPhase.Pack, 0.25), (EsaBuildPhase.Pack, 0.5), (EsaBuildPhase.Pack, 0.75), (EsaBuildPhase.Pack, 1.0), (EsaBuildPhase.SampleRanks, 0.0),
        }));
    }

    [Test]
    public void InsideThePassesOfPh0_TheReportsAreMadeAtTheIntervalOfTheContract_AndEveryBlockWhenTheIntervalIsZero()
    {
        string text = TestSupport.StringFamilies.RandomDna(40_000, 8);
        using var c = new ResumeCase(text);
        Func<SesaBuildOptions, SesaBuildOptions> small = o => o with { TextBlockSymbols = 64 };
        var every = new RecordingProgress();
        MappedBuild.Run(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), every, CancellationToken.None, small, progressInterval: TimeSpan.Zero);
        foreach (EsaBuildPhase pass in new[] { EsaBuildPhase.Scan, EsaBuildPhase.Pack })
        {
            EsaBuildProgress[] inside = [.. every.Reports.Where(r => r.Phase == pass && r.Fraction is > 0 and < 1)];
            Assert.That(inside.Length, Is.GreaterThan(100), $"{pass}: a report for every block (625 blocks)");
            Assert.That(inside.Select(r => r.Fraction).Order().ToArray(), Is.EqualTo(inside.Select(r => r.Fraction).ToArray()), $"{pass}: increasing");
        }
        File.Delete(c.Target);
        var throttled = new RecordingProgress();
        long t0 = System.Diagnostics.Stopwatch.GetTimestamp();
        MappedBuild.Run(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), throttled, CancellationToken.None, small);
        double seconds = (System.Diagnostics.Stopwatch.GetTimestamp() - t0) / (double)System.Diagnostics.Stopwatch.Frequency;
        foreach (EsaBuildPhase pass in new[] { EsaBuildPhase.Scan, EsaBuildPhase.Pack })
        {
            int inside = throttled.Reports.Count(r => r.Phase == pass && r.Fraction is > 0 and < 1);
            Assert.That(inside, Is.LessThanOrEqualTo((int)(seconds * 4) + 1), $"{pass}: at most four reports a second inside a phase ({inside} in {seconds:F2} s)");
        }
    }

    [Test]
    public void AResumedBuild_ReportsEveryPhase_ThoseItDoesNotRunBeginAndEndAtOnce()
    {
        using var c = new ResumeCase(s_text);
        Assert.Throws<InvalidOperationException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = true }), new RecordingProgress(r =>
        {
            if (r is { Phase: EsaBuildPhase.Bwt, Fraction: 0 }) throw new InvalidOperationException("stop");
        })));
        var progress = new RecordingProgress();
        EsaBuildResult result = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = true }), progress);
        Assert.That(result.Resumed, Is.True);
        AssertWellFormed(progress.Reports, Expected(true, false), "resumed");
    }

    // ------------------------------------------------------------------ the sink that the facade puts between the builder and the callback

    [Test]
    public void TheSink_PassesTheBoundariesAlways_ThrottlesWhatLiesBetween_AndNeverLetsAFractionGoBack()
    {
        var seen = new RecordingProgress();
        long now = System.Diagnostics.Stopwatch.GetTimestamp();
        var sink = new EsaIndexBuilder.ProgressSink(seen, now, TimeSpan.FromHours(1));
        sink.Report(EsaBuildPhase.Scan, 0);
        sink.Report(EsaBuildPhase.Scan, 0.3); // inside a phase, inside the interval: dropped
        sink.Report(EsaBuildPhase.Scan, 0.6);
        sink.Report(EsaBuildPhase.Scan, 1);
        sink.Report(EsaBuildPhase.Create, 0);
        sink.Report(EsaBuildPhase.Create, 1);
        Assert.That(seen.Reports.Select(r => (r.Phase, r.Fraction)), Is.EqualTo(new[] { (EsaBuildPhase.Scan, 0.0), (EsaBuildPhase.Scan, 1.0), (EsaBuildPhase.Create, 0.0), (EsaBuildPhase.Create, 1.0) }), "the boundaries of a phase are reported whatever the interval, what lies between them only once an interval has passed");

        var free = new RecordingProgress();
        var open = new EsaIndexBuilder.ProgressSink(free, now, TimeSpan.Zero);
        open.Report(EsaBuildPhase.Pack, 0);
        open.Report(EsaBuildPhase.Pack, 0.5);
        open.Report(EsaBuildPhase.Pack, 0.4); // a fraction that goes back is dropped
        open.Report(EsaBuildPhase.Pack, 0.5); // the same fraction again is not going back
        open.Report(EsaBuildPhase.Pack, 0.7);
        open.Report(EsaBuildPhase.Pack, 0); // not even a boundary goes back
        open.Report(EsaBuildPhase.Pack, 1);
        open.Report(EsaBuildPhase.SampleRanks, 0); // a new phase begins again at 0
        Assert.That(free.Reports.Select(r => (r.Phase, r.Fraction)), Is.EqualTo(new[] { (EsaBuildPhase.Pack, 0.0), (EsaBuildPhase.Pack, 0.5), (EsaBuildPhase.Pack, 0.5), (EsaBuildPhase.Pack, 0.7), (EsaBuildPhase.Pack, 1.0), (EsaBuildPhase.SampleRanks, 0.0) }));
    }

    [Test]
    public void TheSink_KeepsEveryFractionInZeroToOne_AndStampsTheTimeSinceTheCall()
    {
        var seen = new RecordingProgress();
        long start = System.Diagnostics.Stopwatch.GetTimestamp();
        var sink = new EsaIndexBuilder.ProgressSink(seen, start, TimeSpan.Zero);
        sink.Report(EsaBuildPhase.Scan, -0.25);
        sink.Report(EsaBuildPhase.Scan, 0.5);
        sink.Report(EsaBuildPhase.Scan, 1.75);
        Assert.That(seen.Reports.Select(r => r.Fraction), Is.EqualTo(new[] { 0.0, 0.5, 1.0 }));
        Assert.That(seen.Reports[0].Elapsed, Is.GreaterThanOrEqualTo(TimeSpan.Zero));
        Assert.That(seen.Reports[2].Elapsed, Is.GreaterThanOrEqualTo(seen.Reports[0].Elapsed));
        Assert.That(seen.Reports[2].Elapsed, Is.LessThan(TimeSpan.FromMinutes(5)), "the time is counted from the start that the sink was given");
    }
}
