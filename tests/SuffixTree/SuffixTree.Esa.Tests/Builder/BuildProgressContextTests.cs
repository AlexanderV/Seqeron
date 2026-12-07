using System.Collections.Concurrent;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// What the contract of the progress is about (work package S2.12b, item 4b; no code change): the builder calls <c>IProgress&lt;T&gt;.Report</c> on the calling thread, one call at a time, and none after <c>Build</c> has returned or thrown. A callback that the caller gave to a
/// <see cref="Progress{T}"/> is another thing: <c>Progress&lt;T&gt;</c> posts it to the <see cref="SynchronizationContext"/> that was current when it was made, so it may run after <c>Build</c> has returned. That is what <c>Progress&lt;T&gt;</c> is for (a user interface thread
/// that is not blocked by the build), and the documentation says so. The two tests show both kinds: a plain <c>IProgress&lt;T&gt;</c> sees every report before <c>Build</c> returns, on the calling thread; a <c>Progress&lt;T&gt;</c> that was made inside a synchronization context
/// of the test sees the reports on that context, after <c>Build</c> has returned, in order, and the calls of <c>Report</c> that the builder made were all before the return.
/// </summary>
[TestFixture]
public sealed class BuildProgressContextTests
{
    private static readonly string s_text = BuilderSupport.Text;

    /// <summary>A context that queues what is posted to it and runs it when the test says (a user interface thread that is busy until the test lets it).</summary>
    private sealed class QueuingContext : SynchronizationContext
    {
        private readonly ConcurrentQueue<(SendOrPostCallback Callback, object? State)> _queue = new();

        internal int Queued => _queue.Count;

        public override void Post(SendOrPostCallback d, object? state) => _queue.Enqueue((d, state));

        /// <summary>Runs everything that was posted, one at a time, with this context current (as a message loop does).</summary>
        internal int RunAll()
        {
            int ran = 0;
            SynchronizationContext? before = Current;
            SetSynchronizationContext(this);
            try
            {
                while (_queue.TryDequeue(out (SendOrPostCallback Callback, object? State) item))
                {
                    item.Callback(item.State);
                    ran++;
                }
            }
            finally
            {
                SetSynchronizationContext(before);
            }
            return ran;
        }
    }

    /// <summary>An <see cref="IProgress{T}"/> that records the thread and the moment of each call of Report and passes it on.</summary>
    private sealed class CountingProgress(IProgress<EsaBuildProgress> inner) : IProgress<EsaBuildProgress>
    {
        private readonly ConcurrentQueue<(EsaBuildProgress Report, int Thread)> _calls = new();

        internal int Calls => _calls.Count;

        internal IReadOnlyList<int> Threads => [.. _calls.Select(c => c.Thread)];

        public void Report(EsaBuildProgress value)
        {
            _calls.Enqueue((value, Environment.CurrentManagedThreadId));
            inner.Report(value);
        }
    }

    [Test]
    public void APlainIProgress_SeesEveryReportBeforeBuildReturns_OnTheCallingThread_AndNoneAfter()
    {
        using var c = new ResumeCase(s_text);
        var plain = new RecordingProgress();
        int callingThread = Environment.CurrentManagedThreadId;
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), plain);
        int atReturn = plain.Reports.Count;
        Assert.That(atReturn, Is.GreaterThan(10), "every phase was reported before Build returned");
        Assert.That(plain.Reports[^1], Is.EqualTo(new EsaBuildProgress(EsaBuildPhase.Seal, 1, plain.Reports[^1].Elapsed)), "up to the last report, (Seal, 1)");
        Assert.That(plain.Threads.Distinct(), Is.EqualTo(new[] { callingThread }), "on the thread that called Build: a callback of the caller's own runs on the builder's thread, and must not block");
        BuilderSupport.Pause(200);
        Assert.That(plain.Reports.Count, Is.EqualTo(atReturn), "no report after Build returned");
    }

    [Test]
    public void AProgressOfT_MadeInASynchronizationContext_SeesTheReportsOnThatContext_AfterBuildHasReturned_TheCallsOfReportWereAllBefore()
    {
        using var c = new ResumeCase(s_text);
        var context = new QueuingContext();
        var seen = new List<(EsaBuildProgress Report, SynchronizationContext? Context)>();
        SynchronizationContext? before = SynchronizationContext.Current;
        SynchronizationContext.SetSynchronizationContext(context);
        CountingProgress counting;
        try
        {
            // made on the "user interface thread": Progress<T> remembers the context that is current now
            counting = new CountingProgress(new Progress<EsaBuildProgress>(r => seen.Add((r, SynchronizationContext.Current))));
        }
        finally
        {
            SynchronizationContext.SetSynchronizationContext(before);
        }
        // the recommended pattern: the build runs on a thread of its own (Task.Run), the Progress<T> was made on the user interface thread
        EsaBuildResult result = Task.Run(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(), counting)).GetAwaiter().GetResult();
        Assert.That(result.TextLength, Is.EqualTo(s_text.Length));
        int calls = counting.Calls;
        Assert.That(calls, Is.GreaterThan(10), "the builder called Report for every phase, all before Build returned");
        Assert.That(counting.Threads.Distinct().Count(), Is.EqualTo(1), "on the one thread of the build, one call at a time");
        Assert.That(counting.Threads[0], Is.Not.EqualTo(Environment.CurrentManagedThreadId), "the build ran on a thread of its own");
        Assert.That(seen, Is.Empty, "the callback has not run yet: the context that Progress<T> posted to is busy, and Build has returned");
        Assert.That(context.Queued, Is.EqualTo(calls), "every call of Report is a callback that waits in the context");
        Assert.That(context.RunAll(), Is.EqualTo(calls));
        Assert.That(seen.Count, Is.EqualTo(calls), "every report arrives, after Build has returned");
        Assert.That(seen.Select(s => s.Context).Distinct().Single(), Is.SameAs(context), "on the context that made the Progress<T>");
        Assert.That(seen.Select(s => s.Report.Phase).ToArray(), Is.EqualTo(seen.Select(s => s.Report.Phase).Order().ToArray()), "in the order of the build");
        Assert.That(seen[^1].Report, Is.EqualTo(new EsaBuildProgress(EsaBuildPhase.Seal, 1, seen[^1].Report.Elapsed)));
    }
}
