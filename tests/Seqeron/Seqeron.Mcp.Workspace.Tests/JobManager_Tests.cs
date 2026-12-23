// MCP-WORKSPACE-001 - Long-running jobs: start / poll / cancel / progress
// (research-grade, alpha, not for clinical or diagnostic use)
//
// Evidence: docs/Evidence/MCP-WORKSPACE-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-WORKSPACE-001.md   (M19-M24, S6; INV-6, INV-7, INV-8)
// Source:   MCP specification 2026-07-28, Progress   https://modelcontextprotocol.io/specification/2026-07-28/basic/patterns/progress.md
//           MCP specification 2026-07-28, Cancellation https://modelcontextprotocol.io/specification/2026-07-28/basic/patterns/cancellation.md
//           MCP Tasks extension overview https://modelcontextprotocol.io/extensions/tasks/overview.md
//           ModelContextProtocol C# SDK v1.0.0 docs (progress, cancellation, tasks) https://github.com/modelcontextprotocol/csharp-sdk/tree/v1.0.0/docs/concepts

using NUnit.Framework;
using Seqeron.Mcp.Workspace.Tests.Helpers;

namespace Seqeron.Mcp.Workspace.Tests;

[TestFixture]
public class JobManager_Tests
{
    private static readonly TimeSpan Patience = TimeSpan.FromSeconds(30);

    private static async Task<T> Within<T>(Task<T> task)
    {
        Task finished = await Task.WhenAny(task, Task.Delay(Patience));
        if (finished != task) Assert.Fail("timed out waiting for the job machinery");
        return await task;
    }

    private static async Task Within(Task task)
    {
        Task finished = await Task.WhenAny(task, Task.Delay(Patience));
        if (finished != task) Assert.Fail("timed out waiting for the job machinery");
        await task;
    }

    private static readonly IReadOnlyList<FileHandle> NoOutputs = Array.Empty<FileHandle>();

    #region JobManager.Start / Get / WaitAsync - lifecycle

    // M19 - work reports 0.5, then returns outputs: Working, then Completed with exactly those outputs; Cancel later changes nothing
    [Test]
    public async Task Job_Lifecycle_WorkingThenCompleted_WithOutputs_TerminalStateImmutable()
    {
        var jobs = new JobManager();
        var reported = new TaskCompletionSource();
        var release = new TaskCompletionSource();
        var outputs = new[] { new FileHandle("out/a.txt", 3, "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad") };

        string id = jobs.Start("t", async (p, _) =>
        {
            p.Report(0.5, 1.0, "half");
            reported.SetResult();
            await release.Task;
            return outputs;
        });
        await Within(reported.Task);
        JobSnapshot working = jobs.Get(id);
        release.SetResult();
        JobSnapshot done = await Within(jobs.WaitAsync(id));
        bool cancelAfter = jobs.Cancel(id);
        JobSnapshot later = jobs.Get(id);

        Assert.Multiple(() =>
        {
            Assert.That(id, Is.Not.Empty, "a job id is returned");
            Assert.That(working.State, Is.EqualTo(JobState.Working), "MCP Tasks: a started task is 'working' until it reaches a terminal state (S3 item 2)");
            Assert.That(working.Tool, Is.EqualTo("t"), "tool name recorded");
            Assert.That(working.Progress, Is.EqualTo(new JobProgress(0.5, 1.0, "half")), "progress 0.5 of 1.0 with message (S1 item 2)");
            Assert.That(working.FinishedAt, Is.Null, "no finish time while working");
            Assert.That(done.State, Is.EqualTo(JobState.Completed), "terminal state Completed");
            Assert.That(done.Outputs, Is.EqualTo(outputs), "Outputs equal the handles the work returned");
            Assert.That(done.FinishedAt, Is.Not.Null, "finish time set");
            Assert.That(cancelAfter, Is.False, "S2 item 3: cancelling a finished request is ignored");
            Assert.That(later.State, Is.EqualTo(JobState.Completed), "INV-6: a terminal state never changes (S3 item 2, S4 item 3)");
        });
    }

    // M20 - work throws -> Failed, Error message set, Get does not throw, Outputs empty
    [Test]
    public async Task Job_Failure_IsFailed_WithErrorMessage_AndNoOutputs()
    {
        var jobs = new JobManager();

        string id = jobs.Start("t", (_, _) => throw new InvalidOperationException("boom"));
        JobSnapshot snap = await Within(jobs.WaitAsync(id));
        JobSnapshot again = null!;
        Assert.DoesNotThrow(() => again = jobs.Get(id), "polling a failed job does not throw (S3 item 2: status 'failed')");

        Assert.Multiple(() =>
        {
            Assert.That(snap.State, Is.EqualTo(JobState.Failed), "an exception in the work is the terminal state 'failed'");
            Assert.That(snap.Error, Does.Contain("boom"), "error message recorded");
            Assert.That(snap.Outputs, Is.Empty, "a failed job has no outputs");
            Assert.That(again.State, Is.EqualTo(JobState.Failed), "state stays failed");
        });
    }

    // M20 - a failure raised after an await is also recorded
    [Test]
    public async Task Job_FailureAfterAwait_IsFailed()
    {
        var jobs = new JobManager();

        string id = jobs.Start("t", async (_, _) =>
        {
            await Task.Yield();
            throw new InvalidOperationException("late boom");
        });
        JobSnapshot snap = await Within(jobs.WaitAsync(id));

        Assert.Multiple(() =>
        {
            Assert.That(snap.State, Is.EqualTo(JobState.Failed), "asynchronous failure -> failed (S3 item 2)");
            Assert.That(snap.Error, Does.Contain("late boom"), "message kept");
        });
    }

    // M23 - unknown id -> WorkspaceException(JobNotFound)
    [Test]
    public void Get_UnknownId_ThrowsJobNotFound()
    {
        var jobs = new JobManager();

        var ex = Assert.Throws<WorkspaceException>(() => jobs.Get("nope"));

        Assert.That(ex!.Error, Is.EqualTo(WorkspaceError.JobNotFound), "TestSpec M23 (S2 item 4: unknown request ids are not an error of the protocol; Get reports them)");
    }

    [Test]
    public async Task List_ReturnsEveryStartedJob_WithDistinctIds()
    {
        var jobs = new JobManager();

        string a = jobs.Start("t1", (_, _) => Task.FromResult(NoOutputs));
        string b = jobs.Start("t2", (_, _) => Task.FromResult(NoOutputs));
        await Within(Task.WhenAll(jobs.WaitAsync(a), jobs.WaitAsync(b)));

        Assert.Multiple(() =>
        {
            Assert.That(a, Is.Not.EqualTo(b), "MCP Tasks: task ids are unique");
            Assert.That(jobs.List().Select(s => s.JobId), Is.EquivalentTo(new[] { a, b }), "List returns both jobs");
        });
    }

    #endregion

    #region JobManager.Cancel

    // M21 - Cancel on a working job cancels its token, state Cancelled; second Cancel false; Cancel("nope") false
    [Test]
    public async Task Cancel_WorkingJob_SignalsToken_StateCancelled_SecondCancelFalse()
    {
        var jobs = new JobManager();
        var started = new TaskCompletionSource<CancellationToken>();

        string id = jobs.Start("t", async (_, ct) =>
        {
            started.SetResult(ct);
            await Task.Delay(Timeout.Infinite, ct);
            return NoOutputs;
        });
        CancellationToken token = await Within(started.Task);
        bool first = jobs.Cancel(id);
        JobSnapshot snap = await Within(jobs.WaitAsync(id));
        bool second = jobs.Cancel(id);

        Assert.Multiple(() =>
        {
            Assert.That(first, Is.True, "INV-8: Cancel returns true once, for a working job (S2 item 1)");
            Assert.That(token.IsCancellationRequested, Is.True, "cooperative: the job's CancellationToken is signalled (S4 item 3)");
            Assert.That(snap.State, Is.EqualTo(JobState.Cancelled), "terminal state Cancelled");
            Assert.That(second, Is.False, "second Cancel is ignored (S2 item 3: processing already completed)");
            Assert.That(jobs.Get(id).State, Is.EqualTo(JobState.Cancelled), "state unchanged by the second Cancel");
            Assert.That(jobs.Cancel("nope"), Is.False, "S2 item 4: unknown request id is ignored");
        });
    }

    // M21 - Cancel on a completed job is false and the state stays Completed
    [Test]
    public async Task Cancel_CompletedJob_IsIgnored()
    {
        var jobs = new JobManager();

        string id = jobs.Start("t", (_, _) => Task.FromResult(NoOutputs));
        await Within(jobs.WaitAsync(id));
        bool cancelled = jobs.Cancel(id);

        Assert.Multiple(() =>
        {
            Assert.That(cancelled, Is.False, "S2 items 3-4: a cancel for an already completed request is ignored");
            Assert.That(jobs.Get(id).State, Is.EqualTo(JobState.Completed), "state stays Completed");
        });
    }

    // S6 - the work finishes just before Cancel arrives: race handled gracefully (S2 item 4)
    [Test]
    public async Task Cancel_RacingWithCompletion_IsGraceful()
    {
        var jobs = new JobManager();

        for (int i = 0; i < 50; i++)
        {
            string id = jobs.Start("race", (_, _) => Task.FromResult(NoOutputs));
            await Within(jobs.WaitAsync(id));
            Assert.Multiple(() =>
            {
                Assert.That(jobs.Cancel(id), Is.False, "S2 item 4: both parties must handle the race gracefully; late cancel -> false");
                Assert.That(jobs.Get(id).State, Is.EqualTo(JobState.Completed), "terminal state is immutable (INV-6)");
            });
        }
    }

    #endregion

    #region IJobProgress.Report

    // M22 - reports 10, 20, 15, 20, 30 (total 100): recorded 10, 20, 30; a non-increasing report is ignored incl. its message
    [Test]
    public async Task Progress_IsStrictlyIncreasing_NonIncreasingIgnored()
    {
        var jobs = new JobManager();
        var step = new SemaphoreSlim(0);
        var proceed = new SemaphoreSlim(0);
        var seen = new List<JobProgress?>();
        IJobProgress? captured = null;

        string id = jobs.Start("t", async (p, _) =>
        {
            captured = p;
            (double, string)[] reports = { (10, "m10"), (20, "m20"), (15, "m15"), (20, "m20b"), (30, "m30") };
            foreach ((double v, string m) in reports)
            {
                p.Report(v, 100, m);
                step.Release();
                await proceed.WaitAsync();
            }
            return NoOutputs;
        });
        for (int i = 0; i < 5; i++)
        {
            await step.WaitAsync(Patience);
            seen.Add(jobs.Get(id).Progress);
            proceed.Release();
        }
        JobSnapshot done = await Within(jobs.WaitAsync(id));

        Assert.Multiple(() =>
        {
            Assert.That(seen.Select(s => s!.Progress), Is.EqualTo(new[] { 10.0, 20.0, 20.0, 20.0, 30.0 }),
                "S1 item 3: 'progress MUST increase with each notification'; 15 and the repeated 20 are not recorded");
            Assert.That(seen.Select(s => s!.Message), Is.EqualTo(new[] { "m10", "m20", "m20", "m20", "m30" }),
                "message of the last ACCEPTED report is kept");
            Assert.That(seen.All(s => s!.Total == 100), Is.True, "total as reported (S1 item 2)");
            Assert.That(done.Progress!.Progress, Is.EqualTo(30), "final recorded progress");
        });

        // report after completion is ignored (S1 item 4: notifications MUST stop after completion)
        captured!.Report(99, 100, "late");
        Assert.That(jobs.Get(id).Progress!.Progress, Is.EqualTo(30), "S1 item 4: a report after completion is ignored");
    }

    // M22 - Total may be null; fractional values are allowed (S1 items 2-3)
    [Test]
    public async Task Progress_TotalOptional_FractionalAllowed()
    {
        var jobs = new JobManager();
        var reported = new TaskCompletionSource();
        var release = new TaskCompletionSource();

        string id = jobs.Start("t", async (p, _) =>
        {
            p.Report(0.25);
            reported.SetResult();
            await release.Task;
            return NoOutputs;
        });
        await Within(reported.Task);
        JobProgress? progress = jobs.Get(id).Progress;
        release.SetResult();
        await Within(jobs.WaitAsync(id));

        Assert.Multiple(() =>
        {
            Assert.That(progress, Is.Not.Null, "progress recorded");
            Assert.That(progress!.Progress, Is.EqualTo(0.25), "S1 item 3: progress and total MAY be floating point");
            Assert.That(progress.Total, Is.Null, "S1 item 4: total is omitted when unknown");
            Assert.That(progress.Message, Is.Null, "message is optional (S1 item 2)");
        });
    }

    [Test]
    public async Task Job_WithoutReports_HasNoProgress()
    {
        var jobs = new JobManager();

        string id = jobs.Start("t", (_, _) => Task.FromResult(NoOutputs));
        JobSnapshot snap = await Within(jobs.WaitAsync(id));

        Assert.That(snap.Progress, Is.Null, "S1 item 4: a server may choose not to send any progress");
    }

    #endregion

    #region Retention (injected clock)

    // M24 - retention 10 min: terminal job readable at 9 min, JobNotFound after 10 min; a Working job is never evicted
    [Test]
    public async Task Retention_TerminalJobEvictedAfterTtl_WorkingJobNever()
    {
        var clock = new ManualTimeProvider(new DateTimeOffset(2026, 12, 23, 10, 0, 0, TimeSpan.Zero));
        var jobs = new JobManager(clock, TimeSpan.FromMinutes(10));
        var release = new TaskCompletionSource();

        string finished = jobs.Start("done", (_, _) => Task.FromResult(NoOutputs));
        await Within(jobs.WaitAsync(finished));
        string working = jobs.Start("held", async (_, _) => { await release.Task; return NoOutputs; });

        JobSnapshot snap = jobs.Get(finished);
        clock.Advance(TimeSpan.FromMinutes(9));
        JobSnapshot at9 = jobs.Get(finished);
        clock.Advance(TimeSpan.FromMinutes(1) + TimeSpan.FromSeconds(1));
        var gone = Assert.Throws<WorkspaceException>(() => jobs.Get(finished));
        clock.Advance(TimeSpan.FromHours(2));
        JobSnapshot stillWorking = jobs.Get(working);
        release.SetResult();
        await Within(jobs.WaitAsync(working));

        Assert.Multiple(() =>
        {
            Assert.That(snap.CreatedAt, Is.EqualTo(new DateTimeOffset(2026, 12, 23, 10, 0, 0, TimeSpan.Zero)), "CreatedAt comes from the injected clock");
            Assert.That(snap.FinishedAt, Is.EqualTo(new DateTimeOffset(2026, 12, 23, 10, 0, 0, TimeSpan.Zero)), "FinishedAt comes from the injected clock");
            Assert.That(at9.State, Is.EqualTo(JobState.Completed), "S3 item 4 (TTL): still readable at 9 min of a 10 min retention");
            Assert.That(gone!.Error, Is.EqualTo(WorkspaceError.JobNotFound), "evicted after the retention has elapsed");
            Assert.That(stillWorking.State, Is.EqualTo(JobState.Working), "a Working job is never evicted");
            Assert.That(jobs.List().Select(s => s.JobId), Does.Not.Contain(finished), "List omits the evicted job");
        });
    }

    #endregion

    #region Concurrency

    // S2 - 4 concurrent jobs complete independently
    [Test]
    public async Task ConcurrentJobs_CompleteIndependently()
    {
        var jobs = new JobManager();
        var gates = Enumerable.Range(0, 4).Select(_ => new TaskCompletionSource()).ToArray();

        string[] ids = gates.Select((g, i) => jobs.Start("job" + i, async (p, _) =>
        {
            p.Report(i + 1);
            await g.Task;
            return new[] { new FileHandle($"o{i}.txt", i, new string('0', 64)) };
        })).ToArray();
        gates[2].SetResult();
        JobSnapshot third = await Within(jobs.WaitAsync(ids[2]));
        bool othersWorking = ids.Where((_, i) => i != 2).All(id => jobs.Get(id).State == JobState.Working);
        foreach (var g in gates) g.TrySetResult();
        JobSnapshot[] all = await Within(Task.WhenAll(ids.Select(id => jobs.WaitAsync(id))));

        Assert.Multiple(() =>
        {
            Assert.That(third.State, Is.EqualTo(JobState.Completed), "job 2 completed on its own");
            Assert.That(othersWorking, Is.True, "the other jobs were unaffected while job 2 finished");
            Assert.That(all.Select(s => s.State), Is.All.EqualTo(JobState.Completed), "all four complete");
            Assert.That(all.Select(s => s.Outputs.Single().Path), Is.EqualTo(new[] { "o0.txt", "o1.txt", "o2.txt", "o3.txt" }), "outputs are not mixed up");
            Assert.That(all.Select(s => s.Progress!.Progress), Is.EqualTo(new[] { 1.0, 2.0, 3.0, 4.0 }), "progress is per job");
        });
    }

    #endregion

    #region Null outputs (S10; defect D5)

    // S10 - JobSnapshot.Outputs is declared non-nullable (TestSpec section 2) and M19 says it equals the handles the
    // work returned, so a work function that returns null must still leave an *empty* list: a consumer of job_status
    // reads Outputs.Count without a null check, and the result is serialized into a tool payload.
    [Test]
    public async Task Job_ThatReturnsNullOutputs_CompletesWithAnEmptyList()
    {
        var jobs = new JobManager();

        string id = jobs.Start("sloppy", (_, _) => Task.FromResult<IReadOnlyList<FileHandle>>(null!));
        JobSnapshot done = await Within(jobs.WaitAsync(id));

        Assert.Multiple(() =>
        {
            Assert.That(done.State, Is.EqualTo(JobState.Completed), "the work returned normally, so the job completed");
            Assert.That(done.Outputs, Is.Not.Null, "D5: Outputs is non-nullable; a consumer must never get a NullReferenceException");
            Assert.That(done.Outputs, Is.Empty, "no handles were returned, so the list is empty");
            Assert.That(jobs.List().Single().Outputs, Is.Empty, "job_list reports the same");
        });
    }

    #endregion
}
