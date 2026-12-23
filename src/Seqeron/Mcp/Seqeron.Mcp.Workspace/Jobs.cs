namespace Seqeron.Mcp.Workspace;

// Research-grade, alpha, not for clinical or diagnostic use.

/// <summary>Terminal and non-terminal job states; same names as the MCP Tasks states (working, completed, failed, cancelled).</summary>
public enum JobState
{
    /// <summary>Running; the only non-terminal state.</summary>
    Working,
    /// <summary>The work returned normally.</summary>
    Completed,
    /// <summary>The work threw (other than cancellation).</summary>
    Failed,
    /// <summary>The work stopped after a cancellation request.</summary>
    Cancelled,
}

/// <summary>Last accepted progress report (MCP progress notification: progress, optional total, optional message).</summary>
public sealed record JobProgress(double Progress, double? Total, string? Message);

/// <summary>Point-in-time view of a job. <see cref="Outputs"/> is never null: a work function that returns null is
/// recorded as having produced no handles.</summary>
public sealed record JobSnapshot(string JobId, string Tool, JobState State, JobProgress? Progress,
    IReadOnlyList<FileHandle> Outputs, string? Error, DateTimeOffset CreatedAt, DateTimeOffset? FinishedAt);

/// <summary>Progress sink handed to the work of a job.</summary>
public interface IJobProgress
{
    /// <summary>
    /// Reports progress. A report whose value is not finite, is negative or is not greater than the last accepted one is
    /// ignored, as is any report after the job finished (MCP specification, Progress: values MUST increase, notifications
    /// MUST stop after completion).
    /// </summary>
    void Report(double progress, double? total = null, string? message = null);
}

/// <summary>
/// In-process manager of long-running jobs that are started, polled and cancelled through ordinary tools (they work with every
/// MCP client; the MCP Tasks extension is experimental in the SDK, so it is not built on). Cancellation is cooperative: it
/// signals the job's <see cref="CancellationToken"/>; cancelling an unknown or finished job is ignored (MCP specification,
/// Cancellation: a receiver MAY ignore, and both sides MUST handle the completion race); terminal states never change.
/// Finished jobs are evicted after a retention period (MCP Tasks: result TTL).
/// <para>Sources: MCP specification 2026-07-28 Progress and Cancellation; MCP Tasks overview; ModelContextProtocol C# SDK
/// v1.0.0 docs. See docs/Evidence/MCP-WORKSPACE-001-Evidence.md. The default retention is a non-semantic default (assumption A1).</para>
/// <para>Research-grade, alpha, not for clinical or diagnostic use.</para>
/// </summary>
public sealed class JobManager
{
    private static readonly TimeSpan DefaultRetention = TimeSpan.FromHours(1);

    private readonly TimeProvider _clock;
    private readonly TimeSpan _retention;
    private readonly object _gate = new();
    private readonly Dictionary<string, Job> _jobs = new(StringComparer.Ordinal);
    private long _sequence;

    /// <summary>Creates a manager; <paramref name="clock"/> and <paramref name="retention"/> exist for deterministic retention.</summary>
    public JobManager(TimeProvider? clock = null, TimeSpan? retention = null)
    {
        _clock = clock ?? TimeProvider.System;
        _retention = retention ?? DefaultRetention;
    }

    /// <summary>Starts <paramref name="work"/> on the thread pool and returns the job id immediately.</summary>
    public string Start(string tool, Func<IJobProgress, CancellationToken, Task<IReadOnlyList<FileHandle>>> work)
    {
        ArgumentException.ThrowIfNullOrEmpty(tool);
        ArgumentNullException.ThrowIfNull(work);

        var job = new Job(Guid.NewGuid().ToString("N"), tool, _clock.GetUtcNow());
        lock (_gate)
        {
            EvictExpired();
            job.Order = _sequence++;
            _jobs[job.Id] = job;
        }
        _ = Task.Run(() => Run(job, work));
        return job.Id;
    }

    /// <summary>Current snapshot of a job.</summary>
    /// <exception cref="WorkspaceException"><see cref="WorkspaceError.JobNotFound"/>.</exception>
    public JobSnapshot Get(string jobId) => Find(jobId).Snapshot();

    /// <summary>Snapshots of all retained jobs, oldest first.</summary>
    public IReadOnlyList<JobSnapshot> List()
    {
        Job[] jobs;
        lock (_gate)
        {
            EvictExpired();
            jobs = _jobs.Values.OrderBy(j => j.Order).ToArray();
        }
        return jobs.Select(j => j.Snapshot()).ToList();
    }

    /// <summary>Signals a working job; true only when this call signalled it (false for unknown, finished or already signalled jobs).</summary>
    public bool Cancel(string jobId)
    {
        Job? job;
        lock (_gate)
        {
            EvictExpired();
            _jobs.TryGetValue(jobId ?? string.Empty, out job);
        }
        return job is not null && job.RequestCancel();
    }

    /// <summary>Completes when the job reaches a terminal state.</summary>
    public async Task<JobSnapshot> WaitAsync(string jobId, CancellationToken ct = default)
    {
        Job job = Find(jobId);
        await job.Done.Task.WaitAsync(ct).ConfigureAwait(false);
        return job.Snapshot();
    }

    private Job Find(string jobId)
    {
        lock (_gate)
        {
            EvictExpired();
            if (jobId is not null && _jobs.TryGetValue(jobId, out Job? job)) return job;
        }
        throw new WorkspaceException(WorkspaceError.JobNotFound, "No job with that id (unknown, or finished and past its retention period).");
    }

    // Called under _gate.
    private void EvictExpired()
    {
        DateTimeOffset now = _clock.GetUtcNow();
        foreach (string id in _jobs.Where(kv => kv.Value.IsExpired(now, _retention)).Select(kv => kv.Key).ToList())
            _jobs.Remove(id);
    }

    private async Task Run(Job job, Func<IJobProgress, CancellationToken, Task<IReadOnlyList<FileHandle>>> work)
    {
        try
        {
            IReadOnlyList<FileHandle> outputs = await work(job, job.Token).ConfigureAwait(false);
            // JobSnapshot.Outputs is non-nullable and is serialized into a job_status payload, so a work function that
            // returns null still leaves an empty list instead of a NullReferenceException in the consumer.
            job.Finish(JobState.Completed, outputs ?? Array.Empty<FileHandle>(), null, _clock.GetUtcNow());
        }
        catch (OperationCanceledException) when (job.Token.IsCancellationRequested)
        {
            job.Finish(JobState.Cancelled, Array.Empty<FileHandle>(), null, _clock.GetUtcNow());
        }
        catch (Exception e)
        {
            job.Finish(JobState.Failed, Array.Empty<FileHandle>(), e.Message, _clock.GetUtcNow());
        }
    }

    private sealed class Job : IJobProgress
    {
        private readonly object _lock = new();
        private readonly CancellationTokenSource _cts = new();
        private JobState _state = JobState.Working;
        private JobProgress? _progress;
        private IReadOnlyList<FileHandle> _outputs = Array.Empty<FileHandle>();
        private string? _error;
        private DateTimeOffset? _finishedAt;
        private bool _cancelRequested;

        internal Job(string id, string tool, DateTimeOffset createdAt)
        {
            Id = id;
            Tool = tool;
            CreatedAt = createdAt;
        }

        internal string Id { get; }
        internal string Tool { get; }
        internal DateTimeOffset CreatedAt { get; }
        internal long Order { get; set; }
        internal CancellationToken Token => _cts.Token;
        internal TaskCompletionSource Done { get; } = new(TaskCreationOptions.RunContinuationsAsynchronously);

        public void Report(double progress, double? total = null, string? message = null)
        {
            if (!double.IsFinite(progress) || progress < 0) return;
            lock (_lock)
            {
                if (_state != JobState.Working) return;
                if (_progress is not null && progress <= _progress.Progress) return;
                _progress = new JobProgress(progress, total, message);
            }
        }

        internal bool RequestCancel()
        {
            lock (_lock)
            {
                if (_state != JobState.Working || _cancelRequested) return false;
                _cancelRequested = true;
                _cts.Cancel();
            }
            return true;
        }

        internal void Finish(JobState state, IReadOnlyList<FileHandle> outputs, string? error, DateTimeOffset at)
        {
            lock (_lock)
            {
                if (_state != JobState.Working) return;
                _state = state;
                _outputs = outputs;
                _error = error;
                _finishedAt = at;
                _cts.Dispose();
            }
            Done.TrySetResult();
        }

        internal bool IsExpired(DateTimeOffset now, TimeSpan retention)
        {
            lock (_lock) return _finishedAt is { } finished && now - finished >= retention;
        }

        internal JobSnapshot Snapshot()
        {
            lock (_lock) return new JobSnapshot(Id, Tool, _state, _progress, _outputs, _error, CreatedAt, _finishedAt);
        }
    }
}
