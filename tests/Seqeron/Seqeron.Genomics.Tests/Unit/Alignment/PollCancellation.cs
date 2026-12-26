namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// The deterministic cancellation seam of the B09 tests (audit A5-4): instead of cancelling a running call after a wall-clock delay (which lands in another stage under CPU load), the call runs ONCE with a token that
/// is cancelled AT the n-th poll of <see cref="AlignmentCancellation"/> made by the named method (the probe of <see cref="AlignmentCancellation.OnPollSite"/> runs at the start of every poll of the calling
/// flow, worker threads included). The call must then stop with <see cref="OperationCanceledException"/>: "polled inside X" (the cancelling poll is made by the named method), "mid-run" (n &gt;= 2 means rows /
/// iterations were already done) and "no partial result" are asserted without a sleep, a thread or a time bound.
/// The poll site is compile-time information (<c>File.Member</c>), NOT a stack walk (B09 F580): a stack trace holds only the frames the JIT left, and tiered compilation inlines the probe, the poll and
/// small pollers into each other once they are hot, so a test that looked for a method name in the stack failed in some runs of a large assembly and matched test method names in others.
/// </summary>
internal static class PollCancellation
{
    /// <summary>
    /// Runs <paramref name="work"/> with the token cancelled at the <paramref name="nth"/> poll made by <paramref name="pollInside"/> (any poll when null). A poll site is <c>SourceFileName.Member</c>
    /// (<c>".ctor"</c> for a constructor, the enclosing method for a local function or lambda); <paramref name="pollInside"/> is the member, preceded by (the last parts of) the file name where the member name alone is
    /// not telling. Returns the site of the cancelling poll.
    /// </summary>
    public static string CancelInside(Func<CancellationToken, object?> work, string? pollInside = null, int nth = 3)
    {
        using var cts = new CancellationTokenSource();
        int matching = 0, total = 0;
        string? firing = null;
        OperationCanceledException? caught = null;
        using (AlignmentCancellation.OnPollSite((member, file) =>
        {
            Interlocked.Increment(ref total);
            if (cts.IsCancellationRequested)
                return;
            string site = Path.GetFileNameWithoutExtension(file) + "." + member;
            if (pollInside is not null && !IsSite(site, pollInside))
                return;
            if (Interlocked.Increment(ref matching) == nth)
            {
                firing = site;        // the poll that requests the cancellation: the call must observe it
                cts.Cancel();
            }
        }))
        {
            try
            {
                work(cts.Token);
            }
            catch (OperationCanceledException ex)
            {
                caught = ex;
            }
        }

        Assert.That(caught, Is.Not.Null, pollInside is null ? $"the call finished although the token was cancelled at poll {nth} ({total} polls)" : $"the call finished: only {matching} polls inside {pollInside} ran ({total} polls in all), the token is cancelled at the {nth}th");
        return firing ?? string.Empty;
    }

    /// <summary>Whether the poll site <paramref name="site"/> (<c>File.Member</c>) is the one <paramref name="pollInside"/> names: the whole site or a suffix of it that starts at a '.' (no substring matches).</summary>
    public static bool IsSite(string site, string pollInside) =>
        site.Equals(pollInside, StringComparison.Ordinal) || site.EndsWith("." + pollInside, StringComparison.Ordinal);

    /// <summary>The call with an already cancelled token: it must throw <see cref="OperationCanceledException"/> before doing the work (no poll of the named method is needed).</summary>
    public static void PreCancelled(Func<CancellationToken, object?> work) =>
        Assert.Catch<OperationCanceledException>(() => work(new CancellationToken(true)));
}
