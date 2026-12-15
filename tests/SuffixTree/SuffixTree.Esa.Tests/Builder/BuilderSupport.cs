using System.Collections.Concurrent;
using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>What the tests of the public builder (work package S2.12) share: the text, the reference containers, and the check of what a build leaves.</summary>
internal static class BuilderSupport
{
    /// <summary>A text of 2,700 symbols with a run of a (an LCP that needs the wider widths of the tests' tuning) that every test of the package builds.</summary>
    internal static readonly string Text = StringFamilies.RandomDna(1500, 11) + new string('A', 300) + StringFamilies.RandomDna(900, 12);

    private static readonly ConcurrentDictionary<string, byte[]> s_reference = new();

    /// <summary>The container of an uninterrupted build by the internal builder, with the default sizes, the oracle of every test here (the same bytes whatever the options of the build: threads, tunings, resume).</summary>
    internal static byte[] Reference(string text, bool psi = true, bool rmq = false, ChildCodec? codec = null)
    {
        string key = $"{text.GetHashCode(StringComparison.Ordinal)}-{text.Length}-{psi}-{rmq}-{codec}";
        return s_reference.GetOrAdd(key, _ =>
        {
            using var c = new ResumeCase(text);
            SesaBuilder.Build(c.Input, c.Target, new SesaBuildOptions { Threads = 2, IncludePsi = psi, IncludeRmq = rmq, ChildCodec = codec, Fsync = false, MeasureRss = false });
            return ReadAll(c.Target);
        });
    }

    internal static byte[] ReadAll(string path)
    {
        using var fs = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.ReadWrite | FileShare.Delete);
        var bytes = new byte[fs.Length];
        fs.ReadExactly(bytes);
        return bytes;
    }

    internal static string[] Names(string directory) => [.. Directory.GetFileSystemEntries(directory).Select(Path.GetFileName).Order(StringComparer.Ordinal)!];

    /// <summary>The name and the length of every entry of a directory tree, in order (what "nothing of the other build was touched" compares).</summary>
    internal static string Snapshot(string directory)
    {
        var sb = new StringBuilder();
        foreach (string path in Directory.GetFileSystemEntries(directory, "*", SearchOption.AllDirectories).Order(StringComparer.Ordinal))
        {
            sb.Append(Path.GetRelativePath(directory, path)).Append(' ').Append(Directory.Exists(path) ? "dir" : new FileInfo(path).Length.ToString(System.Globalization.CultureInfo.InvariantCulture)).Append('\n');
        }
        return sb.ToString();
    }

    /// <summary>A build that ended (or failed, or was cancelled) without resume left nothing but, perhaps, the target.</summary>
    internal static void AssertNothingLeft(string label, ResumeCase c, bool targetMayExist = false, string? scratchDirectory = null)
    {
        if (!targetMayExist) Assert.That(File.Exists(c.Target), Is.False, $"{label}: a target was published");
        Assert.That(File.Exists(c.Tmp), Is.False, $"{label}: the temporary file is left");
        Assert.That(Directory.Exists(c.Scratch), Is.False, $"{label}: the scratch directory is left");
        Assert.That(File.Exists(c.Lock), Is.False, $"{label}: the lock file is left");
        Assert.That(Names(c.OutDir).Where(e => !targetMayExist || e != Path.GetFileName(c.Target)), Is.Empty, $"{label}: something is left in the output directory");
        if (scratchDirectory is not null) Assert.That(Directory.GetFileSystemEntries(scratchDirectory), Is.Empty, $"{label}: something is left in the scratch directory");
        ProcFds.AssertClosed(label, [c.Input, c.Target, c.Tmp, c.Lock], [c.Scratch, c.Target + ".tmp.in"]);
        Assert.That(ProcMaps.Contains(c.Tmp) ?? false, Is.False, $"{label}: the temporary file is still mapped");
    }

    /// <summary>The names that a build with Resume that failed leaves: the temporary file and the scratch directory (and the target if there was one), never the lock.</summary>
    internal static string[] ResumableLeftovers(ResumeCase c) => Names(c.OutDir);

    /// <summary>Waits without a test method calling Thread.Sleep (the hooks of the tests hold a build for a stated time).</summary>
    internal static void Pause(int milliseconds) => Thread.Sleep(milliseconds);

    internal static string Describe(Exception? e) => e is null ? "no exception" : $"{e.GetType().Name}: {e.Message}";

    /// <summary>Runs a build and returns what it threw.</summary>
    internal static Exception? Run(Action build)
    {
        try
        {
            build();
            return null;
        }
        catch (Exception e)
        {
            return e;
        }
    }

    internal static EsaBuildOptions Quick(Func<EsaBuildOptions, EsaBuildOptions>? change = null)
    {
        var options = new EsaBuildOptions { Threads = 2, Fsync = false };
        return change is null ? options : change(options);
    }
}

/// <summary>
/// The public builder's own part with the internal builder (work package S2.12b, item 1c): <c>EsaIndexBuilder.ToInternal</c> makes the options of the internal builder of the options of the caller, the internal builder builds, <c>EsaIndexBuilder.ToResult</c> makes the
/// result: the two pure functions that <c>EsaIndexBuilder.Build</c> itself calls, with a tuning and the hooks of the internal builder in between (the first version of the package reached them through a seam in the public builder). What this does not run is the validation of
/// the public call and its order; the tests of the public call (<c>Build</c> at the default tunings) pin those.
/// </summary>
internal static class MappedBuild
{
    internal static EsaBuildResult Run(IIndexInput input, string target, EsaBuildOptions? options = null, IProgress<EsaBuildProgress>? progress = null, CancellationToken cancellation = default, Func<SesaBuildOptions, SesaBuildOptions>? tune = null, Action<SesaBuildResult>? observe = null, TimeSpan? progressInterval = null)
    {
        long start = System.Diagnostics.Stopwatch.GetTimestamp();
        SesaBuildOptions mapped = EsaIndexBuilder.ToInternal(options ?? new EsaBuildOptions(), progress, start, cancellation);
        if (progress is not null && progressInterval is { } interval) mapped = mapped with { Progress = new EsaIndexBuilder.ProgressSink(progress, start, interval).Report };
        if (tune is not null) mapped = tune(mapped);
        SesaBuildResult built = SesaBuilder.Build(input, target, mapped);
        observe?.Invoke(built);
        return EsaIndexBuilder.ToResult(built);
    }
}

/// <summary>A progress callback that records what it is given and runs a function at every report (the way a test holds a build at a phase boundary, fails it there, or cancels it there).</summary>
internal sealed class RecordingProgress(Action<EsaBuildProgress>? onReport = null) : IProgress<EsaBuildProgress>
{
    private readonly ConcurrentQueue<(EsaBuildProgress Report, int Thread)> _reports = new();

    internal IReadOnlyList<EsaBuildProgress> Reports => [.. _reports.Select(r => r.Report)];

    internal IReadOnlyList<int> Threads => [.. _reports.Select(r => r.Thread)];

    public void Report(EsaBuildProgress value)
    {
        _reports.Enqueue((value, Environment.CurrentManagedThreadId));
        onReport?.Invoke(value);
    }
}
