using System.Diagnostics;
using Microsoft.Win32.SafeHandles;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa;

/// <summary>
/// Builds the container of a suffix index (the file that <see cref="SuffixIndexFactory.OpenIndex"/> and <see cref="SuffixIndexFactory.Open"/> open; ADR-005 section 7.3, work package S2.12): from a text file, a FASTA file, a stream or memory, in bounded memory
/// (RssAnon at most 320 MB at every length with four threads; the working files are on the disk, about 12 bytes per letter at the peak), up to 4,294,967,292 letters (<see cref="IndexLimits.MaxContainer4"/>).
/// <para><b>What a build does.</b> It takes the lock of the target (<c>&lt;target&gt;.lock</c>) before it creates, deletes or writes anything, writes the container into <c>&lt;target&gt;.tmp</c> (its working files are in <c>&lt;target&gt;.tmp.d</c> beside the target, or all of them, the copy of a stream and the
/// record table of a FASTA file included, in the scratch directory when <see cref="EsaBuildOptions.ScratchDirectory"/> names one), forces it to storage, and renames it over the target: <b>the target is either the complete container of this build or what it was before</b>, whatever happens to the process. A build that fails or is cancelled removes
/// everything it made and leaves the target alone.</para>
/// <para><b>Two builds of one target.</b> The second one is refused with an <see cref="IOException"/> that names the target and the lock, before it has touched any file (the files of the other build's input, the copy of a stream and the record table of a FASTA file, included), whether the other build runs in this process or in another and whether either of them resumes. A lock file
/// that a killed process left is only a name: it does not block the next build. The file is removed by the build that owns it, while it still holds it; a builder that opens the name in that instant, or finds that a third party has made the name again, proves with a token (the last-write time that it sets through its handle and reads through the name) that the name is its own file and otherwise opens it again, so that no two builds of one target hold the lock at once (before work package S2.12c they could under hot contention, and one of them then wrote through a mapping of a file that the other had truncated: the process died). What no lock file survives is something that is not a build removing or replacing the name of a lock that is held (a person, a tool that cleans a temporary directory): two builds of one target can then run at once, a build that loses its temporary container or its scratch ends with an <see cref="IOException"/>, and two builds that write the same files at the same moment can end the process.</para>
/// <para><b>Threads.</b> <see cref="EsaBuildOptions.Threads"/> is an upper bound: the memory of the build (RssAnon at most 320 MB at every length) is the invariant, and the builder uses fewer workers than asked when the memory bound allows fewer (<see cref="EsaBuildResult.ThreadsUsed"/> says how many workers ran in parallel in the busiest phase: what the stages started, which is neither the value asked for nor the figure of the rule). No value but one below 1 is refused,
/// and the container is the same bytes whatever the value.</para>
/// <para><b>Failure.</b> An argument that cannot be used is refused before any file of the build is made (<see cref="ArgumentNullException"/>, <see cref="ArgumentException"/>, <see cref="ArgumentOutOfRangeException"/> by the name of the parameter: <c>input</c>, <c>target</c> or <c>options</c>;
/// a text above <see cref="IndexLimits.MaxContainer4"/> letters is a <see cref="NotSupportedException"/> that names the limit; a missing input file is a <see cref="FileNotFoundException"/>). A disk that is too small is an <see cref="IOException"/> before the long phases begin,
/// where the space can be reserved. An input that breaks the grammar of FASTA is an <see cref="InvalidDataException"/> that names the line and the byte. A token that is cancelled is an <see cref="OperationCanceledException"/>.</para>
/// </summary>
public static class EsaIndexBuilder
{
    /// <summary>The least time between two reports of the progress inside a phase (four a second).</summary>
    internal static readonly TimeSpan ReportInterval = TimeSpan.FromMilliseconds(250);

    /// <summary>
    /// Builds the container of <paramref name="input"/> at <paramref name="target"/>. The call runs on the calling thread (which is one of the workers of the parallel phases) and returns when the container is published; nothing runs after it returns.
    /// <para><b>Progress.</b> The builder calls <see cref="IProgress{T}.Report"/> of <paramref name="progress"/> on the calling thread, one call at a time, and never after <c>Build</c> has returned or thrown; the contract of the reports (the phases, the fractions, what an exception of the callback does) is on <see cref="EsaBuildProgress"/>.
    /// A null callback costs nothing. <b>That contract is about the calls of <c>Report</c>.</b> A <see cref="Progress{T}"/> posts its callback to the <see cref="SynchronizationContext"/> that was current when it was made, so a callback may run after <c>Build</c> has returned: that is what <c>Progress&lt;T&gt;</c> is for. The recommended pattern
    /// for a program with a user interface: make the <c>Progress&lt;T&gt;</c> on the user interface thread, run the build on another thread, and await it: <c>var progress = new Progress&lt;EsaBuildProgress&gt;(report); EsaBuildResult result = await Task.Run(() =&gt; EsaIndexBuilder.Build(input, target, options, progress, token));</c>.
    /// A synchronous <see cref="IProgress{T}"/> of the caller's own runs on the builder's thread, and must not block: the build waits for it.</para>
    /// <para><b>Cancellation.</b> The token is looked at before anything is created, at every boundary of a phase and every hook of the build, before every 1 MiB block that the two passes over the input read, and at every block, bucket or chunk of the loops of the phases that sort and scan
    /// (the latency of a request is the time of the longest stretch between two looks: ADR-005 section 7.3 as built has the figure per phase at 10^8 letters). A cancelled build throws <see cref="OperationCanceledException"/> whose <see cref="OperationCanceledException.CancellationToken"/> is
    /// <paramref name="cancellation"/>, after the cleanup of a failed build: the temporary container, the working files, the copy of a stream and the lock are removed, and nothing is published; a container that is at the target is not touched. <b>With <see cref="EsaBuildOptions.Resume"/></b> a cancelled
    /// build leaves what a failed build leaves: the temporary container and the working directory with the record of the phases that are complete, so that the next call continues (the lock and the copy of a stream are removed); to discard it, build the same target without <see cref="EsaBuildOptions.Resume"/> or delete the files
    /// (see <see cref="EsaBuildOptions.Resume"/>). A token that is cancelled before the call throws before anything is created.
    /// A request that comes after the container is published is ignored: the build returns its result.</para>
    /// </summary>
    /// <param name="input">Where the text comes from; made by <see cref="IIndexInput"/>.</param>
    /// <param name="target">The container file to make. Its directory must exist. An existing file of that name is replaced when, and only when, the build succeeds.</param>
    /// <param name="options">The options; null is <see cref="EsaBuildOptions"/> with its defaults.</param>
    /// <param name="progress">Receives the reports of the build; null reports nothing.</param>
    /// <param name="cancellation">Cancels the build.</param>
    /// <returns>What the build made and cost.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="input"/> or <paramref name="target"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="target"/> is empty, names a directory or a file that is the input, or its directory does not exist; <paramref name="input"/> is not an input that <see cref="IIndexInput"/> made; the options name a scratch directory that does not exist, is a file or cannot be written to, or ask for a combination that the builder does not make (<see cref="EsaBuildOptions.IncludeRmq"/> or a stream input with <see cref="EsaBuildOptions.Resume"/>; a stream input without <see cref="EsaBuildOptions.ScratchDirectory"/>).</exception>
    /// <exception cref="ArgumentOutOfRangeException"><see cref="EsaBuildOptions.Threads"/> is below 1 or <see cref="EsaBuildOptions.ChildCodec"/> is not a member of <see cref="EsaChildCodec"/>.</exception>
    /// <exception cref="FileNotFoundException">The input file does not exist.</exception>
    /// <exception cref="NotSupportedException">The text has more than <see cref="IndexLimits.MaxContainer4"/> letters (the message names the limit), or <see cref="EsaChildCodec.Tagged"/> was asked for a text of 2^30 letters or more.</exception>
    /// <exception cref="IOException">Another build of the target holds its lock (the message names the target and the lock file); the disk has not room for the build; a file cannot be created or written.</exception>
    /// <exception cref="InvalidDataException">A FASTA input breaks its grammar (the message names the line and the byte offset).</exception>
    /// <exception cref="InvalidOperationException">The input changed between the two passes over it.</exception>
    /// <exception cref="OperationCanceledException">The token was cancelled (the cleanup is done and nothing is published).</exception>
    public static EsaBuildResult Build(IIndexInput input, string target, EsaBuildOptions? options = null, IProgress<EsaBuildProgress>? progress = null, CancellationToken cancellation = default)
    {
        long start = Stopwatch.GetTimestamp();
        ArgumentNullException.ThrowIfNull(input);
        ArgumentNullException.ThrowIfNull(target);
        options ??= new EsaBuildOptions();
        ValidateArguments(input, target, options);
        cancellation.ThrowIfCancellationRequested(); // before anything is created, and before a file is looked at
        ValidateEnvironment(input, target, options);
        return ToResult(SesaBuilder.Build(input, target, ToInternal(options, progress, start, cancellation)));
    }

    /// <summary>The options of the internal builder that a call of <see cref="Build"/> makes of the options of the caller (the part of the call that is the facade's own: the internal builder is the builder, the tests of its families call it with these options and a tuning of their own).</summary>
    /// <param name="options">The caller's options.</param>
    /// <param name="progress">The caller's callback, or null: the builder is then given no reporter.</param>
    /// <param name="start">The timestamp (<see cref="Stopwatch.GetTimestamp"/>) from which the elapsed time of the reports is counted.</param>
    /// <param name="cancellation">The caller's token.</param>
    internal static SesaBuildOptions ToInternal(EsaBuildOptions options, IProgress<EsaBuildProgress>? progress, long start, CancellationToken cancellation) => new()
    {
        Threads = options.Threads,
        Resume = options.Resume,
        Fsync = options.Fsync,
        WorkDirectory = options.ScratchDirectory,
        IncludePsi = options.IncludePsi,
        IncludeRmq = options.IncludeRmq,
        DerivedSections = DerivedOf(options),
        ChildCodec = options.ChildCodec is { } codec ? (ChildCodec)(int)codec : null,
        Cancellation = cancellation,
        Progress = progress is null ? null : new ProgressSink(progress, start, ReportInterval).Report,
    };

    /// <summary>The derived sections that the options ask for (work package S3.8).</summary>
    internal static CollectionSections DerivedOf(EsaBuildOptions options)
        => (options.IncludeDocArray ? CollectionSections.DocArray : 0) | (options.IncludeDocCount ? CollectionSections.DocCount : 0) | (options.IncludeDocBits ? CollectionSections.DocBits : 0);

    /// <summary>The rules that need no file: the form of the target, the values of the options and what the combination of input and options asks for.</summary>
    private static void ValidateArguments(IIndexInput input, string target, EsaBuildOptions options)
    {
        if (input is not IndexInputBase) throw new ArgumentException("the input is not one that IIndexInput.FromTextFile, FromFasta, FromStream or FromMemory made: the builder reads the inputs of those factories and no other", nameof(input));
        if (string.IsNullOrWhiteSpace(target)) throw new ArgumentException("the target path is empty", nameof(target));
        if (target.Contains('\0', StringComparison.Ordinal)) throw new ArgumentException("the target path holds a null character", nameof(target));
        if (target[^1] == Path.DirectorySeparatorChar || target[^1] == Path.AltDirectorySeparatorChar) throw new ArgumentException($"the target {target} ends in a directory separator: it must name the container file", nameof(target));
        if (options.Threads < 1) throw new ArgumentOutOfRangeException(nameof(options), options.Threads, $"EsaBuildOptions.Threads is {options.Threads}: it is the upper bound of the worker threads and must be at least 1 (the builder uses fewer when the memory bound allows fewer: EsaBuildResult.ThreadsUsed)");
        if (options.ChildCodec is { } codec && !Enum.IsDefined(codec)) throw new ArgumentOutOfRangeException(nameof(options), (int)codec, $"EsaBuildOptions.ChildCodec is {(int)codec}: not a member of EsaChildCodec");
        if (options.IncludeRmq && options.Resume) throw new ArgumentException("EsaBuildOptions.IncludeRmq cannot be combined with EsaBuildOptions.Resume: a resumable build does not record the RMQ section", nameof(options));
        if (DerivedOf(options) != CollectionSections.None)
        {
            string names = string.Join(" and ", DerivedLayout.KindsOf(DerivedOf(options)).Select(DerivedLayout.NameOf));
            if (options.Resume) throw new ArgumentException($"the derived sections ({names}) cannot be combined with EsaBuildOptions.Resume: a resumable build does not record them; build the container, then give it the sections with EsaDerivedSections", nameof(options));
            FastaOptions? fasta = input switch { FastaFileInput f => f.Options, StreamInput s => s.Options, _ => null };
            if (fasta?.Separator is null) throw new ArgumentException($"the derived sections ({names}) describe a separated collection: the input must be FASTA read with FastaOptions.Separator (a text file, a memory input, and a FASTA input without a separator have no documents that a section could map)", nameof(options));
        }

        if (input is StreamInput)
        {
            if (options.Resume) throw new ArgumentException("a stream input cannot be built with EsaBuildOptions.Resume: a stream cannot be read again after a failure, so there is nothing to resume from (build from a file)", nameof(options));
            if (string.IsNullOrEmpty(options.ScratchDirectory)) throw new ArgumentException("a stream input needs EsaBuildOptions.ScratchDirectory: a stream cannot be read twice, so it is read once into a clean file there, which is deleted when the build ends", nameof(options));
        }
        if (options.ScratchDirectory is { } scratch && string.IsNullOrWhiteSpace(scratch)) throw new ArgumentException("EsaBuildOptions.ScratchDirectory is empty", nameof(options));
    }

    /// <summary>The rules that look at the file system. Nothing is left that was made for them (the probe of the scratch directory is removed when it is closed).</summary>
    private static void ValidateEnvironment(IIndexInput input, string target, EsaBuildOptions options)
    {
        string full;
        try
        {
            full = Path.GetFullPath(target);
        }
        catch (Exception e) when (e is ArgumentException or NotSupportedException or PathTooLongException or IOException)
        {
            throw new ArgumentException($"the target path {target} cannot be used: {e.Message}", nameof(target), e);
        }
        if (string.IsNullOrEmpty(Path.GetFileName(full))) throw new ArgumentException($"the target {target} names no file", nameof(target));
        if (Directory.Exists(full)) throw new ArgumentException($"the target {target} is a directory: it must name the container file", nameof(target));
        string? directory = Path.GetDirectoryName(full);
        if (directory is null || !Directory.Exists(directory)) throw new ArgumentException($"the directory of the target {target} does not exist", nameof(target));
        CheckInput(input, full, target);
        CheckScratchDirectory(options);
    }

    private static void CheckInput(IIndexInput input, string fullTarget, string target)
    {
        string? path = input switch { TextFileInput t => t.Path, FastaFileInput f => f.Path, _ => null };
        if (path is null) return;
        if (!File.Exists(path)) throw new FileNotFoundException($"the input file {path} does not exist", path);
        StringComparison comparison = OperatingSystem.IsLinux() ? StringComparison.Ordinal : StringComparison.OrdinalIgnoreCase;
        string source = Resolved(path), destination = Resolved(fullTarget);
        if (string.Equals(source, destination, comparison) || string.Equals(source, fullTarget + ".tmp", comparison) || string.Equals(source, fullTarget + ".lock", comparison))
        {
            throw new ArgumentException($"the target {target} is the input file {path} (or its temporary or lock file): the build would replace its own input", nameof(target));
        }
        if (input is not TextFileInput) return;
        using SafeFileHandle handle = File.OpenHandle(path, FileMode.Open, FileAccess.Read, FileShare.ReadWrite | FileShare.Delete);
        long length = RandomAccess.GetLength(handle); // through a handle: a symbolic link counts the text, not the link
        if (length > PackedTextFormat.MaxSymbols) throw new NotSupportedException(IndexLimits.BuilderTooLong(length));
    }

    /// <summary>The path with symbolic links followed, so that a link to the input is the input.</summary>
    private static string Resolved(string path)
    {
        string full = Path.GetFullPath(path);
        try
        {
            FileSystemInfo? final = new FileInfo(full).ResolveLinkTarget(returnFinalTarget: true);
            return final?.FullName ?? full;
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            return full;
        }
    }

    private static void CheckScratchDirectory(EsaBuildOptions options)
    {
        if (options.ScratchDirectory is not { } scratch) return;
        if (File.Exists(scratch)) throw new ArgumentException($"EsaBuildOptions.ScratchDirectory {scratch} is a file", nameof(options));
        if (!Directory.Exists(scratch)) throw new ArgumentException($"EsaBuildOptions.ScratchDirectory {scratch} does not exist: create it first", nameof(options));
        string probe = Path.Combine(scratch, ".esa-probe-" + Guid.NewGuid().ToString("N"));
        try
        {
            using var file = new FileStream(probe, FileMode.CreateNew, FileAccess.Write, FileShare.None, 1, FileOptions.DeleteOnClose);
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException or NotSupportedException)
        {
            throw new ArgumentException($"EsaBuildOptions.ScratchDirectory {scratch} cannot be written to: {e.Message}", nameof(options), e);
        }
    }

    /// <summary>The result of the call that <see cref="Build"/> returns, from the result of the internal builder.</summary>
    internal static EsaBuildResult ToResult(SesaBuildResult r)
    {
        SesaPhaseSeconds s = r.Seconds;
        return new EsaBuildResult(
            r.TargetPath,
            r.N,
            r.Sigma,
            r.FileSize,
            SesaFormat.MinorOf(r.Header, r.Sections),
            r.Resume?.Accepted ?? false,
            r.Resume?.Skipped ?? [],
            r.DocMapRecords,
            r.NodeCount,
            r.LrsDepth,
            r.HasPsi,
            r.Sections.Any(x => x.Kind == SesaFormat.KindRmq),
            new EsaBuildSeconds(s.Scan, s.Create, s.Pack, s.Ph1, s.Ph23, s.Ph45, s.Bwt, s.Psi, s.Rmq, s.Crc, s.Seal, s.Total),
            r.RssAnonPeakMb,
            r.ScratchPeakBytes,
            r.ThreadsUsed);
    }

    /// <summary>
    /// What the builder passes to the callback of the caller (<see cref="EsaBuildProgress"/>): the boundaries of a phase always, the reports inside a phase at most once every interval, the fraction of a phase never going back. It runs on the calling thread only; every
    /// call is one report.
    /// </summary>
    internal sealed class ProgressSink
    {
        private readonly IProgress<EsaBuildProgress> _target;
        private readonly long _start;
        private readonly long _intervalTicks;
        private long _last;
        private EsaBuildPhase _phase = (EsaBuildPhase)(-1);
        private double _fraction = -1;

        internal ProgressSink(IProgress<EsaBuildProgress> target, long start, TimeSpan interval)
        {
            _target = target;
            _start = start;
            _last = start;
            _intervalTicks = (long)(interval.TotalSeconds * Stopwatch.Frequency);
        }

        internal void Report(EsaBuildPhase phase, double fraction)
        {
            long now = Stopwatch.GetTimestamp();
            bool boundary = fraction is <= 0 or >= 1;
            if (!boundary && now - _last < _intervalTicks) return;
            if (phase == _phase && fraction < _fraction) return;
            _phase = phase;
            _fraction = fraction;
            _last = now;
            _target.Report(new EsaBuildProgress(phase, Math.Clamp(fraction, 0.0, 1.0), Stopwatch.GetElapsedTime(_start, now)));
        }
    }
}
