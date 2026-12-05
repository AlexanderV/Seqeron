namespace SuffixTree.Esa.External;

/// <summary>
/// The lock that keeps two builds of one target from running at once (work package 1b.9e for the resumable builds; work package S2.12, review row R02, for every build): the file <c>&lt;target&gt;.lock</c> opened with <see cref="FileShare.None"/> (managed
/// code: the runtime takes an advisory <c>flock</c> on Unix and a sharing mode on Windows, and the operating system gives it up when the process dies, so a killed build never leaves the target locked). The holder removes the file when it is done; a file left
/// by a killed process is only a name, and the next build locks it again. A build takes the lock before it creates, deletes or writes anything, and keeps it until it has removed everything it made and, on success, renamed the container over the target; a build that finds
/// the lock held is refused (<see cref="IOException"/>) without having touched a file of the other build: the ingest of its input (the spool of a stream, the record table of a FASTA file) is made after the locks are held and disposed of before they are given up, so a refused build has made nothing that its cleanup could delete. The window in which the lock is given up (the holder deletes the file while it still holds it, then closes it) is closed for a builder that opens the file in that
/// instant: it finds the name gone after it took the lock and takes the lock again on the file that it creates. What remains is a third process that creates the name in the microseconds between the other two, documented in ADR-004 section 5a "1b.9e".
/// </summary>
internal sealed class SesaBuildLock : IDisposable
{
    private const int Attempts = 4;

    private readonly Action? _beforeRemove;

    private FileStream? _stream;

    private SesaBuildLock(FileStream stream, string path, Action? beforeRemove)
    {
        _stream = stream;
        Path = path;
        _beforeRemove = beforeRemove;
    }

    /// <summary>The path of the lock file.</summary>
    internal string Path { get; }

    /// <summary>Takes the lock.</summary>
    /// <param name="path">The lock file.</param>
    /// <param name="target">The container that the lock is for (named in the refusal); null names the lock file only.</param>
    /// <param name="subject">What the refusal says is held (null: the build of <paramref name="target"/>).</param>
    /// <param name="afterOpen">Test seam: called after the file is opened and locked, before the check that its name is still there.</param>
    /// <param name="beforeRemove">Test seam: called by <see cref="Dispose"/> before the name is removed (the lock is still held then).</param>
    /// <exception cref="IOException">Another build holds it (or the file cannot be created).</exception>
    internal static SesaBuildLock Acquire(string path, string? target = null, string? subject = null, Action? afterOpen = null, Action? beforeRemove = null)
    {
        ArgumentNullException.ThrowIfNull(path);
        int attempt = 0;
        while (true)
        {
            attempt++;
            FileStream stream;
            try
            {
                stream = new FileStream(path, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None, 1);
            }
            catch (IOException e) when (File.Exists(path))
            {
                string what = subject ?? (target is null ? "this target" : $"the target {target}");
                throw new IOException($"another build holds the lock {path} of {what}: two builds of one container cannot run at once", e);
            }
            afterOpen?.Invoke();
            if (File.Exists(path) || attempt == Attempts) return new SesaBuildLock(stream, path, beforeRemove);
            stream.Dispose(); // the holder before us removed the name between our open and our lock: what we hold is a file that no other build can find, so lock the one that a new open creates
        }
    }

    public void Dispose()
    {
        FileStream? stream = Interlocked.Exchange(ref _stream, null);
        if (stream is null) return;
        try
        {
            _beforeRemove?.Invoke();
            File.Delete(Path); // while it is still held: a file that is deleted after the lock is given up could be one that the next holder has just created
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            // a platform that does not delete an open file: the name stays, the next build locks it again
        }
        stream.Dispose();
    }
}
