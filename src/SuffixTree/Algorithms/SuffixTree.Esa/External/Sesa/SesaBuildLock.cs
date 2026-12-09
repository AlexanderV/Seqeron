namespace SuffixTree.Esa.External;

/// <summary>
/// The lock that keeps two builds of one target from running at once (work package 1b.9e for the resumable builds; work package S2.12, review row R02, for every build): the file <c>&lt;target&gt;.lock</c> opened with <see cref="FileShare.None"/> (managed
/// code: the runtime takes an advisory <c>flock</c> on Unix and a sharing mode on Windows, and the operating system gives it up when the process dies, so a killed build never leaves the target locked). The holder removes the file when it is done (while it still
/// holds it, so that the name is never one that a later holder has made; a persistent file would make the next user of a shared directory fail with <see cref="UnauthorizedAccessException"/> on a file of another user); a file left by a killed process is only a name,
/// and the next build locks it again. A build takes the lock before it creates, deletes or writes anything, and keeps it until it has removed everything it made and, on success, renamed the container over the target; a build that finds the lock held is refused
/// (<see cref="IOException"/>) without having touched a file of the other build: the ingest of its input (the spool of a stream, the record table of a FASTA file) is made after the locks are held and disposed of before they are given up, so a refused build has made nothing that its cleanup could delete.
/// <para><b>The window of the removal, and how it is closed (work package S2.12c).</b> A builder that opens the name in the instant before the holder removes it gets the lock on a file that the holder has already made nameless, and a THIRD party that creates the name
/// in that instant gives the next builder a lock on a file of its own: two builds of one target then hold "the" lock at once. S2.12b asked after the open whether the name was still there, which a third party's new file answers as well as the old one; under hot contention
/// of six parties that failed in many cycles (more than 1,000 violations in 15,000 cycles of six threads: <c>BuildLockProtocolTests</c>) and, in whole builds, two builds of one target ran at once and one of them wrote through a mapping of a file that the other had truncated: the process died of a bus error
/// (<c>BuildContentionTests</c>), neither a clean failure nor a wrong container but worse. Managed code has no identity of an open file against a name, but it can prove one with a token: after its open the builder sets the last-write time of the file THROUGH ITS HANDLE to
/// a random value and reads it back THROUGH THE NAME, and the name is its own only if the two are equal (a name that is gone reads as 1601, a name that a third party made has its own time). Only then is the lock held; otherwise the builder gives the file up and opens
/// the name again, up to <see cref="Attempts"/> times (a name that is removed in a loop by something that is not a build is not a reason to wait for ever: the last attempt keeps what it has). On a platform that cannot set the time through a handle the question is whether the name exists, as before. A builder whose open FAILS in the instant in which the holder has removed the name (an <see cref="IOException"/> and the name already gone: the lock was released an instant ago, since the holder removes the name first) takes its next attempt at once and is not refused (work package S2.12c, round 2; the runtime\'s own sentence about the file used to come out as the refusal in that case); the refusal that names the target and the lock is for an open that fails while the name exists, and for the end of the attempts.
/// What no protocol of this kind can survive is a party that removes or replaces the name of a lock that is held (a person, a tool that cleans temporary directories): two builds can then run at once, and the target and its scratch are not safe from them.</para>
/// </summary>
internal sealed class SesaBuildLock : IDisposable
{
    private const int Attempts = 50;

    /// <summary>The time that the tokens count from, and the number of even seconds that they range over (about eight years: far from the times that a file system, a stress test or a person would give a lock file).</summary>
    private static readonly DateTime s_tokenBase = new(2005, 1, 1, 0, 0, 0, DateTimeKind.Utc);

    private const long TokenSeconds = 1L << 27;

    private FileStream? _stream;

    private SesaBuildLock(FileStream stream, string path)
    {
        _stream = stream;
        Path = path;
    }

    /// <summary>The path of the lock file.</summary>
    internal string Path { get; }

    /// <summary>Takes the lock.</summary>
    /// <param name="path">The lock file.</param>
    /// <param name="target">The container that the lock is for (named in the refusal); null names the lock file only.</param>
    /// <param name="subject">What the refusal says is held (null: the build of <paramref name="target"/>).</param>
    /// <exception cref="IOException">Another build holds it (or the file cannot be created).</exception>
    internal static SesaBuildLock Acquire(string path, string? target = null, string? subject = null)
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
                throw Refusal(path, target, subject, e, exhausted: false);
            }
            catch (IOException e) when (e.GetType() == typeof(IOException))
            {
                // the open failed and the name is already gone: the holder removed it in the instant between our failed open and our question, so the lock was released an instant ago (the holder removes the name first
                // and closes the file after, and a new open creates a new file that no holder has): take the next attempt, without a pause. A DirectoryNotFoundException, a PathTooLongException and the other kinds of IOException
                // are not this case and go on as they are. When the attempts are used up the refusal is the ordinary one
                if (attempt < Attempts) continue;
                throw Refusal(path, target, subject, e, exhausted: true);
            }
            if (NamesThisFile(stream, path) || attempt == Attempts) return new SesaBuildLock(stream, path);
            stream.Dispose(); // the holder before us removed the name between our open and our lock, or a third party made the name again: what we hold is a file that no other build can find, so lock the one that a new open creates
        }
    }

    /// <summary>The refusal that names the target (or the subject) and the lock file; after the attempts were used up it says so (a lock that is refused because it is held says nothing of attempts).</summary>
    private static IOException Refusal(string path, string? target, string? subject, IOException inner, bool exhausted)
    {
        string what = subject ?? (target is null ? "this target" : $"the target {target}");
        string used = exhausted ? $" (the name was gone after each of {Attempts} attempts)" : "";
        return new IOException($"another build holds the lock {path} of {what}: two builds of one container cannot run at once{used}", inner);
    }

    /// <summary>
    /// The name at <paramref name="path"/> names the file that <paramref name="stream"/> holds: a random last-write time (whole even seconds, so that a file system of coarse time keeps it exactly) is set through the handle and read back through the name. A name that is gone,
    /// or that a third party has made since, does not give it back.
    /// </summary>
    private static bool NamesThisFile(FileStream stream, string path)
    {
        try
        {
            DateTime token = s_tokenBase.AddSeconds(2 * Random.Shared.NextInt64(1, TokenSeconds));
            File.SetLastWriteTimeUtc(stream.SafeFileHandle, token);
            return File.GetLastWriteTimeUtc(path) == token;
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException or NotSupportedException or ArgumentException)
        {
            return File.Exists(path); // a platform that cannot set the time through a handle: the name is all that can be asked
        }
    }

    public void Dispose()
    {
        FileStream? stream = Interlocked.Exchange(ref _stream, null);
        if (stream is null) return;
        try
        {
            File.Delete(Path); // while it is still held: a file that is deleted after the lock is given up could be one that the next holder has just created
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            // a platform that does not delete an open file: the name stays, the next build locks it again
        }
        stream.Dispose();
    }
}
