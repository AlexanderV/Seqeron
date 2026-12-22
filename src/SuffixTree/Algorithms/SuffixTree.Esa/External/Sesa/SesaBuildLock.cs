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
/// the name again; the keep rule of S2.12b is reached by <see cref="Attempts"/> consecutive answers "the name is not ours" only (a name that is removed in a loop by something that is not a build is not a reason to wait for ever: the last of them keeps what it has). On a platform that cannot set the time through a handle the question is whether the name exists, as before. A builder whose open FAILS in the instant in which the holder has removed the name (an <see cref="IOException"/> and the name already gone: the lock was released an instant ago, since the holder removes the name first) takes its next attempt at once and is not refused (work package S2.12c, round 2; the runtime's own sentence about the file used to come out as the refusal in that case); this retry has a counter and a bound of its own (<see cref="OpenRetries"/>, round 3: it must not count towards the keep rule, which would give a lock on a file that is already unlinked after a chain of them), and ends in a refusal that says that the open failed and the name was gone after each attempt; the refusal that names the target and the lock and says that another build holds it is for an open that fails while the name exists.
/// What no protocol of this kind can survive is a party that removes or replaces the name of a lock that is held (a person, a tool that cleans temporary directories): two builds can then run at once, and the target and its scratch are not safe from them.</para>
/// </summary>
internal sealed class SesaBuildLock : IDisposable
{
    /// <summary>The number of consecutive answers "the name is not ours" after which a builder keeps the file that it holds (the rule of S2.12b: a name that something that is not a build removes in a loop is not a reason to wait for ever).</summary>
    private const int Attempts = 50;

    /// <summary>The bound of the retries of an open that fails while the name is gone (round 3): the longest chain that six threads in a hot loop made was 74 in 3.6 million takes.</summary>
    private const int OpenRetries = 1000;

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
        int notOurs = 0; // consecutive answers "the name is not ours": the counter of the rule that the last of Attempts of them keeps what it has
        int failedOpens = 0; // opens that failed while the name was gone: a counter and a bound of their own (OpenRetries), never counted against the rule above
        while (true)
        {
            FileStream stream;
            try
            {
                stream = new FileStream(path, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None, 1);
            }
            catch (IOException e) when (File.Exists(path))
            {
                throw Refusal(path, target, subject, e);
            }
            catch (IOException e) when (e.GetType() == typeof(IOException))
            {
                // the open failed and the name is already gone: the holder removed it in the instant between our failed open and our question, so the lock was released an instant ago (the holder removes the name first
                // and closes the file after, and a new open creates a new file that no holder has): take the next attempt, without a pause. A DirectoryNotFoundException, a PathTooLongException and the other kinds of IOException
                // are not this case and go on as they are. A chain of such retries is not a sign that the name is not ours and does not count towards the keep rule below; it has its own bound, far above what a hot loop of
                // six threads makes (74 in 3.6 million takes), and ends in a refusal that says what happened (it also ends a file that cannot be made at all, which is not a lock that is held)
                if (++failedOpens >= OpenRetries) throw OpenFailed(path, target, subject, e, failedOpens);
                notOurs = 0;
                continue;
            }
            if (NamesThisFile(stream, path)) return new SesaBuildLock(stream, path);
            // reached by Attempts consecutive answers "the name is not ours" only (a name that is removed or replaced in a loop by something that is not a build): the last one keeps what it has, so that a hostile name cannot make a build wait for ever
            if (++notOurs == Attempts) return new SesaBuildLock(stream, path);
            stream.Dispose(); // the holder before us removed the name between our open and our lock, or a third party made the name again: what we hold is a file that no other build can find, so lock the one that a new open creates
        }
    }

    /// <summary>The refusal of a lock that is held: it names the target (or the subject) and the lock file.</summary>
    private static IOException Refusal(string path, string? target, string? subject, IOException inner)
        => new($"another build holds the lock {path} of {What(target, subject)}: two builds of one container cannot run at once", inner);

    /// <summary>The refusal after <see cref="OpenRetries"/> opens that failed while the name was gone: nobody holds anything, the file could not be opened (or made) at all; it says so and keeps the exception of the last open.</summary>
    private static IOException OpenFailed(string path, string? target, string? subject, IOException inner, int attempts)
        => new($"could not take the lock {path} of {What(target, subject)}: the open of the lock file failed and the name was gone after each of {attempts} attempts ({inner.Message})", inner);

    private static string What(string? target, string? subject) => subject ?? (target is null ? "this target" : $"the target {target}");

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
