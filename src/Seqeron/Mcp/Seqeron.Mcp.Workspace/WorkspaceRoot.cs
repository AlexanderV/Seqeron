using System.Security.Cryptography;
using System.Text;

namespace Seqeron.Mcp.Workspace;

/// <summary>
/// The workspace root: a directory configured by the server operator (never by the model) inside which files are addressed by
/// handles. A handle is a root-relative path of <c>/</c>-separated segments; it is validated against a portable grammar
/// (accept known good: no <c>..</c>, no absolute or drive paths, no backslash, no reserved device names, never decoded) and
/// the canonical path (every link followed) must stay inside the canonical root. File content is identified by its SHA-256
/// (streaming). This is a containment boundary inside one trusted process, not a sandbox against hostile local code
/// (check-then-use races and hard links are known limitations).
/// <para>Sources: CWE-22, CWE-23, CWE-36, CWE-59, CWE-174, CWE-180, CWE-184, CWE-367; OWASP Path Traversal; POSIX.1-2024 4.16;
/// Microsoft file naming rules; NIST FIPS 180-4 (SHA-256) and RFC 6234; MCP Local Server Security and Roots (roots are
/// configuration). See docs/Evidence/MCP-WORKSPACE-001-Evidence.md.</para>
/// <para>Research-grade, alpha, not for clinical or diagnostic use.</para>
/// </summary>
public sealed class WorkspaceRoot
{
    /// <summary>Name of the environment variable that holds the root directory.</summary>
    public const string EnvironmentVariable = "SEQERON_WORKSPACE_ROOT";

    /// <summary>Name of the reserved top-level directory that holds the provenance log; no handle can address it.</summary>
    public const string ReservedDirectory = ".seqeron";

    private const char HandleSeparator = '/';
    private static readonly char[] Separators = { Path.DirectorySeparatorChar, Path.AltDirectorySeparatorChar };
    private const int MaxLinkHops = 40;
    private const int HashBufferSize = 81_920;
    private const string IllegalChars = "<>:\"|?*";
    private static readonly string[] DeviceNames =
    {
        "CON", "PRN", "AUX", "NUL",
        "COM1", "COM2", "COM3", "COM4", "COM5", "COM6", "COM7", "COM8", "COM9", "COM\u00B9", "COM\u00B2", "COM\u00B3",
        "LPT1", "LPT2", "LPT3", "LPT4", "LPT5", "LPT6", "LPT7", "LPT8", "LPT9", "LPT\u00B9", "LPT\u00B2", "LPT\u00B3",
    };

    private static readonly StringComparison PathComparison =
        OperatingSystem.IsWindows() ? StringComparison.OrdinalIgnoreCase : StringComparison.Ordinal;

    private readonly string _canonicalRoot;
    private readonly string _rootWithSeparator;

    private WorkspaceRoot(string canonicalRoot)
    {
        _canonicalRoot = canonicalRoot;
        _rootWithSeparator = canonicalRoot.TrimEnd(Path.DirectorySeparatorChar) + Path.DirectorySeparatorChar;
    }

    /// <summary>Opens an existing directory as the workspace root; the directory itself may be a link (it is canonicalized).</summary>
    /// <exception cref="WorkspaceException"><see cref="WorkspaceError.NotFound"/> when the path is not an existing directory.</exception>
    public static WorkspaceRoot Open(string rootDirectory)
    {
        string? canonical = null;
        if (!string.IsNullOrEmpty(rootDirectory) && !rootDirectory.Contains('\0') && Directory.Exists(rootDirectory))
            canonical = Canonicalize(Path.GetFullPath(rootDirectory));
        if (canonical is null || !Directory.Exists(canonical))
            throw new WorkspaceException(WorkspaceError.NotFound, "The workspace root is not an existing directory.");
        return new WorkspaceRoot(canonical);
    }

    /// <summary>Opens the directory named by <see cref="EnvironmentVariable"/>.</summary>
    /// <exception cref="WorkspaceException"><see cref="WorkspaceError.NotConfigured"/> when the variable is unset or empty.</exception>
    public static WorkspaceRoot FromEnvironment()
    {
        string? value = Environment.GetEnvironmentVariable(EnvironmentVariable);
        if (string.IsNullOrWhiteSpace(value))
            throw new WorkspaceException(WorkspaceError.NotConfigured,
                $"No workspace root is configured: set the environment variable {EnvironmentVariable} to an existing directory.");
        return Open(value);
    }

    #region Handles

    /// <summary>Checks a handle; <see cref="PathViolation.None"/> means acceptable. Never throws, whatever the input.</summary>
    public PathViolation Validate(string handle)
    {
        PathViolation lexical = ValidateLexical(handle);
        return lexical != PathViolation.None ? lexical : CheckContainment(handle, out _);
    }

    /// <summary>Absolute path of a valid handle inside the root.</summary>
    /// <exception cref="WorkspaceException"><see cref="WorkspaceError.InvalidHandle"/> with the violation.</exception>
    public string Resolve(string handle)
    {
        ResolveCanonical(handle);
        return Path.Join(_canonicalRoot, handle.Replace('/', Path.DirectorySeparatorChar));
    }

    private string ResolveCanonical(string handle)
    {
        PathViolation violation = ValidateLexical(handle);
        string canonical = string.Empty;
        if (violation == PathViolation.None) violation = CheckContainment(handle, out canonical);
        if (violation != PathViolation.None) throw InvalidHandle(violation);
        return canonical;
    }

    private static WorkspaceException InvalidHandle(PathViolation violation) =>
        new(WorkspaceError.InvalidHandle, $"Invalid workspace handle: {Describe(violation)} ({violation}).", violation);

    private static string Describe(PathViolation violation) => violation switch
    {
        PathViolation.Empty => "the handle is empty",
        PathViolation.NulCharacter => "the handle contains a NUL character",
        PathViolation.DriveOrUnc => "drive, UNC and device paths are not allowed",
        PathViolation.Absolute => "absolute paths are not allowed; use a root-relative path",
        PathViolation.Backslash => "use '/' as the separator; backslash is not allowed",
        PathViolation.EmptySegment => "empty path segments are not allowed",
        PathViolation.DotSegment => "'.' segments are not allowed",
        PathViolation.ParentSegment => "'..' segments are not allowed",
        PathViolation.IllegalCharacter => "a segment contains a reserved or control character",
        PathViolation.TrailingDotOrSpace => "a segment ends with a space or a period",
        PathViolation.ReservedDeviceName => "a segment is a reserved device name",
        PathViolation.ReservedPath => "the first segment is reserved for the provenance log",
        PathViolation.EscapesRoot => "the path leaves the workspace root",
        _ => "the handle is not acceptable",
    };

    // Check order: TestSpec section 3.2 (steps 1-7).
    private static PathViolation ValidateLexical(string? handle)
    {
        if (string.IsNullOrEmpty(handle)) return PathViolation.Empty;
        if (handle.Contains('\0')) return PathViolation.NulCharacter;
        if (handle.StartsWith("\\\\", StringComparison.Ordinal) || (handle.Length >= 2 && IsAsciiLetter(handle[0]) && handle[1] == ':'))
            return PathViolation.DriveOrUnc;
        if (handle[0] == '/') return PathViolation.Absolute;
        if (handle.Contains('\\')) return PathViolation.Backslash;

        foreach (string segment in handle.Split('/'))
        {
            PathViolation v = ValidateSegment(segment);
            if (v != PathViolation.None) return v;
        }

        int slash = handle.IndexOf('/');
        string first = slash < 0 ? handle : handle[..slash];
        return string.Equals(first, ReservedDirectory, StringComparison.OrdinalIgnoreCase) ? PathViolation.ReservedPath : PathViolation.None;
    }

    private static bool IsAsciiLetter(char c) => (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z');

    private static PathViolation ValidateSegment(string segment)
    {
        if (segment.Length == 0) return PathViolation.EmptySegment;
        if (segment == ".") return PathViolation.DotSegment;
        if (segment == "..") return PathViolation.ParentSegment;
        foreach (char c in segment)
            if (c < ' ' || IllegalChars.Contains(c)) return PathViolation.IllegalCharacter;
        char last = segment[^1];
        if (last == '.' || last == ' ') return PathViolation.TrailingDotOrSpace;

        int dot = segment.IndexOf('.');
        string stem = (dot < 0 ? segment : segment[..dot]).TrimEnd(' ');
        foreach (string device in DeviceNames)
            if (string.Equals(stem, device, StringComparison.OrdinalIgnoreCase)) return PathViolation.ReservedDeviceName;
        return PathViolation.None;
    }

    // Step 8: canonicalize the existing prefix (links, loops, dangling links) and compare with the canonical root.
    private PathViolation CheckContainment(string handle, out string canonical)
    {
        string? c = Canonicalize(Path.Join(_canonicalRoot, handle.Replace('/', Path.DirectorySeparatorChar)));
        canonical = c ?? string.Empty;
        return c is not null && IsInside(c) ? PathViolation.None : PathViolation.EscapesRoot;
    }

    private bool IsInside(string canonicalPath) =>
        string.Equals(canonicalPath, _canonicalRoot, PathComparison) || canonicalPath.StartsWith(_rootWithSeparator, PathComparison);

    /// <summary>
    /// Canonical form of <paramref name="fullPath"/>: every existing link is followed (realpath semantics, POSIX 4.16); the
    /// not yet existing tail is appended lexically. Null when a link loop or the hop limit makes it unresolvable.
    /// </summary>
    private static string? Canonicalize(string fullPath)
    {
        string current = Path.GetPathRoot(fullPath) ?? string.Empty;
        var queue = new Queue<string>(Split(fullPath[current.Length..]));
        int hops = MaxLinkHops;
        bool missing = false;

        while (queue.Count > 0)
        {
            string part = queue.Dequeue();
            if (part.Length == 0 || part == ".") continue;
            if (part == "..")
            {
                current = Path.GetDirectoryName(current) ?? current;
                continue;
            }

            string next = Path.Join(current, part);
            if (!missing)
            {
                string? target = LinkTarget(next);
                if (target is not null)
                {
                    if (--hops < 0) return null;
                    string absolute = Path.IsPathRooted(target) ? target : Path.Join(current, target);
                    string targetRoot = Path.GetPathRoot(absolute) ?? string.Empty;
                    string[] rest = queue.ToArray();
                    queue.Clear();
                    current = targetRoot;
                    foreach (string p in Split(absolute[targetRoot.Length..]).Concat(rest)) queue.Enqueue(p);
                    continue;
                }
                missing = !Directory.Exists(next) && !File.Exists(next);
            }
            current = next;
        }
        return current;
    }

    private static string[] Split(string path) => path.Split(Separators);

    private static string? LinkTarget(string path)
    {
        try { return new FileInfo(path).LinkTarget; }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException) { return null; }
    }

    #endregion

    #region Files

    /// <summary>Size and streaming SHA-256 of a file.</summary>
    /// <exception cref="WorkspaceException"><see cref="WorkspaceError.NotFound"/> if absent or a directory.</exception>
    public FileHandle Describe(string handle, CancellationToken cancellationToken = default)
    {
        cancellationToken.ThrowIfCancellationRequested();
        string path = ResolveCanonical(handle);
        using Stream stream = OpenExisting(path, handle);
        (string hash, long size) = HashStream(stream, cancellationToken);
        return new FileHandle(handle, size, hash);
    }

    /// <summary>Re-describes the file of <paramref name="expected"/>.</summary>
    /// <exception cref="WorkspaceException"><see cref="WorkspaceError.StaleHandle"/> when size or hash differ; NotFound when deleted.</exception>
    public FileHandle Verify(FileHandle expected, CancellationToken cancellationToken = default)
    {
        FileHandle actual = Describe(expected.Path, cancellationToken);
        if (actual.Size != expected.Size || !string.Equals(actual.Sha256, expected.Sha256, StringComparison.Ordinal))
            throw new WorkspaceException(WorkspaceError.StaleHandle, $"The file '{expected.Path}' no longer matches its handle (size or SHA-256 changed).");
        return actual;
    }

    /// <summary>Opens a file for reading.</summary>
    /// <exception cref="WorkspaceException">Invalid handle, or NotFound if absent or a directory.</exception>
    public Stream OpenRead(string handle) => OpenExisting(ResolveCanonical(handle), handle);

    private static FileStream OpenExisting(string path, string handle)
    {
        if (!File.Exists(path))
            throw new WorkspaceException(WorkspaceError.NotFound, $"No file at '{handle}'.");
        try { return new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.ReadWrite); }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            throw new WorkspaceException(WorkspaceError.NotFound, $"The file '{handle}' cannot be read.");
        }
    }

    /// <summary>Writes a file (creating parent directories inside the root).</summary>
    /// <exception cref="WorkspaceException"><see cref="WorkspaceError.AlreadyExists"/> unless <paramref name="overwrite"/>.</exception>
    public FileHandle Write(string handle, ReadOnlySpan<byte> content, bool overwrite = false, CancellationToken cancellationToken = default)
    {
        cancellationToken.ThrowIfCancellationRequested();
        string path = ResolveCanonical(handle);
        if (Directory.Exists(path) || (!overwrite && File.Exists(path)))
            throw new WorkspaceException(WorkspaceError.AlreadyExists, $"'{handle}' already exists.");

        try
        {
            Directory.CreateDirectory(Path.GetDirectoryName(path)!);
            using var stream = new FileStream(path, overwrite ? FileMode.Create : FileMode.CreateNew, FileAccess.Write, FileShare.Read);
            stream.Write(content);
        }
        catch (IOException) when (File.Exists(path) && !overwrite)
        {
            throw new WorkspaceException(WorkspaceError.AlreadyExists, $"'{handle}' already exists.");
        }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            throw new WorkspaceException(WorkspaceError.NotFound, $"'{handle}' cannot be written (a parent is a file, or permission denied).");
        }

        // Re-check containment of what was created (narrows, but cannot close, the check-then-use window; CWE-367).
        if (CheckContainment(handle, out _) != PathViolation.None)
        {
            File.Delete(path);
            throw InvalidHandle(PathViolation.EscapesRoot);
        }
        return new FileHandle(handle, content.Length, Sha256Hex(content));
    }

    /// <summary>Lists a directory ("" is the root). Links are listed but never followed; the reserved directory is never listed.</summary>
    public IReadOnlyList<FileEntry> List(string directoryHandle = "", bool recursive = false)
    {
        string directory = directoryHandle.Length == 0 ? _canonicalRoot : ResolveCanonical(directoryHandle);
        if (!Directory.Exists(directory))
            throw new WorkspaceException(WorkspaceError.NotFound, $"No directory at '{directoryHandle}'.");

        var entries = new List<FileEntry>();
        ListInto(entries, new DirectoryInfo(directory), directoryHandle, recursive, atRoot: directoryHandle.Length == 0);
        return entries;
    }

    private static void ListInto(List<FileEntry> entries, DirectoryInfo directory, string prefix, bool recursive, bool atRoot)
    {
        FileSystemInfo[] children;
        try { children = directory.GetFileSystemInfos(); }
        catch (Exception e) when (e is IOException or UnauthorizedAccessException)
        {
            throw new WorkspaceException(WorkspaceError.NotFound, $"The directory '{prefix}' cannot be listed.");
        }

        foreach (FileSystemInfo child in children.OrderBy(c => c.Name, StringComparer.Ordinal))
        {
            if (atRoot && string.Equals(child.Name, ReservedDirectory, StringComparison.OrdinalIgnoreCase)) continue;
            string path = prefix.Length == 0 ? child.Name : prefix + HandleSeparator + child.Name;
            if (child.LinkTarget is not null)
            {
                entries.Add(new FileEntry(path, 0, false));
                continue;
            }
            if (child is DirectoryInfo dir)
            {
                entries.Add(new FileEntry(path, 0, true));
                if (recursive) ListInto(entries, dir, path, recursive, atRoot: false);
            }
            else
            {
                entries.Add(new FileEntry(path, ((FileInfo)child).Length, false));
            }
        }
    }

    #endregion

    #region Hashing

    /// <summary>SHA-256 of a buffer (NIST FIPS 180-4) as 64 lower-case hex characters.</summary>
    public static string Sha256Hex(ReadOnlySpan<byte> data) => Convert.ToHexStringLower(SHA256.HashData(data));

    /// <summary>Streaming SHA-256 of a stream (fixed 81,920-byte buffer, independent of the size).</summary>
    public static string Sha256Hex(Stream data, CancellationToken cancellationToken = default) => HashStream(data, cancellationToken).Hash;

    private static (string Hash, long Size) HashStream(Stream stream, CancellationToken cancellationToken = default)
    {
        using var hasher = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);
        byte[] buffer = new byte[HashBufferSize];
        long total = 0;
        int read;
        while ((read = stream.Read(buffer, 0, buffer.Length)) > 0)
        {
            cancellationToken.ThrowIfCancellationRequested();
            hasher.AppendData(buffer, 0, read);
            total += read;
        }
        return (Convert.ToHexStringLower(hasher.GetHashAndReset()), total);
    }

    #endregion

    /// <summary>Directory of the provenance log, created on demand; refused if it is a link that leaves the root.</summary>
    internal string EnsureReservedDirectory()
    {
        string path = Path.Join(_canonicalRoot, ReservedDirectory);
        string? canonical = Canonicalize(path);
        if (canonical is null || !IsInside(canonical))
            throw InvalidHandle(PathViolation.EscapesRoot);
        Directory.CreateDirectory(canonical);
        return canonical;
    }
}
