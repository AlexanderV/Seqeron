namespace Seqeron.Mcp.Workspace;

// Research-grade, alpha, not for clinical or diagnostic use.
// Evidence: docs/Evidence/MCP-WORKSPACE-001-Evidence.md  TestSpec: tests/TestSpecs/MCP-WORKSPACE-001.md

/// <summary>
/// Why a workspace handle was rejected. The order of the members follows the check order of the handle grammar
/// (TestSpec section 3.2). Sources: CWE-22/23/36/59/184 and the OWASP Path Traversal article (accept known good, never
/// normalize), POSIX.1-2024 section 4.16 (pathname resolution), Microsoft "Naming Files, Paths, and Namespaces".
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public enum PathViolation
{
    /// <summary>The handle is acceptable.</summary>
    None,
    /// <summary>The empty string (a null pathname does not resolve, POSIX 4.16).</summary>
    Empty,
    /// <summary>The handle contains a NUL character (OWASP null-byte injection).</summary>
    NulCharacter,
    /// <summary>A Windows drive (<c>C:</c>, <c>C:\</c>) or UNC / device path (<c>\\server</c>, <c>\\?\</c>).</summary>
    DriveOrUnc,
    /// <summary>The handle starts with <c>/</c> (absolute path; <c>Path.Combine</c> would discard the root).</summary>
    Absolute,
    /// <summary>The handle contains a backslash (never part of a portable handle).</summary>
    Backslash,
    /// <summary>A segment is empty (<c>a//b</c>, trailing <c>/</c>).</summary>
    EmptySegment,
    /// <summary>A segment is <c>.</c>.</summary>
    DotSegment,
    /// <summary>A segment is <c>..</c>.</summary>
    ParentSegment,
    /// <summary>A segment contains one of <c>&lt; &gt; : " | ? *</c> or a control character 1-31.</summary>
    IllegalCharacter,
    /// <summary>A segment ends with a space or a period.</summary>
    TrailingDotOrSpace,
    /// <summary>A segment names a Windows device (<c>CON</c>, <c>NUL.txt</c>, <c>COM1</c>, ...).</summary>
    ReservedDeviceName,
    /// <summary>The handle addresses the reserved provenance directory, lexically or after every link is followed.</summary>
    ReservedPath,
    /// <summary>After following every link the path leaves the workspace root (or cannot be resolved).</summary>
    EscapesRoot,
}

/// <summary>Kind of a <see cref="WorkspaceException"/>. Research-grade, alpha, not for clinical or diagnostic use.</summary>
public enum WorkspaceError
{
    /// <summary>No workspace root is configured.</summary>
    NotConfigured,
    /// <summary>The handle violates the handle grammar or containment; see <see cref="WorkspaceException.Violation"/>.</summary>
    InvalidHandle,
    /// <summary>The file or directory does not exist (or is not of the required kind).</summary>
    NotFound,
    /// <summary>The target exists and overwriting was not requested.</summary>
    AlreadyExists,
    /// <summary>The file no longer has the size or SHA-256 of the handle.</summary>
    StaleHandle,
    /// <summary>A size limit was exceeded.</summary>
    TooLarge,
    /// <summary>No job with that id (never existed, or evicted after the retention period).</summary>
    JobNotFound,
    /// <summary>The handle names something that is not a regular file (a FIFO, socket, device node or similar).</summary>
    NotRegularFile,
    /// <summary>An exclusive lock on a workspace file could not be taken in time (another process holds it).</summary>
    Busy,
}

/// <summary>
/// Input error of the workspace helper. It derives from <see cref="ArgumentException"/> so that the existing
/// <c>ToolErrorMessages</c> filter of the MCP servers passes its message on to the client. Messages never contain an
/// absolute path (privacy of the machine layout; MCP Local Server Security). Research-grade, alpha, not for clinical or
/// diagnostic use.
/// </summary>
public sealed class WorkspaceException : ArgumentException
{
    /// <summary>Kind of the error.</summary>
    public WorkspaceError Error { get; }

    /// <summary>Handle violation; <see cref="PathViolation.None"/> unless <see cref="Error"/> is <see cref="WorkspaceError.InvalidHandle"/>.</summary>
    public PathViolation Violation { get; }

    /// <summary>Creates the exception.</summary>
    public WorkspaceException(WorkspaceError error, string message, PathViolation violation = PathViolation.None)
        : base(message)
    {
        Error = error;
        Violation = violation;
    }
}

/// <summary>
/// Handle of a workspace file: root-relative <c>/</c>-separated path, size in bytes, SHA-256 of the content (64 lower-case
/// hex characters; NIST FIPS 180-4). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public readonly record struct FileHandle(string Path, long Size, string Sha256);

/// <summary>
/// Directory entry returned by <see cref="WorkspaceRoot.List"/>. A link encountered while listing is reported as a
/// non-directory of size 0 and is not descended (a recursive listing therefore cannot be steered out of the root); a
/// link passed to <see cref="WorkspaceRoot.List"/> as the directory handle is resolved like any other handle.
/// </summary>
public readonly record struct FileEntry(string Path, long Size, bool IsDirectory);
