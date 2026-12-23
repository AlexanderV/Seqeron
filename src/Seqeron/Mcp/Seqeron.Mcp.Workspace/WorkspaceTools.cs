using System.ComponentModel;
using System.Text;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.Workspace;

// Research-grade, alpha, not for clinical or diagnostic use.

/// <summary>
/// Result of <c>workspace_info</c>. <paramref name="MaxReadBytes"/> is the largest <c>maxBytes</c>
/// <c>workspace_read_text</c> accepts and <paramref name="DefaultReadBytes"/> what a call that passes nothing reads;
/// both are reported because the maximum alone over-states the default by a factor of 16.
/// </summary>
public sealed record WorkspaceInfoResult(string Server, string Version, string ReservedDirectory, int MaxReadBytes, int DefaultReadBytes, string Disclaimer);

/// <summary>Result of <c>workspace_read_text</c>.</summary>
public sealed record ReadTextResult(string Handle, long Size, string Text, bool Truncated);

/// <summary>Result of <c>job_cancel</c>.</summary>
public sealed record JobCancelResult(string JobId, bool Cancelled);

/// <summary>
/// MCP tools of the workspace helper: file handles (root-relative paths), long-running jobs and the provenance log.
/// Handles are tool parameters; the root itself is server configuration and is never revealed (MCP Roots are deprecated and
/// informational only; MCP Local Server Security). Register with <c>.WithTools&lt;WorkspaceTools&gt;()</c>.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
[McpServerToolType]
public sealed class WorkspaceTools(WorkspaceContext workspace)
{
    /// <summary>Default cap of <c>workspace_read_text</c> (design limit that keeps bulk data out of the model context; assumption A2).</summary>
    public const int DefaultMaxReadBytes = 65_536;

    /// <summary>Largest value accepted for the cap of <c>workspace_read_text</c>.</summary>
    public const int MaxReadBytesLimit = 1_048_576;

    [McpServerTool(Name = "workspace_info", Title = "Workspace — Info", ReadOnly = true)]
    [Description("Describe this server's workspace: server name and version, the reserved directory name, the default read size and the largest accepted read size. Never reveals the root path. Research-grade, alpha, not for clinical or diagnostic use.")]
    public WorkspaceInfoResult WorkspaceInfo() =>
        new(workspace.ServerName, workspace.ServerVersion, WorkspaceRoot.ReservedDirectory,
            MaxReadBytesLimit, DefaultMaxReadBytes, ProvenanceLog.Disclaimer);

    [McpServerTool(Name = "workspace_list", Title = "Workspace — List", ReadOnly = true)]
    [Description("List files and directories of the workspace; links are listed but not followed. Research-grade, alpha, not for clinical or diagnostic use.")]
    public IReadOnlyList<FileEntry> WorkspaceList(
        [Description("Root-relative directory handle with '/' separators; empty string lists the workspace root.")] string directory = "",
        [Description("List sub-directories recursively.")] bool recursive = false) =>
        workspace.Root.List(directory, recursive);

    [McpServerTool(Name = "workspace_describe", Title = "Workspace — Describe File", ReadOnly = true)]
    [Description("Return the handle of a workspace file: root-relative path, size in bytes and SHA-256 (64 lower-case hex). Research-grade, alpha, not for clinical or diagnostic use.")]
    public FileHandle WorkspaceDescribe(
        [Description("Root-relative file handle with '/' separators (no '..', no absolute or drive paths, no backslash).")] string handle,
        CancellationToken cancellationToken = default) =>
        workspace.Root.Describe(handle, cancellationToken);

    [McpServerTool(Name = "workspace_read_text", Title = "Workspace — Read Text", ReadOnly = true)]
    [Description("Read the beginning of a workspace file as UTF-8 text, at most maxBytes bytes; a multi-byte character is never split and Truncated tells whether more data exists. Research-grade, alpha, not for clinical or diagnostic use.")]
    public ReadTextResult WorkspaceReadText(
        [Description("Root-relative file handle with '/' separators.")] string handle,
        [Description("Maximum number of bytes to read (1 to 1,048,576; default 65,536).")] int maxBytes = DefaultMaxReadBytes,
        CancellationToken cancellationToken = default)
    {
        // A size limit violation is the published meaning of WorkspaceError.TooLarge, and TestSpec M35 requires input
        // validation errors of a workspace tool to surface as WorkspaceException (itself an ArgumentException).
        if (maxBytes < 1 || maxBytes > MaxReadBytesLimit)
            throw new WorkspaceException(WorkspaceError.TooLarge,
                $"maxBytes must be between 1 and {MaxReadBytesLimit} (the default is {DefaultMaxReadBytes}).");

        using Stream stream = workspace.Root.OpenRead(handle);
        long size = stream.Length;
        byte[] buffer = new byte[(int)Math.Min(size, maxBytes)];
        int filled = 0;
        while (filled < buffer.Length)
        {
            cancellationToken.ThrowIfCancellationRequested();
            int read = stream.Read(buffer, filled, buffer.Length - filled);
            if (read == 0) break;
            filled += read;
        }

        bool truncated = size > maxBytes;
        int length = truncated ? WholeCharacterPrefix(buffer, filled) : filled;
        return new ReadTextResult(handle, size, Encoding.UTF8.GetString(buffer, 0, length), truncated);
    }

    [McpServerTool(Name = "workspace_write_text", Title = "Workspace — Write Text", ReadOnly = false)]
    [Description("Write UTF-8 text (no byte-order mark) to a workspace file, creating parent directories; refuses to replace an existing file unless overwrite is true. Returns the new handle. Research-grade, alpha, not for clinical or diagnostic use.")]
    public FileHandle WorkspaceWriteText(
        [Description("Root-relative file handle with '/' separators.")] string handle,
        [Description("Text to write, encoded as UTF-8.")] string text,
        [Description("Replace the file if it exists (default false).")] bool overwrite = false,
        CancellationToken cancellationToken = default) =>
        workspace.Root.Write(handle, new UTF8Encoding(false).GetBytes(text ?? string.Empty), overwrite, cancellationToken);

    [McpServerTool(Name = "job_status", Title = "Jobs — Status", ReadOnly = true)]
    [Description("State (Working, Completed, Failed, Cancelled), last progress, outputs and error of a long-running job. Research-grade, alpha, not for clinical or diagnostic use.")]
    public JobSnapshot JobStatus(
        [Description("Job id returned when the job was started.")] string jobId) =>
        workspace.Jobs.Get(jobId);

    [McpServerTool(Name = "job_list", Title = "Jobs — List", ReadOnly = true)]
    [Description("List the retained jobs, oldest first. Research-grade, alpha, not for clinical or diagnostic use.")]
    public IReadOnlyList<JobSnapshot> JobList() => workspace.Jobs.List();

    [McpServerTool(Name = "job_cancel", Title = "Jobs — Cancel", ReadOnly = false)]
    [Description("Request cooperative cancellation of a working job; Cancelled is true only when this call signalled a working job, false for unknown or finished jobs. Research-grade, alpha, not for clinical or diagnostic use.")]
    public JobCancelResult JobCancel(
        [Description("Job id returned when the job was started.")] string jobId) =>
        new(jobId, workspace.Jobs.Cancel(jobId));

    [McpServerTool(Name = "provenance_list", Title = "Provenance — List Records", ReadOnly = true)]
    [Description("Return the provenance records of the tool calls of this workspace in call order (tool, version, inputs with SHA-256, parameters, outputs, status). Research-grade, alpha, not for clinical or diagnostic use.")]
    public IReadOnlyList<ProvenanceRecord> ProvenanceList(
        [Description("Only the last N records; omit for all.")] int? last = null) =>
        workspace.Provenance.Read(last);

    [McpServerTool(Name = "provenance_block", Title = "Provenance — Report Block", ReadOnly = true)]
    [Description("Render the provenance records as the text block to attach to a reported result (tools in call order, envelope notes, caveat). Research-grade, alpha, not for clinical or diagnostic use.")]
    public string ProvenanceBlock(
        [Description("Only the last N records; omit for all.")] int? last = null) =>
        ProvenanceLog.RenderBlock(workspace.Provenance.Read(last));

    // Longest prefix of buffer[..filled] that ends on a UTF-8 character boundary.
    private static int WholeCharacterPrefix(byte[] buffer, int filled)
    {
        int i = filled - 1;
        int continuation = 0;
        while (i >= 0 && continuation < 3 && (buffer[i] & 0xC0) == 0x80)
        {
            i--;
            continuation++;
        }
        if (i < 0) return filled;
        byte lead = buffer[i];
        int needed = 1;
        if (lead >= 0xF0) needed = 4;
        else if (lead >= 0xE0) needed = 3;
        else if (lead >= 0xC0) needed = 2;
        return needed > continuation + 1 ? i : filled;
    }
}
