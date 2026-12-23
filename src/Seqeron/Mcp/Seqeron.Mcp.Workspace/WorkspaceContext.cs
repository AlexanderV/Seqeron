using Microsoft.Extensions.DependencyInjection;

namespace Seqeron.Mcp.Workspace;

// Research-grade, alpha, not for clinical or diagnostic use.

/// <summary>
/// Composition of the workspace helper (DI singleton): root, job manager, provenance log and server identity. Named
/// <c>WorkspaceContext</c> because a type named <c>Workspace</c> would collide with the namespace
/// <c>Seqeron.Mcp.Workspace</c> for every consumer inside <c>Seqeron.Mcp.*</c> (CS0118).
/// <para>See docs/Evidence/MCP-WORKSPACE-001-Evidence.md (DEC-1, DEC-2, DEC-5, DEC-7). Research-grade, alpha, not for clinical or diagnostic use.</para>
/// </summary>
public sealed class WorkspaceContext
{
    /// <summary>Creates the context of one server.</summary>
    public WorkspaceContext(WorkspaceRoot root, string serverName, string serverVersion, JobManager? jobs = null)
    {
        Root = root ?? throw new ArgumentNullException(nameof(root));
        ServerName = serverName ?? throw new ArgumentNullException(nameof(serverName));
        ServerVersion = serverVersion ?? throw new ArgumentNullException(nameof(serverVersion));
        Jobs = jobs ?? new JobManager();
        Provenance = new ProvenanceLog(root);
    }

    /// <summary>The workspace root.</summary>
    public WorkspaceRoot Root { get; }

    /// <summary>Long-running jobs.</summary>
    public JobManager Jobs { get; }

    /// <summary>Provenance log of the root.</summary>
    public ProvenanceLog Provenance { get; }

    /// <summary>Name of the MCP server that owns this context.</summary>
    public string ServerName { get; }

    /// <summary>Version of the MCP server that owns this context.</summary>
    public string ServerVersion { get; }

    /// <summary>Starts the provenance scope of one tool call.</summary>
    /// <exception cref="ArgumentException">A tool name or version with an unpaired surrogate, which RFC 8785 cannot
    /// canonicalize (section 3.2.2.2); rejected here so that the record can always be written (INV-10).</exception>
    public ToolCallScope BeginCall(string tool, string toolVersion)
    {
        ArgumentException.ThrowIfNullOrEmpty(tool);
        ArgumentNullException.ThrowIfNull(toolVersion);
        ProvenanceHash.EnsureValidUnicode(tool, nameof(tool));
        ProvenanceHash.EnsureValidUnicode(toolVersion, nameof(toolVersion));
        return new ToolCallScope(this, tool, toolVersion);
    }
}

/// <summary>Registration of the workspace helper in the host of an MCP server.</summary>
public static class WorkspaceServiceCollectionExtensions
{
    /// <summary>
    /// Registers one <see cref="WorkspaceContext"/> singleton whose root comes from the environment variable
    /// <see cref="WorkspaceRoot.EnvironmentVariable"/>. The root is resolved on first use, so a server without a configured
    /// workspace still starts and only the workspace tools report <see cref="WorkspaceError.NotConfigured"/>.
    /// Register the tools with <c>.WithTools&lt;WorkspaceTools&gt;()</c>. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    public static IServiceCollection AddSeqeronWorkspace(this IServiceCollection services, string serverName, string serverVersion)
    {
        ArgumentNullException.ThrowIfNull(services);
        return services.AddSingleton(_ => new WorkspaceContext(WorkspaceRoot.FromEnvironment(), serverName, serverVersion));
    }
}
