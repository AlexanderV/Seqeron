# Seqeron.Mcp.Workspace

Shared MCP **library** — **workspace file handles (path containment + SHA-256), long-running jobs, per-call provenance.**

This project is **not a server**: it has no `Program.cs` and no stdio transport, and it is never registered in an MCP
client on its own. It is referenced by the Seqeron MCP servers, which gain **10 tools** from it — the same validated
helper in every server instead of eleven copies of a path check. Every tool carries an explicit JSON input/output schema
and a Schema+Binding test, with a per-tool doc under
[`docs/mcp/tools/workspace/`](../../../../docs/mcp/tools/workspace). The design, its sources and its limits:
[`docs/algorithms/Mcp/Workspace_Helper.md`](../../../../docs/algorithms/Mcp/Workspace_Helper.md).

Research-grade, alpha, not for clinical or diagnostic use.

## Opt in

A server opts in with one project reference, one registration and one tool type — nothing else changes:

```xml
<ProjectReference Include="..\Seqeron.Mcp.Workspace\Seqeron.Mcp.Workspace.csproj" />
```

```csharp
builder.Services.AddSeqeronWorkspace("Seqeron.Mcp.Population", "1.0.0");

builder.Services
    .AddMcpServer(/* ... */)
    .WithStdioServerTransport()
    .WithTools<PopulationTools>()
    .WithTools<WorkspaceTools>();
```

The workspace root is **server configuration, never a model parameter** (MCP Roots are deprecated and were informational
only): set `SEQERON_WORKSPACE_ROOT` to an existing directory, or call `WorkspaceRoot.Open(path)` in code. A server whose
variable is unset still starts; only the workspace tools then report `NotConfigured`. The root path itself is never
revealed to the client.

A domain tool records what it did in three lines:

```csharp
using ToolCallScope call = workspace.BeginCall("diversity_statistics", "1.0.0");
FileHandle input = call.Input(readsHandle);   // described + remembered (PROV-O: used)
call.Param("k", "21");
call.Complete();                              // exactly one provenance record per call
```

## Tools (10)

| Tool | Description |
|------|-------------|
| `workspace_info` | Describe this server's workspace: server name and version, the reserved directory name and the read cap. Never reveals the root path. |
| `workspace_list` | List files and directories of the workspace; a link met while listing is reported but not descended. |
| `workspace_describe` | Return the handle of a workspace file: root-relative path, size in bytes and SHA-256 (64 lower-case hex). |
| `workspace_read_text` | Read the beginning of a workspace file as UTF-8 text, at most `maxBytes` bytes; a multi-byte character is never split and `truncated` tells whether more data exists. |
| `workspace_write_text` | Write UTF-8 text (no byte-order mark) to a workspace file, creating parent directories; refuses to replace an existing file unless `overwrite` is true. |
| `job_status` | State (Working, Completed, Failed, Cancelled), last progress, outputs and error of a long-running job. |
| `job_list` | List the retained jobs, oldest first. |
| `job_cancel` | Request cooperative cancellation of a working job; true only when this call signalled a working job, false for unknown or finished jobs. |
| `provenance_list` | Return the provenance records of the tool calls of this workspace in call order (tool, version, inputs with SHA-256, parameters, outputs, status). |
| `provenance_block` | Render the provenance records as the text block to attach to a reported result (tools in call order, envelope notes, caveat). |

## Scope and limits

A handle is a root-relative, `/`-separated path, validated against a portable grammar (no `..`, no absolute, drive, UNC
or device paths, no backslash, no Windows reserved names, never decoded) and accepted only when its canonical,
link-free form stays inside the canonical root. This is a containment boundary **inside one trusted process, not a
sandbox**: a tool body that opens a path itself bypasses it, hard links cannot be told apart by path inspection, the
check-then-use race (CWE-367) is narrowed but not closed, and Windows junctions are untested (validated on Linux only).
Sources and the full limitation list are in the algorithm document above and in
[`docs/Evidence/MCP-WORKSPACE-001-Evidence.md`](../../../../docs/Evidence/MCP-WORKSPACE-001-Evidence.md).

## Tests

```bash
dotnet test tests/Seqeron/Seqeron.Mcp.Workspace.Tests
```
