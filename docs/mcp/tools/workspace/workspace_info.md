# workspace_info

Describe this server's workspace: server identity, the reserved directory name and the two read caps.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Workspace |
| **Tool Name** | `workspace_info` |
| **Method ID** | `WorkspaceTools.WorkspaceInfo` |
| **Version** | 1.0.0 |
| **Stability** | Stable |
| **Read-Only** | Yes |

## Description

Returns the identity of the MCP server that owns the workspace (`server`, `version`), the name of the reserved
top-level directory that holds the provenance log and that no handle can address (`reservedDirectory`, `.seqeron`),
the largest number of bytes `workspace_read_text` accepts (`maxReadBytes`, 1,048,576), what that tool reads when
`maxBytes` is omitted (`defaultReadBytes`, 65,536 — both are reported because the maximum alone over-states the
default by a factor of 16), and the research-grade `disclaimer` that every provenance record also carries. The workspace root itself is
server configuration (environment variable `SEQERON_WORKSPACE_ROOT`) and is deliberately **not** part of the result:
no tool result or error message of this server reveals an absolute path. MCP Roots are deprecated and were
informational only, so the root is never a tool parameter. Takes no arguments.

## Core Documentation Reference

- Source: [WorkspaceTools.cs#L33](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/WorkspaceTools.cs#L33)
- Algorithm doc: [Workspace_Helper.md](../../../algorithms/Mcp/Workspace_Helper.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| — | — | — | — | No parameters |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `server` | string | Name of the MCP server that owns this workspace |
| `version` | string | Version of that server |
| `reservedDirectory` | string | Reserved top-level directory (`.seqeron`); not addressable by any handle |
| `maxReadBytes` | integer | Largest `maxBytes` accepted by `workspace_read_text` (1,048,576) |
| `defaultReadBytes` | integer | Bytes `workspace_read_text` reads when `maxBytes` is omitted (65,536) |
| `disclaimer` | string | Research-grade, alpha, not for clinical or diagnostic use. |

## Errors

| Code | Message |
|------|---------|
| 1001 | No workspace root is configured: set the environment variable SEQERON_WORKSPACE_ROOT to an existing directory. |
| 1001 | The workspace root is not an existing directory. |

## Examples

### Example 1: Workspace of a configured server

**User Prompt:**
> What workspace are you working in?

**Expected Tool Call:**
```json
{
  "tool": "workspace_info",
  "arguments": {}
}
```

**Response:**
```json
{
  "server": "Seqeron.Mcp.Population",
  "version": "1.0.0",
  "reservedDirectory": ".seqeron",
  "maxReadBytes": 1048576,
  "defaultReadBytes": 65536,
  "disclaimer": "Research-grade, alpha, not for clinical or diagnostic use."
}
```

No absolute path appears in the result: the root is configuration, not information for the model.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## References

- Model Context Protocol. *Roots* (deprecated as of 2026-07-28; "informational guidance rather than an access-control mechanism"). https://modelcontextprotocol.io/specification/2026-07-28/client/roots
- Model Context Protocol. *Local Server Security*. https://modelcontextprotocol.io/docs/2026-07-28/tutorials/security/local-server-security

## See Also

- [workspace_list](workspace_list.md), [workspace_describe](workspace_describe.md), [workspace_read_text](workspace_read_text.md)
