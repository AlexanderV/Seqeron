# workspace_list

List files and directories of the workspace; a link met while listing is reported but not descended.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Workspace |
| **Tool Name** | `workspace_list` |
| **Method ID** | `WorkspaceRoot.List` |
| **Version** | 1.0.0 |
| **Stability** | Stable |
| **Read-Only** | Yes |

## Description

Lists one directory of the workspace, or the whole sub-tree when `recursive` is true. `directory` is a root-relative
handle with `/` separators; the empty string (the default) lists the workspace root. Entries are returned
directory-by-directory, sorted by name with an ordinal comparison, and each carries its root-relative `path`, its
`size` in bytes and an `isDirectory` flag. A symbolic link *met while listing a directory* is reported as an entry
with `size` 0 and `isDirectory` false and is **not** descended, so a recursive listing cannot be steered outside the
root and the target of a link is not disclosed. A link given as `directory` is a handle like any other and is resolved
by the usual canonicalize-then-compare rule, so `directory = "link_in"` lists the entries of the link's target; nothing
is weakened by that, because containment is decided on the canonical path. The reserved directory (`.seqeron`, which
holds the provenance log) is never listed and cannot be addressed: `directory = ".seqeron"` is rejected on every
operating system, and so is any handle whose canonical form lands inside it — a directory that resolves back to the
root through a link does not list `.seqeron` either. `directory` must
name an existing directory; a `..` segment, an absolute, drive, UNC or device path, a backslash, a Windows reserved
device name or a path that leaves the root after every link has been followed is rejected without touching the file
system.

## Core Documentation Reference

- Source: [WorkspaceRoot.cs#L294](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/WorkspaceRoot.cs#L294)
- Algorithm doc: [Workspace_Helper.md](../../../algorithms/Mcp/Workspace_Helper.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `directory` | string | No | `""` | Root-relative directory handle with `/` separators; empty string lists the workspace root |
| `recursive` | boolean | No | false | List sub-directories recursively (a link met while listing is not descended) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (result) | array | `{ path, size, isDirectory }` per entry, sorted by name within each directory |
| `path` | string | Root-relative handle of the entry, `/` separated |
| `size` | integer | Size in bytes for a file; 0 for a directory or a link |
| `isDirectory` | boolean | True for a directory; false for a file and for any link |

## Errors

| Code | Message |
|------|---------|
| 1001 | Invalid workspace handle: … (`ParentSegment`, `Absolute`, `Backslash`, `ReservedPath`, `EscapesRoot`, …) |
| 1001 | No directory at '<directory>'. |
| 1001 | The directory '<directory>' cannot be listed. |

## Examples

### Example 1: List the workspace root

**User Prompt:**
> What files are in the workspace?

**Expected Tool Call:**
```json
{
  "tool": "workspace_list",
  "arguments": {}
}
```

**Response:**
```json
[
  { "path": "notes", "size": 0, "isDirectory": true },
  { "path": "reads", "size": 0, "isDirectory": true }
]
```

The reserved directory `.seqeron` is present on disk but is never listed.

### Example 2: One directory, recursively

**User Prompt:**
> List everything under notes.

**Expected Tool Call:**
```json
{
  "tool": "workspace_list",
  "arguments": { "directory": "notes", "recursive": true }
}
```

**Response:**
```json
[
  { "path": "notes/abc.txt", "size": 3, "isDirectory": false }
]
```

## Performance

- **Time Complexity:** O(entries) (recursive: the whole sub-tree)
- **Space Complexity:** O(entries)

## References

- MITRE. *CWE-59: Improper Link Resolution Before File Access ('Link Following')*. https://cwe.mitre.org/data/definitions/59.html
- Model Context Protocol. *Resources* ("Servers MUST sanitize file paths to prevent directory traversal attacks"). https://modelcontextprotocol.io/specification/2026-07-28/server/resources

## See Also

- [workspace_describe](workspace_describe.md), [workspace_read_text](workspace_read_text.md), [workspace_info](workspace_info.md)
