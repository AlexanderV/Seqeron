# workspace_write_text

Write UTF-8 text to a workspace file and return its handle; never silently replaces a file.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Workspace |
| **Tool Name** | `workspace_write_text` |
| **Method ID** | `WorkspaceRoot.Write` |
| **Version** | 1.0.0 |
| **Stability** | Stable |
| **Read-Only** | No |

## Description

Writes `text` as UTF-8 **without a byte-order mark** to the file named by `handle` and returns the resulting handle
(`path`, `size`, `sha256`), so the caller immediately has the content identity of what it just produced. Missing
parent directories are created inside the root. An existing file is a refusal, not a surprise: without
`overwrite = true` the call fails with "already exists" and the file on disk is untouched; a directory at the target
path always fails. After the file has been created, containment is checked **again** and the new file is deleted if
the check fails, which narrows (but cannot close) the check-then-use window of CWE-367 against a concurrent local
process that swaps a directory for a link. `handle` follows the workspace handle grammar — no `..`, no absolute,
drive, UNC or device path, no backslash, no empty or `.` segment, no Windows reserved character or device name, no
segment ending in a space or period, not the reserved directory, and the canonical path must stay inside the
canonical root once every symbolic link has been followed — so a write through a link that leaves the workspace is
refused and nothing is created outside it. This is the only non-read-only workspace tool other than
[job_cancel](job_cancel.md).

## Core Documentation Reference

- Source: [WorkspaceRoot.cs#L263](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/WorkspaceRoot.cs#L263)
- Algorithm doc: [Workspace_Helper.md](../../../algorithms/Mcp/Workspace_Helper.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `handle` | string | Yes | — | Root-relative file handle with `/` separators |
| `text` | string | Yes | — | Text to write, encoded as UTF-8 (no byte-order mark); an empty string writes a 0-byte file |
| `overwrite` | boolean | No | false | Replace the file if it exists |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `path` | string | The handle as supplied |
| `size` | integer | Number of bytes written |
| `sha256` | string | SHA-256 of the written bytes, 64 lower-case hex characters |

## Errors

| Code | Message |
|------|---------|
| 1001 | '<handle>' already exists. |
| 1001 | '<handle>' cannot be written (a parent is a file, or permission denied). |
| 1001 | Invalid workspace handle: … (`ParentSegment`, `Absolute`, `Backslash`, `ReservedPath`, `EscapesRoot`, …) |
| 1001 | '<handle>' is not a regular file (a pipe, socket or device node is never read or written through a handle). |

## Examples

### Example 1: Write a new file

**User Prompt:**
> Save the note "abc" as notes/n.txt.

**Expected Tool Call:**
```json
{
  "tool": "workspace_write_text",
  "arguments": { "handle": "notes/n.txt", "text": "abc" }
}
```

**Response:**
```json
{
  "path": "notes/n.txt",
  "size": 3,
  "sha256": "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
}
```

The digest of the written bytes is the published SHA-256 of `abc` (FIPS 180-4), so the handle can be quoted in a
provenance record without re-reading the file.

### Example 2: Replace an existing file

**User Prompt:**
> Overwrite notes/n.txt with "other".

**Expected Tool Call:**
```json
{
  "tool": "workspace_write_text",
  "arguments": { "handle": "notes/n.txt", "text": "other", "overwrite": true }
}
```

**Response:**
```json
{
  "path": "notes/n.txt",
  "size": 5,
  "sha256": "d9298a10d1b0735837dc4bd85dac641b0f3cef27a47e5d53a54f2f3f5b2fcffa"
}
```

Without `overwrite` the same call fails and leaves the previous content in place.

## Performance

- **Time Complexity:** O(bytes written), plus one containment re-check
- **Space Complexity:** O(1) beyond the encoded text

## References

- MITRE. *CWE-367: Time-of-check Time-of-use (TOCTOU) Race Condition*. https://cwe.mitre.org/data/definitions/367.html
- MITRE. *CWE-59: Improper Link Resolution Before File Access*. https://cwe.mitre.org/data/definitions/59.html
- NIST. 2015. *FIPS 180-4: Secure Hash Standard*. https://doi.org/10.6028/NIST.FIPS.180-4

## See Also

- [workspace_describe](workspace_describe.md), [workspace_read_text](workspace_read_text.md), [provenance_list](provenance_list.md)
