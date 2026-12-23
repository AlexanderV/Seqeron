# workspace_describe

Return the handle of a workspace file: root-relative path, size in bytes and SHA-256.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Workspace |
| **Tool Name** | `workspace_describe` |
| **Method ID** | `WorkspaceRoot.Describe` |
| **Version** | 1.0.0 |
| **Stability** | Stable |
| **Read-Only** | Yes |

## Description

Identifies a workspace file by its content rather than by its name: the result is the `path` as supplied, the `size`
in bytes and `sha256`, the SHA-256 digest of the file's bytes (NIST FIPS 180-4) as 64 lower-case hexadecimal
characters. The digest is computed by streaming the file through a fixed-size buffer, so the value does not depend on
the file size or on buffering (the empty file hashes to `e3b0c442…b855`, `abc` to `ba7816bf…15ad`). Such a handle is
what every other workspace tool and every provenance record consumes, so two runs that quote the same handle
demonstrably used the same bytes. `handle` is a root-relative path with `/` separators and is never decoded:
`%2e%2e/x.txt` addresses a literal directory named `%2e%2e`. A `..` segment, an absolute, drive, UNC or device path, a
backslash, an empty or `.` segment, a Windows reserved character or device name, a segment ending in a space or
period, the reserved directory `.seqeron`, or any path that leaves the root once every symbolic link has been
followed is rejected before the file system is touched. A directory or a missing file is reported as not found.

## Core Documentation Reference

- Source: [WorkspaceRoot.cs#L228](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/WorkspaceRoot.cs#L228)
- Algorithm doc: [Workspace_Helper.md](../../../algorithms/Mcp/Workspace_Helper.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `handle` | string | Yes | — | Root-relative file handle with `/` separators (no `..`, no absolute or drive paths, no backslash) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `path` | string | The handle as supplied, root-relative and `/` separated |
| `size` | integer | File length in bytes |
| `sha256` | string | SHA-256 of the file content, 64 lower-case hex characters (FIPS 180-4) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Invalid workspace handle: … (`ParentSegment`, `Absolute`, `DriveOrUnc`, `Backslash`, `EmptySegment`, `DotSegment`, `IllegalCharacter`, `TrailingDotOrSpace`, `ReservedDeviceName`, `ReservedPath`, `EscapesRoot`) |
| 1001 | No file at '<handle>'. |
| 1001 | The file '<handle>' cannot be read. |
| 1001 | '<handle>' is not a regular file (a pipe, socket or device node is never read or written through a handle). |

## Examples

### Example 1: Digest of a three-byte file

**User Prompt:**
> What is the checksum of notes/abc.txt?

**Expected Tool Call:**
```json
{
  "tool": "workspace_describe",
  "arguments": { "handle": "notes/abc.txt" }
}
```

**Response:**
```json
{
  "path": "notes/abc.txt",
  "size": 3,
  "sha256": "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
}
```

The published SHA-256 of the message `abc` (FIPS 180-4 / RFC 6234 TEST1).

### Example 2: Empty file

**User Prompt:**
> Describe the empty placeholder file.

**Expected Tool Call:**
```json
{
  "tool": "workspace_describe",
  "arguments": { "handle": "notes/empty.txt" }
}
```

**Response:**
```json
{
  "path": "notes/empty.txt",
  "size": 0,
  "sha256": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
}
```

The defined digest of the zero-length message (NIST CAVP, `Len = 0`).

## Performance

- **Time Complexity:** O(size) for the digest, plus O(segments) file-system lookups for containment
- **Space Complexity:** O(1) — one fixed 81,920-byte buffer, independent of the file size

## References

- NIST. 2015. *FIPS 180-4: Secure Hash Standard*. https://doi.org/10.6028/NIST.FIPS.180-4
- Eastlake, D., Hansen, T. 2011. *RFC 6234: US Secure Hash Algorithms*. https://www.rfc-editor.org/rfc/rfc6234
- MITRE. *CWE-22: Improper Limitation of a Pathname to a Restricted Directory*. https://cwe.mitre.org/data/definitions/22.html

## See Also

- [workspace_read_text](workspace_read_text.md), [workspace_write_text](workspace_write_text.md), [workspace_list](workspace_list.md), [provenance_list](provenance_list.md)
