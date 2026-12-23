# workspace_read_text

Read the beginning of a workspace file as UTF-8 text, capped and never splitting a character.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Workspace |
| **Tool Name** | `workspace_read_text` |
| **Method ID** | `WorkspaceTools.WorkspaceReadText` |
| **Version** | 1.0.0 |
| **Stability** | Stable |
| **Read-Only** | Yes |

## Description

Reads at most `maxBytes` bytes from the start of a workspace file and decodes them as UTF-8. The cap exists so that
bulk data stays out of the model context; its default of 65,536 bytes is a design limit, not a value taken from a
specification, and it can be raised per call up to 1,048,576 bytes. When the file is larger than the cap, the returned
`text` is the longest prefix of the read bytes that ends on a UTF-8 character boundary — a multi-byte character is
never cut in half, so the text never contains a replacement character — and `truncated` is true. A file whose size is
exactly the cap is returned whole with `truncated` false. `size` is always the full length of the file on disk, not
the length of the returned text, so a caller can tell how much was left behind. `handle` follows the workspace handle
grammar and is never decoded; use [workspace_describe](workspace_describe.md) when the digest rather than the content
is wanted, and a domain tool (not this one) for files meant to be parsed.

## Core Documentation Reference

- Source: [WorkspaceTools.cs#L51](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/WorkspaceTools.cs#L51)
- Algorithm doc: [Workspace_Helper.md](../../../algorithms/Mcp/Workspace_Helper.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `handle` | string | Yes | — | Root-relative file handle with `/` separators |
| `maxBytes` | integer | No | 65536 | Maximum number of bytes to read, 1 to 1,048,576 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `handle` | string | The handle as supplied |
| `size` | integer | Full length of the file in bytes |
| `text` | string | Decoded prefix; whole UTF-8 characters only |
| `truncated` | boolean | True when the file is longer than `maxBytes` |

## Errors

| Code | Message |
|------|---------|
| 1001 | maxBytes must be between 1 and 1048576 (the default is 65536). (`WorkspaceError.TooLarge`) |
| 1001 | Invalid workspace handle: … (`ParentSegment`, `Absolute`, `Backslash`, `ReservedPath`, `EscapesRoot`, …) |
| 1001 | No file at '<handle>'. |
| 1001 | '<handle>' is not a regular file (a pipe, socket or device node is never read or written through a handle). |

## Examples

### Example 1: Small file read whole

**User Prompt:**
> Show me what is in notes/abc.txt.

**Expected Tool Call:**
```json
{
  "tool": "workspace_read_text",
  "arguments": { "handle": "notes/abc.txt" }
}
```

**Response:**
```json
{ "handle": "notes/abc.txt", "size": 3, "text": "abc", "truncated": false }
```

### Example 2: Cap reached

**User Prompt:**
> Just show me the first two bytes of notes/abc.txt.

**Expected Tool Call:**
```json
{
  "tool": "workspace_read_text",
  "arguments": { "handle": "notes/abc.txt", "maxBytes": 2 }
}
```

**Response:**
```json
{ "handle": "notes/abc.txt", "size": 3, "text": "ab", "truncated": true }
```

`size` is the full length of the file (3 bytes) while the text holds only the 2 bytes the cap allowed, so
`truncated` is true.

## Performance

- **Time Complexity:** O(min(size, maxBytes))
- **Space Complexity:** O(min(size, maxBytes)) for the returned buffer

## References

- The Unicode Consortium. *The Unicode Standard*, UTF-8 encoding form (a code point is 1–4 bytes; a sequence must not be split). https://www.unicode.org/versions/latest/
- Model Context Protocol. *Resources*. https://modelcontextprotocol.io/specification/2026-07-28/server/resources

## See Also

- [workspace_describe](workspace_describe.md), [workspace_write_text](workspace_write_text.md), [workspace_list](workspace_list.md)
