# sam_write

Validate SAM text (SAMv1) and write header and alignment records to a file (LF line ends). Creates or overwrites the file; nothing is written when a line is invalid.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `sam_write` |
| **Method ID** | `SequenceIO.WriteSam` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Reads SAM text with the `sam_parse` rules and writes header and alignment lines to a file with LF line ends. Nothing is written when a line is invalid.

## Core Documentation Reference

- Source: [SequenceIO.Sam.cs#L416](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/SequenceIO.Sam.cs#L416)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `filePath` | string | Yes | File path to write SAM output |
| `content` | string | Yes | SAM format content to write |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `filePath` | string | File written |
| `headerLinesWritten` | integer | Header lines |
| `recordsWritten` | integer | Alignment lines |

## Errors

| Code | Message |
|------|---------|
| 1001 | filePath cannot be null or empty |
| 1002 | content cannot be null or empty |
| 1003 | SAM line N: <violation> |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "sam_write",
  "arguments": {
    "filePath": "/data/out.sam",
    "content": "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ref\tLN:45\nr001\t99\tref\t7\t30\t8M2I4M1D3M\t=\t37\t39\tTTAGATAAAGGATACTG\t*\tNM:i:1\n"
  }
}
```

**Response:**
```json
{
  "filePath": "/data/out.sam",
  "headerLinesWritten": 2,
  "recordsWritten": 1
}
```

## See Also

- [sam_parse](sam_parse.md)
