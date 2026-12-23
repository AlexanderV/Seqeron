# phylip_parse

Parse a PHYLIP alignment (Biopython 'phylip', 'phylip-sequential', 'phylip-relaxed' layouts). The header's sequence and site counts are enforced.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `phylip_parse` |
| **Method ID** | `SequenceIO.ParsePhylip` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Parses a PHYLIP alignment. `interleaved` (Biopython `phylip`: ten-character names; also one sequence per line), `sequential` (`phylip-sequential`, wrapped sequences) and `relaxed` (`phylip-relaxed`, name = first word). The two ten-character layouts cannot be told apart reliably, so state `sequential` for wrapped sequential files. The header counts are enforced.

## Core Documentation Reference

- Source: [SequenceIO.Alignment.cs#L46](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/SequenceIO.Alignment.cs#L46)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `content` | string | Yes | PHYLIP format content to parse |
| `format` | string | No | Layout: 'interleaved' (default; 10-character names, also one line per sequence), 'sequential' (10-character names, wrapped sequences), or 'relaxed' (name = first word) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `entries` | array | name, sequence, length |
| `count` | integer | Number of sequences |

## Errors

| Code | Message |
|------|---------|
| 1001 | content cannot be null or empty |
| 1002 | Invalid format |
| 1003 | PHYLIP: <violation> |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "phylip_parse",
  "arguments": {
    "content": " 2 12\nHuman     ACGTACGTAC GT\nChimp     ACGTACGAAC AT\n"
  }
}
```

**Response:**
```json
{
  "entries": [
    {
      "name": "Human",
      "sequence": "ACGTACGTACGT",
      "length": 12
    },
    {
      "name": "Chimp",
      "sequence": "ACGTACGAACAT",
      "length": 12
    }
  ],
  "count": 2
}
```

## See Also

- [phylip_write](phylip_write.md)
- [clustal_parse](clustal_parse.md)
