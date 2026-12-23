# gff_document

Parse a whole GFF3 document: version, ##sequence-region lines, other ## directives, feature records (with Target/Gap), comment and ### lines with their positions, and the ##FASTA sequences.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `gff_document` |
| **Method ID** | `GffParser.ParseDocument` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

`comments[].recordIndex` is the record the line stands before (`count` = after the last record). The `##FASTA` section (or a line starting with `>`) is read under `sequenceAlphabet`; a character outside it is an error. Malformed feature lines are skipped.

## Core Documentation Reference

- Source: [GffParser.cs#L521](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/GffParser.cs#L521)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `content` | string | Yes | GFF document content |
| `format` | string | No | Input format: 'gff3', 'gtf', 'gff2', or 'auto' (default) |
| `sequenceAlphabet` | string | No | Alphabet of the ##FASTA sequences |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `version` | string? | ##gff-version text |
| `sequenceRegions` | array | seqid, start, end |
| `directives` | array | Other ## lines |
| `records` | array | Feature records as in gff_parse |
| `comments` | array | recordIndex, text |
| `directivePositions` | array | recordIndex, commentIndex, text of each `##` directive |
| `sequences` | array | id, description, sequence, length |
| `count` | integer | Number of records |

## Errors

| Code | Message |
|------|---------|
| 1001 | Content cannot be null or empty |
| 1002 | Invalid format |
| 1003 | Invalid sequenceAlphabet |
| 1004 | Sequence character outside the alphabet |

## Examples

### Example 1: Parse a GFF3 document

**Expected Tool Call:**
```json
{
  "tool": "gff_document",
  "arguments": {
    "content": "##gff-version 3\n##sequence-region c 1 12\n# note\nc\ts\tgene\t1\t12\t.\t+\t.\tID=g\nc\ts\tmRNA\t1\t12\t.\t+\t.\tID=t;Parent=g\nc\ts\texon\t1\t12\t.\t+\t.\tParent=t\n###\n##FASTA\n>c\nACGTACGTACGT\n"
  }
}
```

**Response:**
```json
{
  "version": "3",
  "sequenceRegions": [
    {
      "seqid": "c",
      "start": 1,
      "end": 12
    }
  ],
  "directives": [],
  "records": [
    {
      "seqid": "c",
      "source": "s",
      "type": "gene",
      "start": 1,
      "end": 12,
      "length": 12,
      "strand": "+",
      "attributes": {
        "ID": "g"
      },
      "geneName": "g"
    },
    {
      "seqid": "c",
      "source": "s",
      "type": "mRNA",
      "start": 1,
      "end": 12,
      "length": 12,
      "strand": "+",
      "attributes": {
        "ID": "t",
        "Parent": "g"
      },
      "geneName": "t"
    },
    {
      "seqid": "c",
      "source": "s",
      "type": "exon",
      "start": 1,
      "end": 12,
      "length": 12,
      "strand": "+",
      "attributes": {
        "Parent": "t"
      }
    }
  ],
  "comments": [
    {
      "recordIndex": 0,
      "text": "# note"
    },
    {
      "recordIndex": 3,
      "text": "###"
    }
  ],
  "sequences": [
    {
      "id": "c",
      "sequence": "ACGTACGTACGT",
      "length": 12
    }
  ],
  "count": 3
}
```

## See Also

- [gff_parse](gff_parse.md)
- [gff_convert](gff_convert.md)
