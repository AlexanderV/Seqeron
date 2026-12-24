# fasta_fetch_region

Fetch a region of a FASTA or FASTQ file (plain or BGZF) of the workspace like 'samtools faidx' (1-based, inclusive), optionally reverse complemented.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `fasta_fetch_region` |
| **Method ID** | `IndexedFasta.Fetch` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Returns the bases of one region given as a samtools region string; coordinates are 1-based and inclusive, letters are returned as stored. A start past the end gives an empty sequence; an explicit start of 0 is refused (samtools 1.19 returns an empty sequence or the whole sequence there). The `.fai` file is used if present and is trusted as samtools trusts it; rebuild it with `fasta_build_index` after changing the FASTA. Without it the file is indexed in memory and nothing is written.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [IndexedFasta.cs#L291](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/IndexedFasta.cs#L291)
- Algorithm: [Indexed_FASTA_Access.md](../../../algorithms/FileIO/Indexed_FASTA_Access.md)

## Workspace

Files are addressed by handles: root-relative paths inside the directory named by the server's environment variable `SEQERON_WORKSPACE_ROOT` ([workspace tools](../workspace/workspace_info.md), served by the Parsers server too). Each call appends one provenance record with the SHA-256 of its inputs, so its running time includes hashing the whole file.

The examples use a workspace file `ref.fa` with this content (run in the order index, then fetch):

```text
>chr1 test chromosome
ACGTACGTAC
GGGGCCCCAA
TTTT
>chr2
acgtNNRY
```

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fastaHandle` | string | Yes | Workspace handle of the FASTA or FASTQ file (plain or BGZF) |
| `region` | string | Yes | samtools region: name, name:start-end, name:start-, name:-end, {name}:start-end |
| `reverseComplement` | boolean | No | Return the reverse complement, as samtools faidx -i |
| `faiHandle` | string? | No | Handle of the .fai (default: fastaHandle + '.fai' if it exists, else indexed in memory) |
| `maxBases` | integer | No | Largest number of bases returned |
| `gziHandle` | string? | No | BGZF only: handle of the .gzi (default: fastaHandle + '.gzi' if present, else built in memory) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `region` | string | The region as given |
| `sequence` | string | Bases as stored, without line breaks |
| `length` | integer | Length of the whole fetched region |
| `truncated` | boolean | True if sequence holds only the first maxBases bases |
| `reverseComplement` | boolean | Whether the sequence is reverse complemented |
| `indexHandle` | string? | Handle of the .fai used; omitted if the file was indexed in memory |
| `gziHandle` | string? | BGZF only: handle of the .gzi used |

## Errors

| Code | Message |
|------|---------|
| 1001 | maxBases must be between 1 and 1048576. |
| 1002 | Reference '<name>' is not in the index. |
| 1003 | Invalid workspace handle / No file at '<handle>'. |
| 2001 | Malformed region, start below 1 or after the end. |
| 2002 | The index does not fit the file. |

## Examples

**User Prompt:**
> Show bases 8 to 13 of chr1 from ref.fa.

### Example 1: Fetch across a line break

**Expected Tool Call:**
```json
{
  "tool": "fasta_fetch_region",
  "arguments": {
    "fastaHandle": "ref.fa",
    "region": "chr1:8-13"
  }
}
```

**Response:**
```json
{
  "region": "chr1:8-13",
  "sequence": "TACGGG",
  "length": 6,
  "truncated": false,
  "reverseComplement": false,
  "indexHandle": "ref.fa.fai"
}
```

### Example 2: Reverse complement

**Expected Tool Call:**
```json
{
  "tool": "fasta_fetch_region",
  "arguments": {
    "fastaHandle": "ref.fa",
    "region": "chr2",
    "reverseComplement": true
  }
}
```

**Response:**
```json
{
  "region": "chr2",
  "sequence": "RYNNacgt",
  "length": 8,
  "truncated": false,
  "reverseComplement": true,
  "indexHandle": "ref.fa.fai"
}
```

### Example 3: Region past the end is truncated

**Expected Tool Call:**
```json
{
  "tool": "fasta_fetch_region",
  "arguments": {
    "fastaHandle": "ref.fa",
    "region": "chr1:20-100"
  }
}
```

**Response:**
```json
{
  "region": "chr1:20-100",
  "sequence": "ATTTT",
  "length": 5,
  "truncated": false,
  "reverseComplement": false,
  "indexHandle": "ref.fa.fai"
}
```

## Performance

- **Time Complexity:** O(r) for a region of r bases with a `.fai` (plus O(n) provenance hashing); O(n) without one
- **Space Complexity:** O(r)

## See Also

- [fasta_build_index](fasta_build_index.md) - Write the .fai index
- [fasta_parse](fasta_parse.md) - Parse FASTA text
