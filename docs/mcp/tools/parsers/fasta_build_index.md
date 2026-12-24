# fasta_build_index

Index a FASTA or FASTQ file of the workspace (plain or BGZF) like 'samtools faidx' and write the .fai file (and for BGZF the .gzi) into the workspace.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `fasta_build_index` |
| **Method ID** | `IndexedFasta.BuildIndex` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Builds the five-column (FASTA) or six-column (FASTQ) `.fai` index of htslib `faidx.5` and writes it byte for byte as `samtools faidx` / `samtools fqidx` does. An empty record before another one is left out and of duplicate names only the first is indexed, as in samtools. A BGZF file (`bgzip`) is indexed by the offsets of its uncompressed text and its `.gzi` block index is written too; plain gzip is refused (use bgzip). An existing file is replaced only with `overwrite`, and the indexed file itself is never a target.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [IndexedFasta.cs#L148](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/IndexedFasta.cs#L148)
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
| `fastaHandle` | string | Yes | Workspace handle of the FASTA or FASTQ file, plain or BGZF-compressed |
| `faiHandle` | string? | No | Handle of the .fai to write; must end in '.fai' (default: fastaHandle + '.fai') |
| `overwrite` | boolean | No | Replace the .fai file if it exists |
| `maxEntries` | integer | No | Largest number of entries listed in the result |
| `gziHandle` | string? | No | BGZF only: handle of the .gzi to write (default: fastaHandle + '.gzi') |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `fasta` | object | Handle of the indexed file |
| `fai` | object | Handle of the written .fai file |
| `gzi` | object? | BGZF only: handle of the written .gzi file |
| `format` | string | File format |
| `sequenceCount` | integer | Number of indexed sequences |
| `totalLength` | integer | Sum of sequence lengths |
| `entries` | array | First maxEntries index entries |
| `entriesTruncated` | boolean | True if not all entries are listed |

## Errors

| Code | Message |
|------|---------|
| 1001 | faiHandle must end in '.fai' and differ from fastaHandle. |
| 1002 | '<handle>' already exists. |
| 1003 | Invalid workspace handle / No file at '<handle>'. |
| 2001 | The file cannot be indexed (uneven line lengths, blank line inside a sequence, mixed records, no record, plain gzip, corrupt BGZF). |

## Examples

**User Prompt:**
> Index the reference ref.fa in my workspace.

### Example 1: Index a two-sequence reference

**Expected Tool Call:**
```json
{
  "tool": "fasta_build_index",
  "arguments": {
    "fastaHandle": "ref.fa"
  }
}
```

**Response:**
```json
{
  "fasta": {
    "path": "ref.fa",
    "size": 64,
    "sha256": "7e065db78d20973a29eaf659aae41c21d43253c1ec305fb8ef66114d74b46885"
  },
  "fai": {
    "path": "ref.fa.fai",
    "size": 31,
    "sha256": "eb68b42670966108c1433752b8878c629014ab65d7d654c3bbda25dd0bca4d29"
  },
  "format": "fasta",
  "sequenceCount": 2,
  "totalLength": 32,
  "entries": [
    {
      "name": "chr1",
      "length": 24,
      "offset": 22,
      "lineBases": 10,
      "lineWidth": 11
    },
    {
      "name": "chr2",
      "length": 8,
      "offset": 55,
      "lineBases": 8,
      "lineWidth": 9
    }
  ],
  "entriesTruncated": false
}
```

## Performance

- **Time Complexity:** O(n) in the file size
- **Space Complexity:** O(s) for s sequences

## See Also

- [fasta_fetch_region](fasta_fetch_region.md) - Fetch a region using the index
- [fasta_parse](fasta_parse.md) - Parse FASTA text
