# bigbed_read

Read a bigBed file: header, chromosomes, autoSql and items (0-based, half-open), either all or those overlapping a region, as bigBedToBed -chrom -start -end.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `bigbed_read` |
| **Method ID** | `BigBedReader.Query` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Reads a bigBed file (Kent et al. 2010): header, chromosomes, embedded autoSql and items (0-based, half-open). With `chrom`, returns the items `bigBedToBed -chrom -start -end` returns, including zero-length items touching the region ends. `rest` holds the columns after chromEnd. Also returns the autoSql field names, name-indexed fields, total summary and zoom levels; `names` looks items up through the extra B+ tree indexes, `summaryBins` reproduces `bigBedSummary`, `validate` checks items against the autoSql.

## Core Documentation Reference

- Source: [BigBedReader.cs#L30](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/BigBedReader.cs#L30)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `filePath` | string | Yes | Path of the bigBed file |
| `chrom` | string | No | Chromosome to query; omit to read all items |
| `start` | integer | No | Region start, 0-based (needs chrom; default 0) |
| `end` | integer | No | Region end, exclusive (needs chrom; default: end of the chromosome) |
| `maxRecords` | integer | No | Maximum number of items returned (default 1000) |
| `names` | string | No | Comma-separated names to look up in an extra index (as `bigBedNamedItems`) |
| `nameField` | string | No (`name`) | Indexed field `names` refers to |
| `summaryBins` | integer | No | Summarise the region (needs chrom) in this many bins, 1-100000 (as `bigBedSummary`) |
| `summaryType` | string | No (`coverage`) | `coverage`, `mean`, `min`, `max`, `std` |
| `validate` | boolean | No (false) | Check items against the column definition (as `bedToBigBed -as`) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `version` | integer | bbi version |
| `fieldCount` | integer | Columns per item |
| `definedFieldCount` | integer | Standard BED columns |
| `itemCount` | integer | Items in the file |
| `autoSql` | string | autoSql definition, omitted when absent |
| `chromosomes` | array | name, size |
| `items` | array | chrom, start, end, rest[] |
| `count` | integer | Items returned |
| `truncated` | boolean | True when more items follow maxRecords |
| `fieldNames` | array | Column names from the autoSql (or the BED defaults) |
| `indexedFields` | array | Fields with a name index |
| `totalSummary` | object | validCount, min, max, sum, sumSquares |
| `zoomReductionLevels` | array | Bases per zoom record, one per level |
| `summary` | array | One value per bin (null = no data); only with summaryBins |
| `validationErrors` | array | Only with validate |

## Errors

| Code | Message |
|------|---------|
| 1001 | File not found |
| 1002 | A region needs chrom |
| 1003 | end must not be before start |
| 1004 | maxRecords must be at least 1 |
| 1005 | Not a bigBed file (wrong magic number) |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "bigbed_read",
  "arguments": {
    "filePath": "/data/items.bb",
    "chrom": "chr1",
    "start": 450,
    "end": 901
  }
}
```

**Response:**
```json
{
  "version": 4,
  "fieldCount": 14,
  "definedFieldCount": 12,
  "itemCount": 6,
  "autoSql": "table wp6Test\n\"BED12 plus two custom columns\"\n    (\n    string chrom;       \"Chromosome\"\n    uint chromStart;    \"Start\"\n    uint chromEnd;      \"End\"\n    string name;        \"Name\"\n    uint score;         \"Score\"\n    char[1] strand;     \"Strand\"\n    uint thickStart;    \"Thick start\"\n    uint thickEnd;      \"Thick end\"\n    uint reserved;      \"Colour\"\n    int blockCount;     \"Block count\"\n    int[blockCount] blockSizes;  \"Block sizes\"\n    int[blockCount] chromStarts; \"Block starts\"\n    string note;        \"Note\"\n    double value;       \"Value\"\n    )\n",
  "chromosomes": [
    {
      "name": "chr1",
      "size": 100000
    },
    {
      "name": "chr10",
      "size": 5000
    },
    {
      "name": "chr2",
      "size": 4000000000
    }
  ],
  "items": [
    {
      "chrom": "chr1",
      "start": 10,
      "end": 500,
      "rest": [
        "g1",
        "960",
        "+",
        "20",
        "480",
        "255,0,0",
        "2",
        "100,200,",
        "0,290,",
        "extra A",
        "1.5"
      ]
    },
    {
      "chrom": "chr1",
      "start": 450,
      "end": 900,
      "rest": [
        "g2",
        "5",
        "-",
        "450",
        "900",
        "0",
        "1",
        "450,",
        "0,",
        "x,y",
        "-3"
      ]
    },
    {
      "chrom": "chr1",
      "start": 900,
      "end": 950,
      "rest": [
        "g3",
        "7",
        "+",
        "900",
        "900",
        "0",
        "1",
        "50,",
        "0,",
        "z",
        "4"
      ]
    }
  ],
  "count": 3,
  "truncated": false
}
```

## See Also

- [tabix_query](tabix_query.md)
- [bed_parse](bed_parse.md)
