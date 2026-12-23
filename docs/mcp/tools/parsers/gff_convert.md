# gff_convert

Rewrite GFF/GTF content as GFF3, GTF or GFF2 text. GTF gene_id/transcript_id are derived from the GFF3 ID/Parent hierarchy as gffread -T does; GFF3 output keeps directives, comments, ### and ##FASTA.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `gff_convert` |
| **Method ID** | `GffParser.WriteToStream` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

GTF output, for records linked by `ID` / `Parent` (checked against gffread 0.12.7): `transcript_id` is the transcript's `ID`; `gene_id` is the transcript's `geneID` / `gene_id` attribute, else the gene-level ancestor's `ID`, else the `Parent` value, else its own `ID`; exons/CDS take both from their transcript (direct parts of a gene use the gene's ID); a line with several parents is written once per parent; `gene_name` (`gene_name`, `geneName`, `gene_sym`, `gene`) is inherited. Differences from gffread: every input line is kept (gene lines included, without an empty `transcript_id`; no exon or transcript lines are invented), other attributes are kept, and for nested transcripts `gene_id` is the gene rather than the direct parent. Records outside any hierarchy keep their own attributes. GTF/GFF2 output carries no directives or sequences.

## Core Documentation Reference

- Source: [GffParser.cs#L979](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/GffParser.cs#L979)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `content` | string | Yes | GFF/GTF content to convert |
| `outputFormat` | string | Yes | Output format |
| `format` | string | No | Input format: 'gff3', 'gtf', 'gff2', or 'auto' (default) |
| `sequenceAlphabet` | string | No | Alphabet of the ##FASTA sequences |
| `keepDocumentLines` | boolean | No | GTF/GFF2 output: keep comment and `##` lines at their positions (GFF2 also the sequences as `##DNA`/`##Protein` blocks); default false, records only as gffread |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `content` | string | Converted text ('\n' line ends) |
| `format` | string | Output format |
| `linesWritten` | integer | Number of feature lines written |

## Errors

| Code | Message |
|------|---------|
| 1001 | Content cannot be null or empty |
| 1002 | Invalid outputFormat / format / sequenceAlphabet |
| 1003 | A record cannot be represented in the output format |

## Examples

### Example 1: GFF3 to GTF

**Expected Tool Call:**
```json
{
  "tool": "gff_convert",
  "arguments": {
    "content": "##gff-version 3\n##sequence-region c 1 12\n# note\nc\ts\tgene\t1\t12\t.\t+\t.\tID=g\nc\ts\tmRNA\t1\t12\t.\t+\t.\tID=t;Parent=g\nc\ts\texon\t1\t12\t.\t+\t.\tParent=t\n###\n##FASTA\n>c\nACGTACGTACGT\n",
    "outputFormat": "gtf"
  }
}
```

**Response:**
```json
{
  "content": "c\ts\tgene\t1\t12\t.\t+\t.\tgene_id \"g\"; ID \"g\";\nc\ts\tmRNA\t1\t12\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\"; ID \"t\"; Parent \"g\";\nc\ts\texon\t1\t12\t.\t+\t.\tgene_id \"g\"; transcript_id \"t\"; Parent \"t\";\n",
  "format": "gtf",
  "linesWritten": 3
}
```

## See Also

- [gff_parse](gff_parse.md)
- [gff_document](gff_document.md)
