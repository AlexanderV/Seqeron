# parse_alignment_text

Reads fasta / a2m / clustal / phylip / nexus / stockholm alignments as Bio.Align.parse does, with the full Bio.Nexus reader (sets, trees, matchchar, ambiguity codes) and the Stockholm alignment.operations.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `parse_alignment_text` |
| **Method ID** | `AlignmentFormats.Parse` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Reads the alignments of a text file as Biopython 1.88 Bio.Align.parse does: fasta, a2m (state column annotation), clustal (clustal_consensus), phylip, nexus and stockholm. Per alignment the records (id, description, printed row with '-' gaps - also under the key seq, features (empty: the Bio.Align text formats carry none), annotations, letter annotations, dbxrefs; the records array of an alignment is the recordsJson of multiple_seq_alignment as it stands, so a file read here can be written there with format gb / genbank / embl / imgt / fasta / clustal ... after the annotations that the INSDC writers need (molecule_type, topology, date, references, ...) were added), the alignment annotations (Stockholm #=GF: identifier, accession, references ...), the column annotations (Stockholm #=GC) and, for Stockholm, the operations string of alignment.operations (one letter per column: M residues, D a '-' deletion, I a '.' insertion; the Stockholm writer prints a '-' of an I column as '.'). NEXUS files are read by the full Bio.Nexus reader (not only the data block): characters / data / taxa blocks, matchchar, parenthesised ambiguity codes, standard data, charlabels / charstatelabels, charset / taxset / charpartition / taxpartition, translate tables and trees; the result field nexusJson gives ntax, nchar, datatype, taxlabels, charlabels, matrix, charsets, taxsets, the trees (plain: str(tree), newick: with branch lengths and support) and the titles of unknown blocks. The refusals are Biopython's (File does not start with NEXUS header; Not enough taxa in matrix; Unknown command; Aligned sequence X consists of N letters, expected M letters; Inconsistent number of sequences in alignment ...). VERIFICATION: 489 NEXUS texts (330 parsed, 159 refused) and 430 Stockholm files (330 parsed with 1 000 writer calls on generated operations, 100 refused) equal to Biopython 1.88 (scripts/alignment/generate_nexus_reader_oracle.py, scripts/alignment/generate_stockholm_operations_oracle.py).

## Core Documentation Reference

- Source: [AlignmentFormats.Read.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/AlignmentFormats.Read.cs)
- Algorithm: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: [generate_stockholm_operations_oracle.py](../../../../scripts/alignment/generate_stockholm_operations_oracle.py)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `text` | string | Yes | The text of the file. |
| `format` | string | No | Format: fasta, a2m, clustal, phylip, nexus or stockholm. (default: stockholm) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `format` | string | The format name |
| `count` | integer | The number of alignments |
| `alignmentsJson` | string | JSON array of {records: [{id, description, row, annotations, letter_annotations, dbxrefs}], annotations, column_annotations, operations} |
| `nexusJson` | string | NEXUS only: {ntax, nchar, datatype, taxlabels, charlabels, matrix, charsets, taxsets, trees: [{name, plain, newick}], unknown_blocks} |

## Errors

| Code | Message |
|------|---------|
| 1001 | File does not start with NEXUS header. |
| 1002 | Aligned sequence X consists of N letters, expected M letters) |
| 1003 | Inconsistent number of sequences in alignment |
| 1004 | Not enough taxa in matrix. (and the other messages of Bio.Nexus) |
| 1005 | Unknown alignment format 'X' |

## Examples

### Example 1: A Stockholm file with insertion and deletion columns

**User Prompt:**
> Read this Stockholm alignment and tell me which columns are insertions.

**Expected Tool Call:**
```json
{"tool": "parse_alignment_text", "arguments": {"text": "# STOCKHOLM 1.0\n#=GF ID fam\nA  AC-.G-T\nB  AC-.GAT\nC  A.CAG-T\n//\n", "format": "stockholm"}}
```

**Response:**
```json
{"format": "stockholm", "count": 1}
```

The operations string of the alignment is MIDIMDM (Biopython 1.88 alignment.operations).

## See Also

- [pairwise_aligner](pairwise_aligner.md)
- [alignment_operation](alignment_operation.md)
