# multiple_seq_alignment

The legacy Bio.Align.MultipleSeqAlignment of Biopython 1.88: rows / columns / slices / add / sort / substitutions / alignment / append / extend / delete and the column annotations on an alignment of records.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `multiple_seq_alignment` |
| **Method ID** | `MultipleSeqAlignment` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

One operation of the legacy Bio.Align.MultipleSeqAlignment of Biopython 1.88 on an alignment of records (rows of one length with identifier, name, description, annotations, per-letter annotations, cross-references; alignment annotations and per-column annotations): summary (str(alignment): at most 20 rows, 50 letters), length (the number of rows), alignment_length, row (alignment[i], negative from the end), rows (alignment[a:b:c]: a sub-alignment; the column annotations are kept when all rows are), row_columns (alignment[i, a:b:c]: the part of a row), cell (alignment[i, j]), column (alignment[a:b:c, j]: the letters of a column), slice (alignment[rows, columns]: a sub-alignment with sliced column annotations), add (alignment + otherJson: columns appended pairwise, common annotations kept, per-column annotations concatenated), sort (by id, length, sequence, description or gaps; reverse), substitutions (the weighted letter-pair counts: the 'weight' annotations multiply, gaps are skipped, the matrix is symmetric with the counts shared between both sides), alignment (the modern Alignment object: gap-free sequences and block coordinates; Biopython 1.88 empties the letter annotations of the source rows in this call, so the returned rows keep theirs and the source is not returned), append / extend (a record / records of the alignment length), delete_row / delete_rows, column_annotations (the restricted dictionary: set_column_annotation adds one entry of the length the dictionary was created with), format (the file text of the AlignIO writers). Slices are Python slices ('1:3', ':', '::-1', '-2:'). Errors are Biopython's (Sequences must all be the same length; list index out of range; index out of range; the per-column and per-letter annotation messages). Records may carry features (SeqFeature objects: "features": [{"type": "CDS", "id": ..., "qualifiers": {...}, "location": {"start": 5, "end": 20, "strand": 1}}]; a position is an integer or {"kind": "before" | "after" | "uncertain" | "unknown" | "within" | "between" | "oneof", "value": n, "left": n, "right": n, "choices": [...]}; a compound location is {"operator": "join", "parts": [...]}): slicing a row keeps the features that lie inside the slice (shifted), adding two alignments shifts the features of the right rows. The operation format is format(alignment, fmt) = Bio.AlignIO.write([alignment], handle, fmt): the file text in the AlignIO writers (parameter format: clustal, phylip, phylip-sequential, phylip-relaxed, stockholm, nexus, maf, mauve, fasta, fasta-2line, tab, pir and the quality writers fastq, fastq-sanger, fastq-solexa, fastq-illumina, qual, phd (they read the phred_quality / solexa_quality / peak_location letter annotations) and the INSDC flat-file writers embl, gb / genbank and imgt (record annotations: molecule_type, topology, data_file_division, date, accession, gi, keywords, segment, source, organism, taxonomy, db_source, references, comment, structured_comment, contig; dbxrefs; features with locations and qualifiers; the LOCUS / ID line rules, line wrapping at 80 columns, qualifier quoting and the feature table are Biopython's); the Python warnings of the write (BiopythonWarning: data loss, over-long lines, feature keys outside the standard, long locus names ...) are returned in the warnings field in the order Biopython raised them; these are the AlignIO conventions - CLUSTAL X (1.81) header, descriptions in the FASTA header, PHYLIP name rules - not the Bio.Align writers of the format parameter of the alignment tools; parameters clustalVersion, starInfo and mafAnnotationsJson set the private attributes the Clustal and MAF writers read); the refusals are Biopython's (Format string 'X' should be lower case; Reading format 'emboss' is supported, but not writing; Unknown format; Repeated name; Must have at least one sequence). VERIFICATION: results and error messages equal to Biopython 1.88 on 7 030 operations of 1 200 recorded alignments (scripts/alignment/generate_multiple_seq_alignment_oracle.py), the AlignIO writers on 4 520 generated writer calls (at least 300 per format, scripts/alignment/generate_alignio_writer_oracle.py) the features on 1 406 location / feature / slice / add operations (scripts/alignment/generate_seqfeature_oracle.py) the quality writers on 2 376 generated writer calls (at least 330 texts per format, scripts/alignment/generate_seqio_quality_oracle.py) and the INSDC writers (embl, gb, genbank, imgt) on 1 584 generated writer calls (at least 330 texts per format, with warnings and exceptions; scripts/alignment/generate_seqio_insdc_oracle.py).

## Core Documentation Reference

- Source: [MultipleSeqAlignment.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/MultipleSeqAlignment.cs)
- Algorithm: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: [generate_multiple_seq_alignment_oracle.py](../../../../scripts/alignment/generate_multiple_seq_alignment_oracle.py)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `operation` | string | Yes | The operation: summary, length, alignment_length, row, rows, row_columns, cell, column, slice, add, sort, substitutions, alignment, append, extend, delete_row, delete_rows, column_annotations, set_column_annotation, format. |
| `recordsJson` | string | Yes | The rows as a JSON array of records {"id": ..., "name": ..., "description": ..., "seq": "ACGT-", "annotations": {...}, "letter_annotations": {"key": "string or array, one entry per letter"}, "dbxrefs": [...], "features": [...], "undefined_length": n}; only seq is required (id / name / description default to <unknown id> / <unknown name> / <unknown description>). undefined_length (a positive integer, seq empty) is Seq(None, length=n): the length is known and the letters are not (the EMBL / GenBank writers then write the CONTIG annotation, every other writer raises UndefinedSequenceError). The two Python objects that JSON has no form for are objects with a __type__ key inside annotations: {"__type__": "Reference", "location": [{"start": 0, "end": 10, "strand": 1}], "authors": ..., "consrtm": ..., "title": ..., "journal": ..., "medline_id": ..., "pubmed_id": ..., "comment": ...} (a Bio.SeqFeature.Reference of the annotation list references; any other entry of that list is not one and is skipped by the writers) and {"__type__": "date", "value": "2020-01-31"} / {"__type__": "datetime", "value": "2020-01-31T10:20:30"} (datetime.date / datetime.datetime, e.g. for the date annotation of the GenBank LOCUS line). |
| `annotationsJson` | string | No | Annotations of the whole alignment (JSON object). |
| `columnAnnotationsJson` | string | No | Per-column annotations (JSON object: key -> string or array with one entry per column). |
| `row` | integer | No | Row index (row, row_columns, cell, delete_row); negative counts from the end. (default: 0) |
| `rows` | string | No | Row slice 'a:b:c' (rows, column, slice, delete_rows; default ':'). |
| `columns` | string | No | Column slice 'a:b:c' (row_columns, slice; default ':'). |
| `column` | integer | No | Column index (cell, column); negative counts from the end. (default: 0) |
| `otherJson` | string | No | add: the second alignment as a JSON object {"records": [...], "annotations": {...}, "column_annotations": {...}}. |
| `newRecordsJson` | string | No | append: one record (JSON object); extend: a JSON array of records. |
| `sortKey` | string | No | sort key: id (default), length, sequence, description or gaps. |
| `reverse` | boolean | No | sort: descending. (default: false) |
| `annotationKey` | string | No | set_column_annotation: the key. |
| `annotationValueJson` | string | No | set_column_annotation: the value (JSON: a string or an array). |
| `format` | string | No | format: the lower-case Bio.AlignIO format name (clustal, phylip, phylip-sequential, phylip-relaxed, stockholm, nexus, maf, mauve, fasta, fasta-2line, tab, pir, fastq, fastq-sanger, fastq-solexa, fastq-illumina, qual, phd, embl, gb, genbank, imgt); an empty name gives str(alignment). |
| `clustalVersion` | string | No | format clustal: the private alignment._version the header prints (1.83 gives 'CLUSTAL X (1.83)', 2.0.5 gives 'CLUSTAL 2.0.5'; default 1.81). |
| `starInfo` | string | No | format clustal: the private alignment._star_info conservation line (used when column_annotations has no clustal_consensus). |
| `mafAnnotationsJson` | string | No | format maf: the private alignment._annotations (JSON object; score and pass are written, default score=0.00). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `operation` | string | The operation |
| `resultJson` | string | The value as JSON: an alignment {records, annotations, column_annotations}, a record, a string, a number or a matrix {letters, values} |
| `text` | string | str(alignment) when the value is an alignment |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequences must all be the same length |
| 1002 | list index out of range / index out of range (a row or a column that does not exist) |
| 1003 | Any per-letter annotation should be a Python sequence (list, tuple or string) of the same length as the biological sequence, here N. |
| 1004 | When adding two alignments they must have the same length (i.e. same number of rows) |

## Examples

### Example 1: A sub-alignment of rows 1-4 and columns 3-5

**User Prompt:**
> Take rows 1 to 4 and columns 3 to 5 of this alignment.

**Expected Tool Call:**
```json
{"tool": "multiple_seq_alignment", "arguments": {"operation": "slice", "recordsJson": "[{\"id\": \"Alpha\", \"seq\": \"AAAACGT\"}, {\"id\": \"Beta\", \"seq\": \"AAA-CGT\"}, {\"id\": \"Gamma\", \"seq\": \"AAAAGGT\"}, {\"id\": \"Delta\", \"seq\": \"AAAACGT\"}, {\"id\": \"Epsilon\", \"seq\": \"AAA-GGT\"}]", "rows": "1:5", "columns": "3:6"}}
```

**Response:**
```json
{"operation": "slice", "text": "Alignment with 4 rows and 3 columns\n-CG Beta\nAGG Gamma\nACG Delta\n-GG Epsilon"}
```

The doctest of MultipleSeqAlignment.__getitem__: align[1:5, 3:6].

## See Also

- [pairwise_aligner](pairwise_aligner.md)
- [alignment_operation](alignment_operation.md)
