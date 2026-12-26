# dreg

EMBOSS 6.6.0 dreg: the matches of a regular expression in nucleotide sequences. The expression is a PCRE 7.9 expression (the library of the installed EMBOSS: classes, quantifiers, lazy and possessive items, anchors, alternation, groups, look-around, options; the pattern is put in upper case before it is compiled); it is searched with the DFA matcher (pcre_dfa_exec: all matches of the first start position that has one, the longest first; back references, \K, \C and conditions on groups are refused by that matcher and give no match; more than 14 matches at one start are not reported), then again behind the first character of the match. An expression PCRE refuses is reported with its message and offset and left out of the search. pattern is the expression, or patternFile the text of a file of expressions (one per line, or FASTA style with names; patternFormat simple | fasta, patternName the default name). The matches are the features of the report out.txt (default format seqtable; every report format of EMBOSS, the report qualifiers of reportQualifiers). Equals the installed program on the rows of its oracle (standard output, error stream, exit status and written files byte for byte). B09 WP113, F489.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossMotifs |
| **Tool Name** | `dreg` |
| **Method ID** | `EmbossProgramRunner.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 dreg: the matches of a regular expression in nucleotide sequences. The expression is a PCRE 7.9 expression (the library of the installed EMBOSS: classes, quantifiers, lazy and possessive items, anchors, alternation, groups, look-around, options; the pattern is put in upper case before it is compiled); it is searched with the DFA matcher (pcre_dfa_exec: all matches of the first start position that has one, the longest first; back references, \K, \C and conditions on groups are refused by that matcher and give no match; more than 14 matches at one start are not reported), then again behind the first character of the match. An expression PCRE refuses is reported with its message and offset and left out of the search. pattern is the expression, or patternFile the text of a file of expressions (one per line, or FASTA style with names; patternFormat simple | fasta, patternName the default name). The matches are the features of the report out.txt (default format seqtable; every report format of EMBOSS, the report qualifiers of reportQualifiers). Equals the installed program on the rows of its oracle (standard output, error stream, exit status and written files byte for byte). B09 WP113, F489.

## Core Documentation Reference

- Source: [EmbossMotifPrograms.Regexp.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.Regexp.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: [generate_emboss_prog_wp112r5_oracle.py](../../../../scripts/alignment/generate_emboss_prog_wp112r5_oracle.py), [generate_emboss_pcre_dfa_oracle.py](../../../../scripts/alignment/generate_emboss_pcre_dfa_oracle.py)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | The text of the nucleotide sequence file (any input format of seqret), or a sequence as letters. |
| `pattern` | string | No | The regular expression (PCRE), searched in upper case; not used when patternFile is given. |
| `patternFile` | string | No | The text of a file of regular expressions: one per line (-pformat simple), or FASTA style, '>name' lines followed by the expression (-pformat fasta); default: the first line decides. |
| `patternFormat` | string | No | The format of the file of expressions (-pformat): simple or fasta. |
| `patternName` | string | No | The default name of the expressions (-pname, default 'regex'). |
| `reportFormat` | string | No | The report format (-rformat, default seqtable): simple, embl, genbank, gff, gff3, pir, swiss, dasgff, debug, listfile, dbmotif, diffseq, draw, restrict, excel, feattable, motif, nametable, regions, seqtable, srs, summary, table, tagseq. |
| `reportQualifiers` | string | No | Report qualifiers as typed on the command line: -raccshow -rdesshow -rusashow -norscoreshow -norstrandshow -rmaxall N -rmaxseq N (-rformat is the parameter reportFormat). |
| `sequenceFormat` | string | No | The input format (-sformat1); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1, -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The text of the main output of the program (the report, or its standard output). |
| `files` | object | The other files the program wrote (sequences, features, graph data), by name. |
| `messages` | string[] | What the library printed on the error stream (warnings and errors). |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sequence cannot be empty |
| 1001 | The program died: the messages of the library (a value it refuses, an input no reader reads, a sequence of the wrong kind) |
| 1001 | An input on which the reference program never stops or dies by a fault is refused |

## Examples

### Example 1: A run on a small input

**User Prompt:**
> Run dreg on this input.

**Expected Tool Call:**
```json
{"tool": "dreg", "arguments": {"sequence": ">d1 test\nGATTACAGATTACA\n", "pattern": "GA?T"}}
```

**Response:**
```json
{"text": "########################################\n# Program: dreg\n# Rundate: Tue 14 Nov 2023 22:13:20\n# Commandline: dreg\n#    -auto\n#    -sequence d.fa\n#    -pattern \"GA?T\"\n#    -outfile stdout\n# Report_format: seqtable\n# Report_file: stdout\n########################################\n\n#=======================================\n#\n# Sequence: d1     from: 1   to: 14\n# HitCount: 2\n#\n# Pattern: GA?T\n#\n#=======================================\n\n  Start     End  Strand Pattern    Sequence\n      1       3       + regex:GA?T GAT\n      8      10       + regex:GA?T GAT\n\n#---------------------------------------\n#---------------------------------------\n\n#---------------------------------------\n# Total_sequences: 1\n# Total_length: 14\n# Reported_sequences: 1\n# Reported_hitcount: 2\n#---------------------------------------\n", "files": {}, "messages": []}
```

The output is the text the installed program writes.

## See Also

- [nucmer_clusters](nucmer_clusters.md) - the anchor-clustering stage of nucmer
