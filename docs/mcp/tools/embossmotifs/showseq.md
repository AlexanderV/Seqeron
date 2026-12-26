# showseq

EMBOSS 6.6.0 showseq: a nucleotide sequence displayed with translations of its frames, ticks, the complement, restriction sites, features and annotation one above the other in blocks.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossMotifs |
| **Tool Name** | `showseq` |
| **Method ID** | `Seqeron.Genomics.Emboss.Motifs.EmbossMotifProgramRunner.Run("showseq")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 showseq: the report out.txt shows every nucleotide sequence in blocks of width bases with the things of the display format one above the other (format 1 sequence only, 2 sequence with features, 3 pretty sequence, 4 one frame translation, 5 three frame translations, 6 six frame translations, 7 restriction enzyme map, 8 baroque, 0 the list things of the codes S sequence, B blank line, 1 2 3 -1 -2 -3 frame translations, T ticks, N tick numbers, C complement, F features, R and -R restriction sites, A annotation; ranges translate, revtranslate, uppercase, highlight (html colours), annotation); the features are filtered by source, type, sense, score, tag and value; the restriction sites are those of the enzymes (enzymes: all, a list or @file) of the enzyme file restrictionEnzymes (REBASE/embossre.enz as REBASEEXTRACT makes it) with the prototypes of restrictionEquivalents (embossre.equ) unless limit is false; methylation needs the methylation data file methylationData. Equals the installed program on 420 runs (every input format of seqret with features, ranges and range files, all formats and things, feature filters, restriction data files and options, the messages of the library; standard output, error stream, exit status and written files byte for byte). B09 WP112, F442.

## Core Documentation Reference

- Source: [EmbossMotifPrograms.Showseq.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.Showseq.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | The text of the nucleotide sequence file (any input format of seqret; the features of the entry are shown by the things F), or a sequence as letters. |
| `format` | string | No | The display format (-format, default 2): 0 your own list things, 1 sequence only, 2 default sequence with features, 3 pretty sequence, 4 one frame translation, 5 three frame translations, 6 six frame translations, 7 restriction enzyme map, 8 baroque. |
| `things` | string | No | The things to show with format 0 (-things, default B,N,T,S,A,F): S sequence, B blank line, 1 2 3 -1 -2 -3 frame translations, T ticks line, N number ticks line, C complement, F features, R and -R restriction sites, A annotation. |
| `translate` | string | No | Regions to translate (-translate, for example 4-57,78-94, or @file). |
| `revtranslate` | string | No | Regions to translate in the reverse direction (-revtranslate, for example 78-94,4-57). |
| `uppercase` | string | No | Regions to put in upper case (-uppercase). |
| `highlight` | string | No | Regions to colour with html (-highlight, for example 4-57 red 78-94 green). |
| `annotation` | string | No | Regions to mark with a text (-annotation, for example 4-57 promoter region 78-94 first exon). |
| `enzymes` | string | No | The restriction enzymes (-enzymes): all (default), a comma separated list of names, or @file of names (the file is one of files). |
| `table` | string | No | The genetic code of the translations (-table; showseq reads it after it has made the translation table, so the code of the translations is always the standard code). |
| `sourceMatch` | string | No | The feature source to show (-sourcematch, default *; \| separates the names). |
| `typeMatch` | string | No | The feature type to show (-typematch, default *). |
| `senseMatch` | integer | No | The sense of the features to show (-sensematch, -1 reverse, 0 any, 1 forward). |
| `minScore` | number | No | The minimum score of the features to show (-minscore). |
| `maxScore` | number | No | The maximum score of the features to show (-maxscore). |
| `tagMatch` | string | No | The feature tag to show (-tagmatch, default *). |
| `valueMatch` | string | No | The value of the feature tags to show (-valuematch, default *). |
| `strictTags` | boolean | No | Show only the matching tags (-stricttags). (default: false) |
| `flatReformat` | boolean | No | Reformat the restriction sites in one line each (-flatreformat). (default: false) |
| `minCuts` | integer | No | The minimum number of cuts (-mincuts, default 1). |
| `maxCuts` | integer | No | The maximum number of cuts (-maxcuts, default 2000000000). |
| `siteLength` | integer | No | The minimum length of the recognition site (-sitelen, default 4). |
| `single` | boolean | No | Force the displayed enzymes to cut once (-single). (default: false) |
| `blunt` | boolean | No | Allow blunt cutters (-blunt, default true). (default: true) |
| `sticky` | boolean | No | Allow sticky cutters (-sticky, default true). (default: true) |
| `ambiguity` | boolean | No | Allow ambiguous matches (-ambiguity, default true). (default: true) |
| `plasmid` | boolean | No | The sequence is a plasmid (-plasmid). (default: false) |
| `methylation` | boolean | No | Use the methylation data (-methylation; the data file is methylationData). (default: false) |
| `commercial` | boolean | No | Only the enzymes with a commercial supplier (-commercial, default true). (default: true) |
| `limit` | boolean | No | Use the prototypes of the equivalent enzymes (-limit, default true; needs restrictionEquivalents). (default: true) |
| `orfMinSize` | integer | No | The minimum size of an ORF in the translations (-orfminsize). |
| `threeLetter` | boolean | No | Show the three letter amino acid codes (-threeletter). (default: false) |
| `number` | boolean | No | Number the sequence (-number). (default: false) |
| `width` | integer | No | The number of nucleotides on a line (-width, default 60). |
| `length` | integer | No | The page length (-length, default 0: unlimited). |
| `margin` | integer | No | The margin for the numbers (-margin, default 10). |
| `name` | boolean | No | Show the sequence name (-name, default true). (default: true) |
| `description` | boolean | No | Show the description (-description, default true). (default: true) |
| `offset` | integer | No | The number of the first base (-offset, default 1). |
| `html` | boolean | No | Write HTML (-html). (default: false) |
| `restrictionEnzymes` | string | No | The text of the enzyme file REBASE/embossre.enz (one enzyme per line: name, site, length of the site, number of cuts, 1 for blunt, four cut positions; a site in upper case has a commercial supplier). |
| `restrictionEquivalents` | string | No | The text of the file REBASE/embossre.equ (the prototype of every equivalent enzyme: two names per line). |
| `methylationData` | string | No | The text of the methylation data file (-mfile; for example dam GmATC, one site per line). |
| `sequenceFormat` | string | No | The input format (-sformat1); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA, @file of ranges or of enzyme names). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The text of the main output of the program (the report file out.txt, or the data file of the graph). |
| `files` | object | The other files the program wrote, by name. |
| `messages` | string[] | What the library printed on the error stream (warnings and errors). |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sequence cannot be empty |
| 1002 | The program died: the messages of the library (a value it refuses, an input no reader reads), or an input on which the reference program ends in a signal (refused) |

## Examples

### Example 1: A sequence with a translation and ranges to uppercase

**Tool Call:**
```json
{
  "tool": "showseq",
  "arguments": {
    "sequence": ">one a short sequence\nGCGGATCCATGAAAGCTTGGTACGAATTCATGCCCGGGTTTAAACATATGTAGGGATCCAAGCTTCCGGAAT\n",
    "width": 30,
    "translate": "4-30",
    "uppercase": "5-12",
    "number": true
  }
}
```

**Response:**
```json
{
  "text": "one\na short sequence\n\n                   10        20        30        \n          ----:----|----:----|----:----|\n        1 GCGGATCCATGAAAGCTTGGTACGAATTCA 30\n\n                   40        50        60        \n          ----:----|----:----|----:----|\n       31 TGCCCGGGTTTAAACATATGTAGGGATCCA 60\n\n                   70        \n          ----:----|--\n       61 AGCTTCCGGAAT 72\n\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
