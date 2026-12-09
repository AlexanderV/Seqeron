# lastal

`lastal [options] db-name query-fasta-file(s)` of LAST 1256 (separately licensed, GPL-3.0-or-later): alignments of DNA queries to a database of the lastdb tool (MAF or TAB).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Last |
| **Tool Name** | `lastal` |
| **Method ID** | `Seqeron.Genomics.Last.LastPrograms.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The program lastal of LAST 1256 (Frith et al. 2010, Genome Research 20:1005; Kielbasa et al. 2011, Genome Research 21:487; GPL, ported) as a function of its command line and the text of the files it names (LastPrograms.Run with the program path /opt/last/bin/lastal, the path that the messages of the oracle carry): 'lastal [options] db-name query-fasta-file(s)' aligns the query sequences to the database that the lastdb tool wrote (its db-name.prj / .tis / .ssp / .des files must be in files) and returns the text of the program on stdout: the header lines ('# LAST version 1256', the parameters a= b= A= B= e= d= x= y= z= D= R= u= s= S= M= T= m= l= n= k= w= t= j= Q=, the counts of the database, the scoring matrix with the scores of the ambiguity letters, the lambda / K parameters of the ungapped alignments) and the alignments in the MAF format (-f MAF, the default) or in the TAB format (-f TAB). Implemented: DNA against DNA with the default YASS seed and adaptive seeds (-m >= 1, -l), gapless and gapped x-drop extension and the options -h -V -v -f -r -q -p (a score matrix file of files) -X -a -b -A -B -c -x -y -z (suffix %) -d -e -D -E -s -S -T 0 -n -N -k -i -P (>= 1) -R -w -g -j 1 to 3. The E-values of gapped alignments (the Sls / ALP library of LAST) are not ported: none is reported, and the score threshold must be set with -e (the oracle runs use -e 5000): without -e the program stops with exit status 1 and the message "can't calculate E-values. To proceed without E-values, set a score threshold with option -e.". Not ported, stopping with exit status 1 and a message that says so: -j 0 and -j 4 or more (match counts, probabilistic alignments), -J, -T 1, -f BlastTab / BlastTab+, -C and -K, -W, -L and -m 0, -P 0, -u, -t, -F -G -M -Q (DNA-versus-protein and other input formats), codon and letter-frequency score matrices, databases of lastdb -c, and the suffixes other than % of -x and -z. Program errors ('bad option value: -e x', 'gap extension cost must be > 0', "can't open file: NAME", the getopt messages) are returned as exit status 1 with the message on stderr, as the program ends; they are not tool errors. A query file '-', or no query file, is read from stdin. Output and status equal the real program byte for byte on the 724 lastal calls of the 204 oracle runs of B09 F376 (last_calls_oracle); those calls use the options -m -e -f -s -p -a -b (the options of mafft --lastpair), the other implemented options follow the source of LAST 1256 and have no recorded run of the real program.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Last/LastPrograms.cs#L21](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Last/LastPrograms.cs#L21)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `arguments` | array<string> | Yes | The command-line arguments of lastal without the program name, one per element: the options, the database name, then the query FASTA file names (for example ["-m", "10", "-e", "5000", "-p", "matrix", "db", "q.fa"]). |
| `files` | object | No | The virtual working directory: file name -> text. It holds the database files written by lastdb (db-name.prj, .tis, .ssp, .des), the query FASTA files, and the score matrix file named by -p. |
| `stdin` | string | No | Text of standard input (read when the query file is '-' or none is given). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `exitCode` | integer | Exit status of the program (0, or 1 when the program stops with a message) |
| `stdout` | string | Standard output of the program |
| `stderr` | string | Standard error of the program (its messages and refusals) |
| `files` | object | The files the run wrote (file name -> text): the database files of lastdb; none for lastal |

## Errors

| Code | Message |
|------|---------|
| 1001 | the program's own refusals are exit status 1 with the message on `stderr` (not a tool error): a missing database file ("can't open file: db.prj"), no `-e` ("can't calculate E-values ..."), a bad option value, `gap extension cost must be > 0`, an option or format that is not ported (-j 0, -T 1, -f BlastTab, -C, -K, -W, -L, -m 0, -P 0, -u, -t, -F, -G, -M, -Q, ...), an unknown option |
| 1002 | `arguments` is null or an element is null (ArgumentNullException / ArgumentException) |

## Examples

### Example 1: One reference, one query

**Tool Call:**
```json
{"tool": "lastal", "arguments": {"arguments": ["-e", "25", "-f", "TAB", "db", "q.fa"], "files": {"db.prj": "version=1256\nalphabet=ACGT\n...", "db.tis": "...", "db.ssp": "1\n70", "db.des": "ref\n", "q.fa": ">q\nTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCG\n"}}}
```

**Response:** `exitCode` 0, `files` empty, `stdout` (excerpt):

```
# LAST version 1256
#
# a=7 b=1 A=7 B=1 e=25 d=8 x=24 y=9 z=24 D=1e+06
# R=01 u=0 s=2 S=0 M=0 T=0 m=10 l=1 n=10 k=1 w=1000 t=0.910239 j=3 Q=0
# db
# Reference sequences=1 normal letters=68
... (the scoring matrix with the ambiguity letters)
# score	name1	start1	alnSize1	strand1	seqSize1	name2	start2	alnSize2	strand2	seqSize2	blocks
# batch 0
36	ref	12	36	+	68	q	0	36	+	36	36
26	ref	22	36	+	68	q	0	36	-	36	36
# Query sequences=1
```

## Worked Example

With the database of the `lastdb` example (`db.*` in `files`) and the query `>q TAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCG` in `q.fa`, `lastal -e 25 -f TAB db q.fa` gives the header (parameters, database counts, the scoring matrix with the ambiguity letters) and two alignments: the query matches `ref` at 12 (score 36, plus strand) and, as the reverse complement, at 22 (score 26). `-e` sets the score threshold: the E-values of gapped alignments are not ported, so without `-e` the program stops with status 1 ("can't calculate E-values"). `-f MAF` (the default) writes the same alignments as `a score=` / `s` blocks.

## See Also

- [`lastdb`](lastdb.md) - writes the database files that this tool reads; [`mafft_command_last`](mafft_command_last.md) - the script mafft that starts both programs for `--lastpair`.
