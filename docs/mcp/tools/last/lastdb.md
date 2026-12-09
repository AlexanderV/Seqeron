# lastdb

`lastdb [options] db-name fasta-file(s)` of LAST 1256 (separately licensed, GPL-3.0-or-later): the database files of the sequences in the virtual working directory.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Last |
| **Tool Name** | `lastdb` |
| **Method ID** | `Seqeron.Genomics.Last.LastPrograms.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The program lastdb of LAST 1256 (Frith et al. 2010, Genome Research 20:1005; GPL, ported) as a function of its command line and the text of the files it names (LastPrograms.Run with the program path /opt/last/bin/lastdb, the path that the messages of the oracle carry): 'lastdb [options] db-name fasta-file(s)' reads the FASTA files, translates the letters with the DNA alphabet (acgt, the ambiguity letters kept) and writes the database as four files db-name.prj (the parameters: version, alphabet, numofsequences, numofletters, maxsequenceletters, letterfreqs, ...), db-name.tis (the letters), db-name.ssp (the sequence ends) and db-name.des (the names). The formats of these files are private to this port (the lastal tool reads them back; they are not the binary files of the C++ program); the files are returned in files and are to be passed to lastal in its files. Implemented: DNA databases with the default YASS seed; the options -R (the case and tantan masking setting, two digits), -h, -V and -v. Every other option of the program (-p protein, -c, -m / -d / -S seeds and strands, -s / -w / -W volumes, -P, -u, -a, -i, -b, -B, -C, -Q, -x, -D, -q ...) stops with exit status 1 and the message "option -X is not ported (protein and other alphabets, seeds, volumes, masking, strands)". The program writes 'that's some funny-lookin DNA' to the standard error (status 0) when fewer than 90 of the first 100 letters of the first sequence are DNA letters; a missing input file is "can't open file: NAME" (status 1), a missing output name is the usage text (status 1), an unknown option is the getopt message and 'bad option' (status 1). Program errors are returned as exit status 1 with the message on stderr, as the program ends; they are not tool errors. The file '-' (the standard input of the program) is looked up in files under the name '-': the port has no standard input for lastdb. Output and status equal the real program on the 827 lastdb calls of the 204 oracle runs of B09 F376 (last_calls_oracle; the calls name an output name and FASTA files, no option).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Last/LastPrograms.cs#L21](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Last/LastPrograms.cs#L21)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `arguments` | array<string> | Yes | The command-line arguments of lastdb without the program name, one per element: the options, the output name of the database, then the FASTA file names (for example ["-R01", "db", "ref.fa"]); with the output name only, the file named - is read. |
| `files` | object | No | The virtual working directory: file name -> text. It holds the FASTA files the arguments name (and nothing else is read). |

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
| 1001 | the program's own refusals are exit status 1 with the message on `stderr` (not a tool error): an option that is not ported (`-p`, `-c`, `-m`, `-d`, `-S`, `-s`, `-w`, `-W`, `-P`, `-u`, `-a`, `-i`, `-b`, `-B`, `-C`, `-Q`, `-x`, `-D`, `-q`), a missing input file, a missing output name, an unknown option |
| 1002 | `arguments` is null or an element is null (ArgumentNullException / ArgumentException) |

## Examples

### Example 1: One reference sequence

**Tool Call:**
```json
{"tool": "lastdb", "arguments": {"arguments": ["db", "ref.fa"], "files": {"ref.fa": ">ref\nACGTACGTTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGATCGTAGCTAGCTAGCTAGC\n"}}}
```

**Response:** `exitCode` 0, `stdout` and `stderr` empty, `files`: `db.prj`, `db.tis`, `db.ssp`, `db.des` (their texts are in the `.mcp.json` example).

## Worked Example

`lastdb db ref.fa` reads `ref.fa` from `files`, translates the 68 letters with the DNA alphabet and returns `db.prj` (version, alphabet, `numofsequences=1`, `numofletters=68`, the letter frequencies, the masking settings), `db.tis` (the letters as the codes 0 - 3 with a delimiter 4 at both ends), `db.ssp` (the end of each sequence) and `db.des` (the names). The contents are private to this port: pass them unchanged in `files` of `lastal` (the letters of `db.tis` are control characters).

## See Also

- [`lastal`](lastal.md) - aligns query sequences to the database that this tool writes; [`mafft_command_last`](mafft_command_last.md) - the script mafft that starts both programs for `--lastpair`.
