# emboss_retrieval_command

EMBOSS 6.6.0 command line of seqret, seqretsplit, union, descseq or entret through the ACD qualifier parser of the library (unknown / ambiguous / missing qualifiers, -version, -gprompt, -squick, ACD variable references $(item) and the @(...) functions behave as in the installed programs). Returns the standard output, the files written and the messages of the error stream; a failing command line raises the message of the installed program. A database of .embossrc whose entries a server holds (url, dbfetch, srswww, seqhound, mrs / mrs3 / mrs4, entrez) is read from the replies given in serverReplies: the tool opens no connection.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossSequenceFormats |
| **Tool Name** | `emboss_retrieval_command` |
| **Method ID** | `EmbossProgramRunner.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 command line of seqret, seqretsplit, union, descseq or entret through the ACD qualifier parser of the library (unknown / ambiguous / missing qualifiers, -version, -gprompt, -squick, ACD variable references $(item) and the @(...) functions behave as in the installed programs). Returns the standard output, the files written and the messages of the error stream; a failing command line raises the message of the installed program. A database of .embossrc whose entries a server holds (url, dbfetch, srswww, seqhound, mrs / mrs3 / mrs4, entrez) is read from the replies given in serverReplies: the tool opens no connection.

## Core Documentation Reference

- Source: [EmbossProgramRunner.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossProgramRunner.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `program` | string | Yes | seqret \| seqretsplit \| union \| descseq \| entret. |
| `arguments` | array<string> | No | The command line as the installed program takes it, one token per element (for example ["-sequence", "in.fa", "-outseq", "stdout"]); -auto is implied. Unknown, ambiguous or missing qualifiers and bad values fail with the message of the installed program. |
| `files` | object | No | The files the program may read or write by name (file name -> text); the sequence files named on the command line are put here. |
| `serverReplies` | object | No | The replies of servers by what the program asks for (the tool opens no connection). HTTP (database entries, DAS, BioMart, http:// inputs): http://host:port/path?query -> the whole reply with its status line and header lines, one character per byte, null = the connection is refused. FTP inputs: ftp://host:port/path -> the text of the file, null = no such file; ftp://host:port with null = the connection is refused. SQL databases (methods sql, chado, ensembl / ensemblgenomes): the database address as the definition writes it (ensembl: client://[user[:password]@]host[:port]/ followed by the database name for a statement of one database), a blank and the statement -> the rows one to a line with the columns between tabs (\N for NULL; \t, \n, \\ for a tab, a line end, a backslash in a value), or \E and the message of the client library; the address alone with null = no connection. A request without a reply fails with a message that names it. |
| `unknownHosts` | object | No | Hosts that the resolver does not find (host -> its message, e.g. "Name or service not known"). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The standard output of the program. |
| `files` | object | The files the program wrote, by name. |
| `messages` | string[] | What the library printed on the error stream (warnings and errors). |

## Errors

| Code | Message |
|------|---------|
| 1001 | The program is not one of the programs of the tool |
| 1002 | The command line fails: the message of the installed program (unknown / ambiguous / missing qualifier, bad value, a file that cannot be read), or an input on which the reference program ends in a signal (refused) |

## Examples

### Example 1: seqret of a sequence given as text

**Tool Call:**
```json
{
  "tool": "emboss_retrieval_command",
  "arguments": {
    "program": "seqret",
    "arguments": [
      "-sequence",
      "asis::ACGTACGTAC",
      "-outseq",
      "stdout"
    ]
  }
}
```

**Response:**
```json
{
  "text": ">asis\nACGTACGTAC\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
