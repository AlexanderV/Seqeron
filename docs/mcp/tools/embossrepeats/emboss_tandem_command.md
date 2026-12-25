# emboss_tandem_command

EMBOSS 6.6.0 command line of etandem or equicktandem through the ACD qualifier parser of the library (unknown / ambiguous / missing qualifiers, -version, -gprompt, -squick, ACD variable references $(item) and the @(...) functions behave as in the installed programs). Returns the standard output, the files written (report, -origfile) and the messages of the error stream; a failing command line raises the message of the installed program. A database of .embossrc whose entries a server holds is read from the replies given in serverReplies: the tool opens no connection.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossRepeats |
| **Tool Name** | `emboss_tandem_command` |
| **Method ID** | `EmbossRepeatProgramRunner.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 command line of etandem or equicktandem through the ACD qualifier parser of the library (unknown / ambiguous / missing qualifiers, -version, -gprompt, -squick, ACD variable references $(item) and the @(...) functions behave as in the installed programs). Returns the standard output, the files written (report, -origfile) and the messages of the error stream; a failing command line raises the message of the installed program. A database of .embossrc whose entries a server holds is read from the replies given in serverReplies: the tool opens no connection.

## Core Documentation Reference

- Source: [EmbossRepeatProgramRunner.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.Repeats/EmbossRepeatProgramRunner.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `program` | string | Yes | etandem \| equicktandem. |
| `arguments` | array<string> | No | The command line as the installed program takes it, one token per element (for example ["-sequence", "in.fa", "-outseq", "stdout"]); -auto is implied. Unknown, ambiguous or missing qualifiers and bad values fail with the message of the installed program. |
| `files` | object | No | The files the program may read or write by name (file name -> text); the sequence files named on the command line are put here. |
| `serverReplies` | object | No | The replies of database servers by the address the program requests (http://host:port/path?query -> the whole reply with its HTTP status line and header lines, one character per byte); null = the connection is refused. A request without a reply fails with a message that names the address. |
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

### Example 1: etandem of a repeat of ACGT, report in excel format

**Tool Call:**
```json
{
  "tool": "emboss_tandem_command",
  "arguments": {
    "program": "etandem",
    "arguments": [
      "-sequence",
      "asis::ACGTACGTACGTACGTACGTACGTACGTACGTACGT",
      "-minrepeat",
      "4",
      "-maxrepeat",
      "4",
      "-rformat",
      "excel",
      "-outfile",
      "stdout"
    ]
  }
}
```

**Response:**
```json
{
  "text": "SeqName\tStart\tEnd\tScore\tStrand\tSize\tCount\tIdentity\tConsensus\nasis\t1\t36\t32\t+\t4\t9\t100.0\tacgt\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
