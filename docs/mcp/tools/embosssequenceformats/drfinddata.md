# drfinddata

EMBOSS 6.6.0 drfinddata: finds the data resources of the DRCAT catalogue by the EDAM data term of their output.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossSequenceFormats |
| **Tool Name** | `drfinddata` |
| **Method ID** | `EmbossProgramRunner.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 drfinddata: the data resources of the catalogue DRCAT whose EDAM data terms match the keywords of query (comma separated; the identifier, the accession or a word of the name or a synonym of a term of the ontology edam; * is a wildcard): every term found and, with subclasses (default), all its descendants (is_a); every catalogue entry that lists such a term as EDAMdat is written once, in the order the indexes of the installation return them, in the outputFormat drcat (the entries as in DRCAT.dat), basic (identifier, name and URL) or list (drcat:IDENTIFIER). The EDAM ontology and the DRCAT catalogue are those of the EMBOSS 6.6.0 installation, embedded in the library. With files the configuration of the user's .embossrc is read first: a database edam or drcat that it defines replaces the catalogue, as in the program - its type, format, access method (emboss: index files of dbxobo / dbxresource, direct, emblcd; app, external and srs run a command that is not there), fields, restrictions and files (given in files, or those of the installation that it names) decide what the queries read and what the library reports; a walk over the subclasses that never ends is refused. wsdbfetch and ebeye give the messages of the program (the installed library has no SOAP). A database that is read through an OBDA index reads the index files given in files; one whose entries a server holds (url, dbfetch, srswww, seqhound or mrs with a url; entrez) is read from the replies given in serverReplies: the tool opens no connection. Equals the installed program on 1203 runs (standard output, error stream, exit status and written files byte for byte); an output directory, or an output file in a directory that does not exist (the reference program dies by a segmentation fault), is refused. B09 WP67 (F309), WP113d (F622).

## Core Documentation Reference

- Source: [EmbossSequencePrograms.Drfinddata.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.Drfinddata.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: [generate_emboss_prog_db_oracle.py](../../../../scripts/alignment/generate_emboss_prog_db_oracle.py)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `query` | string | Yes | The keywords, comma separated: an EDAM identifier (1300 or EDAM_data:1300), a word of a term name (transcript) or a pattern with * (Al*); upper or lower case. |
| `subclasses` | boolean | No | Also find the descendants of the terms (-subclasses, default true; false = -nosubclasses). (default: true) |
| `outputFormat` | string | No | The output format (-oformat): drcat (default), basic or list. |
| `files` | object | No | Configuration files of the user by name (file name -> text): .embossrc and the files it includes, and the data or index files of a database that it defines. |
| `installationFiles` | object | No | Files of the installation's directory /usr/share/EMBOSS by path below it (path -> text), e.g. data/OBO/so.obo: needed when a database definition of the user names a file of the installation other than those of edam and drcat. |
| `serverReplies` | object | No | The replies of servers by what the program asks for (the tool opens no connection). HTTP (database entries, DAS, BioMart, http:// inputs): http://host:port/path?query -> the whole reply with its status line and header lines, one character per byte, null = the connection is refused. FTP inputs: ftp://host:port/path -> the text of the file, null = no such file; ftp://host:port with null = the connection is refused. SQL databases (methods sql, chado, ensembl / ensemblgenomes): the database address as the definition writes it (ensembl: client://[user[:password]@]host[:port]/ followed by the database name for a statement of one database), a blank and the statement -> the rows one to a line with the columns between tabs (\N for NULL; \t, \n, \\ for a tab, a line end, a backslash in a value), or \E and the message of the client library; the address alone with null = no connection. A request without a reply fails with a message that names it. |
| `unknownHosts` | object | No | Hosts that the resolver does not find (host -> its message, e.g. "Name or service not known"). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The text the program writes to standard output. |
| `files` | object | The other files the program wrote, by name (none). |
| `messages` | string[] | What the library printed on the error stream (warnings and errors). |

## Errors

| Code | Message |
|------|---------|
| 1001 | The program died: the messages of the library (a value it refuses) |
| 1001 | An input on which the reference program dies by a fault is refused |

## Examples

### Example 1: A run on the standard configuration

**User Prompt:**
> Find the data resources whose output is a microarray data type.

**Expected Tool Call:**
```json
{"tool": "drfinddata", "arguments": {"query": "microarray", "subclasses": false, "outputFormat": "list"}}
```

**Response:**
```json
{"text": "drcat:CleanEx\ndrcat:ArrayExpress\n", "files": {}, "messages": []}
```

The output is the text the installed program writes.

## See Also

- [nucmer_clusters](nucmer_clusters.md) - the anchor-clustering stage of nucmer
