# dbtell

EMBOSS 6.6.0 dbtell: the definition of a database of the standard EMBOSS configuration.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossSequenceFormats |
| **Tool Name** | `dbtell` |
| **Method ID** | `EmbossProgramRunner.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 dbtell: the definition of the database as the configuration holds it (the standard configuration of the installation: the ontologies chebi, eco, edam, edam_data, edam_format, edam_identifier, edam_operation, edam_topic, go, go_component, go_function, go_process, pw, ro, so, swo, the data resource catalogue drcat and the taxonomy taxon; with files also the user's .embossrc and the files it includes): the file that defines it, the access levels (id, query, all), the attributes and, with full, the aliases; an alias is reported as such; a name that only the DRCAT catalogue defines (embl, uniprot, pdb ...) gives the line 'defined in DRCAT'; any other name gives no output. A database drcat of the user replaces the catalogue that such a name is looked up in (its type, format, access method, fields and files, with their messages). With server the database is that of the cache file of the server (a standard server: srs, dkfz, ensembl, ensemblgenomes, das, biomart, mrs, mrs3, mrs4, entrez, ebeye, wsdbfetch, dbfetch; or a SERVER block of .embossrc): the attribute cachefile, by default server.NAME, read from files (.embossdata/server.NAME) or from installationFiles, the newer by the date in its first line, as the program chooses; attributes the database does not have are those of the server. The cache files of the installation are third-party data that Seqeron does not ship: give them in installationFiles (a run that needs one without them is refused). Equals the installed program on 2292 runs (standard output, error stream, exit status and written files byte for byte). B09 WP67 (F309), WP113 (F490), WP113c (F615 - F621), WP113d (F622).

## Core Documentation Reference

- Source: [EmbossSequencePrograms.Dbtell.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.Dbtell.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: [generate_emboss_prog_db_oracle.py](../../../../scripts/alignment/generate_emboss_prog_db_oracle.py), [generate_emboss_prog_wp113c_oracle.py](../../../../scripts/alignment/generate_emboss_prog_wp113c_oracle.py) (-server, configuration files)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `database` | string | Yes | The name of the database (any case), e.g. go_process, drcat, EMBL. |
| `full` | boolean | No | Verbose output (-full): the aliases of the database follow its definition. (default: false) |
| `server` | string | No | The name of a server (-server): the database is looked up in the cache file of this server. |
| `files` | object | No | Configuration files of the user by name (file name -> text): .embossrc (DBNAME, SERVER, ALIAS, SET, IF, INCLUDE definitions), the files it includes, and server cache files as .embossdata/server.NAME (first line '# NAME 2024-05-01', then DBNAME and ALIAS definitions). |
| `installationFiles` | object | No | Files of the installation's data directory /usr/share/EMBOSS by path below it (path -> text), e.g. server.ensembl (needed for the cache files of the standard servers), the site file emboss.default or a data or index file that a database definition names. An empty object means an installation without such files. |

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
| 1001 | A standard server is asked and `installationFiles` is not given (the message names the cache file); a configuration that runs an external command; a case where the installed program has no defined result |

## Examples

### Example 1: A run on the standard configuration

**User Prompt:**
> Tell me the definition of the database go_process.

**Expected Tool Call:**
```json
{"tool": "dbtell", "arguments": {"database": "go_process"}}
```

**Response:**
```json
{"text": "# go_process is defined in standard\n# access levels id: Yes query: Yes all: Yes\n\nDBNAME go_process [\n   format:         \"obo\"\n   method:         \"emboss\"\n   type:           \"obo\"\n   comment:        \"Gene Ontology (biological processes)\"\n   directory:      \"/usr/share/EMBOSS/data/OBO\"\n   field:          \"id ! identifier without the prefix\"\n   field:          \"acc ! full name and any alternate identifier(s)\"\n   field:          \"nam ! words in the name\"\n   field:          \"isa ! parent identifier from is_a relation(s)\"\n   field:          \"des ! words in the description\"\n   field:          \"ns ! namespace\"\n   indexdirectory: \"/usr/share/EMBOSS/index\"\n   namespace:      \"biological_process\"\n   release:        \"1.1.3300\"\n   edamdat:        \"0966 ! Ontology term\"\n   edamfmt:        \"2196 ! OBO format\"\n   edamid:         \"1176 ! GO term ID\"\n   edamtpc:        \"0089 ! Ontologies\"\n   taxon:          \"1 all\"\n]\n", "files": {}, "messages": []}
```

The output is the text the installed program writes.

### Example 2: A database of a server of the user

**User Prompt:**
> Which definition does my server mysrv hold for the database genesdb?

**Expected Tool Call:**
```json
{"tool": "dbtell", "arguments": {"database": "genesdb", "server": "mysrv", "files": {".embossrc": "SERVER mysrv [ type: N method: ensembl url: \"http://example.org/mysrv\" ]\n", ".embossdata/server.mysrv": "# server.mysrv 2024-05-01\nDBNAME genesdb [ format: fasta ]\n"}}}
```

**Response:**
```json
{"text": "# genesdb is defined in <WORK>/.embossdata/server.mysrv\n# access levels id: Yes query: Yes all: No\n\nDBNAME genesdb [\n   format:         \"fasta\"\n   method:         \"ensembl\"\n   type:           \"N\"\n   url:            \"http://example.org/mysrv\"\n]\n", "files": {}, "messages": []}
```

`<WORK>` stands for the work directory of the run.

## See Also

- [nucmer_clusters](nucmer_clusters.md) - the anchor-clustering stage of nucmer
