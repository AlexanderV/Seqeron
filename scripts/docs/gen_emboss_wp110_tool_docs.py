#!/usr/bin/env python3
"""B09 WP110: creates the per-tool documents (docs/mcp/tools/multiplealignment/emma.md / .mcp.json) of the tool emma; `python3 scripts/docs/sync_mcp_tool_docs.py` then fills the input-schema rows from the code.
The example output is what the installed emma writes (gen_emboss_wp110_tool_tests.py). Only creates a document that does not exist yet.  Usage (repository root): python3 scripts/docs/gen_emboss_wp110_tool_docs.py"""
import json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_emboss_wp110_tool_tests as T  # noqa: E402

ALG = 'Alignment/Multiple_Sequence_Alignment.md'
TOOL, DIR, SERVER = 'emma', 'multiplealignment', 'MultipleAlignment'
SRC = 'Seqeron.Genomics.Emboss.ProgressiveAlignment/EmbossProgressiveAlignmentPrograms.Emma.cs'
MID = 'Seqeron.Genomics.Emboss.ProgressiveAlignment.EmbossProgressiveAlignmentPrograms.Emma'
SUMMARY = 'EMBOSS 6.6.0 emma: the progressive multiple alignment of ClustalW 2.1 through the EMBOSS interface (alignment, dendrogram, the transcript of ClustalW).'
TITLE = 'Four proteins aligned with the defaults'


def main():
    md_path = f'docs/mcp/tools/{DIR}/{TOOL}.md'
    js_path = f'docs/mcp/tools/{DIR}/{TOOL}.mcp.json'
    if os.path.exists(md_path) and os.path.exists(js_path):
        return
    cs_text = open(f'src/Seqeron/Mcp/Seqeron.Mcp.{SERVER}/Tools/MultipleAlignmentTools.Emma.cs').read()
    m = re.search(r'Name = "%s".*?\[Description\("((?:[^"\\]|\\.)*)"\)\]' % TOOL, cs_text, re.S)
    desc = m.group(1).replace('\\"', '"')
    so, se, aln, dnd = T.run(['-sequence', 'sequences.dat', '-outseq', 'out.aln', '-dendoutfile', 'out.dnd'], {'sequences.dat': T.PROT})
    out = {'alignment': aln, 'dendrogram': dnd, 'stdout': T.norm(so), 'messages': [], 'files': {}}
    arguments = {'sequences': T.PROT}
    text = f"""# {TOOL}

{SUMMARY}

## Overview

| Property | Value |
|----------|-------|
| **Server** | {SERVER} |
| **Tool Name** | `{TOOL}` |
| **Method ID** | `{MID}` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

{desc}

## Core Documentation Reference

- Source: [{SRC.split('/')[-1]}](../../../../src/Seqeron/Algorithms/{SRC})
- Algorithm doc: [{ALG.split('/')[-1]}](../../../algorithms/{ALG})

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `alignment` | string | The alignment file the program wrote (the format of the output). |
| `dendrogram` | string | The dendrogram (guide tree) file. |
| `stdout` | string | What the program printed to the standard output: the transcript of ClustalW. |
| `messages` | string[] | What the program printed to the error stream (warnings of out-of-range values). |
| `files` | object | The other files the program wrote, by name. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sequences cannot be empty |
| 1002 | The program died: fewer than two sequences, an input no reader reads, an unknown matrix or format, a matrix file that is not given, a dendrogram that ClustalW refuses; or an input on which the reference program ends in invalid memory access (refused) |

## Examples

### Example 1: {TITLE}

**Tool Call:**
```json
{json.dumps({'tool': TOOL, 'arguments': arguments}, indent=2)}
```

**Response:**
```json
{json.dumps(out, indent=2)}
```

## See Also

- [Multiple sequence alignment](../../../algorithms/{ALG})
"""
    open(md_path, 'w').write(text)
    doc = {
        '$schema': 'https://json-schema.org/draft/2020-12/schema', 'toolName': TOOL, 'serverName': SERVER, 'version': '1.0.0', 'stability': 'stable', 'methodId': MID, 'docRef': SRC,
        'description': desc,
        'inputSchema': {'type': 'object', 'properties': {}, 'required': []},
        'outputSchema': {'type': 'object', 'properties': {'alignment': {'type': 'string'}, 'dendrogram': {'type': 'string'}, 'stdout': {'type': 'string'}, 'messages': {'type': 'array', 'items': {'type': 'string'}}, 'files': {'type': 'object'}}, 'required': ['alignment', 'dendrogram', 'stdout', 'messages', 'files']},
        'errors': [{'code': 1001, 'message': 'The sequences cannot be empty'}, {'code': 1002, 'message': 'The program died (fewer than two sequences, unknown matrix or format, missing matrix file) or the reference program ends in invalid memory access (refused)'}],
        'examples': [{'name': TITLE, 'input': arguments, 'output': out}],
    }
    open(js_path, 'w').write(json.dumps(doc, indent=2, ensure_ascii=False) + '\n')
    print('created', md_path)


if __name__ == '__main__':
    main()
