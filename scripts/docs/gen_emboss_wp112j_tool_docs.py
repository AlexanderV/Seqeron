#!/usr/bin/env python3
"""B09 WP112j (F456): creates the per-tool documents (docs/mcp/tools/embosssequenceformats/<tool>.md / .mcp.json) of the tools seqretsetall sizeseq splitsource; `python3 scripts/docs/sync_mcp_tool_docs.py` then fills the
description and the input-schema rows from the code. The example output is what the installed program writes (gen_emboss_wp112j_tool_tests.py). Only creates a document that does not exist yet.
Usage (repository root): python3 scripts/docs/gen_emboss_wp112j_tool_docs.py"""
import json, os, re, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_emboss_wp112j_tool_tests as T  # noqa: E402

ALG = 'Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md'
SRC = 'Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.SetOutput.cs'
MID = 'Seqeron.Genomics.Emboss.SequenceFormats.EmbossSequencePrograms.%s'
# tool -> (summary, example title, example arguments, test case name)
TOOLS = {
    'seqretsetall': ('EMBOSS 6.6.0 seqretsetall: every set of the input (the sets of an alignment file such as phylip, or one set of all the sequences) written as a set to the sequence output, with the features of the sequences.',
                     'The two sets of a phylip file', {'sequence': T.PHYLIP, 'sequenceFormat': 'phylip'}, 'Seqretsetall_EverySetOfAPhylipFile'),
    'sizeseq': ('EMBOSS 6.6.0 sizeseq: the sequences of a set sorted by their length without gaps (the Shell sort of the library), shortest first or with descending the longest first.',
                'Four sequences, shortest first', {'sequences': T.SIZED}, 'Sizeseq_ShortestFirst'),
    'splitsource': ('EMBOSS 6.6.0 splitsource: a sequence of its own for every source feature of every sequence, named name_count_begin-end, with the tags organism, strain and clone of the feature in the description.',
                    'An entry with two source features', {'sequence': T.EMBL}, 'Splitsource_ASequenceForEverySourceFeature'),
}


def example_output(case):
    for name, call, binary, args, files in T.CASES:
        if name == case:
            text, written = T.run(shutil.which(binary), args, files)
            return T.norm(text), {k: T.norm(v) for k, v in written.items()}
    raise KeyError(case)


def main():
    for tool, (summary, title, arguments, case) in TOOLS.items():
        md_path = f'docs/mcp/tools/embosssequenceformats/{tool}.md'
        js_path = f'docs/mcp/tools/embosssequenceformats/{tool}.mcp.json'
        if os.path.exists(md_path) and os.path.exists(js_path):
            continue
        cs_text = open('src/Seqeron/Mcp/Seqeron.Mcp.EmbossSequenceFormats/Tools/EmbossSequenceFormatsTools.EmbossSetOutputPrograms.cs').read()
        m = re.search(r'Name = "%s".*?\[Description\("((?:[^"\\]|\\.)*)"\)\]' % tool, cs_text, re.S)
        desc = m.group(1).replace('\\"', '"') if m else summary
        out, others = example_output(case)
        mid = MID % tool.capitalize()
        text = f"""# {tool}

{summary}

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossSequenceFormats |
| **Tool Name** | `{tool}` |
| **Method ID** | `{mid}` |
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
| `text` | string | The text of the main output of the program (the alignment / table file out.txt, or the sequence output). |
| `files` | object | The other files the program wrote, by name. |
| `messages` | string[] | What the library printed on the error stream (warnings and errors). |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sequences cannot be empty |
| 1002 | The program died: the messages of the library (a value it refuses, an input no reader reads, a set of the wrong size, a protein that is not found), or an input on which the reference program ends in a signal (refused) |

## Examples

### Example 1: {title}

**Tool Call:**
```json
{json.dumps({'tool': tool, 'arguments': arguments}, indent=2)}
```

**Response:**
```json
{json.dumps({'text': out, 'files': others, 'messages': []}, indent=2)}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/{ALG})
"""
        open(md_path, 'w').write(text)
        doc = {
            '$schema': 'https://json-schema.org/draft/2020-12/schema', 'toolName': tool, 'serverName': 'EmbossSequenceFormats', 'version': '1.0.0', 'stability': 'stable', 'methodId': mid, 'docRef': SRC,
            'description': desc,
            'inputSchema': {'type': 'object', 'properties': {}, 'required': []},
            'outputSchema': {'type': 'object', 'properties': {'text': {'type': 'string', 'description': 'The text of the main output of the program.'}, 'files': {'type': 'object', 'description': 'The other files the program wrote, by name.'}, 'messages': {'type': 'array', 'items': {'type': 'string'}, 'description': 'What the library printed on the error stream (warnings and errors).'}}, 'required': ['text', 'files', 'messages']},
            'errors': [{'code': 1001, 'message': 'The sequences cannot be empty'}, {'code': 1002, 'message': 'The program died: the messages of the library, or an input on which the reference program ends in a signal (refused)'}],
            'examples': [{'name': title, 'input': arguments, 'output': {'text': out, 'files': others, 'messages': []}}],
        }
        open(js_path, 'w').write(json.dumps(doc, indent=2, ensure_ascii=False) + '\n')
        print('created', md_path)


if __name__ == '__main__':
    main()
