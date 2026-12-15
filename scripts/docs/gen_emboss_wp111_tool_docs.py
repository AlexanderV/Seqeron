#!/usr/bin/env python3
"""B09 WP111 (F439): creates the per-tool documents (docs/mcp/tools/embosspairwisealignment/<tool>.md / .mcp.json) of the tools prophecy profit prophet prettyplot (EmbossPairwiseAlignment);
`python3 scripts/docs/sync_mcp_tool_docs.py` then fills the description and the input-schema rows from the code. The example output is what the installed program writes (gen_emboss_wp111_tool_tests.py).
Only creates a document that does not exist yet.  Usage (repository root): python3 scripts/docs/gen_emboss_wp111_tool_docs.py"""
import json, os, re, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_emboss_wp111_tool_tests as T  # noqa: E402

ALG = 'Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md'
SRC = 'Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Profiles.cs'
SRC_PRETTY = 'Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Prettyplot.cs'
MID = 'Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwiseProgramRunner.Run(%s)'
# tool -> (F-number, summary, example title, example arguments, test case name)
TOOLS = {
    'prophecy': ('F439', 'EMBOSS 6.6.0 prophecy: the profile (position-specific scoring matrix) of a multiple alignment, Frequency, Gribskov or Henikoff, as the file profit and prophet read.', 'A Gribskov profile of four sequences', {'sequences': T.ALN, 'profileType': 'G', 'name': 'demo'}, 'Prophecy_Gribskov'),
    'profit': ('F439', 'EMBOSS 6.6.0 profit: scans sequences with a profile made by prophecy and reports the best scoring window of every sequence.', 'Two sequences scanned with a Gribskov profile', {'profile': T.PG, 'sequences': T.QUERY}, 'Profit_ScansWithAGribskovProfile'),
    'prettyplot': ('F440', 'EMBOSS 6.6.0 prettyplot: a multiple alignment drawn with boxes, colours and a consensus (the data of the drawing, one file per page).', 'A protein alignment drawn page by page', {'sequences': T.ALN, 'residuesPerLine': 11, 'listOptions': False, 'numbers': False, 'maxNameLength': 5, 'consensus': True, 'graphQualifiers': '-gsubtitle SUB'}, 'Prettyplot_ProteinConsensusBoxesAndColours'),
    'prophet': ('F439', 'EMBOSS 6.6.0 prophet: aligns sequences to a Gribskov or Henikoff profile made by prophecy.', 'Two sequences aligned to a Henikoff profile', {'profile': T.PH, 'sequences': T.QUERY}, 'Prophet_AlignsToAHenikoffProfile'),
}


def example(case):
    for name, call, binary, args, files, main, inputs in T.CASES:
        if name == case:
            text, others = T.run(shutil.which(binary), args, files, main)
            return T.norm(text), {k: T.norm(v) for k, v in others.items()}
    raise KeyError(case)


def main():
    for tool, (f, summary, title, arguments, case) in TOOLS.items():
        md_path = f'docs/mcp/tools/embosspairwisealignment/{tool}.md'
        js_path = f'docs/mcp/tools/embosspairwisealignment/{tool}.mcp.json'
        if os.path.exists(md_path) and os.path.exists(js_path):
            continue
        cs_text = open('src/Seqeron/Mcp/Seqeron.Mcp.EmbossPairwiseAlignment/Tools/EmbossPairwiseAlignmentTools.%s.cs' % ('Prettyplot' if tool == 'prettyplot' else 'Profiles')).read()
        m = re.search(r'Name = "%s".*?\[Description\("((?:[^"\\]|\\.)*)"\)\]' % tool, cs_text, re.S)
        desc = m.group(1).replace('\\"', '"') if m else summary
        src = SRC_PRETTY if tool == 'prettyplot' else SRC
        mid = MID % ('"%s"' % tool)
        out, others = example(case)
        text = f"""# {tool}

{summary}

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `{tool}` |
| **Method ID** | `{mid}` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

{desc}

## Core Documentation Reference

- Source: [{src.split('/')[-1]}](../../../../src/Seqeron/Algorithms/{src})
- Algorithm doc: [{ALG.split('/')[-1]}](../../../algorithms/{ALG})

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The text of the main output of the program (the report file out.txt, or the data file of the graph). |
| `files` | object | The other files the program wrote, by name. |
| `messages` | string[] | What the library printed on the error stream (warnings and errors). |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sequences (or the profile) cannot be empty |
| 1002 | The program died: the messages of the library (a value it refuses, an input no reader reads), or an input on which the reference program ends in a signal (refused) |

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
            '$schema': 'https://json-schema.org/draft/2020-12/schema', 'toolName': tool, 'serverName': 'EmbossPairwiseAlignment', 'version': '1.0.0', 'stability': 'stable', 'methodId': mid, 'docRef': src,
            'description': desc,
            'inputSchema': {'type': 'object', 'properties': {}, 'required': []},
            'outputSchema': {'type': 'object', 'properties': {'text': {'type': 'string', 'description': 'The text of the main output of the program.'}, 'files': {'type': 'object', 'description': 'The other files the program wrote, by name.'}, 'messages': {'type': 'array', 'items': {'type': 'string'}, 'description': 'What the library printed on the error stream (warnings and errors).'}}, 'required': ['text', 'files', 'messages']},
            'errors': [{'code': 1001, 'message': 'The sequences (or the profile) cannot be empty'}, {'code': 1002, 'message': 'The program died: the messages of the library, or an input on which the reference program ends in a signal (refused)'}],
            'examples': [{'name': title, 'input': arguments, 'output': {'text': out, 'files': others, 'messages': []}}],
        }
        open(js_path, 'w').write(json.dumps(doc, indent=2, ensure_ascii=False) + '\n')
        print('created', md_path)


if __name__ == '__main__':
    main()
