#!/usr/bin/env python3
"""B09 WP110c (F425 - F429): creates the per-tool documents (docs/mcp/tools/embossrepeats/<tool>.md / .mcp.json) of the tools palindrome einverted dottup dotpath polydot (EmbossRepeats);
`python3 scripts/docs/sync_mcp_tool_docs.py` then fills the description and the input-schema rows from the code. The example output is what the installed program writes (gen_emboss_wp110c_tool_tests.py).
Only creates a document that does not exist yet.  Usage (repository root): python3 scripts/docs/gen_emboss_wp110c_tool_docs.py"""
import json, os, re, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_emboss_wp110c_tool_tests as T  # noqa: E402

ALG = 'Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md'
SRC = 'Seqeron.Genomics.Emboss.Repeats/EmbossRepeatCommandPrograms.%s.cs'
MID = 'Seqeron.Genomics.Emboss.Repeats.EmbossRepeatProgramRunner.Run(%s)'
# tool -> (F-number, source name, summary, example title, example arguments, test case name)
TOOLS = {
    'palindrome': ('F425', 'Palindrome', 'EMBOSS 6.6.0 palindrome: inverted repeats (stems with a gap, mismatches allowed) of nucleotide sequences, listed with the arms and the pairing bars.', 'Two sequences with a hairpin each', {'sequences': T.HAIRPIN, 'minPalindromeLength': 8}, 'Palindrome_Defaults'),
    'einverted': ('F426', 'Einverted', 'EMBOSS 6.6.0 einverted: inverted repeats found by a dynamic-programming score along the diagonal of the sequence and its reverse complement.', 'Hairpins of at least score 30', {'sequences': T.HAIRPIN, 'threshold': 30}, 'Einverted_Defaults'),
    'dottup': ('F427', 'Dottup', 'EMBOSS 6.6.0 dottup: the word-match dot plot of two sequences, as the data file of -graph data.', 'Two nucleotide sequences, word size 5', {'sequenceA': T.DA, 'sequenceB': T.DB, 'wordSize': 5}, 'Dottup_Defaults'),
    'dotpath': ('F428', 'Dotpath', 'EMBOSS 6.6.0 dotpath: the non-overlapping word-match dot plot of two sequences, as the data file of -graph data.', 'Two nucleotide sequences, word size 4', {'sequenceA': T.DA, 'sequenceB': T.DB, 'wordSize': 4}, 'Dotpath_Defaults'),
    'polydot': ('F429', 'Polydot', 'EMBOSS 6.6.0 polydot: the all-against-all dot plots of a sequence set in one picture, as the data file of -graph data.', 'Three sequences, word size 5', {'sequences': T.SET, 'wordSize': 5, 'gap': 4}, 'Polydot_Defaults'),
}


def example(case):
    for name, call, binary, args, files, main, inputs in T.CASES:
        if name == case:
            text, others = T.run(shutil.which(binary), args, files, main)
            return T.norm(text), {k: T.norm(v) for k, v in others.items()}
    raise KeyError(case)


def main():
    for tool, (f, src, summary, title, arguments, case) in TOOLS.items():
        md_path = f'docs/mcp/tools/embossrepeats/{tool}.md'
        js_path = f'docs/mcp/tools/embossrepeats/{tool}.mcp.json'
        if os.path.exists(md_path) and os.path.exists(js_path):
            continue
        cs_text = open('src/Seqeron/Mcp/Seqeron.Mcp.EmbossRepeats/Tools/EmbossRepeatsTools.RepeatPrograms.cs').read()
        m = re.search(r'Name = "%s".*?\[Description\("((?:[^"\\]|\\.)*)"\)\]' % tool, cs_text, re.S)
        desc = m.group(1).replace('\\"', '"') if m else summary
        mid = MID % ('"%s"' % tool)
        out, others = example(case)
        text = f"""# {tool}

{summary}

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossRepeats |
| **Tool Name** | `{tool}` |
| **Method ID** | `{mid}` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

{desc}

## Core Documentation Reference

- Source: [{(SRC % src).split('/')[-1]}](../../../../src/Seqeron/Algorithms/{SRC % src})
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
| 1001 | The sequences cannot be empty |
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
            '$schema': 'https://json-schema.org/draft/2020-12/schema', 'toolName': tool, 'serverName': 'EmbossRepeats', 'version': '1.0.0', 'stability': 'stable', 'methodId': mid, 'docRef': SRC % src,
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
