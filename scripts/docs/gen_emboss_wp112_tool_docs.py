#!/usr/bin/env python3
"""B09 WP112 (F441 -): creates the per-tool documents (docs/mcp/tools/<server dir>/<tool>.md / .mcp.json) of the tools of the programs ported in WP112;
`python3 scripts/docs/sync_mcp_tool_docs.py` then fills the description and the input-schema rows from the code. The example output is what the installed program writes (gen_emboss_wp112_tool_tests.py).
Only creates a document that does not exist yet.  Usage (repository root): python3 scripts/docs/gen_emboss_wp112_tool_docs.py"""
import json, os, re, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_emboss_wp112_tool_tests as T  # noqa: E402

ALG = 'Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md'
# tool -> (server, F-number, method id, source (Algorithms/...), tool source file (Mcp/Seqeron.Mcp.<server>/Tools/...), summary, example title, example arguments, test case name)
TOOLS = {
    'sixpack': ('EmbossOpenReadingFrames', 'F441', 'Seqeron.Genomics.Emboss.OpenReadingFrames.EmbossOrfProgramRunner.Run("sixpack")', 'Seqeron.Genomics.Emboss.OpenReadingFrames/EmbossOrfPrograms.Sixpack.cs', 'EmbossOpenReadingFramesTools.EmbossSequencePrograms4.cs',
                'EMBOSS 6.6.0 sixpack: a nucleotide sequence displayed with its six frame translations and the open reading frames it contains (the ORFs as protein sequences).', 'Two nucleotide sequences, ORFs of at least four residues', {'sequence': T.DNA, 'orfminsize': 4}, 'Sixpack_Defaults'),
    'showseq': ('EmbossMotifs', 'F442', 'Seqeron.Genomics.Emboss.Motifs.EmbossMotifProgramRunner.Run("showseq")', 'Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.Showseq.cs', 'EmbossMotifsTools.EmbossSequencePrograms5.cs',
                'EMBOSS 6.6.0 showseq: a nucleotide sequence displayed with translations of its frames, ticks, the complement, restriction sites, features and annotation one above the other in blocks.', 'A sequence with a translation and ranges to uppercase', {'sequence': T.ONE, 'width': 30, 'translate': '4-30', 'uppercase': '5-12', 'number': True}, 'Showseq_DefaultFormatWithTranslationAndRanges'),
    'vectorstrip': ('EmbossMotifs', 'F443', 'Seqeron.Genomics.Emboss.Motifs.EmbossMotifProgramRunner.Run("vectorstrip")', 'Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.Vectorstrip.cs', 'EmbossMotifsTools.EmbossSequencePrograms6.cs',
                    'EMBOSS 6.6.0 vectorstrip: strips the sequence of cloning vector at its 5-prime and 3-prime end, given a vectors file or two linker sequences; the hits are listed and the clipped sequences written.', 'Sequences with a vectors file', {'sequence': T.VSEQ, 'vectors': T.VEC}, 'Vectorstrip_VectorsFileFivePrimeAndThreePrime'),
    'tfscan': ('EmbossMotifs', 'F444', 'Seqeron.Genomics.Emboss.Motifs.EmbossMotifProgramRunner.Run("tfscan")', 'Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.Tfscan.cs', 'EmbossMotifsTools.EmbossSequencePrograms6.cs',
               'EMBOSS 6.6.0 tfscan: scans DNA sequences for transcription factor binding sites (the patterns of a TRANSFAC-derived factor file) and reports the hits.', 'Sequences scanned with a factor file', {'sequence': T.TSEQ, 'transfac': T.TFDB}, 'Tfscan_SitesOfAFactorFile'),
}


def example(case):
    for server, name, call, binary, args, files, main, inputs in T.CASES:
        if name == case:
            text, others = T.run(shutil.which(binary), args, files, main)
            return T.norm(text), {k: T.norm(v) for k, v in others.items()}
    raise KeyError(case)


def main():
    for tool, (server, f, mid, src, toolsrc, summary, title, arguments, case) in TOOLS.items():
        sdir = server.lower()
        md_path = f'docs/mcp/tools/{sdir}/{tool}.md'
        js_path = f'docs/mcp/tools/{sdir}/{tool}.mcp.json'
        if os.path.exists(md_path) and os.path.exists(js_path):
            continue
        cs_text = open(f'src/Seqeron/Mcp/Seqeron.Mcp.{server}/Tools/{toolsrc}').read()
        m = re.search(r'Name = "%s".*?\[Description\("((?:[^"\\]|\\.)*)"\)\]' % tool, cs_text, re.S)
        desc = m.group(1).replace('\\"', '"') if m else summary
        out, others = example(case)
        text = f"""# {tool}

{summary}

## Overview

| Property | Value |
|----------|-------|
| **Server** | {server} |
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
| 1001 | The sequence cannot be empty |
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
            '$schema': 'https://json-schema.org/draft/2020-12/schema', 'toolName': tool, 'serverName': server, 'version': '1.0.0', 'stability': 'stable', 'methodId': mid, 'docRef': src,
            'description': desc,
            'inputSchema': {'type': 'object', 'properties': {}, 'required': []},
            'outputSchema': {'type': 'object', 'properties': {'text': {'type': 'string', 'description': 'The text of the main output of the program.'}, 'files': {'type': 'object', 'description': 'The other files the program wrote, by name.'}, 'messages': {'type': 'array', 'items': {'type': 'string'}, 'description': 'What the library printed on the error stream (warnings and errors).'}}, 'required': ['text', 'files', 'messages']},
            'errors': [{'code': 1001, 'message': 'The sequence cannot be empty'}, {'code': 1002, 'message': 'The program died: the messages of the library, or an input on which the reference program ends in a signal (refused)'}],
            'examples': [{'name': title, 'input': arguments, 'output': {'text': out, 'files': others, 'messages': []}}],
        }
        open(js_path, 'w').write(json.dumps(doc, indent=2, ensure_ascii=False) + '\n')
        print('created', md_path)


if __name__ == '__main__':
    main()
