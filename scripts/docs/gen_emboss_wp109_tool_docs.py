#!/usr/bin/env python3
"""B09 WP109: creates the per-tool documents (docs/mcp/tools/<server>/<tool>.md / .mcp.json) of the tools aligncopy aligncopypair infoalign cons tranalign (EmbossPairwiseAlignment), extractalign
(EmbossSequenceFormats) and consambig_program (EmbossMotifs); `python3 scripts/docs/sync_mcp_tool_docs.py` then fills the input-schema rows from the code. The example output is what the installed program writes
(gen_emboss_wp109_tool_tests.py). Only creates a document that does not exist yet.  Usage (repository root): python3 scripts/docs/gen_emboss_wp109_tool_docs.py"""
import json, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_emboss_wp109_tool_tests as T  # noqa: E402

ALG = 'Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md'
# tool -> (docs dir, server, F-number, source file (Seqeron/Algorithms/...), method id, summary, example title, example arguments)
TOOLS = {
    'aligncopy': ('embosspairwisealignment', 'EmbossPairwiseAlignment', 'F409', 'Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.AlignCopy.cs', 'Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.Aligncopy',
                  'EMBOSS 6.6.0 aligncopy: reads an alignment (any input format of seqret) and writes it in an alignment format.', 'An alignment of three proteins as FASTA', {'sequences': T.PROT, 'alignFormat': 'fasta'}),
    'aligncopypair': ('embosspairwisealignment', 'EmbossPairwiseAlignment', 'F409', 'Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.AlignCopy.cs', 'Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.Aligncopypair',
                      'EMBOSS 6.6.0 aligncopypair: reads an alignment of two sequences and writes it as a pairwise alignment.', 'An alignment of two nucleotide sequences as a pair', {'sequences': T.PAIR, 'alignFormat': 'pair'}),
    'infoalign': ('embosspairwisealignment', 'EmbossPairwiseAlignment', 'F411', 'Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Infoalign.cs', 'Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.Infoalign',
                  'EMBOSS 6.6.0 infoalign: one line of information (lengths, gaps, identical / similar / different residues, change, weight) for each sequence of an alignment.', 'Three aligned proteins', {'sequences': T.PROT}),
    'cons': ('embosspairwisealignment', 'EmbossPairwiseAlignment', 'F412', 'Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Cons.cs', 'Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.Cons',
             'EMBOSS 6.6.0 cons: the consensus sequence of a multiple alignment.', 'Consensus of three aligned proteins', {'sequences': T.PROT}),
    'tranalign': ('embosspairwisealignment', 'EmbossPairwiseAlignment', 'F414', 'Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Tranalign.cs', 'Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.Tranalign',
                  'EMBOSS 6.6.0 tranalign: puts the gaps of an aligned protein set into the nucleotide sequences that code for it.', 'Two coding sequences aligned through their proteins', {'nucleotides': T.NUC, 'proteins': T.AP}),
    'extractalign': ('embosssequenceformats', 'EmbossSequenceFormats', 'F410', 'Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.Extractalign.cs', 'Seqeron.Genomics.Emboss.SequenceFormats.EmbossSequencePrograms.Extractalign',
                    'EMBOSS 6.6.0 extractalign: extracts the same regions from every sequence of a multiple alignment.', 'Two regions of an alignment', {'sequences': T.DNA, 'regions': '2-5,8-10'}),
    'consambig_program': ('embossmotifs', 'EmbossMotifs', 'F413', 'Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.AmbiguousConsensus.cs', 'Seqeron.Genomics.Emboss.Motifs.EmbossMotifPrograms.Consambig',
                          'EMBOSS 6.6.0 consambig as the program runs it: the ambiguity-code consensus of an alignment file.', 'Ambiguity consensus of three aligned nucleotide sequences', {'sequences': T.DNA}),
}


def example_output(tool):
    for (server, _, _), cases in T.CASES.items():
        for name, call, binary, args, files, main, inputs in cases:
            if name.split('_')[0].lower() == tool.replace('_', ''):
                exe = shutil.which(binary)
                return T.norm(T.run(exe, args, files, main))
    raise KeyError(tool)


def main():
    import re
    for tool, (d, server, f, src, mid, summary, title, arguments) in TOOLS.items():
        md_path = f'docs/mcp/tools/{d}/{tool}.md'
        js_path = f'docs/mcp/tools/{d}/{tool}.mcp.json'
        if os.path.exists(md_path) and os.path.exists(js_path):
            continue
        # the description is filled by sync_mcp_tool_docs.py from the code
        cs_text = open(f'src/Seqeron/Mcp/Seqeron.Mcp.{server}/Tools/' + {'aligncopy': 'EmbossPairwiseAlignmentTools.AlignmentPrograms.cs', 'extractalign': 'EmbossSequenceFormatsTools.Extractalign.cs', 'consambig_program': 'EmbossMotifsTools.ConsambigProgram.cs'}.get(tool, 'EmbossPairwiseAlignmentTools.AlignmentPrograms.cs')).read()
        m = re.search(r'Name = "%s".*?\[Description\("((?:[^"\\]|\\.)*)"\)\]' % tool, cs_text, re.S)
        desc = m.group(1).replace('\\"', '"') if m else summary
        out = example_output(tool)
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
{json.dumps({'text': out, 'files': {}, 'messages': []}, indent=2)}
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
            'errors': [{'code': 1001, 'message': 'The sequences cannot be empty'}, {'code': 1002, 'message': 'The program died: the messages of the library, or an input on which the reference program ends in a signal (refused)'}],
            'examples': [{'name': title, 'input': arguments, 'output': {'text': out, 'files': {}, 'messages': []}}],
        }
        open(js_path, 'w').write(json.dumps(doc, indent=2, ensure_ascii=False) + '\n')
        print('created', md_path)


if __name__ == '__main__':
    main()
