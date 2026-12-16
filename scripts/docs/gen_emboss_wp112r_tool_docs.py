#!/usr/bin/env python3
"""B09 WP112r (F462 - F464): creates the per-tool documents (docs/mcp/tools/<server>/<tool>.md / .mcp.json) of the tools emboss_retrieval_command, emboss_feature_command, emboss_tandem_command;
`python3 scripts/docs/sync_mcp_tool_docs.py` then fills the description and the input-schema rows from the code. The example outputs are what the installed programs write (recorded below, run on own
generated input). Only creates a document that does not exist yet.
Usage (repository root): python3 scripts/docs/gen_emboss_wp112r_tool_docs.py"""
import json
import os

ALG = 'Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md'
EMBL = ('ID   X1; SV 1; linear; genomic DNA; STD; UNC; 20 BP.\nXX\nAC   X1;\nXX\nFH   Key             Location/Qualifiers\nFH\nFT   gene            3..10\nFT                   /gene="abc"\nXX\n'
        'SQ   Sequence 20 BP; 6 A; 5 C; 5 G; 4 T; 0 other;\n     acgtacgtac gtacgtacgt                                              20\n//\n')
TOOLS = {
    'emboss_retrieval_command': dict(
        server='EmbossSequenceFormats', folder='embosssequenceformats', cls='EmbossSequenceFormatsTools',
        src='Seqeron.Genomics.Emboss.SequenceFormats/EmbossProgramRunner.cs', mid='EmbossProgramRunner.Run',
        summary='EMBOSS 6.6.0 seqret, seqretsplit, union, descseq and entret by command line, through the ACD qualifier parser of the library.',
        title='seqret of a sequence given as text', arguments={'program': 'seqret', 'arguments': ['-sequence', 'asis::ACGTACGTAC', '-outseq', 'stdout']},
        output={'text': '>asis\nACGTACGTAC\n', 'files': {}, 'messages': []}),
    'emboss_feature_command': dict(
        server='EmbossFeatureTools', folder='embossfeaturetools', cls='EmbossFeatureToolsTools',
        src='Seqeron.Genomics.Emboss.FeatureTools/EmbossFeatureToolsProgramRunner.cs', mid='EmbossFeatureToolsProgramRunner.Run',
        summary='EMBOSS 6.6.0 coderet, extractfeat, featreport, maskfeat, showfeat and twofeat by command line, through the ACD qualifier parser of the library.',
        title='maskfeat of the gene feature of an EMBL entry', arguments={'program': 'maskfeat', 'arguments': ['-sequence', 'e.embl', '-type', 'gene', '-outseq', 'stdout'], 'files': {'e.embl': EMBL}},
        output={'text': '>X1 X1.1\nacNNNNNNNNgtacgtacgt\n', 'files': {}, 'messages': []}),
    'emboss_tandem_command': dict(
        server='EmbossRepeats', folder='embossrepeats', cls='EmbossRepeatsTools',
        src='Seqeron.Genomics.Emboss.Repeats/EmbossRepeatProgramRunner.cs', mid='EmbossRepeatProgramRunner.Run',
        summary='EMBOSS 6.6.0 etandem and equicktandem by command line, through the ACD qualifier parser of the library.',
        title='etandem of a repeat of ACGT, report in excel format', arguments={'program': 'etandem', 'arguments': ['-sequence', 'asis::ACGTACGTACGTACGTACGTACGTACGTACGTACGT', '-minrepeat', '4', '-maxrepeat', '4', '-rformat', 'excel', '-outfile', 'stdout']},
        output={'text': 'SeqName\tStart\tEnd\tScore\tStrand\tSize\tCount\tIdentity\tConsensus\nasis\t1\t36\t32\t+\t4\t9\t100.0\tacgt\n', 'files': {}, 'messages': []}),
    # B09 WP112r2 (F466 - F467)
    'emboss_pairwise_command': dict(
        server='EmbossPairwiseAlignment', folder='embosspairwisealignment', cls='EmbossPairwiseAlignmentTools',
        src='Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwiseProgramRunner.cs', mid='EmbossPairwiseProgramRunner.Run',
        summary='EMBOSS 6.6.0 needle, needleall, water, stretcher, matcher, supermatcher, diffseq, distmat, dotmatcher, est2genome and megamerger by command line, through the ACD qualifier parser of the library.',
        title='needle of two short sequences given as text, FASTA alignment', arguments={'program': 'needle', 'arguments': ['asis::ACGTACGTACGTACGGT', 'asis::ACGTTCGTACGGT', '-aformat', 'fasta', '-outfile', 'stdout']},
        output={'text': '>asis\nACGTACGTACGTACGGT\n>asis\n----ACGTTCGTACGGT\n', 'files': {}, 'messages': []}),
    # B09 WP112r2 (F468)
    'emboss_pattern_command': dict(
        server='EmbossMotifs', folder='embossmotifs', cls='EmbossMotifsTools',
        src='Seqeron.Genomics.Emboss.Motifs/EmbossMotifProgramRunner.cs', mid='EmbossMotifProgramRunner.Run',
        summary='EMBOSS 6.6.0 fuzznuc, fuzzpro and fuzztran by command line, through the ACD qualifier parser of the library.',
        title='fuzznuc of the EcoRI site in a short sequence, report in excel format', arguments={'program': 'fuzznuc', 'arguments': ['a.fa', '-pattern', 'GAATTC', '-rformat', 'excel', '-outfile', 'stdout'], 'files': {'a.fa': '>s1 desc\nACGTGAATTCACGTACGTGAATTCAA\n'}},
        output={'text': 'SeqName\tStart\tEnd\tScore\tStrand\tPattern\tMismatch\ns1\t5\t10\t6\t+\tpattern:GAATTC\t.\ns1\t19\t24\t6\t+\tpattern:GAATTC\t.\n', 'files': {}, 'messages': []}),
}


def main():
    for tool, t in TOOLS.items():
        md_path = f"docs/mcp/tools/{t['folder']}/{tool}.md"
        js_path = f"docs/mcp/tools/{t['folder']}/{tool}.mcp.json"
        if os.path.exists(md_path) and os.path.exists(js_path):
            continue
        text = f"""# {tool}

{t['summary']}

## Overview

| Property | Value |
|----------|-------|
| **Server** | {t['server']} |
| **Tool Name** | `{tool}` |
| **Method ID** | `{t['mid']}` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

{t['summary']}

## Core Documentation Reference

- Source: [{t['src'].split('/')[-1]}](../../../../src/Seqeron/Algorithms/{t['src']})
- Algorithm doc: [{ALG.split('/')[-1]}](../../../algorithms/{ALG})

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|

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

### Example 1: {t['title']}

**Tool Call:**
```json
{json.dumps({'tool': tool, 'arguments': t['arguments']}, indent=2)}
```

**Response:**
```json
{json.dumps(t['output'], indent=2)}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/{ALG})
"""
        open(md_path, 'w', newline='\n').write(text)
        doc = {
            '$schema': 'https://json-schema.org/draft/2020-12/schema', 'toolName': tool, 'serverName': t['server'], 'version': '1.0.0', 'stability': 'stable', 'methodId': t['mid'], 'docRef': t['src'],
            'description': t['summary'],
            'inputSchema': {'type': 'object', 'properties': {}, 'required': []},
            'outputSchema': {'type': 'object', 'properties': {'text': {'type': 'string', 'description': 'The standard output of the program.'}, 'files': {'type': 'object', 'description': 'The files the program wrote, by name.'},
                                                              'messages': {'type': 'array', 'items': {'type': 'string'}, 'description': 'What the library printed on the error stream (warnings and errors).'}}, 'required': ['text', 'files', 'messages']},
            'errors': [{'code': 1001, 'message': 'The program is not one of the programs of the tool'},
                       {'code': 1002, 'message': 'The command line fails: the message of the installed program, or an input on which the reference program ends in a signal (refused)'}],
            'examples': [{'name': t['title'], 'input': t['arguments'], 'output': t['output']}],
        }
        open(js_path, 'w', newline='\n').write(json.dumps(doc, indent=2, ensure_ascii=False) + '\n')
        print('created', md_path)


if __name__ == '__main__':
    main()
