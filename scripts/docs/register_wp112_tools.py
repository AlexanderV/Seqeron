#!/usr/bin/env python3
"""B09 WP112 (F441 -): registers the tools of the programs ported in WP112 (sixpack in Seqeron.Mcp.EmbossOpenReadingFrames; showseq, tfscan in Seqeron.Mcp.EmbossMotifs; vectorstrip ... in the server of the program)
in the hand-kept registries with the register() of register_wp109_tools.py (MCP_STATUS.md, docs/mcp/README.md, traceability.md, gen-catalog.py counts, the server README, the root README, the skill texts that name the total)
and in the bio-annotation tool map. Idempotent.
Usage (repository root): python3 scripts/docs/register_wp112_tools.py ; python3 scripts/skills/gen-catalog.py ; python3 scripts/skills/sync-github-skills.py"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import register_wp109_tools as R  # noqa: E402

ORF = 'Seqeron.Genomics.Emboss.OpenReadingFrames.EmbossOrfProgramRunner.Run("%s")'
MOT = 'Seqeron.Genomics.Emboss.Motifs.EmbossMotifProgramRunner.Run("%s")'
TOOLS = [
    ('sixpack', 'embossopenreadingframes', 'EmbossOpenReadingFrames', ORF % 'sixpack', 'Seqeron.Genomics.Emboss.OpenReadingFrames/EmbossOrfPrograms.Sixpack.cs', 'EMBOSS 6.6.0 sixpack: a nucleotide sequence displayed with its six frame translations and the open reading frames it contains (the ORFs as protein sequences).'),
    ('showseq', 'embossmotifs', 'EmbossMotifs', MOT % 'showseq', 'Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.Showseq.cs', 'EMBOSS 6.6.0 showseq: a nucleotide sequence displayed with translations of its frames, ticks, the complement, restriction sites, features and annotation one above the other.'),
    ('vectorstrip', 'embossmotifs', 'EmbossMotifs', MOT % 'vectorstrip', 'Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.Vectorstrip.cs', 'EMBOSS 6.6.0 vectorstrip: strips the sequence of cloning vector at its 5-prime and 3-prime end, given a vectors file or two linker sequences.'),
    ('tfscan', 'embossmotifs', 'EmbossMotifs', MOT % 'tfscan', 'Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.Tfscan.cs', 'EMBOSS 6.6.0 tfscan: scans DNA sequences for transcription factor binding sites (the patterns of a factor file) and reports the hits.'),
]


def contract_test(new):
    """the tool names the registration contract tests of the servers expect"""
    for server in sorted({t[2] for t in new}):
        p = 'tests/Seqeron/Seqeron.Mcp.%s.Tests/Contracts/ToolRegistrationContractTests.cs' % server
        s = R.rd(p)
        names = sorted(set(re.findall(r'^        "([a-z_0-9]+)",$', s, re.M)) | {t[0] for t in TOOLS if t[2] == server})
        body = ''.join('        "%s",\n' % n for n in names)
        s = re.sub(r'(ExpectedToolNames \{ get; \} =\s*(?:new\[\] )?\n    \{\n)(?:        "[a-z_0-9]+",\n)+', lambda m: m.group(1) + body, s)
        R.wr(p, s)


def tool_maps(new):
    for base in ('.claude', '.github'):
        p = base + '/skills/bio-annotation/reference/tool-map.md'
        s = R.rd(p)
        anchor = re.search(r'\| `seqmatchall` \|[^\n]*\n', s)
        rows = ''.join('| `%s` | X | %s | `%s` |\n' % (t[0], t[5].replace('EMBOSS 6.6.0 ', 'EMBOSS ').replace('|', '/'), t[3].split('.')[-2] + '.' + t[3].split('.')[-1]) for t in new if '| `%s` |' % t[0] not in s)
        if rows:
            s = s.replace(anchor.group(0), anchor.group(0) + rows)
            R.wr(p, s)
    contract_test(new)


if __name__ == '__main__':
    R.register(TOOLS, tool_maps)
