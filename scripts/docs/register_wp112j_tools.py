#!/usr/bin/env python3
"""B09 WP112j (F456): registers the tools seqretsetall sizeseq splitsource (Seqeron.Mcp.EmbossSequenceFormats) in the hand-kept registries with the register() of register_wp109_tools.py
(MCP_STATUS.md, docs/mcp/README.md, traceability.md, gen-catalog.py counts, the server README, the root README, the skill texts that name the total) and in the bio-annotation tool map.
Idempotent.  Usage (repository root): python3 scripts/docs/register_wp112j_tools.py ; python3 scripts/skills/gen-catalog.py ; python3 scripts/skills/sync-github-skills.py"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import register_wp109_tools as R  # noqa: E402

RUN = 'Seqeron.Genomics.Emboss.SequenceFormats.EmbossSequencePrograms.%s'
SRC = 'Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.SetOutput.cs'
TOOLS = [
    ('seqretsetall', 'embosssequenceformats', 'EmbossSequenceFormats', RUN % 'Seqretsetall', SRC, 'EMBOSS 6.6.0 seqretsetall: every set of the input (the sets of an alignment file, or one set of all the sequences) written as a set to the sequence output, with the features of the sequences.'),
    ('sizeseq', 'embosssequenceformats', 'EmbossSequenceFormats', RUN % 'Sizeseq', SRC, 'EMBOSS 6.6.0 sizeseq: the sequences of a set sorted by their length without gaps, shortest first or (descending) longest first.'),
    ('splitsource', 'embosssequenceformats', 'EmbossSequenceFormats', RUN % 'Splitsource', SRC, 'EMBOSS 6.6.0 splitsource: a sequence of its own for every source feature of every sequence, with the tags organism, strain and clone in the description.'),
]


def contract_test(new):
    """the tool names the registration contract test of the server expects"""
    p = 'tests/Seqeron/Seqeron.Mcp.EmbossSequenceFormats.Tests/Contracts/ToolRegistrationContractTests.cs'
    s = R.rd(p)
    names = sorted(set(re.findall(r'^        "([a-z_0-9]+)",$', s, re.M)) | {t[0] for t in TOOLS})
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
