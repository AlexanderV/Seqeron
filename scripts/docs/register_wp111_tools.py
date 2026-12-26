#!/usr/bin/env python3
"""B09 WP111 (F439 - F440): registers the tools prophecy profit prophet prettyplot (Seqeron.Mcp.EmbossPairwiseAlignment) in the hand-kept registries with the register() of register_wp109_tools.py
(MCP_STATUS.md, docs/mcp/README.md, traceability.md, gen-catalog.py counts, the server README, the root README, the skill texts that name the total, the bio-alignment tool map).
Idempotent.  Usage (repository root): python3 scripts/docs/register_wp111_tools.py ; python3 scripts/skills/gen-catalog.py ; python3 scripts/skills/sync-github-skills.py"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import register_wp109_tools as R  # noqa: E402

RUN = 'Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.%s'
SRC = 'Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.%s.cs'
TOOLS = [
    ('prophecy', 'embosspairwisealignment', 'EmbossPairwiseAlignment', RUN % 'Prophecy', SRC % 'Profiles', 'EMBOSS 6.6.0 prophecy: the profile (Frequency, Gribskov or Henikoff) of a multiple alignment, as the file profit and prophet read.'),
    ('profit', 'embosspairwisealignment', 'EmbossPairwiseAlignment', RUN % 'Profit', SRC % 'Profiles', 'EMBOSS 6.6.0 profit: scans sequences with a profile made by prophecy and reports the best scoring window of every sequence.'),
    ('prettyplot', 'embosspairwisealignment', 'EmbossPairwiseAlignment', RUN % 'Prettyplot', SRC % 'Prettyplot', 'EMBOSS 6.6.0 prettyplot: a multiple alignment drawn with boxes, colours and a consensus (the data of the drawing, one file per page).'),
    ('prophet', 'embosspairwisealignment', 'EmbossPairwiseAlignment', RUN % 'Prophet', SRC % 'Profiles', 'EMBOSS 6.6.0 prophet: aligns sequences to a Gribskov or Henikoff profile made by prophecy.'),
]

def contract_test(new):
    """the tool names the registration contract test of the server expects (tests/Seqeron/Seqeron.Mcp.EmbossPairwiseAlignment.Tests/Contracts/ToolRegistrationContractTests.cs)"""
    p = 'tests/Seqeron/Seqeron.Mcp.EmbossPairwiseAlignment.Tests/Contracts/ToolRegistrationContractTests.cs'
    s = R.rd(p)
    import re
    names = sorted(set(re.findall(r'^        "([a-z_0-9]+)",$', s, re.M)) | {t[0] for t in TOOLS})
    body = ''.join('        "%s",\n' % n for n in names)
    s = re.sub(r'(ExpectedToolNames \{ get; \} =\n    \{\n)(?:        "[a-z_0-9]+",\n)+', lambda m: m.group(1) + body, s)
    R.wr(p, s)


def tool_maps(new):
    R.tool_maps_wp109(new)
    contract_test(new)


if __name__ == '__main__':
    R.register(TOOLS, tool_maps)
