#!/usr/bin/env python3
"""B09 WP110c (F425 - F429): registers the tools palindrome einverted dottup dotpath polydot (Seqeron.Mcp.EmbossRepeats) in the hand-kept registries with the register() of register_wp109_tools.py
(MCP_STATUS.md, docs/mcp/README.md, traceability.md, gen-catalog.py counts, the server README, the root README, the skill texts that name the total) and in the bio-annotation tool map.
Idempotent.  Usage (repository root): python3 scripts/docs/register_wp110c_tools.py ; python3 scripts/skills/gen-catalog.py ; python3 scripts/skills/sync-github-skills.py"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import register_wp109_tools as R  # noqa: E402

RUN = 'Seqeron.Genomics.Emboss.Repeats.EmbossRepeatProgramRunner.Run("%s")'
SRC = 'Seqeron.Genomics.Emboss.Repeats/EmbossRepeatCommandPrograms.%s.cs'
TOOLS = [
    ('palindrome', 'embossrepeats', 'EmbossRepeats', RUN % 'palindrome', SRC % 'Palindrome', 'EMBOSS 6.6.0 palindrome: inverted repeats (stems with a gap, mismatches allowed) of nucleotide sequences, listed with the arms and the pairing bars.'),
    ('einverted', 'embossrepeats', 'EmbossRepeats', RUN % 'einverted', SRC % 'Einverted', 'EMBOSS 6.6.0 einverted: inverted repeats found by a dynamic-programming score along the diagonal of the sequence and its reverse complement.'),
    ('dottup', 'embossrepeats', 'EmbossRepeats', RUN % 'dottup', SRC % 'Dottup', 'EMBOSS 6.6.0 dottup: the word-match dot plot of two sequences, as the data file of -graph data.'),
    ('dotpath', 'embossrepeats', 'EmbossRepeats', RUN % 'dotpath', SRC % 'Dotpath', 'EMBOSS 6.6.0 dotpath: the non-overlapping word-match dot plot of two sequences, as the data file of -graph data.'),
    ('polydot', 'embossrepeats', 'EmbossRepeats', RUN % 'polydot', SRC % 'Polydot', 'EMBOSS 6.6.0 polydot: the all-against-all dot plots of a sequence set in one picture, as the data file of -graph data.'),
]


def tool_maps(new):
    import re
    for base in ('.claude', '.github'):
        p = base + '/skills/bio-annotation/reference/tool-map.md'
        s = R.rd(p)
        anchor = re.search(r'\| `seqmatchall` \|[^\n]*\n', s)
        rows = ''.join('| `%s` | X | %s | `EmbossRepeatProgramRunner.Run("%s")` |\n' % (t[0], t[5].replace('EMBOSS 6.6.0 ', 'EMBOSS ').replace('|', '/'), t[0]) for t in new if '| `%s` |' % t[0] not in s)
        if rows:
            s = s.replace(anchor.group(0), anchor.group(0) + rows)
            R.wr(p, s)


if __name__ == '__main__':
    R.register(TOOLS, tool_maps)
