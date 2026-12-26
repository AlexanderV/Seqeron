#!/usr/bin/env python3
"""B09 WP110: registers the tool emma in the hand-kept registries (as the WP104 commit a4bc529d did for matcher_program): MCP_STATUS.md, docs/mcp/README.md, traceability.md,
gen-catalog.py EXPECTED_COUNTS / EXPECTED_TOTAL, the three server READMEs, the root README, the skill texts that name the total, the bio-alignment / bio-annotation tool maps.
Idempotent: a tool already in MCP_STATUS.md is skipped.  Usage (repository root): python3 scripts/docs/register_wp110_tools.py ; python3 scripts/skills/gen-catalog.py ; python3 scripts/skills/sync-github-skills.py"""
import re, sys

# name, server dir, server name, method id, source (Algorithms/...), short description
TOOLS = [
    ('emma', 'multiplealignment', 'MultipleAlignment', 'Seqeron.Genomics.Emboss.ProgressiveAlignment.EmbossProgressiveAlignmentPrograms.Emma', 'Seqeron.Genomics.Emboss.ProgressiveAlignment/EmbossProgressiveAlignmentPrograms.Emma.cs', 'EMBOSS 6.6.0 emma: the progressive multiple alignment of ClustalW 2.1 through the EMBOSS interface (alignment, dendrogram, the transcript of ClustalW).'),
]
EXTRA = [t for t in sys.argv[1:]]  # reserved


def rd(p): return open(p, encoding='utf-8').read()
def wr(p, s): open(p, 'w', encoding='utf-8').write(s)


status = rd('docs/mcp/MCP_STATUS.md')
new = [t for t in TOOLS if '| `%s` |' % t[0] not in status]
if not new:
    print('nothing to register'); sys.exit(0)
cat = rd('scripts/skills/gen-catalog.py')
total_old = int(re.search(r'EXPECTED_TOTAL = (\d+)', cat).group(1))
total_new = total_old + len(new)
by_server = {}
for t in new:
    by_server.setdefault(t[1], []).append(t)

# gen-catalog.py
for d, ts in by_server.items():
    m = re.search(r'"%s": (\d+),' % d, cat)
    cat = cat.replace(m.group(0), '"%s": %d,' % (d, int(m.group(1)) + len(ts)))
cat = cat.replace('EXPECTED_TOTAL = %d' % total_old, 'EXPECTED_TOTAL = %d' % total_new)
wr('scripts/skills/gen-catalog.py', cat)

# MCP_STATUS.md
status = status.replace('%d MCP tools across 22 servers' % total_old, '%d MCP tools across 22 servers' % total_new)
for lbl in ('Gold-standard binding', 'Schema+Binding tests', 'Docs (.md + .mcp.json)'):
    status = status.replace('| %s | %d | %d |' % (lbl, total_old, total_old), '| %s | %d | %d |' % (lbl, total_new, total_new))
for d, ts in by_server.items():
    srv = ts[0][2]
    m = re.search(r'\| %s \| Seqeron\.Mcp\.%s \| (\d+) \|' % (srv, srv), status)
    old = int(m.group(1)); n = old + len(ts)
    status = re.sub(r'\| %s \| Seqeron\.Mcp\.%s \| %d \| %d/%d \| %d/%d \| %d/%d \|' % ((srv, srv) + (old,) * 7), '| %s | Seqeron.Mcp.%s | %d | %d/%d | %d/%d | %d/%d |' % (srv, srv, n, n, n, n, n, n, n), status)
    hdr = re.search(r'### %s \(Seqeron\.Mcp\.%s\) — %d tools\n\n\| # \| tool \| B \| T \| D \|\n\|---:\|---\|:--:\|:--:\|:--:\|\n((?:\| \d+ \| `[^`]+` \|[^\n]*\n)+)' % (srv, srv, old), status)
    names = re.findall(r'\| \d+ \| `([^`]+)` \|', hdr.group(1))
    names = sorted(names + [t[0] for t in ts])
    rows = ''.join('| %d | `%s` | ☑ | ☑ | ☑ |\n' % (i + 1, nm) for i, nm in enumerate(names))
    status = status.replace(hdr.group(0), '### %s (Seqeron.Mcp.%s) — %d tools\n\n| # | tool | B | T | D |\n|---:|---|:--:|:--:|:--:|\n%s' % (srv, srv, n, rows))
wr('docs/mcp/MCP_STATUS.md', status)

# docs/mcp/README.md
r = rd('docs/mcp/README.md')
r = r.replace('%d tool' % total_old, '%d tool' % total_new).replace('**%d tools across' % total_old, '**%d tools across' % total_new).replace('the %d tools ship' % total_old, 'the %d tools ship' % total_new)
r = r.replace('Every one of the %d tools' % total_old, 'Every one of the %d tools' % total_new).replace('keep the %d tool' % total_old, 'keep the %d tool' % total_new)
for d, ts in by_server.items():
    srv = ts[0][2]
    m = re.search(r'(\| \[`Seqeron\.Mcp\.%s`\][^\n]*\| )(\d+) \|\n' % srv, r)
    r = r.replace(m.group(0), m.group(1) + str(int(m.group(2)) + len(ts)) + ' |\n')
wr('docs/mcp/README.md', r)

# traceability.md
tr = rd('docs/mcp/traceability.md')
rows = ''.join('| %s | %s | %s | %s | 0/0 | – | – | Build-Ready |\n' % (t[0], 'Alignment', t[3], t[4]) for t in new)
anchor = re.search(r'\| clustalw_command \|[^\n]*\n', tr)
tr = tr.replace(anchor.group(0), anchor.group(0) + rows)
wr('docs/mcp/traceability.md', tr)

# server READMEs
for d, ts in by_server.items():
    srv = ts[0][2]
    p = 'src/Seqeron/Mcp/Seqeron.Mcp.%s/README.md' % srv
    s = rd(p)
    m = re.search(r'Exposes \*\*(\d+) tools\*\*', s)
    s = s.replace(m.group(0), 'Exposes **%d tools**' % (int(m.group(1)) + len(ts)))
    lines = s.split('\n')
    idx = [i for i, l in enumerate(lines) if re.match(r'\| `[a-z0-9_]+` \|', l)]
    for t in ts:
        row = '| `%s` | %s |' % (t[0], t[5])
        names = [re.match(r'\| `([^`]+)`', lines[i]).group(1) for i in idx]
        pos = next((idx[k] for k, nm in enumerate(names) if nm > t[0]), idx[-1] + 1)
        lines.insert(pos, row)
        idx = [i for i, l in enumerate(lines) if re.match(r'\| `[a-z0-9_]+` \|', l)]
    wr(p, '\n'.join(lines))

# totals in the texts that name them
for p in ['README.md', '.claude/skills/README.md', '.claude/skills/seqeron-discovery/SKILL.md', '.claude/skills/seqeron-setup/SKILL.md', '.claude/skills/seqeron-dev/reference/api-conventions.md', '.claude/skills/marketplace.json', '.github/copilot-instructions.md']:
    s = rd(p)
    s = re.sub(r'(?<![\d.])%d(?= (?:MCP )?tool|%%20tools|(?: strict)| schemas|\)|\s+tools| MCP tool| tool)' % total_old, str(total_new), s)
    s = s.replace('among %d ' % total_old, 'among %d ' % total_new).replace('all %d ' % total_old, 'all %d ' % total_new).replace('= %d tools' % total_old, '= %d tools' % total_new)
    wr(p, s)
# tool map
tm = rd('.claude/skills/bio-alignment/reference/tool-map.md')
m = re.search(r'# bio-alignment tool map \((\d+) tools\)', tm)
tm = tm.replace(m.group(0), '# bio-alignment tool map (%d tools)' % (int(m.group(1)) + len(new)))
m = re.search(r'\*\*Alignment\*\* \((\d+)\)', tm)
tm = tm.replace(m.group(0), '**Alignment** (%d)' % (int(m.group(1)) + len(new)))
mp = re.search(r'\| \[`clustalw_command`\][^\n]*\n', tm)
add = ''.join('| [`%s`](../../../../docs/mcp/tools/%s/%s.md) | `%s` | %s |\n' % (t[0], t[1], t[0], '.'.join(t[3].split('.')[-2:]), t[5]) for t in new)
tm = tm.replace(mp.group(0), mp.group(0) + add)
wr('.claude/skills/bio-alignment/reference/tool-map.md', tm)
print('registered', [t[0] for t in new], total_old, '->', total_new)
