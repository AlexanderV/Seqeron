#!/usr/bin/env python3
"""Regenerates (or checks) the MCP tool documents of B09's tools from the code's tool metadata (audit A5-5, B09 F170).

SOURCE OF TRUTH: the `[McpServerTool(Name)]` + `[Description]` attributes of `src/Seqeron/Mcp/**/Tools/*.cs`, read by REFLECTION (scripts/docs/McpToolDump: tool name, description, every parameter with its
type, default value and `[Description]`), never by text matching.

SERVER (B09 WP113d, F627): in EVERY folder of docs/mcp/tools (not only those of the tools above, and with no dump needed) the server that a document names - the `| **Server** | X |` row of the .md and `serverName` of the
.mcp.json - is the server of the folder (the assembly src/Seqeron/Mcp/Seqeron.Mcp.<X> or src/SuffixTree/Mcp/SuffixTree.Mcp.<X>); a document without the row and a folder without a server are differences too.

WRITES (only what the code defines; everything else in the documents - output schema, examples, errors, worked example - is hand text and stays):
  docs/mcp/tools/<server>/<tool>.mcp.json : `description`, `inputSchema.properties` (names, order, type, `default`, `description`; `items` of a new array parameter), `inputSchema.required`
  docs/mcp/tools/<server>/<tool>.md       : the tool description (under the title and under "## Description") and the rows of the "## Input Schema" table (a row of a parameter the code no longer
                                            has is removed, a new one is added, the description cell is the code's text + "(default: X)")

SCOPE: every tool of the Alignment server and the Analysis-server tools whose document names a B09 class in `methodId` (SequenceAligner, GenomicAnalyzer, MultipleAlignment*, MotifFinder consambig ...);
`--all-owned` is the default, `--server NAME` / `--tool NAME` narrow it.

  python3 scripts/docs/sync_mcp_tool_docs.py            regenerate
  python3 scripts/docs/sync_mcp_tool_docs.py --check    exit 1 and list every difference (CI / the contract test of Seqeron.Mcp.*.Tests does the same over reflection)
  python3 scripts/docs/sync_mcp_tool_docs.py --dump f   use a metadata dump written earlier (skips the dotnet run)
Needs the MCP projects built (`dotnet build src/Seqeron/Mcp/Seqeron.Mcp.Alignment src/Seqeron/Mcp/Seqeron.Mcp.Analysis src/Seqeron/Mcp/Seqeron.Mcp.MultipleAlignment src/Seqeron/Mcp/Seqeron.Mcp.Emboss -c Debug`); python3 stdlib only.
"""
import argparse
import glob
import json
import os
import re
import subprocess
import sys
import tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir))
TOOLS = os.path.join(ROOT, 'docs', 'mcp', 'tools')
# the server assemblies: <directory>/<prefix><Name>; the server is named <Name>
ASSEMBLIES = ((os.path.join(ROOT, 'src', 'Seqeron', 'Mcp'), 'Seqeron.Mcp.'), (os.path.join(ROOT, 'src', 'SuffixTree', 'Mcp'), 'SuffixTree.Mcp.'))
# the rows that name the server: the Server row of the .md header table, "serverName" of the .mcp.json (both replaced in place: the layout of the document is kept)
MD_SERVER = re.compile(r'^(\|[ \t]*\*\*Server\*\*[ \t]*\|[ \t]*)([^|\r\n]*?)([ \t]*\|)', re.M)
JSON_SERVER = re.compile(r'("serverName"[ \t]*:[ \t]*")([^"]*)(")')
DUMPER = os.path.join(ROOT, 'scripts', 'docs', 'McpToolDump')
B09_CLASSES = ('EmbossReportPrograms.', 'SequenceAligner.', 'GenomicAnalyzer.', 'MultipleAlignment', 'AnchorBasedAligner.', 'DotMatcher.', 'Minimap2Chaining.', 'NucmerClusters.', 'Ksw2Aligner.', 'AlignmentFormats.', 'MashCommands.', 'MashTaxScreen.', 'MotifFinder.GenerateEmbossAmbiguousConsensus', 'Mummer', 'PromerProgram.', 'EmbossEst2genomePrograms.', 'EmbossFeaturePrograms.', 'EmbossSeqretPrograms.', 'EmbossMaskfeatPrograms.', 'EmbossDescseqPrograms.', 'EmbossUnionProgram.', 'EmbossEntretProgram.', 'EmbossExtractfeatProgram.', 'EmbossCoderetProgram.', 'EmbossShowfeatProgram.', 'EmbossFeatreportProgram.', 'EmbossTwofeatProgram.', 'EmbossProgramRunner.', 'SummaryInfo', 'ConservationScores', 'CodonAligner.', 'MultipleSeqAlignment')


# lowercase docs directory -> assembly suffix (Seqeron.Mcp.<Name>); the copyleft servers (B09 WP79) are listed here too
SERVER_NAMES = {'alignment': 'Alignment', 'analysis': 'Analysis', 'multiplealignment': 'MultipleAlignment', 'alignmentconsensus': 'AlignmentConsensus', 'last': 'Last', 'embossfeaturetools': 'EmbossFeatureTools', 'embossmotifs': 'EmbossMotifs', 'embossopenreadingframes': 'EmbossOpenReadingFrames', 'embosspairwisealignment': 'EmbossPairwiseAlignment', 'embossrepeats': 'EmbossRepeats', 'overrepresentedwords': 'OverrepresentedWords', 'oligothermodynamics': 'OligoThermodynamics', 'embosssequenceformats': 'EmbossSequenceFormats'}
# servers whose every tool is owned by B09 (the Analysis server is shared with other batches)
OWNED_SERVERS = ('alignment', 'multiplealignment', 'alignmentconsensus', 'last', 'embossfeaturetools', 'embossmotifs', 'embossopenreadingframes', 'embosspairwisealignment', 'embossrepeats', 'embosssequenceformats', 'overrepresentedwords')
# the servers read without --server: every owned server plus the shared Analysis server (a server of OWNED_SERVERS missing here would never be checked: R15-9c)
DEFAULT_SERVERS = ('alignment', 'analysis') + tuple(s for s in OWNED_SERVERS if s != 'alignment')


def run_dump(servers):
    bins = ':'.join(os.path.join(ROOT, 'src', 'Seqeron', 'Mcp', 'Seqeron.Mcp.' + s, 'bin', 'Debug', 'net10.0') for s in servers)
    out = tempfile.mkdtemp(prefix='mcp-tool-dump-')
    subprocess.run(['dotnet', 'build', DUMPER, '-c', 'Release', '-o', out, '-v', 'q', '-nologo'], check=True, stdout=subprocess.DEVNULL)
    r = subprocess.run(['dotnet', os.path.join(out, 'McpToolDump.dll'), bins] + ['Seqeron.Mcp.' + s for s in servers], check=True, capture_output=True, text=True, encoding='utf-8')
    if r.stderr.strip():
        sys.stderr.write(r.stderr)  # "cannot load Seqeron.Mcp.X: ..." must never be swallowed (R15-9c: a server that was not built printed "0 stale")
    return json.loads(r.stdout)


def dump_problems(tools, servers, tools_dir=TOOLS, owned=OWNED_SERVERS):
    """Coverage of the dump itself (R15-9c): a selected server without a single tool in the dump (assembly not built / not loadable) and a document of an owned server whose tool the code no longer has
    are differences, so that "0 stale" can only be printed when every selected server really was read."""
    problems = []
    names = {}
    for t in tools:
        names.setdefault(t['server'].lower(), set()).add(t['name'])
    for s in servers:
        if not names.get(s):
            problems.append('server %s: no tool in the dump (build src/Seqeron/Mcp/Seqeron.Mcp.%s in Debug; "cannot load" is printed above)' % (s, SERVER_NAMES.get(s, s)))
            continue
        if s not in owned:
            continue
        d = os.path.join(tools_dir, s)
        for f in sorted(glob.glob(os.path.join(d, '*.mcp.json'))):
            n = os.path.basename(f)[:-len('.mcp.json')]
            if n not in names[s]:
                problems.append('document %s/%s.mcp.json: the code has no tool of this name' % (s, n))
    return problems


def server_folders(assemblies=ASSEMBLIES):
    """lower-case document folder -> name of the server, from the server assemblies"""
    return {d[len(prefix):].lower(): d[len(prefix):] for root, prefix in assemblies for d in os.listdir(root) if d.startswith(prefix) and os.path.isdir(os.path.join(root, d))}


def server_drift(check, tools_dir=TOOLS, names=None, servers=None, only=None):
    """The documents whose server is not that of their folder: a list of (path relative to tools_dir, difference). Without `check` the server of the folder is written into them.
    `servers` / `only`: the folders / tool names to look at (default: all). What cannot be repaired (no server of the folder, no row) is listed in both modes, with a leading '!'."""
    names = server_folders() if names is None else names
    drift = []
    for folder in sorted(os.listdir(tools_dir)):
        d = os.path.join(tools_dir, folder)
        if not os.path.isdir(d) or (servers and folder not in servers):
            continue
        name = names.get(folder)
        if name is None:
            drift.append((folder, '!no server assembly has this folder'))
            continue
        for suffix, pattern, what in (('.md', MD_SERVER, 'Server row'), ('.mcp.json', JSON_SERVER, 'serverName')):
            for path in sorted(glob.glob(os.path.join(d, '*' + suffix))):
                if only and os.path.basename(path)[:-len(suffix)] not in only:
                    continue
                with open(path, encoding='utf-8', newline='') as f:
                    text = f.read()
                found = pattern.search(text)
                if not found:
                    drift.append((folder + '/' + os.path.basename(path), '!no %s' % what))
                elif found.group(2) != name:
                    drift.append((folder + '/' + os.path.basename(path), '%s is "%s", the folder is of the server %s' % (what, found.group(2), name)))
                    if not check:
                        with open(path, 'w', encoding='utf-8', newline='') as f:
                            f.write(text[:found.start(2)] + name + text[found.end(2):])
    return drift


def style_of(raw, data):
    for indent in (2, 1, 4):
        for ascii_ in (False, True):
            for nl in ('\n', ''):
                if json.dumps(data, indent=indent, ensure_ascii=ascii_) + nl == raw:
                    return indent, ascii_, nl
    return 2, False, '\n'


def same(a, b):
    if isinstance(a, bool) or isinstance(b, bool):
        return isinstance(a, bool) and isinstance(b, bool) and a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return float(a) == float(b)
    return a == b


def md_type(json_type, items):
    return 'array<%s>' % items if json_type == 'array' and items else json_type


def update_json(doc, tool):
    """Returns the list of differences and mutates doc in place."""
    diffs = []
    if tool['description'] is not None and doc.get('description') != tool['description']:
        diffs.append('description')
        doc['description'] = tool['description']
    schema = doc.setdefault('inputSchema', {'type': 'object', 'properties': {}})
    props = schema.setdefault('properties', {})
    new_props = {}
    required = []
    for p in tool['parameters']:
        name = p['name']
        existing = props.get(name)
        if existing is None:
            diffs.append('missing parameter ' + name)
            node = {'type': p['json']}
            if p.get('items'):
                node['items'] = {'type': p['items']}
            node['description'] = p['description'] or ''
            if 'default' in p:
                node['default'] = p['default']
            new_props[name] = node
        else:
            node = existing
            if node.get('type') != p['json']:
                diffs.append('type of ' + name)
                node['type'] = p['json']
            if p['description'] is not None and node.get('description') != p['description']:
                diffs.append('description of ' + name)
                node['description'] = p['description']
            if 'default' in p:
                if 'default' not in node or not same(node['default'], p['default']):
                    diffs.append('default of ' + name)
                    node['default'] = p['default']
            elif 'default' in node:
                diffs.append('default of ' + name + ' (the code has none)')
                del node['default']
            new_props[name] = node
        if p['required']:
            required.append(name)
    for name in props:
        if name not in new_props:
            diffs.append('extra parameter ' + name)
    if list(props.keys()) != list(new_props.keys()) and not any(d.startswith(('missing', 'extra')) for d in diffs):
        diffs.append('parameter order')
    schema['properties'] = new_props
    if required or 'required' in schema:
        if schema.get('required') != required:
            diffs.append('required')
        if required:
            schema['required'] = required
        else:
            schema.pop('required', None)
    return diffs


def md_rows(doc, tool, old_rows):
    rows = []
    props = doc['inputSchema']['properties']
    by_name = {p['name']: p for p in tool['parameters']}
    for name, node in props.items():
        p = by_name[name]
        old = old_rows.get(name)
        type_cell = old[0] if old else md_type(node.get('type', 'string'), (node.get('items') or {}).get('type'))
        desc = node.get('description', '')
        if 'default' in node and '(default' not in desc:
            dv = node['default']
            desc += ' (default: %s)' % ('true' if dv is True else 'false' if dv is False else dv)
        rows.append('| `%s` | %s | %s | %s |' % (name, type_cell, 'Yes' if p['required'] else 'No', desc.replace('|', '\\|')))
    return rows


def generated_from(old_json_description, md_text):
    """True when the md paragraph is (a prefix / extension of) the tool description of the old JSON: text that the generator owns; a hand-written paragraph is left alone."""
    o = (old_json_description or '').strip()
    t = md_text.strip()
    return bool(o) and bool(t) and (t == o or o.startswith(t) or t.startswith(o))


def update_md(path, doc, tool, old_json_description):
    text = open(path, encoding='utf-8', newline='').read()
    orig = text
    desc = tool['description']
    # 1. the paragraph under the title and 2. "## Description": replaced when they are the old tool description (stale), a hand-written summary stays
    m = re.match(r'(# [^\n]*\n\n)(.*?)(\n\n## )', text, re.S)
    if m and desc is not None and generated_from(old_json_description, m.group(2)):
        text = text[:m.start(2)] + desc + text[m.end(2):]
    m = re.search(r'(## Description\n\n)(.*?)(\n\n## )', text, re.S)
    if m and desc is not None and generated_from(old_json_description, m.group(2)):
        text = text[:m.start(2)] + desc + text[m.end(2):]
    # 3. the Input Schema table
    m = re.search(r'(## Input Schema\n\n)(.*?)(\n\n## |\n*$)', text, re.S)
    if m:
        table = m.group(2).split('\n')
        old_rows = {}
        for line in table[2:]:
            cells = [c.strip() for c in re.split(r'(?<!\\)\|', line.strip().strip('|'))]
            if len(cells) >= 4:
                old_rows[cells[0].strip('`')] = (cells[1], cells[2], cells[3])
        if tool['parameters'] or old_rows:
            new = table[:2] if len(table) >= 2 and table[0].startswith('| Parameter') else ['| Parameter | Type | Required | Description |', '|-----------|------|----------|-------------|']
            new = new + md_rows(doc, tool, old_rows)
            text = text[:m.start(2)] + '\n'.join(new) + text[m.end(2):]
    elif tool['parameters']:
        raise ValueError('%s: the .md has no "## Input Schema" table for %d parameter(s)' % (os.path.basename(path), len(tool['parameters'])))
    return orig, text


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--check', action='store_true')
    ap.add_argument('--dump', help='metadata dump (JSON) written earlier')
    ap.add_argument('--server', action='append', help='alignment | analysis | multiplealignment | alignmentconsensus | the six emboss* servers (default: all)')
    ap.add_argument('--tool', action='append')
    ap.add_argument('--all-owned', action='store_true', help='(default) every Alignment tool + the Analysis tools of the B09 classes')
    ap.add_argument('--all', action='store_true', help='every tool of the selected servers, whatever its owner')
    a = ap.parse_args()
    # the server rows first: the documents that are rewritten below are read after them
    drift = server_drift(a.check, servers=a.server, only=a.tool)
    for path, difference in drift:
        print('%s %s: %s' % ('STALE' if a.check or difference.startswith('!') else 'updated', path, difference.lstrip('!')))
    wrong = [p for p, difference in drift if a.check or difference.startswith('!')]
    servers = a.server or list(DEFAULT_SERVERS)
    tools = json.load(open(a.dump, encoding='utf-8')) if a.dump else run_dump([SERVER_NAMES[s] for s in servers])
    changed, stale = 0, []
    problems = dump_problems(tools, servers) if not a.tool else []
    for tool in sorted(tools, key=lambda t: (t['server'], t['name'])):
        server = tool['server'].lower()
        if server not in servers or (a.tool and tool['name'] not in a.tool):
            continue
        jpath = os.path.join(TOOLS, server, tool['name'] + '.mcp.json')
        mpath = os.path.join(TOOLS, server, tool['name'] + '.md')
        if not os.path.exists(jpath):
            stale.append((tool['name'], ['no document ' + os.path.relpath(jpath, ROOT)]))
            continue
        raw = open(jpath, encoding='utf-8', newline='').read()
        doc = json.loads(raw)
        if server not in OWNED_SERVERS and not a.all and not str(doc.get('methodId', '')).startswith(B09_CLASSES):
            continue
        style = style_of(raw, doc)
        old_description = doc.get('description')
        diffs = update_json(doc, tool)
        md_old = md_new = None
        if os.path.exists(mpath):
            try:
                md_old, md_new = update_md(mpath, doc, tool, old_description)
                if md_old != md_new:
                    diffs.append('md')
            except ValueError as e:
                diffs.append(str(e))
        else:
            diffs.append('no document ' + os.path.relpath(mpath, ROOT))
        if diffs:
            stale.append((tool['name'], diffs))
            if not a.check:
                indent, ascii_, nl = style
                with open(jpath, 'w', encoding='utf-8', newline='') as f:
                    f.write(json.dumps(doc, indent=indent, ensure_ascii=ascii_) + nl)
                if md_old is not None and md_old != md_new:
                    with open(mpath, 'w', encoding='utf-8', newline='') as f:
                        f.write(md_new)
                changed += 1
    for name, diffs in stale:
        print('%s %s: %s' % ('STALE' if a.check else 'updated', name, ', '.join(diffs)))
    for p in problems:
        print('PROBLEM ' + p)
    if problems:
        stale = stale + [(p, []) for p in problems]
        if not a.check:
            print('%d problem(s) of the dump: nothing is claimed about the documents of those servers' % len(problems))
            return 1
    if a.check:
        print('%d stale tool document(s) (%d tools of %d servers read)' % (len(stale), len(tools), len({t['server'] for t in tools})))
        if wrong:
            print('%d document(s) name a wrong server or none' % len(wrong))
        return 1 if stale or wrong else 0
    print('%d tool document(s) regenerated' % changed)
    return 1 if wrong else 0


if __name__ == '__main__':
    sys.exit(main())
