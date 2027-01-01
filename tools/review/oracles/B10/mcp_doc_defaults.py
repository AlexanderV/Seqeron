#!/usr/bin/env python3
"""Checks every default stated in docs/mcp/tools/{alignment,chromosome}/*.{md,mcp.json} against the
input schema the built MCP server publishes (tools/list = the C# signature defaults).

Usage: mcp_doc_defaults.py <repo root> <Alignment server dll> <Chromosome server dll> [--list-prose]
Exit code 1 when a stated default disagrees. --list-prose also prints every "default" phrase about a
parameter whose schema default is null (resolved inside the code; review by hand)."""
import json, os, re, subprocess, sys


def tools_of(dll):
    p = subprocess.Popen(['dotnet', dll], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    def send(msg):
        p.stdin.write(json.dumps(msg) + '\n'); p.stdin.flush()
    def recv(i):
        while True:
            r = json.loads(p.stdout.readline())
            if r.get('id') == i:
                return r
    send({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2024-11-05", "capabilities": {}, "clientInfo": {"name": "doc-check", "version": "1"}}})
    recv(1)
    send({"jsonrpc": "2.0", "method": "notifications/initialized"})
    tools, cursor, i = [], None, 2
    while True:
        send({"jsonrpc": "2.0", "id": i, "method": "tools/list", "params": {"cursor": cursor} if cursor else {}})
        res = recv(i)['result']
        tools += res['tools']; cursor = res.get('nextCursor'); i += 1
        if not cursor:
            break
    p.stdin.close(); p.wait()
    return {t['name']: t for t in tools}


VALUE = r'`?"?\'?(true|false|null|-?\d+(?:\.\d+)?(?:e-?\d+)?(?:-\d+)?[KMG]?)(?![\w.]*\d)f?"?\'?`?'
# a default of something else: "BLAST+ default 10", "former default 200"
FOREIGN = re.compile(r'(?:former|old|previous|BLAST\+|SPAdes|velvetg|cutadapt|tool)\s+$', re.I)
# "(default: X)", "(default X", "default X", "Default X", "default is X", "default = X", "defaults to X", "by default X"
AFTER = re.compile(r'[Dd]efaults?(?:\s+(?:to|is|value|of))?\s*[:=]?\s*' + VALUE)


def same(stated, actual):
    s = stated.lower()
    if isinstance(actual, bool) or actual is None:
        return s == ('null' if actual is None else str(actual).lower())
    try:
        return abs(float(s) - float(actual)) <= 1e-7 * max(1.0, abs(float(actual)))
    except (ValueError, TypeError):
        return s == str(actual).lower()


def plain(text):
    return re.sub(r'(?<=\d),(?=\d{3}\b)', '', text)


def statements(text, names):
    """(param, stated value) pairs of a free text: "`p` (default X)", "p default X", "p = X by default"."""
    for name in names:
        n = r'(?<![\w.-])`?' + re.escape(name) + r'`?(?![\w])'
        for m in re.finditer(r'(?<!with )(?<!with `)' + n + r'\s*(?:\(|\[|,)?\s*(?:[Dd]efault(?:s to| is)?\s*[:=]?\s*)' + VALUE, text):
            yield name, m.group(1), m.group(0)
        for m in re.finditer(n + r'\s*[=:]\s*' + VALUE + r'\s*(?:\(the\s+default\)|\(default\)|by default|is the default)', text):
            yield name, m.group(1), m.group(0)


def main():
    root, dlls = sys.argv[1], {'alignment': sys.argv[2], 'chromosome': sys.argv[3]}
    list_prose = '--list-prose' in sys.argv
    bad, checked, prose = [], 0, []
    for server, dll in dlls.items():
        for name, tool in sorted(tools_of(dll).items()):
            base = os.path.join(root, 'docs/mcp/tools', server, name)
            if not os.path.exists(base + '.md') or not os.path.exists(base + '.mcp.json'):
                bad.append(f'{server}/{name}: missing .md or .mcp.json'); continue
            md, doc = open(base + '.md').read(), json.load(open(base + '.mcp.json'))
            props = tool['inputSchema'].get('properties', {})
            required = set(tool['inputSchema'].get('required', []))
            docprops = doc.get('inputSchema', {}).get('properties', {})
            for p in sorted(set(props) ^ set(docprops)):
                bad.append(f'{server}/{name}.mcp.json: parameter {p} only in {"server" if p in props else "doc"}')
            # a GitHub table splits a row at every unescaped pipe, also inside a code span
            columns = None
            for number, line in enumerate(md.splitlines(), 1):
                cells = len(re.findall(r'(?<!\\)\|', line))
                if not line.startswith('|'):
                    columns = None
                elif columns is None:
                    columns = cells
                elif cells != columns:
                    bad.append(f'{server}/{name}.md:{number}: table row has {cells - 1} cells, header {columns - 1} (unescaped pipe)')
            rows = {}
            for line in md.splitlines():
                m = re.match(r'\|((?:\s*`\w+`\s*[,/]?)+)\|((?:\\\||[^|])*)\|\s*([^|]*)\|(.*)', line)
                if m and m.group(3).strip() in ('Yes', 'No'):
                    for n in re.findall(r'\w+', m.group(1)):
                        rows[n] = (m.group(3).strip(), m.group(4), re.findall(r'\w+', m.group(1)))
            for p, schema in props.items():
                has = 'default' in schema
                actual = schema.get('default')
                if p not in rows:
                    bad.append(f'{server}/{name}.md: parameter {p} has no input-table row')
                else:
                    req, text, _ = rows[p]
                    if (req == 'Yes') != (p in required):
                        bad.append(f'{server}/{name}.md: {p} Required={req}, server {"requires" if p in required else "does not require"} it')
                docschema = docprops.get(p, {})
                if 'default' in docschema:
                    checked += 1
                    if not has or docschema['default'] != actual:
                        bad.append(f'{server}/{name}.mcp.json: {p} "default": {docschema["default"]!r}, code {actual!r}')
                for src, text in (('md row', rows.get(p, ('', '', []))[1]), ('mcp.json param', docschema.get('description', '')), ('server param', schema.get('description', ''))):
                    # a phrase naming another parameter belongs to that parameter
                    text = plain(text)
                    for m in AFTER.finditer(text):
                        if FOREIGN.search(text[max(0, m.start() - 12):m.start()]):
                            continue
                        before = text[max(0, m.start() - 40):m.start()]
                        if any(re.search(r'(?<![\w.-])' + re.escape(o) + r'`?\s*[\(=,]?\s*$', before) for o in props if o != p):
                            continue
                        if re.match(r'\s+threads', text[m.end():]):
                            continue
                        stated = m.group(1)
                        group = rows.get(p, ('', '', []))[2]
                        values = re.match(r'((?:\s*,\s*-?\d+(?:\.\d+)?)+)', text[m.end():])
                        if src == 'md row' and len(group) > 1 and values:
                            stated = ([stated] + re.findall(r'-?\d+(?:\.\d+)?', values.group(1)))[group.index(p)]
                        if has and actual is not None:
                            checked += 1
                            if not same(stated, actual):
                                bad.append(f'{server}/{name} {src}: {p} stated {stated}, code {actual!r} :: {text[max(0, m.start()-60):m.end()+30].strip()}')
                        elif actual is None and p not in required:
                            prose.append(f'{server}/{name} {src}: {p} (schema default null) states {m.group(1)} :: {text[max(0, m.start()-60):m.end()+60].strip()}')
            for src, text in (('md', md), ('mcp.json description', doc.get('description', '')), ('server description', tool.get('description', ''))):
                for p, stated, phrase in statements(plain(text), [p for p in props if 'default' in props[p] and props[p]['default'] is not None]):
                    checked += 1
                    if not same(stated, props[p]['default']):
                        bad.append(f'{server}/{name} {src}: {p} stated {stated}, code {props[p]["default"]!r} :: {phrase}')
    print('\n'.join(sorted(set(bad))))
    if list_prose:
        print('--- statements about null-default parameters (review by hand)')
        print('\n'.join(sorted(set(prose))))
    print(f'checked {checked} stated defaults; {len(set(bad))} disagreements')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
