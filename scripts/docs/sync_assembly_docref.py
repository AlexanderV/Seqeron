#!/usr/bin/env python3
"""Keep the Alignment / Chromosome (B10 assembly) and Analysis (B14 protein motif) tool docs' `docRef` anchors on the declaration of the method they name.

Same rule as `sync_moltools_docref.py` (whose `declarations` / `best` / `camel` helpers it reuses): `docRef` of
`docs/mcp/tools/{alignment,chromosome,analysis}/<tool>.mcp.json` is `<Project>/<File>.cs#L<n>` with n the line of the
`public static` declaration of the method named by `methodId` (the overload whose parameter names overlap most with the
tool's input properties); the .md `Source:` / `Algorithm source:` / `[Class.Method](...)` links and the tool's
`docs/mcp/traceability.md` row carry the same anchor. Only tools whose methodId is a method of one of the classes listed in
`SERVERS` are handled (Alignment: `SequenceAssembler`, `SequenceAligner`, `ApproximateMatcher`; Chromosome: `GenomeAssemblyAnalyzer`;
Analysis: `ProteinMotifFinder`; Annotation: `EpigeneticsAnalyzer`).

  python3 scripts/docs/sync_assembly_docref.py          # report drift, exit 1 when there is any (same as --check)
  python3 scripts/docs/sync_assembly_docref.py --check  # explicit form of the line above
  python3 scripts/docs/sync_assembly_docref.py --fix    # rewrite json, md and traceability.md

After `--fix` run `python3 scripts/skills/gen-catalog.py` (the skills catalog reads the md link).
"""
import argparse
import glob
import importlib.util
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
spec = importlib.util.spec_from_file_location('sync_moltools_docref', os.path.join(HERE, 'sync_moltools_docref.py'))
mol = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mol)

ALGO = os.path.join(ROOT, 'src', 'Seqeron', 'Algorithms')
TRACE = os.path.join(ROOT, 'docs', 'mcp', 'traceability.md')
SERVERS = {  # server dir -> (project, classes whose methods are handled)
    'alignment': ('Seqeron.Genomics.Alignment', ('SequenceAssembler', 'SequenceAligner', 'ApproximateMatcher')),
    'chromosome': ('Seqeron.Genomics.Chromosome', ('GenomeAssemblyAnalyzer',)),
    'analysis': ('Seqeron.Genomics.Analysis', ('ProteinMotifFinder',)),
    'annotation': ('Seqeron.Genomics.Annotation', ('EpigeneticsAnalyzer',)),  # B15: EpigeneticsAnalyzer*.cs partials
}
ANCHOR = re.compile(r'^(?P<project>[\w.]+)/(?P<file>[\w.]+\.cs)(?:#L(?P<line>\d+))?$')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--fix', action='store_true')
    ap.add_argument('--check', action='store_true', help='report drift only (the default)')
    args = ap.parse_args()
    trace = open(TRACE, encoding='utf-8').read()
    drift = 0
    for server, (project, classes) in SERVERS.items():
        src = os.path.join(ALGO, project)
        for jpath in sorted(glob.glob(os.path.join(ROOT, 'docs', 'mcp', 'tools', server, '*.mcp.json'))):
            text = open(jpath, encoding='utf-8').read()
            doc = json.loads(text)
            cls = next((c for c in classes if doc['methodId'].startswith(c + '.')), None)
            if cls is None:
                continue
            tool = doc['toolName']
            method = re.split(r'[\s/(+,]', doc['methodId'].split('.')[-1])[0]  # first method of 'A / B' ids
            m = ANCHOR.match(doc['docRef'])
            if not m:
                print(f'UNPARSABLE {tool}: {doc["docRef"]}')
                drift += 1
                continue
            file, old = m['file'], int(m['line'] or 0)
            stem = file.split('.')[0]
            params = {mol.camel(p) for p in doc.get('inputSchema', {}).get('properties', {})}
            cands = [file] + sorted(os.path.basename(p) for p in glob.glob(os.path.join(src, stem + '*.cs'))
                                    if os.path.basename(p) != file)
            target = None
            for cand in cands:
                decls = mol.declarations(os.path.join(src, cand), method)
                if decls:
                    keep = cand == file and old in [d[0] for d in decls]
                    target = (cand, old if keep else mol.best(decls, params, old))
                    break
            if target is None:  # instance method of a nested type (e.g. ChromHmmModel.ReorderStates)
                for cand in cands:
                    lines = open(os.path.join(src, cand), encoding='utf-8').read().split('\n')
                    hits = [i + 1 for i, line in enumerate(lines)
                            if re.match(r'\s*public [^=]*\b' + re.escape(method) + r'\(', line)]
                    if hits:
                        target = (cand, old if cand == file and old in hits else hits[0])
                        break
            if target is None:
                print(f'NOT FOUND {tool}: {method} in {file}')
                drift += 1
                continue
            new_file, new = target
            want = f'{new_file}#L{new}'
            mpath = jpath[:-len('.mcp.json')] + '.md'
            md = open(mpath, encoding='utf-8').read()

            def relink(line):
                if not re.search(r'Source:|Algorithm source:|\[' + cls + r'\.' + re.escape(method) + r'\]', line):
                    return line
                line = re.sub(re.escape(file) + r'(#L\d+)?', want, line)
                return line

            md2 = '\n'.join(relink(l) for l in md.split('\n'))
            row = re.compile(r'(?m)^(\| ' + re.escape(tool) + r' \| ' + server.capitalize() + r' \|.*?\| )([\w./]*?)([\w.]+\.cs)#L\d+( \|)')
            trace2 = row.sub(lambda t: f'{t[1]}{t[2]}{new_file}#L{new}{t[4]}', trace, count=1)
            new_ref = f'{project}/{want}'
            json2 = text.replace(f'"docRef": "{doc["docRef"]}"', f'"docRef": "{new_ref}"', 1)
            if json2 == text and md2 == md and trace2 == trace:
                continue
            drift += 1
            print(f'{tool}: {doc["docRef"]} -> {new_ref}')
            if args.fix:
                open(jpath, 'w', encoding='utf-8', newline='').write(json2)
                open(mpath, 'w', encoding='utf-8', newline='').write(md2)
                trace = trace2
    if args.fix:
        open(TRACE, 'w', encoding='utf-8', newline='').write(trace)
    print(f'{drift} anchor(s) {"rewritten" if args.fix else "drifted"}')
    return 1 if drift and not args.fix else 0


if __name__ == '__main__':
    sys.exit(main())
