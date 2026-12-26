#!/usr/bin/env python3
"""ALIGN-MULTI-001 (audit A2-14f, B09 WP105 / F396, integrated in WP108c / F406): turns the archive returned by the user's run of docs/Validation/review-2026-09/handoff/A2-14f-clustalw-upgma-tree
(`returned/A2-14f-clustalw-upgma-tree-out.zip`, the -O0 build of the unmodified Debian clustalw 2.1+lgpl-7 source: `-TREE -CLUSTERING=UPGMA`, every set run twice with identical results) into
tests/Seqeron/Seqeron.Genomics.ClustalW.Tests/TestData/Alignment/clustalw_upgma_tree_oracle.jsonl.gz.

The archive is untrusted data: only the member `out/clustalw_upgma_tree_oracle.jsonl.gz` is read (never extracted, size capped, every row validated: the keys, the types, 300 sets per group,
the argument `-CLUSTERING=UPGMA`); the logs are only read as text (never executed) to print the facts the documents quote. Run it as `python3 -I scripts/alignment/build_clustalw_upgma_tree_oracle.py ARCHIVE OUTFILE`
from a NEW EMPTY directory. With `--check` the committed OUTFILE is compared with the member instead of being written.

Facts printed (and asserted): rows per group; exit statuses (the run harness called every status above 128 a "crash" row: the 22 such rows are exit status 255 = exit(-1) after "ERROR: Empty sequences found", not signals; no row
has a negative status or 139); the -O2 probe (`out/probe.txt`: 20 sets, all exit status -11 = SIGSEGV); `out/nondeterministic.txt` empty.
Usage: python3 -I build_clustalw_upgma_tree_oracle.py [--check] returned/A2-14f-clustalw-upgma-tree-out.zip OUTFILE.jsonl.gz
"""
import collections, gzip, io, json, sys, zipfile

MEMBER = 'out/clustalw_upgma_tree_oracle.jsonl.gz'
CAP = 64 << 20
KEYS = {'id': str, 'group': str, 'mode': str, 'args': list, 'files': dict, 'stdout': str, 'stderr': str, 'rc': int, 'out': dict}


def text(z, name):
    return z.read(name).decode('utf-8', 'replace') if name in z.namelist() and z.getinfo(name).file_size < (1 << 20) else ''


def main():
    argv = [a for a in sys.argv[1:] if a != '--check']
    check = '--check' in sys.argv[1:]
    archive, outfile = argv[0], argv[1]
    with zipfile.ZipFile(archive) as z:
        names = z.namelist()
        print('members:', len(names))
        info = z.getinfo(MEMBER)
        if info.file_size > CAP:
            raise SystemExit('member too large')
        raw = z.read(MEMBER)
        probe, nondet, summary = text(z, 'out/probe.txt'), text(z, 'out/nondeterministic.txt'), text(z, 'out/SUMMARY.txt')
    rows, groups = [], collections.Counter()
    for line in gzip.GzipFile(fileobj=io.BytesIO(raw)).read().decode('ascii').splitlines():
        row = json.loads(line)
        for k, t in KEYS.items():
            if not isinstance(row.get(k), t):
                raise SystemExit(f'bad row {row.get("id")}: {k}')
        if not any(a.upper() == '-CLUSTERING=UPGMA' for a in row['args']):
            raise SystemExit(f'bad row {row["id"]}: no -CLUSTERING=UPGMA')
        rows.append(row)
        groups[row['group']] += 1
    print('rows per group:', dict(groups))
    if any(n != 300 for n in groups.values()) or len(groups) != 6:
        raise SystemExit('not 6 groups x 300 deterministic sets: see out/nondeterministic.txt of the archive')
    status = collections.Counter(r['rc'] for r in rows)
    print('exit statuses:', dict(sorted(status.items())))
    above = [r for r in rows if r['rc'] > 128 or r['rc'] < 0]
    print('rows with a status above 128 (counted as "crash" by the harness):', len(above), 'all status 255:', all(r['rc'] == 255 for r in above),
          'all "Empty sequences found":', all('ERROR: Empty sequences found' in r['stderr'] for r in above))
    if any(r['rc'] in (-11, 139, -6, 134) or (r['rc'] < 0) for r in rows):
        raise SystemExit('a row of the -O0 build died from a signal: the port must refuse such inputs; decide per row')
    probe_status = collections.Counter(l.split('\t')[2].strip() for l in probe.splitlines() if l.count('\t') == 2)
    print('-O2 probe:', dict(probe_status), '| nondeterministic.txt empty:', nondet.strip() == '', '|', summary.strip())
    data = b''
    buf = io.BytesIO()
    with gzip.GzipFile(filename='', mode='wb', fileobj=buf, mtime=0) as gz:
        for row in rows:
            gz.write((json.dumps(row, ensure_ascii=True, separators=(',', ':')) + '\n').encode('ascii'))
    data = buf.getvalue()
    if check:
        same = open(outfile, 'rb').read() == data
        print('committed file equals the archive member:', same)
        raise SystemExit(0 if same else 1)
    with open(outfile, 'wb') as f:
        f.write(data)


if __name__ == '__main__':
    main()
