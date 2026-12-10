#!/usr/bin/env python3
"""ALIGN-MULTI-001 (B09 WP110b, F424): turns the archive returned by the user's run of docs/Validation/review-2026-09/handoff/A2-14f-clustalw-upgma-tree
(`returned/A2-14f-clustalw-upgma-tree-out.zip`, the -O0 build of the unmodified Debian clustalw 2.1+lgpl-7 source) into
tests/Seqeron/Seqeron.Genomics.ClustalW.Tests/TestData/Alignment/clustalw_upgma_align_oracle.jsonl.gz: the ALIGNMENT commands with `-CLUSTERING=UPGMA` (-ALIGN, -NEWTREE, -QUICKTREE, -ITERATION, gapped input,
-PROFILE, -SEQUENCES; 7 groups x 300 sets, every set run twice with identical results; the clock of -STATS and the temporary tree names of -ITERATION=TREE are masked as in clustalw_align_run_oracle).

The archive is untrusted data: only the member `out/clustalw_upgma_align_oracle.jsonl.gz` is read (never extracted, size capped, every row validated: the keys, the types, 300 sets per group, the argument
`-CLUSTERING=UPGMA`); the logs are only read as text (never executed) to print the facts the documents quote. Run it as `python3 -I scripts/alignment/build_clustalw_upgma_align_oracle.py ARCHIVE OUTFILE`
from a NEW EMPTY directory. With `--check` the committed OUTFILE is compared with the member instead of being written.
Usage: python3 -I build_clustalw_upgma_align_oracle.py [--check] returned/A2-14f-clustalw-upgma-tree-out.zip OUTFILE.jsonl.gz
"""
import collections, gzip, io, json, sys, zipfile

MEMBER = 'out/clustalw_upgma_align_oracle.jsonl.gz'
GROUPS = ['upgmaalign', 'upgmanewtree', 'upgmaquick', 'upgmaiteration', 'upgmagaps', 'upgmaprofile', 'upgmasequences']
CAP = 64 << 20
KEYS = {'id': str, 'group': str, 'mode': str, 'args': list, 'files': dict, 'stdout': str, 'stderr': str, 'rc': int, 'out': dict}


def text(z, name):
    return z.read(name).decode('utf-8', 'replace') if name in z.namelist() and z.getinfo(name).file_size < (1 << 20) else ''


def main():
    argv = [a for a in sys.argv[1:] if a != '--check']
    check = '--check' in sys.argv[1:]
    archive, outfile = argv[0], argv[1]
    with zipfile.ZipFile(archive) as z:
        print('members:', len(z.namelist()))
        info = z.getinfo(MEMBER)
        if info.file_size > CAP:
            raise SystemExit('member too large')
        raw = z.read(MEMBER)
        probe, nondet, summary, pre = text(z, 'out/probe.txt'), text(z, 'out/nondeterministic.txt'), text(z, 'out/SUMMARY.txt'), text(z, 'out/preflight.txt')
    rows, groups = [], collections.Counter()
    for line in gzip.GzipFile(fileobj=io.BytesIO(raw)).read().decode('ascii').splitlines():
        row = json.loads(line)
        for k, t in KEYS.items():
            if not isinstance(row.get(k), t):
                raise SystemExit(f'bad row {row.get("id")}: {k}')
        if row['group'] not in GROUPS or sum(a.upper() == '-CLUSTERING=UPGMA' for a in row['args']) != 1:
            raise SystemExit(f'bad row {row["id"]}: group or -CLUSTERING=UPGMA')
        rows.append(row)
        groups[row['group']] += 1
    print('rows per group:', dict(groups))
    if any(groups[g] != 300 for g in GROUPS) or len(groups) != len(GROUPS):
        raise SystemExit('not 7 groups x 300 deterministic sets: see out/nondeterministic.txt of the archive')
    status = collections.Counter(r['rc'] for r in rows)
    print('exit statuses:', dict(sorted(status.items())))
    died = [r['id'] for r in rows if r['rc'] < 0 or r['rc'] in (134, 139)]
    print('rows of a program that died from a signal:', len(died), died[:5])
    probe_status = collections.Counter(l.split('\t')[2].strip() for l in probe.splitlines() if l.count('\t') == 2)
    print('-O2 probe:', dict(probe_status), '| nondeterministic.txt empty:', nondet.strip() == '', '|', summary.strip(), '| preflight ok:', 'ok: True' in pre)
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
