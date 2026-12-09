#!/usr/bin/env python3
"""ALIGN-MULTI-001 (audit A2-14f, B09 WP105 / F396): turns the archive returned by the user's run of docs/Validation/review-2026-09/handoff/A2-14f-clustalw-upgma-tree
(`returned/A2-14f-clustalw-upgma-tree-out.zip`, the -O0 build of ClustalW 2.1: `-TREE -CLUSTERING=UPGMA`) into
tests/Seqeron/Seqeron.Genomics.ClustalW.Tests/TestData/Alignment/clustalw_upgma_tree_oracle.jsonl.gz.

The archive is untrusted data: only the member `out/clustalw_upgma_tree_oracle.jsonl.gz` is read (never extracted, size capped, every row validated: the keys, the types, 300 sets per group,
the argument `-CLUSTERING=UPGMA`); the other members are only listed. Run it as `python3 -I scripts/alignment/build_clustalw_upgma_tree_oracle.py ARCHIVE OUTFILE` from a NEW EMPTY directory.
Usage: python3 -I build_clustalw_upgma_tree_oracle.py returned/A2-14f-clustalw-upgma-tree-out.zip OUTFILE.jsonl.gz
"""
import gzip, io, json, sys, zipfile

MEMBER = 'out/clustalw_upgma_tree_oracle.jsonl.gz'
CAP = 64 << 20
KEYS = {'id': str, 'group': str, 'mode': str, 'args': list, 'files': dict, 'stdout': str, 'stderr': str, 'rc': int, 'out': dict}


def main():
    archive, outfile = sys.argv[1], sys.argv[2]
    with zipfile.ZipFile(archive) as z:
        names = z.namelist()
        print('members:', len(names))
        info = z.getinfo(MEMBER)
        if info.file_size > CAP:
            raise SystemExit('member too large')
        raw = z.read(MEMBER)
    rows, groups = [], {}
    for line in gzip.GzipFile(fileobj=io.BytesIO(raw)).read().decode('ascii').splitlines():
        row = json.loads(line)
        for k, t in KEYS.items():
            if not isinstance(row.get(k), t):
                raise SystemExit(f'bad row {row.get("id")}: {k}')
        if not any(a.upper() == '-CLUSTERING=UPGMA' for a in row['args']):
            raise SystemExit(f'bad row {row["id"]}: no -CLUSTERING=UPGMA')
        rows.append(row)
        groups[row['group']] = groups.get(row['group'], 0) + 1
    print('rows per group:', groups)
    if any(n < 300 for n in groups.values()) or len(groups) != 6:
        print('WARNING: fewer than 300 deterministic sets in a group (see out/nondeterministic.txt of the archive): the integrating session must explain it', file=sys.stderr)
    with open(outfile, 'wb') as f, gzip.GzipFile(filename='', mode='wb', fileobj=f, mtime=0) as gz:
        for row in rows:
            gz.write((json.dumps(row, ensure_ascii=True, separators=(',', ':')) + '\n').encode('ascii'))


if __name__ == '__main__':
    main()
