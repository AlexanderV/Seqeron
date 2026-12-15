#!/usr/bin/env python3
"""Maintainer tool of the hand-off package (work package 1b.9f): collects the VERIFIED containers of a data directory (e8-verify exit code 0, the container hashed) into reference_hashes.tsv, the table that
the checker compares the owner's containers with. The builder's output depends on the input and on PSI only, not on the machine, the thread count or Resume, so a container that the owner builds from the
same text must be byte-identical to the one that was built and verified on the reference machine: that is the cross-architecture check of the arm64 run (x86-64 reference, arm64 result).
usage: s1b_refs.py <data directory> [--source TEXT] [--table reference_hashes.tsv]      (rows with the same kind / n / psi are replaced)
       s1b_refs.py <data directory> --stage s2 [--table reference_hashes_s2.tsv] [--source TEXT] [--tag-filter TAG] [--fresh true]      (work package S2.16)
  The S2 table is written by this tool and never by hand, from the runs of a data directory that are VERIFIED (the container hashed, the sections hashed with exit code 0, e8-verify exit code 0, and the Structure level, the S1 oracle's
  queries and the engine step each either not run or exit code 0). For every run (kind, n, profile full / core) the rows are: container (SHA-256 and bytes), input (SHA-256 of the text), section:NAME (SHA-256 and length of every section
  of the container, in the order of the section table), and, for a run whose libsais comparison ran (s2.sh libsais, maintainer) with equal SA and LCP, sa_libsais (SHA-256 of the libsais suffix array of n entries, which is SA[1..n] of the container).
  The file is deterministic: rows are sorted, no time, no path, no commit; a second independent run (--tag-filter b reads the runs whose tag is b, written with the tag of the first set) must write the same file byte for byte.
  --fresh true writes the table from these runs alone (the default merges: rows of the same key are replaced)."""
import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


# ---- S2.16 begin: the S2 table -----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
S2_HEAD = ['kind', 'n', 'profile', 'item', 'sha256', 'bytes', 'note']
S2_ITEM_ORDER = {'container': 0, 'input': 1, 'sa_libsais': 3}


def strip_profile_tag(tag):
    """the tag that s2.sh gives s1b.sh is `core` for a Core run, then the user's tag: `core-b` is the tag b of a Core run"""
    tag = tag or ''
    if tag == 'core':
        return 'core', ''
    if tag.startswith('core-'):
        return 'core', tag[len('core-'):]
    return 'full', tag


def read_first(path, default=''):
    try:
        with open(path) as fh:
            return fh.read().strip()
    except OSError:
        return default


def run_rows(run_dir, tag_filter):
    """the rows of one run, or None when the run is not verified or is not in the set that tag_filter names"""
    try:
        with open(os.path.join(run_dir, 'run.json')) as fh:
            meta = json.load(fh)
    except (OSError, ValueError):
        return None
    profile, tag = strip_profile_tag(meta.get('tag'))
    if meta.get('psi', True) is False:
        profile = 'core'
    if tag != (tag_filter or ''):
        return None
    sha_line = read_first(os.path.join(run_dir, 'container.sha256')).split()
    if len(sha_line) < 2 or read_first(os.path.join(run_dir, 'verify.rc')) != '0' or read_first(os.path.join(run_dir, 'sections.rc')) != '0':
        return None
    for step in ('structure', 'queries', 'engine'):
        rc = read_first(os.path.join(run_dir, step + '.rc'))
        if rc not in ('', '0'):
            return None
    sums = dict(line.split('=', 1) for line in read_first(os.path.join(run_dir, 'input.sums')).splitlines() if '=' in line)
    kind, n = str(meta.get('kind')), str(meta.get('n'))
    rows = [[kind, n, profile, 'container', sha_line[0], sha_line[1], ''], [kind, n, profile, 'input', sums.get('sha256', ''), n, '']]
    for line in read_first(os.path.join(run_dir, 'sections.tsv')).splitlines():
        f = line.split()
        if len(f) >= 5 and f[0] != 'header':
            rows.append([kind, n, profile, f'section:{f[1]}', f[4], f[3], ''])
    try:
        lib = read_first(os.path.join(run_dir, 'libsais.out'))
        if read_first(os.path.join(run_dir, 'libsais.rc')) == '0' and 'sa_hashes_equal 1' in lib and 'lcp_hashes_equal 1' in lib:
            m = re.search(r'^G2\.4 libsais_sa_sha256\s+(\w+)', lib, re.M)
            if m:
                rows.append([kind, n, profile, 'sa_libsais', m.group(1), str(int(n) * 4), ''])
    except OSError:
        pass
    return rows


def write_s2_table(table_path, runs_rows, source, fresh):
    keep = {}
    if not fresh and os.path.exists(table_path):
        with open(table_path) as fh:
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if len(f) == len(S2_HEAD) and f[0] not in ('kind',) and not line.startswith('#'):
                    keep.setdefault((f[0], f[1], f[2]), []).append(f)
    for rows in runs_rows:
        keep[(rows[0][0], rows[0][1], rows[0][2])] = rows

    def order(row):
        item = row[3]
        return (S2_ITEM_ORDER.get(item, 2), 0 if item.startswith('section:') else 1)
    lines = ['# reference_hashes_s2.tsv: written by s2.sh refs (s1b_refs.py --stage s2) from verified runs; never edited by hand. Deterministic: sorted, no time, no path.', f'# source: {source}', '\t'.join(S2_HEAD)]
    for key in sorted(keep, key=lambda k: (k[0], int(k[1]), k[2])):
        rows = keep[key]
        sections = [r for r in rows if r[3].startswith('section:')]
        head = sorted((r for r in rows if not r[3].startswith('section:')), key=lambda r: S2_ITEM_ORDER.get(r[3], 2))
        for r in head[:2] + sections + head[2:]:
            lines.append('\t'.join(r))
    with open(table_path, 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    return len(keep)


def main_s2(data, opt):
    table_path = opt.get('--table', os.path.join(HERE, 'reference_hashes_s2.tsv'))
    got = []
    for d in sorted(glob.glob(os.path.join(data, 'runs', '*'))):
        rows = run_rows(d, opt.get('--tag-filter', ''))
        if rows:
            got.append(rows)
    count = write_s2_table(table_path, got, opt.get('--source', 'the reference machine'), opt.get('--fresh', 'false') == 'true')
    print(f'{len(got)} verified run(s) written to {table_path} ({count} keys)')
    return 0 if got else 1
# ---- S2.16 end ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    data = argv[0]
    opt = dict(zip(argv[1::2], argv[2::2]))
    if opt.get('--stage') == 's2':
        return main_s2(data, opt)
    table_path = opt.get('--table', os.path.join(HERE, 'reference_hashes.tsv'))
    head = ['kind', 'n', 'psi', 'container_sha256', 'container_bytes', 'input_sha256', 'source']
    rows = {}
    if os.path.exists(table_path):
        with open(table_path) as fh:
            fh.readline()
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if len(f) == len(head):
                    rows[(f[0], f[1], f[2])] = f
    added = 0
    for d in sorted(glob.glob(os.path.join(data, 'runs', '*'))):
        try:
            meta = json.load(open(os.path.join(d, 'run.json')))
            sha, size = open(os.path.join(d, 'container.sha256')).read().split()[:2]
            vrc = int(open(os.path.join(d, 'verify.rc')).read().strip())
            sums = dict(line.split('=', 1) for line in open(os.path.join(d, 'input.sums')).read().splitlines() if '=' in line)
        except (OSError, ValueError, IndexError):
            continue
        if vrc != 0:
            continue
        key = (meta['kind'], str(meta['n']), 'psi' if meta.get('psi', True) else 'nopsi')
        row = [key[0], key[1], key[2], sha, size, sums.get('sha256', ''), opt.get('--source', 'the reference machine')]
        if key in rows and rows[key][3] != sha:
            print(f'WARNING: {key} had container {rows[key][3][:16]}..., this run has {sha[:16]}...: the builder changed, or the earlier row was wrong')
        rows[key] = row
        added += 1
    with open(table_path, 'w') as fh:
        fh.write('\t'.join(head) + '\n')
        for key in sorted(rows, key=lambda k: (k[0], int(k[1]), k[2])):
            fh.write('\t'.join(rows[key]) + '\n')
    print(f'{added} verified container(s) written to {table_path} ({len(rows)} rows)')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
