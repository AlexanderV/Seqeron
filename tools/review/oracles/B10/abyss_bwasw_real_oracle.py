#!/usr/bin/env python3
"""Real-binary oracle for `abyss-pe aligner=bwasw` (apt `abyss` 2.3.7, `bwa` 0.7.17) where the alignments matter: unchaste reads discarded from the read files
shift the interleaving of `abyss-tofastq -i`, so both mates of pairs survive the wrapper's name filter.

Usage: abyss_bwasw_real_oracle.py OUT.jsonl [seed] [candidates]
Rows have the format of abyss_r29a_real_oracle.jsonl (kind "pe"). The smallest rows are kept: 6 successful and 2 failing runs."""
import gzip, json, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import abyss_r29a_real_oracle as base  # noqa: E402

plain_case = base.pe_case


def shifted_case(mode, ci, seed):
    params, p1, p2, se = plain_case(mode, ci, seed)
    rng = random.Random(seed * 7919 + ci)
    fq = rng.random() < .5
    drop = [0.0, 0.0] if ci % 8 == 7 else [rng.choice([0, .03, .1]), rng.choice([0, 0, .03])]
    files = []
    for j, rs in enumerate((p1, p2)):
        out = []
        for i, (name, seq, _) in enumerate(rs):
            unchaste = rng.random() < drop[j] or (j == 0 and i == 1 and ci % 8 != 7)
            qual = ''.join(chr(33 + rng.choice([2, 10, 20, 30, 40, 40, 40, 40])) for _ in seq) if fq else None
            out.append(['%s %d:%s:0:ACG' % (name.split(' ')[0], j + 1, 'Y' if unchaste else 'N'), seq, qual])
        files.append(out)
    return params, files[0], files[1], se


def main():
    out, seed, n = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 9100, int(sys.argv[3]) if len(sys.argv) > 3 else 32
    base.pe_case = shifted_case
    env = dict(os.environ)
    cand = [base.pe_row('bwasw', ci, seed, env) for ci in range(n)]
    size = lambda r: len(gzip.compress(json.dumps(r).encode(), 9, mtime=0))
    ok = sorted((r for r in cand if r['exit'] == 0), key=size)
    failed = sorted((r for r in cand if r['exit'] != 0), key=size)
    print('successful', len(ok), 'failed', len(failed), file=sys.stderr)
    keep = (len(ok), len(failed)) if os.environ.get('KEEP_ALL') else (6, 2)
    with open(out, 'w') as f:
        for r in sorted(ok[:keep[0]] + failed[:keep[1]], key=lambda r: r['case']):
            f.write(json.dumps(r) + '\n')


if __name__ == '__main__':
    main()
