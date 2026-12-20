#!/usr/bin/env python3
"""R14c (F1190): recompute the expected values of the Python-transcription corpora of the Velvet Tour Bus after tourbus_explicit_oracle.Corrected took the real binary's behaviour at
`slowToFastMapping[-1]` (see velvet_polyA_loop_real_oracle.py). The cases (inputs) are kept as they are; only the `exp` member is recomputed, so the corpora differ in exactly the rows that reach a
slow marker with finish 0.

usage: python3 -I refresh_tourbus_header_corpora.py KIND IN.jsonl OUT.jsonl
  KIND = explicit   (tourbus_explicit_oracle.jsonl: tourbus_explicit_oracle.expected)
         readorder  (velvet_readorder_oracle.jsonl: velvet_numbering_oracle.expected)
         readstarts (velvet_readstarts_oracle.jsonl: velvet_numbering_oracle.expected + expected_reads)
         nodes      (velvet_nodes_oracle.jsonl: velvet_numbering_oracle.expected_nodes)
prints the number of rows whose `exp` changed."""
import json, sys

sys.path.insert(0, __file__.rsplit('/', 1)[0])
import tourbus_explicit_oracle as E  # noqa: E402
import velvet_numbering_oracle as N  # noqa: E402

E.UNGUARDED_READ = True   # the packaged binary's behaviour; the default corpora keep the published guarded text


def recompute(kind, c):
    if kind == 'explicit':
        return E.expected(c)
    if kind == 'readorder':
        return N.expected(c)
    if kind == 'readstarts':
        exp = N.expected(c)
        exp.update(N.expected_reads(c))
        return exp
    if kind == 'nodes':
        return N.expected_nodes(c)
    raise SystemExit('unknown kind ' + kind)


def main(kind, src, dst):
    changed = rows = 0
    with open(src) as fin, open(dst, 'w') as fout:
        for line in fin:
            if not line.strip():
                continue
            c = json.loads(line)
            old = c['exp']
            c['exp'] = recompute(kind, c)
            rows += 1
            if c['exp'] != old:
                changed += 1
            fout.write(json.dumps(c) + '\n')
    print(kind, rows, 'rows,', changed, 'changed', file=sys.stderr)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3])
