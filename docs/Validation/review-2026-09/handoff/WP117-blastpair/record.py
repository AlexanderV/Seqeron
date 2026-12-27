#!/usr/bin/env python3
"""Records the cases of the group "blast" of scripts/alignment/generate_mafft_wp117_oracle.py with the real blastall / formatdb (SEQERON_BLAST_REAL) and fasta34 of the image, into <out>/blast_real.jsonl.gz.
Every case is run twice; a case whose two runs differ is left out."""
import gzip, json, os, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import generate_mafft_wp117_oracle as G  # noqa: E402

CASES = 260


def main():
    out = sys.argv[1]
    for name in ('blastall', 'formatdb'):
        if not os.access(os.path.join(os.environ['SEQERON_BLAST_REAL'], 'bin', name), os.X_OK):
            sys.exit('pre-flight: %s is missing' % name)
    with tempfile.TemporaryDirectory() as td:
        path = G.blast_path(os.path.join(td, 'blast'))
        if not path:
            sys.exit('pre-flight: fasta34 is missing')
        first = [r for r in (G.blast_case(path, k) for k in range(6)) if r]
        if not any(r['rc'] == 0 and r['blast'] for r in first):
            sys.exit('pre-flight: none of the first six cases runs blastall and ends with status 0:\n' + json.dumps([r['err'][-600:] for r in first]))
        with ThreadPoolExecutor(int(os.environ.get('WP117_JOBS', '4'))) as ex:
            rows = [r for r in ex.map(lambda k: G.blast_case(path, k), range(CASES)) if r]
    for r in rows:
        r['group'] = 'blastreal'
    with gzip.GzipFile(os.path.join(out, 'blast_real.jsonl.gz'), 'wb', mtime=0) as f:
        for r in rows:
            f.write((json.dumps(r, sort_keys=True) + '\n').encode('utf-8'))
    print('written', len(rows), 'of', CASES, 'cases; exit statuses', sorted({r['rc'] for r in rows}))


if __name__ == '__main__':
    main()
