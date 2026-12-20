#!/usr/bin/env python3
"""Lossless gzip of the embedded oracle corpora (R10-WP4, A22-8).

usage:  python3 -I gzip_corpora.py [--keep] [--manifest OUT.tsv] DIR...

Every `*.jsonl` below each DIR becomes `*.jsonl.gz` (level 9, mtime 0, no stored file name -> byte-reproducible),
after verifying that the decompressed bytes hash to the same sha256 as the source; the source is then removed
unless --keep. `--manifest` writes `sha256<TAB>relative path` of the decompressed bytes, which `--check MANIFEST DIR`
re-verifies later against the committed `.jsonl.gz` (or a still-plain `.jsonl`).

Python oracles keep writing plain `.jsonl` (their usage lines are unchanged); run this script over
tests/Seqeron/Seqeron.Genomics.Tests/TestData afterwards and delete the plain file. The C# tests read both forms
through Helpers/OracleData.cs, so a freshly generated plain `.jsonl` is picked up even before it is gzipped
(do not leave both forms of one corpus in the tree: the csproj embeds `*.jsonl.gz` only).
"""
import gzip, hashlib, io, os, sys


def sha(b):
    return hashlib.sha256(b).hexdigest()


def read_corpus(path):
    """Decompressed bytes of `path` (.jsonl or .jsonl.gz)."""
    with open(path, 'rb') as f:
        data = f.read()
    return gzip.decompress(data) if path.endswith('.gz') else data


def walk(dirs, ext):
    for d in dirs:
        for root, _, files in os.walk(d):
            for n in sorted(files):
                if n.endswith(ext):
                    yield os.path.join(root, n)


def main(argv):
    keep = '--keep' in argv
    manifest = argv[argv.index('--manifest') + 1] if '--manifest' in argv else None
    if '--check' in argv:
        mf = argv[argv.index('--check') + 1]
        dirs = [a for a in argv[1:] if a not in ('--check', mf)]
        want = dict(l.rstrip('\n').split('\t')[::-1] for l in open(mf))
        bad = 0
        for d in dirs:
            for p in list(walk([d], '.jsonl')) + list(walk([d], '.jsonl.gz')):
                key = os.path.relpath(p, d)
                key = key[:-3] if key.endswith('.gz') else key
                if key in want and want[key] != sha(read_corpus(p)):
                    print('MISMATCH', p); bad += 1
        print('checked', len(want), 'bad', bad)
        return 1 if bad else 0
    args = [a for a in argv[1:] if not a.startswith('--') and a != manifest]
    rows = []
    for d in args:
        for p in walk([d], '.jsonl'):
            raw = open(p, 'rb').read()
            buf = io.BytesIO()
            with gzip.GzipFile(filename='', mode='wb', fileobj=buf, compresslevel=9, mtime=0) as g:
                g.write(raw)
            comp = buf.getvalue()
            if sha(gzip.decompress(comp)) != sha(raw):
                raise SystemExit('round-trip failed for ' + p)
            rows.append((sha(raw), os.path.relpath(p, d)))
            with open(p + '.gz', 'wb') as f:
                f.write(comp)
            if not keep:
                os.remove(p)
    if manifest:
        with open(manifest, 'w') as f:
            for h, r in sorted(rows, key=lambda x: x[1]):
                f.write('%s\t%s\n' % (h, r))
    print('gzipped', len(rows), 'corpora')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
