#!/usr/bin/env python3
"""`velveth -noHash` against the frozen read-format corpus (B10, WP r32d): the Sequences file is byte-equal to the one of the hashing run and no Roadmaps file is written.

usage: python3 -I velvet_nohash_real_oracle.py CORPUS.jsonl.gz   (velvet_read_formats_real_oracle.jsonl.gz; needs apt velvet 1.2.10 on PATH; nothing is written outside a temporary directory)
"""
import base64, gzip, json, os, subprocess, sys, tempfile

FMT = dict(fasta='-fasta', fastq='-fastq', raw='-raw', rawgz='-raw.gz', auto='-fmtAuto', fmtAuto='-fmtAuto')
CAT = ['-short', '-shortPaired', '-short2', '-shortPaired2', '-long', '-longPaired', '-reference']


def main():
    n = bad = skipped = 0
    for line in gzip.open(sys.argv[1], 'rt'):
        row = json.loads(line)
        if row['exit'] != 0 or row['seqs'] is None:
            skipped += 1
            continue
        with tempfile.TemporaryDirectory() as w:
            args = ['velveth', 'o', '21']
            for i, f in enumerate(row['files']):
                fmt = f['fmt'].lstrip('-')
                flag = FMT.get(fmt, '-' + fmt)
                names = []
                for side in ('content', 'mate'):
                    if f.get(side) is None:
                        continue
                    name = f'f{i}_{side}'
                    open(f'{w}/{name}', 'wb').write(base64.b64decode(f[side]))
                    names.append(name)
                args += [flag, CAT[f['cat']]] + (['-separate'] if len(names) == 2 else []) + names
            p = subprocess.run(args + ['-noHash'], cwd=w, capture_output=True)
            n += 1
            if p.returncode != 0 or os.path.exists(f'{w}/o/Roadmaps') or open(f'{w}/o/Sequences').read() != row['seqs']:
                bad += 1
                print('differs', row['name'], p.returncode, args, file=sys.stderr)
    print(f'{n} rows, {bad} differ, {skipped} refused rows skipped')


main()
