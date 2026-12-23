#!/usr/bin/env python3
"""Records NEON and AltiVec results of parasail 2.6.2 (B09 R15-15), which no x86 library exports, by running installed aarch64 / ppc64le builds under qemu-user.

Oracles (binary packages only; nothing downloaded is compiled):
  * NEON: lib/libparasail.so of the Bioconda package parasail-2.6.2-h0aa3852_1 (linux-aarch64), unpacked into NEON_ROOT/lib (the Ubuntu arm64 package is built without NEON: its functions return NULL);
  * AltiVec: libparasail.so.8 and libz of the Ubuntu ppc64el packages libparasail8t64 2.6.2+dfsg-1ubuntu2 and zlib1g, unpacked (dpkg-deb -x) into ALTIVEC_ROOT.
Tools: qemu-user-static, gcc-aarch64-linux-gnu, gcc-powerpc64le-linux-gnu. The driver parasail_driver.c (this repository) is compiled with the cross compilers.

The NEON build needs an aarch64 libz: NEON_LIBZ names the directories that hold it (default NEON_ROOT/lib).

  NEON_ROOT=... [NEON_LIBZ=dir:dir] ALTIVEC_ROOT=... python3 scripts/alignment/generate_parasail_cross_oracle.py
writes tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/parasail_cross_oracle.jsonl.gz.
"""
import gzip
import json
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, os.pardir, os.pardir))
TARGET = os.path.join(ROOT, 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Alignment', 'parasail_cross_oracle.jsonl.gz')
POISON = -1431655766  # MALLOC_PERTURB_=85 fills fresh heap blocks with 0xAA: cells parasail never wrote
BASES = ['nw', 'sw', 'sg', 'sg_qb', 'sg_qe', 'sg_db', 'sg_de', 'sg_qx', 'sg_dx', 'sg_qb_db', 'sg_qb_de', 'sg_qe_db', 'sg_qe_de']
KINDS = ['', '_table', '_rowcol', '_trace', '_stats', '_stats_table', '_stats_rowcol']


def rand_pair(rng, alpha, maxlen):
    n = rng.randint(1, maxlen)
    a = ''.join(rng.choice(alpha) for _ in range(n))
    if rng.random() < 0.3:
        return a, ''.join(rng.choice(alpha) for _ in range(rng.randint(1, maxlen)))
    b = list(a)
    for _ in range(rng.randint(0, max(1, n // 4))):
        i, op = rng.randrange(len(b) + 1), rng.random()
        if op < 0.4 and i < len(b):
            b[i] = rng.choice(alpha)
        elif op < 0.7:
            b[i:i] = [rng.choice(alpha) for _ in range(rng.randint(1, 5))]
        elif len(b) > 1:
            del b[i:i + rng.randint(1, 5)]
    return a, ''.join(b) or rng.choice(alpha)


def cases(rng, isa):
    out = []
    for base in BASES:
        for kind in KINDS:
            for family in ['striped', 'scan', 'diag']:
                for width in rng.sample(['8', '16', '32', '64', 'sat'], 2):
                    if rng.random() < 0.4:
                        matrix, alpha, match, mismatch = 'blosum62', 'ARNDCQEGHILKMFPSTWYV', 0, 0
                    else:
                        matrix, alpha, match, mismatch = 'm:ACGT', 'ACGT', rng.choice([1, 2, 5, 40]), -rng.choice([0, 1, 3, 20])
                    a, b = rand_pair(rng, alpha, rng.choice([12, 30, 60]))
                    gap_open = rng.randint(0, 14)
                    out.append(('%s%s_%s_%s_%s' % (base, kind, family, isa, width), matrix, match, mismatch, gap_open, rng.randint(0, gap_open), a, b))
    return out


def run(compiler, emulator, sysroot, library, path, rows):
    work = tempfile.mkdtemp(prefix='parasail-driver-')
    driver = os.path.join(work, 'driver')
    subprocess.run([compiler, '-O1', '-o', driver, os.path.join(HERE, 'parasail_driver.c'), '-ldl'], check=True)
    text = ''.join('%s %s %d %d %d %d %s %s\n' % r for r in rows)
    p = subprocess.run([emulator, '-L', sysroot, '-E', 'LD_LIBRARY_PATH=' + path, '-E', 'MALLOC_PERTURB_=85', driver, library], input=text, capture_output=True, text=True, check=True)
    lines = p.stdout.splitlines()
    assert len(lines) == len(rows), (len(lines), len(rows), p.stderr[-2000:])
    return lines


def record(row, line):
    name, matrix, match, mismatch, gap_open, gap, a, b = row
    spec = {'name': matrix} if matrix == 'blosum62' else {'alphabet': matrix[2:], 'match': match, 'mismatch': mismatch}
    case = {'fn': name, 's1': a, 's2': b, 'open': gap_open, 'gap': gap, 'matrix': spec}
    assert line != 'NULL', name
    fields = dict(f.split('=', 1) for f in line.split(' '))
    saturated = fields['sat'] == '1'
    expected = {}
    for key, value in fields.items():
        if key == 'sat':
            expected[key] = saturated
        elif key in ('score', 'eq', 'er', 'm', 's', 'l', 'bq', 'br'):
            expected[key] = int(value)
        elif key in ('table', 'lt', 'row', 'col', 'lr', 'lc'):
            values = [int(x) for x in value.split(',') if x]
            if saturated and key in ('table', 'lt'):
                values = [0 if x == POISON else x for x in values]
            elif saturated:
                continue  # a saturated striped run leaves parts of the last row and column unwritten
            expected[key] = values
        elif key == 'tb':
            q, c, r = value.split('/')
            expected[key] = [q, c.replace('_', ' '), r]
        else:
            expected[key] = None if value == 'NULL' else value
    return {'case': case, 'expected': expected}


def main():
    neon, altivec = os.environ.get('NEON_ROOT'), os.environ.get('ALTIVEC_ROOT')
    if not neon or not altivec:
        sys.exit(__doc__)
    records = []
    rows = cases(random.Random(1601), 'neon_128')
    lines = run('aarch64-linux-gnu-gcc', 'qemu-aarch64-static', '/usr/aarch64-linux-gnu', os.path.join(neon, 'lib', 'libparasail.so'),
                ':'.join([os.path.join(neon, 'lib'), os.environ.get('NEON_LIBZ', os.path.join(neon, 'lib'))]), rows)
    records += [record(r, line) for r, line in zip(rows, lines)]
    rows = cases(random.Random(1602), 'altivec_128')
    directories = [os.path.join(altivec, 'usr', 'lib', 'powerpc64le-linux-gnu'), os.path.join(altivec, 'lib', 'powerpc64le-linux-gnu')]
    lines = run('powerpc64le-linux-gnu-gcc', 'qemu-ppc64le-static', '/usr/powerpc64le-linux-gnu', os.path.join(directories[0], 'libparasail.so.8'), ':'.join(directories), rows)
    records += [record(r, line) for r, line in zip(rows, lines)]
    with open(TARGET, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as f:
        for r in records:
            f.write((json.dumps(r, separators=(',', ':')) + '\n').encode())
    print(len(records), 'records', os.path.getsize(TARGET), 'bytes')


if __name__ == '__main__':
    main()
