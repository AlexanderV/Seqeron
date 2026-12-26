#!/usr/bin/env python3
"""Records the oracle data of the SSW-emulation functions of parasail (B09 WP115b): parasail_ssw, parasail_ssw_init and parasail_ssw_profile.

Oracles (installed or unpacked binary packages only; nothing downloaded is compiled; the driver parasail_driver.c of this repository is):
  * AVX2 / SSE4.1 / SSE2: libparasail of the Python package parasail 1.3.4 (`pip install parasail==1.3.4`; PARASAIL_LIB names its libparasail.so), run natively and under
    `qemu-x86_64-static -cpu Nehalem` / `-cpu core2duo`, where the library's dispatcher takes the 128-bit kernels;
  * NEON: the Bioconda package parasail-2.6.2 (linux-aarch64) unpacked into NEON_ROOT/lib (NEON_LIBZ: directories of an aarch64 libz), under qemu-aarch64-static;
  * AltiVec: the Ubuntu ppc64el packages libparasail8t64 2.6.2+dfsg-1ubuntu2 and zlib1g unpacked into ALTIVEC_ROOT, under qemu-ppc64le-static.

With a position-specific matrix parasail reads its traceback table with the segment length of the aligned part and may read outside the table or the query (no defined value): every case is run twice with
different fill bytes of the heap (MALLOC_PERTURB_), and a position-specific one once more for every letter of its reference as the bytes around the query (SSW_FILL); a case that crashes or differs between
the runs is recorded as undefined.

  PARASAIL_LIB=... NEON_ROOT=... NEON_LIBZ=... ALTIVEC_ROOT=... python3 scripts/alignment/generate_parasail_ssw_oracle.py
      writes tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/parasail_ssw_oracle.jsonl.gz
  ... python3 scripts/alignment/generate_parasail_ssw_oracle.py OUT.jsonl SEED CASES_PER_ISA
      writes a larger sample (for a local comparison)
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
TARGET = os.path.join(ROOT, 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Alignment', 'parasail_ssw_oracle.jsonl.gz')
PROTEIN = 'ARNDCQEGHILKMFPSTWYV'


def related(rng, alpha, length):
    """A query of the given length and a reference: usually a mutated copy with flanks, sometimes unrelated."""
    a = ''.join(rng.choice(alpha) for _ in range(length))
    if rng.random() < 0.2:
        return a, ''.join(rng.choice(alpha) for _ in range(rng.randint(1, length + 10)))
    b = list(a)
    for _ in range(rng.randint(0, max(1, length // rng.choice([3, 6, 30])))):
        i, op = rng.randrange(len(b) + 1), rng.random()
        if op < 0.4 and i < len(b):
            b[i] = rng.choice(alpha)
        elif op < 0.7:
            b[i:i] = [rng.choice(alpha) for _ in range(rng.choice([1, 2, 5, 20]))]
        elif len(b) > 1:
            del b[i:i + rng.choice([1, 2, 5, 20])]
    flank = lambda: ''.join(rng.choice(alpha) for _ in range(rng.choice([0, 0, rng.randint(1, 30)])))
    return a, flank() + (''.join(b) or rng.choice(alpha)) + flank()


def case(rng, isa, long_share):
    length = rng.choice([rng.randint(1, 8), rng.randint(1, 40), rng.randint(1, 80), rng.randint(20, 200)])
    if rng.random() < long_share:
        length = rng.randint(280, 700)          # scores beyond 16 bits with large matches
    kind = rng.random()
    alpha = 'ACGT' if rng.random() < 0.6 else PROTEIN
    if kind < 0.35:
        matrix = {'alphabet': alpha, 'match': rng.choice([0, 1, 2, 3, 5]), 'mismatch': -rng.choice([0, 1, 2, 3, 5, 9])}
    elif kind < 0.55:
        matrix = {'alphabet': alpha, 'match': rng.choice([10, 20, 40, 100, 120, 127]), 'mismatch': -rng.choice([1, 4, 30, 100, 128])}
    elif kind < 0.75:
        alpha = PROTEIN
        matrix = {'name': rng.choice(['blosum62', 'blosum50', 'pam250', 'blosum90'])}
    else:
        high = rng.choice([4, 9, 9, 40, 120])
        matrix = None
    a, b = related(rng, alpha, length)
    if matrix is None:
        values = [high if x == y and rng.random() < 0.7 else rng.randint(-8, high) for x in a for y in alpha]
        matrix = {'pssm': {'alphabet': alpha, 'values': values, 'length': len(a)}}
    if rng.random() < 0.08:      # lower case and letters outside the alphabet
        noisy = lambda s: ''.join(rng.choice([x.lower(), x.lower(), 'n', 'J', '*', '-']) if rng.random() < 0.15 else x for x in s)
        a, b = noisy(a), noisy(b)
    gap_open = rng.choice([rng.randint(0, 14), rng.randint(0, 14), rng.randint(0, 40), rng.choice([100, 127, 128, 200, 300])])
    extend = rng.choice([rng.randint(0, min(gap_open, 4)), rng.randint(0, gap_open), rng.randint(0, 20)])
    fn = rng.choice(['ssw'] * 7 + ['ssw_0', 'ssw_1', 'ssw_2'])
    return {'fn': fn, 'isa': isa, 's1': a, 's2': b, 'open': gap_open, 'gap': extend, 'matrix': matrix}


def line(c):
    m, match, mismatch = c['matrix'], 0, 0
    if 'name' in m:
        spec = m['name']
    elif 'pssm' in m:
        spec = 'p:%s:%s' % (m['pssm']['alphabet'], ','.join(map(str, m['pssm']['values'])))
    else:
        spec, match, mismatch = 'm:' + m['alphabet'], m['match'], m['mismatch']
    return '%s %s %d %d %d %d %s %s\n' % (c['fn'], spec, match, mismatch, c['open'], c['gap'], c['s1'], c['s2'])


def answer(text):
    if text == 'NULL':
        return None
    fields = dict(f.split('=', 1) for f in text.split(' '))
    out = {k: int(v) for k, v in fields.items() if k != 'cigar'}
    out['cigar'] = [int(x) for x in fields['cigar'].split(',') if x]
    return out


def run(command, cases, perturb, fill='#'):
    """One answer per case; 'crash' where the library's process dies on it."""
    out, at = [], 0
    while at < len(cases):
        environment = ['-E', 'MALLOC_PERTURB_=%d' % perturb, '-E', 'SSW_FILL=' + fill]
        full = command[:1] + (environment if command[0].startswith('qemu') else []) + command[1:]
        p = subprocess.run(full, input=''.join(line(c) for c in cases[at:]), capture_output=True, text=True,
                           env=dict(os.environ, MALLOC_PERTURB_=str(perturb), SSW_FILL=fill, GLIBC_TUNABLES='glibc.malloc.tcache_count=0'))
        lines = [x for x in p.stdout.split('\n') if x]
        out += [answer(x) for x in lines]
        at += len(lines)
        if at < len(cases):
            assert p.returncode != 0, p.stderr[-2000:]
            out.append('crash')
            at += 1
    return out


def commands():
    work = tempfile.mkdtemp(prefix='parasail-ssw-')
    source = os.path.join(HERE, 'parasail_driver.c')

    def build(compiler):
        driver = os.path.join(work, 'driver-' + compiler)
        subprocess.run([compiler, '-O1', '-o', driver, source, '-ldl'], check=True)
        return driver

    library = os.environ.get('PARASAIL_LIB')
    if not library:
        import parasail
        library = os.path.join(os.path.dirname(parasail.__file__), 'libparasail.so')
    neon, altivec = os.environ.get('NEON_ROOT'), os.environ.get('ALTIVEC_ROOT')
    if not neon or not altivec:
        sys.exit(__doc__)
    native = build('gcc')
    arm = build('aarch64-linux-gnu-gcc')
    ppc = build('powerpc64le-linux-gnu-gcc')
    neon_path = ':'.join([os.path.join(neon, 'lib'), os.environ.get('NEON_LIBZ', os.path.join(neon, 'lib'))])
    directories = [os.path.join(altivec, 'usr', 'lib', 'powerpc64le-linux-gnu'), os.path.join(altivec, 'lib', 'powerpc64le-linux-gnu')]
    return {
        'avx2_256': [native, library],
        'sse41_128': ['qemu-x86_64-static', '-cpu', 'Nehalem', native, library],
        'sse2_128': ['qemu-x86_64-static', '-cpu', 'core2duo', native, library],
        'neon_128': ['qemu-aarch64-static', '-L', '/usr/aarch64-linux-gnu', '-E', 'LD_LIBRARY_PATH=' + neon_path, arm, os.path.join(neon, 'lib', 'libparasail.so')],
        'altivec_128': ['qemu-ppc64le-static', '-L', '/usr/powerpc64le-linux-gnu', '-E', 'LD_LIBRARY_PATH=' + ':'.join(directories), ppc,
                        os.path.join(directories[0], 'libparasail.so.8')],
    }


def main():
    local = sys.argv[1:]
    target, seed, count = (local[0], int(local[1]), int(local[2])) if local else (TARGET, 115, 260)
    records = []
    for k, (isa, command) in enumerate(commands().items()):
        rng = random.Random(seed * 100 + k)
        cases = [case(rng, isa, 0.04 if local else 0.02) for _ in range(count)]
        first, second = run(command, cases, 85), run(command, cases, 165)
        differs = {i for i, (x, y) in enumerate(zip(first, second)) if x != y or x == 'crash'}
        pssm = [i for i, c in enumerate(cases) if 'pssm' in c['matrix']]
        for letter in sorted(set(''.join(cases[i]['s2'].upper() for i in pssm))):
            chosen = [i for i in pssm if letter in cases[i]['s2'].upper()]
            differs.update(i for i, x in zip(chosen, run(command, [cases[i] for i in chosen], 85, letter)) if x != first[i])
        for i, (c, x, y) in enumerate(zip(cases, first, second)):
            undefined = i in differs
            assert not undefined or 'pssm' in c['matrix'], (c, x, y)
            records.append({'case': c, 'expected': 'undefined' if undefined else x})
    text = ''.join(json.dumps(r, separators=(',', ':')) + '\n' for r in records).encode()
    if local:
        open(target, 'wb').write(text)
    else:
        with open(target, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as f:
            f.write(text)
    print(len(records), 'records,', sum(r['expected'] is None for r in records), 'NULL,', sum(r['expected'] == 'undefined' for r in records), 'undefined,', os.path.getsize(target), 'bytes')


if __name__ == '__main__':
    main()
