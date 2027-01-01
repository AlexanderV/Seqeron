#!/usr/bin/env python3
# P30 oracle (F5900-): spades.py 3.15.5 (apt) with --dataset YAML libraries: tslr, path-extend-contigs, "merged reads" in every library type, --mp libraries and -k auto.
# Usage: python3 spades_p30_yaml_libs_real.py <work dir> <out.jsonl.gz>
import gzip, json, os, random, shutil, subprocess, sys

work, out = sys.argv[1], sys.argv[2]
COMP = str.maketrans('ACGTN', 'TGCAN')


def rc(s):
    return s[::-1].translate(COMP)


def rnd(r, n):
    return ''.join(r.choice('ACGT') for _ in range(n))


def genome(seed, unit=600, spacers=(2000, 1800, 2000)):
    # spacers separated by copies of one repeat of `unit` bases
    r = random.Random(seed)
    rep = rnd(r, unit)
    return rep.join(rnd(r, n) for n in spacers)


def pairs(g, seed, cov=30, ins=300, length=100, holes=(), orientation='fr'):
    r = random.Random(seed)
    left, right = [], []
    while len(left) < len(g) * cov // (2 * length):
        p = r.randrange(0, len(g) - ins)
        f = g[p:p + ins]
        a, b = (p, p + length), (p + ins - length, p + ins)
        if any(x < h1 and y > h0 for x, y in (a, b) for h0, h1 in holes):
            continue
        if r.random() < .5:
            f = rc(f)
        m1, m2 = f[:length], rc(f[-length:])
        if orientation == 'rf':
            m1, m2 = rc(m1), rc(m2)
        left.append(m1)
        right.append(m2)
    return left, right


def long_reads(g, length, step, start=0, errors=0.0, ns=0, seed=1):
    r = random.Random(seed)
    result = []
    for p in range(start, len(g) - length + 1, step):
        s = list(g[p:p + length])
        for i in range(len(s)):
            if r.random() < errors:
                s[i] = r.choice('ACGT'.replace(s[i], ''))
        for _ in range(ns):
            s[r.randrange(100, len(s) - 100)] = 'N'
        result.append(''.join(s))
    return result


def merged(g, seed, count, length=170):
    r = random.Random(seed)
    result = []
    for _ in range(count):
        p = r.randrange(0, len(g) - length)
        s = g[p:p + length]
        result.append(rc(s) if r.random() < .5 else s)
    return result


def singles(g, seed, count, length=100):
    return merged(g, seed, count, length)


def write(path, reads, fastq):
    with open(path, 'w') as f:
        for i, s in enumerate(reads):
            f.write(f'@r{i}\n{s}\n+\n{"I" * len(s)}\n' if fastq else f'>r{i}\n{s}\n')


def fasta(path):
    result, cur = [], []
    if not os.path.exists(path):
        return result
    for line in open(path):
        if line.startswith('>'):
            if cur:
                result.append(''.join(cur))
            cur = []
        else:
            cur.append(line.strip())
    if cur:
        result.append(''.join(cur))
    return result


def run(name, libs, flags=(), k='21,33,55', hammer=False):
    d = os.path.join(work, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    yaml = []
    for i, lib in enumerate(libs):
        entry = {'type': lib['type']}
        if 'orientation' in lib:
            entry['orientation'] = lib['orientation']
        for key, field in (('left reads', 'left'), ('right reads', 'right'), ('merged reads', 'merged'), ('single reads', 'single')):
            # a --mp library may point at empty mate files; spades.py refuses an empty file of a construction library
            if field in lib and (lib[field] or lib['type'] == 'mate-pairs'):
                fastq = hammer or lib['type'] in ('paired-end', 'mate-pairs', 'hq-mate-pairs', 'single')
                p = os.path.join(d, f'{i}_{field}.{"fastq" if fastq else "fasta"}')
                write(p, lib[field], fastq)
                entry[key] = [p]
        yaml.append(entry)
    with open(os.path.join(d, 'data.yaml'), 'w') as f:
        json.dump(yaml, f)
    command = ['spades.py', '-t', '1', '-m', '4', '--dataset', os.path.join(d, 'data.yaml'), '-o', os.path.join(d, 'o')] + list(flags)
    command += ['--phred-offset', '33'] if hammer else ['--only-assembler']
    if k:
        command += ['-k', k]
    p = subprocess.run(command, capture_output=True, text=True)
    read_length = [int(l.split(':')[1]) for l in p.stdout.splitlines() if l.strip().startswith('Reads length:')]
    row = {'name': name, 'libs': libs, 'flags': list(flags), 'hammer': hammer, 'k': [int(x) for x in k.split(',')] if k else None}
    if p.returncode != 0:
        errors = [l for l in p.stdout.splitlines() if '== Error ==' in l or ' ERROR ' in l]
        row['error'] = errors[0][-300:] if errors else str(p.returncode)
    else:
        row['contigs'] = fasta(os.path.join(d, 'o', 'contigs.fasta'))
        row['scaffolds'] = fasta(os.path.join(d, 'o', 'scaffolds.fasta'))
        row['ks'] = sorted(int(n[1:]) for n in os.listdir(os.path.join(d, 'o')) if n[0] == 'K' and n[1:].isdigit())
        row['read_length'] = read_length[0] if read_length else None
    summary = row.get('error') or [len(s) for s in row['contigs']]
    print(name, str(summary)[:200], flush=True)
    return row


def pe(g, seed, **kw):
    left, right = pairs(g, seed, **kw)
    return {'type': 'paired-end', 'orientation': 'fr', 'left': left, 'right': right}


def lib(kind, **fields):
    return dict(type=kind, **fields)


rows = []
# long sequences spanning a 600 bp repeat (insert 300)
g = genome(11, spacers=(1500, 1300, 1400, 1500))
base = pe(g, 12)
reads = long_reads(g, 1600, 200)
rows.append(run('repeat_pe_only', [base]))
for kind in ('tslr', 'path-extend-contigs'):
    short = kind[:4]
    rows.append(run(f'repeat_{short}', [base, lib(kind, single=reads)]))
    rows.append(run(f'repeat_{short}_sc', [base, lib(kind, single=reads)], flags=['--sc']))
    rows.append(run(f'repeat_{short}_meta', [base, lib(kind, single=reads)], flags=['--meta'], k='21,33,55'))
    rows.append(run(f'repeat_{short}_plasmid', [base, lib(kind, single=reads)], flags=['--plasmid']))
    rows.append(run(f'repeat_{short}_rna', [base, lib(kind, single=reads)], flags=['--rna'], k=None))
rows.append(run('repeat_trusted_sc', [base, lib('trusted-contigs', single=reads)], flags=['--sc']))
rows.append(run('repeat_meta_tslr_pacbio', [base, lib('tslr', single=reads), lib('pacbio', single=reads)], flags=['--meta']))
# a 100 bp stretch without paired reads: the graph has a gap that only a gap-closing library closes
h = genome(21, spacers=(1500, 1400, 1500))
holed = pe(h, 22, holes=[(700, 800)])
rows.append(run('gap_pe_only', [holed]))
noisy = long_reads(h, 900, 130, errors=0.004, ns=1, seed=23)
for kind in ('tslr', 'path-extend-contigs', 'pacbio', 'untrusted-contigs'):
    rows.append(run(f'gap_{kind}', [holed, lib(kind, single=noisy)]))
rows.append(run('gap_tslr_disable_rr', [holed, lib('tslr', single=noisy)], flags=['--disable-rr']))
rows.append(run('gap_tslr_one_read', [holed, lib('tslr', single=long_reads(h, 900, 5000, start=300))]))
rows.append(run('gap_tslr_merged_ignored', [holed, lib('tslr', single=noisy, merged=merged(h, 24, 40))]))
# BayesHammer: tslr reads are corrected with the paired reads; path-extend-contigs is refused
rows.append(run('hammer_tslr', [holed, lib('tslr', single=noisy)], hammer=True))
rows.append(run('hammer_pec', [holed, lib('path-extend-contigs', single=noisy)], hammer=True))

# merged reads in libraries of every type
m = genome(31, unit=120, spacers=(1500, 1300, 1500))
mbase = pe(m, 32, cov=12, holes=[(2000, 2060)])
mm = merged(m, 33, 260)
ml, mr = pairs(m, 34, cov=20, ins=1200)
rows.append(run('merged_none', [mbase]))
rows.append(run('merged_pe', [dict(mbase, merged=mm)]))
rows.append(run('merged_hqmp', [mbase, lib('hq-mate-pairs', orientation='fr', left=ml, right=mr, merged=mm)]))
rows.append(run('merged_mp', [mbase, lib('mate-pairs', orientation='fr', left=ml, right=mr, merged=mm)]))
rows.append(run('merged_mp_only', [mbase, lib('mate-pairs', orientation='rf', left=[], right=[], merged=mm)]))
rows.append(run('merged_single', [mbase, lib('single', single=singles(m, 35, 60), merged=mm)]))
rows.append(run('merged_single_alone', [lib('single', single=singles(m, 36, 700), merged=mm)]))
rows.append(run('merged_single_auto_k', [lib('single', single=singles(m, 36, 700, length=100), merged=merged(m, 33, 260, length=200))], k=None))
rows.append(run('merged_single_hammer', [mbase, lib('single', single=singles(m, 35, 60), merged=mm)], hammer=True))
rows.append(run('merged_hqmp_only', [mbase, lib('hq-mate-pairs', orientation='fr', left=[], right=[], merged=mm)]))
rows.append(run('merged_single_only', [mbase, lib('single', merged=mm)]))
# --mp libraries take no part in the construction or in -k auto (their single and merged reads neither)
xl, xr = pairs(m, 37, cov=10, ins=1200, length=250)
rows.append(run('mp_long_reads_auto_k', [mbase, lib('mate-pairs', orientation='fr', left=xl, right=xr)], k=None))
rows.append(run('mp_singles_not_constructed', [mbase, lib('mate-pairs', orientation='fr', left=ml, right=mr, single=singles(m, 38, 400))]))

with gzip.GzipFile(out, 'wb', mtime=0) as f:
    for row in rows:
        f.write((json.dumps(row, separators=(',', ':')) + '\n').encode())
