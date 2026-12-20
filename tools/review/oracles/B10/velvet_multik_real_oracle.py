#!/usr/bin/env python3
"""Real-binary oracle for the multi-k driver of velveth (R14c, F1191): `velveth DIR m,M,s ...` (run.c) hashes every k = m, m+s, ... < M into the directories DIR_k, and `velvetg DIR_k`
assembles each of them. velveth 1.2.10 (apt package velvet 1.2.10+dfsg1-8; the banner prints 1.2.09), velvetg `-exp_cov auto -cov_cutoff 0`, default minimum contig length.

One row per call (jsonl): kind ok (spec m / M / s as given, reads, paired flag, ks = the k of the directories velveth created, in order, contigs = {k: strand-canonical upper-case sorted contigs})
or kind error (velveth printed its usage: `hashLengthMin < hashLengthMax is required`, no directory). The specs cover: odd and even m, M above the maximum 31 (clipped to 32, the end is exclusive),
steps that are odd (incremented), zero / negative (2), a single k (even: decremented, above 31: 31), m = M, M < m.

Usage: python3 -I velvet_multik_real_oracle.py OUT.jsonl [SEED [COUNT]]      (needs velveth velvetg on PATH; the rows are then gzipped with gzip_corpora.py)."""
import json, os, random, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))
canon = lambda s: min(s, rc(s))

SPECS = ['11,17,2', '10,16,3', '9,20,4', '11,40,10', '9,9,2', '13,9,2', '15,21', '12,22,1', '9,12,0', '9,12,-2', '21,35,4', '33,40,2', '30', '31', '32', '41', '25,33,2', '7,15,2', '14,26,6', '17,19,2']


def fasta(path):
    out, cur = [], []
    if not os.path.exists(path): return out
    for line in open(path):
        if line.startswith('>'):
            if cur: out.append(''.join(cur)); cur = []
        else: cur.append(line.strip())
    if cur: out.append(''.join(cur))
    return out


def genome_reads(rng):
    g = ''.join(rng.choice('ACGT') for _ in range(rng.randrange(150, 320)))
    if rng.random() < 0.5:
        a = rng.randrange(0, len(g) // 2 - 30); b = rng.randrange(len(g) // 2, len(g) - 30); g = g[:b] + g[a:a + 30] + g[b + 30:]
    L = rng.choice([36, 44, 52]); reads = []
    for _ in range(int(len(g) * 22 / L)):
        st = rng.randrange(0, len(g) - L + 1); r = g[st:st + L]
        if rng.random() < 0.02:
            i = rng.randrange(L); r = r[:i] + rng.choice([c for c in 'ACGT' if c != r[i]]) + r[i + 1:]
        reads.append(rc(r) if rng.random() < 0.5 else r)
    return reads


def run(spec, reads):
    with tempfile.TemporaryDirectory() as d:
        open(d + '/r.fa', 'w').write(''.join(f'>r{i}\n{s}\n' for i, s in enumerate(reads)))
        subprocess.run(['velveth', d + '/o', spec, '-short', '-fasta', d + '/r.fa'], capture_output=True)
        dirs = sorted((x for x in os.listdir(d) if x.startswith('o_')), key=lambda x: int(x[2:]))
        if not dirs: return None
        contigs = {}
        for x in dirs:
            subprocess.run(['velvetg', d + '/' + x, '-exp_cov', 'auto', '-cov_cutoff', '0'], capture_output=True)
            contigs[int(x[2:])] = sorted(canon(c.upper()) for c in fasta(d + '/' + x + '/contigs.fa'))
        return contigs


def single(spec, reads):
    with tempfile.TemporaryDirectory() as d:
        open(d + '/r.fa', 'w').write(''.join(f'>r{i}\n{s}\n' for i, s in enumerate(reads)))
        r = subprocess.run(['velveth', d + '/o', spec, '-short', '-fasta', d + '/r.fa'], capture_output=True, text=True)
        if not os.path.exists(d + '/o/Roadmaps'): return None
        k = int(open(d + '/o/Roadmaps').readline().split('\t')[2])
        subprocess.run(['velvetg', d + '/o', '-exp_cov', 'auto', '-cov_cutoff', '0'], capture_output=True)
        return {k: sorted(canon(c.upper()) for c in fasta(d + '/o/contigs.fa'))}


def main(out, seed=20261217, count=len(SPECS) * 2):
    rng = random.Random(seed)
    with open(out, 'w') as f:
        for i in range(count):
            spec = SPECS[i % len(SPECS)]
            reads = genome_reads(rng)
            res = single(spec, reads) if ',' not in spec else run(spec, reads)
            if res is None:
                f.write(json.dumps({'kind': 'error', 'spec': spec, 'reads': reads}) + '\n')
            else:
                f.write(json.dumps({'kind': 'ok', 'spec': spec, 'reads': reads, 'ks': sorted(res), 'contigs': {str(k): v for k, v in sorted(res.items())}}) + '\n')


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 20261217, int(sys.argv[3]) if len(sys.argv) > 3 else len(SPECS) * 2)
