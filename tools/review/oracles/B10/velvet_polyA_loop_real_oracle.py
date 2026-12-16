#!/usr/bin/env python3
"""Real-binary oracle for F1068 (R13c): velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8; the banner prints 1.2.09) on reads that start with an A^k stretch.

Root cause (found with the real binary, no source of it was built or run): the installed velvetg reads `slowToFastMapping[finish - 1]` in `cleanUpRedundancy` WITHOUT the
`finish != 0` guard of later sources; a slow-path node that is empty at the front (finish = 0, after an earlier bubble merge emptied it - typical next to the `A^k` self-loop
node) therefore reads index -1, the glibc chunk header of the calloc'ed mapping array (817 = 0x331 for the default MAXREADLENGTH 100), `slowLength > fastLength`, and Velvet takes the
`remapBackOfNodeOntoNeighbour(slow ... SLOW_TO_FAST)` branch where the guarded text takes `FAST_TO_SLOW`. Evidence: gdb `rwatch` on the 8 bytes before the array stops only in cleanUpRedundancy
(pc offset 0x145a8 of /usr/bin/velvetg, value 817), the call-site of the other remapBack branch runs, and the malloc fingerprint of the read-start arrays (sizes 4,5,5,7,5,7,8,5,2 x 10 bytes) is that of the SLOW_TO_FAST branch.

One row per assembly (jsonl): kind polyA_loop, name, k, reads, contigs (strand-canonical, upper case, sorted: `velvetg o -exp_cov auto -cov_cutoff 0`, default minimum contig length), nodes (node count of Graph2).
Rows: the 6-read repro of the audit, then `PICK` variants (deterministic edits of the repro: substitutions, deletions, insertions, dropped reads, k in 13..21) - the indices are those of the first
400 variants of SEED on which the previous port (the guarded text) disagreed with the real binary, plus a few on which it agreed.

Usage: python3 -I velvet_polyA_loop_real_oracle.py OUT.jsonl      (needs velveth velvetg on PATH; the rows are then gzipped with gzip_corpora.py)."""
import json, os, random, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))
canon = lambda s: min(s, rc(s))

BASE = ['AAAAAAAAAAAAAAAAAGACTGCGAACGAAATGGGCTAGGCAAATGCTCACTGACGCGTACTGCGCT',
        'AAAAAAAAAAAAAAAAACTGCGAACGAAATGGGCTAGGCAAATGCTCACTGACGCGTACTGCGCTCT',
        'GCCAGGAATATAGTTGTTGGAGAGGAAACACGGAGATACGTGGGCAAGAT',
        'AAAAAAAAAAAAAAAAAAAGATAGTTGTTGGAGAGGAAAGACGGAGATACGTGGGCAAGATGTAGAT',
        'CTTGCCCACGTATCTCCGTGTTTCCTCTCCAACAACTATATTCCTGGCCA',
        'AAAAAAAAAAAAAAAAAAAAGTTGTTGGAGAGGAAACACGGAGATACGTGGGCAAGATGTAGATACTGTA']
SEED = 20261216
CANDIDATES = 400
PICK = [16, 44, 58, 62, 69, 73, 77, 80, 81, 85, 89, 95, 97, 104, 106, 112, 138, 147, 157, 159, 162, 164, 169, 174, 178, 184, 190, 196, 201, 208, 210, 213, 223, 225, 229, 230, 231, 236, 241, 243, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9]


def variant(index):
    rng = random.Random(SEED * 1000 + index)
    reads = list(BASE)
    k = rng.choice([13, 15, 17, 19, 21])
    for _ in range(rng.randrange(1, 6)):
        i = rng.randrange(len(reads)); j = rng.randrange(len(reads[i])); op = rng.random()
        if op < 0.5: reads[i] = reads[i][:j] + rng.choice('ACGT') + reads[i][j + 1:]
        elif op < 0.75: reads[i] = reads[i][:j] + reads[i][j + 1:]
        else: reads[i] = reads[i][:j] + rng.choice('ACGT') + reads[i][j:]
    if rng.random() < 0.5:
        kept = [r for r in reads if rng.random() > 0.1]
        reads = kept or reads
    reads = [r for r in reads if len(r) >= k]
    return reads, k


def fasta(path):
    out, cur = [], []
    if not os.path.exists(path): return out
    for line in open(path):
        if line.startswith('>'):
            if cur: out.append(''.join(cur)); cur = []
        else: cur.append(line.strip())
    if cur: out.append(''.join(cur))
    return out


def real(reads, k):
    with tempfile.TemporaryDirectory() as d:
        open(d + '/r.fa', 'w').write(''.join(f'>r{i}\n{s}\n' for i, s in enumerate(reads)))
        subprocess.run(['velveth', d + '/o', str(k), '-short', '-fasta', d + '/r.fa'], capture_output=True, check=True)
        subprocess.run(['velvetg', d + '/o', '-exp_cov', 'auto', '-cov_cutoff', '0'], capture_output=True, check=True)
        contigs = sorted(canon(c.upper()) for c in fasta(d + '/o/contigs.fa'))
        nodes = sum(1 for l in open(d + '/o/Graph2') if l.startswith('NODE'))
    return contigs, nodes


def main(out):
    rows = [('repro_F1068', BASE, 17)]
    for index in PICK:
        reads, k = variant(index)
        rows.append((f'variant{index}', reads, k))
    with open(out, 'w') as f:
        for name, reads, k in rows:
            contigs, nodes = real(reads, k)
            f.write(json.dumps({'kind': 'polyA_loop', 'name': name, 'k': k, 'reads': reads, 'contigs': contigs, 'nodes': nodes}) + '\n')


if __name__ == '__main__':
    main(sys.argv[1])
