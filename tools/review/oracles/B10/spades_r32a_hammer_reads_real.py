#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt) `--only-error-correction -t 1 -1 -2 -s` rows (B10 r32a): the corrected FASTQ reads of spades-hammer for the datasets of
spades_r30a_hammer_careful_real.py (same seed -> same reads). They pin the k-mer index order of the reference (minimal perfect hash) and Read::trimLeftRight.

usage:  python3 -I spades_r32a_hammer_reads_real.py OUT.jsonl [SEED ...]     (no seeds = the committed rows, plus OUT.fastq.jsonl; gzip -9n both:
        spades_r32a_hammer_reads_real.jsonl.gz and spades_r32a_hammer_fastq_real.jsonl.gz)
"""
import glob, json, os, shutil, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_single_real as S
import spades_r30a_hammer_careful_real as H

# 120/135/148/151: the R30a `--careful` misses; 5036/5265: the right-trim quirk; the others: rows that the former ascending k-mer order corrects differently
SEEDS = [120, 135, 148, 151, 5036, 5265, 5263, 5271, 5279, 5283, 5292, 5298]


def fastq(path, line):
    lines = open(path).read().split('\n')
    return [lines[i + line] for i in range(0, len(lines) - 3, 4)]


def run(seed, offset=33, qualities=False):
    c = H.case(seed)
    for side in ('lq', 'rq', 'sq'):
        c[side] = [''.join(chr(ord(x) - 33 + offset) for x in q) for q in c[side]]
    work = tempfile.mkdtemp(prefix='spades_r32a_')
    S.write(work + '/1.fq', c['left'], c['lq']); S.write(work + '/2.fq', c['right'], c['rq']); S.write(work + '/s.fq', c['single'], c['sq'])
    subprocess.run(['spades.py', '--only-error-correction', '--phred-offset', str(offset), '-t', '1', '-m', '4', '-o', 'out', '--disable-gzip-output',
                    '-1', '1.fq', '-2', '2.fq', '-s', 's.fq'], cwd=work, capture_output=True, text=True, timeout=900, check=True)
    d = work + '/out/corrected/'
    files = {'left': ['1.00.0_0.cor.fastq'], 'right': ['2.00.0_0.cor.fastq'], 'single': ['_unpaired.00.0_0.cor.fastq', 's.00.0_1.cor.fastq']}
    for side, names in files.items():
        c['cor_' + side] = [x for n in names for x in fastq(d + n, 1)]
        if qualities:
            c['cor_' + side + '_q'] = [x for n in names for x in fastq(d + n, 3)]
    shutil.rmtree(work)
    del c['k'], c['ins']
    if qualities:
        c['offset'] = offset
    return c


if __name__ == '__main__':
    seeds = [int(x) for x in sys.argv[2:]] or SEEDS
    with open(sys.argv[1], 'w') as f:
        for seed in seeds:
            f.write(json.dumps(run(seed), separators=(',', ':')) + '\n')
    if len(sys.argv) == 2:
        # second file: sequences and quality lines in both offsets (--phred-offset), OUT.jsonl -> OUT.fastq.jsonl
        with open(sys.argv[1][:-len('.jsonl')] + '.fastq.jsonl', 'w') as f:
            for seed, offset in ((5036, 33), (135, 64)):
                f.write(json.dumps(run(seed, offset, True), separators=(',', ':')) + '\n')
