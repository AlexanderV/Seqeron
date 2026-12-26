#!/usr/bin/env python3
"""Oracle corpus of ASSEMBLY-DBG-001 R35a: default and `--sc` runs of the installed apt spades 3.15.5 on read sets on which `MismatchCorrection` changes the graph
(`-t 1 --only-assembler -k 21,33,55`, one paired-end library). Recorded per run: contigs, scaffolds, the number of pairs PairInfoCount aligned to long edges, the number of
corrected nucleotides and the edges (id, sequence) of assembly_graph_after_simplification.gfa. Reads come from the generator of spades_rna_real.py (no external data).

Usage: python3 spades_r35a_real.py OUTPUT.jsonl.gz
Cases are named by the seed of the search that found them (profile of the seed below)."""
import gzip
import json
import os
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_rna_real as g  # noqa: E402

CASES = [(217, 'sc'), (203, 'sc'), (173, 'sc'), (285, 'default'), (91, 'default'), (91, 'sc')]


def profile(seed):
    return {'genes': [4, 6, 10, 15][seed // 2 % 4], 'rep': 1, 'par': seed // 8 % 2, 'err': [0.005, 0.01, 0.02][seed // 2 % 3], 'mu': 3.0}


def fasta(path):
    out = []
    for line in open(path):
        if line.startswith('>'):
            out.append('')
        else:
            out[-1] += line.strip()
    return out


def run(seed, mode):
    reads = g.make(seed * 13 + 3, profile(seed))
    with tempfile.TemporaryDirectory() as d:
        g.write(d, reads)
        out = d + '/o'
        cmd = ['spades.py', '-t', '1', '--only-assembler', '-k', '21,33,55', '-o', out, '-1', d + '/1.fq', '-2', d + '/2.fq'] + (['--sc'] if mode == 'sc' else [])
        subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        log = open(out + '/spades.log').read()
        edges = []
        for line in open(out + '/assembly_graph_after_simplification.gfa'):
            if line.startswith('S'):
                p = line.split('\t')
                edges.append([int(p[1]), p[2].strip()])
        return {'case': 's%d' % seed, 'mode': mode, 'pairs': [[a, b] for a, b in reads], 'contigs': fasta(out + '/contigs.fasta'),
                'scaffolds': fasta(out + '/scaffolds.fasta'), 'mapped': int(re.findall(r'(\d+) paired reads \(.*aligned to long edges', log)[-1]),
                'corrected': int(re.findall(r'Corrected (\d+) nucleotides', log)[-1]), 'edges': edges}


if __name__ == '__main__':
    with gzip.open(sys.argv[1], 'wt', compresslevel=9) as f:
        for seed, mode in CASES:
            f.write(json.dumps(run(seed, mode), separators=(',', ':')) + '\n')
