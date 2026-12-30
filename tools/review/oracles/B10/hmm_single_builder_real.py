#!/usr/bin/env python3
"""Real-output corpus of single-sequence model construction (F4521-): HMMER 3.4 `hmmbuild --singlemx` with BLOSUM62 / DNA1, the p7_SingleBuilder
route that SPAdes uses for .aa / .fa / .fna query files of --custom-hmms. Recorded per query: gap probabilities, sequence, the three STATS LOCAL lines,
and the -ln match emissions and transitions of the written profile (5 decimals).

SPAdes 3.15.5 bundles an older Easel, whose esl_vec_FRelEntropy sums natural logarithms and converts once; 3.4 sums log2. The entropy, hence lambda,
can then differ by one or two float ulps (seen in very small models).

    python3 -I hmm_single_builder_real.py <work dir> <out.jsonl.gz> <count> <seed>
"""
import gzip, json, os, random, subprocess, sys

work, out, count, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
os.makedirs(work, exist_ok=True)
r = random.Random(seed)
with gzip.GzipFile(out, 'wb', mtime=0) as sink:
    for i in range(count):
        nt = i % 3 == 2
        abc = 'ACGT' if nt else 'ACDEFGHIKLMNPQRSTVWY'
        deg = 'RYMKSWHBVDN' if nt else 'BJZOUX'
        length = r.choice([1, 2, 3, 4, 5, 7, 9, 16, 33, 60, 120]) if i % 25 else 250
        seq = ''.join(r.choice(deg) if r.random() < 0.02 else r.choice(abc) for _ in range(length))
        popen, pextend = r.choice([(0.1, 0.4), (0.1, 0.4), (0.02, 0.4), (0.031, 0.75)])
        sto, hmm = work + '/q.sto', work + '/q.hmm'
        with open(sto, 'w') as f:
            f.write('# STOCKHOLM 1.0\nq%d %s\n//\n' % (i, seq))
        subprocess.run(['hmmbuild', '--singlemx', '--mx', 'DNA1' if nt else 'BLOSUM62', '--popen', str(popen), '--pextend', str(pextend),
                        '--dna' if nt else '--amino', '-n', 'q%d' % i, hmm, sto], check=True, capture_output=True)
        lines = open(hmm).read().split('\n')
        stats = {f[2]: [f[3], f[4]] for f in (l.split() for l in lines if l.startswith('STATS'))}
        start = next(k for k, l in enumerate(lines) if l.startswith('HMM ')) + 2
        if lines[start].split()[0] == 'COMPO':
            compo = lines[start].split()[1:]
            start += 1
        match, transitions = [], []
        k = start + 2                                                   # after the begin node's insert and transition lines
        transitions.append(lines[start + 1].split())
        for _ in range(length):
            match.append(lines[k].split()[1:1 + len(abc)])
            transitions.append(lines[k + 2].split())
            k += 3
        row = {'name': 'q%d' % i, 'nucleotide': nt, 'popen': popen, 'pextend': pextend, 'sequence': seq, 'msv': stats['MSV'],
               'viterbi': stats['VITERBI'], 'forward': stats['FORWARD'], 'match': match, 'transitions': transitions}
        sink.write((json.dumps(row) + '\n').encode())
