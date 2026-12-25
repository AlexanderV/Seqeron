#!/usr/bin/env python3
"""Real-binary oracle of the SEG variant used by composition-based statistics in the protein marker search (B10, WP r32d; B14 request).

usage: python3 -I tblastn_seg_marker_oracle.py OUT.jsonl [CASES=400] [SEED=3]   (needs apt ncbi-blast+; runs in a temporary directory)
Subjects carry a low-complexity stretch for which the left trim of s_SegSeq matters. Row: q (marker protein), s (nucleotide subject),
hits = tblastn `-seg no -evalue 10` (default -comp_based_stats 2) plus-strand HSPs [qstart, qend, sstart, send, bitscore], 1-based.
"""
import json, random, subprocess, sys, tempfile, os
rep = 'WSQQSSSWWSSEMMMEEMFFFFMEEFEFERRRRVVRVVVVVVVVVRVRRVRVVVVRVVVRVVV'
codon = dict(A='GCT',R='CGT',N='AAT',D='GAT',C='TGT',Q='CAA',E='GAA',G='GGT',H='CAT',I='ATT',L='CTG',K='AAA',M='ATG',F='TTC',P='CCT',S='TCT',T='ACT',W='TGG',Y='TAT',V='GTT')
rt = lambda p: ''.join(codon[c] for c in p)
out_path = os.path.abspath(sys.argv[1]); cases = int(sys.argv[2]) if len(sys.argv) > 2 else 400
rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 3)
work = tempfile.TemporaryDirectory(); os.chdir(work.name); sink = open(out_path, 'w')
aa = 'ARNDCQEGHILKMFPSTWYV'
best = 0
for trial in range(cases):
    left = ''.join(rng.choice(aa) for _ in range(rng.choice([0, 20, 60])))
    right = ''.join(rng.choice(aa) for _ in range(rng.choice([0, 20, 60])))
    prot = left + rep + right
    q = list(rep[:rng.choice([15, 20, 30, 40, len(rep)])] if rng.random() < 0.7 else prot)
    for i in range(len(q)):
        if rng.random() < rng.choice([0, 0.1, 0.25]): q[i] = rng.choice(aa)
    q = ''.join(q)
    nt = rt(prot)
    open('q.fa', 'w').write('>q\n%s\n' % q); open('s.fa', 'w').write('>s\n%s\n' % nt)
    out = subprocess.run('tblastn -query q.fa -subject s.fa -outfmt "6 qstart qend sstart send evalue bitscore" -evalue 10 -seg no', shell=True, capture_output=True, text=True).stdout
    hits = [h.split('\t') for h in out.strip().split('\n') if h]
    hits = [[int(h[0]), int(h[1]), int(h[2]), int(h[3]), float(h[5])] for h in hits if int(h[2]) < int(h[3])]
    sink.write(json.dumps(dict(name=f't{trial}', q=q, s=nt, hits=hits), separators=(',', ':')) + '\n')
