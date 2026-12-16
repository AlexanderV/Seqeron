#!/usr/bin/env python3
"""Real-binary generator for the SPAdes tip-tie investigation (B10 round 13, F1100 / F929).

Generates random genomes (3-5 kb, an optional repeat), reads with 0.2-0.8 % substitution errors (100 bases, 40-60x, both strands), runs the apt
`spades.py --only-assembler -s reads.fa -k K1,K2[,K3] -t 1` (spades 3.15.5+dfsg-7) and keeps `reads.fa`, `ks.txt` and the real `out/before_rr.fasta` per case
directory.  Compare with `SequenceAssembler.AssembleDeBruijnSpades(reads, ks)` (canonical contig sets): 77 of 80 equal (seed 5); the 3 others
differ in 1-2 bases within the last k bases of a contig end where 2-3 tip edges of equal coverage compete (see ASSEMBLY-DBG-001-Evidence R13).

  python3 -I spades_tipties_real_oracle.py DIR SEED N          (needs spades.py on PATH; nothing is built or run from downloaded code)
"""
import random, subprocess, os, sys
COMP={'A':'T','C':'G','G':'C','T':'A'}
rc=lambda s:''.join(COMP[c] for c in reversed(s))
root=sys.argv[1]; seed=int(sys.argv[2]); n=int(sys.argv[3])
rng=random.Random(seed)
os.makedirs(root,exist_ok=True)
for ci in range(n):
    G=rng.choice([3000,5000]); g=''.join(rng.choice('ACGT') for _ in range(G))
    if rng.random()<0.5:
        a=rng.randrange(0,G//2-100); b=rng.randrange(G//2,G-100); g=g[:b]+g[a:a+100]+g[b+100:]
    L=100; cov=rng.choice([40,60]); err=rng.choice([0.002,0.004,0.008])
    reads=[]
    for _ in range(int(G*cov/L)):
        st=rng.randrange(0,G-L+1); r=g[st:st+L]
        r=''.join(rng.choice([x for x in 'ACGT' if x!=c]) if rng.random()<err else c for c in r)
        reads.append(rc(r) if rng.random()<0.5 else r)
    ks=rng.choice([[21,33],[21,33,55],[25,41]])
    w=f'{root}/c{ci}'; os.makedirs(w,exist_ok=True)
    open(f'{w}/reads.fa','w').write(''.join(f'>r{i}\n{r}\n' for i,r in enumerate(reads)))
    open(f'{w}/ks.txt','w').write(','.join(map(str,ks)))
    r=subprocess.run(['spades.py','--only-assembler','-s','reads.fa','-o','out','-k',','.join(map(str,ks)),'-t','1','--disable-gzip-output'],cwd=w,capture_output=True,text=True)
    if r.returncode: print('fail',w,r.stderr[-200:])
