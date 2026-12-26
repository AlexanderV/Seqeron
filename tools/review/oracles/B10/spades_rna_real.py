#!/usr/bin/env python3
"""Oracle corpus of ASSEMBLY-DBG-001 R34c (rnaSPAdes): simulated multi-isoform RNA-Seq reads and the three transcript files of the installed
apt spades 3.15.5 (`spades.py --rna -t 1`; deterministic with one thread: repeated runs give identical files).

Usage: python3 spades_rna_real.py OUTPUT.jsonl.gz
Needs spades.py on PATH. Reads are generated here (no external data)."""
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile


def rc(s): return s[::-1].translate(str.maketrans("ACGT","TGCA"))
def rnd(r,n): return ''.join(r.choice("ACGT") for _ in range(n))
def mut(r,s,e):
    if not e: return s
    return ''.join(r.choice([c for c in "ACGT" if c!=x]) if r.random()<e else x for x in s)
def make(seed,prof):
    r=random.Random(seed)
    L=prof.get('L',100); genes=prof.get('genes',10); paired=prof.get('paired',True); err=prof.get('err',0.005)
    st=prof.get('ss'); iso=[]
    repeats=[rnd(r,r.randint(60,400)) for _ in range(3)]
    for g in range(genes):
        exons=[rnd(r,r.randint(30,400)) for _ in range(r.randint(2,8))]
        if prof.get('rep') and r.random()<0.6: exons[r.randrange(len(exons))]=r.choice(repeats)
        if prof.get('par') and g>0 and r.random()<0.3:
            exons=[mut(r,e,0.02) for e in prevexons]
        prevexons=exons
        n=len(exons); variants={tuple(range(n))}
        for _ in range(r.randint(0,4)):
            v=list(range(n))
            t=r.random()
            if t<0.4 and n>2: del v[r.randrange(1,n-1)]
            elif t<0.6: v=v[1:]
            elif t<0.8: v=v[:-1]
            else: v=[i for i in v if r.random()<0.7] or v
            variants.add(tuple(v))
        for v in sorted(variants):
            s=''.join(exons[i] for i in v)
            if r.random()<0.15 and len(s)>200:  # alternative splice site
                p=r.randrange(50,len(s)-60); s=s[:p]+s[p+r.randint(5,50):]
            if prof.get('polya') and r.random()<0.7: s+='A'*r.randint(30,80)
            if len(s)>=L: iso.append((s,max(1,int(r.lognormvariate(prof.get('mu',2.5),1.2)))))
        if prof.get('anti') and r.random()<0.4:  # antisense overlapping transcript
            s=''.join(exons); h=len(s)//2
            a=rc(s[h:]+rnd(r,300))
            if len(a)>=L: iso.append((a,max(1,int(r.lognormvariate(1.5,1.0)))))
    reads=[]
    for s,cov in iso:
        n=max(1,cov*len(s)//(L*(2 if paired else 1)))
        for _ in range(n):
            flip = (r.random()<0.5) if st is None else (st=='rf')
            if paired:
                ins=max(L,min(len(s),int(r.gauss(prof.get('is',250),30))))
                p=r.randint(0,len(s)-ins); f=s[p:p+ins]; a,b=f[:L],rc(f[-L:])
                if flip: a,b=b,a
                reads.append((mut(r,a,err),mut(r,b,err)))
            else:
                p=r.randint(0,len(s)-L); a=s[p:p+L]
                if flip: a=rc(a)
                reads.append((mut(r,a,err),))
    r.shuffle(reads)
    return reads
def write(d,reads):
    for j in range(len(reads[0])):
        with open(f"{d}/{j+1}.fq",'w') as f:
            for i,p in enumerate(reads): f.write(f"@r{i}/{j+1}\n{p[j]}\n+\n{'I'*len(p[j])}\n")
PROFILES={
 'base':{}, 'rep':{'rep':1,'genes':15}, 'par':{'par':1,'rep':1,'genes':15}, 'polya':{'polya':1,'genes':12},
 'L76':{'L':76,'is':200,'rep':1}, 'L150':{'L':150,'is':350,'rep':1,'genes':15}, 'L50':{'L':50,'is':180},
 'err':{'err':0.02,'mu':3.5,'genes':12}, 'deep':{'mu':4.0,'rep':1}, 'noerr':{'err':0,'par':1,'genes':15},
 'se':{'paired':False,'rep':1,'genes':12}, 'fr':{'ss':'fr','anti':1,'genes':15}, 'rf':{'ss':'rf','anti':1,'genes':15,'rep':1},
 'big':{'genes':60,'rep':1,'par':1,'polya':1},
}


# (name, profile, seed, extra long-sequence library kind)
CASES = [
    ('paired', {'genes': 4, 'mu': 2.2}, 11, None),
    ('paired_polya', {'genes': 4, 'mu': 2.2, 'polya': 1}, 23, None),
    ('paired_l76', {'genes': 4, 'mu': 2.2, 'L': 76, 'is': 200, 'rep': 1}, 31, None),
    ('paired_l50', {'genes': 4, 'mu': 2.2, 'L': 50, 'is': 180}, 41, None),
    ('paired_l150', {'genes': 4, 'mu': 2.2, 'L': 150, 'is': 350, 'rep': 1}, 43, None),
    ('single', {'genes': 4, 'mu': 2.2, 'paired': False, 'rep': 1}, 53, None),
    ('ss_fr', {'ss': 'fr', 'anti': 1, 'genes': 6, 'mu': 2.2}, 61, None),
    ('ss_rf', {'ss': 'rf', 'anti': 1, 'genes': 6, 'mu': 2.2, 'rep': 1}, 71, None),
    # regressions found against the oracle
    ('chooser_slicing', PROFILES['par'], 3 * 101 + 7, None),
    ('mismatch_edge_ids', PROFILES['par'], 7 * 101 + 7, None),
    ('ss_edge_split_bins', PROFILES['fr'], 4 * 101 + 7, None),
    ('pacbio', {'genes': 4, 'mu': 2.2, 'rep': 1}, 83, 'pacbio'),
    ('nanopore', {'genes': 4, 'mu': 2.2, 'par': 1}, 89, 'nanopore'),
    ('fl_rna', {'genes': 4, 'mu': 2.2, 'rep': 1}, 97, 'fl-rna'),
    ('trusted', {'genes': 4, 'mu': 2.2, 'rep': 1}, 101, 'trusted-contigs'),
    ('untrusted', {'genes': 4, 'mu': 2.2, 'par': 1}, 103, 'untrusted-contigs'),
]


def read_fasta(path):
    records = []
    if not os.path.exists(path):
        return records
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                records.append([line[1:], ''])
            elif records:
                records[-1][1] += line
    return records


def long_sequences(truth, kind, seed):
    r = random.Random(seed * 7919 + 1)
    seqs = []
    for t in truth:
        if kind in ('pacbio', 'nanopore', 'fl-rna'):
            for _ in range(r.randint(2, 4)):
                s = t if kind == 'fl-rna' else t[r.randint(0, len(t) // 4):len(t) - r.randint(0, len(t) // 4)]
                if r.random() < 0.5:
                    s = rc(s)
                out = []
                for c in s:
                    x = r.random()
                    if x < 0.02:
                        continue
                    if x < 0.04:
                        out.append(r.choice('ACGT'))
                        out.append(c)
                        continue
                    out.append(r.choice('ACGT') if x < 0.06 else c)
                seqs.append(''.join(out))
        elif r.random() < 0.8:
            p, q = r.randint(0, len(t) // 3), r.randint(2 * len(t) // 3, len(t))
            s = t[p:q]
            seqs.append(rc(s) if r.random() < 0.5 else s)
    r.shuffle(seqs)
    return seqs


def run(directory, inputs, strand):
    out = os.path.join(directory, 'out')
    shutil.rmtree(out, ignore_errors=True)
    command = ['spades.py', '--rna', '-t', '1', '-o', out] + inputs + (['--ss', strand] if strand else [])
    subprocess.run(command, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    result = {name: read_fasta(os.path.join(out, name + '.fasta'))
              for name in ('transcripts', 'soft_filtered_transcripts', 'hard_filtered_transcripts', 'before_rr')}
    with open(os.path.join(out, 'spades.log')) as f:
        for line in f:
            if 'K values to be used:' in line:
                result['k'] = json.loads(line.split(':', 1)[1])
                break
    return result


def main():
    with gzip.open(sys.argv[1], 'wt') as output, tempfile.TemporaryDirectory() as directory:
        for name, profile, seed, kind in CASES:
            reads = make(seed, profile)
            write(directory, reads)
            paired = profile.get('paired', True)
            inputs = ['-1', directory + '/1.fq', '-2', directory + '/2.fq'] if paired else ['-s', directory + '/1.fq']
            strand = profile.get('ss')
            expected = run(directory, inputs, strand)
            row = {'name': name, 'paired': paired, 'ss': strand, 'r1': [p[0] for p in reads], 'r2': [p[1] for p in reads] if paired else []}
            if kind:
                long = long_sequences([s for _, s in expected['soft_filtered_transcripts']], kind, seed)
                with open(directory + '/long.fa', 'w') as f:
                    f.write(''.join('>l%d\n%s\n' % (i, s) for i, s in enumerate(long)))
                expected = run(directory, inputs + ['--' + kind, directory + '/long.fa'], strand)
                row['kind'], row['long'] = kind, long
            row.update({'k': expected['k'], 'transcripts': expected['transcripts'], 'soft': expected['soft_filtered_transcripts'],
                        'hard': expected['hard_filtered_transcripts'], 'before_rr': [s for _, s in expected['before_rr']]})
            output.write(json.dumps(row, separators=(',', ':')) + '\n')
            print(name, len(reads), len(row['transcripts']), len(row['soft']), len(row['hard']), row['k'], flush=True)


if __name__ == '__main__':
    main()
