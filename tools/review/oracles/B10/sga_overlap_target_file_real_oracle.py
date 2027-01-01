#!/usr/bin/env python3
"""Real `sga overlap -f TARGETS` (SGA 0.10.15, apt `sga`) rows for F6106: the ASQG text of the queries READSFILE searched in the index of TARGETS
(`sga index t.fa; sga overlap -m M [-e E] [-x] -f t.fa r.fa`). A row with `abort` is a run that stops with "Please run sga rmdup before sga overlap".

Usage: python3 sga_overlap_target_file_real_oracle.py > rows.jsonl   (gzip -n into TestData/Assembly/sga_overlap_target_file_real_oracle.jsonl.gz)"""
import gzip, json, random, subprocess, tempfile

RC=str.maketrans('ACGT','TGCA')
def rc(s): return s[::-1].translate(RC)
def case(seed):
    R=random.Random(seed)
    g=''.join(R.choice('ACGT') for _ in range(R.randint(80,300)))
    if R.random()<.5:
        u=g[:R.randint(20,60)]; g=g+u+''.join(R.choice('ACGT') for _ in range(40))+u
    if R.random()<.15: g=g+'ACGT'*15
    m=R.choice([15,20,30])
    e=R.choice([0,0,0,.05,.1]); x=R.random()<.3
    def rd(L=None):
        L=L or R.choice([40,50,50,60])
        p=R.randrange(max(1,len(g)-L+1)); s=g[p:p+L]
        if R.random()<.5: s=rc(s)
        if e and R.random()<.4:
            i=R.randrange(len(s)); s=s[:i]+R.choice('ACGT')+s[i+1:]
        if R.random()<.1: s=s[:R.randint(10,len(s))]
        return s
    q=[rd() for _ in range(R.randint(1,14))]
    t=[rd(R.choice([40,50,60,90,120])) for _ in range(R.randint(1,14))]
    if R.random()<.3: t+= [q[0]]
    if R.random()<.2: t+= [t[0], rc(t[0])]
    if R.random()<.2: q+= [q[0]]
    reads=[[f'r{i}',s] for i,s in enumerate(q)]
    share=R.random()<.2
    targets=[[(f'r{i}' if share else f't{i}'),s] for i,s in enumerate(t)]
    return dict(m=m,e=e,x=x,reads=reads,targets=targets)
def sga(c):
    with tempfile.TemporaryDirectory() as d:
        for n,k in (('r.fa','reads'),('t.fa','targets')):
            open(f'{d}/{n}','w').write(''.join(f'>{i}\n{s}\n' for i,s in c[k]))
        subprocess.run(['sga','index','t.fa'],cwd=d,check=True,capture_output=True)
        a=['sga','overlap','-m',str(c['m']),'-f','t.fa']
        if c['e']: a+=['-e',str(c['e'])]
        if c['x']: a+=['-x']
        p=subprocess.run(a+['r.fa'],cwd=d,capture_output=True,text=True)
        if p.returncode: return None
        return gzip.open(f'{d}/r.t.asqg.gz','rt').read()


def main():
    kept = {'ok': 0, 'abort': 0, 'dup': 0}
    for seed in range(2000):
        c = case(seed)
        v = sga(c)
        if v is None:
            kind = 'abort'
        else:
            eds = [x for x in v.split('\n') if x.startswith('ED')]
            if not eds:
                continue
            kind = 'dup' if len(eds) != len(set(eds)) else 'ok'
        if kept[kind] >= {'ok': 24, 'abort': 3, 'dup': 12}[kind]:
            continue
        kept[kind] += 1
        print(json.dumps(dict(c, seed=seed, abort=True) if v is None else dict(c, seed=seed, asqg=v), separators=(',', ':')))


if __name__ == '__main__':
    main()
