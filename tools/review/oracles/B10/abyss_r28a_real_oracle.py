#!/usr/bin/env python3
"""Real-binary oracle for R28a (F2620..): apt abyss 2.3.7 abyss-bloom-dbg, abyss-rresolver-short, and abyss-pe with B=, cs=1, aligner=kaligner / bwamem.
Usage: python3 -I abyss_r28a_real_oracle.py OUT.jsonl   (needs apt abyss 2.3.7 and bwa; fixed seeds). The test corpus is OUT.jsonl gzipped with -n."""
import glob, json, os, random, shutil, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from abyss_pe_real_oracle import library, library2

rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def cases(mode, ci, seed):
    rng=random.Random(seed*7919+ci)
    params,r1,r2,se=(library if ci%2 else library2)(ci,seed)
    params=dict(params)
    if params.get('graph')=='asqg': params['graph']='gfa2'
    for x in ('a','b','p','d','G','e','E','c','t','kc','m'): params.pop(x,None)
    if mode in ('cs','kaligner','bwamem'):
        if mode=='cs': params['cs']=1
        else: params['aligner']=mode
        params.pop('ss',None)
    if mode=='bloom':
        params['B']=rng.choice(['10M','10M','100M','1M','300k'])
        if rng.random()<.3: params['H']=rng.choice([1,2,3,7])
        if rng.random()<.3: params['kc']=rng.choice([3,4])
        if rng.random()<.2: params['t']=rng.choice([0,10,100])
        if rng.random()<.1: params['K']=params['k']//3
        if rng.random()<.2: params['ss']=1
    return params,r1,r2,se
def real(d, params, extra):
    args=[f'{k}={v}' for k,v in params.items()]
    env=dict(os.environ,OMPI_ALLOW_RUN_AS_ROOT='1',OMPI_ALLOW_RUN_AS_ROOT_CONFIRM='1')
    cmd=['abyss-pe','-C',d+'/r','name=x','j=1','lib=pe1','pe1=../p1.fa ../p2.fa']+extra+args+(['contigs','contigs-graph'] if 'cs' in params else ['scaffolds','scaffolds-graph','stats'])
    return subprocess.run(cmd,capture_output=True,text=True,timeout=900,env=env)
def outputs(d):
    out={}
    for p in glob.glob(d+'/*'):
        n=os.path.basename(p)
        if os.path.islink(p) or n.endswith(('.sam.gz','.amb','.ann','.bwt','.pac','.sa')) or n.endswith('.time') or n=='db.txt' or n=='name.txt': continue
        out[n]=open(p,errors='replace').read()
    return out
def outputs(d):
    out = {}
    for p in glob.glob(d + '/*'):
        n = os.path.basename(p)
        if os.path.islink(p) or n.endswith(('.sam.gz', '.amb', '.ann', '.bwt', '.pac', '.sa', '.time')) or n in ('db.txt', 'name.txt'): continue
        out[n] = open(p, errors='replace').read()
    return out


def pe_row(mode, ci, seed):
    params, r1, r2, se = cases(mode, ci, seed)
    d = tempfile.mkdtemp(); os.mkdir(d + '/r')
    for j, rs in enumerate((r1, r2)):
        open(f'{d}/p{j+1}.fa', 'w').write(''.join(f'>q{i}/{j+1}\n{r}\n' for i, r in enumerate(rs)))
    extra = []
    if se:
        open(f'{d}/se.fa', 'w').write(''.join(f'>s{i}\n{r}\n' for i, r in enumerate(se))); extra.append('se=../se.fa')
    a = real(d, params, extra)
    row = {'kind': 'pe', 'mode': mode, 'case': ci, 'seed': seed, 'params': params, 'r1': r1, 'r2': r2, 'se': se, 'error': a.returncode != 0,
           'files': {} if a.returncode else outputs(d + '/r')}
    shutil.rmtree(d)
    return row


def run(cmd, d):
    env = dict(os.environ, PATH='/usr/lib/abyss:' + os.environ['PATH'])
    return subprocess.run(cmd, shell=True, cwd=d, env=env, capture_output=True, text=True, timeout=900)


def bloom_row(ci, seed):
    rng = random.Random(seed * 1000 + ci)
    params, r1, r2, se = (library if ci % 2 else library2)(ci, seed)
    k = params['k']
    d = tempfile.mkdtemp(); reads = []
    fq = ci % 3 == 0
    text = []
    for j, rs in enumerate((r1[::1], r2[::1])):
        rows = []
        for i, r in enumerate(rs):
            if rng.random() < .02: p = rng.randrange(len(r)); r = r[:p] + 'N' + r[p+1:]
            if rng.random() < .03: m = rng.randint(1, 20); r = r[:m].lower() + r[m:]
            name, un = f'r{i}/{j+1}', rng.random() < .02
            q = ''.join(rng.choice('#$%IIIIIIIIIIIIIIIIIII') if (x < 6 or x > len(r) - 6) else 'I' for x in range(len(r))) if fq else None
            rows.append([name, r, q, un])
        reads.append(rows)
        with open(f'{d}/p{j+1}', 'w') as o:
            for name, r, q, un in rows:
                head = name[:-2] + f' {j+1}:Y:0:A' if un else name
                if un: rows[rows.index([name, r, q, un])] = [name[:-2], r, q, un]
                o.write(f'@{head}\n{r}\n+\n{q}\n' if fq else f'>{head}\n{r}\n')
    bloom = ['10M', '1M', '50k', '200k'][ci % 4]
    h, kc, t, K, q = [4, 4, 1, 2, 7][ci % 5], [2, 2, 1, 3][ci // 2 % 4], [None, None, 0, 5, 100][ci % 5], k // 3 if ci % 7 == 3 else 0, [3, 3, 10][ci % 3]
    a = run(f'abyss-bloom-dbg -k{k} -q{q} -b{bloom} -H{h} --kc={kc} -j1' + ('' if t is None else f' -t{t}') + (f' -K{K}' if K else '') + ' p1 p2', d)
    shutil.rmtree(d)
    assert a.returncode == 0, a.stderr
    return {'kind': 'bloom', 'k': k, 'bloom': bloom, 'h': h, 'kc': kc, 't': t, 'K': K, 'q': q, 'reads': reads[0] + reads[1], 'out': a.stdout}


def genome(rng):
    L=rng.randint(3000,9000); G=[rng.choice('ACGT') for _ in range(L)]
    k=rng.choice([21,25,31,33])
    for _ in range(rng.randint(2,9)):
        r=rng.randint(max(k-8,10),k+45); a=rng.randrange(0,L-r); unit=G[a:a+r]
        for _ in range(rng.randint(1,4)):
            b=rng.randrange(0,L-r); G[b:b+r]=unit if rng.random()<.7 else list(rc(''.join(unit)))
    return ''.join(G),k
def rr_row(ci, seed):
    rng=random.Random(seed*1000+ci); G,k=genome(rng)
    rl=rng.choice([rng.randint(k+25,150),100,125]); err=rng.choice([0,0,0.002,0.008]); step=rng.choice([1,2,3,4,6])
    mixed=rng.random()<.3
    d = tempfile.mkdtemp()
    ins=rng.randint(max(250,2*rl+10),500)
    rs=[[],[]]
    for i in range(0,len(G)-ins,step):
        f=G[i:i+ins]
        l=rl if not mixed else rng.choice([rl,rl,rl-1,rl-2,rl-20,rl-21])
        a,b=f[:l],rc(f)[:l]
        a,b=[''.join(rng.choice('ACGT') if rng.random()<err else x for x in s) for s in (a,b)]
        if rng.random()<.5:a,b=b,a
        rs[0].append(a);rs[1].append(b)
    for j in range(2):
        open(f'{d}/p{j+1}.fa', 'w').write(''.join(f'>r{i}/{j+1}\n{r}\n' for i, r in enumerate(rs[j])))
    bloom=rng.choice(['10M','10M','1M','100k','30k'])
    a = run(f'abyss-bloom-dbg -k{k} -q3 -b10M -H4 -j1 p1.fa p2.fa >x-1.fa && AdjList -k{k} -m0 --dot x-1.fa >x-1.dot', d)
    assert a.returncode == 0, a.stderr
    os.mkdir(d + '/a')
    a = run(f'abyss-rresolver-short -b{bloom} -f0.8 -j1 -k{k} -h a/x --dot -c a/c.fa -g a/g.dot x-1.fa x-1.dot p1.fa p2.fa', d)
    assert a.returncode == 0, a.stderr
    row = {'kind': 'rr', 'k': k, 'bloom': bloom, 'contigs': open(d + '/x-1.fa').read(), 'graph': open(d + '/x-1.dot').read(), 'reads': rs,
           'files': {os.path.basename(p): open(p).read() for p in glob.glob(d + '/a/*')}}
    shutil.rmtree(d)
    return row


if __name__ == '__main__':
    os.environ.setdefault('OMPI_ALLOW_RUN_AS_ROOT', '1')
    rows = [bloom_row(ci, 7) for ci in range(14)] + [rr_row(ci, 3) for ci in range(14)]
    for mode, seed, cis in (('bloom', 5, range(0, 7)), ('cs', 9, (0, 1, 2, 4, 7, 14)), ('kaligner', 9, range(0, 5)), ('bwamem', 9, range(0, 4))):
        rows += [pe_row(mode, ci, seed) for ci in cis]
    with open(sys.argv[1], 'w') as f:
        for r in rows: f.write(json.dumps(r, separators=(',', ':')) + '\n')
