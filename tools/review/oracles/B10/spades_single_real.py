#!/usr/bin/env python3
"""Real spades.py 3.15.5 (apt) rows for single-read repeat resolution (spades.py -s: single-read PathExtend) and for reads with N (B10 r24b, F2220-F2223).

usage:  python3 -I spades_single_real.py OUTDIR      (writes spades_r24b_single_real.jsonl and spades_r24b_nread_real.jsonl; gzip them with gzip_corpora.py)

Rows: random genomes with repeats / short loops / tandem repeats / two haplotypes; single reads (with and without --only-assembler, the latter with FASTQ qualities so that BayesHammer runs),
-1 -2 -s datasets, -k lists, --isolate, --sc, --careful; second corpus: the same with N / lowercase / IUPAC symbols and runs of N. The expected values are the FASTA records of contigs.fasta and
scaffolds.fasta (null when spades writes no scaffolds.fasta); for --careful those of the last K directory (before the separate mismatch corrector program of spades.py).
Runs that spades aborts are dropped. The seeds below reproduce the committed rows (rows with more than 40,000 read bases are left out to keep the corpora small).
"""
import json,subprocess,os,shutil,sys,random
from concurrent.futures import ThreadPoolExecutor
def rc(s): return s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
def rs(rng,n): return ''.join(rng.choice('ACGT') for _ in range(n))
def genome(rng):
    kind=rng.choice(['rep','rep','loop','tandem','tandem2','mix','hap'])
    if kind=='loop':
        r=rs(rng,rng.randint(22,90)); l=rs(rng,rng.randint(1,60))
        g=rs(rng,rng.randint(80,300))+(r+l)*rng.randint(1,4)+r+rs(rng,rng.randint(80,300))
    elif kind=='tandem':
        u=rs(rng,rng.randint(10,120)); g=rs(rng,rng.randint(60,250))+u*rng.randint(2,6)+rs(rng,rng.randint(60,250))
    elif kind=='tandem2':
        u=rs(rng,rng.randint(20,70)); v=rs(rng,rng.randint(20,70))
        g=rs(rng,150)+u*rng.randint(2,3)+rs(rng,rng.randint(30,200))+v*rng.randint(2,3)+rs(rng,120)+u+rs(rng,80)
    elif kind=='hap':
        a=rs(rng,rng.randint(300,700)); b=list(a)
        for i in range(rng.randint(1,4)): p=rng.randrange(len(b)); b[p]=rng.choice('ACGT')
        r=rs(rng,rng.randint(25,80)); g=a+r+rs(rng,100)+r+''.join(b)
    else:
        parts=[rs(rng,rng.randint(60,400))]
        reps=[rs(rng,rng.randint(22,160)) for _ in range(rng.randint(1,4))]
        for _ in range(rng.randint(2,8)):
            r=rng.choice(reps)
            if rng.random()<.25: r=rc(r)
            parts+=[r,rs(rng,rng.randint(5 if kind=='mix' else 40,300))]
        g=''.join(parts)
    return g
def reads_of(rng,g,L,cov,e,var=False):
    out=[];q=[]
    for _ in range(max(2,int(len(g)*cov/L))):
        l=L if not var else rng.randint(max(23,L//2),L)
        l=min(l,len(g))
        p=rng.randrange(0,len(g)-l+1)
        r=list(g[p:p+l]); qu=['I']*l
        for i in range(l):
            if rng.random()<e:
                r[i]=rng.choice([c for c in 'ACGT' if c!=r[i]]); qu[i]=chr(33+rng.randint(2,25))
            elif rng.random()<0.02: qu[i]=chr(33+rng.randint(10,40))
        r=''.join(r); qu=''.join(qu)
        if rng.random()<.5: r=rc(r); qu=qu[::-1]
        out.append(r); q.append(qu)
    return out,q
def readfa(p):
    out=[];cur=''
    if not os.path.exists(p): return None
    for l in open(p):
        if l.startswith('>'):
            if cur: out.append(cur)
            cur=''
        else: cur+=l.strip()
    if cur: out.append(cur)
    return out
def write(path,seqs,q=None):
    with open(path,'w') as f:
        for i,s in enumerate(seqs):
            f.write(f'@r{i}\n{s}\n+\n{q[i]}\n' if q else f'>r{i}\n{s}\n')
def case(seed,kindsel,npct=0.0,keepn=False):
    rng=random.Random(seed)
    g=genome(rng)
    L=rng.choice([36,50,70,100,100,100,125,150,160,250])
    cov=rng.choice([4,8,15,30,30,60]); e=rng.choice([0,0,0,.002,.005,.01])
    c={'seed':seed,'mode':'default','careful':False}
    if kindsel=='hammer': c['hammer']=True
    else: c['hammer']=False
    u=rng.random()
    if u<.08: c['careful']=True
    elif u<.14: c['mode']='isolate'
    elif u<.19: c['mode']='sc'
    if c['mode']=='isolate': c['hammer']=False
    k=None
    if rng.random()<.3: k=rng.choice([[21],[33],[55],[21,33],[31],[21,33,55,77]])
    c['k']=k
    var=rng.random()<.2
    if kindsel=='mixed':
        ins=rng.choice([200,300,400]); l=rng.choice([50,75,100]); pc=rng.choice([10,20,40])
        r1=[];r2=[]
        for _ in range(int(len(g)*pc/l/2)):
            if len(g)<=ins+20: break
            p=rng.randrange(0,len(g)-ins-10); I=ins+rng.randint(-8,8)
            a=list(g[p:p+l]); b=list(g[p+I-l:p+I])
            for s in (a,b):
                for i in range(len(s)):
                    if rng.random()<e: s[i]=rng.choice('ACGT')
            r1.append(''.join(a)); r2.append(rc(''.join(b)))
        if len(r1)<5: return None
        c['r1']=r1; c['r2']=r2; c['ins']=ins
        rd,q=reads_of(rng,g,rng.choice([50,100,150,250]),rng.choice([2,5,15]),e,var)
    else:
        rd,q=reads_of(rng,g,L,cov,e,var)
    c['reads']=rd
    if c['hammer']: c['quals']=q
    return c
def run(c,W):
    shutil.rmtree(W,ignore_errors=True); os.makedirs(W)
    a=['spades.py','-t','1','-m','4','-o','out','--disable-gzip-output']
    if not c['hammer'] and c['mode']!='isolate': a+=['--only-assembler']
    if c['careful']: a+=['--careful']
    if c['mode']!='default': a+=['--'+c['mode']]
    if c['k']: a+=['-k',','.join(map(str,c['k']))]
    if 'r1' in c:
        write(W+'/1.fa',c['r1']); write(W+'/2.fa',c['r2']); a+=['-1','1.fa','-2','2.fa']
    f='s.fq' if c['hammer'] else 's.fa'
    if c['reads']: write(W+'/'+f,c['reads'],c.get('quals')); a+=['-s',f]
    r=subprocess.run(a,cwd=W,capture_output=True,text=True,timeout=600)
    if r.returncode: return None
    c['contigs']=readfa(W+'/out/contigs.fasta'); c['scaffolds']=readfa(W+'/out/scaffolds.fasta')
    c['before_rr']=readfa(W+'/out/before_rr.fasta')
    if c['careful']:
        # spades.py --careful runs the separate mismatch corrector on the outputs; the port covers spades-core
        ks=sorted((int(d[1:]),d) for d in os.listdir(W+'/out') if d.startswith('K') and d[1:].isdigit())[-1][1]
        c['contigs']=readfa(W+'/out/'+ks+'/final_contigs.fasta'); c['scaffolds']=readfa(W+'/out/'+ks+'/scaffolds.fasta')
    if c['contigs'] is None: return None
    return c
def ns(rng,s,q,p):
    l=list(s)
    for i in range(len(l)):
        if rng.random()<p:
            l[i]=rng.choice(['N']*12+['n','R','Y','.'])
    if rng.random()<0.03:
        a=rng.randrange(len(l)); 
        for i in range(a,min(len(l),a+rng.randint(2,30))): l[i]='N'
    if rng.random()<0.05: l=[c.lower() for c in l]
    return ''.join(l)
def ncase(seed,kind):
    c=case(seed,'mixed' if kind=='nmix' else ('hammer' if kind=='nham' else 'asm'))
    if not c: return None
    rng=random.Random(seed*7+1)
    p=rng.choice([0.002,0.01,0.01,0.03])
    for key in ('reads','r1','r2'):
        if key in c: c[key]=[ns(rng,s,None,p) for s in c[key]]
    if c['mode']=='sc': c['mode']='default'
    return c

def generate(spec, fn):
    cases = [fn(seed, kind) for kind, start, n in spec for seed in range(start, start + n)]
    cases = [c for c in cases if c and sum(map(len, c['reads'] + c.get('r1', []) + c.get('r2', []))) <= 40000]
    with ThreadPoolExecutor(2) as ex:
        res = list(ex.map(lambda t: run(t[1], os.path.join(W, 'c%d' % t[0])), enumerate(cases)))
    out = []
    for i, c in enumerate(res):
        shutil.rmtree(os.path.join(W, 'c%d' % i), ignore_errors=True)
        if c:
            c.pop('before_rr', None)
            out.append(c)
    return out


def npe(seed, kind):
    c = ncase(seed, 'nmix')
    if c:
        c['reads'] = []
    return c


def hqmp_rows():
    """--hqmp with -s: rows with two libraries (the single reads are a library of their own)."""
    rows = []
    for seed in range(40):
        rng=random.Random(seed)
        rs=lambda n:''.join(rng.choice('ACGT') for _ in range(n))
        rep=rs(rng.randint(60,200)); g=rs(rng.randint(300,900))+rep+rs(rng.randint(300,900))+rep+rs(rng.randint(300,900))
        ins=rng.choice([600,800]); L=rng.choice([75,100])
        r1=[];r2=[]
        for _ in range(int(len(g)*rng.choice([8,15])/L/2)):
            p=rng.randrange(0,len(g)-ins); I=ins+rng.randint(-20,20); a=g[p:p+L]; b=g[p+I-L:p+I]
            r1.append(rc(a)); r2.append(b)
        s=[]
        for _ in range(int(len(g)*rng.choice([8,20])/L)):
            p=rng.randrange(0,len(g)-L); x=g[p:p+L]; s.append(x if rng.random()<.5 else rc(x))
        d=os.path.join(W,'hq'); shutil.rmtree(d,ignore_errors=True); os.makedirs(d)
        write(d+'/1.fa',r1); write(d+'/2.fa',r2); write(d+'/s.fa',s)
        r=subprocess.run(['spades.py','-t','1','--only-assembler','-o','o','--disable-gzip-output','--hqmp1-1','1.fa','--hqmp1-2','2.fa','--hqmp1-rf','-s','s.fa'],cwd=d,capture_output=True,text=True)
        if r.returncode: continue
        c=readfa(d+'/o/contigs.fasta'); sc=readfa(d+'/o/scaffolds.fasta')
        rows.append({'r1':r1,'r2':r2,'ins':ins,'reads':s,'contigs':c,'scaffolds':sc,'mode':'default','careful':False,'hammer':False,'k':None,'hq':True,'seed':seed})
    return rows


if __name__ == '__main__':
    import tempfile
    W = tempfile.mkdtemp(prefix='spades_single_')
    for name, spec, fn in (
            ('spades_r24b_single_real.jsonl', [('asm', 1000, 260), ('hammer', 3000, 80), ('mixed', 5000, 50)], case),
            ('spades_r24b_nread_real.jsonl', [('n', 7000, 110), ('n', 9000, 80), ('nmix', 8000, 40)], ncase)):
        rows = generate(spec, fn)
        if fn is ncase:
            rows += generate([('npe', 12000, 60)], npe)
        else:
            rows += hqmp_rows()
        with open(os.path.join(sys.argv[1], name), 'w') as f:
            f.writelines(json.dumps(c, separators=(',', ':')) + '\n' for c in rows)
        print(name, len(rows))
    shutil.rmtree(W, ignore_errors=True)
