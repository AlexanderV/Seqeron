#!/usr/bin/env python3
"""Oracle for spades.py --iontorrent (SPAdes 3.15.5, apt package): IonTorrent-like read simulator, a driver for
/usr/libexec/spades/spades-ionhammer, and the reference assemblies (--iontorrent --only-assembler).
Usage: iontorrent_real_oracle.py <out dir>. Writes <out>/{se,pe}/<seed>/ with the reads and the reference output in o/.
Compare with AssembleDeBruijnSpades(reads, new[] {21, 33, 55}, outputFiles: true).SpadesFiles.Files["contigs.fasta"].
The reference result is deterministic only with one thread (-t 1, max_nthreads 1)."""
import random,sys,os,shutil,subprocess,itertools
def rc(s): return s[::-1].translate(str.maketrans('ACGTN','TGCAN'))
def genome(r,n,repeats=2):
    g=''.join(r.choice('ACGT') for _ in range(n))
    # homopolymer stretches
    g=list(g)
    for _ in range(n//150):
        p=r.randrange(n); c=r.choice('ACGT'); L=r.randint(3,9)
        g[p:p+L]=c*L
    g=''.join(g[:n])
    for _ in range(repeats):
        L=r.randint(30,200); a=r.randrange(0,n-L); b=r.randrange(0,n-L)
        g=g[:b]+g[a:a+L]+g[b+L:]
    return g
def ionerr(r,s,rate,sub,nrate):
    out=[]; q=[]
    for c,grp in itertools.groupby(s):
        L=len(list(grp)); L0=L
        p=rate*(0.3+0.5*L*L/2)
        if r.random()<p:
            d=r.choice([-1,1]) if r.random()<0.9 else r.choice([-2,2,3])
            L=max(0,L+d)
        for i in range(L):
            b=c
            if r.random()<sub: b=r.choice('ACGT')
            if r.random()<nrate: b='N'
            out.append(b)
            base=30-3*L0 + r.randint(-4,6)
            if L!=L0: base-=r.randint(0,10)
            q.append(chr(33+max(2,min(40,base))))
        if r.random()<rate*0.05:
            out.append(r.choice('ACGT')); q.append(chr(33+r.randint(2,20)))
    return ''.join(out),''.join(q)
def reads(r,g,cov,rlen,rate,sub,nrate,var=True):
    n=int(cov*len(g)/rlen); res=[]
    for i in range(n):
        L=max(1,int(r.gauss(rlen,rlen*0.2))) if var else rlen
        p=r.randrange(0,max(1,len(g)-L+1)); s=g[p:p+L]
        if r.random()<0.5: s=rc(s)
        s,q=ionerr(r,s,rate,sub,nrate)
        if not s: continue
        res.append((s,q))
    return res
def fastq(path,rs,prefix='r'):
    with open(path,'w') as f:
        for i,(s,q) in enumerate(rs): f.write('@%s%d\n%s\n+\n%s\n'%(prefix,i,s,q))

def pairs(r,g,cov,rlen,rate):
    a=[];b=[]
    for i in range(int(cov*len(g)/(2*rlen))):
        ins=max(rlen,int(r.gauss(rlen*2.5,rlen*0.2))); ins=min(ins,len(g))
        p=r.randrange(0,len(g)-ins+1); f=g[p:p+ins]
        if r.random()<0.5: f=rc(f)
        x=ionerr(r,f[:rlen],rate,0.001,0); y=ionerr(r,rc(f)[:rlen],rate,0.001,0)
        a.append(x); b.append(y)
    return a,b
def run_ih(d,libs,extra={}):
    # libs: list of dicts {"left":[..],"right":[..],"single":[..]}
    os.makedirs(d+'/tmp',exist_ok=True); os.makedirs(d+'/out',exist_ok=True)
    y=''
    for L in libs:
        if L.get('left'):
            y+='- type: paired-end\n  orientation: fr\n  left reads:\n'+''.join('  - "%s"\n'%x for x in L['left'])+'  right reads:\n'+''.join('  - "%s"\n'%x for x in L['right'])
            if L.get('single'): y+='  single reads:\n'+''.join('  - "%s"\n'%x for x in L['single'])
        else: y+='- type: single\n  single reads:\n'+''.join('  - "%s"\n'%x for x in L['single'])
    open(d+'/ds.yaml','w').write(y)
    cfg=dict(dataset=d+'/ds.yaml',working_dir=d+'/tmp',output_dir=d+'/out',hard_memory_limit=8,max_nthreads=1,kmer_qual_threshold='1e-24',center_qual_threshold='1e-24',delta_score_threshold=10.0,keep_uncorrected_ends='true',tau=1,debug_mode='false',start_stage='count')
    cfg.update(extra)
    open(d+'/ih.cfg','w').write(''.join('%s: %s\n'%kv for kv in cfg.items()))
    p=subprocess.run(['/usr/libexec/spades/spades-ionhammer',d+'/ih.cfg'],capture_output=True,text=True,timeout=300)
    return p

def assemble(d,args):
    shutil.rmtree(d+'/o',ignore_errors=True)
    return subprocess.run(['spades.py','--iontorrent','--only-assembler']+args+['-o',d+'/o','-t','1','-m','8'],capture_output=True,timeout=600).returncode

if __name__=='__main__':
    out=os.path.abspath(sys.argv[1])
    for seed in range(24):
        r=random.Random(100+seed); g=genome(r,r.randint(600,4000)); d=f'{out}/se/{seed}'; os.makedirs(d,exist_ok=True)
        rlen=r.choice([80,120,200,300]); cov=r.choice([15,30,60]); rate=r.choice([0.0,0.003,0.01])
        fastq(d+'/r.fastq',reads(r,g,cov,rlen,rate,0.001,0)); print('se',seed,assemble(d,['-s',d+'/r.fastq']))
    for seed in range(12):
        r=random.Random(700+seed); g=genome(r,r.randint(1500,5000),repeats=3); d=f'{out}/pe/{seed}'; os.makedirs(d,exist_ok=True)
        a,b=pairs(r,g,r.choice([30,60]),r.choice([100,150,200]),r.choice([0.0,0.003,0.008]))
        fastq(d+'/r1.fastq',a); fastq(d+'/r2.fastq',b); print('pe',seed,assemble(d,['-1',d+'/r1.fastq','-2',d+'/r2.fastq']))
