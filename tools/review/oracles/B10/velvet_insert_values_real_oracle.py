#!/usr/bin/env python3
"""Real velveth / velvetg 1.2.10 (distro package) rows for the insert-length values of run2.c (F6100-F6103).

sd_only: -ins_length_sd without -ins_length on inputs where no pair lies on one node (the deviation is then kept and used).
zero: 0 and values below 10 for -ins_length[2][_sd] (deviation 0: NaN connection distances -> INT64_MIN in the x86-64 binary).
long: -ins_length_long[_sd] values velvetg does not sign-check.
Every row is the binary's contigs.fa (canonical orientation); each input is run twice and must give the same output.

Usage: velvet_insert_values_real_oracle.py > rows.jsonl   (gzip -n into tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/velvet_insert_values_f6100_real.jsonl.gz)
"""
import json, os, random, subprocess, sys, tempfile

RC=str.maketrans('ACGTNacgtn','TGCANtgcan')
def rc(s): return s[::-1].translate(RC)
def key(cs): return sorted((c if c.upper()<=rc(c).upper() else rc(c) for c in cs), key=lambda x:(x.upper(),x))
def sq(R,n): return ''.join(R.choice('ACGT') for _ in range(n))
def velvet(k,libs,opts,mate=(False,False),long=None):
    with tempfile.TemporaryDirectory(dir=None) as d:
        a=['velveth',d+'/a',str(k)]
        for i,reads in enumerate(libs):
            p=f'{d}/r{i}.fa'
            open(p,'w').write(''.join(f'>r{j}\n{r}\n' for j,r in enumerate(reads)))
            kind='-shortPaired'+('' if i==0 else '2')
            a+=['-fasta',kind,p]
        if long is not None:
            p=d+'/long.fa'; open(p,'w').write(''.join(f'>l{j}\n{r}\n' for j,r in enumerate(long))); a+=['-fasta','-longPaired',p]
        subprocess.run(a,check=True,capture_output=True)
        opts=opts+(['-shortMatePaired','yes'] if mate[0] else [])+(['-shortMatePaired2','yes'] if mate[1] else [])
        r=subprocess.run(['velvetg',d+'/a']+opts,capture_output=True,text=True)
        if r.returncode: return ('rc',r.returncode,r.stdout[-300:])
        out,cur=[],None
        for line in open(d+'/a/contigs.fa'):
            if line[0]=='>':
                if cur is not None: out.append(cur)
                cur=''
            else: cur+=line.strip()
        if cur is not None: out.append(cur)
        return key(out)
def repeatcase(R):
    k=R.choice([15,17,21,25])
    reps=[sq(R,R.randint(k+5,90)) for _ in range(R.randint(1,3))]
    g=sq(R,R.randint(60,250))
    for i in range(R.randint(2,7)): g+=R.choice(reps)+sq(R,R.randint(60,250))
    rl=R.choice([36,50]); cov=R.choice([20,40])
    ins=R.randint(180,500)
    reads=[]
    for _ in range(int(len(g)*cov/rl/2)):
        fl=min(len(g),max(rl+5,int(R.gauss(ins,ins*.05))))
        p=R.randrange(len(g)-fl+1); f=g[p:p+fl]
        if R.random()<.5: f=rc(f)
        reads+=[f[:rl],rc(f)[:rl]]
    exp=round(cov*(rl-k+1)/rl,1)
    return dict(k=k,reads1=reads,exp=exp,trueins=ins),g


def sd_only(seed):
    R=random.Random(seed); c,g=repeatcase(R); c.pop('trueins')
    if R.random()<.7:
        rs=c['reads1']; keep=[]
        for i in range(0,len(rs),2):
            a,b=rs[i],rs[i+1]
            pa=g.find(a) if g.find(a)>=0 else g.find(rc(a)); pb=g.find(b) if g.find(b)>=0 else g.find(rc(b))
            if abs(pa-pb)>R.choice([150,250,320]) or R.random()<.02: keep+=[a,b]
        c['reads1']=keep
    c['sd1']=R.choice([1,20,50,150,500,3000])
    return c


def zero(seed):
    R=random.Random(seed*7+1); c,g=repeatcase(R); ti=c.pop('trueins')
    two=R.random()<.35
    def val(): return R.choice([(0,None),(0,0),(ti,0),(5,None),(9,None),(None,0),(None,None),(ti,None),(0,30),(1,1),(ti,1)])
    ins,sd=val(); c.update(ins1=ins,sd1=sd)
    rs=c['reads1']; half=len(rs)//4*2
    if two:
        ins2,sd2=val(); c.update(ins2=ins2,sd2=sd2); c['reads1']=rs[:half]; c['reads2']=rs[half:]
    return c


def long(seed):
    R=random.Random(seed*13+5); c,g=repeatcase(R); ti=c.pop('trueins')
    rs=c['reads1']
    longmode=R.random()<.5
    def val(): return R.choice([(0,None),(ti,0),(5,None),(None,0),(None,30),(ti,None),(ti,1)])
    c['ins1'],c['sd1']=val()
    assert longmode
    L=[]
    for i in range(int(len(g)*6/500)):
        fl=min(len(g),max(260,int(R.gauss(600,30)))); p=R.randrange(len(g)-fl+1); f=g[p:p+fl]
        L+=[f[:R.randint(150,250)],rc(f)[:R.randint(150,250)]]
    c['readsL']=L
    c['insL'],c['sdL']=R.choice([(None,None),(None,0),(None,40),(600,None),(600,0),(0,None),(0,0),(5,None),(-1,None),(-5,None),(-5,-3),(600,-3),(None,-1)])
    return c


OPTIONS=(('ins1','-ins_length'),('sd1','-ins_length_sd'),('ins2','-ins_length2'),('sd2','-ins_length2_sd'),('insL','-ins_length_long'),('sdL','-ins_length_long_sd'))


def row(name, c, without=()):
    opts=['-exp_cov',str(c['exp'])]
    for key_,flag in OPTIONS:
        if c.get(key_) is not None and key_ not in without: opts+=[flag,str(c[key_])]
    libs=[c['reads1']]+([c['reads2']] if 'reads2' in c else [])
    v=velvet(c['k'],libs,opts,long=c.get('readsL'))
    assert v==velvet(c['k'],libs,opts,long=c.get('readsL')), name
    c={k:x for k,x in c.items() if x is not None}
    return dict(c,name=name,velvet=v)


SD_ONLY = (183, 219, 222, 298, 259, 248)
ZERO = (1052, 1030, 1262, 1131, 963, 784, 503, 1020, 881)
LONG = (238, 1354, 1376)


def zero_single(limit=2):
    """The two smallest -ins_length 0 single-library inputs among the first 60 seeds."""
    found = [(len(json.dumps(zero(s))), s) for s in range(60)]
    return [s for _, s in sorted(found) if zero(s).get('ins1') == 0 and 'reads2' not in zero(s)][:limit]


if __name__ == '__main__':
    rows = [row(f'sd_only_{s}', sd_only(s)) for s in SD_ONLY]
    for r, s in zip(rows, SD_ONLY):
        r['without_sd'] = row('x', sd_only(s), without=('sd1',))['velvet']
        assert r['without_sd'] != r['velvet'], s
    rows += [row(f'zero_{s}', zero(s)) for s in list(ZERO) + zero_single()]
    rows += [row(f'long_{s}', long(s)) for s in LONG]
    for r in rows:
        print(json.dumps(r, separators=(',', ':')))
