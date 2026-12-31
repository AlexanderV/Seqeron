import random, sys, os, subprocess, shutil
def rc(s): return s[::-1].translate(str.maketrans('ACGT','TGCA'))
def g(rnd,n): return ''.join(rnd.choice('ACGT') for _ in range(n))
def make(seed, d):
    rnd=random.Random(seed)
    R=[g(rnd,rnd.choice([60,150,400])) for _ in range(3)]
    def mosaic(total):
        s=''
        while len(s)<total:
            s+=g(rnd,rnd.randint(200,3000))
            if rnd.random()<.6: s+=rnd.choice(R)
        return s
    genomes=[(mosaic(rnd.randint(4000,20000)), rnd.choice([10,25,40]), False)]
    for _ in range(rnd.randint(1,3)):
        genomes.append((mosaic(rnd.randint(1200,6000)), rnd.choice([30,80,200,400]), rnd.random()<.8))
    err=rnd.choice([0,0.002,0.01])
    pairs=[]
    for seq,cov,circ in genomes:
        s=seq+seq[:600] if circ else seq
        for _ in range(int(len(seq)*cov/200)):
            i=rnd.randrange(len(s)-350); f=s[i:i+rnd.randint(280,340)]
            if rnd.random()<.5: f=rc(f)
            a,b=f[:100],rc(f[-100:])
            def mut(x): return ''.join(rnd.choice('ACGT') if rnd.random()<err else c for c in x)
            pairs.append((mut(a),mut(b)))
    rnd.shuffle(pairs)
    os.makedirs(d,exist_ok=True)
    for j,n in enumerate(('r1.fq','r2.fq')):
        with open(f'{d}/{n}','w') as o:
            for i,p in enumerate(pairs): o.write(f'@r{i}\n{p[j]}\n+\n{"I"*100}\n')
    return genomes
def records(p):
    if not os.path.exists(p): return None
    out=[];n=None;s=[]
    for l in open(p):
        l=l.rstrip('\n')
        if l.startswith('>'):
            if n is not None: out.append((n,''.join(s)))
            n=l[1:];s=[]
        else:s.append(l)
    if n is not None: out.append((n,''.join(s)))
    return out
def spades(d, args, out):
    shutil.rmtree(out,ignore_errors=True)
    return subprocess.run(['spades.py','--only-assembler','-t','1','-o',out]+args,capture_output=True,timeout=600).returncode
