import sys, os, subprocess, random, collections
from gen import *
H=os.environ['P24_DRIVER']
lo,hi=int(sys.argv[1]),int(sys.argv[2]); os.makedirs('s',exist_ok=True)
ok=bad=0; lines=0
for seed in range(lo,hi):
    rnd=random.Random(seed*19)
    d=os.path.abspath(f's/{seed}'); genomes=make(seed+300,d)
    sk=rnd.choice([21,31,33,55]); ns=rnd.choice([1,2,3,5]); minlen=rnd.choice([sk,100,300]); frag=rnd.choice([150,500,1000,10000]); k=rnd.choice([21,33,55])
    samples=[]
    for s in range(ns):
        c=collections.Counter()
        for gi,(g_,cov,circ) in enumerate(genomes):
            depth=rnd.choice([0,1,3,20,70,70000 if seed%5==0 else 9])
            if depth==0: continue
            seq=g_+g_[:600] if circ else g_
            # part of each genome is missing from the sample: low earmark shares
            cut=rnd.randrange(len(seq)) if rnd.random()<.4 else len(seq)
            for i in range(cut-sk+1):
                if rnd.random()<0.02: continue
                m=seq[i:i+sk]; m=min(m,rc(m)); c[m]+=max(1,int(depth*rnd.uniform(.5,1.6)))
        open(f'{d}/sample{s}.txt','w').write(''.join(f'{a} {b}\n' for a,b in c.items()))
        samples.append(f'{d}/sample{s}.txt')
    prefix=f'{d}/mult'
    cmd=f'series {d}/my {k} {d}/r1.fq {d}/r2.fq {sk} {ns} {minlen} {frag} {prefix} '+' '.join(samples)
    open(f'{d}/c','w').write(cmd+'\n')
    subprocess.run(['dotnet',H,f'{d}/c'],capture_output=True)          # writes .kmm/.bpr
    os.makedirs(f'{d}/refout',exist_ok=True)
    open(f'{d}/s.yaml','w').write(f'k: {sk}\nsample_cnt: {ns}\nkmer_mult: {prefix}\nbin: b\nbin_prof: {d}/none\nmin_len: {minlen}\nedges_sqn: {d}/refout/edges_sqn\nedges_mpl: {d}/refout/edges_mpl\nedge_fragments_mpl: {d}/refout/edge_fragments_mpl\nfrag_size: {frag}\n')
    code=spades(d,['--meta','-1',f'{d}/r1.fq','-2',f'{d}/r2.fq','-k',str(k),'--series-analysis',f'{d}/s.yaml'],f'{d}/ref')
    out=subprocess.run(['dotnet',H,f'{d}/c'],capture_output=True,text=True).stdout
    if code!=0: print('ref failed',seed,code); bad+=1; continue
    diffs=[n for n in ('edges_sqn','edges_mpl','edge_fragments_mpl') if not os.path.exists(f'{d}/my/{n}') or open(f'{d}/my/{n}','rb').read()!=open(f'{d}/refout/{n}','rb').read()]
    lines+=sum(1 for n in ('edges_mpl','edge_fragments_mpl') for _ in open(f'{d}/refout/{n}'))
    if diffs: bad+=1; print('DIFF',seed,k,sk,ns,minlen,frag,diffs,out[:300])
    else: ok+=1
print('same',ok,'different',bad,'profile lines',lines)
