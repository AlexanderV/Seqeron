import random, subprocess, os, gzip, json
random.seed(5)
res=[]
def mk(name, chroms, npeaks, w, cutoff, spread, overlap=False, tagn=60):
    d='rp/'+name; os.makedirs(d,exist_ok=True)
    reads=[]; peaks=[]
    for ch in chroms:
        pos=500
        for k in range(npeaks):
            s=pos; e=s+random.randint(80,300)
            if overlap and k%2==1: s=pos-150; 
            summit=random.randint(s+20,e-20)
            for _ in range(tagn):
                p=int(random.gauss(summit-40,spread)); reads.append((ch,max(0,p),max(0,p)+36,'+'))
                q=int(random.gauss(summit+40,spread)); reads.append((ch,max(0,q-36),max(0,q),'-'))
            # background
            for _ in range(10):
                p=random.randint(max(0,s-300),e+300); st=random.choice('+-')
                reads.append((ch,p,p+36,st))
            peaks.append((ch,s,e,'%s_peak_%d'%(ch,k)))
            pos=e+random.choice([80,400,900]) if not overlap else e+random.choice([20,60])
    random.shuffle(reads)
    open(d+'/r.bed','w').write(''.join('%s\t%d\t%d\tn\t0\t%s\n'%r for r in reads))
    open(d+'/p.bed','w').write(''.join('%s\t%d\t%d\t%s\n'%p for p in peaks))
    o=d+'/o.bed'
    r=subprocess.run(['macs3','refinepeak','-b',d+'/p.bed','-i',d+'/r.bed','-f','BED','-w',str(w),'-c',str(cutoff),'-o',o],capture_output=True,text=True)
    if r.returncode: print('FAIL',name,r.stderr[-400:]); return
    res.append({'name':name,'window':w,'cutoff':cutoff,'reads':open(d+'/r.bed').read(),'peaks':open(d+'/p.bed').read(),'output':open(o).read()})
mk('default',['chr1','chr2'],6,100,5,15)
mk('window50_cut20',['chr1'],8,50,20,10)
mk('overlapping',['chr1','chrX'],10,100,5,20,overlap=True)
mk('sparse_fail',['chr1'],5,100,5,30,tagn=3)
with gzip.open('refinepeak.jsonl.gz','wt') as f:
    for r in res: f.write(json.dumps(r)+'\n')
print(len(res)); print(open('rp/default/o.bed').read()[:300]); print(open('rp/sparse_fail/o.bed').read()[:300])
