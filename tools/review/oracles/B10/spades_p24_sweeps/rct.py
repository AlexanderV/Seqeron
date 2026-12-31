import sys, os, subprocess, random
from gen import *
H=os.environ['P24_DRIVER']
lo,hi=int(sys.argv[1]),int(sys.argv[2]); os.makedirs('c',exist_ok=True)
cmds=[];cases=[]
for seed in range(lo,hi):
    rnd=random.Random(seed*17)
    d=f'c/{seed}'; make(seed+900,d)
    ks=rnd.choice(['21','33','21,33','21,33,55','55'])
    thr=rnd.choice([1,2,3,5,8,12,20,30,45,100])
    mode,flags=rnd.choice([('Default',[]),('Default',[]),('Meta',['--meta']),('Isolate',['--isolate']),('SingleCell',['--sc'])])
    paired = mode=='Meta' or rnd.random()<0.7
    ref=f'{d}/ref'
    code=(0 if os.path.exists(ref+'/contigs.fasta') else 2) if os.environ.get('REUSE') else spades(d,flags+(['-1',f'{d}/r1.fq','-2',f'{d}/r2.fq'] if paired else ['-s',f'{d}/r1.fq'])+['-k',ks,'--read-cov-threshold',str(thr)],ref)
    cmds.append(f'{d}/my {mode} {ks} - {thr} {d}/r1.fq {d}/r2.fq' if paired else f'{d}/my {mode} {ks} - {thr} {d}/r1.fq -')
    cases.append((seed,mode,ks,thr,paired,ref,f'{d}/my',code))
open(f'c/cmds{lo}','w').write('\n'.join(cmds)+'\n')
subprocess.run(['dotnet',H,f'c/cmds{lo}'],stdout=open(f'c/log{lo}','w'))
ok=bad=0; counts={}
names=['contigs.fasta','scaffolds.fasta','contigs.paths','scaffolds.paths','before_rr.fasta','assembly_graph.fastg','assembly_graph_with_scaffolds.gfa','assembly_graph_after_simplification.gfa','first_pe_contigs.fasta','strain_graph.gfa']
changed=0
for seed,mode,ks,thr,paired,ref,my,code in cases:
    err=os.path.exists(my+'/error.txt')
    if code!=0 or err:
        if code!=0 and err: ok+=1; counts['bothfail']=counts.get('bothfail',0)+1
        else: bad+=1; print('DIFF status',seed,mode,ks,thr,paired,code,err and open(my+'/error.txt').read()[:150])
        continue
    diffs=[]
    for n in names:
        a=os.path.exists(f'{ref}/{n}'); b=os.path.exists(f'{my}/{n}')
        if a!=b: diffs.append((n,'exists',a,b)); continue
        if a:
            counts[n]=counts.get(n,0)+1
            if open(f'{ref}/{n}','rb').read()!=open(f'{my}/{n}','rb').read(): diffs.append(n)
    if diffs: bad+=1; print('DIFF',seed,mode,ks,thr,paired,diffs)
    else: ok+=1
print('same',ok,'different',bad,counts)
