import sys, os, subprocess, random, shutil
from gen import *
H=os.environ['P24_DRIVER']
def perturb(rnd, gfa):
    lines=open(gfa).read().split('\n'); out=[]
    for l in lines:
        if l.startswith('L') and rnd.random()<0.08: continue
        if l.startswith('S') and rnd.random()<0.2:
            f=l.split('\t'); f=[x if not x.startswith('KC:') else 'KC:i:%d'%int(int(x[5:])*rnd.choice([0.02,0.3,3])) for x in f]; l='\t'.join(f)
        out.append(l)
    return '\n'.join(out)
os.makedirs('g',exist_ok=True)
lo,hi=int(sys.argv[1]),int(sys.argv[2])
cmds=[]; cases=[]
for seed in range(lo,hi):
    rnd=random.Random(seed*7)
    d=f'g/{seed}'; make(seed,d)
    k=rnd.choice([21,33,55])
    src=rnd.choice(['--meta','--isolate','--meta','--sc'])
    if spades(d,[src,'-1',f'{d}/r1.fq','-2',f'{d}/r2.fq','-k',str(k)],f'{d}/src')!=0: continue
    gfa=f'{d}/src/assembly_graph_with_scaffolds.gfa'
    if rnd.random()<0.35:
        open(f'{d}/graph.gfa','w').write(perturb(rnd,gfa)); gfa=f'{d}/graph.gfa'
    paired = True
    for mode,flag in (('MetaPlasmid','--metaplasmid'),('MetaViral','--metaviral')):
        ref=f'{d}/ref_{mode}'
        code=spades(d,[flag,'-1',f'{d}/r1.fq','-2',f'{d}/r2.fq','-k',str(k),'--assembly-graph',gfa],ref)
        shutil.rmtree(f'{d}/my_{mode}',ignore_errors=True)      # the driver writes no file for an empty result
        cmds.append(f'{d}/my_{mode} {mode} {k} {gfa} 0 {d}/r1.fq {d}/r2.fq')
        cases.append((seed,mode,ref,f'{d}/my_{mode}',code))
open(f'g/cmds{lo}','w').write('\n'.join(cmds)+'\n')
subprocess.run(['dotnet',H,f'g/cmds{lo}'],stdout=open(f'g/log{lo}','w'))
ok=bad=0; nonempty=0
for seed,mode,ref,my,code in cases:
    a=records(ref+'/contigs.fasta'); b=records(my+'/contigs.fasta')
    err=os.path.exists(my+'/error.txt')
    if code!=0 or err:
        if code!=0 and err: ok+=1
        else: bad+=1; print('DIFF status',seed,mode,code,err)
        continue
    if sorted(a or [])==sorted(b or []): ok+=1; nonempty+=bool(a)
    else:
        # classify: does the same data differ without the graph too?
        d=f'g/{seed}'; flag='--'+mode.lower(); k=open(ref+'/params.txt').read() if False else None
        import re
        k=int(re.search(r'\t-k\t(\d+)',open(ref+'/spades.log').readline()).group(1))
        spades(d,[flag,'-1',f'{d}/r1.fq','-2',f'{d}/r2.fq','-k',str(k)],f'{d}/plain_{mode}')
        open(f'{d}/c','w').write(f'{d}/myplain_{mode} {mode} {k} - 0 {d}/r1.fq {d}/r2.fq\n')
        shutil.rmtree(f'{d}/myplain_{mode}',ignore_errors=True)
        subprocess.run(['dotnet',H,f'{d}/c'],capture_output=True)
        pa=records(f'{d}/plain_{mode}/contigs.fasta'); pb=records(f'{d}/myplain_{mode}/contigs.fasta')
        same_plain = sorted(pa or [])==sorted(pb or [])
        bad+=1; print('DIFF','plain-also-differs' if not same_plain else 'GRAPH-ONLY',seed,mode,[(n,len(s)) for n,s in (a or [])][:6],[(n,len(s)) for n,s in (b or [])][:6])
print('same',ok,'different',bad,'nonempty',nonempty)
