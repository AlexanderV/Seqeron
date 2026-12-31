import sys, os, subprocess, random, glob, shutil
from gen import *
from graph_common import perturb
H=os.environ['P24_DRIVER']
lo,hi=int(sys.argv[1]),int(sys.argv[2]); os.makedirs('h',exist_ok=True)
cmds=[];cases=[]
for seed in range(lo,hi):
    rnd=random.Random(seed*13)
    d=f'h/{seed}'; genomes=make(seed+500,d)
    k=rnd.choice([21,33,55])
    src=rnd.choice(['--meta','--isolate','--sc'])
    if spades(d,[src,'-1',f'{d}/r1.fq','-2',f'{d}/r2.fq','-k',str(k)],f'{d}/src')!=0: continue
    gfa=f'{d}/src/assembly_graph_with_scaffolds.gfa'
    if rnd.random()<0.35:
        open(f'{d}/graph.gfa','w').write(perturb(rnd,gfa)); gfa=f'{d}/graph.gfa'
    os.makedirs(f'{d}/q',exist_ok=True)
    g0=genomes[-1][0]
    open(f'{d}/q/q.fa','w').write('>q1\n'+g0[100:400]+'\n>q2\n'+genomes[0][0][500:800]+'\n')
    mode,flags=rnd.choice([('Default',[]),('Meta',['--meta']),('SingleCell',['--sc']),('Default',['--isolate']) ,('Plasmid',['--plasmid'])])
    if flags==['--isolate']: mode='Isolate'
    ref=f'{d}/ref'
    shutil.rmtree(f'{d}/my',ignore_errors=True)
    code=spades(d,flags+['-1',f'{d}/r1.fq','-2',f'{d}/r2.fq','-k',str(k),'--assembly-graph',gfa,'--custom-hmms',f'{d}/q'],ref)
    cmds.append(f'{d}/my {mode} {k} {gfa} 0 {d}/r1.fq {d}/r2.fq {d}/q/q.fa')
    cases.append((seed,mode,k,ref,f'{d}/my',code))
open(f'h/cmds{lo}','w').write('\n'.join(cmds)+'\n')
subprocess.run(['dotnet',H,f'h/cmds{lo}'],stdout=open(f'h/log{lo}','w'))
ok=bad=0; counts={}
names=['raw_contigs.fasta','raw_scaffolds.fasta','raw_scaffolds.paths','contigs.paths','scaffolds.fasta','hmm_statistics.txt','domain_graph.dot','before_rr.fasta','assembly_graph.fastg','assembly_graph_with_scaffolds.gfa','assembly_graph_after_simplification.gfa','first_pe_contigs.fasta','strain_graph.gfa']
for seed,mode,k,ref,my,code in cases:
    err=os.path.exists(my+'/error.txt')
    if code!=0 or err:
        if code!=0 and err: ok+=1
        else: bad+=1; print('DIFF status',seed,mode,code,err and open(my+'/error.txt').read())
        continue
    def dot(p):
        import re
        return sorted(re.sub(r'\d+_(\d+_\d+)',r'\1',l) for l in open(p))
    diffs=[]
    allnames=names+[os.path.relpath(p,ref) for p in glob.glob(ref+'/bgc_in_gfa/*')]
    for n in allnames:
        a=os.path.exists(f'{ref}/{n}'); b=os.path.exists(f'{my}/{n}')
        if a!=b: diffs.append((n,'exists',a,b)); continue
        if a:
            counts[n]=counts.get(n,0)+1
            if n=='domain_graph.dot':
                if dot(f'{ref}/{n}')!=dot(f'{my}/{n}'): diffs.append(n)
            elif open(f'{ref}/{n}','rb').read()!=open(f'{my}/{n}','rb').read(): diffs.append(n)
    if diffs: bad+=1; print('DIFF',seed,mode,k,'perturbed' if os.path.exists(f'h/{seed}/graph.gfa') else 'asis',diffs)
    else: ok+=1
print('same',ok,'different',bad,counts)
