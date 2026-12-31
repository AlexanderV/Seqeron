# wide sweep: --metaplasmid / --metaviral (with and without --assembly-graph) and --plasmid; work directories of identical seeds are removed.
import sys, os, subprocess, random, shutil
from gen import *
from graph_common import perturb
H=os.environ['P24_DRIVER']
MODES={'MetaPlasmid':'--metaplasmid','MetaViral':'--metaviral','Plasmid':'--plasmid'}
lo,hi=int(sys.argv[1]),int(sys.argv[2]); os.makedirs('w',exist_ok=True)
ok=bad=nonempty=0
for seed in range(lo,hi):
    rnd=random.Random(seed*7)
    d=os.path.abspath(f'w/{seed}'); shutil.rmtree(d,ignore_errors=True); make(seed,d)
    k=rnd.choice([21,33,55])
    src=rnd.choice(['--meta','--isolate','--meta','--sc'])
    if spades(d,[src,'-1',f'{d}/r1.fq','-2',f'{d}/r2.fq','-k',str(k)],f'{d}/src')!=0: shutil.rmtree(d); continue
    gfa=f'{d}/src/assembly_graph_with_scaffolds.gfa'
    if rnd.random()<0.35:
        open(f'{d}/graph.gfa','w').write(perturb(rnd,gfa)); gfa=f'{d}/graph.gfa'
    cases=[];cmds=[]
    for mode,flag in MODES.items():
        for g,gn in (((gfa,'g'),('-','p')) if mode!='Plasmid' else (('-','p'),)):
            ref=f'{d}/ref_{mode}_{gn}'; my=f'{d}/my_{mode}_{gn}'
            code=spades(d,[flag,'-1',f'{d}/r1.fq','-2',f'{d}/r2.fq','-k',str(k)]+(['--assembly-graph',g] if g!='-' else []),ref)
            cmds.append(f'{my} {mode} {k} {g} 0 {d}/r1.fq {d}/r2.fq'); cases.append((mode,gn,ref,my,code))
    open(f'{d}/c','w').write('\n'.join(cmds)+'\n')
    subprocess.run(['dotnet',H,f'{d}/c'],capture_output=True,timeout=1800)
    keep=False
    for mode,gn,ref,my,code in cases:
        err=os.path.exists(my+'/error.txt')
        if code!=0 or err or not os.path.isdir(my):
            if code!=0 and err: ok+=1
            else: bad+=1; keep=True; print('DIFF status',seed,mode,gn,k,code,err and open(my+'/error.txt').read()[:200],flush=True)
            continue
        names=['contigs.fasta'] if mode!='Plasmid' else ['contigs.fasta','scaffolds.fasta','before_rr.fasta','assembly_graph.fastg','assembly_graph_with_scaffolds.gfa','contigs.paths','scaffolds.paths','assembly_graph_after_simplification.gfa']
        diffs=[]
        for n in names:
            a=records(f'{ref}/{n}') if n.endswith('fasta') else (open(f'{ref}/{n}').read() if os.path.exists(f'{ref}/{n}') else None)
            b=records(f'{my}/{n}') if n.endswith('fasta') else (open(f'{my}/{n}').read() if os.path.exists(f'{my}/{n}') else None)
            if n=='contigs.fasta' and mode!='Plasmid': a,b=sorted(a or []),sorted(b or [])
            if a!=b: diffs.append(n)
            elif n=='contigs.fasta' and a: nonempty+=1
        if diffs:
            bad+=1; keep=True
            print('DIFF',seed,mode,gn,k,'perturbed' if gfa.endswith('graph.gfa') and gn=='g' else '',diffs,[(x[0],len(x[1])) for x in (records(f'{ref}/contigs.fasta') or [])][:5],[(x[0],len(x[1])) for x in (records(f'{my}/contigs.fasta') or [])][:5],flush=True)
        else: ok+=1
    if not keep: shutil.rmtree(d)
    if seed%20==19: print('progress',seed,ok,bad,nonempty,flush=True)
print('DONE',lo,hi,'same',ok,'different',bad,'nonempty',nonempty)
