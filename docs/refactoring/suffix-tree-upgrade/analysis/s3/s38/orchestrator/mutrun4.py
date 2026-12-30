import os
ROOT = os.environ.get('S38O', os.getcwd())  # the work area of the verification (containers, corpora, baselines)
WT = os.environ.get('S38WT', os.path.dirname(ROOT))  # the directory that holds the worktrees (m0, m1, o68)
DOTNET = os.path.expanduser('~/.dotnet')
import json, os, subprocess, sys, time, shutil
lane=int(sys.argv[1]); ids=json.load(open(sys.argv[2])); step=2
W=f'{WT}/m{lane}'; L=f'{ROOT}/lane{lane}'
env=dict(os.environ, PATH=DOTNET+':'+os.environ['PATH'], DOTNET_ROOT=DOTNET, DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1', MUT='1')
muts=json.load(open(ROOT+'/mutants.json'))
out=open(f'{ROOT}/mutres4_{lane}.jsonl','a')
def sh(cmd,cwd,to): return subprocess.run(cmd,cwd=cwd,env=env,capture_output=True,text=True,timeout=to)
def cmpf(name,cmd,cwd,bf,to=900):
    try: o=sh(cmd,cwd,to)
    except subprocess.TimeoutExpired: return f'{name}: timeout'
    got=o.stdout.splitlines(True)
    if o.returncode!=0 and not got: return f'{name}: rc={o.returncode} {o.stderr.strip()[:80]}'
    b=open(bf).read().splitlines(True); nd=sum(1 for x,y in zip(b,got) if x!=y)+abs(len(b)-len(got))
    return f'{name}: {nd} lines differ' if nd else None
for k,i in enumerate(ids):
    if k%step!=lane: continue
    rel,ln,col,old,new=muts[i]; path=f'{W}/{rel}'
    sh(['git','checkout','--','.'],W,60)
    lines=open(path).read().split('\n'); s=lines[ln-1]; assert s[col:col+len(old)]==old
    lines[ln-1]=s[:col]+new+s[col+len(old):]; open(path,'w').write('\n'.join(lines))
    rec=dict(i=i,file=rel.split('SuffixTree.Esa/')[-1],line=ln,old=old,new=new,src=s.strip()[:110]); t0=time.time()
    r=sh(['dotnet','build','src/SuffixTree/Algorithms/SuffixTree.Esa/SuffixTree.Esa.csproj','-c','Release','-o',f'{L}/out','-p:NuGetAudit=false','-nologo','-v','q'],W,900)
    if r.returncode!=0: rec['status']='rejected'
    else:
        shutil.copy(f'{L}/out/SuffixTree.Esa.dll',f'{L}/drv/SuffixTree.Esa.dll')
        kb=[]
        for name,cmd,cwd,bf in [
            ('limits2',['dotnet',f'{L}/drv/drv.dll','limits2'],L,ROOT+'/base.limits2.txt'),
            ('addtry2',['dotnet',f'{L}/drv/drv.dll','addtry',ROOT+'/tamper/list2.txt',f'{L}/addtmp'],L,ROOT+'/base.addtry2.txt'),
            ('corr2',['dotnet',f'{L}/drv/drv.dll','open','corr2/list.txt'],ROOT,ROOT+'/corr2/res.txt'),
            ('corr3',['dotnet',f'{L}/drv/drv.dll','open','corr3/list.txt'],ROOT,ROOT+'/corr3/res.txt')]:
            if kb: break
            x=cmpf(name,cmd,cwd,bf)
            if x: kb.append(x)
        if not kb:
            data=f'{L}/data/run2'
            for f in os.listdir(data):
                if f.endswith('.sesa') or f.endswith('.out'): os.remove(os.path.join(data,f))
            try:
                bb=sh(['dotnet',f'{L}/drv/drv.dll','build',data],L,300); qq=sh(['dotnet',f'{L}/drv/drv.dll','query',data],L,300)
                if bb.returncode!=0 or bb.stdout.strip() or qq.returncode!=0: kb.append('diff2: driver '+bb.stdout.strip()[:100])
                else:
                    c=sh(['python3',ROOT+'/cmp.py',data],ROOT,900)
                    if c.returncode!=0: kb.append('diff2: '+[x for x in c.stdout.split('\n') if x.startswith('case')][:1].__str__()[:100])
            except subprocess.TimeoutExpired: kb.append('diff2: timeout')
        rec['killed_by']=kb; rec['status']='killed' if kb else 'SURVIVED'
    rec['sec']=round(time.time()-t0); out.write(json.dumps(rec)+'\n'); out.flush()
sh(['git','checkout','--','.'],W,60)
