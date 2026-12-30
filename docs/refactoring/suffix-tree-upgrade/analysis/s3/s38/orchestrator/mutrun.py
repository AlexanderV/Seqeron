import os
ROOT = os.environ.get('S38O', os.getcwd())  # the work area of the verification (containers, corpora, baselines)
WT = os.environ.get('S38WT', os.path.dirname(ROOT))  # the directory that holds the worktrees (m0, m1, o68)
DOTNET = os.path.expanduser('~/.dotnet')
import json, os, subprocess, sys, time, shutil, collections
sys.path.insert(0,ROOT)
lane=int(sys.argv[1]); step=int(sys.argv[2]); lo=int(sys.argv[3]); hi=int(sys.argv[4])
W=f'{WT}/m{lane}'; L=f'{ROOT}/lane{lane}'
env=dict(os.environ, PATH=DOTNET+':'+os.environ['PATH'], DOTNET_ROOT=DOTNET, DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1', MUT='1')
muts=json.load(open(ROOT+'/mutants.json'))
out=open(f'{ROOT}/mutres{lane}.jsonl','a')
def sh(cmd,cwd,to):
    return subprocess.run(cmd,cwd=cwd,env=env,capture_output=True,text=True,timeout=to)
for i in range(lo,min(hi,len(muts))):
    if i%step!=lane: continue
    rel,ln,col,old,new=muts[i]
    path=f'{W}/{rel}'
    sh(['git','checkout','--','.'],W,60)
    lines=open(path).read().split('\n'); s=lines[ln-1]
    if s[col:col+len(old)]!=old: out.write(json.dumps(dict(i=i,status='nomatch'))+'\n'); out.flush(); continue
    lines[ln-1]=s[:col]+new+s[col+len(old):]
    open(path,'w').write('\n'.join(lines))
    rec=dict(i=i,file=rel.split('SuffixTree.Esa/')[-1],line=ln,old=old,new=new,src=s.strip()[:110])
    t0=time.time()
    r=sh(['dotnet','build','src/SuffixTree/Algorithms/SuffixTree.Esa/SuffixTree.Esa.csproj','-c','Release','-o',f'{L}/out','-p:NuGetAudit=false','-nologo','-v','q'],W,900)
    if r.returncode!=0:
        errs=[x for x in r.stdout.split('\n') if 'error' in x][:1]
        rec.update(status='rejected',why=(errs[0][-140:] if errs else 'build failed'))
    else:
        shutil.copy(f'{L}/out/SuffixTree.Esa.dll',f'{L}/drv/SuffixTree.Esa.dll')
        data=f'{L}/data/mutcorp'
        for f in os.listdir(data):
            if f.endswith('.sesa') or f.endswith('.out'): os.remove(os.path.join(data,f))
        why=None
        try:
            b=sh(['dotnet',f'{L}/drv/drv.dll','build',data],L,300)
            if b.returncode!=0 or b.stdout.strip(): why=f'driver build: rc={b.returncode} {b.stdout.strip()[:100]} {b.stderr.strip()[:100]}'
            q=sh(['dotnet',f'{L}/drv/drv.dll','query',data],L,300)
            if q.returncode!=0 and not why: why=f'driver query rc={q.returncode} {q.stderr.strip()[:100]}'
        except subprocess.TimeoutExpired: why='timeout'
        if not why:
            c=sh(['python3',ROOT+'/cmp.py',data],ROOT,900)
            if c.returncode!=0:
                first=[x for x in c.stdout.split('\n') if x.startswith('case')][:1]
                why='differential: '+(first[0][:120] if first else c.stdout[-120:])
        rec['diff']=why
        lanes=[]
        def lane_cmp(name,cmd,cwd,basefile,to=600,tmp=None):
            try:
                o=sh(cmd,cwd,to); got=o.stdout.splitlines(True)
            except subprocess.TimeoutExpired: return f'{name}: timeout'
            if o.returncode!=0 and not got: return f'{name}: rc={o.returncode} {o.stderr.strip()[:80]}'
            base_=open(basefile).read().splitlines(True)
            nd=sum(1 for x,y in zip(base_,got) if x!=y)+abs(len(base_)-len(got))
            return f'{name}: {nd} lines differ' if nd else None
        killed_by=[]
        if why: killed_by.append('differential')
        for name,cmd,cwd,bf in [
            ('limits',['dotnet',f'{L}/drv/drv.dll','limits'],L,ROOT+'/base.limits.txt'),
            ('hb',['dotnet',f'{L}/hb/hb.dll',ROOT+'/hbsmall',f'{L}/hbtmp'],L,ROOT+'/base.hb.txt'),
            ('refuse',['dotnet',f'{L}/drv/drv.dll','refuse',f'{L}/data/refbase'],L,ROOT+'/base.refuse.txt'),
            ('addtry',['dotnet',f'{L}/drv/drv.dll','addtry',ROOT+'/tamper/list.txt',f'{L}/addtmp'],L,ROOT+'/base.addtry.txt'),
            ('corr',['dotnet',f'{L}/drv/drv.dll','open','corr/list.txt'],ROOT,ROOT+'/corr/res.txt')]:
            if killed_by: break   # the first lane that kills ends the judgement
            r_=lane_cmp(name,cmd,cwd,bf)
            if r_: killed_by.append(r_)
        rec['killed_by']=killed_by
        rec['status']='killed' if killed_by else 'SURVIVED'
    rec['sec']=round(time.time()-t0)
    out.write(json.dumps(rec)+'\n'); out.flush()
sh(['git','checkout','--','.'],W,60)
