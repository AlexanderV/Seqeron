import os
ROOT = os.environ.get('S38O', os.getcwd())  # the work area of the verification (containers, corpora, baselines)
WT = os.environ.get('S38WT', os.path.dirname(ROOT))  # the directory that holds the worktrees (m0, m1, o68)
DOTNET = os.path.expanduser('~/.dotnet')
import json, os, subprocess, sys, time, re
lane=int(sys.argv[1]); ids=json.load(open(sys.argv[2])); step=2
W=f'{WT}/m{lane}'; L=f'{ROOT}/lane{lane}'
env=dict(os.environ, PATH=DOTNET+':'+os.environ['PATH'], DOTNET_ROOT=DOTNET, DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1', DOTNET_gcServer='0')
muts=json.load(open(ROOT+'/mutants.json'))
out=open(f'{ROOT}/mutres3_{lane}.jsonl','a')
def sh(cmd,cwd,to): return subprocess.run(cmd,cwd=cwd,env=env,capture_output=True,text=True,timeout=to)
PACKAGE='|'.join('FullyQualifiedName~S3.DerivedSections.'+x for x in ['DerivedSectionTests','DerivedSectionEdgeTests','DerivedSectionCorruptionTests','DerivedSectionAllocationTests','DerivedViewTests','DerivedWriterTests'])
EXTENDED='|'.join('FullyQualifiedName~'+x for x in ['S3.Collections.DocumentMapTests','S3.Collections.CollectionSectionTests','S3.CollectionQueries.CollectionIndexTests','S3.CollectionQueries.CollectionIndexEdgeTests'])
csproj='tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'
for k,i in enumerate(ids):
    if k%step!=lane: continue
    rel,ln,col,old,new=muts[i]; path=f'{W}/{rel}'
    sh(['git','checkout','--','.'],W,60)
    lines=open(path).read().split('\n'); s=lines[ln-1]; assert s[col:col+len(old)]==old
    lines[ln-1]=s[:col]+new+s[col+len(old):]; open(path,'w').write('\n'.join(lines))
    rec=dict(i=i,file=rel.split('SuffixTree.Esa/')[-1],line=ln,old=old,new=new); t0=time.time()
    try:
        r=sh(['dotnet','build',csproj,'-c','Release','-p:NuGetAudit=false','-nologo','-v','q'],W,1500)
        if r.returncode!=0: rec['status']='rejected'; rec['why']=[x for x in r.stdout.split('\n') if 'error' in x][:1]
        else:
            for stage,flt in (('package',PACKAGE),('extended',EXTENDED)):
                t=sh(['dotnet','test',csproj,'-c','Release','--no-build','--filter',flt,'--blame-hang','--blame-hang-timeout','4m','-nologo'],W,2400)
                failed=sorted(set(re.findall(r'^\s+Failed (\S+)',t.stdout,re.M)))[:5]
                if t.returncode!=0:
                    rec['status']='killed'; rec['stage']=stage; rec['by']=failed or ['(host hang or crash)']; break
            else: rec['status']='SURVIVED'
    except subprocess.TimeoutExpired: rec['status']='killed'; rec['by']=['(timeout)']
    rec['sec']=round(time.time()-t0); out.write(json.dumps(rec)+'\n'); out.flush()
sh(['git','checkout','--','.'],W,60)
