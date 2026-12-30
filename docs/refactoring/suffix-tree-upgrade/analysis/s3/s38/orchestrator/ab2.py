import os
ROOT = os.environ.get('S38O', os.getcwd())  # the work area of the verification (containers, corpora, baselines)
WT = os.environ.get('S38WT', os.path.dirname(ROOT))  # the directory that holds the worktrees (m0, m1, o68)
DOTNET = os.path.expanduser('~/.dotnet')
import sys,collections
d=sys.argv[1]
ids=[l.split('\t')[0] for l in open(d+'/manifest.tsv').read().strip().split('\n')]
tags=["all","s1","s2","s3","s4","s5","s6","s7","wa","wd","wm"]
bad=0;n=0;lines=collections.Counter()
for cid in ids:
    base=open(f'{d}/c{cid}.base.out2').read()
    for ln in base.split('\n'):
        if ln: lines[ln[0]]+=1
    for t in tags:
        o=open(f'{d}/c{cid}.{t}.out2').read(); n+=1
        if o!=base:
            bad+=1; a=base.split('\n'); b=o.split('\n'); k=next(i for i,(x,y) in enumerate(zip(a,b)) if x!=y); print('DIFF',cid,t,a[k][:150],'|',b[k][:150])
print(d,n,'container comparisons;',bad,'differ;',dict(lines))
sys.exit(1 if bad else 0)
