import os
WORK = os.environ.get('S39_WORK', os.getcwd())  # the scratch directory of the run (cases, outputs, lane directories)
REPO = os.environ.get('S39_REPO', os.getcwd())  # a checkout of the product head under test
DOTNET = os.environ.get('DOTNET_ROOT', os.path.expanduser('~/.dotnet'))
import json, re, random, sys, os
ROOT=REPO + '/src/SuffixTree/Algorithms/SuffixTree.Esa/'
FILES=['Anchor.cs','AnchorSink.cs','ChainOptions.cs','ChainCluster.cs','ChainPlan.cs','ChainEngine.cs','ChainEngine.Mgaps.cs','ChainEngine.Chains.cs','MatchChaining.cs']
OPS=[('==','!='),('!=','=='),('<=','<'),('>=','>'),('&&','||'),('||','&&'),('<<','>>'),('>>','<<'),
     (' + ',' - '),(' - ',' + '),(' < ',' <= '),(' > ',' >= '),(' * ',' + '),(' / ',' * '),(' % ',' / '),
     ('Math.Min(','Math.Max('),('Math.Max(','Math.Min('),('break;','continue;'),('continue;','break;'),
     ('++','--'),('--','++')]
def mask(line):
    out=[];i=0;n=len(line)
    while i<n:
        c=line[i]
        if c=='"':
            j=i+1
            while j<n and line[j]!='"':
                if line[j]=='\\': j+=1
                j+=1
            out.append(' '*(j-i+1)); i=j+1; continue
        if c=="'" and i+2<n and (line[i+2]=="'" or (line[i+1]=='\\' and i+3<n and line[i+3]=="'")):
            j=line.index("'",i+2 if line[i+1]!='\\' else i+3); out.append(' '*(j-i+1)); i=j+1; continue
        out.append(c); i+=1
    return ''.join(out)
cands=[]
for f in FILES:
    lines=open(ROOT+f).read().split('\n')
    for ln,s in enumerate(lines,1):
        t=s.strip()
        if not t or t.startswith('//') or t.startswith('///') or t.startswith('using') or t.startswith('[') or t.startswith('#') or t.startswith('namespace') or t.startswith('/*') or t.startswith('*'): continue
        m=mask(s); cm=m.find('//')
        if cm>=0: m=m[:cm]+' '*(len(m)-cm)
        for old,new in OPS:
            for mm in re.finditer(re.escape(old),m):
                ctx=m[max(0,mm.start()-1):mm.end()+1]
                if old in (' < ',' > ') and '=>' in ctx: continue
                if old=='>>' and 'List<' in m: continue
                if old in ('--','++') and False: continue
                cands.append((f,ln,mm.start(),old,new))
        for mm in re.finditer(r'(?<![\w.])(\d+)(?![\w.])',m):
            if len(mm.group(1))>9: continue
            v=int(mm.group(1))
            for nv in {v+1,max(0,v-1)}-{v}: cands.append((f,ln,mm.start(),mm.group(1),str(nv)))
        for mm in re.finditer(r'\b(true|false)\b',m): cands.append((f,ln,mm.start(),mm.group(1),'false' if mm.group(1)=='true' else 'true'))
if __name__=="__main__":
    seed=int(sys.argv[1]); k=int(sys.argv[2]); rnd=random.Random(seed)
    byfile={}
    for c in cands: byfile.setdefault(c[0],[]).append(c)
    tot=len(cands); pick=[]
    for f,cs in byfile.items():
        q=max(4,round(k*len(cs)/tot)); rnd.shuffle(cs); pick+=cs[:q]
    rnd.shuffle(pick); pick=pick[:k]
    json.dump(pick,open(WORK + '/mut/mutants.json','w'))
    from collections import Counter
    print(len(cands),'candidates;',Counter(c[0] for c in pick))
