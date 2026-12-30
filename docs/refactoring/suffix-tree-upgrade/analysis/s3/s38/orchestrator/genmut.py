import os
ROOT = os.environ.get('S38O', os.getcwd())  # the work area of the verification (containers, corpora, baselines)
WT = os.environ.get('S38WT', os.path.dirname(ROOT))  # the directory that holds the worktrees (m0, m1, o68)
DOTNET = os.path.expanduser('~/.dotnet')
import json, re, random, sys, os
ROOT=WT+'/o68/src/SuffixTree/Algorithms/SuffixTree.Esa/'
ranges=json.load(open(ROOT+'/changed_ranges.json'))
OPS=[('==','!='),('!=','=='),('<=','<'),('>=','>'),('&&','||'),('||','&&'),('<<','>>'),('>>','<<'),
     (' + ',' - '),(' - ',' + '),(' < ',' <= '),(' > ',' >= '),(' * ',' + '),(' / ',' * '),(' % ',' / ')]
def mask(line):
    # blank out string literals and char literals so that operators inside text are not touched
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
for rel,rs in ranges.items():
    if rel.endswith('EsaBuildOptions.cs') or rel.endswith('CollectionSections.cs'): continue
    path=WT+'/o68/'+rel if not rel.startswith('/') else rel
    lines=open(path).read().split('\n')
    for a,b in rs:
        for ln in range(a,b+1):
            s=lines[ln-1]; t=s.strip()
            if not t or t.startswith('//') or t.startswith('///') or t.startswith('using') or t.startswith('[') or t.startswith('#') or t.startswith('namespace'): continue
            m=mask(s)
            # ignore text after // comment
            cm=m.find('//'); 
            if cm>=0: m=m[:cm]+' '*(len(m)-cm)
            for old,new in OPS:
                for mm in re.finditer(re.escape(old),m):
                    if old in ('<','>') : continue
                    # avoid generics / => / ->
                    ctx=m[max(0,mm.start()-1):mm.end()+1]
                    if old=='>>' and ('>>' in m[mm.start()-1:mm.start()+3] and m.count('<')>0 and 'List' in m): continue
                    if old in (' < ',' > ') and '<' in old and ('=>' in ctx): continue
                    cands.append((rel,ln,mm.start(),old,new))
            for mm in re.finditer(r'(?<![\w.])(\d+)(?![\w.])',m):
                v=int(mm.group(1)); 
                if len(mm.group(1))>9: continue
                for nv in {v+1, max(0,v-1)} - {v}:
                    cands.append((rel,ln,mm.start(),mm.group(1),str(nv)))
            for mm in re.finditer(r'\b(true|false)\b',m):
                cands.append((rel,ln,mm.start(),mm.group(1),'false' if mm.group(1)=='true' else 'true'))
            for mm in re.finditer(r'\bif \(',m):
                pass
print(len(cands),'candidates', file=sys.stderr)
if __name__=="__main__":
    seed=int(sys.argv[1]); k=int(sys.argv[2])
    rnd=random.Random(seed)
    byfile={}
    for c in cands: byfile.setdefault(c[0],[]).append(c)
    tot=len(cands); pick=[]
    for f,cs in byfile.items():
        q=max(2,round(k*len(cs)/tot)); rnd.shuffle(cs); pick+=cs[:q]
    rnd.shuffle(pick)
    json.dump(pick[:k+30],open(ROOT+'/mutants.json','w'))
    from collections import Counter
    print(Counter(c[0].split('/')[-1] for c in pick[:k+30]))
