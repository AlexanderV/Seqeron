import os
ROOT = os.environ.get('S38O', os.getcwd())  # the work area of the verification (containers, corpora, baselines)
WT = os.environ.get('S38WT', os.path.dirname(ROOT))  # the directory that holds the worktrees (m0, m1, o68)
DOTNET = os.path.expanduser('~/.dotnet')
import cmp, sys, shutil
d='run1'
# self-check of the comparer: damage one payload byte / entry in copies and expect a report
import struct
for cid in (5,9,14):
    docs=cmp.read_docs(f"{d}/c{cid}.fa"); man={l.split('\t')[0]:l.split('\t')[1] for l in open(f"{d}/manifest.tsv").read().strip().split('\n')}
    m=cmp.Model(docs,man[str(cid)])
    src=f"{d}/c{cid}.all.sesa"; b=bytearray(open(src,'rb').read())
    _,ver,ents=cmp.parse(src)
    for e in ents:
        if e['kind'] in (17,18,19):
            c=bytearray(b); c[e['off']+e['len']//2]^=1; open(ROOT+'/neg.sesa','wb').write(c)
            errs=cmp.check_payloads(m,ROOT+'/neg.sesa',{17,18,19})
            print(cid,e['kind'],'detected' if errs else 'MISSED',errs[:1])
