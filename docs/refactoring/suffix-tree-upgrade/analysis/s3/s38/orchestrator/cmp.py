import os
ROOT = os.environ.get('S38O', os.getcwd())  # the work area of the verification (containers, corpora, baselines)
WT = os.environ.get('S38WT', os.path.dirname(ROOT))  # the directory that holds the worktrees (m0, m1, o68)
DOTNET = os.path.expanduser('~/.dotnet')
import sys, os, struct, hashlib, itertools, math, collections
COMP = {'A':'T','T':'A','C':'G','G':'C','R':'Y','Y':'R','K':'M','M':'K','B':'V','V':'B','D':'H','H':'D','S':'S','W':'W','N':'N'}
def rc(p): return ''.join(COMP[c] for c in reversed(p))
# crc32c
_T=[]
for i in range(256):
    c=i
    for _ in range(8): c=(c>>1)^(0x82F63B78 if c&1 else 0)
    _T.append(c)
def crc32c(b):
    c=0xFFFFFFFF
    for x in b: c=_T[(c^x)&0xFF]^(c>>8)
    return c^0xFFFFFFFF
def read_docs(fa):
    docs=[];cur=None
    for ln in open(fa).read().split('\n'):
        if ln.startswith('>'):
            if cur is not None: docs.append(cur)
            cur=''
        elif ln: cur+=ln.upper()
    if cur is not None: docs.append(cur)
    return docs
class Model:
    def __init__(s, docs, sep):
        s.docs=docs; s.sep=sep; s.T=sep.join(docs); s.n=len(s.T); s.r=len(docs)
        s.starts=[]; p=0
        for d in docs: s.starts.append(p); p+=len(d)+1
        T=s.T; n=s.n
        s.sa = sorted(range(n+1), key=lambda p: T[p:])   # n (empty suffix) sorts first
        s.rank_of = {p:i for i,p in enumerate(s.sa)}
    def docof(s,p):
        if p>=s.n or s.T[p]==s.sep: return -1
        import bisect
        return bisect.bisect_right(s.starts,p)-1
    def da(s,p):   # stored value for a suffix start p
        import bisect
        return bisect.bisect_right(s.starts,p)-1 if p<s.n else s.r-1
    def occ(s,pat):
        if s.sep in pat: return None
        T=s.T; res=[]; i=T.find(pat)
        while i!=-1: res.append(i); i=T.find(pat,i+1)
        res.sort(key=lambda p: T[p:])
        return res
    def query(s,pat,mode):
        """-> (longcount, countdocs, list) or 'EX' when pat holds the separator"""
        if s.sep in pat: return 'EX'
        f = s.occ(pat) if mode in (0,2) else []
        b=[]
        if mode in (1,2):
            q=rc(pat)
            b = [] if s.sep in q else s.occ(q)
        lc=len(f)+len(b)
        seen=[];S=set()
        for p in f+b:
            d=s.docof(p)
            if d not in S: S.add(d); seen.append(d)
        return lc,len(seen),seen
    # payloads
    def doc_array(s):
        w=max(1,(s.r-1).bit_length()) if s.r>1 else 1
        vals=[s.da(p) for p in s.sa]
        return w, pack(vals,w)
    def doc_bits(s):
        n=s.n; B=(n+2+511)//512
        bits=bytearray(64*B)
        for st in s.starts: bits[st>>3]|=1<<(st&7)
        cnt=[]; run=0
        for b in range(B):
            cnt.append(run); run+=sum(bin(x).count('1') for x in bits[64*b:64*b+64])
        cnt.append(run)
        return bytes(bits)+struct.pack('<%dI'%(B+1),*cnt)
    def lcp(s):
        T=s.T; sa=s.sa; out=[0]*(len(sa))
        for i in range(1,len(sa)):
            a,b=sa[i-1],sa[i]; k=0
            while a+k<s.n and b+k<s.n and T[a+k]==T[b+k]: k+=1
            out[i]=k
        return out
    def doc_count_expect(s):
        """-> (w, dict first_l_index -> count (letter-leading intervals), set of first-l-indices of all intervals)"""
        lcp=s.lcp(); m=len(lcp)
        res={}; allfirst=set(); root=set(); s.root=root
        work=[(0,m-1)]
        while work:
            lb,rb=work.pop()
            if rb<=lb: continue
            ell=min(lcp[lb+1:rb+1])
            idx=[i for i in range(lb+1,rb+1) if lcp[i]==ell]
            fl=idx[0]
            allfirst.add(fl)
            if ell==0: root.add(fl)
            fc = s.T[s.sa[lb]] if s.sa[lb]<s.n else None
            if ell>=1 and fc is not None and fc!=s.sep:
                res[fl]=len({s.da(s.sa[k]) for k in range(lb,rb+1)})
            cuts=[lb]+[i for i in idx]+[rb+1]
            for a_,b_ in zip(cuts,cuts[1:]): work.append((a_,b_-1))
        w=s.r.bit_length() if s.r>0 else 1
        return max(1,w),res,allfirst
def pack(vals,w):
    words=((len(vals)*w+63)//64)+1
    b=bytearray(words*8)
    for i,v in enumerate(vals):
        for k in range(w):
            if (v>>k)&1:
                bit=i*w+k; b[bit>>3]|=1<<(bit&7)
    return bytes(b)
def unpack(b,w,i):
    v=0
    for k in range(w):
        bit=i*w+k
        if (b[bit>>3]>>(bit&7))&1: v|=1<<k
    return v
def parse(path):
    d=open(path,'rb').read()
    assert d[:8]==b'\x89SESA\r\n\x1a'
    major,minor=struct.unpack_from('<HH',d,8)
    ns=struct.unpack_from('<i',d,48)[0]
    ents=[]
    for i in range(ns):
        o=128+64*i
        kind,flags,off,ln,cnt,ew,codec,p0,p1,crc=struct.unpack_from('<iiqqqiiqqI',d,o)
        ents.append(dict(kind=kind,flags=flags,off=off,len=ln,count=cnt,ew=ew,codec=codec,p0=p0,p1=p1,crc=crc))
    return d,(major,minor),ents
def check_payloads(m, path, want):
    errs=[]
    d,ver,ents=parse(path)
    bykind={e['kind']:e for e in ents}
    got=set(k for k in (17,18,19) if k in bykind)
    if got!=want: errs.append(f"kinds {sorted(got)} want {sorted(want)}")
    if (want and ver!=(1,2)): errs.append(f"version {ver}")
    if 17 in bykind:
        e=bykind[17]; w,pl=m.doc_array()
        body=d[e['off']:e['off']+e['len']]
        exp=dict(flags=2,count=m.n+1,ew=0,codec=1,p0=w,p1=m.r)
        for k,v in exp.items():
            if e[k]!=v: errs.append(f"DOCARRAY {k}={e[k]} want {v}")
        if body!=pl: errs.append("DOCARRAY payload differs")
        if e['crc']!=crc32c(body): errs.append("DOCARRAY crc")
        if e['off']%64: errs.append("DOCARRAY align")
    if 19 in bykind:
        e=bykind[19]; pl=m.doc_bits()
        body=d[e['off']:e['off']+e['len']]
        exp=dict(flags=2,count=m.r,ew=0,codec=1,p0=512,p1=0)
        for k,v in exp.items():
            if e[k]!=v: errs.append(f"DOCBITS {k}={e[k]} want {v}")
        if body!=pl: errs.append("DOCBITS payload differs")
        if e['crc']!=crc32c(body): errs.append("DOCBITS crc")
    if 18 in bykind:
        e=bykind[18]; w,res,allfirst=m.doc_count_expect()
        body=d[e['off']:e['off']+e['len']]
        exp=dict(flags=2,count=m.n+1,ew=0,codec=1,p0=w,p1=m.r)
        for k,v in exp.items():
            if e[k]!=v: errs.append(f"DOCCOUNT {k}={e[k]} want {v}")
        if e['len']!=8*(((m.n+1)*w+63)//64+1): errs.append("DOCCOUNT len")
        if e['crc']!=crc32c(body): errs.append("DOCCOUNT crc")
        for i in range(m.n+1):
            v=unpack(body,w,i)
            if i in res:
                if v!=res[i]: errs.append(f"DOCCOUNT[{i}]={v} want {res[i]}")
            elif i not in allfirst:
                if v!=0: errs.append(f"DOCCOUNT[{i}]={v} want 0 (not an l-index)")
            else:
                if not ((0 if i in m.root else 1)<=v<=m.r): errs.append(f"DOCCOUNT[{i}]={v} out of [1,r] at a separator/root interval")
    return errs
def parse_out(path):
    out={'D':{}, 'Q':{}, 'SEC':None, 'OPEN':None}
    for ln in open(path).read().split('\n'):
        if not ln: continue
        if ln.startswith('SEC '): out['SEC']=ln[4:]
        elif ln.startswith('OPEN '): out['OPEN']=ln
        elif ln.startswith('D '):
            _,p,a,b=ln.split(' ',3); out['D'][int(p)]=(a,b)
        elif ln.startswith('Q '):
            _,pat,mode,rest=ln.split(' ',3); out['Q'][(pat,int(mode))]=rest
    return out
def expected_q(m,pat,mode):
    q=m.query(pat,mode)
    if q=='EX': return None
    lc,cd,lst=q
    pages=[]
    for sk,sz in ((1,2),(2,3),(3,1)):
        pages.append(f" P{sk}:{','.join(map(str,lst[sk:sk+sz]))}")
    return f"{lc} {cd} L:{','.join(map(str,lst))}"+''.join(pages)
def run(dirp, cids, tags_all=None):
    if tags_all is None: tags_all=("base","all","s1","s2","s4","wm") if os.environ.get("MUT")=="1" else ("base","all","s1","s2","s3","s4","s5","s6","s7","wa","wd","wm")
    bad=0; stats=collections.Counter()
    sections_of={'base':set(),'all':{17,18,19},'wa':{17,18,19},'wd':{17,18,19},'wm':{17,18,19}}
    for s in range(1,8): sections_of[f's{s}']={k for bit,k in ((1,17),(2,18),(4,19)) if s&bit}
    for cid in cids:
        docs=read_docs(f"{dirp}/c{cid}.fa")
        man={l.split('\t')[0]:l.split('\t')[1] for l in open(f"{dirp}/manifest.tsv").read().strip().split('\n')}
        sep=man[str(cid)]
        m=Model(docs,sep)
        pats=[l for l in open(f"{dirp}/c{cid}.q").read().split('\n') if l]
        # bytes: builder-all == base + writers ascending; other orders: same payload entries
        sh={t:hashlib.sha256(open(f"{dirp}/c{cid}.{t}.sesa",'rb').read()).hexdigest() for t in tags_all if os.path.exists(f"{dirp}/c{cid}.{t}.sesa")}
        if 'wa' in sh:
            if sh.get('all')!=sh.get('wa'): print(f"case {cid}: builder(all) != writers ascending"); bad+=1
            stats['byte_eq_all_wa']+= (sh.get('all')==sh.get('wa'))
        # R5: container 'base' must be what the S3.7 head writes -> compared elsewhere (hash vs S3.7 build)
        outs={}
        for t in tags_all:
            p=f"{dirp}/c{cid}.{t}.sesa"
            if not os.path.exists(p): print(f"case {cid} {t}: missing container"); bad+=1; continue
            errs=check_payloads(m,p,sections_of[t])
            for e in errs[:5]: print(f"case {cid} {t}: {e}"); bad+=1
            stats['payload_checks']+=1
            o=parse_out(f"{dirp}/c{cid}.{t}.out"); outs[t]=o
            if o['OPEN']: print(f"case {cid} {t}: {o['OPEN']}"); bad+=1; continue
            want_secs=sum(bit for bit,k in ((1,17),(2,18),(4,19)) if k in sections_of[t])
            want_sec=f"{want_secs} {1 if 19 in sections_of[t] else 0} {m.r} {m.n}"
            if o['SEC']!=want_sec: print(f"case {cid} {t}: SEC '{o['SEC']}' want '{want_sec}'"); bad+=1
            for pos in range(m.n):
                d=m.docof(pos)
                a,b=o['D'][pos]
                if a!=str(d): print(f"case {cid} {t}: DocumentOf({pos})={a} want {d}"); bad+=1; break
                if d>=0 and b!=f"{d}/{pos-m.starts[d]}": print(f"case {cid} {t}: DocumentOf({pos},off)={b} want {d}/{pos-m.starts[d]}"); bad+=1; break
            stats['D']+=m.n
            for pat in pats:
                for mode in (0,1,2):
                    got=o['Q'].get((pat,mode))
                    ex=expected_q(m,pat,mode)
                    if ex is None:
                        if not (got or '').startswith('EX:'): print(f"case {cid} {t}: {pat!r} mode {mode}: wanted refusal, got {got}"); bad+=1
                        stats['refused']+=1
                    else:
                        if got!=ex: print(f"case {cid} {t}: {pat!r} mode {mode}: got {got} want {ex}"); bad+=1
                        stats['Q']+=1
        # A/B: every container answers byte-identically to base (D and Q text)
        base=outs.get('base')
        if base:
            for t,o in outs.items():
                if o['D']!=base['D'] or o['Q']!=base['Q']:
                    print(f"case {cid} {t}: answers differ from base"); bad+=1
        stats['cases']+=1
    print(dict(stats),'BAD',bad)
    return bad
if __name__=="__main__":
    d=sys.argv[1]
    ids=[int(l.split('\t')[0]) for l in open(f"{d}/manifest.tsv").read().strip().split('\n')]
    sys.exit(1 if run(d,ids) else 0)
