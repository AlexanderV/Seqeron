#!/usr/bin/env python3
"""Independent transcription of the SPAdes 3.15.5 edge-id numbering (B10 round 14, F1160-F1189).

Source (read as text, nothing built or run): ablab/spades v3.15.5 assembler/src/common
  utils/kmer_mph/kmer_index.hpp, kmer_buckets.hpp, kmer_index_builder.hpp, utils/ph_map/{perfect_hash_map_builder,kmer_maps}.hpp,
  sequence/rtseq.hpp (hash = XXH3_64bits(data words, seed 0); words: nucleotide i in bits 2*(i%32) of word i/32, A=0 C=1 G=2 T=3),
  assembly_graph/construction/debruijn_graph_constructor.hpp (UnbranchingPathExtractor, FastGraphFromSequencesConstructor: edge i = min_id + 2*i, min_id = 3),
  ext/include/xxh/xxhash.h (XXH3_len_4to8/9to16/17to128_64b, kSecret).
The extension index is a KeyIteratingMap: kmer_begin() walks the merged final k-mer file = segment 0..S-1 (segment = XXH3_64(words)*S >> 64, S = 10 * threads),
inside a segment sorted by array_less on the little-endian words. BooPHF (the minimal perfect hash) never decides the order.

  python3 -I spades_edgeid_oracle.py vectors OUT.jsonl            XXH3_64 vectors (4..128 bytes) from the system libxxhash (ctypes) vs this transcription
  python3 -I spades_edgeid_oracle.py edges  READS.fa K [S]        edge list (id order, larger strand) of the error-free-or-not reads
  python3 -I spades_edgeid_oracle.py verify SEED K [THREADS]      runs apt spades.py --only-assembler, compares the final GFA ids with 2*i + 3 (relative order and offset)
  python3 -I spades_edgeid_oracle.py gen    OUT.jsonl             corpus rows (synthetic graphs, expected edge lists for S = 10 and 40)
  python3 -I spades_edgeid_oracle.py real   CASEDIRS... OUT.jsonl real before_rr rows (cases of spades_tipties_real_oracle.py) for the tip tie test; with out/spades.log also `earlyTcKs` (the k that ran the early tip clipper)
"""
import struct
M=(1<<64)-1
SEC=bytes([0xb8,0xfe,0x6c,0x39,0x23,0xa4,0x4b,0xbe,0x7c,0x01,0x81,0x2c,0xf7,0x21,0xad,0x1c,0xde,0xd4,0x6d,0xe9,0x83,0x90,0x97,0xdb,0x72,0x40,0xa4,0xa4,0xb7,0xb3,0x67,0x1f,0xcb,0x79,0xe6,0x4e,0xcc,0xc0,0xe5,0x78,0x82,0x5a,0xd0,0x7d,0xcc,0xff,0x72,0x21,0xb8,0x08,0x46,0x74,0xf7,0x43,0x24,0x8e,0xe0,0x35,0x90,0xe6,0x81,0x3a,0x26,0x4c,0x3c,0x28,0x52,0xbb,0x91,0xc3,0x00,0xcb,0x88,0xd0,0x65,0x8b,0x1b,0x53,0x2e,0xa3,0x71,0x64,0x48,0x97,0xa2,0x0d,0xf9,0x4e,0x38,0x19,0xef,0x46,0xa9,0xde,0xac,0xd8,0xa8,0xfa,0x76,0x3f,0xe3,0x9c,0x34,0x3f,0xf9,0xdc,0xbb,0xc7,0xc7,0x0b,0x4f,0x1d,0x8a,0x51,0xe0,0x4b,0xcd,0xb4,0x59,0x31,0xc8,0x9f,0x7e,0xc9,0xd9,0x78,0x73,0x64])
P1=0x9E3779B185EBCA87
r64=lambda b,o:struct.unpack_from('<Q',b,o)[0]
r32=lambda b,o:struct.unpack_from('<I',b,o)[0]
rotl=lambda x,r:((x<<r)|(x>>(64-r)))&M
def swap64(x):return int.from_bytes(x.to_bytes(8,'little'),'big')
def fold(a,b):
    p=a*b;return (p&M)^(p>>64)
def aval(h):
    h^=h>>37;h=(h*0x165667919E3779F9)&M;h^=h>>32;return h
def rrmxmx(h,l):
    h^=rotl(h,49)^rotl(h,24);h=(h*0x9FB21C651E98DF25)&M;h^=(h>>35)+l;h&=M;h=(h*0x9FB21C651E98DF25)&M;return h^(h>>28)
def mix16(d,o,s,seed=0):
    return fold(r64(d,o)^((r64(s,0)+seed)&M),r64(d,o+8)^((r64(s,8)-seed)&M))
def xxh3_64(d):
    n=len(d)
    if n>240 or n==0 or n<4:raise ValueError
    if n>16 and n<=128:
        acc=(n*P1)&M
        if n>32:
            if n>64:
                if n>96:
                    acc+=mix16(d[48:],0,SEC[96:]);acc+=mix16(d[n-64:],0,SEC[112:])
                acc+=mix16(d[32:],0,SEC[64:]);acc+=mix16(d[n-48:],0,SEC[80:])
            acc+=mix16(d[16:],0,SEC[32:]);acc+=mix16(d[n-32:],0,SEC[48:])
        acc+=mix16(d,0,SEC);acc+=mix16(d[n-16:],0,SEC[16:])
        return aval(acc&M)
    if n>8:
        b1=(r64(SEC,24)^r64(SEC,32));b2=(r64(SEC,40)^r64(SEC,48))
        lo=r64(d,0)^b1;hi=r64(d,n-8)^b2
        return aval((n+swap64(lo)+hi+fold(lo,hi))&M)
    i1=r32(d,0);i2=r32(d,n-4)
    bf=(r64(SEC,8)^r64(SEC,16))
    return rrmxmx(((i2+(i1<<32))^bf)&M,n)
COMP=str.maketrans('ACGT','TGCA')
rc=lambda s:s.translate(COMP)[::-1]
def words(kmer):
    nw=(len(kmer)+31)//32;ws=[0]*nw
    for i,c in enumerate(kmer):ws[i//32]|='ACGT'.index(c)<<(2*(i%32))
    return ws
def key(kmer,nb=10):
    ws=words(kmer);h=xxh3_64(b''.join(w.to_bytes(8,'little') for w in ws))
    return ((h*nb)>>64,tuple(ws))
def order_edges(reads,k,nb=10):
    """faithful SPAdes edge list: returns list of sequences (kept strand) in id order (id=2*i)"""
    kp=set()
    for r in reads:
        for i in range(len(r)-k):
            x=r[i:i+k+1];kp.add(min(x,rc(x)))
    out={};inn={}
    for x in kp:
        for w in (x,rc(x)):
            out.setdefault(w[:k],set()).add(w[k]);inn.setdefault(w[1:],set()).add(w[0])
    verts=set(out)|set(inn)
    canon=sorted({min(v,rc(v)) for v in verts},key=lambda v:key(v,nb))
    def junction(v):return not(len(out.get(v,()))==1 and len(inn.get(v,()))==1)
    def build(v,c):
        s=v+c;cur=s[1:]
        while not junction(cur) :
            n=next(iter(out[cur]));s+=n;cur=s[len(s)-k:]
            if len(s)>10**6:break
        return s
    res=[]
    for kh in canon:
        if not junction(kh):continue
        starts=[(kh,c) for c in 'ACGT' if c in out.get(kh,())]
        ki=rc(kh)
        if ki!=kh:starts+=[(ki,c) for c in 'ACGT' if c in out.get(ki,())]
        for v,c in starts:
            s=build(v,c)
            if s<rc(s):continue
            res.append(s)
    return res

import sys,os,random,json,subprocess,ctypes

def _xxh_lib():
    try:
        l=ctypes.CDLL('libxxhash.so.0')
        l.XXH3_64bits.restype=ctypes.c_uint64;l.XXH3_64bits.argtypes=[ctypes.c_char_p,ctypes.c_size_t]
        return l
    except OSError:
        return None

def rand_genome(rg,G,nrep):
    g=''.join(rg.choice('ACGT') for _ in range(G))
    for _ in range(nrep):
        L=rg.randrange(25,120);a=rg.randrange(0,G-L);b=rg.randrange(0,G-L)
        g=g[:b]+(g[a:a+L] if rg.random()<.5 else rc(g[a:a+L]))+g[b+L:]
    return g

def make_reads(rg,g,cov,L=100):
    out=[]
    for _ in range(len(g)*cov//L):
        st=rg.randrange(0,len(g)-L+1);r=g[st:st+L];out.append(rc(r) if rg.random()<.5 else r)
    return out

def main(a):
    cmd=a[0]
    if cmd=='vectors':
        lib=_xxh_lib();rg=random.Random(7);rows=[]
        for n in list(range(4,40))+[48,56,64,65,72,80,88,96,97,104,112,120,128]:
            for _ in range(3):
                b=bytes(rg.randrange(256) for _ in range(n));h=xxh3_64(b)
                if lib is not None and lib.XXH3_64bits(b,n)!=h:raise SystemExit('transcription differs from libxxhash at length %d'%n)
                rows.append({'hex':b.hex(),'xxh3_64':str(h)})
        with open(a[1],'w') as f:
            for r in rows:f.write(json.dumps(r)+'\n')
        print(len(rows),'vectors',('checked against libxxhash' if lib else 'libxxhash not found: transcription only'))
    elif cmd=='edges':
        reads=[l.strip() for l in open(a[1]) if not l.startswith('>')]
        for i,s in enumerate(order_edges(reads,int(a[2]),int(a[3]) if len(a)>3 else 10)):print(i,2*i+3,len(s),s)
    elif cmd=='verify':
        seed=int(a[1]);k=int(a[2]);thr=int(a[3]) if len(a)>3 else 1;rg=random.Random(seed)
        g=rand_genome(rg,6000,12);reads=make_reads(rg,g,30);w=f'edgeid_verify_{seed}_{k}_{thr}';os.makedirs(w,exist_ok=True)
        open(f'{w}/r.fa','w').write(''.join(f'>r{i}\n{r}\n' for i,r in enumerate(reads)))
        subprocess.run(['spades.py','--only-assembler','-s','r.fa','-o','out','-k',str(k),'-t',str(thr),'--disable-gzip-output'],cwd=w,capture_output=True)
        segs={}
        for l in open(f'{w}/out/assembly_graph_after_simplification.gfa'):
            p=l.split('\t')
            if p[0]=='S':segs[p[2]]=int(p[1])
        edges=order_edges(reads,k,10*thr);rows=sorted((segs[s],i) for i,s in enumerate(edges) if s in segs)
        ok=all(r[0]==2*r[1]+3 for r in rows)
        print('graph segments',len(segs),'initial edges',len(edges),'surviving unchanged',len(rows),'ids == 2*i+3:',ok)
        sys.exit(0 if ok and rows else 1)
    elif cmd=='gen':
        rg=random.Random(14);rows=[]
        for ci in range(24):
            k=rg.choice([15,17,21,25,31,41,55]);g=rand_genome(rg,rg.choice([400,700,1000]),rg.randrange(2,6));reads=make_reads(rg,g,rg.choice([15,25]),rg.choice([60,100]))
            reads=[r for r in reads if len(r)>k]
            for S in (10,40):
                rows.append({'k':k,'segments':S,'reads':reads,'edges':order_edges(reads,k,S)})
        with open(a[1],'w') as f:
            for r in rows:f.write(json.dumps(r)+'\n')
        print(len(rows),'rows')
    elif cmd=='real':
        out=a[-1];rows=[]
        for d in a[1:-1]:
            reads=[l.strip() for l in open(f'{d}/reads.fa') if not l.startswith('>')]
            ks=[int(x) for x in open(f'{d}/ks.txt').read().split(',')]
            real=[]
            cur=None
            for l in open(f'{d}/out/before_rr.fasta'):
                if l.startswith('>'):
                    if cur:real.append(cur)
                    cur=''
                else:cur+=l.strip()
            if cur:real.append(cur)
            row={'case':os.path.basename(d),'ks':ks,'reads':reads,'contigs':sorted(min(c,rc(c)) for c in real)}
            if os.path.exists(f'{d}/out/spades.log'):      # the k whose iteration ran the early tip clipper stage (F1221)
                import re
                early=[];cur=None
                for l in open(f'{d}/out/spades.log'):
                    m=re.search(r'== Running: \S*spades-core \S*/K(\d+)/configs/config.info',l)
                    if m:cur=int(m.group(1))
                    elif cur is not None and 'PROCEDURE == Early tip clipping' in l:early.append(cur)
                row['earlyTcKs']=early
            rows.append(row)
        with open(out,'w') as f:
            for r in rows:f.write(json.dumps(r)+'\n')
        print(len(rows),'rows')
    else:
        raise SystemExit(__doc__)

if __name__=='__main__':
    main(sys.argv[1:])
