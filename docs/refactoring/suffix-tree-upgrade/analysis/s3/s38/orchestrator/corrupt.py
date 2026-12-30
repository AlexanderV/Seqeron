import os
ROOT = os.environ.get('S38O', os.getcwd())  # the work area of the verification (containers, corpora, baselines)
WT = os.environ.get('S38WT', os.path.dirname(ROOT))  # the directory that holds the worktrees (m0, m1, o68)
DOTNET = os.path.expanduser('~/.dotnet')
import struct, os, sys, random
import cmp
def reseal_header(b):
    ns=struct.unpack_from('<i',b,48)[0]
    crc=cmp.crc32c(bytes(b[0:124])+bytes(b[128:128+64*ns]))
    struct.pack_into('<I',b,124,crc)
def entry_off(i): return 128+64*i
def setf(b,i,field,val):
    o=entry_off(i)
    fmt={'kind':('<i',0),'flags':('<i',4),'off':('<q',8),'len':('<q',16),'count':('<q',24),'ew':('<i',32),'codec':('<i',36),'p0':('<q',40),'p1':('<q',48),'crc':('<I',56)}[field]
    struct.pack_into(fmt[0],b,o+fmt[1],val)
def getf(b,i,field):
    o=entry_off(i)
    fmt={'kind':('<i',0),'flags':('<i',4),'off':('<q',8),'len':('<q',16),'count':('<q',24),'ew':('<i',32),'codec':('<i',36),'p0':('<q',40),'p1':('<q',48),'crc':('<I',56)}[field]
    return struct.unpack_from(fmt[0],b,o+fmt[1])[0]
def reseal_entry(b,i):
    off,ln=getf(b,i,'off'),getf(b,i,'len')
    setf(b,i,'crc',cmp.crc32c(bytes(b[off:off+ln])))
    reseal_header(b)
def ops(kind,r,n):
    """list of (name, function(b, idx) -> bool applicable) for the entry idx of a section"""
    L=[]
    def op(name):
        def deco(f): L.append((name,f)); return f
        return deco
    @op('flip_payload_noreseal')
    def _(b,i):
        o,l=getf(b,i,'off'),getf(b,i,'len'); b[o+l//2]^=0x10; return True
    @op('flip_payload_resealed')
    def _(b,i):
        o,l=getf(b,i,'off'),getf(b,i,'len'); b[o+l//3]^=0x01; reseal_entry(b,i); return True
    @op('flags_no_crc')
    def _(b,i): setf(b,i,'flags',0); reseal_header(b); return True
    @op('flags_required')
    def _(b,i): setf(b,i,'flags',getf(b,i,'flags')|1); reseal_header(b); return True
    @op('count_plus1')
    def _(b,i): setf(b,i,'count',getf(b,i,'count')+1); reseal_header(b); return True
    @op('count_minus1')
    def _(b,i): setf(b,i,'count',getf(b,i,'count')-1); reseal_header(b); return True
    @op('elemwidth_8')
    def _(b,i): setf(b,i,'ew',8); reseal_header(b); return True
    @op('codec_0')
    def _(b,i): setf(b,i,'codec',0); reseal_header(b); return True
    @op('codec_2')
    def _(b,i): setf(b,i,'codec',2); reseal_header(b); return True
    @op('param0_plus1')
    def _(b,i): setf(b,i,'p0',getf(b,i,'p0')+1); reseal_header(b); return True
    @op('param0_minus1')
    def _(b,i):
        if getf(b,i,'p0')<=1: return False
        setf(b,i,'p0',getf(b,i,'p0')-1); reseal_header(b); return True
    @op('param1_plus1')
    def _(b,i): setf(b,i,'p1',getf(b,i,'p1')+1); reseal_header(b); return True
    @op('param1_minus1')
    def _(b,i):
        if getf(b,i,'p1')<=1: return False
        setf(b,i,'p1',getf(b,i,'p1')-1); reseal_header(b); return True
    @op('length_minus8')
    def _(b,i): setf(b,i,'len',getf(b,i,'len')-8); reseal_header(b); return True
    @op('length_plus8')
    def _(b,i): setf(b,i,'len',getf(b,i,'len')+8); reseal_header(b); return True
    @op('offset_beyond_eof')
    def _(b,i): setf(b,i,'off',len(b)+4096); reseal_header(b); return True
    @op('offset_misaligned')
    def _(b,i): setf(b,i,'off',getf(b,i,'off')+1); reseal_header(b); return True
    @op('second_section_same_kind')
    def _(b,i):
        ns=struct.unpack_from('<i',b,48)[0]
        if 128+64*(ns+1)>4096: return False
        b[entry_off(ns):entry_off(ns)+64]=b[entry_off(i):entry_off(i)+64]
        struct.pack_into('<i',b,48,ns+1); reseal_header(b); return True
    @op('collection_removed')
    def _(b,i):
        ns=struct.unpack_from('<i',b,48)[0]
        for j in range(ns):
            if getf(b,j,'kind')==16: setf(b,j,'kind',99); reseal_header(b); return True
        return False
    @op('version_1_1')
    def _(b,i): struct.pack_into('<H',b,10,1); reseal_header(b); return True
    @op('version_1_0')
    def _(b,i): struct.pack_into('<H',b,10,0); reseal_header(b); return True
    @op('truncate_100')
    def _(b,i): del b[-100:]; return True
    if kind==17:
        w=max(1,(r-1).bit_length()) if r>1 else 1
        @op('docarray_value_ge_r')
        def _(b,i):
            if (1<<w)-1 < r: return False
            o=getf(b,i,'off'); 
            # entry 1 := 2^w-1
            for k in range(w):
                bit=1*w+k; b[o+(bit>>3)]|=1<<(bit&7)
            reseal_entry(b,i); return True
        @op('docarray_spare_word')
        def _(b,i):
            o,l=getf(b,i,'off'),getf(b,i,'len'); b[o+l-1]=1; reseal_entry(b,i); return True
        @op('docarray_two_entries_swapped')
        def _(b,i):
            o=getf(b,i,'off'); n1=getf(b,i,'count')
            def g(k):
                v=0
                for t in range(w):
                    bit=k*w+t
                    if (b[o+(bit>>3)]>>(bit&7))&1: v|=1<<t
                return v
            def s(k,v):
                for t in range(w):
                    bit=k*w+t
                    if (v>>t)&1: b[o+(bit>>3)]|=1<<(bit&7)
                    else: b[o+(bit>>3)]&=~(1<<(bit&7))&0xFF
            for a in range(1,n1):
                for c in range(a+1,min(n1,a+40)):
                    if g(a)!=g(c): va,vc=g(a),g(c); s(a,vc); s(c,va); reseal_entry(b,i); return True
            return False
    if kind==18:
        w=r.bit_length()
        @op('doccount_value_gt_r')
        def _(b,i):
            if (1<<w)-1 <= r: return False
            o=getf(b,i,'off')
            for k in range(w):
                bit=1*w+k; b[o+(bit>>3)]|=1<<(bit&7)
            reseal_entry(b,i); return True
        @op('doccount_spare_word')
        def _(b,i):
            o,l=getf(b,i,'off'),getf(b,i,'len'); b[o+l-1]=1; reseal_entry(b,i); return True
        @op('doccount_value_in_range_wrong')
        def _(b,i):
            # an in-range wrong count at a position that matters: set entry 2 to 1 or 2 by xor 1 on bit 0 of entry 2
            o=getf(b,i,'off'); bit=2*w; b[o+(bit>>3)]^=1<<(bit&7); reseal_entry(b,i); return True
    if kind==19:
        @op('docbits_clear_start0')
        def _(b,i):
            o=getf(b,i,'off'); b[o]&=0xFE; reseal_entry(b,i); return True
        @op('docbits_final_count_plus1')
        def _(b,i):
            o,l=getf(b,i,'off'),getf(b,i,'len'); v=struct.unpack_from('<I',b,o+l-4)[0]; struct.pack_into('<I',b,o+l-4,v+1); reseal_entry(b,i); return True
        @op('docbits_moved_start')
        def _(b,i):
            # move the start of the last document within its byte or block if possible: clear one start, set a non-start bit in the same block
            o=getf(b,i,'off'); 
            # find a set bit at position >=1 and a clear bit within the same 64-byte block (not set)
            blk=bytes(b[o:o+64])
            for p in range(1,512):
                if (blk[p>>3]>>(p&7))&1:
                    for q in range(0,512):
                        if q!=p and not (blk[q>>3]>>(q&7))&1:
                            b[o+(p>>3)]&=~(1<<(p&7))&0xFF; b[o+(q>>3)]|=1<<(q&7); reseal_entry(b,i); return True
            return False
        @op('docbits_extra_start')
        def _(b,i):
            o=getf(b,i,'off'); blk=bytes(b[o:o+64])
            for q in range(1,512):
                if not (blk[q>>3]>>(q&7))&1: b[o+(q>>3)]|=1<<(q&7); reseal_entry(b,i); return True
            return False

    if kind in (17,18):
        w = (max(1,(r-1).bit_length()) if r>1 else 1) if kind==17 else r.bit_length()
        used=(n+1)*w
        ub=(used+7)>>3; uw=(used+63)//64
        @op('pad_partial_bit')
        def _(b,i):
            if used & 7 == 0: return False
            o=getf(b,i,'off'); b[o+ub-1]|=1<<(used&7); reseal_entry(b,i); return True
        @op('pad_word_first_byte')
        def _(b,i):
            if ub >= 8*uw: return False
            o=getf(b,i,'off'); b[o+ub]=1; reseal_entry(b,i); return True
        @op('pad_word_last_byte')
        def _(b,i):
            if ub >= 8*uw: return False
            o=getf(b,i,'off'); b[o+8*uw-1]=0x80; reseal_entry(b,i); return True
    if kind==19:
        B=(n+2+511)//512
        @op('docbits_pad_first_bit')
        def _(b,i):
            q=n+2
            if q>=512*B: return False
            o=getf(b,i,'off'); b[o+(q>>3)]|=1<<(q&7); reseal_entry(b,i); return True
        @op('docbits_pad_last_bit')
        def _(b,i):
            q=512*B-1
            if q<=n+1: return False
            o=getf(b,i,'off'); b[o+(q>>3)]|=1<<(q&7); reseal_entry(b,i); return True
        @op('docbits_pad_whole_byte')
        def _(b,i):
            q=((n+2+7)>>3)  # first full byte past the used bits
            if q>=64*B: return False
            o=getf(b,i,'off'); b[o+q]=0xFF; reseal_entry(b,i); return True

    if kind==17:
        w17 = max(1,(r-1).bit_length()) if r>1 else 1
        def setval(b,i,k,v):
            o=getf(b,i,'off')
            for t in range(w17):
                bit=k*w17+t
                if (v>>t)&1: b[o+(bit>>3)]|=1<<(bit&7)
                else: b[o+(bit>>3)]&=~(1<<(bit&7))&0xFF
        @op('docarray_entry0_ge_r')
        def _(b,i):
            if (1<<w17)-1 < r: return False
            setval(b,i,0,(1<<w17)-1); reseal_entry(b,i); return True
        @op('docarray_last_entry_ge_r')
        def _(b,i):
            if (1<<w17)-1 < r: return False
            setval(b,i,n,(1<<w17)-1); reseal_entry(b,i); return True
    if kind==18:
        w18=r.bit_length()
        def setval2(b,i,k,v):
            o=getf(b,i,'off')
            for t in range(w18):
                bit=k*w18+t
                if (v>>t)&1: b[o+(bit>>3)]|=1<<(bit&7)
                else: b[o+(bit>>3)]&=~(1<<(bit&7))&0xFF
        @op('doccount_entry0_gt_r')
        def _(b,i):
            if (1<<w18)-1 <= r: return False
            setval2(b,i,0,(1<<w18)-1); reseal_entry(b,i); return True
        @op('doccount_last_entry_gt_r')
        def _(b,i):
            if (1<<w18)-1 <= r: return False
            setval2(b,i,n,(1<<w18)-1); reseal_entry(b,i); return True
    return L
def make(src,outdir,tag):
    d,ver,ents=cmp.parse(src)
    docs=cmp.read_docs(src.rsplit('.',2)[0]+'.fa')
    man=None
    r=len(docs); n=sum(map(len,docs))+r-1
    made=[]
    for kind in (17,18,19):
        idx=[j for j,e in enumerate(ents) if e['kind']==kind][0]
        for name,f in ops(kind,r,n):
            b=bytearray(d)
            if not f(b,idx): continue
            p=os.path.join(outdir,f"{tag}.k{kind}.{name}.sesa")
            open(p,'wb').write(b); made.append((p,kind,name))
    return made
if __name__=="__main__":
    run=sys.argv[1]; outdir=sys.argv[2]; cids=sys.argv[3].split(',')
    os.makedirs(outdir,exist_ok=True)
    lst=open(os.path.join(outdir,'list.txt'),'w'); meta=open(os.path.join(outdir,'meta.tsv'),'w')
    tot=0
    for cid in cids:
        for p,kind,name in make(f"{run}/c{cid}.all.sesa",outdir,f"c{cid}"):
            lst.write(p+"\n"); meta.write(f"{p}\t{cid}\t{kind}\t{name}\n"); tot+=1
    print(tot,'damaged containers')
