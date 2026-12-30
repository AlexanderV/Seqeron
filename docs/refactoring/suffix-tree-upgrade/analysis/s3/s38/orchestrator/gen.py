import os
ROOT = os.environ.get('S38O', os.getcwd())  # the work area of the verification (containers, corpora, baselines)
WT = os.environ.get('S38WT', os.path.dirname(ROOT))  # the directory that holds the worktrees (m0, m1, o68)
DOTNET = os.path.expanduser('~/.dotnet')
import random, sys, os
# own generator for S3.8 differential: separators rotate, r and n hit the width / block edges
SEPS = list("RYKMSWN#$|*~!@") 
RS = [1,2,3,4,5,7,8,9,15,16,17,31,32,33,63,64,65,100]
def make(seed, outdir, count, start_id=0, big=False):
    rnd = random.Random(seed)
    man = []
    for i in range(count):
        cid = start_id + i
        sep = SEPS[cid % len(SEPS)]
        fam = rnd.choice(['rand','rand','equal','tandem','empties','edge','small'])
        r = rnd.choice(RS) if fam != 'small' else rnd.choice([1,2,3])
        base = "ACGT" if sep != 'N' else "ACGT"
        alpha = base + ("N" if (sep != 'N' and rnd.random() < 0.25) else "")
        if rnd.random() < 0.3: alpha = alpha[:rnd.choice([1,2])]
        docs = []
        if fam == 'edge':
            # make n = sum(len) + r - 1 land near a multiple of 512 minus 2 (DOCBITS blocks) or 64
            target = rnd.choice([510,511,512,513,514,1022,1023,1024,1025,1026,62,63,64,65,66])
            tot = max(0, target - (r-1))
            cuts = sorted(rnd.randint(0, tot) for _ in range(r-1))
            lens = [b-a for a,b in zip([0]+cuts, cuts+[tot])]
        elif fam == 'empties':
            lens = [rnd.choice([0,0,1,2,5]) for _ in range(r)]
        elif fam == 'small':
            lens = [rnd.choice([0,1,2,3,4]) for _ in range(r)]
        else:
            lens = [rnd.randint(0, 24) for _ in range(r)]
        for L in lens:
            if fam == 'equal': docs.append(alpha[0]*L)
            elif fam == 'tandem':
                u = ''.join(rnd.choice(alpha) for _ in range(rnd.randint(1,3)))
                docs.append((u*(L//len(u)+1))[:L])
            else: docs.append(''.join(rnd.choice(alpha) for _ in range(L)))
        fa = os.path.join(outdir, f"c{cid}.fa")
        with open(fa,'w') as f:
            for k,d in enumerate(docs):
                f.write(f">d{k}\n")
                for j in range(0, len(d), 60): f.write(d[j:j+60]+"\n")
        # queries
        T = sep.join(docs)
        pats = set()
        for L in (1,2,3):
            subs = {T[p:p+L] for p in range(len(T)-L+1)}
            subs = [s for s in subs if sep not in s]
            rnd.shuffle(subs); pats.update(subs[:25 if L>1 else 8])
        for _ in range(25):
            d = rnd.choice([x for x in docs if x] or ['A'])
            L = rnd.randint(2, min(14, len(d)) ) if len(d) >= 2 else 1
            p = rnd.randint(0, len(d)-L); pats.add(d[p:p+L])
        for _ in range(8): pats.add(''.join(rnd.choice("ACGTN") for _ in range(rnd.randint(1,6))))
        # a letter whose complement is the separator, and the separator itself
        comp = {'R':'Y','Y':'R','K':'M','M':'K','S':'S','W':'W','N':'N'}
        if sep in comp: pats.add("A"+comp[sep]); pats.add(comp[sep])
        pats.add("A"+sep); pats.add(sep)
        pats = [p for p in pats if p]
        with open(os.path.join(outdir, f"c{cid}.q"),'w') as f:
            f.write("\n".join(pats)+"\n")
        man.append(f"{cid}\t{sep}\tc{cid}.fa")
    with open(os.path.join(outdir,"manifest.tsv"),'a') as f: f.write("\n".join(man)+"\n")
if __name__=="__main__":
    seed=int(sys.argv[1]); out=sys.argv[2]; cnt=int(sys.argv[3]); st=int(sys.argv[4]) if len(sys.argv)>4 else 0
    os.makedirs(out,exist_ok=True); make(seed,out,cnt,st)
