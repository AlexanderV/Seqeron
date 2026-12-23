"""Real gene data of the pfam and eml4_alk oracles (B23 WP13): gene bounds, gene models and the GRCh38 sequence of the current Ensembl release over REST (the locked files hold release 116)
and the protein domains of 14 fusion genes from the database file of the Arriba v2.5.1 release archive.
usage: real13.py <protein_domains_hg38_GRCh38_v2.5.1.gff3> <out dir>; writes <out dir>/real (pfam) and <out dir>/ea (eml4_alk)"""
import json, os, random, re, sys, time, urllib.request
domains, out = os.path.abspath(sys.argv[1]), sys.argv[2]
os.makedirs(out + "/real", exist_ok=True); os.makedirs(out + "/ea", exist_ok=True); os.chdir(out)
def get(path, kind):
    for attempt in range(5):
        try:
            request = urllib.request.Request("https://rest.ensembl.org" + path, headers={"User-Agent": "Seqeron-review/1.0", "Content-Type": kind})
            return urllib.request.urlopen(request, timeout=60).read().decode()
        except OSError as error: last = error; time.sleep(2 ** attempt)
    raise SystemExit(f"{path}: {last}")

G = []
for g in "EML4 ALK BCR ABL1 KIF5B RET ETV6 NTRK3 TMPRSS2 ERG FGFR3 TACC3 CD74 ROS1".split():
    j = json.loads(get(f"/lookup/symbol/homo_sapiens/{g}", "application/json"))
    G.append([g, j["id"], j["seq_region_name"], str(j["start"]), str(j["end"]), "+" if j["strand"] == 1 else "-", j["canonical_transcript"], j["assembly_name"]])
    if g in ("EML4", "ALK"): open(f"real/{g}.gff3", "w").write(get(f"/overlap/id/{j['id']}?feature=gene;feature=transcript;feature=exon;feature=cds", "text/x-gff3"))
names = {g[0] for g in G}
excerpt = [l for l in open(domains) if l[0] != "#" and re.search("gene_name=([^;]*)", l).group(1) in names]
for f in ("real", "ea"): open(f + "/domains.gff3", "w").write("".join(excerpt))

# cases of the pfam oracle: breakpoints at, around and inside the domains
r = random.Random(13); D = {}
with open("real/genes.gtf", "w") as o:
    for g, i, c, s, e, st, t, _ in G:
        for f in ("gene", "exon", "CDS"): print(c, "ensembl", f, s, e, ".", st, "0" if f == "CDS" else ".", f'gene_id "{i}"; gene_name "{g}"; transcript_id "{t}";', sep="\t", file=o)
for l in excerpt:
    f = l.split("\t"); D.setdefault(f[8].split("gene_name=")[1].split(";")[0], []).append((int(f[3]), int(f[4])))
def pos(g):
    s, e = int(g[3]), int(g[4])
    if r.random() < .75: a, b = r.choice(D[g[0]]); return min(max(r.choice((a - 1, a, a + 1, (a + b) // 2, r.randint(a, b), b - 1, b, b + 1)), s), e)
    return r.randint(s, e)
with open("real/cases.tsv", "w") as o:
    for _ in range(3000):
        a, b = r.sample(G, 2); d5 = a[5] == "+"; d3 = b[5] != "+"
        if r.random() < .04: d5 = not d5
        if r.random() < .04: d3 = not d3
        print(a[0], pos(a), int(d5), b[0], pos(b), int(d3), sep="\t", file=o)

# EML4::ALK: all isoforms, exon-end breakpoints of the known variants and random ones
B = {"ALK":(29190995,29921586),"EML4":(42169312,42332548)}
g = bytearray(b"N" * 42340000)
for n, (s, e) in B.items():
    q = "".join(get(f"/sequence/region/human/2:{a}..{min(a + 249999, e)}:1?coord_system_version=GRCh38", "text/plain").strip() for a in range(s, e + 1, 250000)); assert len(q) == e - s + 1
    g[s - 1:e] = q.upper().encode()
g = g.decode(); open("ea/genome.fa", "w").write(">2\n" + g + "\n")
gtf=[]; gff=["##gff-version 3"]; iso={}
att=lambda s: dict(x.split("=",1) for x in s.strip().split(";") if "=" in x)
for n in B:
    rows=[l.rstrip("\n").split("\t") for l in open(f"real/{n}.gff3") if l[0]!="#"]
    G=[r for r in rows if r[2]=="gene" and att(r[8]).get("Name")==n][0]; gid=att(G[8])["gene_id"]; st=G[6]
    T={att(r[8])["ID"]:r for r in rows if r[2]=="mRNA" and att(r[8])["Parent"]=="gene:"+gid}
    keep=[G]+[r for r in rows if att(r[8]).get("ID") in T or att(r[8]).get("Parent") in T]; gff+=["\t".join(r) for r in keep]
    gtf.append("\t".join(G[:8]+[f'gene_id "{gid}"; gene_name "{n}";']))
    for t,r in T.items():
        tid=att(r[8])["transcript_id"]; ex=sorted((int(x[3]),int(x[4])) for x in rows if x[2]=="exon" and att(x[8])["Parent"]==t); cd=sorted([int(x[3]),int(x[4]),x[7]] for x in rows if x[2]=="CDS" and att(x[8])["Parent"]==t)
        bases=[p for a,b,_ in cd for p in range(a,b+1)]
        if st=="-": bases.reverse()
        comp=dict(zip("ACGTN","TGCAN")); rd=lambda p: g[p-1] if st=="+" else comp[g[p-1]]
        s="".join(map(rd,bases)); stop=s[-3:] in("TAA","TAG","TGA") and len(s)%3==0; tags=("" if s.startswith("ATG") else ' tag "cds_start_NF"; tag "mRNA_start_NF";')+("" if stop else ' tag "cds_end_NF";')
        a_=f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{n}";{tags}'; cut=set(bases[-3:]) if stop else set()
        gtf.append("\t".join(["2","e","transcript",str(ex[0][0]),str(ex[-1][1]),".",st,".",a_])); iso.setdefault(n,[]).append((tid,ex,st,cd,s,stop))
        for a,b in ex: gtf.append("\t".join(["2","e","exon",str(a),str(b),".",st,".",a_]))
        for a,b,ph in cd:
            q=[p for p in range(a,b+1) if p not in cut]
            if q: gtf.append("\t".join(["2","e","CDS",str(q[0]),str(q[-1]),".",st,ph,a_]))
            for feat,sel in (("start_codon",bases[:3] if s.startswith("ATG") else []),("stop_codon",bases[-3:] if stop else [])):
                z=[p for p in range(a,b+1) if p in sel]
                if z: gtf.append("\t".join(["2","e",feat,str(z[0]),str(z[-1]),".",st,".",a_]))
open("ea/genes.gtf","w").write("\n".join(gtf)+"\n"); open("ea/genes.gff3","w").write("\n".join(gff)+"\n")
for n in iso:
    for t,ex,st,cd,s,stop in iso[n]: print(n,t,len(ex),"exons cds",len(s),"ATG" if s[:3]=="ATG" else s[:3],"stop" if stop else "no stop")
r=random.Random(5); can={"EML4":"ENST00000318522","ALK":"ENST00000389048"}; C=[]
E={n:next(x for x in iso[n] if x[0]==can[n]) for n in can}; e5=E["EML4"][1]; e3=E["ALK"][1][::-1]
nm=[]
for a in (2,6,13,14,15,17,18,20): nm.append((f"E{a};A20",e5[a-1][1],e3[19][1]))
for _ in range(260):
    x,y=r.choice(iso["EML4"]),r.choice(iso["ALK"])
    p5=r.choice([r.choice(x[1])[1],r.randint(*r.choice(x[1])),r.randint(x[1][0][0],x[1][-1][1])]); p3=r.choice([r.choice(y[1])[1],r.randint(*r.choice(y[1])),r.randint(y[1][0][0],y[1][-1][1])]); nm.append((f"r{_}",p5,p3))
with open("ea/cases.tsv","w") as o:
    for n,p5,p3 in nm: print(n,"EML4","ALK",p5-1,p3-1,1,1,".",".",".",sep="\t",file=o)
