"""Selects the vectors of OncologyAnalyzer_ArribaFrameOracle_Tests from the runs of gen5.py + harness5 and compares them with the lines of that class ("print" as last argument writes them instead).
usage: select5.py <dir>:<offset> ... [print]   (<dir> holds genes.json and out.tsv; the locked vectors are the seeds 3, 4 and 5, 4000 cases each, offset = seed * 100000)
Columns: id, site5, site3, 5' coding bases, start phase of the 3' part, 5' stop codon retained, 3' coding bases, frame of the peptide, frame of Arriba, frame of the site-level rule, peptide."""
import collections, json, os, random, sys
def m_of(g, pos):
    for (st,en,ma,mb) in g["exons"]:
        if st <= pos <= en:
            return ma + (pos-st) if g["strand"]=="+" else ma + (en-pos)
    return None
def feats5(g, pos):
    ex = g["exons"]; plus = g["strand"]=="+"; u5=g["u5"]; cl=g["cds_len"]
    m = m_of(g,pos)
    def cds_in(ma,mb): # coding bases in mRNA interval [ma,mb)
        return max(0, min(mb,u5+cl)-max(ma,u5))
    if m is not None:
        return dict(c5=cds_in(0,m+1), tail5=0, m=m, has=True, mret=m+1)
    first,last = ex[0][0], ex[-1][1]
    if pos > last: # beyond genome-high end
        if plus: return dict(c5=cl, tail5=pos-last, has=True, mret=g['mlen'])
        return dict(c5=0, tail5=pos-last, has=False)   # '-' : upstream-intergenic -> no gene
    if pos < first:
        if plus: return dict(c5=0, tail5=first-pos, has=False)
        return dict(c5=cl, tail5=first-pos, has=True, mret=g['mlen'])
    # intron
    if plus:
        i = max(k for k,(st,en,ma,mb) in enumerate(ex) if en < pos)
        c = cds_in(0, ex[i][3]); return dict(c5=c, tail5=pos-ex[i][1], has=True, mret=ex[i][3])
    else:
        i = min(k for k,(st,en,ma,mb) in enumerate(ex) if st > pos)
        c = cds_in(0, ex[i][3]); return dict(c5=c, tail5=ex[i][0]-pos, has=True, mret=ex[i][3])
def feats3(g, pos):
    ex = g["exons"]; plus = g["strand"]=="+"; u5=g["u5"]; cl=g["cds_len"]
    m = m_of(g,pos)
    if m is not None:
        return dict(co=m-u5, tail3=0, has=True)
    first,last = ex[0][0], ex[-1][1]
    if pos < first:
        if plus: return dict(co=-u5, tail3=first-pos, has=True)
        return dict(co=0, tail3=0, has=False)
    if pos > last:
        if plus: return dict(co=0, tail3=0, has=False)
        return dict(co=-u5, tail3=pos-last, has=True)
    if plus:
        i = min(k for k,(st,en,ma,mb) in enumerate(ex) if st > pos)
        return dict(co=ex[i][2]-u5, tail3=ex[i][0]-pos, has=True)
    else:
        i = max(k for k,(st,en,ma,mb) in enumerate(ex) if en < pos)
        return dict(co=ex[i][2]-u5, tail3=pos-ex[i][1], has=True)
def site_rule(r):   # ClassifyJunctionFrame without the sequence
    f5,f3=r["f5"],r["f3"]; s5,s3=r["s5"],r["s3"]
    g5=genes[r["a"]]; g3=genes[r["b"]]
    if s5=="5'UTR": return "."
    if s5=="3'UTR": return "stop-codon"
    cds_complete = f5["has"] and f5.get("mret",0)>=g5["u5"]+g5["cds_len"]+3 and s5!="CDS"
    if s5=="intergenic" and not f5["has"]: return "."
    if f5["c5"]==0 and not cds_complete: return "."
    if cds_complete: return "stop-codon"
    if f5["c5"]<3: return "out-of-frame"
    R3 = 0 if not f3["has"] else max(0, g3["cds_len"]-max(f3["co"],0))
    if s3=="3'UTR" or R3<3: return "out-of-frame"
    T=f5["c5"]+f5["tail5"]+f3["tail3"]
    return "in-frame" if (T-f3["co"])%3==0 else "out-of-frame"

SITE = {"CDS": "Cds", "5'UTR": "FivePrimeUtr", "3'UTR": "ThreePrimeUtr", "intron": "Intron", "intergenic": "Intergenic"}
FRAME = {"in-frame": "InFrame", "out-of-frame": "OutOfFrame", "stop-codon": "StopCodon", ".": "NotPredicted"}
PEPTIDE = dict(FRAME, **{".": "Unknown"})
agree, differ, total = collections.defaultdict(list), [], 0
for run in [a for a in sys.argv[1:] if a != "print"]:
    folder, offset = run.rsplit(":", 1); genes = json.load(open(folder + "/genes.json"))
    for line in open(folder + "/out.tsv"):
        cid, a, b, _, _, p5, p3, s5, s3, rf, pep = line.rstrip("\n").split("\t")[:11]
        a, b = int(a), int(b)
        if s5 not in SITE or s3 not in SITE or (pep != "." and "|" not in pep): continue
        f5, f3 = feats5(genes[a], int(p5)), feats3(genes[b], int(p3)); r = dict(a=a, b=b, s5=s5, s3=s3, f5=f5, f3=f3); total += 1
        stop = f5["has"] and f5.get("mret", 0) >= genes[a]["u5"] + genes[a]["cds_len"] + 3 and s5 != "CDS"
        rest = 0 if not f3["has"] else max(0, genes[b]["cds_len"] - max(f3["co"], 0))
        v = (int(offset) + int(cid), s5, s3, f5["c5"], (f3["co"] - f5["tail5"] - f3["tail3"]) % 3, stop, rest, rf, site_rule(r), pep)
        if v[8] == rf: agree[s5, s3, rf].append(v)
        else: differ.append(v)
print(f"{total} fusions, {len(differ)} sequence dependent", file=sys.stderr)
rng, chosen = random.Random(7), []
for _, rows in sorted(agree.items()): rng.shuffle(rows); chosen += rows[:4]
rng.shuffle(differ); chosen += differ[:16]
lines = [f'        ({i}, Site.{SITE[s5]}, Site.{SITE[s3]}, {c5}, {p}, {str(stop).lower()}, {r3}, Frame.{PEPTIDE[rf]}, BFrame.{FRAME[rf]}, BFrame.{FRAME[rule]}, "{pep}"),'
         for i, s5, s3, c5, p, stop, r3, rf, rule, pep in chosen]
if sys.argv[-1] == "print": print("\n".join(lines)); sys.exit()
here = os.path.dirname(os.path.abspath(__file__))
stored = [l.rstrip("\n") for l in open(here + "/../../Unit/Oncology/OncologyAnalyzer_ArribaFrameOracle_Tests.cs", encoding="utf-8-sig") if l.startswith("        (") and "Site." in l]
bad = sum(a != b for a, b in zip(lines, stored)) + abs(len(lines) - len(stored))
print(f"frames: {len(lines)} vectors, {bad} differ from the test class"); sys.exit(bad != 0)
