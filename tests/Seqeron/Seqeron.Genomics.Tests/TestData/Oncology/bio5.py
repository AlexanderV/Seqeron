"""Biopython vectors of OncologyAnalyzer_FusionBiopythonCrossCheck_Tests (pip install biopython; written with 1.8x).  usage: bio5.py [print]: compares with the lines of that class or writes them."""
import os, random, sys
from Bio.Seq import Seq
rng=random.Random(11)
CODONS=[a+b+c for a in "ACGT" for b in "ACGT" for c in "ACGT"]
NOSTOP=[c for c in CODONS if c not in("TAA","TAG","TGA")]
def cds(n,stops):
    pool=CODONS if stops else NOSTOP
    return "ATG"+"".join(rng.choice(pool) for _ in range(n-1))
def tr(s): return str(Seq(s[:3*(len(s)//3)]).translate(table=1))
rows=[]
for i in range(150):
    stops = i%3==0
    c5s=cds(rng.randint(20,30),stops); c3s=cds(rng.randint(20,30),stops)
    c5=rng.randint(0,len(c5s)); off=rng.randint(0,len(c3s))
    if i%2==0:
        cand=[o for o in range(len(c3s)+1) if o%3==c5%3]; off=rng.choice(cand)
    chim=c5s[:c5]+c3s[off:]
    full=tr(chim); pep=str(Seq(chim[:3*(len(chim)//3)]).translate(table=1,to_stop=True))
    hasstop = "*" in full
    # independent in-frame call (Biopython): 3' tail residues in the chimeric peptide equal the 3' reference protein tail
    ref3=tr(c3s)
    first=-(-off//3)*3                      # first whole reference codon of the 3' CDS in the suffix
    k=(len(c3s)-first)//3
    # chimeric residue index of 3' codon starting at offset first: chimeric position c5+(first-off)
    pos=c5+(first-off)
    inframe_bio=None
    if pos%3==0 and k>=1:
        tail=tr(chim[pos:]); inframe_bio = (tail==ref3[first//3:first//3+len(tail)])
    elif k>=1:
        tail=tr(chim[pos+ (3-pos%3)%3:]); inframe_bio=False if k>=8 and tail!=ref3[first//3:first//3+len(tail)] else None
    decisive = k>=8
    stopidx = full.find("*")
    rows.append((c5s,c3s,c5,off,pep,"*" in full and True, stopidx, inframe_bio if decisive else None))
def q(s): return '"'+s+'"'
lines = [f'        ({q(r[0])}, {q(r[1])}, {r[2]}, {r[3]}, {q(r[4])}, {r[6]}, {"null" if r[7] is None else str(r[7]).lower()}),' for r in rows]
if sys.argv[-1] == "print": print("\n".join(lines)); sys.exit()
here = os.path.dirname(os.path.abspath(__file__))
stored = [l.rstrip("\n") for l in open(here + "/../../Unit/Oncology/OncologyAnalyzer_FusionBiopythonCrossCheck_Tests.cs", encoding="utf-8-sig") if l.startswith('        ("')]
bad = sum(a != b for a, b in zip(lines, stored)) + abs(len(lines) - len(stored))
print(f"biopython: {len(lines)} vectors, {bad} differ from the test class"); sys.exit(bad != 0)
