#!/usr/bin/env python3
"""Differential oracle of the PrositeProfile search strategy: random artificial profiles, searched with the ORIGINAL pfsearch 2.3.

Usage: prosite_profile_pfsearch_random_oracle.py PFSEARCH OUTPUT_DIR [--fuzz FIRST COUNT linear|circular HARNESS]
  PFSEARCH: /usr/bin/pfsearch of the Debian/Ubuntu package pftools 3.2.12-1 (GPL-3, https://github.com/sib-swiss/pftools3)
  OUTPUT_DIR: tests/Seqeron/Seqeron.Genomics.Tests/TestData/Prosite; writes prosite_profile_random.dat (the profiles),
  prosite_profile_random.fa (one sequence per profile) and prosite_profile_random_pfsearch_oracle.tsv (accession, -C raw
  cut-off, -u or empty, then raw score, start, end, profile start, profile end offset and alignment of each match).
  The cases are chosen ones: pairs on which a repeated search for the globally best alignment differs from pfsearch.
  --fuzz writes COUNT cases from seed FIRST into OUTPUT_DIR instead and runs HARNESS (a .NET program that writes N.ours
  for every N.prf, N.fa, N.cut with the library), reporting the cases that differ.
"""
import os
import random
import re
import shutil
import subprocess
import sys

LINEAR = [12378, 11932, 10331, 12412, 10559, 11265, 12068, 11523, 11169, 12957, 12023, 12777, 10853, 10651, 10315, 10044, 12303, 12274, 11288, 10907, 11019, 10553, 11634, 10059, 10603, 10290, 12534, 11258, 11204, 12624]
CIRCULAR = [52840, 52359, 51238, 50048, 50491, 50874, 51974, 50546, 50926, 51376, 50928, 52837, 50822, 50221, 50525, 51235, 52168, 52078, 50351, 50629, 52062, 51521, 50735, 50208, 50750, 52472, 50368, 51310, 52722, 50461, 62086, 305785, 69849]


def gen(seed, circular):
    r=random.Random(seed)
    AA=r.choice(["ACDEFG","ACD","ACDEFGHIKLMNPQRSTVWY"])
    L=r.choice([r.randint(1,4),r.randint(3,25),r.randint(3,25),r.randint(25,70)])
    mode=r.random()
    if mode<0.4: n1=r.randint(1,L); n2=r.randint(n1,min(L,n1+r.choice([0,1,2,5,30])))
    else: n1=r.randint(1,min(3,L)); n2=r.randint(max(n1,L-2),L)
    sc=lambda a,b:r.randint(a,b)
    star=lambda a,b:'*' if r.random()<0.03 else str(r.randint(a,b))
    ins=lambda: "; ".join(f"{k}={star(a,b)}" for k,a,b in
          [("I",-12,2),("MI",-30,0),("MD",-30,0),("IM",-20,0),("DM",-20,0),("B0",-30,0),("B1",-50,0),("E0",-30,0),("E1",-50,0),("BI",-30,0),("BD",-30,0),("IE",-30,0),("DE",-30,0),("ID",-60,-10),("DI",-60,-10)] if r.random()<0.6)
    out=["ID   FZ; MATRIX.","AC   FZ00001;","DE   fuzz.",
         f"MA   /GENERAL_SPEC: ALPHABET='{AA}'; LENGTH={L};"+(" TOPOLOGY=CIRCULAR;" if circular else ""),
         f"MA   /DISJOINT: DEFINITION=PROTECT; N1={n1}; N2={n2};",
         "MA   /NORMALIZATION: MODE=1; FUNCTION=LINEAR; R1=1.0; R2=0.01; TEXT='x';",
         "MA   /CUT_OFF: LEVEL=0; SCORE=10; N_SCORE=1.1; MODE=1;",
         f"MA   /DEFAULT: M0={sc(-20,0)}; D={sc(-30,-3)}; I={sc(-12,0)}; MI={sc(-30,-1)}; MD={sc(-30,-1)}; IM={sc(-10,0)}; DM={sc(-10,0)}; B1={sc(-60,0)}; E1={sc(-60,0)}; BI={sc(-30,0)}; BD={sc(-30,0)}; IE={sc(-30,0)}; DE={sc(-30,0)};"]
    cons=""
    for i in range(L+1):
        if r.random()<0.3 and (i<L or not circular):
            s=ins()
            if s: out.append(f"MA   /I: {s};")
        if i<L:
            c=r.choice(AA); cons+=c
            scores=",".join(str(sc(8,30) if a==c else sc(-20,4)) for a in AA)
            extra=f" D={sc(-30,-1)};" if r.random()<0.2 else ""
            out.append(f"MA   /M: SY='{c}'; M={scores};{extra}")
    out.append("//")
    seq=""
    for _ in range(r.randint(1,8)):
        k=r.random()
        if k<0.3: seq+="".join(r.choice(AA) for _ in range(r.randint(1,30)))
        else:
            a=r.randint(0,L-1); b=r.randint(a+1,L)
            piece=list(cons[a:b] if k<0.6 else cons*(r.randint(1,3) if circular else 1))
            for j in range(len(piece)):
                if r.random()<0.12: piece[j]=r.choice(AA)
            if r.random()<0.4 and piece:
                p=r.randrange(len(piece))
                if r.random()<0.5: piece[p:p]=[r.choice(AA) for _ in range(r.randint(1,6))]
                else: del piece[p:p+r.randint(1,4)]
            seq+="".join(piece)
    seq=seq or "A"
    if r.random()<0.2: seq*=r.randint(2,6)
    cut=r.choice([sc(1,15),sc(10,60),sc(30,L*15+31),sc(-30,5)])
    unique=r.random()<0.15
    if r.random()<0.15: out[4]="MA   /DISJOINT: DEFINITION=UNIQUE;"
    return "\n".join(out)+"\n", seq, (f"{cut} u" if unique else str(cut))

HEADER = re.compile(r">\S+ +(?:\S+ +)?(-?\d+) pos\. +(\d+) - +(\d+) \[ *(-?\d+), *(-?\d+)\]")
def parse(text):
    rows=[]
    for m in ("\n"+text).split("\n>")[1:]:
        head,_,ali=m.partition("\n")
        h=HEADER.match(">"+head)
        rows.append("\t".join([h[1],h[2],h[3],h[4],h[5],ali.replace("\n","")]))
    return rows


def search(pfsearch, stem, cut):
    raw, *unique = cut.split()
    command = [pfsearch, "-f", "-r", "-x", "-z", "-v", *(["-u"] if unique else []), f"-C{raw}", stem + ".prf", stem + ".fa"]
    result = subprocess.run(command, capture_output=True, text=True, errors="replace")
    return parse(result.stdout), result.stderr


def write_case(directory, seed, circular):
    profile, sequence, cut = gen(seed, circular)
    stem = f"{directory}/{seed}"
    wrapped = "\n".join(sequence[i:i + 60] for i in range(0, len(sequence), 60))
    for suffix, text in ((".prf", profile), (".fa", ">s\n" + wrapped + "\n"), (".cut", cut)):
        with open(stem + suffix, "w") as handle:
            handle.write(text)
    return profile, wrapped, cut, stem


def fuzz(pfsearch, directory, first, count, circular, harness):
    shutil.rmtree(directory, ignore_errors=True)
    os.makedirs(directory)
    reference = {}
    for seed in range(first, first + count):
        stem, cut = write_case(directory, seed, circular)[3], gen(seed, circular)[2]
        reference[seed] = search(pfsearch, stem, cut)
    subprocess.run(["dotnet", harness, directory], check=True)
    differ, errors = [], 0
    for seed, (rows, stderr) in reference.items():
        # pfsearch stops ("Illegal alignment"), crashes, or prints an empty "match" at position 0: nothing to compare.
        if any(word in stderr for word in ("Illegal", "Error", "SIGSEGV")) or any(r.split("\t")[1] == "0" for r in rows):
            errors += 1
        elif sorted(rows) != sorted(line for line in open(f"{directory}/{seed}.ours").read().split("\n") if line):
            differ.append(seed)
    print("cases", count, "without reference result", errors, "differ", len(differ), differ[:20])


def main():
    pfsearch, out = sys.argv[1:3]
    if "--fuzz" in sys.argv:
        first, count, topology, harness = sys.argv[4:8]
        fuzz(pfsearch, out, int(first), int(count), topology == "circular", harness)
        return
    work = os.path.join(out, "random_work")
    os.makedirs(work, exist_ok=True)
    profiles, sequences, rows = [], [], []
    for seeds, circular in ((LINEAR, False), (CIRCULAR, True)):
        for seed in seeds:
            profile, sequence, cut, stem = write_case(work, seed, circular)
            accession = f"FZ{seed:06d}"
            profiles.append(profile.replace("AC   FZ00001;", f"AC   {accession};"))
            sequences.append(f">{accession}\n{sequence}\n")
            found, stderr = search(pfsearch, stem, cut)
            assert found and "Error" not in stderr, (seed, stderr)
            raw, *unique = cut.split()
            rows += [f"{accession}\t{raw}\t{unique[0] if unique else ''}\t{row}\n" for row in found]
    shutil.rmtree(work)
    with open(os.path.join(out, "prosite_profile_random.dat"), "w") as handle:
        handle.write("CC   Random artificial profiles written by tools/review/oracles/B14/prosite_profile_pfsearch_random_oracle.py.\n"
                     "CC   They are not PROSITE entries.\n//\n" + "".join(profiles))
    with open(os.path.join(out, "prosite_profile_random.fa"), "w") as handle:
        handle.write("".join(sequences))
    with open(os.path.join(out, "prosite_profile_random_pfsearch_oracle.tsv"), "w") as handle:
        handle.write("".join(rows))


if __name__ == "__main__":
    main()
