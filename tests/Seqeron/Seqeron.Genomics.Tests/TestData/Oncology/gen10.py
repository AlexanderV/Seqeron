import random, sys
seed = int(sys.argv[1]); n_cov = int(sys.argv[2]); n_ev = int(sys.argv[3]); n_vi = int(sys.argv[4])
rng = random.Random(seed)
out = []
def rnd(n): return "".join(rng.choice("ACGT") for _ in range(n))
def mutate(s, m): return "".join(rng.choice("ACGT") if rng.random() < m else c for c in s)
CIG = ["50M", "40M", "20M200N30M", "10S40M", "40M10S", "25M3I22M", "30M5D20M", "5H45M", "20=5X25=", "10M1P40M", "35M"]
def pair_read(c, p, ins=150, cig="50M"):
    return f"READ {c} {p} 99 {cig} {c} {p + ins} 147 50M 0"
def cov_case():
    out.append("CASE COV")
    nc = 3
    lens = [rng.randint(2500, 4000), rng.randint(1500, 2500), 0]
    for i, n in enumerate(["1", "2", "3"]): out.append(f"CONTIG {i} {n} {lens[i]}")
    for _ in range(rng.randint(40, 160)):
        c = rng.choice([0, 0, 1, 2]); p = rng.randint(0, max(1, (lens[0] if c == 0 else lens[1] if c == 1 else 1000) - 800))
        k = rng.random()
        c2 = c
        if k < 0.55:   # proper pair
            f1, f2 = rng.choice([(99, 147), (83, 163), (67, 131), (115, 179)]); cig1 = rng.choice(CIG); cig2 = rng.choice(CIG)
            out.append(f"READ {c} {p} {f1} {cig1} {c2} {p + rng.randint(50, 400)} {f2} {cig2} {rng.choice([0, 0, 0, 1])}")
        elif k < 0.7:  # discordant (not proper)
            out.append(f"READ {c} {p} {rng.choice([65, 97, 81])} {rng.choice(CIG)} {rng.choice([0, 1])} {rng.randint(0, 400)} {rng.choice([129, 145])} {rng.choice(CIG)} 0")
        elif k < 0.9:  # single-end
            out.append(f"READ {c} {p} {rng.choice([0, 16])} {rng.choice(CIG)} -1 0 0 - {rng.choice([0, 0, 1])}")
        else:          # mate2 before mate1, same contig
            out.append(f"READ {c} {p + 300} 99 {rng.choice(CIG)} {c} {p} 147 {rng.choice(CIG)} 0")
    for _ in range(80):
        t = rng.choice("SEC"); c = rng.choice([0, 0, 1, 2, 5, 0])
        if t == "C": out.append(f"Q C {c} {rng.randint(0, (lens[c] if c < 2 else 1000) - 60)} {rng.randint(0, 1)}")
        else:
            a = rng.randint(0, 4200); b = a + rng.randint(0, 500); out.append(f"Q {t} {c} {a} {b}")
    out.append("ENDINPUT")

CONTIGS = [("1", 450000), ("2", 120000), ("10", 60000), ("X", 30000), ("MT", 20000), ("GL000.1", 8000), ("GL000.2", 8000)]
FILTS_OTHER = ["-", "-", "relative_support", "relative_support", "intragenic_exonic", "hairpin", "inconsistently_clipped", "mismatches", "min_support", "min_support", "end_to_end", "mismatches"]
FRAGF = ["-", "-", "hairpin", "inconsistently_clipped", "mismatches", "duplicates", "multimappers", "-"]
def ev_case():
    out.append("CASE EV")
    for i, (n, l) in enumerate(CONTIGS): out.append(f"CONTIG {i} {n} {l}")
    pars = dict(maxitd=rng.choice([100, 100, 30, 300]), minsup=rng.choice([2, 3, 5, 10]), minfrac=rng.choice([0.01, 0.07, 0.07, 0.3]), subs=rng.choice([4, 8, 300]),
                evcut=rng.choice([0.3, 0.001, 10.0]), gap=rng.choice([200, 100, 1000, 100000]))
    for k, v in pars.items(): out.append(f"PAR {k} {v}")
    genes = []
    ng = rng.randint(6, 10)
    cursor = {}
    for gid in range(ng):
        c = rng.choice([0, 0, 0, 1, 1, 2, 3, 5]); start = cursor.get(c, 1000) + rng.choice([300, 5000, 90000, 150000]); length = rng.randint(1500, 6000)
        if start + length + 500 > CONTIGS[c][1]: start = 1000 + gid * 100 if c >= 5 else rng.randint(1000, 2000); length = 1500
        end = start + length; cursor[c] = max(cursor.get(c, 0), end)
        fwd = rng.randint(0, 1); coding = int(rng.random() < 0.7); name = f"G{gid}X" if rng.random() < 0.85 else "-"
        nex = rng.randint(1, 4); cuts = sorted(rng.sample(range(start + 20, end - 20), 2 * nex)); exons = [(cuts[2 * i], cuts[2 * i + 1]) for i in range(nex)]
        cod = None
        if coding: cod = (exons[0][0] + rng.randint(0, 30), exons[-1][1] - rng.randint(0, 30)) if nex > 1 else (exons[0][0] + 5, exons[0][1] - 5)
        genes.append(dict(id=gid, c=c, s=start, e=end, fwd=fwd, coding=coding, name=name, ex=exons, cod=cod))
        out.append(f"GENE {gid} {c} {start} {end} {fwd} {coding} 0 {name}")
        for i, (a, b) in enumerate(exons):
            if cod:
                cs = max(a, cod[0]) if cod[0] <= b else -1; ce = min(b, cod[1]) if cod[1] >= a else -1
                if cs > ce: cs = ce = -1
            else: cs = ce = -1
            out.append(f"EXON {gid} {a} {b} {int(i > 0)} {int(i < nex - 1)} {cs} {ce}")
    # events
    nf = rng.randint(10, 22); evs = []; used = set()
    bps = []
    for fid in range(nf):
        itd = rng.random() < 0.45
        g1 = rng.choice(genes); g2 = g1 if itd else rng.choice(genes)
        def pick(g):
            if rng.random() < 0.7: a, b = rng.choice(g["ex"]); return rng.randint(a, b)
            return rng.randint(g["s"] - 300, g["e"] + 300)
        bp1 = pick(g1)
        if itd: bp2 = bp1 + rng.choice([5, 20, 60, 99, 100, 150, 400]); d1, d2 = 1, 0
        else:
            bp2 = pick(g2); d1 = rng.randint(0, 1); d2 = rng.randint(0, 1)
            if rng.random() < 0.15 and g1["c"] == g2["c"]: d1, d2 = 0, 1
        key = (g1["id"], g2["id"], g1["c"], g2["c"], bp1, bp2, d1, d2)
        if key in used: continue
        used.add(key)
        s1 = rng.choice([0, 0, 0, 1, 2, 5, 12]); s2 = rng.choice([0, 0, 0, 1, 3, 11]); disc = rng.choice([0, 0, 1, 2, 4])
        f = dict(id=len(evs), g1=g1["id"], g2=g2["id"], c1=g1["c"], c2=g2["c"], bp1=bp1, bp2=bp2, d1=d1, d2=d2, s1=s1, s2=s2, disc=disc,
                 sp1=int(rng.random() < 0.2), sp2=int(rng.random() < 0.2), ex1=int(rng.random() < 0.75), ex2=int(rng.random() < 0.75),
                 a1=bp1 + rng.choice([-300, -30, 0, 30, 300]), a2=bp2 + rng.choice([-300, -30, 0, 30, 300]), filt=rng.choice(FILTS_OTHER),
                 ts=rng.randint(0, 1), ta=rng.randint(0, 1), ps1=rng.randint(0, 1), ps2=rng.randint(0, 1), pa=rng.randint(0, 1), ev=rng.choice([0.0, 0.01, 0.2, 0.5, 3.0]),
                 cl1=rng.choice([-1, -1, 5000]), cl2=-1)
        evs.append(f); bps += [(g1["c"], bp1), (g2["c"], bp2)]
    # coverage reads near breakpoints
    for c, bp in bps:
        for _ in range(rng.choice([0, 0, 0, 2, 10, 40])):
            p = max(0, bp + rng.randint(-250, 250))
            if p + 700 < CONTIGS[c][1]: out.append(pair_read(c, p, rng.choice([100, 150, 250]), rng.choice(["50M", "50M", "30M", "20M200N30M"])))
    # fragments
    frags = []
    ndup = rng.randint(0, 20)
    for i in range(rng.randint(25, 60)):
        fl = rng.choice(FRAGF); frags.append(f"f{i:03d}"); out.append(f"FRAG f{i:03d} {fl} {1 if fl == 'duplicates' else 0}")
    for f in evs:
        l1 = rng.sample(frags, rng.randint(0, 14)); l2 = rng.sample(frags, rng.randint(0, 6))
        out.append(f"FUS {f['id']} {f['g1']} {f['g2']} {f['c1']} {f['c2']} {f['bp1']} {f['bp2']} {f['d1']} {f['d2']} {f['s1']} {f['s2']} {f['disc']} {f['sp1']} {f['sp2']} {f['ex1']} {f['ex2']} {f['a1']} {f['a2']} {f['filt']} {f['ts']} {f['ta']} {f['ps1']} {f['ps2']} {f['pa']} {f['ev']} {f['cl1']} {f['cl2']} L1 {' '.join(l1)} L2 {' '.join(l2)}")
    # lists
    def item(f, which, allow_kw):
        g = genes[f["g1" if which == 1 else "g2"]]; c = f["c1" if which == 1 else "c2"]; bp = f["bp1" if which == 1 else "bp2"]
        cn = CONTIGS[c][0]
        pre = rng.choice(["", "", "chr", "+", "-", "+chr", "-chr"])
        k = rng.random()
        if k < 0.25 and g["name"] != "-": return g["name"]
        if k < 0.5: return f"{pre}{cn}:{bp + 1 + rng.choice([0, 0, 0, -3, 40])}"
        if k < 0.8: return f"{pre}{cn}:{max(1, g['s'] - rng.choice([0, 100, 5000]) + 1)}-{g['e'] + rng.choice([0, 100, 5000]) + 1}"
        if k < 0.88 and cn.startswith("GL"): return f"{pre}GL*:{bp + 1}"
        if k < 0.93: return f"{pre}{cn}:{bp}-"
        return f"{pre}{cn}x:5" if rng.random() < 0.5 else "garbage"
    KW = ["any", "split_read_donor", "split_read_acceptor", "split_read_any", "discordant_mates", "read_through", "low_support", "filter_spliced", "not_both_spliced"]
    lines = []
    for f in evs:
        for _ in range(rng.choice([0, 1, 2])):
            a = item(f, rng.randint(1, 2), False); b = item(f, rng.randint(1, 2), False) if rng.random() < 0.6 else rng.choice(KW)
            lines.append(a + "\t" + b + ("\tcomment" if rng.random() < 0.3 else ""))
    lines += ["#comment", "", "1:5\t", "onlyonecolumn", "1:100-200\tany", "\tany"]
    for _ in range(rng.randint(0, 4)): lines.append(rng.choice(KW[:3]) + "\t1:10")
    rng.shuffle(lines)
    for l in lines: out.append("BL " + l)
    for f in evs:
        if rng.random() < 0.7:
            a = item(f, rng.randint(1, 2), False); b = item(f, 3 - 1 if False else rng.randint(1, 2), False)
            out.append("KF " + a + "\t" + b + "\tMitelman")
    out.append("KF #comment line"); out.append("KF 1:5\tonlyfusion")
    out.append("ENDINPUT")

def vi_case():
    out.append("CASE VI")
    nh = 3; nv = rng.randint(4, 9)
    names = ["1", "2", "3"] + [f"NC_{i:06d}.1" for i in range(nv)]
    seqs = {}
    base = rnd(rng.randint(150, 500))
    for i in range(nv):
        r = rng.random()
        if i and r < 0.35: seqs[nh + i] = mutate(seqs[nh + rng.randint(0, i - 1)] if False else base, rng.choice([0.0, 0.02, 0.1]))[:rng.randint(100, 500)]
        else: seqs[nh + i] = rnd(rng.randint(100, 500))
    for i, n in enumerate(names):
        out.append(f"CONTIG {i} {n} {3000 if i < nh else 0}")
    for i, s in seqs.items(): out.append(f"VSEQ {i} {s}")
    out.append("VIRAL " + " ".join(str(i) for i in range(nh, nh + nv)))
    out.append("INTERESTING " + " ".join(str(i) for i in range(nh)))
    out.append("VREADS " + " ".join(str(rng.choice([0, 0, 5, 50, 500, 5000]) if i >= nh else 0) for i in range(nh + nv)))
    for g in range(4): out.append(f"GENE {g} {rng.randint(0, 2)} {g * 100} {g * 100 + 50} 1 1 {int(g >= 2)} -")
    out.append(f"PAR top {rng.choice([1, 2, 3, 5])}"); out.append(f"PAR minfrac {rng.choice([0.05, 0.3, 0.9])}"); out.append(f"PAR minbases {rng.choice([0, 100, 400, 2000])}")
    for c in range(nh, nh + nv):
        L = len(seqs[c]); mode = rng.choice(["even", "focal", "none", "partial"])
        for _ in range({"even": rng.randint(20, 60), "focal": rng.randint(20, 60), "none": 0, "partial": rng.randint(5, 20)}[mode]):
            p = rng.randint(0, max(0, L - 60)) if mode in ("even", "partial") else rng.randint(0, 20)
            out.append(f"READ {c} {p} 0 {min(50, L - p)}M -1 0 0 - 0")
    nfr = rng.randint(30, 80)
    for i in range(nfr):
        na = rng.choice([2, 2, 3]); desc = []
        kind = rng.random()
        for a in range(na):
            if kind < 0.5 and a == 0: c = rng.randint(nh, nh + nv - 1)
            elif kind < 0.7: c = rng.randint(nh, nh + nv - 1)
            else: c = rng.randint(0, nh - 1)
            genes = rng.sample(range(4), rng.randint(0, 2)) if c < nh else []
            desc.append(f"{c} {len(genes)} " + " ".join(map(str, genes)))
        out.append(f"VFRAG r{i:03d} {rng.choice(['-', '-', '-', 'duplicates'])} {na} " + " ".join(d.strip() for d in desc))
    out.append("ENDINPUT")

def iv_case():
    out.append("CASE IV")
    L = [40000, 30000, 30000]
    for i, l in enumerate(L): out.append(f"CONTIG {i} c{i} {l}")
    for k, v in dict(quantile=rng.choice([0.998, 0.9, 0.5, 0.0, 0.75]), maxrec=rng.choice([200, 2, 3, 5]), maxexon=rng.choice([1000, 100, 50]), maxcov=rng.choice([1000, 1, 5, 30])).items(): out.append(f"PAR {k} {v}")
    raw = []
    for _ in range(rng.randint(7, 10)):
        c = rng.randrange(3); s0 = rng.randint(500, L[c] - 5000); ln = rng.randint(300, 3500)
        raw.append((c, s0 + ln, s0, ln))
    raw.sort()
    genes = []
    for gid, (c, e, s0, ln) in enumerate(raw):
        fwd = rng.randint(0, 1); nex = rng.randint(1, 3); cuts = sorted(rng.sample(range(s0 + 5, e - 5), 2 * nex)); exons = [(cuts[2 * i], cuts[2 * i + 1]) for i in range(nex)]
        genes.append(dict(id=gid, c=c, s=s0, e=e, fwd=fwd, ex=exons))
        out.append(f"GENE {gid} {c} {s0} {e} {fwd} 1 {int(rng.random() < 0.1)} -")
        for i, (a, b) in enumerate(exons): out.append(f"EXON {gid} {a} {b} {int(i > 0)} {int(i < nex - 1)} {a} {b}")
    weights = [rng.choice([1, 1, 3, 10, 40]) for _ in genes]
    def rgene(): return rng.choices(genes, weights)[0]
    pairs = [(rng.choice(genes), rng.choice(genes)) for _ in range(rng.randint(2, 5))]
    pairs = [(a, b) for a, b in pairs if a["id"] != b["id"]] or [(genes[0], genes[1])]
    frags = []
    def frag(name, nal=None, genes_=None, tailored=None):
        nal = nal or rng.choice([2, 2, 3]); als = []
        for a in range(nal):
            g = rgene() if not tailored else tailored[a]["gene"]
            if tailored: c, st, en, fw, cg = tailored[a]["c"], tailored[a]["start"], tailored[a]["end"], tailored[a]["fwd"], tailored[a]["cigar"]
            else:
                c = g["c"]; st = rng.randint(g["s"], g["e"]); en = st + 50; fw = rng.randint(0, 1); cg = rng.choice(["50M", "40M10S", "10S40M", "45M5S", "50M"])
            ng = [g["id"]] + ([rgene()["id"]] if rng.random() < 0.15 else [])
            ng = sorted(set(ng))
            als.append(f"{c} {st} {en} {fw} {cg} {len(ng)} " + " ".join(map(str, ng)))
        flt = rng.choice(["-", "-", "-", "duplicates", "hairpin"]); mm = int(rng.random() < 0.15)
        out.append(f"AFRAG {name} {flt} {mm} {nal} " + " ".join(als)); frags.append(name)
    for i in range(rng.randint(60, 160)): frag(f"r{i:04d}")
    FIL = ["-", "-", "relative_support", "relative_support", "min_support", "in_vitro", "intronic", "inconsistently_clipped", "homopolymer", "merge_adjacent", "hairpin"]
    used = set(); evs = []; bps = []
    for k in range(rng.randint(25, 55)):
        g1, g2 = rng.choice(pairs)
        if rng.random() < 0.15: g1, g2 = g2, g1
        a, b = rng.choice(g1["ex"]); bp1 = rng.randint(a, b) if rng.random() < 0.6 else rng.choice([a, b]); a, b = rng.choice(g2["ex"]); bp2 = rng.randint(a, b) if rng.random() < 0.6 else rng.choice([a, b])
        d1 = rng.randint(0, 1); d2 = rng.randint(0, 1)
        if rng.random() < 0.7: d2 = (1 - d1) if g1["fwd"] == g2["fwd"] else d1
        key = (g1["id"], g2["id"], bp1, bp2, d1, d2)
        if key in used: continue
        used.add(key)
        ev = dict(id=len(evs), g1=g1, g2=g2, bp1=bp1, bp2=bp2, d1=d1, d2=d2)
        evs.append(ev); bps += [(g1["c"], bp1), (g2["c"], bp2)]
        # tailored discordant fragments clipped at the breakpoints
        ld = []
        for j in range(rng.choice([0, 0, 1, 2, 4])):
            nm = f"t{ev['id']:03d}_{j}"
            frag(nm, 2, tailored=[dict(gene=g1, c=g1["c"], start=bp1 - 40, end=bp1, fwd=1, cigar="40M8S"), dict(gene=g2, c=g2["c"], start=bp2, end=bp2 + 40, fwd=0, cigar="8S40M")])
            ld.append(nm)
        ev["ld"] = ld
    for ev in evs:
        g1, g2 = ev["g1"], ev["g2"]
        l1 = rng.sample(frags, rng.randint(0, 6)); l2 = rng.sample(frags, rng.randint(0, 4)); ld = ev["ld"] + rng.sample(frags, rng.randint(0, 6))
        s1 = rng.choice([0, 0, 1, 2, 4, 9]); s2 = rng.choice([0, 0, 1, 2, 3, 8]); disc = rng.choice([0, 1, 2, 3, 6, 12])
        sp = rng.random() < 0.55
        out.append(f"FUS {ev['id']} {g1['id']} {g2['id']} {g1['c']} {g2['c']} {ev['bp1']} {ev['bp2']} {ev['d1']} {ev['d2']} {s1} {s2} {disc} {int(sp or rng.random() < 0.1)} {int(sp or rng.random() < 0.1)} {int(rng.random() < 0.8)} {int(rng.random() < 0.8)} 0 0 {rng.choice(FIL)} 1 1 1 1 1 0.0 -1 -1 L1 {' '.join(l1)} L2 {' '.join(l2)} LD {' '.join(ld)}")
    for c, bp in bps:
        for _ in range(rng.choice([0, 0, 3, 12, 40])):
            p = max(0, bp + rng.randint(-250, 250))
            if p + 700 < L[c]: out.append(pair_read(c, p, rng.choice([100, 150, 250]), rng.choice(["50M", "50M", "30M"])))
    out.append("ENDINPUT")
n_iv = int(sys.argv[5]) if len(sys.argv) > 5 else 0
for _ in range(n_cov): cov_case()
for _ in range(n_ev): ev_case()
for _ in range(n_vi): vi_case()
for _ in range(n_iv): iv_case()
print("\n".join(l for l in out if l != "ENDINPUT"))
