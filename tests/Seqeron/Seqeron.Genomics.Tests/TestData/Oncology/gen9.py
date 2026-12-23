"""Random inputs for the Arriba v2.5.1 record-level filters oracle (B23 WP9 / A1-34). Usage: python3 gen9.py > in.txt
Each case: contigs, interesting/viral masks, genes + exons (index built with Arriba's make_annotation_index), fragments (discordant mates: 2 alignments,
split reads: MATE1, SPLIT_READ, SUPPLEMENTARY; read sequences derived from the contigs with substitutions/N, homopolymers at the breakpoint, spliced
alignments with skips at exon boundaries, tiny inserts, hairpins, multi-mapping clusters with ',HI' suffixes) and, for 'normal' cases, fusion events whose read lists
reference the fragments (multimappers). 'LG' cases carry huge reference skips (coordinates up to 2.5 Mb, no reference to look up) and skip mismatches/multimappers."""
import random, sys
rng = random.Random(9)
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
def rc(s): return "".join(COMP.get(c, c) for c in reversed(s))
def rseq(n): return "".join(rng.choice("ACGT") for _ in range(n))

def mutate(s, rate):
    out = []
    for c in s:
        r = rng.random()
        if r < rate: out.append(rng.choice([x for x in "ACGT" if x != c]))
        elif r < rate * 1.05: out.append('N')
        else: out.append(c)
    return "".join(out)

def make_case(ci, lg):
    out = []
    hp = rng.choice([3, 4, 5, 6, 6, 6, 8]); mo = rng.choice([5, 5, 0, 10, 30]); mmp = rng.choice(["0.01", "0.01", "0.02"]); pcut = rng.choice(["0.01", "0.01", "0.05", "0.001"])
    out.append(f"CASE {hp} {mo} {mmp} {pcut} {1 if lg else 0}")
    clen = [rng.randint(1500, 3000) for _ in range(3)]
    ref = [rseq(n + 400) for n in clen]
    for i in range(3): out.append(f"CONTIG {i} {ref[i]}")
    interesting = [1, rng.choice([0, 1, 1]), rng.choice([0, 1])]
    viral = [0, 0, rng.choice([0, 1])]
    out.append("INTERESTING " + " ".join(map(str, interesting))); out.append("VIRAL " + " ".join(map(str, viral)))
    genes = []
    for gid in range(7):
        c = rng.randrange(3) if gid > 1 else gid; s = rng.randint(50, clen[c] - 700); e = s + rng.randint(250, 650)
        genes.append((gid, c, s, min(e, clen[c] - 5), rng.choice([0, 1, 1])))
    exons = {}
    for g in genes:
        gid, c, s, e, cod = g
        k = rng.randint(1, 4); cuts = sorted(rng.sample(range(s + 20, e - 20), 2 * k)); ex = []
        for i in range(k):
            ex.append((cuts[2 * i], cuts[2 * i + 1]))
        exons[gid] = ex
        out.append(f"GENE {gid} {c} {s} {e} 1 {cod}")
        for i, (a, b) in enumerate(ex):
            prev = 1 if i > 0 else 0; nxt = 1 if i < len(ex) - 1 else 0
            cs = rng.choice([-1, a, rng.randint(a, b)]) if cod else -1; ce = rng.choice([-1, b, rng.randint(a, b)]) if cod else -1
            out.append(f"EXON {gid} {a} {b} {prev} {nxt} {cs} {ce}")
    def genes_at(c, a, b):
        return [g[0] for g in genes if g[1] == c and not (b < g[2] or a > g[3])]
    rate_case = rng.choice([0, 0.004, 0.02, 0.08])

    def ref_len(cig):
        n = 0; num = 0
        for ch in cig:
            if ch.isdigit(): num = num * 10 + int(ch)
            else:
                if ch in "MDN=X": n += num
                num = 0
        return n
    def read_len(cig):
        n = 0; num = 0
        for ch in cig:
            if ch.isdigit(): num = num * 10 + int(ch)
            else:
                if ch in "MIS=X": n += num
                num = 0
        return n
    def pick_pos(c, span):
        if lg: return rng.randint(0, 2000000)
        if rng.random() < 0.75:
            g = rng.choice([g for g in genes if g[1] == c] or genes)
            if g[1] != c: return rng.randint(0, clen[c] - span - 5)
            ex = rng.choice(exons[g[0]]); anchor = rng.choice([ex[0], ex[1], rng.randint(g[2], g[3])]) + rng.randint(-3, 3)
            return max(0, min(clen[c] - span - 5, anchor - rng.randint(0, span)))
        return rng.randint(0, clen[c] - span - 5)
    def aln_from(c, start, cigar, strand, base_seq=None, rate=None, force=None):
        """sequence = reference bases at the M positions (mutated), random elsewhere; force: dict read_pos->base"""
        rate = rate_case if rate is None else rate
        seq = []; rp = start; num = 0
        for ch in cigar:
            if ch.isdigit(): num = num * 10 + int(ch); continue
            if ch in "M=X":
                seg = ref[c][rp:rp + num] if not lg else rseq(num)
                if len(seg) < num: seg = seg + rseq(num - len(seg))
                seq.append(mutate(seg, rate)); rp += num
            elif ch in "DN": rp += num
            elif ch in "IS": seq.append(rseq(num))
            num = 0
        s = "".join(seq)
        if force:
            s = list(s)
            for k, v in force.items():
                if 0 <= k < len(s): s[k] = v
            s = "".join(s)
        return s
    def simple_cigar(total, clip_left=0, clip_right=0, indel=True, spliced=None, hard=False):
        parts = []
        cl = 'H' if hard and rng.random() < 0.5 else 'S'
        if clip_left: parts.append(f"{clip_left}{cl}")
        body = total - clip_left - clip_right
        if spliced is not None:
            m1, nlen, m2 = spliced; parts += [f"{m1}M", f"{nlen}N", f"{m2}M"]
        elif indel and body > 30 and rng.random() < 0.3:
            a = rng.randint(10, body - 20); k = rng.randint(1, 3); op = rng.choice("ID")
            if op == 'I': parts += [f"{a}M", f"{k}I", f"{body - a - k}M"]
            else: parts += [f"{a}M", f"{k}D", f"{body - a}M"]
        else: parts.append(f"{body}M")
        if clip_right: parts.append(f"{clip_right}{'H' if hard and rng.random() < 0.5 else 'S'}")
        return "".join(parts)
    def mk_aln(c, start, cigar, strand, seq):
        end = start + ref_len(cigar) - 1
        gs = genes_at(c, start, end) if not lg else []
        return (c, start, end, strand, cigar, seq, gs)
    def spliced_cigar(total_body):
        """cigar parts (m1, nlen, m2) crossing an intron of a random multi-exon gene; returns (c, start, parts)"""
        cands = [g for g in genes if len(exons[g[0]]) >= 2]
        if not cands or lg: return None
        g = rng.choice(cands); i = rng.randrange(len(exons[g[0]]) - 1); e1, e2 = exons[g[0]][i], exons[g[0]][i + 1]
        a = rng.randint(6, 30); start = e1[1] - a + 1 + rng.choice([0, 0, 0, 1, -1, 3])
        m1 = e1[1] + 1 - start + rng.choice([0, 0, 0, 1, -1, 2, 5]); n = e2[0] - (start + m1) + rng.choice([0, 0, 0, 1, -2, 6]); m2 = rng.randint(6, 30)
        if start < 0 or m1 <= 0 or n <= 0: return None
        return g[1], start, (m1, n, m2)

    frags = []   # (name, multi, dup, [alns])
    nfrag = rng.randint(30, 70); cluster_id = 0
    def new_name():
        nonlocal cluster_id
        cluster_id += 1; return f"r{cluster_id:04d}"
    def mate_aln(near=None):
        L = rng.randint(30, 100); c = rng.randrange(3); cl = rng.choice([0, 0, 0, rng.randint(1, 10)]); cr = rng.choice([0, 0, 0, rng.randint(1, 10)])
        if near: c = near[0]
        sp = spliced_cigar(L) if rng.random() < 0.25 else None
        if sp and not near:
            c, start, parts = sp; cig = simple_cigar(sum(parts) + cl + cr, cl, cr, spliced=parts)
        else:
            start = pick_pos(c, L) if not near else max(0, near[1] + rng.randint(-8, 8)); cig = simple_cigar(L, cl, cr)
            if lg and rng.random() < 0.4:
                a = rng.randint(2, 25); b = rng.randint(2, 25); big = rng.choice([rng.randint(700000, 1500000), rng.randint(10, 100000), 699999])
                cig = f"{cl}S{a}M{big}N{b}M{cr}S".replace("0S", "") if False else (f"{cl}S" if cl else "") + f"{a}M{big}N{b}M" + (f"{cr}S" if cr else "")
        strand = rng.randrange(2); seq = aln_from(c, start, cig, strand)
        return mk_aln(c, start, cig, strand, seq)
    def split_frag():
        L = rng.randint(40, 110); k = rng.randint(15, L - 15); left = rng.randrange(2)
        if rng.random() < 0.35: k = L - rng.randint(8, 16)  # short supplementary alignment: reaches the random-hit branch of filter_mismatches  # split read: aligned k bases, clipped L-k on the left or right
        s1 = rng.randrange(2); s2 = s1 if rng.random() < 0.6 else 1 - s1
        sp = spliced_cigar(k) if rng.random() < 0.3 else None
        c1 = rng.randrange(3); start1 = None
        if sp: c1, start1, parts = sp; k = parts[0] + parts[2]; L = k + rng.randint(12, 40)
        clipped = L - k
        sp_cl = rng.choice(['S', 'H'])
        if sp: cig1 = (f"{clipped}S" if left else "") + f"{parts[0]}M{parts[1]}N{parts[2]}M" + ("" if left else f"{clipped}S")
        else:
            if start1 is None: start1 = pick_pos(c1, k)
            cig1 = simple_cigar(L, clipped if left else 0, 0 if left else clipped, indel=False)
            if lg and rng.random() < 0.5:
                a = rng.randint(2, 15); big = rng.choice([rng.randint(700000, 1500000), 400000]); b = max(1, k - a)
                body = f"{a}M{big}N{b}M"; cig1 = (f"{clipped}S" if left else "") + body + ("" if left else f"{clipped}S")
        L = read_len(cig1)
        # supplementary: aligned part = clipped part (same orientation as split when s1 == s2, mirrored otherwise)
        c2 = rng.randrange(3) if rng.random() < 0.6 else c1
        start2 = pick_pos(c2, clipped) if not (rng.random() < 0.3 and c2 == c1) else max(0, start1 + rng.randint(-300, 300)) 
        # aligned part of the supplementary alignment = the clipped region of the split read: left of S if left == 1 (right of T when the strands differ)
        if s1 == s2: supp_pre, supp_post = (0, k) if left == 1 else (k, 0)
        else: supp_pre, supp_post = (k, 0) if left == 1 else (0, k)
        sc = lambda n: f"{n}{sp_cl}" if n else ""
        cig2 = sc(supp_pre) + f"{clipped}M" + sc(supp_post)
        if lg and rng.random() < 0.4:
            a = rng.randint(2, 15); big = rng.choice([rng.randint(700000, 1500000), 100000]); b = max(1, clipped - a)
            cig2 = sc(supp_pre) + f"{a}M{big}N{b}M" + sc(supp_post)
        # sequence of the split read (stored in the split's orientation): aligned part from split ref, clipped part from supp ref (transformed)
        seq1 = aln_from(c1, start1, cig1, s1)
        seq1 = list(seq1)
        t_seg = aln_from(c2, start2, f"{clipped}M", s2, rate=(0.0 if clipped <= 16 else None))
        if clipped <= 16 and rng.random() < 0.7:  # exactly one substitution: reaches the random-hit branch of filter_mismatches
            q = rng.randrange(clipped); t_seg = t_seg[:q] + rng.choice([x for x in "ACGT" if x != t_seg[q]]) + t_seg[q + 1:]
        t = t_seg if s1 == s2 else rc(t_seg)
        if left: seq1[0:clipped] = list(t)
        else: seq1[L - clipped:L] = list(t)
        seq1 = "".join(seq1)
        # homopolymer at the breakpoint
        if rng.random() < 0.3:
            run = rng.randint(3, 10); base = rng.choice("ACGT"); b = clipped if left else L - clipped
            seq1 = list(seq1)
            for q in range(b - run // 2, b - run // 2 + run):
                if 0 <= q < L: seq1[q] = base
            seq1 = "".join(seq1)
        c2seq = seq1
        a1 = mk_aln(c1, start1, cig1, s1, seq1)
        a2 = mk_aln(c2, start2, cig2, s2, seq1 if False else "")
        # supplementary alignment record: the filters use the split read's sequence; keep its own sequence = hard-clip-free copy
        a2 = (a2[0], a2[1], a2[2], a2[3], a2[4], seq1 if s2 == s1 else rc(seq1), a2[6])
        # MATE1: aligned near the split read (same contig) most of the time
        m = mate_aln(near=(c1, start1) if rng.random() < 0.7 else None) if not lg else mate_aln()
        return [m, a1, a2]
    i = 0
    while i < nfrag:
        r = rng.random()
        if r < 0.25:
            kind = "tiny"
        elif r < 0.55: kind = "split"
        else: kind = "disc"
        def one():
            if kind == "split": return split_frag()
            m1 = mate_aln()
            if kind == "tiny" or rng.random() < 0.2:
                near = (m1[0], m1[1] + rng.choice([0, 3, 5, 6, 20, 60]))
                m2 = mate_aln(near=near)
                if rng.random() < 0.5: m2 = (m2[0], m2[1], m2[2], 1 - m1[3], m2[4], m2[5], m2[6])
            else: m2 = mate_aln()
            return [m1, m2]
        if rng.random() < 0.3 and not lg:
            base = new_name(); n = rng.randint(2, 4)
            for h in range(1, n + 1):
                frags.append((f"{base},{h}", 1, 0, one()))
            i += n
        else:
            frags.append((new_name() + (f",{rng.randint(1,3)}" if rng.random() < 0.1 else ""), 1 if rng.random() < 0.05 else 0, 1 if rng.random() < 0.15 else 0, one())); i += 1
    for f in list(frags):
        if rng.random() < 0.12:
            al = list(f[3])
            if len(al) == 2 and rng.random() < 0.5: al = [al[1], al[0]]
            if len(al) == 3 and rng.random() < 0.3:  # same 5' coordinates, different clipping lengths of the other end
                pass
            frags.append((new_name(), 0, rng.choice([0, 1]), al))
    frags.sort(key=lambda f: f[0])
    for name, multi, dup, alns in frags:
        out.append(f"FRAG {name} {multi} {dup}")
        for (c, s, e, st, cig, seq, gs) in alns:
            out.append(f"ALN {c} {s} {e} {st} {cig} {seq if seq else 'N'} {len(gs)} " + " ".join(map(str, gs)))
    if not lg:
        nf = rng.randint(4, 10); used = set(); idx_split = [i for i, f in enumerate(frags) if len(f[3]) == 3]; idx_disc = [i for i, f in enumerate(frags) if len(f[3]) == 2]
        for _ in range(nf):
            g1 = rng.randrange(7); g2 = rng.randrange(7); c1 = genes[g1][1]; c2 = genes[g2][1]
            bp1 = rng.randint(genes[g1][2], genes[g1][3]); bp2 = rng.randint(genes[g2][2], genes[g2][3]); d1 = rng.randrange(2); d2 = rng.randrange(2)
            key = (g1, g2, c1, c2, bp1, bp2, d1, d2)
            if key in used: continue
            used.add(key)
            l1 = rng.sample(idx_split, min(len(idx_split), rng.randint(0, 5))); l2 = rng.sample(idx_split, min(len(idx_split), rng.randint(0, 4)))
            ld = rng.sample(idx_disc, min(len(idx_disc), rng.randint(0, 5)))
            # prefer cluster members so the multimapper logic sees shared fragments
            mm = [i for i, f in enumerate(frags) if "," in f[0]]
            if mm and rng.random() < 0.5:  # fusions made of multi-mapping reads only: they can lose all their reads
                l1 = []; l2 = []; ld = []
            if mm and rng.random() < 0.7:
                for x in rng.sample(mm, min(len(mm), rng.randint(1, 4))):
                    (l1 if len(frags[x][3]) == 3 and rng.random() < 0.5 else (l2 if len(frags[x][3]) == 3 else ld)).append(x)
            l1 = sorted(set(l1)); l2 = sorted(set(l2)); ld = sorted(set(ld))
            s1 = len(l1) + rng.choice([0, 0, 1]); s2 = len(l2); disc = len(ld)
            if s1 + s2 + disc == 0: s1 = 1
            out.append(f"FUS {g1} {g2} {c1} {c2} {bp1} {bp2} {d1} {d2} {s1} {s2} {disc} {len(l1)} {len(l2)} {len(ld)} " + " ".join(map(str, l1 + l2 + ld)))
    return out

lines = []
for ci in range(70):
    lines += make_case(ci, lg=(ci % 7 == 6))
print("\n".join(lines))
