#!/usr/bin/env python3
"""Oracle for GenomeAssemblyAnalyzer.AlignProteinToWindow / FindSplicedProteinHits (A11-3b, B10 R1-WP23).

Independent Python implementation of the miniprot spliced-alignment dynamic programme, transcribed from the scalar
semantics of lh3/miniprot nasw-sse.c (ns_global_gs16b recurrences I, D, A, B, C, frameshift terms; ns_prep_seq donor /
acceptor penalties; ns_opt_init / mp_mapopt_init defaults: go 11, ge 1, io 29, fs 23, generic sp = 8,15,21,30,0,0;
ns_set_stop_sc) with Biopython's substitution_matrices BLOSUM62 and Bio.Data.CodonTable standard code, local ends
and a minimum intron length.  The traceback uses stored back-pointers (the C# code recomputes).
Plants genes (introns in every phase, GT-AG / GC-AG / AT-AC, both strands) into random DNA and writes
spliced_protein_oracle.jsonl (cases: protein, contig, planted exons, DP result).  Needs: biopython.
"""
import json, random, sys
from Bio.Align import substitution_matrices
from Bio.Data import CodonTable
from Bio.Seq import Seq

B62 = substitution_matrices.load('BLOSUM62')
CODE = CodonTable.unambiguous_dna_by_id[1].forward_table
GO, GE, IO, FS = 11, 1, 29, 23
SP = [8, 15, 21, 30, 0, 0]
NEG = -(1 << 28)

def sc(aa_codon, aa):
    if aa_codon == '*' or aa == '*':
        return 1 if aa_codon == aa else -FS
    return int(B62[aa_codon, aa])

def codon_aa(s, i):
    c = s[i - 2:i + 1]
    if i < 2 or 'N' in c or any(ch not in 'ACGT' for ch in c):
        return 'X'
    return CODE.get(c, '*')

def penalties(s):
    n = len(s)
    don = [SP[3]] * (n + 1)
    acc = [SP[3]] * (n + 1)
    for i in range(0, n - 3):
        t = 3
        if s[i + 1:i + 3] == 'GT':
            t = (-1 if s[i] == 'G' else 4) if (i + 3 < n and s[i + 3] in 'AG') else 0
        elif s[i + 1:i + 3] == 'GC' and s[i] == 'G':
            t = 1
        elif s[i + 1:i + 3] == 'AT':
            t = 2
        don[i] = 0 if t < 0 else SP[t]
    for i in range(1, n):
        t, pen = 3, 0
        if s[i - 1:i + 1] == 'AG':
            t = -1 if (i >= 2 and s[i - 2] in 'CT') else 0
            for j in range(i - 4, max(i - 7, -1), -1):
                if j >= 0 and s[j] not in 'CT':
                    pen += SP[5]
        elif s[i - 1:i + 1] == 'AC':
            t = 2
        acc[i] = 0 if t < 0 else SP[t]
        if t in (-1, 0):
            acc[i] += pen
    return don, acc

def align(prot, s, min_intron):
    n, m = len(s), len(prot)
    don, acc = penalties(s)
    cod = [codon_aa(s, i) for i in range(n)]
    H = [[0] * m for _ in range(n)]
    Iv = [[NEG] * m for _ in range(n)]
    Dv = [[NEG] * m for _ in range(n)]
    Av = [[NEG] * m for _ in range(n)]
    Bv = [[NEG] * m for _ in range(n)]
    Cv = [[NEG] * m for _ in range(n)]
    bp = {}
    def h_(i, j):
        if j < 0:
            return 0 if i >= -1 else NEG
        return NEG if i < 0 else H[i][j]
    best = (0, -1, -1)
    for i in range(n):
        for j in range(m):
            cands = [(0, ('start',))]
            if i >= 2:
                prev = 0 if j == 0 else (h_(i - 3, j - 1) if i >= 3 else NEG)
                if prev > NEG // 2:
                    cands.append((prev + sc(cod[i], prot[j]), ('M',)))
            if j > 0:
                Iv[i][j] = max(H[i][j - 1] - GO, Iv[i][j - 1]) - GE
                cands.append((Iv[i][j], ('I',)))
            if i >= 3:
                gei = FS if cod[i] == '*' else GE
                Dv[i][j] = max(H[i - 3][j] - GO, Dv[i - 3][j]) - gei
                cands.append((Dv[i][j], ('D',)))
            a = Av[i - 1][j] if i > 0 else NEG
            st = i - min_intron
            if st >= 0:
                a = max(a, H[st][j] - IO - don[st])
            Av[i][j] = a
            if a > NEG // 2:
                cands.append((a - acc[i], ('A',)))
            b = Bv[i - 1][j] if i > 0 else NEG
            st = i - 2 - min_intron
            if st >= 0:
                pre = h_(st - 1, j - 1)
                if pre > NEG // 2:
                    b = max(b, pre - IO - don[st])
            Bv[i][j] = b
            if b > NEG // 2 and i >= 2:
                cands.append((b - acc[i - 2], ('B',)))
            c = Cv[i - 1][j] if i > 0 else NEG
            st = i - 1 - min_intron
            if st >= 1:
                pre = h_(st - 2, j - 1)
                if pre > NEG // 2:
                    c = max(c, pre - IO - don[st])
            Cv[i][j] = c
            if c > NEG // 2 and i >= 1:
                cands.append((c - acc[i - 1], ('C',)))
            if i >= 1: cands.append((H[i - 1][j] - FS, ('F1',)))
            if i >= 2: cands.append((H[i - 2][j] - FS, ('F2',)))
            if j > 0 and i >= 1: cands.append((h_(i - 1, j - 1) - FS, ('G1',)))
            if j > 0 and i >= 2: cands.append((h_(i - 2, j - 1) - FS, ('G2',)))
            v = max(x[0] for x in cands)
            H[i][j] = v
            if v > best[0]:
                best = (v, i, j)
    if best[0] <= 0:
        return None
    # traceback by recomputation of the winning predecessor (priority M, I, D, A, B, C, F1, F2, G1, G2 like the C# code)
    score, i, j = best
    exons, introns = [], []
    ident = fsn = 0
    nstop, cur_stop, ex_stops = 0, 0, []   # miniprot mp_extra_cal n_stop: M columns, D columns, joined split codons
    ex_end, ex_res_end = i, j
    last_nt, last_res = i, j
    while True:
        h = h_(i, j)
        if h <= 0:
            last_nt, last_res = i + 1, j + 1
            break
        prev = NEG if i < 2 else (0 if j == 0 else (h_(i - 3, j - 1) if i >= 3 else NEG))
        if prev > NEG // 2 and prev + sc(cod[i], prot[j]) == h:
            ident += cod[i] == prot[j]
            cur_stop += cod[i] == '*'
            last_nt, last_res = i - 2, j
            i -= 3; j -= 1
            if j < 0:
                break
            continue
        if j > 0 and Iv[i][j] == h:
            jj = j
            while True:
                opened = H[i][jj - 1] - GO - GE == Iv[i][jj]
                jj -= 1
                if opened: break
            last_res = jj + 1; j = jj
            continue
        if i >= 3 and Dv[i][j] == h:
            ii = i
            while True:
                gei = FS if cod[ii] == '*' else GE
                opened = H[ii - 3][j] - GO - gei == Dv[ii][j]
                cur_stop += cod[ii] == '*'
                ii -= 3
                if opened: break
            last_nt = ii + 1; i = ii
            continue
        if Av[i][j] > NEG // 2 and Av[i][j] - acc[i] == h:
            e, ii = i, i
            while True:
                st = ii - min_intron
                if st >= 0 and H[st][j] - IO - don[st] == Av[ii][j]:
                    s0 = st; break
                ii -= 1
            exons.append((e + 1, ex_end, last_res, ex_res_end))
            ex_stops.append(cur_stop); cur_stop = 0
            introns.append((s0 + 1, e))
            ex_end, ex_res_end = s0, j
            i = s0; last_nt, last_res = s0 + 1, j + 1
            continue
        if i >= 2 and Bv[i][j] > NEG // 2 and Bv[i][j] - acc[i - 2] == h:
            e, ii = i - 2, i
            while True:
                st = ii - 2 - min_intron
                if st >= 0 and h_(st - 1, j - 1) > NEG // 2 and h_(st - 1, j - 1) - IO - don[st] == Bv[ii][j]:
                    s0 = st; break
                ii -= 1
            exons.append((e + 1, ex_end, j, ex_res_end))
            ex_stops.append(cur_stop); cur_stop = 0
            introns.append((s0 + 1, e))
            ex_end, ex_res_end = s0, j
            ident += CODE.get(s[s0] + s[e + 1] + s[e + 2], '*') == prot[j] if set(s[s0] + s[e + 1] + s[e + 2]) <= set('ACGT') else 0
            cur_stop += (CODE.get(s[s0] + s[e + 1] + s[e + 2], '*') == '*') if set(s[s0] + s[e + 1] + s[e + 2]) <= set('ACGT') else 0
            i = s0 - 1; j -= 1
            last_nt, last_res = s0, j + 1
            continue
        if i >= 1 and Cv[i][j] > NEG // 2 and Cv[i][j] - acc[i - 1] == h:
            e, ii = i - 1, i
            while True:
                st = ii - 1 - min_intron
                if st >= 1 and h_(st - 2, j - 1) > NEG // 2 and h_(st - 2, j - 1) - IO - don[st] == Cv[ii][j]:
                    s0 = st; break
                ii -= 1
            exons.append((e + 1, ex_end, j, ex_res_end))
            ex_stops.append(cur_stop); cur_stop = 0
            introns.append((s0 + 1, e))
            ex_end, ex_res_end = s0, j
            ident += CODE.get(s[s0 - 1] + s[s0] + s[e + 1], '*') == prot[j] if set(s[s0 - 1] + s[s0] + s[e + 1]) <= set('ACGT') else 0
            cur_stop += (CODE.get(s[s0 - 1] + s[s0] + s[e + 1], '*') == '*') if set(s[s0 - 1] + s[s0] + s[e + 1]) <= set('ACGT') else 0
            i = s0 - 2; j -= 1
            last_nt, last_res = s0 - 1, j + 1
            continue
        if i >= 1 and H[i - 1][j] - FS == h: fsn += 1; i -= 1; last_nt = i + 1; continue
        if i >= 2 and H[i - 2][j] - FS == h: fsn += 1; i -= 2; last_nt = i + 1; continue
        if j > 0 and i >= 1 and h_(i - 1, j - 1) - FS == h: fsn += 1; i -= 1; j -= 1; last_nt, last_res = i + 1, j + 1; continue
        if j > 0 and i >= 2 and h_(i - 2, j - 1) - FS == h: fsn += 1; i -= 2; j -= 1; last_nt, last_res = i + 1, j + 1; continue
        break
    exons.append((last_nt, ex_end, last_res, ex_res_end))
    ex_stops.append(cur_stop)
    exons.reverse(); introns.reverse(); ex_stops.reverse()
    # miniprot mp_extra_stop: first in-frame stop codon from the alignment end (ve), codons [j, j+2], j + 2 < window end
    ve = best[1] + 1
    dist_stop = -1
    j0 = ve
    while j0 + 2 < n:
        if codon_aa(s, j0 + 2) == '*':
            dist_stop = j0 - ve
            break
        j0 += 3
    # mp_write_gff has_stop: qe == qlen and dist_stop == 0
    has_stop = (best[2] + 1 == m) and dist_stop == 0
    return dict(score=score, exons=exons, introns=[f'{s[a:a + 2]}-{s[b - 1:b + 1]}' for a, b in introns],
                identities=ident, frameshifts=fsn, n_stop=sum(ex_stops), exon_stops=ex_stops, dist_stop=dist_stop,
                has_terminal_stop=has_stop, nt_end=best[1], res_end=best[2])

AAS = 'ACDEFGHIKLMNPQRSTVWY'
def rnd_dna(r, n):
    return ''.join(r.choice('ACGT') for _ in range(n))

def back_translate(r, prot):
    inv = {}
    for c, a in CODE.items():
        inv.setdefault(a, []).append(c)
    return ''.join(r.choice(inv[a]) for a in prot)

def plant(seed, n_introns, strand, mutate=0.0, signals=None):
    r = random.Random(seed)
    m = r.randint(90, 130)
    prot = ''.join(r.choice(AAS) for _ in range(m))
    cds = back_translate(r, prot)
    # cut points inside the CDS (any phase), exons >= 30 nt
    cuts = sorted(r.sample(range(45, len(cds) - 45, 3), n_introns)) if n_introns else []
    # make sure exons are long enough and give each intron a random phase
    cuts = [c + r.choice([0, 1, 2]) for c in cuts]
    cuts = sorted(set(cuts))
    signals = signals or [r.choice(['GT-AG'] * 6 + ['GC-AG', 'AT-AC']) for _ in cuts]
    pieces, prev = [], 0
    for c in cuts:
        pieces.append(cds[prev:c]); prev = c
    pieces.append(cds[prev:])
    gene, exons, pos = '', [], 0
    left = rnd_dna(r, r.randint(40, 120))
    gene = left
    pos = len(left)
    res_pos = 0
    for k, p in enumerate(pieces):
        exons.append((pos, pos + len(p) - 1))
        gene += p; pos += len(p)
        if k < len(cuts):
            d, a = signals[k].split('-')
            ilen = r.randint(60, 220)
            body = rnd_dna(r, ilen - 4)
            # pyrimidine tract before the acceptor, as real introns
            body = body[:-8] + ''.join(r.choice('CT') for _ in range(8))
            intron = d + body + a
            gene += intron; pos += len(intron)
    gene += rnd_dna(r, r.randint(40, 120))
    marker = list(prot)
    for t in range(len(marker)):
        if r.random() < mutate:
            marker[t] = r.choice(AAS)
    marker = ''.join(marker)
    contig = gene if strand == '+' else str(Seq(gene).reverse_complement())
    return dict(marker=marker, protein=prot, gene=gene, contig=contig, strand=strand, signals=signals,
                exons_plus=exons, cds_len=len(cds))

STOPS = ['TAA', 'TAG', 'TGA']

def plant_stops(seed):
    """Gene with 0-2 planted internal stop codons, a terminal stop present/absent, introns, either strand (B10 R3-WP6b)."""
    r = random.Random(1000 + seed)
    n_introns = [0, 1, 2, 3][seed % 4]
    strand = '+' if (seed // 4) % 2 == 0 else '-'
    n_internal = [0, 1, 2, 0, 1][(seed // 8) % 5]
    terminal = (seed // 3) % 2 == 0          # stop codon right after the CDS
    tail = seed % 7 == 6                      # marker has 8 extra C-terminal residues the gene lacks
    flank3 = [0, 1, 2, 60, 80][seed % 5]      # nucleotides after the stop / last codon (0-2 => no codon to scan)
    m = r.randint(90, 130)
    prot = ''.join(r.choice(AAS) for _ in range(m))
    cds = list(back_translate(r, prot))
    cds = ''.join(cds)
    planted = []
    for t in r.sample(range(8, m - 8), n_internal):
        stop = r.choice(STOPS)
        cds = cds[:3 * t] + stop + cds[3 * t + 3:]
        planted.append(t)
    cuts = sorted(r.sample(range(45, len(cds) - 45, 3), n_introns)) if n_introns else []
    cuts = sorted(set(c + r.choice([0, 1, 2]) for c in cuts))
    signals = [r.choice(['GT-AG'] * 6 + ['GC-AG', 'AT-AC']) for _ in cuts]
    pieces, prev = [], 0
    for c in cuts:
        pieces.append(cds[prev:c]); prev = c
    pieces.append(cds[prev:])
    left = rnd_dna(r, r.randint(40, 120))
    gene, pos, exons = left, len(left), []
    for k, p in enumerate(pieces):
        exons.append((pos, pos + len(p) - 1))
        gene += p; pos += len(p)
        if k < len(cuts):
            d, a = signals[k].split('-')
            body = rnd_dna(r, r.randint(60, 220) - 4)
            body = body[:-8] + ''.join(r.choice('CT') for _ in range(8))
            gene += d + body + a; pos += len(d + body + a)
    cds_end = pos                              # first nucleotide after the last coding exon (coding-strand gene coordinates)
    if terminal:
        stop = r.choice(STOPS)
    else:
        stop = back_translate(r, r.choice(AAS))   # a sense codon follows instead
    gene += stop + rnd_dna(r, flank3)
    marker = prot + (''.join(r.choice(AAS) for _ in range(8)) if tail else '')
    L = len(gene)
    contig = gene if strand == '+' else str(Seq(gene).reverse_complement())
    return dict(seed=seed, marker=marker, gene=gene, contig=contig, strand=strand, exons_plus=exons, cds_end=cds_end,
                planted_internal=planted, terminal_planted=terminal, tail=tail, introns=len(cuts), length=L)

if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == '--stops':
    out = sys.argv[2] if len(sys.argv) > 2 else 'spliced_protein_stops_oracle.jsonl'
    with open(out, 'w') as f:
        for seed in range(1, 49):
            c = plant_stops(seed)
            c['dp'] = align(c['marker'], c['gene'], 30)
            f.write(json.dumps(c) + '\n')
            d = c['dp']
            print(seed, c['strand'], c['introns'], 'planted', len(c['planted_internal']), 'term', c['terminal_planted'],
                  d and (d['score'], d['n_stop'], d['exon_stops'], d['dist_stop'], d['has_terminal_stop']))
    sys.exit(0)

if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else 'spliced_protein_oracle.jsonl'
    cases = []
    for seed in range(1, 25):
        n_introns = [0, 1, 2, 3, 2, 1][seed % 6]
        strand = '+' if seed % 2 == 0 else '-'
        mutate = 0.0 if seed % 3 else 0.1
        c = plant(seed, n_introns, strand, mutate)
        coding = c['gene']  # coding-strand orientation of the planted gene
        res = align(c['marker'], coding, 30)
        c['dp'] = res
        cases.append(c)
        print(seed, strand, n_introns, res and (res['score'], len(res['exons']), res['introns']))
    with open(out, 'w') as f:
        for c in cases:
            f.write(json.dumps(c) + '\n')
