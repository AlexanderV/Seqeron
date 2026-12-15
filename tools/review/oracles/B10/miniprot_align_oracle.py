"""Independent transcription oracle for miniprot's alignment layer (R4-WP14, F650-F653): `ns_global_gs16b` (nasw-sse.c) with numpy int16
lanes standing in for the SSE2 registers (saturating adds/subs, striped layout, lazy-F loop, initial conditions, tie bits, `ns_backtrack`,
`ns_fix_tiny_UV`, `ns_prep_seq`/`ns_prep_seq_left`/`ns_prep_nas`, `ns_log2`) and `mp_align` (align.c: `mp_filter_seed`, 5'/3' extension with the
io_end re-extension, gap patching, `mp_align_seq`, `mp_extra_cal`, `mp_extra_stop`/`mp_extra_start`) with `--spsc` (`mp_ntseq_read_spsc` /
`mp_ntseq_spsc_get`). Sources read as TEXT from raw.githubusercontent.com/lh3/miniprot/master/ (nothing compiled or run).

usage: python miniprot_align_oracle.py gen KIND SEED N OUT.jsonl     KIND = kernel | align
"""
import ctypes, json, random, struct, sys
import numpy as np

AA = "ARNDCQEGHILKMFPSTWYV*X"
CODON_STD = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLFX"
CODON = [AA.index(c) for c in CODON_STD]  # ns_tab_codon (aa20 indices)
BLOSUM = """4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-4, 0,
-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-4,-1,
-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3,-4,-1,
-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3,-4,-1,
 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-4,-2,
-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2,-4,-1,
-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2,-4,-1,
 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-4,-1,
-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3,-4,-1,
-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-4,-1,
-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-4,-1,
-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2,-4,-1,
-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-4,-1,
-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-4,-1,
-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-4,-2,
 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2,-4, 0,
 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-4, 0,
-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-4,-2,
-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-4,-1,
 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-4,-1,
-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4, 1,-4,
 0,-1,-1,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-2, 0, 0,-2,-1,-1,-4,-1"""
MAT0 = [int(x) for x in BLOSUM.replace("\n", "").split(",")]
assert len(MAT0) == 484
NEG = -32768
M, I, D, N, F, G, U, V = 0, 1, 2, 3, 10, 11, 12, 13


def set_stop_sc(mat, pen):
    m = list(mat); st = 20; ori = m[st * 22 + st]
    for i in range(22):
        m[st * 22 + i] = m[i * 22 + st] = -pen
    m[st * 22 + st] = ori
    return m


def f32(x):
    return ctypes.c_float(x).value


def ns_log2(x):
    i = struct.unpack("<I", struct.pack("<f", x))[0]
    log2 = f32(float(((i >> 23) & 255) - 128))
    i &= ~(255 << 23) & 0xFFFFFFFF
    i = (i + (127 << 23)) & 0xFFFFFFFF
    z = struct.unpack("<f", struct.pack("<I", i))[0]
    t = f32(f32(f32(-0.34484843) * z) + f32(2.02466578))
    t = f32(f32(t * z) - f32(0.67487759))
    return f32(log2 + t)


def i8(x):
    return ((x + 128) & 255) - 128


def sp_model(m):
    return {2: [8, 15, 21, 30, 4, 4], 1: [8, 15, 21, 30, 0, 0]}.get(m, [0] * 6)


class Opt:
    def __init__(self, **k):
        self.flag = 0; self.go = 11; self.ge = 1; self.io = 29; self.fs = 23; self.xdrop = 100; self.end_bonus = 5
        self.ie_coef = f32(.5); self.sp = [8, 15, 21, 30, 0, 0]; self.sp_null_bonus = -7
        self.sc = set_stop_sc(MAT0, 23); self.codon = CODON
        self.__dict__.update(k)

    def copy(self):
        o = Opt(); o.__dict__.update(self.__dict__); o.sp = list(self.sp); return o


def prep_nas(ns, nl, opt):
    nas = [21] * nl; l = 0; codon = 0
    for i in range(nl):
        c = ns[i] if ns[i] < 4 else 4
        if c < 4:
            codon = (codon << 2 | c) & 0x3f; l += 1
            if l >= 3: nas[i] = opt.codon[codon]
        else:
            codon = 0; l = 0
    return nas


def apply_ss(ss, nl, opt, donor, acceptor, left):
    max_spsc = (opt.io + 1) // 2 - 1
    for i in range(0 if left else 1, nl):
        spsc = (ss[i] >> 1) - 64
        if spsc > max_spsc: spsc = max_spsc
        d = nl - i - 1 if left else i - 1
        if ss[i] == 0xff:
            donor[d] = i8(donor[d] - opt.sp_null_bonus); acceptor[d] = i8(acceptor[d] - opt.sp_null_bonus)
        elif ss[i] & 1:
            if left: donor[d] = i8(donor[d] - spsc)
            else: acceptor[d] = i8(acceptor[d] - spsc)
        else:
            if left: acceptor[d] = i8(acceptor[d] - spsc)
            else: donor[d] = i8(donor[d] - spsc)


def prep_seq(ns, nl, opt, ss):
    nt = [c if c < 4 else 4 for c in ns[:nl]]
    donor = [opt.sp[3]] * (nl + 1); acceptor = [opt.sp[3]] * (nl + 1)
    for i in range(nl - 3):
        t = 3
        if nt[i + 1] == 2 and nt[i + 2] == 3:
            if i + 3 < nl and nt[i + 3] in (0, 2): t = -1 if nt[i] == 2 else 4
            else: t = 0
        elif nt[i + 1] == 2 and nt[i + 2] == 1 and nt[i] == 2: t = 1
        elif nt[i + 1] == 0 and nt[i + 2] == 3: t = 2
        donor[i] = 0 if t < 0 else opt.sp[t]
    for i in range(1, nl):
        t = 3; penY = 0
        if nt[i - 1] == 0 and nt[i] == 2:
            t = -1 if (i >= 2 and nt[i - 2] in (1, 3)) else 0
            j = i - 4
            while j >= 0 and j > i - 7:
                if nt[j] not in (1, 3): penY += opt.sp[5]
                j -= 1
        elif nt[i - 1] == 0 and nt[i] == 1: t = 2
        acceptor[i] = 0 if t < 0 else opt.sp[t]
        if t in (-1, 0): acceptor[i] = i8(acceptor[i] + penY)
    if ss is not None: apply_ss(ss, nl, opt, donor, acceptor, False)
    return prep_nas(ns, nl, opt), donor, acceptor


def prep_seq_left(ns, nl, opt, ss):
    nt = [0] * nl
    for i in range(nl): nt[nl - 1 - i] = ns[i] if ns[i] < 4 else 4
    donor = [opt.sp[3]] * (nl + 1); acceptor = [opt.sp[3]] * (nl + 1)
    for i in range(nl - 3):
        t = 3; penY = 0
        if nt[i + 1] == 2 and nt[i + 2] == 0:
            t = -1 if (i + 3 < nl and nt[i + 3] in (1, 3)) else 0
            j = i + 5
            while j < nl and j < i + 8:
                if nt[j] not in (1, 3): penY += opt.sp[5]
                j += 1
        elif nt[i + 1] == 1 and nt[i + 2] == 0: t = 2
        donor[i] = 0 if t < 0 else opt.sp[t]
        if t in (-1, 0): donor[i] = i8(donor[i] + penY)
    for i in range(1, nl):
        t = 3
        if nt[i - 1] == 3 and nt[i] == 2:
            if i >= 2 and nt[i - 2] in (0, 2): t = -1 if (i + 1 < nl and nt[i + 1] == 2) else 4
            else: t = 0
        elif nt[i - 1] == 1 and nt[i] == 2 and i + 1 < nl and nt[i + 1] == 1: t = 1
        elif nt[i - 1] == 3 and nt[i] == 0: t = 2
        acceptor[i] = 0 if t < 0 else opt.sp[t]
    if ss is not None: apply_ss(ss, nl, opt, donor, acceptor, True)
    nas = prep_nas(ns, nl, opt)
    nas = nas[::-1]
    nas = [21, 21] + nas[:nl - 2] if nl >= 2 else nas
    return nas, donor, acceptor


def push_cigar(cigar, op, ln):
    if not cigar or op != (cigar[-1] & 0xf) or op in (F, G): cigar.append(ln << 4 | op)
    else: cigar[-1] += ln << 4


def fix_tiny(cigar):
    for i, c in enumerate(cigar):
        if (c & 0xf) in (U, V) and (c >> 4) < 3: cigar[i] = (c >> 4 << 4) | G


def backtrack(tb, nl, al, vs=8):
    i = nl - 1; j = al - 1; last = 0; slen = (al + vs - 1) // vs; cigar = []
    while i >= 2 and j >= 0:
        x = int(tb[i * slen + j % slen][j // slen])
        if x >> 9 & 1: x = 1 | (x >> 4 << 4)
        state = x & 0xf if last == 0 else last
        ext = (x >> (state + 3) & 1) if 1 <= state <= 5 else 0
        if state == 0: push_cigar(cigar, M, 1); i -= 3; j -= 1
        elif state == 1: push_cigar(cigar, I, 1); j -= 1
        elif state == 2: push_cigar(cigar, D, 1); i -= 3
        elif state == 3: push_cigar(cigar, N, 1); i -= 1
        elif state == 4:
            push_cigar(cigar, U, 1); i -= 1
            if not ext: j -= 1
        elif state == 5:
            push_cigar(cigar, V, 1); i -= 1
            if not ext: j -= 1
        elif state == 6: push_cigar(cigar, F, 1); i -= 1
        elif state == 7: push_cigar(cigar, F, 2); i -= 2
        elif state == 8: push_cigar(cigar, G, 1); i -= 1; j -= 1
        elif state == 9: push_cigar(cigar, G, 2); i -= 2; j -= 1
        last = state if (1 <= state <= 5 and ext) else 0
    if j > 0: push_cigar(cigar, I, j)
    if i >= 0:
        l = (i + 1) // 3 * 3; t = (i + 1) % 3
        if l > 0: push_cigar(cigar, D, l)
        if t != 0: push_cigar(cigar, F, t)
    cigar.reverse()
    fix_tiny(cigar)
    return cigar


class Assert(Exception):
    pass


def sat(x):
    return np.clip(x, -32768, 32767).astype(np.int16)


def adds(a, b): return sat(a.astype(np.int32) + b.astype(np.int32))
def subs(a, b): return sat(a.astype(np.int32) - b.astype(np.int32))


def vset(x): return np.full(8, x, dtype=np.int16)


def le_epi16(a, b): return not (a > b).any()


def ns_global_gs16b(ns, nl, aas, al, opt, ss=None):
    vsize = 8; neg = NEG
    is_ext = bool(opt.flag & 6); slen = (al + vsize - 1) // vsize
    if opt.flag & 2: nas, donor, acceptor = prep_seq_left(ns, nl, opt, ss)
    else: nas, donor, acceptor = prep_seq(ns, nl, opt, ss)
    aa_ord = list(aas[:al])
    if opt.flag & 2: aa_ord = aa_ord[::-1]
    ap = np.zeros((22, slen, 8), dtype=np.int16)
    for a in range(22):
        for i in range(slen):
            for l in range(8):
                k = i + l * slen
                ap[a][i][l] = neg if k >= al else opt.sc[a * 22 + aa_ord[k]]
    go, ge, goe, io, fs = vset(opt.go), vset(opt.ge), vset(opt.go + opt.ge), vset(opt.io), vset(opt.fs)
    nvec = (slen + 1) * 5 + slen * 7
    mem = np.full((nvec, 8), neg, dtype=np.int16)
    H0 = 0
    H = H0 + 1; H1 = H0 + (slen + 1) + 1; H2 = H0 + (slen + 1) * 2 + 1; H3 = H0 + (slen + 1) * 3 + 1
    Hmax = H0 + (slen + 1) * 4 + 1
    D = Hmax + slen; D1 = D + slen; D2 = D1 + slen; D3 = D2 + slen
    A = D3 + slen; B = A + slen; C = B + slen
    tb = None
    if (opt.flag & 1) and not is_ext: tb = np.zeros((nl * slen, 8), dtype=np.int16)
    mem[H3 - 1][0] = 0; mem[H2 - 1][0] = -opt.fs; mem[H1 - 1][0] = -opt.fs
    res = dict(nt_len=nl, aa_len=al, score=-2 ** 31, cigar=None)

    def shift_ins(v):  # insert(slli(v, 1 lane), neg, 0)
        o = np.empty(8, dtype=np.int16); o[1:] = v[:7]; o[0] = neg; return o

    if tb is None:
        max_sc = max_sc_log = -2 ** 31; max_i = -1; pen_len = al * 3
        for i in range(2, nl):
            gei = fs if nas[i] == 20 else ge
            dim1, di, dip1 = vset(donor[i - 1]), vset(donor[i]), vset(donor[i + 1])
            ai, aim1, aim2 = vset(acceptor[i]), vset(acceptor[i - 1]), vset(acceptor[i - 2])
            S = nas[i] * slen
            Iv = vset(neg); last_h = vset(neg)
            if i > 2:
                mem[H3 - 1] = shift_ins(mem[H3 + slen - 1]); mem[H2 - 1] = shift_ins(mem[H2 + slen - 1]); mem[H1 - 1] = shift_ins(mem[H1 + slen - 1])
            mx = vset(neg)
            for j in range(slen):
                h = adds(mem[H3 + j - 1], ap[nas[i]][j])
                t = subs(last_h, go); t = np.maximum(t, Iv); Iv = subs(t, ge); h = np.maximum(h, Iv)
                u = mem[H3 + j]; v = mem[D3 + j]
                t = np.maximum(subs(u, go), v); t = subs(t, gei); mem[D + j] = t; h = np.maximum(h, t)
                u = subs(mem[H1 + j], io); v = mem[A + j]; t = subs(u, dim1); t = np.maximum(t, v); mem[A + j] = t; h = np.maximum(h, subs(t, ai))
                u = subs(mem[H1 + j - 1], io); v = mem[B + j]; t = subs(u, di); t = np.maximum(t, v); mem[B + j] = t; h = np.maximum(h, subs(t, aim2))
                v = mem[C + j]; t = subs(u, dip1); t = np.maximum(t, v); mem[C + j] = t; h = np.maximum(h, subs(t, aim1))
                h = np.maximum(h, subs(mem[H1 + j], fs)); h = np.maximum(h, subs(mem[H2 + j], fs))
                h = np.maximum(h, subs(mem[H1 + j - 1], fs)); h = np.maximum(h, subs(mem[H2 + j - 1], fs))
                mx = np.maximum(mx, h); mem[H + j] = h; last_h = h
            Iv = np.maximum(subs(last_h, goe), subs(Iv, ge))
            for k in range(vsize):
                Iv = shift_ins(Iv)
                brk = False
                for j in range(slen):
                    h = np.maximum(mem[H + j], Iv); mx = np.maximum(mx, h); mem[H + j] = h
                    h = subs(h, goe); Iv = subs(Iv, ge)
                    if le_epi16(Iv, h):
                        brk = True; break
                if brk: break
            tmp_sc = int(mx.max())
            end_sc = int(mem[H + (al - 1) % slen][(al - 1) // slen]) + opt.end_bonus
            tmp_sc = max(tmp_sc, end_sc)
            tmp_sc_log = tmp_sc - (0 if i - pen_len < 2 else int(f32(f32(opt.ie_coef * ns_log2(float(i - pen_len))) + f32(.5))))
            if tmp_sc_log > max_sc_log:
                max_sc = tmp_sc; max_sc_log = tmp_sc_log; max_i = i
                mem[Hmax - 1:Hmax - 1 + slen + 1] = mem[H - 1:H - 1 + slen + 1]
            H3, H2, H1, H = H2, H1, H, H3
            D3, D2, D1, D = D2, D1, D, D3
            if max_sc_log - tmp_sc_log > opt.xdrop: break
        if is_ext:
            jj = None
            for j in range(al):
                sc = int(mem[Hmax + j % slen][j // slen])
                if j == al - 1: sc += opt.end_bonus
                if sc == max_sc: jj = j; break
            if jj is None: raise Assert("j < al")
            res.update(nt_len=max_i + 1, aa_len=jj + 1, score=max_sc)
    else:
        for i in range(2, nl):
            tbi = i * slen
            gei = fs if nas[i] == 20 else ge
            dim1, di, dip1 = vset(donor[i - 1]), vset(donor[i]), vset(donor[i + 1])
            ai, aim1, aim2 = vset(acceptor[i]), vset(acceptor[i - 1]), vset(acceptor[i - 2])
            Iv = vset(neg); last_h = vset(neg)
            if i > 2:
                mem[H3 - 1] = shift_ins(mem[H3 + slen - 1]); mem[H2 - 1] = shift_ins(mem[H2 + slen - 1]); mem[H1 - 1] = shift_ins(mem[H1 + slen - 1])
            for j in range(slen):
                y = np.zeros(8, dtype=np.int16); z = np.zeros(8, dtype=np.int16)
                h = adds(mem[H3 + j - 1], ap[nas[i]][j])
                t = subs(last_h, go); z |= np.where(Iv > t, 1 << 4, 0).astype(np.int16)
                t = np.maximum(t, Iv); Iv = subs(t, ge)
                y = np.where(Iv > h, 1, y).astype(np.int16); h = np.maximum(h, Iv)
                u = subs(mem[H3 + j], go); v = mem[D3 + j]
                z |= np.where(v > u, 1 << 5, 0).astype(np.int16)
                t = np.maximum(u, v); t = subs(t, gei); mem[D + j] = t
                y = np.where(t > h, 2, y).astype(np.int16); h = np.maximum(h, t)
                u = subs(mem[H1 + j], io); v = mem[A + j]; t = subs(u, dim1)
                z |= np.where(v > t, 1 << 6, 0).astype(np.int16)
                t = np.maximum(t, v); mem[A + j] = t; t = subs(t, ai)
                y = np.where(t > h, 3, y).astype(np.int16); h = np.maximum(h, t)
                u = subs(mem[H1 + j - 1], io); v = mem[B + j]; t = subs(u, di)
                z |= np.where(v > t, 1 << 7, 0).astype(np.int16)
                t = np.maximum(t, v); mem[B + j] = t; t = subs(t, aim2)
                y = np.where(t > h, 4, y).astype(np.int16); h = np.maximum(h, t)
                v = mem[C + j]; t = subs(u, dip1)
                z |= np.where(v > t, 1 << 8, 0).astype(np.int16)
                t = np.maximum(t, v); mem[C + j] = t; t = subs(t, aim1)
                y = np.where(t > h, 5, y).astype(np.int16); h = np.maximum(h, t)
                for st, src in ((6, mem[H1 + j]), (7, mem[H2 + j]), (8, mem[H1 + j - 1]), (9, mem[H2 + j - 1])):
                    t = subs(src, fs); y = np.where(t > h, st, y).astype(np.int16); h = np.maximum(h, t)
                z |= y
                tb[tbi + j] = z; mem[H + j] = h; last_h = h
            Iv = np.maximum(subs(last_h, goe), subs(Iv, ge))
            for k in range(vsize):
                Iv = shift_ins(Iv)
                brk = False
                for j in range(slen):
                    z = tb[tbi + j].copy(); h = mem[H + j].copy()
                    z |= np.where(Iv > h, 1 << 9, 0).astype(np.int16)
                    h = np.maximum(h, Iv)
                    tb[tbi + j] = z; mem[H + j] = h
                    h = subs(h, goe); Iv = subs(Iv, ge)
                    if le_epi16(Iv, h):
                        brk = True; break
                if brk: break
            H3, H2, H1, H = H2, H1, H, H3
            D3, D2, D1, D = D2, D1, D, D3
    if not is_ext: res["score"] = int(mem[H1 + (al - 1) % slen][(al - 1) // slen])
    if tb is not None: res["cigar"] = backtrack(tb, nl, al)
    return res


# ---- mp_align ----------------------------------------------------------------------------------------------------------------------

def mp_filter_seed(a, max_aa_dist, min_cnt, kmer2, trim_back):
    """a: list of [target, query] (mutable); returns flags"""
    cnt = len(a); flag = [False] * cnt
    i = 0
    while i < cnt:
        j = i + 1
        while j < cnt:
            x0, y0 = a[j - 1]; x1, y1 = a[j]
            if (x1 - x0) % 3 != 0 or x1 - x0 > max_aa_dist * 3 or y1 - y0 > max_aa_dist: break
            j += 1
        if j - i >= min_cnt:
            t = a[j - 1][1]; k = j - 2
            while k >= i:
                if t - a[k][1] >= trim_back: break
                k -= 1
            t = a[i][1] + 1 - kmer2
            while i < k:
                if a[i][1] + 1 - t >= trim_back: break
                i += 1
            while i <= k:
                flag[i] = True; i += 1
            i = j - 1
        i += 1
    return flag


def score_ungapped(alen, nseq, aseq, mat, codon):
    score = 0; j = 0
    for i in range(0, alen, 3):
        if nseq[i] > 3 or nseq[i + 1] > 3 or nseq[i + 2] > 3: nt_aa = 21
        else: nt_aa = codon[nseq[i] << 4 | nseq[i + 1] << 2 | nseq[i + 2]]
        score += mat[nt_aa * 22 + aseq[j]]; j += 1
    return score


def align_seq(P, nlen, nseq, alen, aseq, ss, cigar):
    if nlen == alen * 3 and alen <= P["kmer2"]:
        push_cigar(cigar, M, alen)
        return score_ungapped(alen, nseq, aseq, P["mat"], P["codon"])
    o = P["opt"].copy(); o.flag |= 1
    rst = ns_global_gs16b(nseq, nlen, aseq, alen, o, ss)
    for c in rst["cigar"]: push_cigar(cigar, c & 0xf, c >> 4)
    return rst["score"]


def sub(x, off):
    return None if x is None else x[off:]


def mp_align(P, nt_strand, protein, vid, vs, ve, qs, qe, anchors, extl0, extr0, ss_full):
    """nt_strand: nt4 codes of the whole strand vid; anchors: [(target_rel_vs, query)]. Returns dict or None."""
    L = len(protein); cnt = len(anchors)
    more_dp = P.get("more_dp", False)  # --dbg-aflt: MP_DBG_MORE_DP skips mp_filter_seed (align.c line 248) and aligns the whole region (line 303)
    if not more_dp:
        flags = mp_filter_seed([list(a) for a in anchors], 6, 3, P["kmer2"], P["kmer2"] + 1)
        if True not in flags: return None
        i0 = flags.index(True)
    else:
        flags = None
        i0 = 0
    extl = extr = P["max_ext"]
    if qs >= 10: extl = P["max_intron"] // 2
    if L - qe >= 10: extr = P["max_intron"] // 2
    if extl0 > 0: extl = min(extl, extl0)
    if extr0 > 0: extr = min(extr, extr0)
    ctg_len = len(nt_strand)
    as_ = vs - extl if vs > extl else 0
    ae = ve + extr if ve + extr < ctg_len else ctg_len
    nt = nt_strand[as_:ae]; l_nt = len(nt)
    ss = None if ss_full is None else ss_full(as_, ae)
    vs0 = vs; cigar = []; score = 0
    # left extension
    vs1 = vs0 + anchors[i0][0] + 1; as1 = anchors[i0][1] + 1
    o = P["opt"].copy(); o.flag |= 2
    rst = ns_global_gs16b(nt, vs1 - as_, protein, as1, o, ss)
    nt_len, aa_len = rst["nt_len"], rst["aa_len"]
    if rst["aa_len"] != as1 and rst["nt_len"] < P["max_ext"] and P["io"] > P["io_end"]:
        as_alt = vs1 - P["max_ext"] if vs1 - as_ > P["max_ext"] else as_
        o2 = o.copy(); o2.io = P["io_end"]
        r2 = ns_global_gs16b(nt[as_alt - as_:], vs1 - as_alt, protein, as1, o2, sub(ss, as_alt - as_))
        if r2["aa_len"] == as1: nt_len, aa_len = r2["nt_len"], r2["aa_len"]
    vs = vs1 - nt_len; qs = as1 - aa_len
    ne0 = vs - vs0; ae0 = qs
    if more_dp:
        off = vs - as_
        score += align_seq(P, ve - vs, nt[off:], qe - ae0, protein[ae0:], sub(ss, off), cigar)
    else:
        for i in range(i0, cnt):
            if not flags[i]: continue
            ne1 = anchors[i][0] + 1; ae1 = anchors[i][1] + 1
            off = ne0 + vs0 - as_
            score += align_seq(P, ne1 - ne0, nt[off:], ae1 - ae0, protein[ae0:], sub(ss, off), cigar)
            ne0, ae0 = ne1, ae1
        ve = ne0 + vs0; qe = ae0
    if qe < L and ve < ae:
        o = P["opt"].copy(); o.flag |= 4
        off = ve - as_
        rst = ns_global_gs16b(nt[off:], ae - ve, protein[qe:], L - qe, o, sub(ss, off))
        nt_len, aa_len = rst["nt_len"], rst["aa_len"]
        if aa_len < L - qe and nt_len < P["max_ext"] and P["io"] > P["io_end"]:
            l_ext = ae - ve if ae - ve < P["max_ext"] else P["max_ext"]
            o2 = o.copy(); o2.io = P["io_end"]
            r2 = ns_global_gs16b(nt[off:], l_ext, protein[qe:], L - qe, o2, sub(ss, off))
            if r2["aa_len"] == L - qe: nt_len, aa_len = r2["nt_len"], r2["aa_len"]
        score += align_seq(P, nt_len, nt[off:], aa_len, protein[qe:], sub(ss, off), cigar)
        ve += nt_len; qe += aa_len
    codon = P["codon"]

    def aa_at(i):
        if nt[i] > 3 or nt[i + 1] > 3 or nt[i + 2] > 3: return 21
        return codon[nt[i] << 4 | nt[i + 1] << 2 | nt[i + 2]]
    dist_stop = -1; j = ve
    while j + 2 < ae:
        if aa_at(j - as_) == 20: dist_stop = j - ve; break
        j += 3
    dist_start = -1; j = vs
    while j >= as_ and j + 2 < ae:
        a = aa_at(j - as_)
        if a == 20: break
        if a == 12: dist_start = vs - j; break
        j -= 3
    # mp_extra_cal
    ntw = nt[vs - as_:]; mat = P["mat"]
    blen = n_iden = n_plus = n_fs = n_stop = dp_max = 0
    nl = al = 0; feats = []; n_intron = 0
    vs0b = vs; qs0 = qs; nstop0 = niden0 = score0 = 0
    for c in cigar:
        op, ln = c & 0xf, c >> 4
        if op == M:
            for l in range(ln):
                i = nl + 3 * l; jx = al + l
                nt_aa = 21 if (ntw[i] > 3 or ntw[i + 1] > 3 or ntw[i + 2] > 3) else codon[ntw[i] << 4 | ntw[i + 1] << 2 | ntw[i + 2]]
                aa_aa = protein[qs + jx]; s = mat[nt_aa * 22 + aa_aa]
                n_stop += nt_aa == 20; n_iden += nt_aa == aa_aa; n_plus += s > 0; dp_max += s
            nl += ln * 3; al += ln; blen += ln * 3
        elif op == I:
            dp_max -= P["go"] + P["ge"] * ln; al += ln; blen += ln * 3
        elif op == D:
            for l in range(ln):
                i = nl + 3 * l
                nt_aa = 21 if (ntw[i] > 3 or ntw[i + 1] > 3 or ntw[i + 2] > 3) else codon[ntw[i] << 4 | ntw[i + 1] << 2 | ntw[i + 2]]
                n_stop += nt_aa == 20
            dp_max -= P["go"] + P["ge"] * ln; nl += ln * 3; blen += ln * 3
        elif op == F:
            dp_max -= P["fs"]; nl += ln; blen += ln; n_fs += 1
        elif op == G:
            dp_max -= P["fs"]; nl += ln; al += 1; blen += 3; n_fs += 1
        elif op in (N, U, V):
            n_intron += 1
            if op in (U, V):
                n1 = ntw[nl]
                if op == U: n2, n3 = ntw[nl + ln - 2], ntw[nl + ln - 1]
                else: n2, n3 = ntw[nl + 1], ntw[nl + ln - 1]
                nt_aa = 21 if (n1 > 3 or n2 > 3 or n3 > 3) else codon[n1 << 4 | n2 << 2 | n3]
                aa_aa = protein[qs + al]; s = mat[nt_aa * 22 + aa_aa]
                n_stop += nt_aa == 20; n_iden += nt_aa == aa_aa; n_plus += s > 0; dp_max += s; blen += 3
            ve_f = vs + nl if op == N else (vs + nl + 1 if op == U else vs + nl + 2)
            feats.append((vs0b, ve_f, qs0, qs + al, n_stop - nstop0, n_iden - niden0, dp_max - score0))
            vs0b = vs + nl + ln if op == N else (vs + nl + ln - 2 if op == U else vs + nl + ln - 1)
            qs0 = qs + al; nstop0 = n_stop; score0 = dp_max; niden0 = n_iden
            nl += ln; al += op != N
    feats.append((vs0b, vs + nl, qs0, qs + al, n_stop - nstop0, n_iden - niden0, dp_max - score0))
    if nl != ve - vs or al != qe - qs: return None
    return dict(vs=vs, ve=ve, qs=qs, qe=qe, dp_score=score, dp_max=dp_max, n_iden=n_iden, n_plus=n_plus, n_fs=n_fs, n_stop=n_stop, blen=blen,
                dist_stop=dist_stop, dist_start=dist_start, n_exon=n_intron + 1, cigar=[(c >> 4, "MIDNSHP=XBFGUVE"[c & 0xf]) for c in cigar],
                feats=[list(f) for f in feats])


# ---- case generation -----------------------------------------------------------------------------------------------------------------

def rand_dna(rng, n): return [rng.randrange(4) for _ in range(n)]


REV = {}
for idx, ch in enumerate(CODON_STD[:-1]):
    REV.setdefault(AA.index(ch), []).append(idx)


def back_translate(rng, prot):
    out = []
    for a in prot:
        c = rng.choice(REV[a]) if a in REV else rng.randrange(64); out += [c >> 4 & 3, c >> 2 & 3, c & 3]
    return out


def gen_gene(rng):
    L = rng.randrange(30, 75)
    prot = [rng.choice([x for x in range(20)]) for _ in range(L)]
    n_ex = rng.choice([1, 1, 2, 2, 3])
    cuts = sorted(rng.sample(range(8, L - 8), n_ex - 1)) if n_ex > 1 else []
    dna = back_translate(rng, prot)
    # intron insertion at phase 0/1/2 inside codon boundaries
    pieces = []; prev = 0; seq = []
    pos_map = []  # (target offset) not needed
    cds_cut = []
    for c in cuts:
        ph = rng.choice([0, 0, 1, 2])
        cds_cut.append(c * 3 + ph)
    seq = []
    last = 0
    for cc in cds_cut:
        seq += dna[last:cc]
        d = rng.choice([[2, 3], [2, 3], [2, 3], [2, 1], [0, 3]])  # GT, GC, AT
        ilen = rng.randrange(30, 140)
        mid = rand_dna(rng, ilen - 4)
        intr = d + mid + [0, 2]  # ..AG
        seq += intr; last = cc
    seq += dna[last:]
    flank_l = rand_dna(rng, rng.randrange(0, 200)); flank_r = rand_dna(rng, rng.randrange(0, 200))
    return prot, flank_l + seq + flank_r, len(flank_l), dna, cds_cut


def mutate(rng, seq, rate):
    out = []
    for c in seq:
        r = rng.random()
        if r < rate: out.append(rng.randrange(4))
        elif r < rate * 1.15: continue  # 1 nt deletion -> frameshift
        elif r < rate * 1.3: out += [c, rng.randrange(4)]
        elif r < rate * 1.32: out += [4]  # N
        else: out.append(c)
    return out


def make_anchors(rng, nt, protein, k=5):
    """true k-mer matches by exhaustive scan on the 3 frames of nt (forward strand), query order, one chain on a consistent diagonal set"""
    cod = CODON
    tr = []
    for f in range(3):
        row = {}
        for p in range(f, len(nt) - 2, 3):
            c = nt[p:p + 3]
            row[p] = 21 if max(c) > 3 else cod[c[0] << 4 | c[1] << 2 | c[2]]
        tr.append(row)
    cand = []
    for q in range(0, len(protein) - k + 1):
        kmer = protein[q:q + k]
        for f in range(3):
            for p in range(f, len(nt) - 3 * k + 1, 3):
                if all(tr[f].get(p + 3 * t) == kmer[t] for t in range(k)):
                    cand.append((p + 3 * k - 1, q + k - 1))  # (target end nt, query end residue)
    cand.sort()
    # monotone chain in both coordinates, pick every candidate that keeps order
    chain = []
    lastq = -1
    for t, q in cand:
        if q > lastq: chain.append((t, q)); lastq = q
    return chain


def gen_align_case(rng, idx):
    for _ in range(100):
        prot, gene, off, dna, cuts = gen_gene(rng)
        rate = rng.choice([0.0, 0.01, 0.03, 0.06])
        mgene = mutate(rng, gene, rate) if rate else list(gene)
        # mutate protein slightly, too
        qprot = list(prot)
        for _i in range(rng.randrange(0, 4)):
            qprot[rng.randrange(len(qprot))] = rng.randrange(20)
        if rng.random() < 0.3: qprot = qprot[rng.randrange(0, 6):]
        if rng.random() < 0.3: qprot = qprot[:len(qprot) - rng.randrange(0, 6)]
        ch = make_anchors(rng, mgene, qprot)
        if len(ch) >= 3: break
    else:
        return None
    # thin the chain
    keep = [c for c in ch if rng.random() < 0.8] or ch
    ch = keep
    vs = ch[0][0] + 1 - 15
    if vs < 0: vs = 0
    ve = ch[-1][0] + 1
    qs = ch[0][1] - 4; qe = ch[-1][1] + 1
    anchors = [(t - vs, q) for t, q in ch]
    rev = rng.random() < 0.35
    contig = mgene
    ctg_len = len(contig)
    if rev:
        # run on the reverse strand: contig stores the reverse complement of the strand sequence
        contig_stored = [3 - c if c < 4 else 4 for c in contig[::-1]]
    else:
        contig_stored = list(contig)
    P = dict(rate=rate)
    spsc = None
    if rng.random() < 0.3:
        # donor/acceptor scores at random positions of the strand (as in a --spsc file for this contig)
        spsc = []
        for _ in range(rng.randrange(4, 14)):
            pos = rng.randrange(1, ctg_len - 1)
            spsc.append([pos, rng.choice("+-"), rng.choice("DA"), rng.randrange(-20, 20)])
    return dict(protein=qprot, contig=contig_stored, rev=rev, vs=vs, ve=ve, qs=qs, qe=qe, anchors=anchors,
                extl0=rng.choice([0, 0, 0, 40, 150, 400]), extr0=rng.choice([0, 0, 0, 40, 150, 400]),
                opts=dict(max_ext=rng.choice([60, 100, 300, 1000]), max_intron=rng.choice([300, 800, 2000]), io=rng.choice([29, 29, 25, 35]),
                          io_end=rng.choice([19, 19, 12]), go=rng.choice([11, 11, 9]), ge=1, fs=rng.choice([23, 23, 17]), xdrop=rng.choice([100, 100, 40]),
                          end_bonus=rng.choice([5, 5, 0, 10]), ie_coef=rng.choice([.5, .5, 1.0]), sp_model=rng.choice([1, 1, 2, 0]),
                          kmer2=5), spsc=spsc)


def build_P(o, spsc_on):
    sp = sp_model(o["sp_model"])
    sp = [int(sp[i] * f32(1.0) + f32(.499)) for i in range(6)]
    io, io_end = o["io"], o["io_end"]
    if spsc_on:
        io += 10; io_end += 10
    opt = Opt(go=o["go"], ge=o["ge"], io=io, fs=o["fs"], xdrop=o["xdrop"], end_bonus=o["end_bonus"], ie_coef=f32(o["ie_coef"]), sp=sp, sc=set_stop_sc(MAT0, o["fs"]))
    return dict(opt=opt, mat=opt.sc, codon=CODON, kmer2=o["kmer2"], max_ext=o["max_ext"], max_intron=o["max_intron"], io=io, io_end=io_end,
                go=o["go"], ge=o["ge"], fs=o["fs"], more_dp=o.get("more_dp", False)), io, io_end


def run_align_case(c):
    o = c["opts"]
    spsc_on = c["spsc"] is not None
    P, io, io_end = build_P(o, spsc_on)
    ctg_len = len(c["contig"])
    strand = c["contig"] if not c["rev"] else [3 - x if x < 4 else 4 for x in c["contig"][::-1]]
    # spsc table
    ss_fn = None
    if spsc_on:
        max_sc = (io + 1) // 2 - 1
        max_sc = min(max_sc, io - o["go"], 14, 63)
        tabs = {0: [], 1: []}
        for pos, st, ty, sc in c["spsc"]:
            sc = max(-max_sc, min(max_sc, sc))
            sidx = 0 if st == "+" else 1
            p2 = pos if st == "+" else ctg_len - pos
            if 0 < p2 < ctg_len:
                tabs[sidx].append(p2 << 8 | (sc + 64) << 1 | (1 if ty == "A" else 0))
        for k in tabs: tabs[k].sort()
        vid_rev = 1 if c["rev"] else 0
        a = tabs[vid_rev]

        def find(x):
            if not a or x < a[0] >> 8: return -1
            s, e = 0, len(a)
            while s < e:
                mid = s + (e - s) // 2
                if x >= a[mid] >> 8 and (mid + 1 >= len(a) or x < a[mid + 1] >> 8): return mid
                if x < a[mid] >> 8: e = mid
                else: s = mid + 1
            raise Assert("find")

        def ss_fn(st, en):
            en = min(en, ctg_len)
            sc = [0xff] * (en - st)
            if a:
                l = find(st); r = find(en)
                for j in range(l + 1, r + 1):
                    x = (a[j] >> 8) - st; score = a[j] & 0xff
                    if x == en - st: continue
                    if sc[x] == 0xff or sc[x] < score: sc[x] = score
            return sc
    try:
        r = mp_align(P, strand, c["protein"], 1 if c["rev"] else 0, c["vs"], c["ve"], c["qs"], c["qe"], c["anchors"], c["extl0"], c["extr0"], ss_fn)
    except Assert:
        return {"status": "assert"}
    if r is None: return {"status": "none"}
    r["status"] = "ok"
    return r


def gen_kernel_case(rng):
    nl = rng.randrange(6, 260)
    al = rng.randrange(1, 70)
    prot = [rng.randrange(22) if rng.random() < 0.04 else rng.randrange(20) for _ in range(al)]
    # nucleotide: encode the protein with mutations and an intron or deletion, to make the kernel use all states
    base = back_translate(rng, prot)
    kind = rng.choice(["rand", "gene", "gene", "gene", "short"])
    if kind == "rand": ns = rand_dna(rng, nl)
    else:
        ns = list(base)
        if kind == "gene" and len(ns) > 20:
            for _ in range(rng.randrange(0, 3)):
                p = rng.randrange(6, len(ns) - 6)
                ns = ns[:p] + [2, 3] + rand_dna(rng, rng.randrange(20, 70)) + [0, 2] + ns[p:]
            ns = mutate(rng, ns, rng.choice([0, .02, .05]))
        ns = rand_dna(rng, rng.randrange(0, 30)) + ns + rand_dna(rng, rng.randrange(0, 30))
    flag = rng.choice([1, 1, 1, 2, 2, 4, 4])
    opt = dict(go=rng.choice([11, 11, 9, 5]), ge=rng.choice([1, 1, 2]), io=rng.choice([29, 29, 19, 39]), fs=rng.choice([23, 23, 17, 30]),
               xdrop=rng.choice([100, 100, 30]), end_bonus=rng.choice([5, 5, 0]), ie_coef=rng.choice([.5, .5, 1.0]), sp_model=rng.choice([1, 1, 2, 0]),
               null_bonus=-7)
    ss = None
    if rng.random() < 0.25:
        ss = [0xff if rng.random() < 0.6 else (rng.randrange(0, 40) + 64 - 20) << 1 | rng.randrange(2) for _ in range(len(ns))]
    return dict(ns=ns, aa=prot, flag=flag, opt=opt, ss=ss)


def run_kernel_case(c):
    o = c["opt"]
    sp = [int(x * f32(1.0) + f32(.499)) for x in sp_model(o["sp_model"])]
    opt = Opt(flag=c["flag"], go=o["go"], ge=o["ge"], io=o["io"], fs=o["fs"], xdrop=o["xdrop"], end_bonus=o["end_bonus"], ie_coef=f32(o["ie_coef"]),
              sp=sp, sp_null_bonus=o["null_bonus"], sc=set_stop_sc(MAT0, o["fs"]))
    try:
        r = ns_global_gs16b(c["ns"], len(c["ns"]), c["aa"], len(c["aa"]), opt, c["ss"])
    except Assert:
        return {"status": "assert"}
    out = {"status": "ok", "score": r["score"], "nt_len": r["nt_len"], "aa_len": r["aa_len"]}
    if r["cigar"] is not None: out["cigar"] = [(x >> 4, "MIDNSHP=XBFGUVE"[x & 0xf]) for x in r["cigar"]]
    return out


if __name__ == "__main__":
    if sys.argv[1] == "gen":
        kind, seed, n, out = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
        rng = random.Random(seed)
        with open(out, "w") as f:
            k = 0
            while k < n:
                if kind == "kernel":
                    c = gen_kernel_case(rng); e = run_kernel_case(c)
                else:
                    c = gen_align_case(rng, k)
                    if c is None: continue
                    if kind == "align_aflt": c["opts"]["more_dp"] = True  # R7-WP3: --dbg-aflt
                    if kind == "align_nosplice":  # R7-WP3: -S of main.c: bw = max_intron = max_ext = 1000, io = io_end = 10000
                        c["opts"].update(max_ext=1000, max_intron=1000, io=10000, io_end=10000)
                    e = run_align_case(c)
                f.write(json.dumps({"case": c, "expected": e}) + "\n"); k += 1
