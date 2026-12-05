"""Independent transcription oracle for the miniprot search layer: index and sketch (sketch.c: mp_hash32_mask, mp_sketch_prot,
mp_sketch_clean_orf, mp_sketch_nt4; index.c: mp_idx_boff, mp_idx_block2pos, build_worker, build_bidx; ntseq.c: mp_ntseq_get),
seed collection and region generation (map.c: mp_map, mp_cal_max_occ, mp_refine_reg; hit.c: mp_reg_gen_from_block, mp_sort_reg,
mp_set_parent, mp_sync_regs, mp_select_sub, mp_select_multi_exon, mp_cal_max_ext, mp_collate_a, mp_cal_chn_sc_ungap) and the
window preparation of mp_align (align.c: mp_filter_seed, extl/extr, as/ae), read as TEXT from
raw.githubusercontent.com/lh3/miniprot/master/ (nothing compiled or run; building the binary was refused by the environment).
mp_chain is imported from miniprot_chain_oracle.py (already a separate transcription of chain.c).

usage: python miniprot_index_oracle.py gen OUT.jsonl [N]
"""
import ctypes, json, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import miniprot_chain_oracle as ch

M32 = 0xFFFFFFFF
AA_I2C = "ARNDCQEGHILKMFPSTWYV*X"
A2R = [0, 2, 4, 4, 6, 5, 5, 8, 3, 10, 11, 2, 11, 12, 7, 1, 1, 13, 12, 10, 14, 15]
CODON_STD = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLFX"


def f32(x):
    return ctypes.c_float(x).value


def make_tables(trans=CODON_STD):
    aa20 = [21] * 256
    aa13 = [15] * 256
    for i, c in enumerate(AA_I2C):
        for ch_ in (c, c.upper(), c.lower()):
            aa20[ord(ch_)] = i
            aa13[ord(ch_)] = A2R[i]
    codon = [aa20[ord(trans[i])] for i in range(64)]
    codon13 = [A2R[codon[i]] for i in range(64)]
    return aa20, aa13, codon, codon13


AA20, AA13, CODON, CODON13 = make_tables()


def nt4(c):
    return {"A": 0, "C": 1, "G": 2, "T": 3}.get(c.upper(), 4)


def hash32_mask(key, mask):
    key = (key + (~(key << 15) & M32)) & mask
    key ^= key >> 10
    key = (key + ((key << 3) & M32)) & mask
    key ^= key >> 6
    key = (key + (~(key << 11) & M32)) & mask
    key ^= key >> 16
    return key


def sketch_prot(seq, kmer, mod_bit):
    a = []
    x = 0; l = 0
    mask_k = (1 << (kmer * 4)) - 1; mask_mod = (1 << mod_bit) - 1
    for i, ch_ in enumerate(seq):
        c = AA13[ord(ch_)] if ord(ch_) < 256 else 15
        if c < 14:
            x = ((x << 4) | c) & mask_k
            l += 1
            if l >= kmer:
                y = hash32_mask(x, mask_k)
                if (y & mask_mod) == 0:
                    a.append((y >> mod_bit) << 32 | i)
        else:
            x = 0; l = 0
    return a


def clean_orf(seq, st, en, kmer, mod_bit, bbit, boff, a):
    mask_k = (1 << (kmer * 4)) - 1; mask_mod = (1 << mod_bit) - 1
    l = 0; x = 0
    i = st
    while i < en:
        codon = seq[i] << 4 | seq[i + 1] << 2 | seq[i + 2]
        assert seq[i] < 4 and seq[i + 1] < 4 and seq[i + 2] < 4
        x = ((x << 4) | CODON13[codon]) & mask_k
        l += 1
        if l >= kmer:
            y = hash32_mask(x, mask_k)
            if (y & mask_mod) == 0:
                a.append((y >> mod_bit) << 32 | (((i + 2) >> bbit) + boff))
        i += 3


def sketch_nt4(seq, min_aa_len, kmer, mod_bit, bbit, boff):
    a = []
    e = [-1, -1, -1]; k = [0, 0, 0]
    p = 1; codon = 0; l = 0
    for i in range(len(seq)):
        if p == 3: p = 0
        if seq[i] < 4:
            codon = ((codon << 2) | seq[i]) & 0x3F
            l += 1
            if l >= 3:
                aa = CODON[codon]
                if aa >= 20:
                    if k[p] >= min_aa_len:
                        clean_orf(seq, e[p] + 1 - k[p] * 3, e[p] + 1, kmer, mod_bit, bbit, boff, a)
                    k[p] = 0; e[p] = -1
                else:
                    e[p] = i; k[p] += 1
        else:
            for q in range(3):
                if k[q] >= min_aa_len:
                    clean_orf(seq, e[q] + 1 - k[q] * 3, e[q] + 1, kmer, mod_bit, bbit, boff, a)
                k[q] = 0; e[q] = -1
            l = 0; codon = 0
        p += 1
    for p in range(3):
        if k[p] >= min_aa_len:
            clean_orf(seq, e[p] + 1 - k[p] * 3, e[p] + 1, kmer, mod_bit, bbit, boff, a)
    if len(a) <= 1: return a
    a.sort()
    out = [a[0]]
    for v in a[1:]:
        if v != out[-1]: out.append(v)
    return out


def ntseq_get(seq4, st, en, rev):
    n = len(seq4)
    if en < 0 or en > n: en = n
    s = seq4[st:en]
    if not rev: return list(s)
    return [c if c >= 4 else 3 - c for c in reversed(s)]


class Index:
    def __init__(self, contigs, io):
        self.io = io
        self.ctg = [(name, [nt4(c) for c in seq]) for name, seq in contigs]
        n = len(self.ctg)
        bs = 1 << io["bbit"]
        self.bo = []
        boff = 0
        for name, s in self.ctg:
            self.bo.append(boff); boff += (len(s) + bs - 1) >> io["bbit"]
            self.bo.append(boff); boff += (len(s) + bs - 1) >> io["bbit"]
        self.bo.append(boff)
        self.n_block = boff
        self.sk = []
        for j in range(2 * n):
            s = ntseq_get(self.ctg[j >> 1][1], 0, -1, j & 1)
            self.sk.append(sketch_nt4(s, io["min_aa_len"], io["kmer"], io["mod_bit"], io["bbit"], self.bo[j]))
        # bucket index: kb of bucket b = blocks ascending (contigs in order, each sketch sorted)
        self.bucket = {}
        for j in range(2 * n):
            for v in self.sk[j]:
                self.bucket.setdefault(v >> 32, []).append(v & M32)
        self.n_kb = sum(len(v) for v in self.bucket.values())

    def block2pos(self, b):
        a = self.bo; n_a = len(self.ctg) * 2
        if b >= a[n_a]: return -1
        st = 0; en = n_a - 1
        while st <= en:
            mid = (st + en) // 2
            if a[mid] <= b < a[mid + 1]: return mid
            elif b < a[mid]: en = mid - 1
            else: st = mid + 1
        return -2


def cal_max_occ(idx, sd):
    n = len(sd)
    cnt = sorted(len(idx.bucket.get(v >> 32, ())) for v in sd)
    q25 = cnt[int(n * .25 + .499)]
    q75 = cnt[int(n * .75 + .499)]
    return int(q75 + (q75 - q25) * 1.5 + 10.)


def cal_chn_sc_ungap(a, kmer):
    x = kmer
    for i in range(1, len(a)):
        a0 = a[i - 1]; a1 = a[i]
        dq = s32((a1 & M32) - (a0 & M32))
        dr3 = (a1 >> 32) - (a0 >> 32)
        dr = int(dr3 / 3) if dr3 >= 0 else -int(-dr3 / 3)
        q = dr3 - dr * 3
        dg = dq if dq < dr else dr
        if dq >= dr and q != 0: x -= 1
        else: x += dg if dg < kmer else kmer
    return x


def s32(x):
    x &= M32
    return x - (1 << 32) if x >= (1 << 31) else x


def cal_chn_sc_ungap_approx(r, a, kmer):
    x = kmer
    for i in range(1, r["cnt"]):
        a0 = a[r["off"] + i - 1]; a1 = a[r["off"] + i]
        dq = s32((a1 & M32) - (a0 & M32))
        x += dq if dq < kmer else kmer
        if (a1 >> 32) == (a0 >> 32): x += 2
    return x


def reg_gen_from_block(idx, u, a):
    reg = []
    k = 0
    for ui in u:
        n = ui[1]
        r = dict(off=k, cnt=n, id=0, parent=0, n_sub=0, subsc=0, hash=0)
        is_ = k; ie = k + n - 1
        ts = idx.block2pos(a[is_] >> 32)
        te = idx.block2pos(a[ie] >> 32)
        assert ts <= te
        if ts == te:
            r["vid"] = ts
        else:
            j = k
            while j < k + n:
                if (a[j] >> 32) >= idx.bo[ts + 1]: break
                j += 1
            assert j < k + n
            js = j
            j = k + n - 1
            while j >= js:
                if (a[j] >> 32) < idx.bo[te]: break
                j -= 1
            je = j + 1
            if js - k > k + n - je:
                r["vid"] = ts; ie = js - 1
            else:
                r["vid"] = te; is_ = je
        bbit = idx.io["bbit"]
        r["vs"] = ((a[is_] >> 32) - idx.bo[r["vid"]]) << bbit
        r["ve"] = ((a[ie] >> 32) - idx.bo[r["vid"]] + 1) << bbit
        r["qs"] = a[is_] & M32
        r["qe"] = a[ie] & M32
        if ts == te: r["chn_sc"] = ui[0]
        else: r["chn_sc"] = int(ui[0] * (ie - is_ + 1) / n + .499)
        r["chn_sc_ungap"] = cal_chn_sc_ungap_approx(r, a, idx.io["kmer"])
        k += n
        reg.append(r)
    return reg


def sort_reg(regs):
    aux = []
    for i, r in enumerate(regs):
        if r["cnt"] > 0:
            score = r["dp_max"] if r.get("dp_max") is not None else r["chn_sc"]
            aux.append(((score << 32) | r["hash"], i))
    aux.sort(key=lambda e: e[0])            # radix_sort_mp128x: stable on x
    return [regs[i] for _, i in reversed(aux)]


def set_parent(regs, mask_level, mask_len, sub_diff):
    n = len(regs)
    if n <= 0: return
    r = regs
    for i in range(n): r[i]["id"] = i
    w = [0] * n
    w[0] = 0; r[0]["parent"] = 0
    k = 1
    for i in range(1, n):
        ri = r[i]
        si = ri["qs"]; ei = ri["qe"]; n_cov = 0; uncov_len = 0
        cov = []
        skip_test = False
        for j in range(k):
            rp = r[w[j]]
            sj = rp["qs"]; ej = rp["qe"]
            if ej <= si or sj >= ei: continue
            if sj < si: sj = si
            if ej > ei: ej = ei
            cov.append(sj << 32 | ej)
        n_cov = len(cov)
        j_hit = k
        if n_cov == 0:
            skip_test = True
        else:
            cov.sort()
            x = si
            for c in cov:
                if (c >> 32) > x: uncov_len += (c >> 32) - x
                x = (c & M32) if (c & M32) > x else x
            if ei > x: uncov_len += ei - x
        if not skip_test:
            for j in range(k):
                rp = r[w[j]]
                sj = rp["qs"]; ej = rp["qe"]
                if ej <= si or sj >= ei: continue
                mn = min(ej - sj, ei - si); mx = max(ej - sj, ei - si)
                if si < sj:
                    ol = 0 if ei < sj else (ei - sj if ei < ej else ej - sj)
                else:
                    ol = 0 if ej < si else (ej - si if ej < ei else ei - si)
                if f32(f32(f32(ol) / f32(mn)) - f32(f32(uncov_len) / f32(mx))) > f32(mask_level) and uncov_len <= mask_len:
                    cnt_sub = 0; sci = ri["chn_sc"]
                    ri["parent"] = rp["parent"]
                    rp["subsc"] = rp["subsc"] if rp["subsc"] > sci else sci
                    if ri["cnt"] >= rp["cnt"]: cnt_sub = 1
                    if rp.get("dp_max") is not None and ri.get("dp_max") is not None and (rp["vid"] != ri["vid"] or rp["vs"] != ri["vs"] or rp["ve"] != ri["ve"] or ol != mn):
                        sci = ri["dp_max"]
                        rp["dp_max2"] = max(rp.get("dp_max2", 0), sci)
                        if rp["dp_max"] - ri["dp_max"] <= sub_diff: cnt_sub = 1
                    if cnt_sub: rp["n_sub"] += 1
                    j_hit = j
                    break
        if j_hit == k:
            w[k] = i; k += 1
            ri["parent"] = i; ri["n_sub"] = 0


def sync_regs(regs, n):
    if n <= 0: return
    max_id = -1
    for i in range(n): max_id = max(max_id, regs[i]["id"])
    tmp = [-1] * (max_id + 1)
    for i in range(n):
        if regs[i]["id"] >= 0: tmp[regs[i]["id"]] = i
    for i in range(n):
        r = regs[i]
        r["id"] = i
        if r["parent"] == -2: r["parent"] = i
        elif r["parent"] >= 0 and tmp[r["parent"]] >= 0: r["parent"] = tmp[r["parent"]]
        else: r["parent"] = -1


def select_sub(regs, pri_ratio, min_diff, best_n):
    """In place on the list, exactly as the C code (reads r[p] after earlier slots were overwritten)."""
    n = len(regs)
    if pri_ratio > 0.0 and n > 0:
        pr = f32(pri_ratio)
        n_2nd = 0; chn_sc_ungap = -1
        for i in range(n): chn_sc_ungap = max(chn_sc_ungap, regs[i]["chn_sc_ungap"])
        r = [dict(x) for x in regs]
        k = 0
        for i in range(n):
            p = r[i]["parent"]
            sci = r[i]["dp_max"] if r[i].get("dp_max") is not None else r[i]["chn_sc"]
            scp = r[p]["dp_max"] if r[p].get("dp_max") is not None else r[p]["chn_sc"]
            same = lambda: (r[i]["qs"] == r[p]["qs"] and r[i]["qe"] == r[p]["qe"] and r[i]["vid"] == r[p]["vid"] and r[i]["vs"] == r[p]["vs"] and r[i]["ve"] == r[p]["ve"])
            if p == i:
                r[k] = dict(r[i]); k += 1
            elif (f32(sci) >= f32(f32(scp) * pr) or sci + min_diff >= scp) and n_2nd < best_n:
                if not same():
                    r[k] = dict(r[i]); k += 1; n_2nd += 1
            elif r[i].get("dp_max") is None and r[p].get("dp_max") is None and chn_sc_ungap > 0 and f32(r[i]["chn_sc_ungap"]) >= f32(f32(chn_sc_ungap) * pr) and n_2nd < best_n:
                if not same():
                    r[k] = dict(r[i]); k += 1; n_2nd += 1
        if k != n: sync_regs(r, k)
        regs[:] = r[:k]


def select_multi_exon(regs, single_penalty):
    n = len(regs)
    if n < 2 or regs[0]["n_exon"] != 1: return
    i = 1
    while i < n:
        if regs[i]["n_exon"] >= 2: break
        i += 1
    if i == n: return
    if regs[0].get("dp_max") is None or regs[i].get("dp_max") is None: return
    if regs[0]["dp_max"] < regs[i]["dp_max"] + single_penalty:
        regs[0], regs[i] = regs[i], regs[0]


def cal_max_ext(idx, regs, a, min_ext, max_ext, use_nt):
    n = len(regs)
    if n <= 0: return []
    b = []
    for i, r in enumerate(regs):
        if use_nt:
            c = idx.ctg[r["vid"] >> 1]
            off = sum(len(idx.ctg[t][1]) for t in range(r["vid"] >> 1))
            x = r["vs"] + off + (len(c[1]) if r["vid"] & 1 else 0)
        else:
            x = a[r["off"]] >> 32
        b.append((x, i))
    b.sort(key=lambda e: e[0])
    ext = [None] * n
    for i in range(n):
        left = right = max_ext
        j = b[i][1]; r = regs[j]
        if i > 0:
            q = regs[b[i - 1][1]]
            if q["vid"] == r["vid"] and q["qe"] >= r["qs"]:
                left = min(r["vs"] - q["ve"], max_ext)
                left = max(left, min_ext)
        if i < n - 1:
            q = regs[b[i + 1][1]]
            if q["vid"] == r["vid"] and r["qe"] >= q["qs"]:
                right = min(q["vs"] - r["ve"], max_ext)
                right = max(right, min_ext)
        ext[j] = (left, right)
    return ext


def chain_call(o, kmer, bbit, a, is_splice, pre=False):
    if pre:
        w = 1 << bbit
        return ch.mp_chain(w, w, w, o["max_chn_max_skip"], o["max_chn_iter"], 2, 0, f32(o["chn_coef_log"]), 1 if is_splice else 0, kmer, bbit, a)
    return ch.mp_chain(o["max_intron"], o["max_gap"], o["bw"], o["max_chn_max_skip"], o["max_chn_iter"], o["min_chn_cnt"], o["min_chn_sc"],
                       f32(o["chn_coef_log"]), 1 if is_splice else 0, kmer, bbit, a)


def refine_reg(idx, o, q, r, extl, extr):
    io = idx.io
    kmer = o["kmer2"]
    ctg_len = len(idx.ctg[r["vid"] >> 1][1])
    as_ = r["vs"] - extl if r["vs"] > extl else 0
    ae = r["ve"] + extr if r["ve"] + extr < ctg_len else ctg_len
    cid = r["vid"] >> 1; rev = r["vid"] & 1
    nt = ntseq_get(idx.ctg[cid][1], (ctg_len - ae) if rev else as_, (ctg_len - as_) if rev else ae, rev)
    sd = sketch_nt4(nt, io["min_aa_len"], kmer, 0, 0, 0)
    for v in sketch_prot(q, kmer, 0):
        sd.append(v | 1 << 31)
    sd.sort()
    a = []
    k = 0
    for i in range(1, len(sd) + 1):
        if i == len(sd) or (sd[k] >> 32) != (sd[i] >> 32):
            j = k
            while j < i:
                if (sd[j] >> 31) & 1: break
                j += 1
            n1 = j - k; n2 = i - k - n1
            if n1 > 0 and n2 > 0 and n1 * n2 <= o["max_ava"]:
                for i1 in range(k, k + n1):
                    for i2 in range(k + n1, i):
                        a.append(((sd[i1] & M32) << 32) | (sd[i2] & 0x7FFFFFFF))
            k = i
    a.sort()
    u, a = chain_call(o, kmer, 0, a, not (o["flag_no_splice"]))
    if not u:
        r["cnt"] = 0; r["off"] = -1; r["a"] = None
        return
    max_sc = u[0][0]; max_i = 0
    for i in range(1, len(u)):
        if max_sc < u[i][0]: max_sc = u[i][0]; max_i = i
    k = sum(u[i][1] for i in range(max_i))
    n_a = u[max_i][1]
    a = a[k:k + n_a]
    r["chn_sc"] = u[max_i][0]
    r["cnt"] = n_a; r["off"] = 0
    r["qs"] = (a[0] & M32) - (kmer - 1)
    r["qe"] = (a[-1] & M32) + 1
    r["vs"] = as_ + (a[0] >> 32) + 1 - 3 * kmer
    r["ve"] = as_ + (a[-1] >> 32) + 1
    r["a"] = [(((x >> 32) + as_ - r["vs"]) << 32) | (x & M32) for x in a]
    r["chn_sc_ungap"] = cal_chn_sc_ungap(r["a"], kmer)


def filter_seed(a, max_aa_dist, min_cnt, kmer2, trim_back):
    cnt = len(a)
    i = 0
    while i < cnt:
        j = i + 1
        while j < cnt:
            x0 = a[j - 1] >> 32; y0 = s32(a[j - 1]); x1 = a[j] >> 32; y1 = s32(a[j])
            if (x1 - x0) % 3 != 0 or x1 - x0 > max_aa_dist * 3 or y1 - y0 > max_aa_dist: break
            j += 1
        if j - i >= min_cnt:
            t = s32(a[j - 1])
            k = j - 2
            while k >= i:
                if t - s32(a[k]) >= trim_back: break
                k -= 1
            t = s32(a[i]) + 1 - kmer2
            while i < k:
                if s32(a[i]) + 1 - t >= trim_back: break
                i += 1
            while i <= k:
                a[i] |= 1 << 31; i += 1
            i = j - 1
        i += 1


def default_map_opt():
    return dict(max_occ=20000, max_gap=1000, max_intron=200000, bw=200000, min_chn_cnt=3, max_chn_max_skip=25, max_chn_iter=1000000,
                min_chn_sc=0, chn_coef_log=0.75, max_ext=10000, max_ava=1000, mask_level=0.5, mask_len=2 ** 31 - 1, pri_ratio=0.7,
                best_n=30, kmer2=5, flag_no_splice=False, flag_no_pre_chain=False, flag_no_refine=False)


def region_out(r, with_a=False):
    d = {k: r[k] for k in ("vid", "vs", "ve", "qs", "qe", "chn_sc", "chn_sc_ungap", "cnt", "id", "parent", "n_sub", "subsc")}
    if with_a and r.get("a") is not None: d["a"] = r["a"]
    return d


def mp_map(idx, q, o):
    io = idx.io
    res = {}
    is_splice = not o["flag_no_splice"]
    sd = sketch_prot(q, io["kmer"], io["mod_bit"])
    sd.sort()
    res["sketch"] = list(sd)
    if len(sd) >= 8:
        max_occ = cal_max_occ(idx, sd)
        if max_occ > o["max_occ"]: max_occ = o["max_occ"]
    else:
        max_occ = o["max_occ"]
    res["maxOcc"] = max_occ
    a = []
    for v in sd:
        kb = idx.bucket.get(v >> 32, [])
        if len(kb) <= max_occ:
            for b in kb: a.append((b << 32) | (v & M32))
    a.sort()
    res["anchors"] = list(a)
    if not o["flag_no_pre_chain"] and is_splice:
        u, a = chain_call(o, io["kmer"], io["bbit"], a, is_splice, pre=True)
        a.sort()
    res["preChain"] = list(a)
    u, a = chain_call(o, io["kmer"], io["bbit"], a, is_splice)
    res["chains"] = [list(x) for x in u]
    res["chainAnchors"] = list(a)
    reg = reg_gen_from_block(idx, u, a)
    reg = sort_reg(reg)
    set_parent(reg, o["mask_level"], o["mask_len"], io["kmer"])
    select_sub(reg, f32(f32(o["pri_ratio"]) * f32(o["pri_ratio"])), io["kmer"] * 2, o["best_n"])
    res["regions1"] = [region_out(r) for r in reg]
    if not o["flag_no_refine"]:
        ext = cal_max_ext(idx, reg, a, 100, o["max_ext"], False)
        res["ext1"] = [list(e) for e in ext]
        nr = []
        for i, r in enumerate(reg):
            refine_reg(idx, o, q, r, ext[i][0], ext[i][1])
            if r["cnt"] > 0: nr.append(r)
        reg = nr
        a = []
        for r in reg:
            r["off"] = len(a); a.extend(r["a"])
        reg = sort_reg(reg)
        set_parent(reg, o["mask_level"], o["mask_len"], io["kmer"])
        select_sub(reg, f32(f32(o["pri_ratio"]) * f32(o["pri_ratio"])), io["kmer"] * 2, o["best_n"])
    res["regions2"] = [region_out(r, True) for r in reg]
    ext = cal_max_ext(idx, reg, a, 100, o["max_intron"] // 2, True)
    res["ext2"] = [list(e) for e in ext]
    wins = []
    ql = len(q)
    for i, r in enumerate(reg):
        aa = [x for x in r["a"]]
        filter_seed(aa, 6, 3, o["kmer2"], o["kmer2"] + 1)
        ok = any((x >> 31) & 1 for x in aa)
        w = dict(ok=ok, vid=r["vid"])
        if ok:
            extl = extr = o["max_ext"]
            if r["qs"] >= 10: extl = o["max_intron"] // 2
            if ql - r["qe"] >= 10: extr = o["max_intron"] // 2
            if ext[i][0] > 0: extl = min(extl, ext[i][0])
            if ext[i][1] > 0: extr = min(extr, ext[i][1])
            ctg_len = len(idx.ctg[r["vid"] >> 1][1])
            w["as"] = r["vs"] - extl if r["vs"] > extl else 0
            w["ae"] = r["ve"] + extr if r["ve"] + extr < ctg_len else ctg_len
            w["flags"] = [(x >> 31) & 1 for x in aa]
        wins.append(w)
    res["windows"] = wins
    return res


# ---------------------------------------------------------------- generator
def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


PROT_AA = "ARNDCQEGHILKMFPSTWYV"
CODONS = {}
for i, c in enumerate(CODON_STD[:64]):
    n = "ACGT"
    CODONS.setdefault(c, []).append(n[i >> 4] + n[(i >> 2) & 3] + n[i & 3])


def back_translate(prot, rng):
    return "".join(rng.choice(CODONS[a]) for a in prot)


def gen_case(rng, idx_no):
    io = dict(bbit=rng.choice([4, 5, 6, 8]), min_aa_len=rng.choice([10, 15, 20, 30]), kmer=rng.choice([4, 5, 6]), mod_bit=rng.choice([0, 1, 1, 2]))
    o = default_map_opt()
    o["kmer2"] = rng.choice([4, 5, 5, 6])
    if rng.random() < 0.25: o["max_occ"] = rng.choice([1, 2, 3, 20])
    if rng.random() < 0.3: o["max_intron"] = o["bw"] = rng.choice([500, 2000, 20000])
    if rng.random() < 0.2: o["flag_no_pre_chain"] = True
    if rng.random() < 0.15: o["flag_no_splice"] = True; o["max_intron"] = o["bw"] = o["max_ext"] = 1000
    if rng.random() < 0.2: o["best_n"] = rng.choice([1, 2, 5])
    if rng.random() < 0.15: o["min_chn_cnt"] = rng.choice([2, 4])
    n_ctg = rng.choice([1, 1, 2, 3])
    plen = rng.randint(40, 130)
    prot = "".join(rng.choice(PROT_AA) for _ in range(plen))
    contigs = []
    for c in range(n_ctg):
        L = rng.randint(400, 3500)
        s = list("".join(rng.choice("ACGT") for _ in range(L)))
        if rng.random() < 0.25:
            for _ in range(rng.randint(1, 3)):
                pos = rng.randrange(L); s[pos] = "N"
        s = "".join(s)
        n_copy = rng.choice([0, 1, 1, 1, 2])
        for _ in range(n_copy):
            mp = list(prot)
            for i in range(plen):
                if rng.random() < rng.choice([0.0, 0.05, 0.15, 0.3]): mp[i] = rng.choice(PROT_AA)
            if rng.random() < .3:
                cut = rng.randint(0, plen // 3); mp = mp[cut:]
            cds = back_translate("".join(mp), rng)
            n_int = rng.choice([0, 0, 1, 2])
            for _ in range(n_int):
                p = rng.randrange(6, max(7, len(cds) - 6))
                il = rng.randint(30, 140)
                intr = "GT" + "".join(rng.choice("ACGT") for _ in range(il - 4)) + "AG"
                cds = cds[:p] + intr + cds[p:]
            if rng.random() < .5: cds = revcomp(cds)
            if len(cds) + 10 < len(s):
                pos = rng.randrange(0, len(s) - len(cds))
                s = s[:pos] + cds + s[pos + len(cds):]
        contigs.append(("c%d" % c, s))
    q = list(prot)
    for i in range(plen):
        if rng.random() < rng.choice([0.0, 0.1, 0.25]): q[i] = rng.choice(PROT_AA)
    q = "".join(q)
    if rng.random() < .1: q = q[:5] + "X" + q[6:]
    idx = Index(contigs, io)
    res = mp_map(idx, q, o)
    return dict(id=idx_no, contigs=[[n, s] for n, s in contigs], protein=q, io=io, opt=o, nBlock=idx.n_block, bo=idx.bo, nKb=idx.n_kb,
                sketches=idx.sk, result=res)


def gen_hit_case(rng, idx_no):
    """set_parent / select_sub / select_multi_exon / sort_reg with alignment scores (dp_max)."""
    n = rng.randint(1, 9)
    regs = []
    for i in range(n):
        qs = rng.randint(0, 60); qe = qs + rng.randint(5, 80)
        vs = rng.randint(0, 3000); ve = vs + rng.randint(30, 600)
        r = dict(off=0, cnt=rng.randint(3, 40), id=0, parent=0, n_sub=rng.choice([0, 0, 2]), subsc=rng.choice([0, 0, 7]), hash=0,
                 vid=rng.randint(0, 3), vs=vs, ve=ve, qs=qs, qe=qe, chn_sc=rng.randint(10, 200), chn_sc_ungap=rng.randint(10, 220),
                 n_exon=rng.choice([1, 1, 2, 3]))
        if rng.random() < .5: r["dp_max"] = rng.randint(20, 400); r["dp_max2"] = 0
        regs.append(r)
    has = any(r.get("dp_max") is not None for r in regs)
    if has:
        for r in regs:
            if r.get("dp_max") is None: r["dp_max"] = rng.randint(20, 400); r["dp_max2"] = 0
    kmer = rng.choice([4, 5, 6])
    mask_level = rng.choice([0.3, 0.5, 0.7]); pri = rng.choice([0.5, 0.7, 0.9]); best_n = rng.choice([1, 3, 30])
    single_pen = rng.choice([0, 5, 29])
    inp = [{k: v for k, v in r.items()} for r in regs]
    out = [dict(r) for r in regs]
    out = sort_reg(out)
    set_parent(out, mask_level, 2 ** 31 - 1, kmer)
    sorted_ = [dict(r) for r in out]
    select_sub(out, pri, kmer * 2, best_n)
    sel = [dict(r) for r in out]
    select_multi_exon(out, single_pen)
    def o(r):
        d = region_out(r)
        d["n_exon"] = r["n_exon"]
        if r.get("dp_max") is not None: d["dp_max"] = r["dp_max"]; d["dp_max2"] = r.get("dp_max2", 0)
        return d
    return dict(id=idx_no, kind="hit", regions=[o(r) for r in inp], maskLevel=mask_level, priRatio=pri, bestN=best_n, kmer=kmer, singlePenalty=single_pen,
                sorted=[o(r) for r in sorted_], selected=[o(r) for r in sel], final=[o(r) for r in out])


def main():
    if len(sys.argv) < 3 or sys.argv[1] != "gen":
        print(__doc__); return
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 150
    rng = random.Random(20260901)
    with open(sys.argv[2], "w") as fh:
        for i in range(n):
            fh.write(json.dumps(gen_case(rng, i)) + "\n")
        for i in range(n, n + 120):
            fh.write(json.dumps(gen_hit_case(rng, i)) + "\n")


if __name__ == "__main__":
    main()
