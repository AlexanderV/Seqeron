"""Independent transcription oracle for miniprot's anchor chaining `mp_chain` (chain.c: comput_sc, mp_chain, mp_chain_backtrack,
mp_chain_bk_end, compact_a) read as TEXT from raw.githubusercontent.com/lh3/miniprot/master/ (nothing compiled or run);
float32 arithmetic is reproduced operation by operation (lin_pen = dd*.33334f, mp_log2 bit trick of mppriv.h).

usage: python miniprot_chain_oracle.py gen OUT.jsonl [N]
"""
import ctypes, json, random, struct, sys

INT32_MIN = -2 ** 31
MP_BLOCK_BONUS = 2


def f32(x):
    return ctypes.c_float(x).value


def mp_log2(x):
    i = struct.unpack("<I", struct.pack("<f", x))[0]
    log2 = f32(float(((i >> 23) & 255) - 128))
    i &= ~(255 << 23) & 0xFFFFFFFF
    i = (i + (127 << 23)) & 0xFFFFFFFF
    z = struct.unpack("<f", struct.pack("<I", i))[0]
    t = f32(f32(f32(-0.34484843) * z) + f32(2.02466578))
    t = f32(f32(t * z) - f32(0.67487759))
    return f32(log2 + t)


def comput_sc(ai, aj, max_dist_x, max_dist_y, bw, coef, is_spliced, bbit, kmer):
    dq = (ai & 0xFFFFFFFF) - (aj & 0xFFFFFFFF)
    dq3 = dq * 3
    if dq <= 0 or dq3 > max_dist_x: return INT32_MIN
    if dq > max_dist_y: return INT32_MIN
    if bbit > 0:
        bs = 1 << bbit
        dr3 = ((ai >> 32) - (aj >> 32)) << bbit
        if dr3 - bs <= dq3 <= dr3 + bs: dd = dd_signed = 0
        elif dq3 < dr3 - bs:
            dd = dr3 - bs - dq3; dd_signed = -dd
        else:
            dd = dq3 - (dr3 + bs); dd_signed = dd
    else:
        dr3 = (ai >> 32) - (aj >> 32)
        if dr3 == 0: return INT32_MIN
        dd = dr3 - dq3 if dr3 > dq3 else dq3 - dr3
        dd_signed = dq3 - dr3
    if dd > bw: return INT32_MIN
    if bbit > 0:
        sc = kmer if kmer < dq else dq
    elif kmer <= dq and kmer * 3 <= dr3:
        sc = kmer
    else:
        dr = dr3 // 3; q = dr3 - dr * 3
        dg = dr if dr < dq else dq
        sc = dg if dg < kmer else kmer
        if q != 0: sc -= 1
    if dd > 0:
        lin_pen = f32(f32(float(dd)) * f32(.33334))
        log_pen = f32(f32(coef * f32(mp_log2(f32(float(dd + 1))) - f32(1.0))) + f32(1.0)) if dd >= 2 else f32(float(dd))
        if is_spliced:
            if dd_signed < 0: sc -= int(lin_pen if lin_pen < log_pen else log_pen)
            else: sc -= int(f32(lin_pen + log_pen))
        else:
            sc -= int(f32(lin_pen + log_pen))
    if bbit > 0 and (ai >> 32) == (aj >> 32) and dd == 0: sc += MP_BLOCK_BONUS
    return sc


def bk_end(max_drop, z, f, p, t, k):
    i = z[k][1]; end_i = -1; max_i = i; max_s = 0
    if i < 0 or t[i] != 0: return i
    while True:
        t[i] = 2
        i = p[i]; end_i = i
        s = z[k][0] if i < 0 else z[k][0] - f[i]
        if s > max_s: max_s = s; max_i = i
        elif max_s - s > max_drop: break
        if not (i >= 0 and t[i] == 0): break
    i = z[k][1]
    while i >= 0 and i != end_i:
        t[i] = 0; i = p[i]
    return max_i


def backtrack(n, f, p, v, t, min_cnt, min_sc, max_drop):
    z = [(f[i], i) for i in range(n) if f[i] >= min_sc]
    if not z: return [], []
    z.sort(key=lambda e: e[0])           # radix_sort_mp128x: stable on x
    for i in range(n): t[i] = 0
    u = []; vv = []
    for k in range(len(z) - 1, -1, -1):
        if t[z[k][1]] == 0:
            n_v0 = len(vv)
            end_i = bk_end(max_drop, z, f, p, t, k)
            i = z[k][1]
            while i != end_i:
                vv.append(i); t[i] = 1; i = p[i]
            sc = z[k][0] if i < 0 else z[k][0] - f[i]
            if sc >= min_sc and len(vv) > n_v0 and len(vv) - n_v0 >= min_cnt:
                u.append((sc, len(vv) - n_v0))
            else:
                del vv[n_v0:]
    return u, vv


def compact(u, v, a):
    b = []; k = 0
    for sc, ni in u:
        k0 = k
        for j in range(ni):
            b.append(a[v[k0 + (ni - j - 1)]]); k += 1
    w = []; k = 0
    for i, (sc, ni) in enumerate(u):
        w.append((b[k] >> 32, k, i)); k += ni
    w.sort(key=lambda e: e[0])           # stable radix sort on the target position
    out_a = []; out_u = []
    for x, k, j in w:
        n = u[j][1]
        out_u.append(u[j]); out_a.extend(b[k:k + n])
    return out_u, out_a


def mp_chain(max_dist_x, max_dist_y, bw, max_skip, max_iter, min_cnt, min_sc, coef, is_spliced, kmer, bbit, a):
    n = len(a)
    if n == 0: return [], []
    max_drop = bw
    if max_dist_x < bw: max_dist_x = bw
    if max_dist_y < bw and not is_spliced: max_dist_y = bw
    if is_spliced: max_drop = 2 ** 31 - 1
    p = [-1] * n; f = [0] * n; v = [0] * n; t = [0] * n
    st = 0; hi = -1; hf = 0
    for i in range(n):
        max_j = -1; max_f = kmer; n_skip = 0
        while st < i and ((((a[i] >> 32) - (a[st] >> 32)) << bbit) > max_dist_x): st += 1
        if hi >= 0 and hi >= st:
            sc = hf + comput_sc(a[i], a[hi], max_dist_x, max_dist_y, bw, coef, is_spliced, bbit, kmer) if comput_sc(a[i], a[hi], max_dist_x, max_dist_y, bw, coef, is_spliced, bbit, kmer) != INT32_MIN else hf + INT32_MIN
            if sc > max_f: max_f = sc; max_j = hi
        else:
            hf = 0; hi = -1
        if i - st > max_iter: st = i - max_iter
        j = i - 1
        while j >= st:
            sc = comput_sc(a[i], a[j], max_dist_x, max_dist_y, bw, coef, is_spliced, bbit, kmer)
            if sc == INT32_MIN:
                j -= 1; continue
            sc += f[j]
            if sc > max_f:
                max_f = sc; max_j = j
                if n_skip > 0: n_skip -= 1
            elif t[j] == i:
                n_skip += 1
                if n_skip > max_skip: break
            if p[j] >= 0: t[p[j]] = i
            j -= 1
        f[i] = max_f; p[i] = max_j
        v[i] = v[max_j] if (max_j >= 0 and v[max_j] > max_f) else max_f
        if hf < max_f: hf = max_f; hi = i
    u, vv = backtrack(n, f, p, v, t, min_cnt, min_sc, max_drop)
    if not u: return [], []
    return compact(u, vv, a)


def simulate(rng):
    kmer = rng.choice([5, 6]); bbit = rng.choice([0, 0, 8])
    is_spliced = rng.random() < 0.7
    qlen = rng.randrange(60, 400)
    anchors = set()
    n_exon = rng.randrange(1, 5)
    cuts = sorted(rng.sample(range(10, qlen - 10), n_exon - 1)) if n_exon > 1 else []
    bounds = [0] + cuts + [qlen]
    pos = rng.randrange(0, 5000)
    for e in range(n_exon):
        ln = bounds[e + 1] - bounds[e]
        for q in range(bounds[e], bounds[e + 1]):
            if rng.random() < 0.55:
                t = (pos + (q - bounds[e]) * 3 + rng.randrange(0, 3)) if bbit == 0 else (pos + (q - bounds[e]) * 3) >> bbit
                anchors.add(((t if bbit == 0 else t) << 32) | (q + kmer - 1))
        pos += ln * 3 + rng.randrange(30, 4000)
    for _ in range(rng.randrange(0, 60)):               # random noise anchors (repeats)
        t = rng.randrange(0, pos + 3000) if bbit == 0 else rng.randrange(0, (pos + 3000) >> bbit)
        anchors.add((t << 32) | rng.randrange(kmer - 1, qlen))
    a = sorted(anchors)
    if rng.random() < 0.3 and len(a) > 4: a = a[:rng.randrange(3, len(a))]
    params = dict(max_dist_x=rng.choice([200000, 20000, 4000]), max_dist_y=rng.choice([1000, 400]), bw=rng.choice([200000, 10000, 1000]),
                  max_skip=rng.choice([25, 2]), max_iter=rng.choice([1000000, 50]), min_cnt=rng.choice([3, 2, 5]), min_sc=rng.choice([0, 20]),
                  coef=0.75, is_spliced=is_spliced, kmer=kmer, bbit=bbit)
    return a, params


def gen(out, n, seed=20260709):
    rng = random.Random(seed)
    with open(out, "w") as fh:
        k = 0
        while k < n:
            a, pr = simulate(rng)
            u, aa = mp_chain(pr["max_dist_x"], pr["max_dist_y"], pr["bw"], pr["max_skip"], pr["max_iter"], pr["min_cnt"], pr["min_sc"],
                             f32(pr["coef"]), pr["is_spliced"], pr["kmer"], pr["bbit"], list(a))
            fh.write(json.dumps(dict(anchors=[[x >> 32, x & 0xFFFFFFFF] for x in a], params=pr,
                                     chains=[dict(score=s, count=c) for s, c in u],
                                     chain_anchors=[[x >> 32, x & 0xFFFFFFFF] for x in aa])) + "\n")
            k += 1


if __name__ == "__main__" and sys.argv[1] == "gen":
    gen(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 140)
    n = 0; c = 0
    for l in open(sys.argv[2]):
        d = json.loads(l); n += 1; c += 1 if d["chains"] else 0
    print(n, "cases;", c, "with >= 1 chain")
