#!/usr/bin/env python3
"""Independent transcription of Velvet 1.2.10 Pebble (shortReadPairs.c, scaffold.c, readCoherentGraph.c) on a
node-centric unitig graph. Sources opened: shortReadPairs.c (markInterestingNodes, integrateDerivativeDistances,
pathIsClear, pushNeighbours, findOppositeNode, expandLongNode(s)), scaffold.c (projectFromReadPair, createConnection,
readjustConnection, expectedNumberOfConnections, testConnection, removeUnreliableConnections), readCoherentGraph.c
(isUniqueSolexa: LONG_NODE_CUTOFF 50, PROBABILITY_CUTOFF 5, LN2 0.693147), run2.c (pipeline order).
Deviations (identical in the C# port): scaffold rebuilt from the read occurrences after every merge instead of the
incremental recenter/absorb bookkeeping; no correctGraphLocally; connection / arc iteration order = ascending signed node id.
R4-WP7b/d extension (this file, pebble_oracle.py stays the R1 baseline): scaffold.c projectFromSingleRead (direct counts),
projectFromShortRead / projectFromNode / computeNodeToNodeMappings (shadow = mate-pair libraries, doMatePairs pass, clean flag),
testConnection over categories with PEBBLE_ROUND_NUM, run2.c pebbleRounds, shortReadPairs.c pushNeighbours force_jumps
(appendGap / absorbExtension), readSet.c pairedCategories, Velvet manual 4.1.2 orientation (same-strand library: first read rc).
Usage: pebble_ext_oracle.py KIND N seed  -> jsonl on stdout; KIND in single | jumps | libs | mate | base | unit."""
import json, math, random, struct, sys

LN2 = 0.693147
BACK = 100


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def f32(x):
    return struct.unpack("f", struct.pack("f", x))[0]


def tr(x):  # C double/float -> integer truncation
    return int(x)


def unitigs(reads, k):
    """maximal non-branching paths of the double-stranded k-mer graph (distinct k-mers); returns forward reps."""
    kmers = set()
    cnt = {}
    for r in reads:
        for s in (r, rc(r)):
            for i in range(len(s) - k + 1):
                km = s[i:i + k]
                kmers.add(km)
                cnt[km] = cnt.get(km, 0) + 1
    succ = {km: [km[1:] + c for c in "ACGT" if km[1:] + c in kmers] for km in kmers}
    pred = {km: [c + km[:-1] for c in "ACGT" if c + km[:-1] in kmers] for km in kmers}
    seen, out = set(), []

    def start(km):
        return not (len(pred[km]) == 1 and len(succ[pred[km][0]]) == 1)

    for km in sorted(kmers):
        if km in seen or not start(km):
            continue
        path = km
        seen.add(km)
        cur = km
        while len(succ[cur]) == 1 and len(pred[succ[cur][0]]) == 1 and succ[cur][0] not in seen:
            cur = succ[cur][0]
            seen.add(cur)
            path += cur[-1]
        out.append(path)
    for km in sorted(kmers):  # isolated cycles
        if km not in seen:
            path = km
            seen.add(km)
            cur = km
            while succ[cur][0] not in seen:
                cur = succ[cur][0]
                seen.add(cur)
                path += cur[-1]
            out.append(path)
    reps = sorted({min(p, rc(p)) for p in out})
    return reps, cnt


def project_single_c(node, nl, target, tl, pos, off, length, rpos, roff):
    nl2, tl2 = nl // 2, tl // 2
    half = nl2 + tl2
    dist, var = 0, 1.0
    if pos < 0:
        var += nl * nl // 16
    else:
        dist += pos - nl2
    if rpos < 0:
        var += tl * tl // 16
    else:
        dist += -rpos + tl2
    if roff < 0 or off < 0:
        var += length * length // 16
    else:
        dist += roff - off
    out = []
    if off > 0 and roff > 0:
        if off < roff:
            if dist - nl2 - tl2 < -10:
                pass
            elif dist < half:
                out.append((node, target, half, var))
            else:
                out.append((node, target, dist, var))
        elif off > roff:
            if -dist - nl2 - tl2 < -10:
                pass
            elif -dist < half:
                out.append((-node, -target, half, var))
            else:
                out.append((-node, -target, -dist, var))
    elif off > 0 and pos > 0:
        if dist - off > -nl2 and dist - off + length > nl2:
            out.append((node, target, half, var))
        elif dist - off < -nl2 and dist - off + length < nl2:
            out.append((-node, -target, half, var))
        else:
            out += [(node, target, half, var), (-node, -target, half, var)]
    elif roff > 0 and rpos > 0:
        if -dist - roff > -tl2 and -dist - roff + length > tl2:
            out.append((-node, -target, half, var))
        if -dist - roff < -tl2 and -dist - roff + length < tl2:
            out.append((node, target, half, var))
        else:
            out += [(node, target, half, var), (-node, -target, half, var)]
    else:
        out += [(node, target, half, var), (-node, -target, half, var)]
    return out


def unit_project(u):
    return [list(x) for x in project_single_c(u['node'], u['nl'], u['target'], u['tl'], u['pos'], u['off'], u['length'], u['rpos'], u['roff'])]


def pebble(reads, libs, k, exp_cov, min_pair=5, frac=0.1, min_len=0, single=True, jumps=True):
    reps, cnt = unitigs(reads, k)
    nodes = {i + 1: s for i, s in enumerate(reps)}
    cov = {i: sum(cnt[s[j:j + k]] for j in range(len(s) - k + 1)) for i, s in nodes.items()}
    reads = list(reads)
    mate, libof = {}, {}
    for li, lib in enumerate(libs):
        for a, b in lib["pairs"]:
            if lib.get("orient", "FR") == "SS":
                reads[a] = rc(reads[a])
            mate[a] = b
            mate[b] = a
            libof[a] = libof[b] = li
    paired_libs = sum(1 for lib in libs if lib["pairs"])
    ins_l = [int(lib["ins"]) for lib in libs]
    sd_l = [lib["sd"] for lib in libs]
    shadow = [bool(lib.get("mate", False)) for lib in libs]
    state = {"round": 0}

    def seq(i):
        return nodes[i] if i > 0 else rc(nodes[-i])

    def L(i):
        return len(seq(i)) - k + 1

    def twin(i):
        return -i

    def alive(i):
        return abs(i) in nodes

    def ids():
        return sorted(list(nodes) + [-i for i in nodes])

    uniq = {}
    for i, s in nodes.items():
        n = L(i)
        u = False
        if n > 50:
            d = cov[i] / n
            p = LN2 / 2 + n / (2 * exp_cov) * (exp_cov * exp_cov - d * d / 2)
            u = p > 5
        uniq[i] = u

    def U(i):
        return uniq.get(abs(i), False)

    def succs(i):
        s = seq(i)
        tail = s[-(k - 1):]
        return [j for j in ids() if seq(j)[:k - 1] == tail]

    def occurrences(i):
        s = seq(i)
        out = []
        for ridx, r in enumerate(reads):
            if len(r) < k:
                continue
            for p in range(len(s) - k + 1):
                m = min(len(r), len(s) - p)
                if s[p:p + k] == r[:k] and s[p:p + m] == r[:m]:
                    out.append((ridx, p, 0))
            for j in range(1, len(r) - k + 1):
                m = min(len(r) - j, len(s))
                if s[:k] == r[j:j + k] and r[j:j + m] == s[:m]:
                    out.append((ridx, -1, j))
        return out

    def build_scaffold():
        occ = {i: occurrences(i) for i in ids()}
        read_nodes = {}
        for i in ids():
            for (ridx, pos, off) in occ[i]:
                read_nodes.setdefault(ridx, []).append((i, pos, off))
        sc = {}  # (a,b) -> dict

        def create(a, b, direct, paired, dist, var):
            if U(b) and b < a:
                return
            c = sc.get((a, b))
            if c is None:
                c = dict(d=f32(float(dist)), v=f32(float(var)), dc=direct, pc=paired, clean=False)
                sc[(a, b)] = c
                if U(b):
                    sc[(b, a)] = dict(c)
            else:
                c["dc"] += direct
                c["pc"] += paired
                nd = (var * c["d"] + dist * c["v"]) / (var + c["v"])
                nv = (var * c["v"]) / (var + c["v"])
                c["d"], c["v"] = f32(nd), f32(nv)
                if U(b):
                    sc[(b, a)] = dict(c)

        def project_single(node, pos, off, length, target, rpos, roff):
            return project_single_c(node, L(node), target, L(target), pos, off, length, rpos, roff)

        def project_pair(a, pos, off, lib, ridx, do_mate):
            insvar = sd_l[lib] ** 2
            for t in ids():
                for (r2, tp, to) in occ[t]:
                    if r2 != mate[ridx]:
                        continue
                    if t == a or t == -a:
                        continue
                    if U(t) and t < a:
                        continue
                    if do_mate:
                        rv = sc.get((-a, -t))
                        if rv is not None and rv["clean"] and rv["pc"] + rv["dc"] >= min_pair:
                            continue
                    distance, variance = ins_l[lib], int(insvar)
                    if pos < 0:
                        variance += L(a) * L(a) // 16
                    else:
                        distance += pos - off - L(a) // 2
                    if tp < 0:
                        variance += L(t) * L(t) // 16
                    else:
                        distance += tp - to - L(t) // 2
                    if distance - L(a) // 2 - L(t) // 2 < -6 * math.sqrt(insvar):
                        continue
                    if distance < L(a) // 2 + L(t) // 2:
                        distance = L(a) // 2 + L(t) // 2
                    create(a, t, 0, 1, distance, variance)

        def project_node(a, do_mate, this_cat):
            if not U(a):
                return
            for (ridx, pos, off) in occ[a]:
                if single and not do_mate and len(read_nodes[ridx]) > 1:
                    length = len(reads[ridx]) - k + 1
                    mp, mo = (-1, -1) if pos < 0 else (pos, off)
                    for (t, tp, to) in read_nodes[ridx]:
                        target = -t
                        if target == -a or target == a:
                            continue
                        rp, ro = (-1, -1) if tp < 0 else (tp, to)
                        for (f, d, dist, var) in project_single(a, mp, mo, length, target, rp, ro):
                            create(f, d, 1, 0, dist, var)
                if ridx not in mate:
                    continue
                lib = libof[ridx]
                if shadow[lib] and lib > state["round"]:
                    continue
                if not shadow[lib] and not do_mate:
                    project_pair(a, pos, off, lib, ridx, False)
                elif shadow[lib] and do_mate and lib == this_cat:
                    project_pair(a, pos, off, lib, ridx, True)

        for a in ids():
            project_node(a, False, 0)
        if any(shadow):
            for cat in range(2):
                for c in sc.values():
                    c["clean"] = True
                if cat >= len(libs) or not shadow[cat]:
                    continue
                for a in ids():
                    project_node(a, True, cat)

        counts = {}
        for a in ids():
            if U(a):
                for li in range(len(libs)):
                    counts[(li, a)] = sum(1 for o in occ[a] if libof.get(o[0]) == li)

        def norm(x):
            return 0.4 * math.exp(-x * x / 2)

        def norm_int(x, y):
            return (math.erf(0.7 * y) - math.erf(0.7 * x)) / 2

        def expected(a, b, c, lib):
            mu = ins_l[lib]
            sigma = sd_l[lib]
            if mu <= 0:
                return 0
            if L(a) < L(b):
                ll, sl, lc = L(b), L(a), counts[(lib, b)]
            else:
                ll, sl, lc = L(a), L(b), counts[(lib, a)]
            D = tr(c["d"] - (ll + sl) // 2)
            M = (D - mu) / sigma
            N = (D + sl - mu) / sigma
            O = (D + ll - mu) / sigma
            P = (D + sl + ll - mu) / sigma
            left = ((norm(M) - norm(N)) - M * norm_int(M, N)) * sigma
            middle = sl * norm_int(N, O)
            right = ((norm(O) - norm(P)) - P * norm_int(O, P)) * (-sigma)
            r = (lc * (left + middle + right)) / ll
            return int(r) if r > 0 else 0

        for a in ids():
            for b in sorted(x[1] for x in sc if x[0] == a):
                c = sc.get((a, b))
                if c is None:
                    continue
                if not U(b):
                    continue
                total = sum(expected(a, b, c, li) for li in range(len(libs))
                            if not shadow[li] or li <= state["round"] + 1)
                ok = c["pc"] + c["dc"] >= min_pair and c["pc"] >= total * frac
                if not ok:
                    del sc[(a, b)]
                    sc.pop((b, a), None)
        return sc

    def conns(sc, a):
        return [(b, sc[(a, b)]) for b in sorted(x[1] for x in sc if x[0] == a)]

    def expand(node):
        modified = False
        while True:
            sc = build_scaffold()
            status, local, marked = {}, {}, []

            def reset(n, d, v, st):
                status[n] = st
                local[n] = [d, f32(v)]
                marked.append(n)

            def readjust(n, d, mind, v):
                lc = local[n]
                lc[0] = tr((v * lc[0] + d * lc[1]) / (v + lc[1]))
                lc[1] = f32((v * lc[1]) / (v + lc[1]))
                status[n] = 1 if lc[0] > mind else -1

            def integrate(owner, dest, c, mind, direction):
                if not U(dest):
                    return
                bd, bv = tr(c["d"]), c["v"]
                for d2, c2 in conns(sc, dest):
                    if d2 == owner:
                        continue
                    des = d2 if direction else -d2
                    dist = tr(bd - c2["d"]) if direction else tr(c2["d"] - bd)
                    var = c2["v"] + bv
                    if dist < mind:
                        continue
                    if status.get(des, 0):
                        readjust(des, dist, mind, var)
                    else:
                        reset(des, dist, var, 1)

            mind = L(node) // 2 - BACK
            status[node] = 1
            local[node] = [0, 1.0]
            marked.append(node)
            for dest, c in conns(sc, node):
                des = -dest
                if status.get(des, 0):
                    readjust(des, tr(c["d"]), mind, c["v"])
                else:
                    reset(des, tr(c["d"]), c["v"], 1)
                integrate(node, dest, c, mind, True)
            for dest, c in conns(sc, -node):
                if status.get(dest, 0):
                    readjust(dest, -tr(c["d"]), mind, c["v"])
                else:
                    reset(dest, -tr(c["d"]), c["v"], -1)
                integrate(-node, dest, c, mind, False)

            # findOppositeNode
            opp, dist = None, 0
            for n2 in reversed(marked):
                if n2 == node or not U(n2) or local[n2][0] < 0:
                    continue
                if opp is None or dist > local[n2][0]:
                    opp, dist = n2, local[n2][0]

            # pathIsClear
            path = None
            status[node] = 2
            maxrep, entrance, ext = 1, None, 0
            current, p = node, []
            while True:
                cand = None
                for d in succs(current):
                    if d == node or d == -node or status.get(d, 0) <= 0:
                        continue
                    if cand is None or status[cand] > status[d] or (
                            status[cand] == status[d] and ext > local[d][0] - L(d) // 2):
                        ext = local[d][0] - L(d) // 2
                        cand = d
                if cand is None:
                    for d in succs(current):
                        if status.get(d, 0) == 0 or d == node or d == -node:
                            continue
                        if cand is None or status[cand] < status[d] or (
                                status[cand] == status[d] and ext < local[d][0] - L(d) // 2):
                            ext = local[d][0] - L(d) // 2
                            cand = d
                if cand is None:
                    break
                sa = abs(status[cand])
                if cand == entrance and sa == maxrep + 1:
                    break
                elif sa > maxrep:
                    maxrep, entrance = sa, cand
                elif sa == 1:
                    maxrep, entrance = 1, None
                status[cand] += 1 if status[cand] > 0 else -1
                if abs(status[cand]) > 100:
                    break
                if U(cand) and opp is not None and cand != opp and ext > dist:
                    break
                p.append(cand)
                if U(cand):
                    path = p
                    break
                current = cand
            if path is None:
                if jumps and opp is not None and abs(opp) < abs(node):
                    gap = dist - L(node) // 2 - L(opp) // 2
                    joined = seq(node) + "N" * (gap if gap > 10 else 10) + seq(opp)[k - 1:]
                    cov[abs(node)] += cov[abs(opp)]
                    del nodes[abs(opp)]
                    nodes[abs(node)] = joined if node > 0 else rc(joined)
                return modified
            # pushNeighbours
            s = seq(node)
            for c in path:
                s += seq(c)[k - 1:]
            last = path[-1]
            cov[abs(node)] += cov[abs(last)]
            del nodes[abs(last)]
            nodes[abs(node)] = s if node > 0 else rc(s)
            modified = True

    for rnd in range(paired_libs + 1):
        state["round"] = rnd
        modified = True
        while modified:
            modified = False
            for i in sorted(list(nodes)):
                if i in nodes and uniq.get(i):
                    modified = expand(i) or modified
                    if i in nodes:
                        modified = expand(-i) or modified
    # concatenateGraph: join 1-1 chains
    changed = True
    while changed:
        changed = False
        for a in ids():
            if not alive(a):
                continue
            ss = succs(a)
            if len(ss) != 1:
                continue
            b = ss[0]
            if abs(b) == abs(a):
                continue
            pr = [x for x in ids() if seq(x)[-(k - 1):] == seq(b)[:k - 1]]
            if len(pr) != 1:
                continue
            s = seq(a) + seq(b)[k - 1:]
            del nodes[abs(b)]
            nodes[abs(a)] = s if a > 0 else rc(s)
            changed = True
            break
    res = [min(s, rc(s)) for s in nodes.values() if len(s) >= min_len]
    return sorted(res, key=lambda s: (-len(s), s))


def rs(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(rng, r, rate):
    if rate <= 0:
        return r
    out = []
    for ch in r:
        if rng.random() < rate:
            out.append(rng.choice([c for c in "ACGT" if c != ch]))
        else:
            out.append(ch)
    return "".join(out)


def sim_pairs(rng, genome, rl, ins, sd, n_frag, err=0.0, forbid=None, same_strand=False):
    """FR pairs from random fragments (either strand); `forbid` = (lo, hi) genome interval no read may touch;
    same_strand: first read given as its reverse complement (circularised-library input, to be undone by the orientation)."""
    reads, pairs = [], []
    tries = 0
    while len(pairs) < n_frag and tries < 50 * n_frag:
        tries += 1
        fl = max(2 * rl, int(rng.gauss(ins, sd)))
        if fl > len(genome):
            continue
        st = rng.randrange(0, len(genome) - fl + 1)
        frag = genome[st:st + fl]
        r1, r2 = frag[:rl], rc(frag)[:rl]
        if forbid is not None:
            lo, hi = forbid
            if (st < hi and st + rl > lo) or (st + fl - rl < hi and st + fl > lo):
                continue
        if rng.random() < 0.5:
            r1, r2 = r2, r1
        r1, r2 = mutate(rng, r1, err), mutate(rng, r2, err)
        if same_strand:
            r1 = rc(r1)
        reads += [r1, r2]
        pairs.append([len(reads) - 2, len(reads) - 1])
    return reads, pairs


def sim_single(rng, genome, rl, n, err=0.0, forbid=None):
    reads = []
    while len(reads) < n:
        st = rng.randrange(0, len(genome) - rl + 1)
        if forbid is not None and st < forbid[1] and st + rl > forbid[0]:
            continue
        r = mutate(rng, genome[st:st + rl], err)
        reads.append(r if rng.random() < 0.5 else rc(r))
    return reads


def exp_cov(reads, genome_len, k):
    return len(reads) * (len(reads[0]) - k + 1) / genome_len


def case_base(rng):
    k = 15
    seed_len = rng.choice([60, 80])
    a, b, c, d, rep, spacer = (rs(rng, seed_len), rs(rng, seed_len), rs(rng, seed_len), rs(rng, seed_len), rs(rng, 40), rs(rng, 30))
    genome = a + rep + b + spacer + c + rep + d
    ins, sd = 200, 15
    reads, pairs = sim_pairs(rng, genome, 30, ins, sd, 12 * len(genome) // 60 * 2)
    return dict(genome=genome, reads=reads, libs=[dict(pairs=pairs, ins=ins, sd=sd)], k=k, expCov=exp_cov(reads, len(genome), k),
                single=True, jumps=True)


def case_single(rng):
    """repeat shorter than the read length: reads span unique node - repeat - unique node (direct connections)."""
    k = rng.choice([13, 15, 17])
    rl = rng.choice([60, 70, 80])
    flank = rng.choice([90, 110, 130])
    rep = rs(rng, rng.choice([14, 20, 26]))
    parts = [rs(rng, flank) for _ in range(4)]
    genome = parts[0] + rep + parts[1] + rs(rng, 20) + parts[2] + rep + parts[3]
    err = rng.choice([0.0, 0.0, 0.0, 0.0, 0.002])
    reads = sim_single(rng, genome, rl, int(rng.choice([14, 20, 28]) * len(genome) / rl), err)
    libs = []
    if rng.random() < 0.4:
        pr, pp = sim_pairs(rng, genome, 36, 220, 20, 60, err)
        base = len(reads)
        reads = reads + pr
        libs = [dict(pairs=[[x + base, y + base] for x, y in pp], ins=220, sd=20)]
    return dict(genome=genome, reads=reads, libs=libs, k=k, expCov=exp_cov(reads, len(genome), k) / 1.0,
                single=True, jumps=rng.random() < 0.5)


def case_jumps(rng):
    """a coverage hole no read touches; pairs span it: the two unique nodes are joined through N."""
    k = rng.choice([15, 17])
    rl = 36
    left, right = rs(rng, rng.choice([300, 380])), rs(rng, rng.choice([300, 380]))
    hole = rng.choice([12, 25, 40, 70])
    genome = left + rs(rng, hole) + right
    ins, sd = rng.choice([(260, 20), (300, 25)])
    forbid = (len(left), len(left) + hole)
    err = rng.choice([0.0, 0.0, 0.0, 0.0, 0.002])
    reads, pairs = sim_pairs(rng, genome, rl, ins, sd, 16 * len(genome) // (2 * rl), err, forbid)
    return dict(genome=genome, reads=reads, libs=[dict(pairs=pairs, ins=ins, sd=sd)], k=k, expCov=exp_cov(reads, len(genome), k),
                single=True, jumps=rng.random() < 0.85, hole=hole)


def case_libs(rng):
    """two libraries of different insert sizes (short: 40 bp repeat; long: 160 bp repeat), optional mate-pair flag and orientation."""
    k = rng.choice([15, 17])
    parts = [rs(rng, rng.choice([100, 120])) for _ in range(6)]
    r_short, r_long = rs(rng, 40), rs(rng, 150)
    genome = parts[0] + r_short + parts[1] + parts[2] + r_long + parts[3] + r_short + parts[4] + parts[5] + r_long + parts[0][:30]
    err = rng.choice([0.0, 0.0, 0.0, 0.0, 0.002])
    r1, p1 = sim_pairs(rng, genome, 36, 200, 15, 14 * len(genome) // 72, err)
    ins2, sd2 = rng.choice([(600, 50), (700, 60)])
    mate = rng.random() < 0.5
    same = mate and rng.random() < 0.5
    r2, p2 = sim_pairs(rng, genome, 36, ins2, sd2, 6 * len(genome) // 72, err, None, same)
    reads = r1 + r2
    pairs2 = [[x + len(r1), y + len(r1)] for x, y in p2]
    libs = [dict(pairs=p1, ins=200, sd=15), dict(pairs=pairs2, ins=ins2, sd=sd2, mate=mate, orient="SS" if (same and rng.random() < 0.7) else "FR")]
    return dict(genome=genome, reads=reads, libs=libs, k=k, expCov=exp_cov(reads, len(genome), k),
                single=rng.random() < 0.7, jumps=rng.random() < 0.7)


def unit_single(rng):
    nl, tl = rng.randint(1, 300), rng.randint(1, 300)
    pos = rng.choice([-1, 0, rng.randint(1, 400)])
    off = -1 if pos < 0 else rng.choice([0, 0, rng.randint(1, 80)])
    rpos = rng.choice([-1, 0, rng.randint(1, 400)])
    roff = -1 if rpos < 0 else rng.choice([0, 0, rng.randint(1, 80)])
    length = rng.randint(5, 150)
    return dict(node=rng.choice([-7, 3]), target=rng.choice([-9, 5]), nl=nl, tl=tl, pos=pos, off=off, length=length, rpos=rpos, roff=roff)


if __name__ == "__main__":
    kind, n, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    gens = dict(base=case_base, single=case_single, jumps=case_jumps, libs=case_libs)
    for _ in range(n):
        if kind == "unit":
            u = unit_single(rng)
            ns = [None]
            row = dict(u)
            # project_single is local to build_scaffold; reuse through a tiny shim graph
            row["out"] = unit_project(u)
            print(json.dumps(row))
            continue
        c = gens[kind](rng)
        c["minPair"] = 5
        c["frac"] = 0.1
        c["contigs"] = pebble(c["reads"], c["libs"], c["k"], c["expCov"], 5, 0.1, 0, c["single"], c["jumps"])
        c["unitigs"] = unitigs(c["reads"], c["k"])[0]
        print(json.dumps(c))
