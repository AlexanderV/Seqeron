#!/usr/bin/env python3
"""Independent transcription of Velvet 1.2.10 Pebble (shortReadPairs.c, scaffold.c, readCoherentGraph.c) on a
node-centric unitig graph. Sources opened: shortReadPairs.c (markInterestingNodes, integrateDerivativeDistances,
pathIsClear, pushNeighbours, findOppositeNode, expandLongNode(s)), scaffold.c (projectFromReadPair, createConnection,
readjustConnection, expectedNumberOfConnections, testConnection, removeUnreliableConnections), readCoherentGraph.c
(isUniqueSolexa: LONG_NODE_CUTOFF 50, PROBABILITY_CUTOFF 5, LN2 0.693147), run2.c (pipeline order).
Deviations (identical in the C# port): scaffold rebuilt from the read occurrences after every merge instead of the
incremental recenter/absorb bookkeeping; no correctGraphLocally; no single-read (direct) connections; no gap jumps;
connection / arc iteration order = ascending signed node id.
Usage: pebble_oracle.py --cases N seed  -> jsonl on stdout."""
import json, math, random, struct, sys

LN2 = 0.693147
BACK = 100


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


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


def pebble(reads, pairs, k, ins, sd, exp_cov, min_pair=5, frac=0.1, min_len=0):
    reps, cnt = unitigs(reads, k)
    nodes = {i + 1: s for i, s in enumerate(reps)}
    cov = {i: sum(cnt[s[j:j + k]] for j in range(len(s) - k + 1)) for i, s in nodes.items()}
    mate = {}
    for a, b in pairs:
        mate[a] = b
        mate[b] = a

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
        sc = {}  # (a,b) -> dict
        insvar = sd * sd

        def create(a, b, direct, paired, dist, var):
            if U(b) and b < a:
                return
            c = sc.get((a, b))
            if c is None:
                c = dict(d=f32(float(dist)), v=f32(float(var)), dc=direct, pc=paired)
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

        for a in ids():
            if not U(a):
                continue
            for (ridx, pos, off) in occ[a]:
                if ridx not in mate:
                    continue
                for t in ids():
                    for (r2, tp, to) in occ[t]:
                        if r2 != mate[ridx]:
                            continue
                        if t == a or t == -a:
                            continue
                        if U(t) and t < a:
                            continue
                        distance, variance = int(round(ins)), tr(insvar)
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
        # removeUnreliableConnections
        counts = {}
        for a in ids():
            if U(a):
                counts[a] = sum(1 for o in occ[a] if o[0] in mate)

        def norm(x):
            return 0.4 * math.exp(-x * x / 2)

        def norm_int(x, y):
            return (math.erf(0.7 * y) - math.erf(0.7 * x)) / 2

        def expected(a, b, c):
            mu = int(round(ins))
            sigma = math.sqrt(insvar)
            if mu <= 0:
                return 0
            if L(a) < L(b):
                ll, sl, lc = L(b), L(a), counts[b]
            else:
                ll, sl, lc = L(a), L(b), counts[a]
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
                ok = c["pc"] + c["dc"] >= min_pair and c["pc"] >= expected(a, b, c) * frac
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


def simulate(rng, k, seed_len):
    """genome  A R B ... C R D  (R repeat longer than the read length, pairs span it)."""
    def rs(n):
        return "".join(rng.choice("ACGT") for _ in range(n))
    a, b, c, d, rep, spacer = rs(seed_len), rs(seed_len), rs(seed_len), rs(seed_len), rs(40), rs(30)
    genome = a + rep + b + spacer + c + rep + d
    rl, ins, sd = 30, 200, 15
    reads, pairs = [], []
    n_frag = 12 * len(genome) // (2 * rl) * 2
    for _ in range(n_frag):
        fl = max(2 * rl, int(rng.gauss(ins, sd)))
        st = rng.randrange(0, len(genome) - fl + 1)
        frag = genome[st:st + fl]
        r1, r2 = frag[:rl], rc(frag)[:rl]
        if rng.random() < 0.5:
            frag = rc(frag)
            r1, r2 = frag[:rl], rc(frag)[:rl]
        reads += [r1, r2]
        pairs.append([len(reads) - 2, len(reads) - 1])
    return genome, reads, pairs, ins, sd


if __name__ == "__main__":
    n, seed = int(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    for c in range(n):
        k = 15
        genome, reads, pairs, ins, sd = simulate(rng, k, rng.choice([60, 80]))
        cov_k = len(reads) * (len(reads[0]) - k + 1) / len(genome)
        out = pebble(reads, pairs, k, ins, sd, cov_k, 5, 0.1, 0)
        base = unitigs(reads, k)[0]
        print(json.dumps(dict(genome=genome, reads=reads, pairs=pairs, k=k, ins=ins, sd=sd, expCov=cov_k,
                              minPair=5, contigs=out, unitigs=base)))
