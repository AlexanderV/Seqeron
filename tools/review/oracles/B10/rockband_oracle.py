#!/usr/bin/env python3
"""Independent transcription of Velvet 1.2.10 Rock Band (readCoherentGraph.c: readCoherentGraph, trimLongReadTips,
uniqueNodesConnect, goesToNode, updateMembers, admitGroupies, bypass, isUniqueSolexa; passageMarker.c:
disconnectNextPassageMarker, destroyPassageMarker, extractPassageMarker, transposePassageMarker, getStartOffset /
getFinishOffset / getPassageMarkerLength; run2.c order readCoherentGraph -> concatenateGraph).
Data model differs from the C# port on purpose: a long read is a python LIST of segments (node, first k-mer,
end k-mer, start offset, finish offset); the twin marker is the same segment seen with orientation -1; node marker
lists are rebuilt from per-segment insertion stamps (newest first, as insertPassageMarker prepends).
Deviations (identical in the C# port): arcs = (k-1)-overlaps of the node sequences; no -long_cov_cutoff / clipTipsHard /
correctGraph (the unit's DBG cleaning); long_cov = removeLowLongCoverageNodesAndDenounceDubiousReads (R4-WP7c); no read-start annotations; marker order = reads in input order; first supporting read's bases are used
(the consensus of the aligned long reads is a TODO in readCoherentGraph.c).
Usage: rockband_oracle.py N seed  -> jsonl on stdout."""
import json, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pebble_oracle import unitigs, rc, LN2  # shared double-stranded unitig builder (Pebble oracle)


class Seg:
    __slots__ = ("read", "first", "last", "node", "so", "fo", "stamp", "alive", "chain")

    def __init__(s, read, first, last, node, so, fo, stamp):
        s.read, s.first, s.last, s.node, s.so, s.fo, s.stamp, s.alive, s.chain = read, first, last, node, so, fo, stamp, True, None


def long_cov_clean(nodes, longs, k):
    """graphStats.c removeLowLongCoverageNodesAndDenounceDubiousReads on the unitig graph: getLongCoverage(node) = sum of the
    passage-marker lengths = occurrences of the node's k-mers in the long reads (both strands); `long_cov / length < cutoff` is C integer
    division; two passes with concatenateGraph in between and at the end."""
    lc = {}
    for r in longs:
        for t in (r, rc(r)):
            for i in range(len(t) - k + 1):
                lc[t[i:i + k]] = lc.get(t[i:i + k], 0) + 1

    def concat(nodes):
        def sq(i): return nodes[i] if i > 0 else rc(nodes[-i])
        changed = True
        while changed:
            changed = False
            for a in sorted(list(nodes) + [-i for i in nodes]):
                if abs(a) not in nodes:
                    continue
                tail = sq(a)[-(k - 1):]
                ss = [j for j in sorted(list(nodes) + [-i for i in nodes]) if sq(j)[:k - 1] == tail]
                if len(ss) != 1 or abs(ss[0]) == abs(a):
                    continue
                b = ss[0]
                pr = [x for x in sorted(list(nodes) + [-i for i in nodes]) if sq(x)[-(k - 1):] == sq(b)[:k - 1]]
                if len(pr) != 1:
                    continue
                m = sq(a) + sq(b)[k - 1:]
                del nodes[abs(b)]
                nodes[abs(a)] = m if a > 0 else rc(m)
                changed = True
                break

    return lc, concat


def rock_band(reads, longs, k, exp_cov, cutoff=2, min_len=0, long_cov=-1.0):
    reps, cnt = unitigs(list(reads) + list(longs), k)
    nodes = {i + 1: s for i, s in enumerate(reps)}
    if long_cov >= 0:
        lc, concat = long_cov_clean(nodes, longs, k)
        for _ in range(2):
            for i in sorted(nodes):
                s = nodes[i]
                n = len(s) - k + 1
                tot = sum(lc.get(s[j:j + k], 0) for j in range(n))
                if tot // n < long_cov:
                    del nodes[i]
            concat(nodes)
        nodes = {i + 1: s for i, s in enumerate(sorted({min(s, rc(s)) for s in nodes.values()}))}
    cov = {i: sum(cnt[s[j:j + k]] for j in range(len(s) - k + 1)) for i, s in nodes.items()}

    def seq(i):
        return nodes[i] if i > 0 else rc(nodes[-i])

    def L(i):
        return len(seq(i)) - k + 1

    uniq = {}
    for i in nodes:
        n = L(i)
        u = False
        if n > 50:
            d = cov[i] / n
            u = LN2 / 2 + n / (2 * exp_cov) * (exp_cov * exp_cov - d * d / 2) > 5
        uniq[i] = u

    def U(i):
        return uniq.get(abs(i), False)

    def ids():
        return sorted(list(nodes) + [-i for i in nodes])

    index = {}
    for i in ids():
        s = seq(i)
        for p in range(len(s) - k + 1):
            index[s[p:p + k]] = (i, p)

    stamp = [0]
    segs = []
    for ri, read in enumerate(longs):
        if len(read) < k:
            continue
        kmers = len(read) - k + 1
        chain = None
        j = 0
        while j < kmers:
            at = index.get(read[j:j + k])
            if at is None:  # removed node: deleteNextPassageMarker splices the chain
                j += 1
                continue
            e, pos = j + 1, at[1]
            while e < kmers and index.get(read[e:e + k]) == (at[0], pos + 1):
                e += 1
                pos += 1
            sg = Seg(ri, j, e, at[0], at[1], L(at[0]) - (pos + 1), stamp[0])
            stamp[0] += 1
            if chain is None:
                chain = []
            chain.append(sg)
            sg.chain = chain
            segs.append(sg)
            j = e

    # ---- views: (segment, orientation) ----
    def vnode(v): return v[0].node * v[1]
    def vso(v): return v[0].so if v[1] > 0 else v[0].fo
    def vfo(v): return v[0].fo if v[1] > 0 else v[0].so
    def vlen(v): return v[0].last - v[0].first

    def vnext(v):
        sg, o = v
        c = sg.chain
        j = c.index(sg) + (1 if o > 0 else -1)
        return (c[j], o) if 0 <= j < len(c) else None

    def terminal(v): return vnext(v) is None
    def initial(v): return vnext((v[0], -v[1])) is None

    def node_list(n):  # newest first
        out = [(sg, o) for sg in segs if sg.alive for o in (1, -1) if sg.node * o == n]
        out.sort(key=lambda v: -v[0].stamp)
        return out

    def kill(sg):
        sg.alive = False

    def remove_from_chain(sg):  # destroyPassageMarker: removes the segment and cuts the chain in two
        c = sg.chain
        j = c.index(sg)
        after = c[j + 1:]
        del c[j:]
        for x in after:
            x.chain = after
        kill(sg)

    def disconnect_next(v):  # disconnectNextPassageMarker + concatenatePassageMarkers; returns the absorbed middle
        mid = vnext(v)
        sg, o = v
        m = mid[0]
        if o > 0:
            sg.last, sg.fo = m.last, m.fo
        else:
            sg.first, sg.so = m.first, m.so
        sg.chain.remove(m)
        m.chain = [m]
        return m

    def has_arc(i):
        tail = seq(i)[-(k - 1):]
        return any(seq(j).startswith(tail) for j in ids())

    status = {}
    state = {"path": None, "stamp": stamp}

    # ---- trimLongReadTips ----
    for n in sorted(nodes):
        if U(n):
            continue
        for v in node_list(n):
            if not v[0].alive:
                continue
            if not initial(v) and not terminal(v):
                continue
            if terminal(v):
                v = (v[0], -v[1])
            while not U(vnode(v)):
                nx = vnext(v)
                if nx is not None:
                    prev = v
                    v = nx
                    remove_from_chain(prev[0])
                else:
                    remove_from_chain(v[0])
                    break

    def collect(n, keep):
        lst = []  # newest first
        for sm in node_list(n):
            if vfo(sm) > 2 * k:
                continue
            cur = vnext(sm)
            while cur is not None:
                cn = vnode(cur)
                if not U(cn):
                    cur = vnext(cur)
                    continue
                if status.get(cn):
                    if vso(cur) > 2 * k:
                        break
                    for e in lst:
                        if e[0] == cn:
                            e[2] += 1
                            break
                    break
                if vso(cur) > 2 * k:
                    break
                status[cn] = True
                lst.insert(0, [cn, sm if keep else None, 1])
                break
        return lst

    def unique_nodes_connect(s):
        if not has_arc(s) or not node_list(s):
            return False
        dest, multi = 0, False
        for cn, mk, mult in collect(s, True):
            status[cn] = False
            if mult >= cutoff:
                if dest == 0:
                    dest, state["path"] = cn, mk
                elif dest != cn:
                    multi = True
        if multi:
            uniq[abs(s)] = False
            return False
        if dest == 0 or dest == s or dest == -s:
            return False
        for cn, _, mult in collect(-dest, False):
            status[cn] = False
            if mult >= cutoff and cn != -s:
                multi = True
        if multi:
            uniq[abs(dest)] = False
            return False
        return True

    def goes_to(v, node):
        start = vnode(v)
        cur = vnext(v)
        while cur is not None:
            n = vnode(cur)
            if n == start or n == -start:
                return False
            if n == node:
                return True
            if U(n):
                return False
            cur = vnext(cur)
        return False

    def set_seq(n, s):
        nodes[abs(n)] = s if n > 0 else rc(s)

    def bypass():
        path = state["path"]
        by = vnode(path)
        nxt = 0
        while not terminal(path):
            nm = vnext(path)
            nxt = vnode(nm)
            while nxt == by:
                kill(disconnect_next(path))
                nm = vnext(path)
                if nm is None:
                    return by
                nxt = vnode(nm)
            if not U(nxt):
                guide = vnext(path)
                ln = vlen(guide)
                if ln > 0:
                    sg, o = guide
                    r = longs[sg.read]
                    kk = len(r) - k + 1
                    if o > 0:
                        add = r[sg.first + k - 1: sg.first + k - 1 + ln]
                    else:
                        add = rc(r)[kk - sg.last + k - 1: kk - sg.last + k - 1 + ln]
                    set_seq(by, seq(by) + add)
            else:
                cov[abs(by)] += cov[abs(nxt)]
                set_seq(by, seq(by) + seq(nxt)[k - 1:])
            # updateMembers
            nlen = L(nxt)
            for m in node_list(by):
                if not m[0].alive:
                    continue
                nm2 = vnext(m)
                if nm2 is not None and vnode(nm2) == nxt:
                    kill(disconnect_next(m))
                elif U(nxt) and goes_to(m, nxt):
                    while vnode(vnext(m)) != nxt:
                        kill(disconnect_next(m))
                    kill(disconnect_next(m))
                else:
                    if m[1] > 0:
                        m[0].fo += nlen
                    else:
                        m[0].so += nlen
            if terminal(path) or U(nxt):
                break
        # admitGroupies
        for m in node_list(nxt):
            sg, o = m
            sg.node = by * o
            sg.stamp = state["stamp"][0]
            state["stamp"][0] += 1
            if o > 0:
                sg.so += L(by)
            else:
                sg.fo += L(by)
        del nodes[abs(nxt)]
        return by

    prev = -1
    while prev != len(nodes):
        prev = len(nodes)
        for i in sorted(nodes):
            if i not in nodes or not U(i):
                continue
            n = i
            while unique_nodes_connect(n):
                n = bypass()
            n = -n
            while unique_nodes_connect(n):
                n = bypass()

    # concatenateGraph (1-1 chains)
    changed = True
    while changed:
        changed = False
        for a in ids():
            if abs(a) not in nodes:
                continue
            tail = seq(a)[-(k - 1):]
            ss = [j for j in ids() if seq(j).startswith(tail)]
            if len(ss) != 1:
                continue
            b = ss[0]
            if abs(b) == abs(a):
                continue
            head = seq(b)[:k - 1]
            if sum(1 for x in ids() if seq(x).endswith(head)) != 1:
                continue
            s = seq(a) + seq(b)[k - 1:]
            del nodes[abs(b)]
            nodes[abs(a)] = s if a > 0 else rc(s)
            changed = True
            break

    full = sorted([min(s, rc(s)) for s in nodes.values() if len(s) >= min_len], key=lambda s: (-len(s), s))
    return full, sorted((min(s, rc(s)) for s in reps), key=lambda s: (-len(s), s))


# ---------------- simulation ----------------
def rs(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def tile(genome, rng, length, step, both=True):
    out = []
    for p in range(0, len(genome) - length + 1, step):
        r = genome[p:p + length]
        out.append(rc(r) if both and rng.random() < 0.5 else r)
    return out


def mutate(r, rate, rng):
    s = list(r)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = rng.choice([c for c in "ACGT" if c != s[i]])
    return "".join(s)


def simulate(rng, idx):
    k = rng.choice([13, 15, 17, 19, 21])
    kind = idx % 6
    rlen = rng.randint(40, 90)
    R = rs(rng, rlen)
    fl = lambda: rs(rng, rng.randint(90, 140))
    if kind in (0, 1):          # A-R-B-spacer-C-R-D
        parts = [fl(), R, fl(), rs(rng, rng.randint(40, 120)), fl(), R, fl()]
    elif kind == 2:             # three copies
        parts = [fl(), R, fl(), R, fl(), R, fl()]
    elif kind == 3:             # inverted copy
        parts = [fl(), R, fl(), rs(rng, 60), fl(), rc(R), fl()]
    elif kind == 4:             # single copy (no repeat)
        parts = [fl(), R, fl(), fl()]
    else:                       # A-R-B only (R occurs twice, adjacent flank shared)
        parts = [fl(), R, fl(), R, fl()]
    genome = "".join(parts)
    short = tile(genome, rng, 50, 4)
    llen = rng.choice([180, 220, 260]) if rlen < 100 else 260
    lstep = rng.choice([12, 20, 30])
    err = 0.0 if idx % 6 != 5 else rng.choice([0.002, 0.004])
    longs = [mutate(r, err, rng) if err else r for r in tile(genome, rng, llen, lstep)]
    if idx % 7 == 3:            # drop the long reads that span the first repeat copy region -> unresolved repeat
        longs = [r for r in longs if (R not in r and rc(R) not in r)]
    occ = (len(short) * (50 - k + 1) + len(longs) * (llen - k + 1)) / (len(genome) - k + 1)
    exp_cov = max(1.0, round(occ, 1))
    cutoff = [2, 2, 2, 1, 3, 2][idx % 6]
    resolvable = err == 0 and kind in (0, 1, 2, 5) and idx % 7 != 3 and cutoff <= 2
    return genome, short, longs, k, exp_cov, cutoff, err, resolvable


def main():
    n = int(sys.argv[1])
    seed = int(sys.argv[2])
    mode = sys.argv[3] if len(sys.argv) > 3 else ""
    rng = random.Random(seed)
    for idx in range(n):
        genome, short, longs, k, exp_cov, cutoff, err, resolvable = simulate(rng, idx)
        if mode == "longcov":
            # R4-WP7c: some long reads carry errors (error unitigs have long coverage 1) and some short-only stretches have none
            longs = [mutate(r, 0.012, rng) if rng.random() < 0.3 else r for r in longs]
            if rng.random() < 0.3:
                longs = longs[: max(2, len(longs) // 2)]
            long_cov = rng.choice([0.5, 1, 1, 2, 2, 3])
            contigs, unitig_nodes = rock_band(short, longs, k, exp_cov, cutoff, 0, long_cov)
            print(json.dumps({"id": idx, "k": k, "expCov": exp_cov, "cutoff": cutoff, "longCov": long_cov, "genome": genome,
                              "reads": short, "longReads": longs, "unitigs": unitig_nodes, "contigs": contigs}, separators=(",", ":")))
            continue
        contigs, unitig_nodes = rock_band(short, longs, k, exp_cov, cutoff)
        print(json.dumps({"id": idx, "k": k, "expCov": exp_cov, "cutoff": cutoff, "err": err, "resolvable": resolvable, "genome": genome,
                          "reads": short, "longReads": longs, "unitigs": unitig_nodes, "contigs": contigs}, separators=(",", ":")))


if __name__ == "__main__":
    main()
