#!/usr/bin/env python3
"""Independent transcription of Huson, Reinert & Myers (2002) Bioinformatics 18 S1 S182, Algorithm 5.1/5.2 + section 6
('Additional combinatorial constraints') on random link graphs (R2-WP4, A19-15).
Source opened: the paper text (section 6 prose + Fig. 4 captions): (a)/(b) a mate-edge c between the active contig and a contig X of P2
places it before/after X; (c)/(d) through a third path P3, mate-edges c (active -> Y in P3) and d (X <-> Z in P3) place it before/after X;
path numbering per node and parity (two-colouring) conditions are the stated implementation.
Scenario (single active contig A = path P1, a chain P2 of contigs, a chain P3, forward-forward links):
  heavy sigma=0 links pre-form P2 and P3; the guide (A -> X_j, gap g, sigma > 0, weight 50) merges A into P2 (Algorithm 5.2: A is placed
  within +-floor(3 sigma) of the guide's distance; the placement is chosen by brute force over every integer shift: maximise
  (weight of satisfied order constraints - weight of violated), ties: smallest |shift - exact|, then smaller shift; first feasible one);
  light sigma=0 links (the constraints) are then ordinary Algorithm 5.1 end-to-end joins (no-ops when ends are taken / same path).
Feasibility (Algorithm 5.2): contigs of different paths may overlap only as an adjacent overlap whose bases agree (N wildcard),
the guided pair excepted. Cases whose final layout has a gap <= 0 are not generated.
Usage: scaffold_huson6_oracle.py N seed > cases.jsonl"""
import json, random, sys

SIGMA = 3.0


def solve(contigs, links, use_constraints):
    n = len(contigs)
    L = [len(c) for c in contigs]
    nxt = [None] * n      # successor contig (forward only)
    gap = {}
    prv = [None] * n
    root = list(range(n))

    def find(x):
        while root[x] != x:
            root[x] = root[root[x]]
            x = root[x]
        return x

    order = sorted(range(len(links)), key=lambda i: (-links[i]["w"], i))
    for li in order:
        l = links[li]
        a, b = l["c1"], l["c2"]
        if l["sd"] > 0:
            if find(a) == find(b):
                continue
            if not merge(l, contigs, L, links, nxt, prv, gap, find, root, use_constraints):
                return None
            continue
        if nxt[a] is not None or prv[b] is not None or find(a) == find(b):
            continue
        nxt[a] = b
        prv[b] = a
        gap[(a, b)] = l["gap"]
        root[find(a)] = find(b)
    seen, out = set(), []
    for s in range(n):
        if s in seen:
            continue
        h = s
        while prv[h] is not None:
            h = prv[h]
        path = [h]
        while nxt[path[-1]] is not None:
            path.append(nxt[path[-1]])
        seen.update(path)
        txt = contigs[path[0]]
        for u, v in zip(path, path[1:]):
            g = gap[(u, v)]
            if g <= 0:
                return None
            txt += "N" * g + contigs[v]
        out.append(txt)
    return out


def layout(c, nxt, prv, gap, L):
    h = c
    while prv[h] is not None:
        h = prv[h]
    pos, p, cur = {}, 0, h
    pos[cur] = 0
    while nxt[cur] is not None:
        p = pos[cur] + L[cur] + gap[(cur, nxt[cur])]
        cur = nxt[cur]
        pos[cur] = p
    return pos


def members(c, nxt, prv):
    h = c
    while prv[h] is not None:
        h = prv[h]
    r = [h]
    while nxt[r[-1]] is not None:
        r.append(nxt[r[-1]])
    return r


def merge(guide, contigs, L, links, nxt, prv, gap, find, root, use_constraints):
    a, b = guide["c1"], guide["c2"]
    if guide["gap"] < 0 and -guide["gap"] > min(L[a], L[b]):
        return False
    p1, p2 = layout(a, nxt, prv, gap, L), layout(b, nxt, prv, gap, L)
    exact = p2[b] - guide["gap"] - (p1[a] + L[a])
    window = int(SIGMA * guide["sd"])
    cons = []  # (first, second, weight): first before second
    if use_constraints:
        r1, r2 = find(a), find(b)
        for l in links:
            if l is guide:
                continue
            u, v = l["c1"], l["c2"]
            if (u in p1 and v in p2) or (u in p2 and v in p1):
                cons.append((u, v, l["w"]))
        for c in links:
            if c is guide:
                continue
            for act, y in ((c["c1"], c["c2"]), (c["c2"], c["c1"])):
                if act not in p1 or find(y) in (r1, r2):
                    continue
                p3 = members(y, nxt, prv)
                idx = {x: i for i, x in enumerate(p3)}
                for d in links:
                    if d is c or d is guide:
                        continue
                    for x, z in ((d["c1"], d["c2"]), (d["c2"], d["c1"])):
                        if x not in p2 or z not in idx:
                            continue
                        cb = (act, y) if c["c1"] == act else (y, act)  # c: first, second
                        db = (x, z) if d["c1"] == x else (z, x)
                        if cb == (act, y) and db == (z, x) and idx[y] <= idx[z]:
                            cons.append((act, x, min(c["w"], d["w"])))
                        elif cb == (y, act) and db == (x, z) and idx[z] <= idx[y]:
                            cons.append((x, act, min(c["w"], d["w"])))
    shifts = [exact] if not cons else list(range(exact - window, exact + window + 1))

    def pos(cc, s):
        return p1[cc] + s if cc in p1 else p2[cc]

    def score(s):
        return sum(w if pos(f, s) < pos(g, s) else -w for f, g, w in cons)

    for s in sorted(shifts, key=lambda s: (-score(s), abs(s - exact), s)):
        merged = sorted([(p1[c] + s, 1, c) for c in p1] + [(p2[c], 2, c) for c in p2])
        ok = True
        if s != exact:  # a placement moved off the exact distance must fit into a gap (gap >= 1 between neighbours of different paths)
            for (p, sp, u), (q, sq, v) in zip(merged, merged[1:]):
                if sp != sq and q - (p + L[u]) < 1:
                    ok = False
        for i, (pi, si, ci) in enumerate(merged):
            end = pi + L[ci]
            j = i + 1
            while j < len(merged) and merged[j][0] < end:
                pj, sj, cj = merged[j]
                if si != sj and not (ci == a and cj == b):
                    if j != i + 1:
                        ok = False
                    else:
                        ov = end - pj
                        x, y = contigs[ci], contigs[cj]
                        if ov > min(len(x), len(y)):
                            ok = False
                        else:
                            for k in range(ov):
                                u, v = x[len(x) - ov + k].upper(), y[k].upper()
                                if u != v and u != "N" and v != "N":
                                    ok = False
                if not ok:
                    break
                j += 1
            if not ok:
                break
        if not ok:
            continue
        cs = [c for _, _, c in merged]
        for c in cs:
            nxt[c] = prv[c] = None
        for (p, _, u), (q, _, v) in zip(merged, merged[1:]):
            nxt[u] = v
            prv[v] = u
            gap[(u, v)] = q - (p + L[u])
        for c in cs[1:]:
            root[find(c)] = find(cs[0])
        return True
    return False


def case(rng):
    n2, n3 = rng.randint(2, 5), rng.randint(2, 4)
    idx = list(range(n2 + 1 + n3))
    rng.shuffle(idx)
    A, X, Y = idx[0], idx[1:1 + n2], idx[1 + n2:]
    contigs = [None] * len(idx)
    for i in idx:
        contigs[i] = "G" + "".join(rng.choice("ACG") for _ in range(rng.randint(2, 8) if i == A else rng.randint(4, 26))) + "T"
    links = []
    for chain in (X, Y):
        for u, v in zip(chain, chain[1:]):
            links.append({"c1": u, "c2": v, "gap": rng.randint(15, 100) if chain is X else rng.randint(3, 40), "w": 100, "sd": 0})
    j = rng.randrange(n2)
    sd = rng.choice([6, 12, 25, 40])
    links.append({"c1": A, "c2": X[j], "gap": rng.randint(1, 30), "w": 50, "sd": sd})
    for _ in range(rng.randint(1, 5)):
        t = rng.random()
        if t < 0.4:  # direct, Fig. 4 (a)/(b)
            x = rng.choice(X)
            u, v = (A, x) if rng.random() < 0.5 else (x, A)
        elif t < 0.7:  # c: A <-> Y
            y = rng.choice(Y)
            u, v = (A, y) if rng.random() < 0.5 else (y, A)
        else:  # d: X <-> Z
            x, z = rng.choice(X), rng.choice(Y)
            u, v = (x, z) if rng.random() < 0.5 else (z, x)
        links.append({"c1": u, "c2": v, "gap": rng.randint(1, 30), "w": rng.randint(1, 9), "sd": 0})
    return contigs, links


if __name__ == "__main__":
    n, seed = int(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    made = diff = 0
    while made < n:
        contigs, links = case(rng)
        with_c = solve(contigs, links, True)
        without = solve(contigs, links, False)
        if with_c is None or without is None:
            continue
        made += 1
        diff += with_c != without
        print(json.dumps({"contigs": contigs, "links": links, "expected": with_c, "baseline": without}))
    print(f"constraints change the result in {diff}/{n}", file=sys.stderr)
