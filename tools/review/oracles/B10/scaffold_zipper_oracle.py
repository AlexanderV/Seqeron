"""Independent oracle for ASSEMBLY-SCAFFOLD-001 R1-WP15 (A5-1, A5-3).

Huson, Reinert & Myers 2002 (J ACM 49:603; publications.mpi-cbg.de/Huson_2002_6349.pdf):
  Alg. 5.1 greedy path merging + happy/unhappy gain test H(P)-(H(P1)+H(P2)) >= U(P)-(U(P1)+U(P2)) (§5),
  Alg. 5.2 merging two selected paths ("zipper"), happy edge (§3: correct orientation and
  |phi(w)-phi(v)-m(e)| <= 3 sigma(e)), transitive reduction (§2.3: |l(e)-l(P)| <= C max{sigma(e), sigma(P)}).
Representation here (deliberately different from the C# port, which keeps end-node partner arrays):
a selected path is a list of [contig, orient, start] with absolute start coordinates in one frame.
A link is (c1, c2, gap, rev1, rev2, weight, sigma); sigma == 0 => end-to-end joins only (no zipper, no H/U).
"""
import json, math, random, sys
from scaffold_oracle import rc, UNKNOWN

TOL = 3.0

def agree(x, y):
    return all(a.upper() == b.upper() or a.upper() == 'N' or b.upper() == 'N' for a, b in zip(x, y))

def flip(path, L):
    ext = max(s + L[c] for c, o, s in path)
    return [[c, not o, ext - (s + L[c])] for c, o, s in reversed(path)]   # o: True = reversed

def oriented(contigs, e):
    return rc(contigs[e[0]]) if e[1] else contigs[e[0]]

def hu(path, sig, L):
    pos = {c: (o, s) for c, o, s in path}
    h = u = 0
    for (c1, c2, g, r1, r2, w, sd) in sig:
        if c1 not in pos or c2 not in pos: continue
        (o1, s1), (o2, s2) = pos[c1], pos[c2]
        if o1 == r1 and o2 == r2: d = s2 - (s1 + L[c1])
        elif o1 != r1 and o2 != r2: d = s1 - (s2 + L[c2])
        else: u += w; continue
        if abs(d - g) <= TOL * sd: h += w
        else: u += w
    return h, u

def zipper(p1, p2, lk, contigs, sig, L):
    c1, c2, g, r1, r2, w, sd = lk
    if g < 0 and -g > min(L[c1], L[c2]): return None   # overlap longer than a contig cannot be laid out
    if next(o for c, o, s in p1 if c == c1) != r1: p1 = flip(p1, L)
    if next(o for c, o, s in p2 if c == c2) != r2: p2 = flip(p2, L)
    a_end = next(s for c, o, s in p1 if c == c1) + L[c1]
    b_start = next(s for c, o, s in p2 if c == c2)
    shift = b_start - g - a_end
    ent = [(s + shift, 1, i, [c, o, s + shift]) for i, (c, o, s) in enumerate(p1)] + \
          [(s, 2, i, [c, o, s]) for i, (c, o, s) in enumerate(p2)]
    ent.sort(key=lambda t: (t[0], t[1]))
    if [t[3][0] for t in ent if t[1] == 1] != [e[0] for e in p1]: return None
    if [t[3][0] for t in ent if t[1] == 2] != [e[0] for e in p2]: return None
    for i in range(len(ent)):
        ei = ent[i][3]; endi = ei[2] + L[ei[0]]
        j = i + 1
        while j < len(ent) and ent[j][3][2] < endi:
            ej = ent[j][3]
            if ent[i][1] != ent[j][1] and not (ei[0] == c1 and ej[0] == c2):
                if j != i + 1: return None
                ov = endi - ej[2]
                x, y = oriented(contigs, ei), oriented(contigs, ej)
                if ov > min(len(x), len(y)): return None
                if not agree(x[len(x) - ov:], y[:ov]): return None
            j += 1
    merged = [t[3] for t in ent]
    h1, u1 = hu(p1, sig, L); h2, u2 = hu(p2, sig, L); hm, um = hu(merged, sig, L)
    if hm - (h1 + h2) < um - (u1 + u2): return None
    return merged

def end_to_end(p1, p2, lk, L):
    """sigma = 0: Alg. 5.1 restricted to joining free ends (a last in P1 as o1, b first in P2 as o2)."""
    c1, c2, g, r1, r2, w, sd = lk
    if next(o for c, o, s in p1 if c == c1) != r1: p1 = flip(p1, L)
    if next(o for c, o, s in p2 if c == c2) != r2: p2 = flip(p2, L)
    if p1[-1][0] != c1 or p2[0][0] != c2: return None
    shift = p1[-1][2] + L[c1] + g - p2[0][2]
    return [list(e) for e in p1] + [[c, o, s + shift] for c, o, s in p2]

def to_chain(path, L):
    """[(c, reversed, gap_before)] in path order."""
    out = []
    for i, (c, o, s) in enumerate(path):
        out.append((c, o, None if i == 0 else s - (path[i - 1][2] + L[path[i - 1][0]])))
    return out

def spell(chain, contigs, gap='N', unknown=UNKNOWN):
    s = ''; since = 0
    for (c, o, g) in chain:
        seq = rc(contigs[c]) if o else contigs[c]
        if g is None: s = seq; since = len(seq); continue
        if g > 0: s += gap * g + seq; since = len(seq); continue
        ov = -g
        if g < 0 and ov <= since and ov <= len(seq) and agree(s[len(s) - ov:], seq[:ov]):
            tail = s[len(s) - ov:]
            merged = ''.join(y if x.upper() == 'N' else x for x, y in zip(tail, seq[:ov]))
            s = s[:len(s) - ov] + merged + seq[ov:]; since = since - ov + len(seq)
        else:
            s += gap * unknown + seq; since = len(seq)
    return s

def reverse_chain(chain):
    gaps = [g for _, _, g in chain]
    return [(c, not o, None if k == len(chain) - 1 else gaps[k + 1]) for k, (c, o, _) in enumerate(chain)][::-1]

def scaffold(contigs, links, gap='N', unknown=UNKNOWN, reduce=False):
    n = len(contigs); L = [len(c) for c in contigs]
    links = [tuple(l) + (False, False, 1, 0)[len(l) - 3:] for l in links]
    if reduce: links = transitive_reduce(L, links)
    sig = [l for l in links if l[6] > 0]
    paths = {c: [[c, False, 0]] for c in range(n)}      # path id -> list ; id = lowest member at creation
    owner = {c: c for c in range(n)}
    order = sorted(range(len(links)), key=lambda i: -links[i][5])
    for i in order:
        lk = links[i]; c1, c2 = lk[0], lk[1]
        i1, i2 = owner[c1], owner[c2]
        if i1 == i2: continue
        p1, p2 = paths[i1], paths[i2]
        m = zipper(p1, p2, lk, contigs, sig, L) if lk[6] > 0 else end_to_end(p1, p2, lk, L)
        if m is None: continue
        del paths[i1]; paths[i2] = m
        for e in m: owner[e[0]] = i2
    out = []
    for p in paths.values():
        members = [e[0] for e in p]; lo = min(members)
        fwd_chain = to_chain(p, L)
        cands = [fwd_chain, reverse_chain(fwd_chain)]
        # terminals: path read from either end (the C# picks the reading with more forward contigs, tie: lowest forward)
        def key(ch):
            f = sum(1 for _, o, _ in ch if not o)
            lo_f = any(c == lo and not o for c, o, _ in ch)
            return (-f, 0 if lo_f else 1)
        best = min(cands, key=key)
        out.append((lo, spell(best, contigs, gap, unknown)))
    return [s for _, s in sorted(out)]

def transitive_reduce(L, links, C=TOL, maxk=5):
    ends = [(2 * l[0] + (0 if l[3] else 1), 2 * l[1] + (1 if l[4] else 0)) for l in links]
    weight = [l[5] for l in links]
    alive = [True] * len(links)
    def paths_from(e, node, target, seen, used, length, var, trail):
        for m in range(len(links)):
            if not alive[m] or m == e or node not in ends[m]: continue
            other = ends[m][1] if ends[m][0] == node else ends[m][0]
            if other == node or other in seen: continue
            ln = length + links[m][2]; vr = var + links[m][6] ** 2
            if other == target:
                if used + 1 >= 2: yield trail + [m], ln, vr
            elif used + 1 < maxk:
                far = other ^ 1
                if far in seen or far == target: continue
                yield from paths_from(e, far, target, seen | {other, far}, used + 1, ln + L[other // 2], vr, trail + [m])
    for e in sorted(range(len(links)), key=lambda i: (-links[i][2], i)):
        v, w = ends[e]
        for trail, ln, vr in paths_from(e, v, w, {v}, 0, 0.0, 0.0, []):
            if abs(links[e][2] - ln) <= C * max(links[e][6], math.sqrt(vr)):
                alive[e] = False
                for m in trail: weight[m] += weight[e]
                break
    return [l[:5] + (weight[i], l[6]) for i, l in enumerate(links) if alive[i]]

def reduced_links(L, links):
    links = [tuple(l) + (False, False, 1, 0)[len(l) - 3:] for l in links]
    return transitive_reduce(L, links)

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'gen':
        seed, count, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
        rnd = random.Random(seed); cases = []; exp = []
        for k in range(count):
            glen = rnd.randint(30, 120)
            genome = ''.join(rnd.choice('ACGT') for _ in range(glen))
            cuts = sorted(rnd.sample(range(1, glen), rnd.randint(1, 6)))
            bounds = [0] + cuts + [glen]; pieces = []
            for a, b in zip(bounds, bounds[1:]):
                ov = rnd.choice([0, 0, 0, 2, 4])
                pieces.append((max(0, a - ov), b))
            contigs = []; truth = []
            for a, b in pieces:
                s = genome[a:b]
                if rnd.random() < 0.5: s = rc(s); truth.append((a, b, True))
                else: truth.append((a, b, False))
                contigs.append(s)
            m = len(contigs); links = []
            for _ in range(rnd.randint(1, 3 * m)):
                i, j = rnd.sample(range(m), 2)
                if rnd.random() < 0.7:   # true-geometry link with noise
                    if truth[i][0] > truth[j][0]: i, j = j, i
                    # contig i then j on the genome; orientations as stored
                    d = truth[j][0] - truth[i][1] + rnd.randint(-3, 3)
                    r1, r2 = truth[i][2], truth[j][2]
                else:
                    d = rnd.randint(-6, 12); r1 = rnd.random() < .5; r2 = rnd.random() < .5
                if rnd.random() < 0.04: d = rnd.choice([-2147483648, -40, 400, 3000])
                sd = rnd.choice([0, 0, 0.5, 1, 2, 5])
                links.append([i, j, d, r1, r2, rnd.randint(1, 4), sd])
            cases.append({'contigs': contigs, 'links': links, 'reduce': rnd.random() < 0.4, 'unknown': rnd.choice([1, 100])})
        for c in cases:
            exp.append({'scaffold': scaffold(c['contigs'], c['links'], unknown=c['unknown'], reduce=c['reduce']),
                        'reduced': [list(l) for l in reduced_links([len(x) for x in c['contigs']], c['links'])]})
        json.dump(cases, open(out + '.cases.json', 'w')); json.dump(exp, open(out + '.exp.json', 'w'))
