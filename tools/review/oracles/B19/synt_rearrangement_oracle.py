#!/usr/bin/env python3
"""Oracle for CHROM-SYNT-001 DetectRearrangements.

Independent implementation of the documented model (SyRI, Goel et al. 2019, applied to blocks). The syntenic path and the
inversions are found by exhaustive enumeration, not by dynamic programming. SyRI itself was not run: this checks the C# code
against the model as read from the SyRI source, not against SyRI output.

  synt_rearrangement_oracle.py write PREFIX SEED   write random blocks to PREFIX.blocks and expected events to PREFIX.events
  synt_rearrangement_oracle.py show FILE           print the events for a block file
  synt_rearrangement_oracle.py locked              print the values locked in the unit tests
Block line: chr1 start1 end1 chr2 start2 end2 strand identity
"""
import random, sys
from collections import namedtuple
from itertools import combinations

B = namedtuple('B', 'c1 s1 e1 c2 s2 e2 strand identity')
P = namedtuple('P', 's1 e1 s2 e2 inv iden src')      # block in pair orientation


def score(p):
    return (p.e1 - p.s1 + 1 + p.e2 - p.s2 + 1) * p.iden


def after(a, b, inv=False):
    d2 = (a.s2 - b.s2, a.e2 - b.e2) if inv else (b.s2 - a.s2, b.e2 - a.e2)
    return min(b.s1 - a.s1, b.e1 - a.e1, *d2) > 50


def subsets(items):
    for n in range(1, len(items) + 1):
        yield from combinations(items, n)


def chain_ok(c, inv=False):
    return all(after(a, b, inv) for a, b in zip(c, c[1:]))


def revenue(chain):
    """Sum over both genomes of the identity-weighted length, every shared part once with the higher identity."""
    total = sum(map(score, chain))
    for a, b in zip(chain, chain[1:]):
        total -= (max(0, a.e1 - b.s1) + max(0, b.e2 - a.s2)) * min(a.iden, b.iden)
    return total


def inversions(inv, syn):
    best = {}
    for c in subsets(inv):
        if chain_ok(c, True):
            key = (c[0], c[-1])
            if key not in best or sum(map(score, c)) > sum(map(score, best[key])):
                best[key] = c
    cand = []
    for (first, last), c in best.items():
        left = min(max([k for k, s in enumerate(syn) if after(s, b)], default=-1) for b in (first, last))
        right = max(min([k for k, s in enumerate(syn) if after(b, s)], default=len(syn)) for b in (first, last))
        cost = sum(score(s) for s in syn[left + 1:right])
        room = (syn[right].s1 if right < len(syn) else last.e1) - (syn[left].e1 if left >= 0 else 0)
        gain = revenue(c)
        if gain > 1.1 * cost and (room > 1000 or room >= .5 * (last.e1 - first.s1)):
            cand.append((c, gain - cost, left, right))

    def follows(a, b):
        return b[0][0].s1 > a[0][-1].e1 - 50 and b[0][-1].s2 > a[0][0].e2 - 50

    top = (0, [])

    def extend(total, chosen):
        nonlocal top
        if total > top[0]:
            top = (total, chosen)
        for c in cand:
            if not chosen or (c[0][0].s1 >= chosen[-1][0][0].s1 and c is not chosen[-1] and follows(chosen[-1], c)):
                extend(total + c[1], chosen + [c])
    extend(0, [])
    return top[1]


def free(lo, hi, regions):
    unique, pos = 0, lo
    for s, e in sorted(r for r in regions if r[0] < hi and r[1] > lo):
        if s - pos < 50 and hi - e < 50:
            pos = hi
            break
        unique += max(0, s - pos)
        pos = max(pos, min(e, hi))
    unique += hi - pos
    return unique > 1000 or unique > .5 * (hi - lo)


def taken(lo, hi, regions):
    return any(e >= lo and s <= hi and ((s - 50 < lo and e + 50 > hi) or min(e, hi) - max(s, lo) > .8 * (hi - lo))
               for s, e in regions)


def covered(blocks):
    points, last = 0, None
    for s, e in sorted((b.s1, b.e1) for b in blocks):
        if last is None or s > last:
            points, last = points + e - s, e
        elif e > last:
            points, last = points + e - last, e
    return points


def detect(blocks):
    blocks = sorted(blocks, key=lambda b: (b.c1, b.s1, b.e1, b.c2, b.s2, b.e2, b.strand, b.identity))
    pairs = {}
    for b in blocks:
        pairs.setdefault((b.c1, b.c2), []).append(b)
    if {b.c1 for b in blocks} == {b.c2 for b in blocks}:
        homologous = {(c, c) for c in {b.c1 for b in blocks}}
    else:
        homologous = set()
        for a, b in sorted(pairs, key=lambda k: (-covered(pairs[k]), k)):
            if all(a != x and b != y for x, y in homologous):
                homologous.add((a, b))

    events, used, chains, moved = [], ({}, {}), [], []

    def use(b1, b2):
        used[0].setdefault(b1[0], []).append(b1[1:])
        used[1].setdefault(b2[0], []).append(b2[1:])

    def out_of_place(rest):
        static = [{c: list(v) for c, v in u.items()} for u in used]
        chosen = ({}, {})
        for b in sorted(rest, key=lambda b: -(b.e1 - b.s1 + b.e2 - b.s2)):
            regions = ((b.c1, b.s1, b.e1), (b.c2, b.s2, b.e2))
            ok = [free(s, e, static[g].get(c, [])) and not taken(s, e, chosen[g].get(c, [])) for g, (c, s, e) in enumerate(regions)]
            if any(ok):
                for g, (c, s, e) in enumerate(regions):
                    chosen[g].setdefault(c, []).append((s, e))
                use(*regions)
                moved.append((regions, None))
                events.append(('Translocation' if all(ok) else 'Duplication', b.c1, b.s1, b.c2, b.s2, b.e1 - b.s1))

    for key, group in pairs.items():
        if key not in homologous:
            continue
        if any(b.strand == '+' for b in group):
            ps = [P(b.s1, b.e1, b.s2, b.e2, b.strand == '-', b.identity, b) for b in group]
        else:
            m = max(b.e2 for b in group)
            ps = [P(b.s1, b.e1, m - b.e2, m - b.s2, False, b.identity, b) for b in group]
        paths = [c for c in subsets([p for p in ps if not p.inv]) if chain_ok(c)]
        syn = list(max(paths, key=lambda c: sum(map(score, c))))
        found = inversions([p for p in ps if p.inv], syn)
        placed = [s for k, s in enumerate(syn) if not any(l < k < r for _, _, l, r in found)]
        chains.append(placed)
        for p in placed:
            use((p.src.c1, p.src.s1, p.src.e1), (p.src.c2, p.src.s2, p.src.e2))
        for c, _, _, _ in found:
            r1 = (key[0], c[0].s1, c[-1].e1)
            r2 = (key[1], min(p.src.s2 for p in c), max(p.src.e2 for p in c))
            use(r1, r2)
            moved.append(((r1, r2), c))
            chains.append(c)
            events.append(('Inversion', key[0], r1[1], None, r1[2], r1[2] - r1[1]))
        done = placed + [p for c in found for p in c[0]]
        out_of_place([p.src for p in ps if p not in done])
    out_of_place([b for k, g in pairs.items() if k not in homologous for b in g])

    for chain in chains:
        for a, b in zip(chain, chain[1:]):
            between = False
            for regions, owner in moved:
                if owner is chain:
                    continue
                for (c, s, e), (x, y) in zip(regions, (((a.src.c1, a.src.s1, a.src.e1), (b.src.c1, b.src.s1, b.src.e1)),
                                                       ((a.src.c2, a.src.s2, a.src.e2), (b.src.c2, b.src.s2, b.src.e2)))):
                    between |= c == x[0] and s < max(x[1], y[1]) and e > min(x[2], y[2])
            if between:
                continue
            g1 = b.s1 - a.e1
            g2 = a.s2 - b.e2 if b.inv else b.s2 - a.e2
            o1, o2 = g1 < -4, g2 < -4
            if o1 and o2:
                if abs(g1 - g2) < .1 * max(-g1, -g2):
                    continue
                o1, o2 = g1 < g2, g1 >= g2
            if o1:
                events.append(('Duplication', a.src.c1, b.s1, b.src.c2, b.src.s2, -g1))
            elif o2:
                x = a.e1 - round(-g2 / (a.e2 - a.s2) * (a.e1 - a.s1))
                y = b.s1 + round(-g2 / (b.e2 - b.s2) * (b.e1 - b.s1))
                events.append(('Deletion', a.src.c1, x, None, y, -g2))
            else:
                g1, g2 = max(0, g1), max(0, g2)
                if g1 > 2 * g2:
                    events.append(('Deletion', a.src.c1, a.e1, None, b.s1, g1 - g2))
                elif g2 > 2 * g1:
                    events.append(('Insertion', a.src.c1, a.e1, b.src.c2, min(a.src.e2, b.src.e2), g2 - g1))
    return sorted(' '.join(map(str, e)) for e in events)


def random_blocks(seed):
    rnd = random.Random(seed)
    names2 = rnd.choice([('1', '2'), ('A', 'B')])
    blocks = []
    if seed % 3 == 0:                                   # unrelated intervals
        for _ in range(rnd.randint(1, 11)):
            s1, s2 = rnd.randint(0, 60000), rnd.randint(0, 60000)
            n1 = rnd.choice([80, 900, 5000, 20000])
            blocks.append((rnd.choice('12'), s1, s1 + rnd.randint(60, 60 + n1), rnd.choice(names2), s2, s2 + rnd.randint(60, 60 + n1),
                           rnd.choice('+-'), rnd.choice([1.0, .97, .9, .8])))
    else:                                               # genome 1 cut into segments, genome 2 rearranged
        genome2 = {c: [] for c in names2}
        for c, d in zip('12', names2):
            pos = rnd.randint(0, 3000)
            for _ in range(rnd.randint(1, 6)):
                n = rnd.randint(300, 20000)
                genome2[d].append((c, pos, pos + n, '+'))
                pos += n + rnd.choice([rnd.randint(1, 4000), rnd.randint(1, 4000), -min(n // 3, 900)])
        flip = {'+': '-', '-': '+'}
        for _ in range(rnd.randint(0, 3)):
            g, h = genome2[rnd.choice(names2)], genome2[rnd.choice(names2)]
            if not g:
                continue
            i, op = rnd.randrange(len(g)), rnd.randrange(3)
            j = min(len(g), i + rnd.randint(1, 3))
            if op == 0:
                g[i:j] = [(c, s, e, flip[d]) for c, s, e, d in reversed(g[i:j])]
            elif op == 1:
                h.insert(rnd.randint(0, len(h)), g.pop(i))
            else:
                h.insert(rnd.randint(0, len(h)), g[i])
        for d, segments in genome2.items():
            pos = rnd.randint(0, 3000)
            for c, s, e, strand in segments:
                blocks.append((c, s, e, d, pos, pos + e - s, strand, rnd.choice([1.0, .98, .95])))
                pos += e - s + rnd.choice([rnd.randint(1, 4000), rnd.randint(1, 4000), -min((e - s) // 3, 700)])
    return [B(*b) for b in blocks]


def read(path):
    return [B(f[0], int(f[1]), int(f[2]), f[3], int(f[4]), int(f[5]), f[6], float(f[7])) for f in map(str.split, open(path))]


if __name__ == '__main__':
    if sys.argv[1] == 'write':
        blocks = random_blocks(int(sys.argv[3]))
        with open(sys.argv[2] + '.blocks', 'w') as f:
            f.writelines(' '.join(map(str, b)) + '\n' for b in blocks)
        with open(sys.argv[2] + '.events', 'w') as f:
            f.writelines(e + '\n' for e in detect(blocks))
    elif sys.argv[1] == 'show':
        print('\n'.join(detect(read(sys.argv[2]))))
    else:
        for seed in (4, 7, 8, 10, 11, 13):
            print(f'seed {seed}')
            for b in random_blocks(seed):
                print('  block', *b)
            for e in detect(random_blocks(seed)):
                print('  event', e)
