#!/usr/bin/env python3
"""Oracle for CHROM-SYNT-001 DetectRearrangements.

Independent implementation of the documented model (SyRI, Goel et al. 2019, applied to blocks). The syntenic path and the
inversions, the merged translocations and duplications and the choice between them are found by exhaustive enumeration, not by
dynamic programming. SyRI itself was not run: this checks the C# code against the model as read from the SyRI source (MIT). For
the comparison with published SyRI output see synt_syri_published.py.

  synt_rearrangement_oracle.py write PREFIX SEED [copies] [syri]
                                                   write random blocks to PREFIX.blocks and expected events to PREFIX.events;
                                                   copies: competing moved segments; syri: infinite ratio, diverged regions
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
    unique = unused(lo, hi, regions)
    return unique > 1000 or unique > .5 * (hi - lo)


def unused(lo, hi, regions):
    unique, pos = 0, lo
    for s, e in sorted(r for r in regions if r[0] < hi and r[1] > lo):
        if s - pos < 50 and hi - e < 50:
            pos = hi
            break
        unique += max(0, s - pos)
        pos = max(pos, min(e, hi))
    return unique + hi - pos


def taken(lo, hi, regions):
    return any(e >= lo and s <= hi and ((s - 50 < lo and e + 50 > hi) or min(e, hi) - max(s, lo) > .8 * (hi - lo))
               for s, e in regions)


def index_between(block, placed):
    """number of blocks in place before the block and the first one after it"""
    left = max([k for k, p in enumerate(placed) if after(p, block)], default=-1)
    return left, min([k for k, p in enumerate(placed) if after(block, p)], default=len(placed))


def merge(blocks, placed, static, limit):
    """Chains of out-of-place blocks (same chromosomes and orientation) that are worth an event."""
    inv = blocks[0].inv
    side = [index_between(b, placed) for b in blocks] if placed is not None else None

    def linked(i, j):
        a, b = blocks[i], blocks[j]
        g1, g2 = b.s1 - a.e1, a.s2 - b.e2 if inv else b.s2 - a.e2
        if not after(a, b, inv) or g1 >= limit or g2 >= limit:
            return False
        if side is None:
            return True
        (la, ra), (lb, rb) = side[i], side[j]
        return ra - 1 >= lb + 1 and ra <= rb or la >= lb and la + 1 <= rb - 1

    best = {}
    for c in subsets(range(len(blocks))):
        if all(linked(i, j) for i, j in zip(c, c[1:])):
            total = sum(score(blocks[i]) for i in c)
            if (c[0], c[-1]) not in best or total > best[c[0], c[-1]][0]:
                best[c[0], c[-1]] = total, [blocks[i] for i in c]
    for total, c in best.values():
        size = [sum(b.e1 - b.s1 + 1 for b in c), sum(b.e2 - b.s2 + 1 for b in c)]
        gaps = [sum(max(0, b.s1 - a.e1) for a, b in zip(c, c[1:])),
                sum(max(0, a.s2 - b.e2 if inv else b.s2 - a.e2) for a, b in zip(c, c[1:]))]
        own = [sum(unused(b.src.s1, b.src.e1, static[0].get(b.src.c1, [])) for b in c),
               sum(unused(b.src.s2, b.src.e2, static[1].get(b.src.c2, [])) for b in c)]
        if all(s > g for s, g in zip(size, gaps)) and any(o > 1000 or o > .5 * s for o, s in zip(own, size)):
            yield c


def overlap_groups(regions):
    """group number of each region (chromosome, start, end)"""
    group, number, last = {}, -1, None
    for i in sorted(range(len(regions)), key=lambda i: regions[i]):
        c, s, e = regions[i]
        joined = last and last[0] == c and s <= last[2] and (
            e < last[2] + 50 or e - last[2] < .5 * (last[2] - s) or s - last[1] < .5 * (last[2] - s))
        if joined:
            last = c, last[1], max(e, last[2])
        else:
            number, last = number + 1, (c, s, e)
        group[i] = number
    return [group[i] for i in range(len(regions))]


def union(regions):
    points = set()
    for c, s, e in regions:
        points |= {(c, x) for x in range(s, e)}
    return len(points)


def choose(cands, static):
    """cands: [(region 1, region 2)] sorted. Returns [(index, is translocation)]"""
    fr = [[free(s, e, static[g].get(c, [])) for g, (c, s, e) in enumerate(r)] for r in cands]
    groups = [overlap_groups([r[g] for r in cands]) for g in (0, 1)]
    alone = [[groups[g].count(groups[g][i]) == 1 for g in (0, 1)] for i in range(len(cands))]
    certain = [any(f and a for f, a in zip(fr[i], alone[i])) for i in range(len(cands))]
    size = [sum(e - s for f, (c, s, e) in zip(fr[i], cands[i]) if f) for i in range(len(cands))]

    def covers(j, i, g):
        (cj, sj, ej), (c, s, e) = cands[j][g], cands[i][g]
        return c == cj and taken(s, e, [(sj, ej)])

    clusters = []
    for i in range(len(cands)):
        joined = [c for c in clusters if any(groups[g][i] == groups[g][k] for k in c for g in (0, 1))]
        clusters = [c for c in clusters if c not in joined] + [sorted(sum(joined, [i]))]

    result = []
    for cluster in clusters:
        cluster = [i for i in cluster if any(fr[i])]
        if not cluster:
            continue
        fixed, rest = [i for i in cluster if certain[i]], [i for i in cluster if not certain[i]]
        best = None
        for bits in range(2 ** len(rest)):
            chosen = fixed + [i for k, i in enumerate(rest) if bits >> k & 1]
            if not chosen or not all(certain[i] or any(fr[i][g] and not any(covers(j, i, g) for j in chosen if j != i)
                                                       for g in (0, 1)) for i in chosen):
                continue
            total = sum(union([cands[i][g] for i in chosen if fr[i][g]]) for g in (0, 1))
            if best is None or total - best[0] > 1000 or total > best[0] and len(chosen) <= len(best[1]) \
                    or best[0] - total < 1000 and len(chosen) < len(best[1]):
                best = total, chosen
        for i in best[1]:
            others = [j for j in best[1] if j != i]
            if not all(fr[i]):
                moved = False
            elif not certain[i]:
                moved = not any(covers(j, i, g) for j in others for g in (0, 1))
            else:
                g = 0 if not alone[i][0] else 1
                moved = all(alone[i]) or not any(groups[g][j] == groups[g][i] and size[j] >= size[i] for j in others)
            result.append((i, moved))
    return result


def covered(blocks):
    points, last = 0, None
    for s, e in sorted((b.s1, b.e1) for b in blocks):
        if last is None or s > last:
            points, last = points + e - s, e
        elif e > last:
            points, last = points + e - last, e
    return points


def detect(blocks, ratio=2, diverged=False, limit=500000):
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

    def out_of_place(rest, placed):
        static = [{c: list(v) for c, v in u.items()} for u in used]
        same = {}
        for p in rest:
            same.setdefault((p.src.c1, p.src.c2, p.inv), []).append(p)
        merged = [c for g in same.values() for c in merge(g, placed, static, limit)]
        cands = sorted((((c[0].src.c1, c[0].src.s1, c[-1].src.e1),
                         (c[0].src.c2, min(p.src.s2 for p in c), max(p.src.e2 for p in c))), k) for k, c in enumerate(merged))
        for i, is_moved in choose([c[0] for c in cands], static):
            regions, chain = cands[i][0], merged[cands[i][1]]
            use(*regions)
            moved.append((regions, not is_moved))
            if is_moved:
                chains.append((chain, False))
            (c1, s1, e1), (c2, s2, _) = regions
            events.append(('Translocation' if is_moved else 'Duplication', c1, s1, c2, s2, e1 - s1))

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
        chains.append((placed, True))
        occupied = [p._replace(src=None) for p in placed]
        for p in placed:
            use((p.src.c1, p.src.s1, p.src.e1), (p.src.c2, p.src.s2, p.src.e2))
        for c, _, _, _ in found:
            r1 = (key[0], c[0].s1, c[-1].e1)
            r2 = (key[1], min(p.src.s2 for p in c), max(p.src.e2 for p in c))
            use(r1, r2)
            moved.append(((r1, r2), False))
            chains.append((c, False))
            occupied.append(P(r1[1], r1[2], r2[1], r2[2], True, 1, None))
            events.append(('Inversion', key[0], r1[1], None, r1[2], r1[2] - r1[1]))
        done = placed + [p for c in found for p in c[0]]
        out_of_place([p for p in ps if p not in done], sorted(occupied, key=lambda p: (p.s1, p.e1, p.s2, p.e2)))
    out_of_place([P(b.s1, b.e1, b.s2, b.e2, b.strand == '-', b.identity, b)
                  for k, g in pairs.items() if k not in homologous for b in g], None)

    for chain, syntenic in chains:
        for a, b in zip(chain, chain[1:]):
            between = False
            for regions, is_copy in moved if syntenic else ():
                for (c, s, e), x, y in zip(regions, ((a.src.c1, a.src.s1, a.src.e1), (a.src.c2, a.src.s2, a.src.e2)),
                                           ((b.src.c1, b.src.s1, b.src.e1), (b.src.c2, b.src.s2, b.src.e2))):
                    x, y = sorted((x, y), key=lambda r: r[1])
                    if c == x[0] and x[1:] <= (s, e) < y[1:]:
                        between |= not is_copy or min(e, y[1]) - x[2] >= 50 and y[1] - max(s, x[2]) >= 50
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
                events.append(('Duplication', a.src.c1, b.s1, b.src.c2, b.src.s2, 1 - g1))
            elif o2:
                x = a.e1 - round((1 - g2) / (a.e2 - a.s2) * (a.e1 - a.s1))
                y = b.s1 + round((1 - g2) / (b.e2 - b.s2) * (b.e1 - b.s1))
                events.append(('Deletion', a.src.c1, x, None, y, 1 - g2))
            else:
                g1, g2 = max(0, g1 - 1), max(0, g2 - 1)      # bases between the blocks
                if g1 and (not g2 or g1 > ratio * g2):
                    events.append(('Deletion', a.src.c1, a.e1, None, b.s1, g1 - g2))
                elif g2 and (not g1 or g2 > ratio * g1):
                    events.append(('Insertion', a.src.c1, a.e1, b.src.c2, min(a.src.e2, b.src.e2), g2 - g1))
                elif g1 and g2 and diverged:
                    events.append(('DivergedRegion', a.src.c1, a.e1, b.src.c2, min(a.src.e2, b.src.e2), g1))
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


def random_copies(seed):
    """A collinear genome with moved and copied segments, each in pieces with small gaps, that compete for the same places."""
    rnd = random.Random(seed)
    blocks, pos1, pos2 = [], 0, 0
    for _ in range(3):
        n = rnd.randint(3000, 20000)
        blocks.append(('1', pos1, pos1 + n, '1', pos2, pos2 + n, '+', 1.0))
        pos1, pos2 = pos1 + n + rnd.randint(1, 9000), pos2 + n + rnd.randint(1, 9000)
    sites = [(rnd.choice('12'), rnd.randint(0, 70000), rnd.choice('12'), rnd.randint(0, 70000)) for _ in range(3)]
    for _ in range(rnd.randint(1, 4)):
        c1, a, c2, b = rnd.choice(sites)
        if rnd.random() < .5:
            c2, b = rnd.choice('12'), rnd.randint(0, 70000)
        strand, pieces = rnd.choice('+-'), []
        for _ in range(rnd.randint(1, 3)):
            n = rnd.choice([rnd.randint(200, 1500), rnd.randint(1000, 8000)])
            pieces.append((a, a + n, b, b + n))
            a, b = a + n + rnd.randint(-100, 1500), b + n + rnd.randint(-100, 1500)
        top = max(p[3] for p in pieces) + pieces[0][2]
        for s1, e1, s2, e2 in pieces:
            if strand == '-':
                s2, e2 = top - e2, top - s2
            blocks.append((c1, max(0, s1), e1, c2, s2, e2, strand, rnd.choice([1.0, .95])))
    return [B(*b) for b in blocks]


def read(path):
    return [B(f[0], int(f[1]), int(f[2]), f[3], int(f[4]), int(f[5]), f[6], float(f[7])) for f in map(str.split, open(path))]


if __name__ == '__main__':
    if sys.argv[1] == 'write':
        blocks = (random_copies if 'copies' in sys.argv else random_blocks)(int(sys.argv[3]))
        with open(sys.argv[2] + '.blocks', 'w') as f:
            f.writelines(' '.join(map(str, b)) + '\n' for b in blocks)
        with open(sys.argv[2] + '.events', 'w') as f:
            f.writelines(e + '\n' for e in (detect(blocks, float('inf'), True) if 'syri' in sys.argv else detect(blocks)))
    elif sys.argv[1] == 'show':
        print('\n'.join(detect(read(sys.argv[2]))))
    else:
        for seed in (4, 7, 8, 10, 11, 13):
            print(f'seed {seed}')
            for b in random_blocks(seed):
                print('  block', *b)
            for e in detect(random_blocks(seed)):
                print('  event', e)
        for seed in (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11):
            print(f'copies {seed}\n  ' + ';'.join(' '.join(map(str, b)) for b in random_copies(seed)))
            print('  ' + ' | '.join(detect(random_copies(seed), float('inf'), True)))
