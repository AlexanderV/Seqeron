#!/usr/bin/env python3
"""Oracle for CHROM-SYNT-001 FindCollinearBlocks / FindSyntenyBlocks.

Line-by-line Python port of the pairwise part of MCScanX (github.com/wyp1125/MCScanX: read_data.cc filter_matches_*,
dagchainer.cc print_chains/dag_main, permutation.cc ln_perm) with the two switches FindSyntenyBlocks adds
(max distance in bp, cutoff by anchor count).

  synt_mcscanx_oracle.py                      print the values locked in the unit tests
  synt_mcscanx_oracle.py check MCScanX [n]    compare the port with a compiled MCScanX on n random inputs
  synt_mcscanx_oracle.py write PREFIX SEED    write a random input as PREFIX.gff / PREFIX.blast
  synt_mcscanx_oracle.py blocks PREFIX MINGENES MAXGAPMB   FindSyntenyBlocks on PREFIX.gff / PREFIX.blast
"""
import math, os, random, re, subprocess, sys, tempfile

INF = float('inf')


def ln_perm(n, r):
    return 0.0 if r > n or r <= 0 else math.lgamma(n + 1) - math.lgamma(n - r + 1)


def log(v):
    return math.log(v) if v > 0 else -INF


def collapse(a, window):
    def run(rows, gene, partner):
        out, prev = [], None
        for r in rows:
            if prev is None or r[gene] != prev[gene] or r[partner] - prev[partner] > window:
                out.append(r)
            prev = r
        return out
    a = run(sorted(a, key=lambda r: (r[0], r[1])), 0, 1)
    return run(sorted(a, key=lambda r: (r[1], r[0])), 1, 0)


def chains(anchors, match=50, size=5, gap=-1, maxgaps=25, evalue=1e-5, window=5, maxdist=None, by_count=False, reuse=False):
    """anchors: (rankX, rankY, startX, endX, startY, endY, id) -> [(ids, strand, score, e)]"""
    score = collapse(anchors, window)
    everything = score
    max_y = max(r[1] for r in score)
    result = []
    for inverted in (False, True):
        if inverted:
            score = everything if reuse else score
            score = [(r[0], max_y - r[1] + 1) + r[2:] for r in score]
        score.sort(key=lambda r: (r[0], r[1]))
        while True:
            n = len(score)
            best, frm, cnt = [match] * n, [-1] * n, [1] * n
            for j in range(1, n):
                for i in range(j - 1, -1, -1):
                    dx, dy = score[j][0] - score[i][0] - 1, score[j][1] - score[i][1] - 1
                    if dx < 0 or dy < 0:
                        continue
                    if dx > maxgaps:
                        break
                    if dy > maxgaps:
                        continue
                    if maxdist is not None:
                        a, b = score[i], score[j]
                        if b[2] - a[3] > maxdist or (a[4] - b[5] if inverted else b[4] - a[5]) > maxdist:
                            continue
                    x = best[i] + match + max(dx, dy) * gap
                    if x > best[j]:
                        best[j], frm[j], cnt[j] = x, i, cnt[i] + 1
            ends = [i for i in range(n) if (cnt[i] >= size if by_count else best[i] >= match * size)]
            ends.sort(key=lambda i: (-best[i], -(score[i][0] + score[i][1])))
            done = True
            for e in ends:
                if frm[e] == -2:
                    continue
                path, j = [], e
                while frm[j] >= 0:
                    path.append(j)
                    j = frm[j]
                path.append(j)
                if frm[j] == -2:
                    done = False
                    break
                path.reverse()
                for j in path:
                    frm[j] = -2
                rows = [score[j] for j in path]
                x1, x2 = rows[0][2], rows[-1][2]
                y1, y2 = sorted((rows[0][4], rows[-1][4]))
                big = sum(x1 <= r[2] <= x2 and y1 <= r[4] <= y2 for r in score)
                s = sum(log(abs(b[2] - a[2])) + log(abs(b[4] - a[4])) for a, b in zip(rows, rows[1:]))
                m = len(rows)
                ln_e = math.log(2) + ln_perm(big, m) + s - (m - 1) * (log(x2 - x1) + log(y2 - y1))
                ev = math.exp(ln_e) if ln_e < 700 else INF
                if evalue == INF or ev < evalue:
                    result.append(([r[6] for r in rows], '-' if inverted else '+', best[e], ev))
            if done:
                break
            score = [r for i, r in enumerate(score) if frm[i] != -2]
    return result


def synteny_blocks(groups, size, maxgap_mb):
    """FindSyntenyBlocks: groups {(chr1, chr2): anchors} -> {(chr1, chr2): [(rows, strand)]}"""
    size = max(size, 2)
    all_chains = []
    for key, anchors in groups.items():
        by_id = {r[6]: r for r in anchors}
        found = [([by_id[i] for i in ids], d, s) for ids, d, s, _ in
                 chains(anchors, size=size, maxgaps=INF, evalue=INF, maxdist=maxgap_mb * 10**6, by_count=True, reuse=True)]

        def near(rows, r):
            k = rows.index(r)
            return min(max(abs(q[0] - r[0]), abs(q[1] - r[1])) for q in rows[max(0, k - 1):k] + rows[k + 1:k + 2])
        for rows, d, s in found:
            keep = []
            for r in rows:
                rival = [f for f in found if f[1] != d and r in f[0]]
                if not rival or (near(rows, r), -s, d == '-') < (near(rival[0][0], r), -rival[0][2], d == '+'):
                    keep.append(r)
            if len(keep) >= size:
                all_chains.append((key, keep, d))
    out = {}
    for key, rows, d in all_chains:
        pieces = [[rows[0]]]
        for a, b in zip(rows, rows[1:]):
            cut = any(sum(min(a[g], b[g]) < q[g] < max(a[g], b[g]) for q in other[1]) >= size
                      for other in all_chains if other[1] is not rows for g in (0, 1) if other[0][g] == key[g])
            if cut:
                pieces.append([])
            pieces[-1].append(b)
        out.setdefault(key, []).extend((p, d) for p in pieces if len(p) >= size)
    return out


def random_case(seed):
    """gff rows (mol, name, start, end) and gene pairs: collinear and inverted segments, noise, tandem copies."""
    rnd = random.Random(seed)
    genes = {}
    for sp in ('at', 'vv'):
        for c in (1, 2):
            pos, rows = 0, []
            for i in range(rnd.randint(40, 160)):
                pos += rnd.choice([0, 300, 1500, 5000, 20000, 200000, 2500000]) + rnd.randint(1, 900)
                rows.append((f'{sp}{c}', f'{sp}{c}g{i:03d}', pos, pos + rnd.randint(100, 4000)))
            genes[f'{sp}{c}'] = rows
    pairs = set()
    for _ in range(rnd.randint(2, 9)):
        a, b = genes[f'at{rnd.randint(1, 2)}'], genes[f'vv{rnd.randint(1, 2)}']
        n = rnd.randint(4, 30)
        i, j, d = rnd.randrange(len(a)), rnd.randrange(len(b)), rnd.choice([1, -1])
        for _ in range(n):
            if i < len(a) and 0 <= j < len(b):
                pairs.add((a[i][1], b[j][1]))
                if rnd.random() < .15 and 0 <= j + 2 * d < len(b):
                    pairs.add((a[i][1], b[j + 2 * d][1]))
            i += rnd.choice([1, 1, 1, 2, 5])
            j += d * rnd.choice([1, 1, 1, 2, 7])
    for _ in range(rnd.randint(0, 60)):
        pairs.add((rnd.choice(genes[f'at{rnd.randint(1, 2)}'])[1], rnd.choice(genes[f'vv{rnd.randint(1, 2)}'])[1]))
    return [r for v in genes.values() for r in v], sorted(pairs)


def write(prefix, gff, pairs):
    with open(prefix + '.gff', 'w') as f:
        f.writelines('\t'.join(map(str, r)) + '\n' for r in gff)
    with open(prefix + '.blast', 'w') as f:
        f.writelines(f'{a}\t{b}\t90\t100\t0\t0\t1\t100\t1\t100\t1e-50\t200\n' for a, b in pairs)


def group(gff, pairs, all_genes=True):
    info = {r[1]: r for r in gff}
    used = {g for p in pairs for g in p}
    rank, count = {}, {}
    for mol, name, start, end in sorted(gff, key=lambda r: (r[0], r[2], r[1])):
        if all_genes or name in used:
            rank[name] = count.get(mol, 0)
            count[mol] = rank[name] + 1
    out = {}
    for a, b in pairs:
        ra, rb = info[a], info[b]
        out.setdefault((ra[0], rb[0]), []).append((rank[a], rank[b], ra[2], ra[3], rb[2], rb[3], (a, b)))
    return dict(sorted(out.items()))


def check(binary, n):
    settings = [dict(), dict(size=3, evalue=1e300), dict(size=4, maxgaps=6, evalue=10.0), dict(match=20, gap=-3, evalue=1e300, window=0)]
    total, tied, other = 0, [], []
    for seed in range(n):
        gff, pairs = random_case(seed)
        o = settings[seed % len(settings)]
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, 'x')
            write(p, gff, pairs)
            flags = {'match': '-k', 'size': '-s', 'gap': '-g', 'maxgaps': '-m', 'evalue': '-e', 'window': '-w'}
            subprocess.run([binary, p, '-a', '-b', '2'] + [t for k, v in o.items() for t in (flags[k], str(v))],
                           check=True, capture_output=True)
            ref = []
            for line in open(p + '.collinearity'):
                m = re.match(r'## Alignment \d+: score=(\S+) e_value=(\S+) N=\d+ (\S+) (\S+)', line)
                if m:
                    ref.append((float(m[1]), m[2], m[3], m[4], []))
                elif ref and line.strip():
                    ref[-1][4].append(tuple(line.rstrip().split('\t')[1:3]))
        own = [(float(s), '%.2g' % e, '&'.join(k), 'plus' if d == '+' else 'minus', ids)
               for k, a in group(gff, pairs).items() if len(a) >= o.get('size', 5) for ids, d, s, e in chains(a, **o)]
        if own != ref:
            # std::sort leaves the order of chains with equal score and equal x + y open.
            if sorted((b[0], b[2], b[3], len(b[4])) for b in own) != sorted((b[0], b[2], b[3], len(b[4])) for b in ref):
                other.append(seed)
            else:
                tied.append(seed)
        total += len(ref)
    print(f'{n} inputs, {total} blocks: {n - len(tied) - len(other)} identical (scores, E-values to 2 digits, orientation, gene '
          f'pairs, order), {len(tied)} with another chain of the same score {tied}, {len(other)} with other scores {other}')


def simple(pairs, step=1000, length=500):
    return [(x, y, x * step, x * step + length, y * step, y * step + length, (x, y)) for x, y in pairs]


def show(name, result):
    print(name)
    for ids, d, s, e in result:
        print(f'  {d} n={len(ids)} score={s} E={e!r} {ids}')


if __name__ == '__main__':
    if len(sys.argv) > 2 and sys.argv[1] == 'check':
        check(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 200)
    elif len(sys.argv) > 3 and sys.argv[1] == 'write':
        write(sys.argv[2], *random_case(int(sys.argv[3])))
    elif len(sys.argv) > 4 and sys.argv[1] == 'blocks':
        gff = [(f[0], f[1], int(f[2]), int(f[3])) for f in (l.rstrip('\n').split('\t') for l in open(sys.argv[2] + '.gff'))]
        pairs = [tuple(l.split('\t')[:2]) for l in open(sys.argv[2] + '.blast')]
        lines = []
        for (c1, c2), found in synteny_blocks(group(gff, pairs, all_genes=False), int(sys.argv[3]), int(sys.argv[4])).items():
            for r, d in found:
                lines.append(f'{c1} {min(q[2] for q in r)} {max(q[3] for q in r)} {c2} {min(q[4] for q in r)} {max(q[5] for q in r)} {d} {len(r)}')
        sys.stdout.writelines(l + '\n' for l in sorted(lines))
    else:
        # Fixture: a forward segment, an inverted one, tandem matches and noise. Ranks double as positions / 1000.
        pairs = [(i, i + 10) for i in range(1, 9)] + [(4, 16), (5, 40), (9, 60)] \
            + [(20 + i, 50 - 2 * i) for i in range(9)] + [(33, 3), (35, 5)]
        show('default', chains(simple(pairs)))
        show('size 3, no E-value', chains(simple(pairs), size=3, evalue=INF))
        for name, ranks in [('outlier', [1, 2, 5, 3, 4]), ('inversion', [1, 2, 3, 9, 8, 7, 10, 11, 12]),
                            ('moved segment', [0, 1, 2, 9, 10, 11, 3, 4, 5, 6])]:
            found = synteny_blocks({('a', 'b'): simple(list(enumerate(ranks)))}, 3, 10)
            print(name, ranks, [(d, [q[6] for q in r]) for r, d in found[('a', 'b')]])
        show('five evenly spaced', chains(simple([(i, i) for i in range(5)]), evalue=INF))
        show('seven evenly spaced', chains(simple([(i, i) for i in range(7)]), evalue=INF))
