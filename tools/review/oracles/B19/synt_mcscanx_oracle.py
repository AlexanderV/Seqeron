#!/usr/bin/env python3
"""Oracle for CHROM-SYNT-001 FindCollinearBlocks / FindSyntenyBlocks.

Line-by-line Python port of MCScanX (github.com/wyp1125/MCScanX, BSD-2: read_data.cc filter_matches_*, dagchainer.cc
print_chains/dag_main, permutation.cc ln_perm, msa.cc traverse/add_block) with the two switches FindSyntenyBlocks adds
(max distance in bp, cutoff by anchor count).

MCScanX tests chains of one chromosome for overlapping segments in the inverted pass too, but on mirrored ranks (y = max - y + 1),
so it drops inverted blocks that do not overlap. The port has this as an option; the C# code does not have it.

  synt_mcscanx_oracle.py                      print the values locked in the unit tests
  synt_mcscanx_oracle.py check MCScanX [n]    compare the port with a compiled MCScanX on n random inputs
  synt_mcscanx_oracle.py checkself MCScanX [n]  the same for blocks within one genome (-b 1), their multiple alignment and tandem pairs
  synt_mcscanx_oracle.py write PREFIX SEED    write a random input as PREFIX.gff / PREFIX.blast; writeself: one genome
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


def chains(anchors, match=50, size=5, gap=-1, maxgaps=25, evalue=1e-5, window=5, maxdist=None, by_count=False, reuse=False,
           self_mode=None):
    """anchors: (rankX, rankY, startX, endX, startY, endY, id) -> [(ids, strand, score, e)]
    self_mode: None = two chromosomes; 'own' = one chromosome, overlapping forward chains dropped; 'mcscanx' = also the
    inverted chains that overlap in mirrored ranks"""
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
                if self_mode and not (inverted and self_mode == 'own'):
                    xs, ys = [r[0] for r in rows], [r[1] for r in rows]
                    if min(xs) <= max(ys) and min(ys) <= max(xs):
                        continue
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


def align(genes, blocks):
    """msa.cc: genes [(mol, start, name)], blocks [ids] -> {name: columns}; '|' = inside the block, '' = no block"""
    genes = sorted(genes)
    rank = {g[2]: i for i, g in enumerate(genes)}
    columns = [[] for _ in genes]
    segments = [[(rank[p[side]], p[1 - side]) for p in ids] for ids in blocks for side in (0, 1)]
    for seg in sorted(segments, key=lambda seg: min(seg)[0]):
        first, last, partner = min(seg)[0], max(seg)[0], dict(seg)
        level = next((k for k, c in enumerate(columns[first]) if c == ''), len(columns[first]))
        for i in range(first, len(genes)):
            if genes[i][0] != genes[last][0] or genes[i][1] > genes[last][1]:
                break
            columns[i] += [''] * (level + 1 - len(columns[i]))
            columns[i][level] = partner.get(i, '|')
    return {g[2]: c for g, c in zip(genes, columns)}


def random_genome(seed):
    """One genome with duplicated segments in both orientations, tandem arrays and noise."""
    rnd = random.Random(seed)
    gff = []
    for c in range(1, rnd.randint(1, 3) + 1):
        pos = 0
        for i in range(rnd.randint(40, 200)):
            pos += rnd.randint(300, 5000)
            gff.append((f'at{c}', f'at{c}g{i:03d}', pos, pos + rnd.randint(100, 250)))
    pairs = set()

    def add(i, j):
        if 0 <= i < len(gff) and 0 <= j < len(gff) and i != j:
            pairs.add((gff[min(i, j)][1], gff[max(i, j)][1]))
    for _ in range(rnd.randint(2, 10)):
        i, j, d = rnd.randrange(len(gff)), rnd.randrange(len(gff)), rnd.choice([1, -1])
        for _ in range(rnd.randint(4, 30)):
            add(i, j)
            i, j = i + rnd.choice([1, 1, 1, 2, 5]), j + d * rnd.choice([1, 1, 1, 2, 7])
    for _ in range(rnd.randint(0, 3)):                      # tandem arrays: chains along the diagonal
        i, offset = rnd.randrange(len(gff)), rnd.randint(1, 9)
        for k in range(rnd.randint(4, 25)):
            add(i + k, i + k + offset)
    for _ in range(rnd.randint(0, 60)):
        add(rnd.randrange(len(gff)), rnd.randrange(len(gff)))
    return gff, sorted(pairs)


def read_html(folder):
    out = {}
    for name in os.listdir(folder):
        for m in re.finditer(r"<tr align='center'><td>\d+</td><td bgcolor='#\w+'>([^<]*)</td>(.*)</tr>", open(os.path.join(folder, name)).read()):
            cells = re.findall(r"<td>&nbsp;&nbsp;</td><td(?: bgcolor='#ffff99')?>([^<]*)</td>", m[2])
            out[m[1]] = ['' if c == '&nbsp;' else '|' if c == '|&nbsp;|' else c for c in cells]
    return out


def check_self(binary, n):
    options = dict(size=4, evalue=1e300)
    blocks = identical = lost = kept = rows = same_rows = same_depth = 0
    for seed in range(n):
        gff, pairs = random_genome(seed)
        groups = {k: v for k, v in group(gff, pairs).items() if len(v) >= options['size']}
        # Global ranks, as in MCScanX: the mirrored test depends on them.
        offset, total = {}, 0
        for mol in sorted({r[0] for r in gff}):
            offset[mol], total = total, total + sum(r[0] == mol for r in gff)
        groups = {k: [(r[0] + offset[k[0]], r[1] + offset[k[1]]) + r[2:] for r in v] for k, v in groups.items()}
        found = {mode: [(float(s), '&'.join(k), 'plus' if d == '+' else 'minus', ids) for k, a in groups.items()
                        for ids, d, s, _ in chains(a, **options, self_mode=mode if k[0] == k[1] else None)]
                 for mode in ('own', 'mcscanx')}
        with tempfile.TemporaryDirectory() as folder:
            p = os.path.join(folder, 'x')
            write(p, gff, pairs)
            subprocess.run([binary, p, '-b', '1', '-s', '4', '-e', '1e300'], check=True, capture_output=True)
            ref = []
            for line in open(p + '.collinearity'):
                m = re.match(r'## Alignment \d+: score=(\S+) e_value=\S+ N=\d+ (\S+) (\S+)', line)
                if m:
                    ref.append((float(m[1]), m[2], m[3], []))
                elif ref and line.strip():
                    ref[-1][3].append(tuple(line.rstrip().split('\t')[1:3]))
            theirs = read_html(p + '.html')
        blocks += len(ref)
        identical += found['mcscanx'] == ref
        kept += len(found['own'])
        lost += len(found['own']) - len(found['mcscanx'])
        ours = align([(r[0], r[2], r[1]) for r in gff], [b[3] for b in ref])
        rows += len(theirs)
        same_rows += sum(theirs[g] == ours[g] for g in theirs)
        same_depth += sum(sum(map(bool, theirs[g])) == sum(map(bool, ours[g])) for g in theirs)
    print(f'{n} genomes, {blocks} blocks: {identical} with identical blocks. Without the mirrored overlap test {kept} blocks, '
          f'{lost} more. Multiple alignment: {same_rows} of {rows} rows identical, depth equal in {same_depth} '
          f'(MCScanX leaves the column order of blocks with the same start open)')


def simple(pairs, step=1000, length=500):
    return [(x, y, x * step, x * step + length, y * step, y * step + length, (x, y)) for x, y in pairs]


def show(name, result):
    print(name)
    for ids, d, s, e in result:
        print(f'  {d} n={len(ids)} score={s} E={e!r} {ids}')


if __name__ == '__main__':
    if len(sys.argv) > 2 and sys.argv[1] == 'check':
        check(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 200)
    elif len(sys.argv) > 2 and sys.argv[1] == 'checkself':
        check_self(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 200)
    elif len(sys.argv) > 3 and sys.argv[1] in ('write', 'writeself'):
        write(sys.argv[2], *(random_case if sys.argv[1] == 'write' else random_genome)(int(sys.argv[3])))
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
