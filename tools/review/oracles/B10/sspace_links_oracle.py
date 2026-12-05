"""Oracle for ASSEMBLY-SCAFFOLD-001 R1-WP16 (A5-2): SSPACE-Basic v2.0 read-pair -> contig links.

Line-by-line Python transcription (not executed Perl) of SSPACE_Basic's bin/PairingAndScaffolding.pl
(raw.githubusercontent.com/nsoranzo/sspace_basic/master, read as text): pairContigs, getDistance, determineRepeats,
establishLink, estimateLinksPerGap, buildScaffolds, computeLayout, getChain.  Nodes are the script's strings
"f<n>" / "r<n>" and pair[a][b] = {'links','gaps'} dictionaries (deliberately different from the C# port, which
uses node ids 2n/2n+1 and sorted arrays).  Perl hash order is undefined, so ties (equal links / equal mean gap /
equal contig length) are broken by (contig number, f before r); a zero `space` in estimateLinksPerGap is taken as 1.

Placement tuple: (c1, start1, len1, rev1, c2, start2, len2, rev2).  Result: list of chains, each a list of
(node, links, int-gap-or-None) (the script's `<node>z<len>k<links>a..m<int(mean)>` scaffold strings, gap = m).
"""
import json, math, random, sys


COV = {}


def hit(name):
    COV[name] = COV.get(name, 0) + 1


def key(node):
    return (int(node[1:]), 0 if node[0] == 'f' else 1)


def flip(node):
    return ('r' if node[0] == 'f' else 'f') + node[1:]


def perl_int(x):
    return int(x)  # truncation toward zero


def sprintf2(x):
    return float('%.2f' % x)


def run(lengths, placements, insert, error, k=5, a=0.7, ori='FR', z=0):
    keep = {i + 1 for i, L in enumerate(lengths) if L >= z}     # script numbers contigs from 1
    tig_length = {i + 1: L for i, L in enumerate(lengths) if L >= z}
    min_allowed = -(error * insert)
    pair = {}

    def add(x, y, d):
        c = pair.setdefault(x, {}).setdefault(y, {'links': 0, 'gaps': 0.0})
        c['links'] += 1
        c['gaps'] += d

    for (ca, sa, la_, ra, cb, sb, lb_, rb_) in placements:
        ta, tb = ca + 1, cb + 1
        if ta == tb or ta not in keep or tb not in keep:
            continue
        A_start, A_end = (sa + la_, sa) if ra else (sa, sa + la_)
        B_start, B_end = (sb + lb_, sb) if rb_ else (sb, sb + lb_)
        if ori[0] == 'R':
            A_start, A_end = A_end, A_start
        if ori[1] == 'F':
            B_start, B_end = B_end, B_start
        A_length, B_length = tig_length[ta], tig_length[tb]
        fa, fb, ra_, rb = f'f{ta}', f'f{tb}', f'r{ta}', f'r{tb}'

        def dist(L, s_i, s_j):
            return insert - ((L - s_i) + s_j)
        if A_start < A_end:
            if B_end < B_start:
                d = dist(A_length, A_start, B_start)
                if d >= min_allowed:
                    add(fa, fb, d); add(rb, ra_, d)
            else:
                rB = B_length - B_start
                d = dist(A_length, A_start, rB)
                if d >= min_allowed:
                    add(fa, rb, d); add(fb, ra_, d)
        else:
            if B_end > B_start:
                d = dist(B_length, B_start, A_start)
                if d >= min_allowed:
                    add(fb, fa, d); add(ra_, rb, d)
            else:
                rB = B_length - B_start
                d = dist(B_length, rB, A_start)
                if d >= min_allowed:
                    add(rb, fa, d); add(ra_, fb, d)

    def num(n):
        return int(n[1:])

    def links_of(x, y):
        return pair.get(x, {}).get(y, {}).get('links', 0)

    def by_links(lst):
        return sorted(lst, key=lambda m: (-lst[m]['links'], key(m)))

    def establish(t1, t2):
        rt1, rt2 = flip(t1), flip(t2)
        for rep in list(pair.get(t1, {})):
            if rep != t2 and rep != rt2:
                del pair[t1][rep]
                pair.get(flip(rep), {}).pop(rt1, None)
        for rep2 in list(pair.get(rt2, {})):
            if rep2 != t1 and rep2 != rt1:
                del pair[rt2][rep2]
                pair.get(flip(rep2), {}).pop(t2, None)

    def per_space(mh, t):
        t1 = num(t)
        ratio = mh[t]['ratio']
        gap = perl_int(ratio)
        if ratio < 0:
            gap = 0
        if tig_length[t1] + gap >= insert:
            space = perl_int(insert - gap)
        else:
            space = tig_length[t1]
        return mh[t]['links'] / max(space, 1)

    # determineRepeats
    remove = set()
    for tig in sorted(tig_length, key=lambda t: (-tig_length[t], t)):
        for i in range(2):
            dtig = ('r' if i == 0 else 'f') + str(tig)
            lst = pair.get(dtig, {})
            seen_it, mh, ct = set(), {}, 0
            for m in by_links(lst):
                if lst[m]['links'] >= k and num(m) not in seen_it and ct < 2:
                    ct += 1
                    mh[m] = {'links': lst[m]['links'], 'gaps': lst[m]['gaps'], 'ratio': lst[m]['gaps'] / lst[m]['links']}
                    seen_it.add(num(m))
            arr = sorted(mh, key=lambda m: (mh[m]['ratio'], key(m)))
            if len(arr) - 1 > 0:
                if links_of(arr[0], arr[1]) >= k:
                    hit('establish')
                    establish(dtig, arr[0])
                    establish(arr[0], arr[1])
                else:
                    lm = sorted(mh, key=lambda m: (-mh[m]['links'], key(m)))
                    link1, link2 = mh[lm[1]]['links'], mh[lm[0]]['links']
                    ratio1 = sprintf2(link1 / link2)
                    first = lm[0]
                    g1, g2 = per_space(mh, lm[0]), per_space(mh, lm[1])
                    if g1 > g2:
                        second, ratio2 = lm[0], g2 / g1
                    else:
                        second, ratio2 = lm[1], g1 / g2
                    rev = flip(dtig)
                    hit('repeat-test')
                    if ratio2 >= a or ratio1 >= a or first != second:
                        hit('repeat-removed' + ('-r1' if ratio1 >= a else '') + ('-r2' if ratio2 >= a else '') + ('-first' if first != second else ''))
                        for ls in by_links(lst):
                            remove.add((dtig, ls)); remove.add((rev, flip(ls)))
                    else:
                        hit('best-kept')
                        for ls in by_links(lst):
                            if ls != first:
                                remove.add((rev, flip(ls))); remove.add((dtig, ls))
    for (x, y) in sorted(remove):
        pair.get(x, {}).pop(y, None)
        pair.get(y, {}).pop(x, None)

    # buildScaffolds / computeLayout
    seen = set()
    tl = dict(tig_length)
    chains = []

    def layout(ext, tig, orig_tig):
        chain = []
        orig_num = num(orig_tig)
        while True:
            tnum = num(tig)
            if tnum in seen:
                break
            if f'f{tnum}' != orig_tig:
                seen.add(tnum)
            lst = pair.get(tig, {})
            mh, cm = {}, 0
            for m in by_links(lst):
                if lst[m]['links'] >= k and num(m) not in seen and num(m) != orig_num and cm < 2:
                    cm += 1
                    mh[m] = {'links': lst[m]['links'], 'gaps': lst[m]['gaps'], 'ratio': lst[m]['gaps'] / lst[m]['links']}
                else:
                    break
            found = 0
            if cm > 1:
                arr = sorted(mh, key=lambda m: (mh[m]['ratio'], key(m)))
                for i in range(len(arr)):
                    if found >= 1: break
                    for j in range(i + 1, len(arr)):
                        if found >= 1: break
                        if not links_of(arr[i], arr[j]) >= k:
                            found = 1
                if not found and num(arr[-1]) in seen:
                    hit('layout-linked-pair-seen')
                    cm = 0
                if not found:
                    hit('layout-linked-pair')
            if found and cm > 1:
                lm = sorted(mh, key=lambda m: (-mh[m]['links'], key(m)))
                ratio = sprintf2(mh[lm[1]]['links'] / mh[lm[0]]['links'])
                hit('layout-ratio-test')
                if ratio <= a:
                    hit('layout-ratio-keep-best')
                    mh = {m: v for m, v in mh.items() if m == lm[0]}
                    found, cm = 0, 1
            if (not found) and cm > 0:
                nm = 0
                for incl in sorted(mh, key=lambda m: (mh[m]['ratio'], key(m))):
                    if tig != incl:
                        nm += 1
                        c = pair[tig][incl]
                        mean2 = c['gaps'] / c['links']
                        if nm < cm:
                            seen.add(num(incl))
                        chain.append((incl, c['links'], perl_int(mean2)))
                        tig = incl
                        tl.pop(num(incl), None)
            else:
                break
        return chain

    for tig in sorted(tig_length, key=lambda t: (-tig_length[t], t)):
        if tig in seen:
            continue
        right = layout('R', f'f{tig}', f'f{tig}')
        left = layout('L', f'r{tig}', f'r{tig}')
        pair.pop(f'f{tig}', None); pair.pop(f'r{tig}', None)
        seen.add(tig)
        # forward chain: [(node, links_in, gap_in)]
        fw = []
        for i in range(len(left) - 1, -1, -1):
            nxt = left[i + 1] if i + 1 < len(left) else None
            fw.append((flip(left[i][0]), nxt[1] if nxt else None, nxt[2] if nxt else None))
        fw.append((f'f{tig}', left[0][1] if left else None, left[0][2] if left else None))
        for (n, l, g) in right:
            fw.append((n, l, g))
        if len(fw) > 1:
            chains.append(fw)
    return chains


def gen(rng):
    nc = rng.randint(2, 7)
    lengths = [rng.randint(60, 600) for _ in range(nc)]
    insert = rng.choice([100, 200, 300, 500])
    err = rng.choice([0.1, 0.25, 0.3])
    ori = rng.choice(['FR', 'RF', 'FF', 'RR'])
    k = rng.randint(1, 4)
    a = rng.choice([0.0, 0.3, 0.5, 0.7, 1.0])
    z = rng.choice([0, 0, 0, 100])
    placements = []
    npairs = rng.randint(1, 60)
    pool = [(rng.randrange(nc), rng.randrange(nc)) for _ in range(rng.randint(1, 5))]  # concentrate links on a few contig pairs
    for _ in range(npairs):
        c1, c2 = rng.choice(pool) if rng.random() < 0.85 else (rng.randrange(nc), rng.randrange(nc))
        r1, r2 = rng.randint(20, min(50, lengths[c1])), rng.randint(20, min(50, lengths[c2]))
        # reads near the ends most of the time
        def pos(c, r):
            L = lengths[c]
            return rng.choice([rng.randint(0, max(0, min(insert, L - r))), L - r - rng.randint(0, max(0, min(insert, L - r)))])
        placements.append((c1, pos(c1, r1), r1, rng.random() < 0.5, c2, pos(c2, r2), r2, rng.random() < 0.5))
    return dict(lengths=lengths, insert=insert, error=err, k=k, a=a, ori=ori, z=z, placements=placements)


def gen_genome(rng):
    """Pairs simulated from a genome cut into oriented contigs (small gaps): exercises chains, two-candidate extension
    (a contig linked to the next two contigs that are also linked to each other) and link-ratio filters."""
    nc = rng.randint(3, 7)
    insert = rng.choice([200, 300, 400])
    sd = insert * 0.1
    rl = 30
    lengths, starts, flips, pos = [], [], [], 0
    for _ in range(nc):
        L = rng.randint(40, 350)
        pos += rng.randint(0, 120)
        lengths.append(L); starts.append(pos); flips.append(rng.random() < 0.4)
        pos += L
    G = pos + 50
    pls = []
    for _ in range(rng.randint(20, 160)):
        I = max(2 * rl, int(rng.gauss(insert, sd)))
        s0 = rng.randint(0, max(0, G - I))
        # (genome interval of each read, genome strand)
        left = (s0, False); right = (s0 + I - rl, True)
        reads = [left, right]
        if rng.random() < 0.5:
            reads.reverse()
        mapped = []
        for (gs, rev) in reads:
            for c in range(nc):
                if starts[c] <= gs and gs + rl <= starts[c] + lengths[c]:
                    off = gs - starts[c]
                    if flips[c]:
                        mapped.append((c, lengths[c] - off - rl, not rev))
                    else:
                        mapped.append((c, off, rev))
                    break
        if len(mapped) == 2:
            (c1, p1, r1), (c2, p2, r2) = mapped
            pls.append((c1, p1, rl, r1, c2, p2, rl, r2))
    return dict(lengths=lengths, insert=insert, error=rng.choice([0.1, 0.25, 0.5]), k=rng.randint(1, 4), a=rng.choice([0.3, 0.5, 0.7, 0.9]),
                ori='FR', z=rng.choice([0, 0, 60]), placements=pls)


if __name__ == '__main__':
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    cases = []
    nonempty = 0
    for _ in range(n):
        c = gen_genome(rng) if rng.random() < 0.5 else gen(rng)
        c['exp'] = run(c['lengths'], c['placements'], c['insert'], c['error'], c['k'], c['a'], c['ori'], c['z'])
        nonempty += bool(c['exp'])
        cases.append(c)
    json.dump(cases, open(out, 'w'))
    print(f'{n} cases, {nonempty} with at least one chain', COV)
