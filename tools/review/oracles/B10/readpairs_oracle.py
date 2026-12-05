"""Oracle for ASSEMBLY-SCAFFOLD-001 R1-WP27b (A2-6a): end-to-end read pairs -> SSPACE links (BuildScaffoldLinksFromPairs).

Independent of the C# code: contigs are cut from a random genome (some 60-base segments are duplicated so that some
reads are multi-mapped), pairs are simulated (insert ~ N(m, sd), FR fragment, mates in random order, 0-6 substitutions),
and every mate is placed by a brute-force Hamming scan of both strands of every contig (a placement is valid with
<= 4 substitutions: Bowtie 2 end-to-end, --mp 6 at constant quality 40, --score-min L,-0.6,-0.6 => floor(0.6 + 0.6 L) = 24
for L = 40, penalty 6 each).  SSPACE-Basic maps with `bowtie -v $gaps -m 1`: a read with more than one valid placement is
dropped ("unique"), and a pair needs both mates placed (readBowtieOneThread).  Duplicate pairs (seq1:seq2 or its
reverse complement already seen, StoreResults/readBowtieOneThread) are dropped.  The links come from the line-by-line
SSPACE transcription in sspace_links_oracle.py (run), converted to consecutive-contig links (prev, next, gap of the next
node, prev reversed, next reversed, links of the next node).

`python3 readpairs_oracle.py gen <seed> <n> <out.jsonl>` writes one row per case (embedded in the C# tests).
Reads are always completely inside a contig (a read hanging over a contig end is not generated).
"""
import json, random, sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sspace_links_oracle as sl

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
MAXMM = 4


def rc(s):
    return ''.join(COMP[c] for c in reversed(s))


def place(contigs, read):
    """All (contig, start, reverse) with <= MAXMM substitutions (reverse = read aligned as its reverse complement)."""
    hits = []
    L = len(read)
    for rev in (False, True):
        q = rc(read) if rev else read
        for ci, c in enumerate(contigs):
            for s in range(0, len(c) - L + 1):
                mm = 0
                for i in range(L):
                    if c[s + i] != q[i]:
                        mm += 1
                        if mm > MAXMM:
                            break
                if mm <= MAXMM:
                    hits.append((ci, s, rev, mm))
    return hits


def best(hits):
    """uniqueOnly = false: best score (fewest substitutions), then lowest contig, then leftmost, forward strand first."""
    h = min(hits, key=lambda x: (x[3], x[0], x[1], x[2]))
    return h[:3]


def to_links(chains):
    out = []
    for ch in chains:
        for i in range(1, len(ch)):
            pn = ch[i - 1][0]
            nn, links, gap = ch[i]
            out.append([int(pn[1:]) - 1, int(nn[1:]) - 1, gap, pn[0] == 'r', nn[0] == 'r', links])
    return out


def gen_case(rng):
    G = ''.join(rng.choice('ACGT') for _ in range(rng.randint(900, 1600)))
    if rng.random() < 0.6:  # a duplicated segment
        seg = G[100:160]
        p = rng.randint(400, len(G) - 80)
        G = G[:p] + seg + G[p + 60:]
    nc = rng.randint(2, 5)
    cuts = sorted(rng.sample(range(150, len(G) - 150), nc - 1))
    bounds = [0] + cuts + [len(G)]
    contigs, spans = [], []
    for i in range(nc):
        a = bounds[i] + (rng.randint(0, 30) if i else 0)
        b = bounds[i + 1] - (rng.randint(0, 30) if i < nc - 1 else 0)
        s = G[a:b]
        flip = rng.random() < 0.35
        contigs.append(rc(s) if flip else s)
        spans.append((a, b))
    insert = rng.choice([200, 250, 300])
    sd = insert * 0.1
    rl = 40
    pairs = []
    for _ in range(rng.randint(30, 110)):
        I = max(2 * rl, int(rng.gauss(insert, sd)))
        s0 = rng.randint(0, len(G) - I)
        left, right = G[s0:s0 + rl], rc(G[s0 + I - rl:s0 + I])
        if rng.random() < 0.15 and pairs:       # an exact duplicate fragment
            pairs.append(pairs[-1]); continue
        mates = [left, right]
        for j in range(2):
            if rng.random() < 0.4:
                m = list(mates[j])
                for _ in range(rng.choice([1, 2, 3, 5, 6])):
                    pos = rng.randrange(rl)
                    m[pos] = rng.choice([x for x in 'ACGT' if x != m[pos]])
                mates[j] = ''.join(m)
        if rng.random() < 0.5:
            mates.reverse()
        pairs.append((mates[0], mates[1]))
    ori = rng.choice(['FR', 'FR', 'RF', 'FF', 'RR'])
    return dict(contigs=contigs, pairs=pairs, insert=insert, sd=sd, k=rng.randint(1, 4), a=rng.choice([0.3, 0.5, 0.7, 0.9]),
                ori=ori, z=rng.choice([0, 0, 100]), unique=rng.random() < 0.85)


def expected(c):
    contigs = c['contigs']
    placements, seen = [], set()
    for r1, r2 in c['pairs']:
        h1, h2 = place(contigs, r1), place(contigs, r2)
        if c['unique']:
            if len(h1) != 1 or len(h2) != 1:
                continue
        else:
            if not h1 or not h2:
                continue
        (c1, s1, v1), (c2, s2, v2) = (h1[0][:3], h2[0][:3]) if c['unique'] else (best(h1), best(h2))
        b1, b2 = (rc(r1) if v1 else r1), (rc(r2) if v2 else r2)
        placements.append((c1, s1, len(r1), v1, c2, s2, len(r2), v2, b1, b2))
    # SSPACE duplicate filter: seq1:seq2 or its Perl reverseComplement already counted
    kept = []
    for p in placements:
        if p[0] == p[4] or len(contigs[p[0]]) < c['z'] or len(contigs[p[4]]) < c['z']:
            continue
        comb = p[8] + ':' + p[9]
        rcomb = ''.join({'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}.get(ch, ch) for ch in reversed(comb))
        if comb in seen or rcomb in seen:
            continue
        seen.add(comb)
        kept.append(p[:8])
    chains = sl.run([len(x) for x in contigs], kept, c['insert'], c['sd'] / c['insert'], c['k'], c['a'], c['ori'], c['z'])
    return to_links(chains), len(placements)


if __name__ == '__main__':
    assert sys.argv[1] == 'gen'
    seed, n, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    nonempty = 0
    with open(out, 'w') as f:
        for _ in range(n):
            c = gen_case(rng)
            if min(len(x) for x in c['contigs']) < 20:
                continue                         # degenerate cut
            links, npl = expected(c)
            nonempty += bool(links)
            c['exp'] = links
            c['placed'] = npl
            c['pairs'] = [list(p) for p in c['pairs']]
            f.write(json.dumps(c) + '\n')
    print(f'{n} cases, {nonempty} with links')
