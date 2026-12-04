"""Oracle for ASSEMBLY-DBG-001 R1-WP27b (A2-6b): IDBA-UD iterative multi-k de Bruijn assembly (AssembleDeBruijnMultiK).

Transcription of the k-mer-set semantics of IDBA-UD (loneknightpy/idba, read as text): idba_ud.cpp main loop
(mink -> maxk by step; Iterate(old, new)) and assembly_utility.cpp IterateHashGraph / InsertIterativeKmers:
  * end k'-mers: old_hash_graph gets the k'-mers of the first and of the last min(new_k, |contig|) bases of every contig;
  * a read k-mer (new_k) is inserted when `count >= new_k - old_k + 1` consecutive k'-mers ending at its last base are in
    old_hash_graph; RefreshVertices(min_support) drops vertices with count < min_support (count = occurrences, k-mers are
    canonical = strand-merged);
  * InsertUncountKmers(old_contigs): every new_k-mer of every contig, uncounted.
Contigs = maximal non-branching paths of the k-mer set, computed here node-centrically (k-mer x -> y when x[1:] == y[:-1];
x,y chain when out-degree(x) = 1 and in-degree(y) = 1), unlike the C# (k-1)-mer node / k-mer edge graph.  The first iteration
is the plain unitig assembly (no tip/bubble cleaning).  Output: the contigs, strand pairs as min(c, rc(c)), sorted.

`python3 multik_oracle.py gen <seed> <n> <out.jsonl>` writes one row per case (embedded in the C# tests); cases whose
graph has an isolated cycle are skipped (the rotation of a cycle's spelling is not defined by the reference).
"""
import json, random, sys

COMP = str.maketrans('ACGT', 'TGCA')


def rc(s):
    return s.translate(COMP)[::-1]


def kmers_of(s, k):
    return [s[i:i + k] for i in range(len(s) - k + 1)]


def unitigs(S):
    """Maximal non-branching paths of the node-centric k-mer graph S (set of k-mers, closed under rc when double-stranded)."""
    succ = {x: [x[1:] + b for b in 'ACGT' if x[1:] + b in S] for x in S}
    pred = {x: [b + x[:-1] for b in 'ACGT' if b + x[:-1] in S] for x in S}

    def chain_next(x):
        return succ[x][0] if len(succ[x]) == 1 and len(pred[succ[x][0]]) == 1 else None

    def chain_prev(x):
        return pred[x][0] if len(pred[x]) == 1 and len(succ[pred[x][0]]) == 1 else None

    out, seen = [], set()
    for x in sorted(S):
        if chain_prev(x) is None:               # start of a path
            path = [x]
            seen.add(x)
            while (n := chain_next(path[-1])) is not None:
                path.append(n); seen.add(n)
            out.append(path[0] + ''.join(p[-1] for p in path[1:]))
    if len(seen) != len(S):
        return None                              # isolated cycle
    return out


def spell(S, double):
    u = unitigs(S)
    if u is None:
        return None
    if double:
        return sorted(set(min(c, rc(c)) for c in u))
    return sorted(u)


def first_iteration(reads, k, double):
    S = set()
    for r in reads:
        for x in kmers_of(r, k):
            S.add(x)
            if double:
                S.add(rc(x))
    return S


def iterate(reads, contigs, old_k, new_k, min_support, double):
    cs = list(contigs)
    if double:
        cs += [rc(c) for c in contigs]
    ends = set()
    for c in cs:
        n = min(new_k, len(c))
        ends.update(kmers_of(c[:n], old_k)); ends.update(kmers_of(c[len(c) - n:], old_k))
    d = new_k - old_k
    cnt = {}
    for r in reads:
        for j in range(new_k - 1, len(r)):          # last base of the new k-mer
            if all(r[j - t - old_k + 1:j - t + 1] in ends for t in range(d + 1)):
                x = r[j - new_k + 1:j + 1]
                key = min(x, rc(x)) if double else x
                cnt[key] = cnt.get(key, 0) + 1
    S = set()
    for x, c in cnt.items():
        if c >= min_support:
            S.add(x)
            if double:
                S.add(rc(x))
    for c in cs:
        S.update(kmers_of(c, new_k))
    return S


def multik(reads, ks, min_len, min_support, double):
    S = first_iteration(reads, ks[0], double)
    contigs = spell(S, double)
    for i in range(1, len(ks)):
        if contigs is None:
            return None
        S = iterate(reads, contigs, ks[i - 1], ks[i], min_support, double)
        contigs = spell(S, double)
    if contigs is None:
        return None
    return sorted(c for c in contigs if len(c) >= min_len)


def gen_case(rng):
    n = rng.randint(250, 600)
    g = [rng.choice('ACGT') for _ in range(n)]
    if rng.random() < 0.8:                          # a repeat that small k cannot resolve
        L = rng.randint(12, 22)
        a = rng.randrange(0, n // 2 - L)
        b = rng.randrange(n // 2, n - L)
        g[b:b + L] = g[a:a + L]
    g = ''.join(g)
    rl = rng.randint(36, 60)
    cov = rng.choice([6, 10, 15])
    double = rng.random() < 0.7
    reads = []
    for _ in range(n * cov // rl):
        s = rng.randrange(0, n - rl + 1)
        r = g[s:s + rl]
        if double and rng.random() < 0.5:
            r = rc(r)
        if rng.random() < 0.05:
            p = rng.randrange(rl)
            r = r[:p] + rng.choice([x for x in 'ACGT' if x != r[p]]) + r[p + 1:]
        reads.append(r)
    kmin = rng.choice([9, 11, 13])
    ks = [kmin]
    for _ in range(rng.randint(1, 3)):
        ks.append(ks[-1] + rng.choice([2, 4, 6, 8]))
    return dict(reads=reads, ks=ks, minLen=rng.choice([0, 0, 40]), minSupport=rng.choice([1, 1, 2]), double=double)


if __name__ == '__main__':
    assert sys.argv[1] == 'gen'
    seed, n, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    rows, multi, changed = 0, 0, 0
    with open(out, 'w') as f:
        while rows < n:
            c = gen_case(rng)
            exp = multik(c['reads'], c['ks'], c['minLen'], c['minSupport'], c['double'])
            if exp is None:
                continue
            single = multik(c['reads'], c['ks'][:1], c['minLen'], c['minSupport'], c['double'])
            changed += single != exp
            c['exp'] = exp
            f.write(json.dumps(c) + '\n')
            rows += 1
    print(f'{rows} cases, {changed} differ from the first-k assembly')
