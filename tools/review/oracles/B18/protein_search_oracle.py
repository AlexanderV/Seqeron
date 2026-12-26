#!/usr/bin/env python3
"""Protein search of ComparativeGenomics (B18 R2-WP3/4) against NCBI BLAST+ blastp (data produced with 2.12.0+).

    python3 protein_search_oracle.py gen 0 8 100 sets.jsonl      # seeds 0..7, ~150 proteins per proteome
    dotnet run (protein_search_driver.cs as Program.cs of a console project referencing Seqeron.Genomics.Analysis):
        hits sets.jsonl ours.jsonl        | inparanoid sets.jsonl iphits.jsonl
    python3 protein_search_oracle.py compare sets.jsonl ours.jsonl   # hits, bit scores, E-values, RBH pairs, blastp time
    python3 protein_search_oracle.py inparanoid sets.jsonl iphits.jsonl  # two-pass blastp hits for FindInParanoidGroupsFromHits

No InParanoid program is run: the HSP-sum rule of blast_parser.pl is transcribed here independently.
"""
import collections, json, math, os, random, subprocess, sys, tempfile, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from blastp_comp_based_stats_oracle import BG, rand, biased, low_complexity, mutate


def protein():
    n = int(random.choice([60, 100, 150, 250, 400]) * random.uniform(.7, 1.3))
    s = rand(n, BG if random.random() < .7 else biased())
    if random.random() < .2:
        i = random.randrange(len(s)); s = s[:i] + low_complexity(random.randint(8, 50)) + s[i:]
    return s

def proteomes(seed, n):
    random.seed(seed)
    domains = [rand(random.randint(40, 120)) for _ in range(6)]
    anc = []
    for _ in range(n):
        s = protein()
        if random.random() < .2:
            s += mutate(random.choice(domains), .15, .01)
        if random.random() < .1:
            s = mutate(random.choice(domains), .2, .01) + s + mutate(random.choice(domains), .2, .01)
        anc.append(s)
    a, b = [], []
    for s in anc:
        r = random.random()
        d = lambda: random.choice([.02, .1, .3, .5, .65, .75])
        if r < .7:
            a.append(mutate(s, d() / 2, .01)); b.append(mutate(s, d(), .015))
            if random.random() < .2: a.append(mutate(a[-1], .1, .005))
            if random.random() < .2: b.append(mutate(b[-1], .3, .01))
        elif r < .8:
            # two regions split by a long insertion (several HSPs)
            k = len(s) // 2
            a.append(s); b.append(mutate(s[:k], .2, .01) + rand(random.randint(80, 300)) + mutate(s[k:], .2, .01))
        elif r < .9: a.append(s)
        else: b.append(s)
    random.shuffle(a); random.shuffle(b)
    return a, b

def run(q, db, qn, dbn, tmp, extra, evalue):
    for name, seqs in ((qn, q), (dbn, db)):
        with open(f'{tmp}/{name}.faa', 'w') as f:
            f.write(''.join(f'>{name}{i}\n{s}\n' for i, s in enumerate(seqs)))
    subprocess.run(['makeblastdb', '-in', f'{tmp}/{dbn}.faa', '-dbtype', 'prot', '-out', f'{tmp}/db_{dbn}'], check=True, capture_output=True)
    out = subprocess.run(['blastp', '-query', f'{tmp}/{qn}.faa', '-db', f'{tmp}/db_{dbn}', '-evalue', str(evalue), '-max_target_seqs', '100000',
        '-outfmt', '6 qseqid sseqid score evalue qstart qend sstart send length nident'] + extra, check=True, capture_output=True, text=True).stdout
    return [l.split('\t') for l in out.splitlines()]

def bits(score): 
    import math
    return (0.267 * score - math.log(0.041)) / math.log(2)

def rbh(f, r, a, b):
    def best(hits, ql, sl):
        d = {}
        for h in hits:
            cov = max((int(h[5]) - int(h[4]) + 1) / len(ql[h[0]]), (int(h[7]) - int(h[6]) + 1) / len(sl[h[1]]))
            if float(h[3]) > 1e-6 or cov < .5: continue
            key = (-int(h[2]), float(h[3]), h[1])
            if h[0] not in d or key < d[h[0]][0]: d[h[0]] = (key, h[1])
        return d
    A = {f'a{i}': s for i, s in enumerate(a)}; B = {f'b{i}': s for i, s in enumerate(b)}
    x, y = best(f, A, B), best(r, B, A)
    return {(q, v[1]) for q, v in x.items() if v[1] in y and y[v[1]][1] == q}

def etol(e):
    import math
    if e == 0: return 1e-179
    if e < 1e-99: return .51 * 10 ** math.floor(math.log10(e))
    if e < 9e-4: return .0051 * 10 ** math.floor(math.log10(e))
    return .00051 if e < .1 else .0051 if e < 1 else .051 if e < 10 else .51

CONFIGS = {
    'xdrop': ['-seg', 'no'],
    'sw': ['-seg', 'no', '-use_sw_tback'],
    'xdrop_soft': ['-seg', 'yes', '-soft_masking', 'true'],
    'paper': ['-seg', 'yes', '-soft_masking', 'true', '-use_sw_tback'],
}
PAIRS = [('Blastp', 'xdrop'), ('BlastpSmithWaterman', 'sw'), ('Exhaustive', 'sw'), ('Blastp_soft', 'xdrop_soft'),
         ('BlastpSmithWaterman_soft', 'paper'), ('Exhaustive', 'paper')]
def compare(inp, ours):
    S = collections.defaultdict(collections.Counter)
    times = collections.Counter()
    with tempfile.TemporaryDirectory() as tmp:
        for line, out in zip(open(inp), open(ours)):
            c = json.loads(line); o = json.loads(out)
            a, b = c['a'], c['b']
            ref = {}
            for name, extra in CONFIGS.items():
                t = time.time(); h10 = run(a, b, 'a', 'b', tmp, extra, 10); times[name + ' search10'] += time.time() - t
                f = run(a, b, 'a', 'b', tmp, extra, 1e-6); r = run(b, a, 'b', 'a', tmp, extra, 1e-6)
                ref[name] = (h10, rbh(f, r, a, b))
            for alg, name in PAIRS:
                if alg + '_hits' not in o: continue
                h10, pairs = ref[name]; st = S[(alg, name)]
                mine = collections.defaultdict(list)
                for h in o[alg + '_hits']: mine[(h[0], h[1])].append(h)
                theirs = collections.defaultdict(list)
                for h in h10: theirs[(h[0], h[1])].append(h)
                st['pairs_blast'] += len(theirs); st['pairs_ours'] += len(mine)
                st['pairs_missing'] += len(theirs.keys() - mine.keys()); st['pairs_extra'] += len(mine.keys() - theirs.keys())
                st['missing_1e-6'] += sum(1 for k in theirs.keys() - mine.keys() if min(float(h[3]) for h in theirs[k]) <= 1e-6)
                st['extra_1e-6'] += sum(1 for k in mine.keys() - theirs.keys() if min(h[3] for h in mine[k]) <= 1e-6)
                for k, hs in theirs.items():
                    if k not in mine: continue
                    for h in hs:
                        st['hsps_blast'] += 1
                        same = [m for m in mine[k] if abs(m[2] - bits(int(h[2]))) < 1e-9 and m[4:8] == [int(h[4]) - 1, int(h[5]) - 1, int(h[6]) - 1, int(h[7]) - 1] and m[9] == int(h[9]) and m[8] == int(h[8])]
                        if same:
                            st['hsps_equal'] += 1
                            if abs(same[0][3] - float(h[3])) > etol(float(h[3])): st['evalue_diff'] += 1
                    best = max(int(h[2]) for h in hs); mb = max(m[2] for m in mine[k])
                    st['best_bits_equal'] += abs(mb - bits(best)) < 1e-9
                    st['common'] += 1
                got = {tuple(p) for p in o[alg + '_rbh']}
                st['rbh_blast'] += len(pairs); st['rbh_common'] += len(pairs & got); st['rbh_missing'] += len(pairs - got); st['rbh_extra'] += len(got - pairs)
    for k, v in S.items(): print(k, dict(v))
    for k, v in times.items(): print('blastp', k, round(v, 2), 's')


def fasta(path, ids, seqs):
    open(path, 'w').write(''.join(f'>{i}\n{s}\n' for i, s in zip(ids, seqs)))

def blast_ip(tmp, extra):
    out = subprocess.run(['blastp', '-query', f'{tmp}/q.faa', '-db', f'{tmp}/db.faa', '-dbsize', '5000000', '-evalue', '10', '-max_target_seqs', '100000',
        '-outfmt', '6 qseqid sseqid bitscore score qstart qend sstart send length nident qlen slen evalue'] + extra,
        check=True, capture_output=True, text=True).stdout
    hits = []
    for l in out.splitlines():
        f = l.split('\t')
        bits = (0.267 * int(f[3]) - math.log(0.041)) / math.log(2)
        hits.append(dict(q=f[0], s=f[1], bits=bits, q1=int(f[4]) - 1, q2=int(f[5]) - 1, s1=int(f[6]) - 1, s2=int(f[7]) - 1,
                         cols=int(f[8]), ident=int(f[9]), qlen=int(f[10]), slen=int(f[11]), e=float(f[12])))
    return hits

def overlap(x, y):  # blast_parser.pl check_if_overlap_linear
    if x['q1'] == y['q1']: return True
    f, l = (x, y) if x['q1'] < y['q1'] else (y, x)
    for a, b in (('q1', 'q2'), ('s1', 's2')):
        short = min(f[b] - f[a] + 1, l[b] - l[a] + 1)
        if (l[a] - f[b] - 1) / short < -0.05: return True
    return False

def combined(hits, cutoff=40):
    by = {}
    for h in hits: by.setdefault((h['q'], h['s']), []).append(h)
    res = {}
    for k, hsps in by.items():
        acc = []
        for h in hsps:
            if not any(overlap(h, o) for o in acc): acc.append(h)
        if sum(h['bits'] for h in acc) >= cutoff: res[k] = acc
    return res

def inparanoid(inp, out):
    with tempfile.TemporaryDirectory() as tmp, open(out, 'w') as w:
        for line in open(inp):
            c = json.loads(line)
            prot = {n: ([f'{n}{i}' for i in range(len(c[n]))], c[n]) for n in 'ab'}
            res = {}
            for key, (x, y) in {'ab': 'ab', 'ba': 'ba', 'aa': 'aa', 'bb': 'bb'}.items():
                fasta(f'{tmp}/q.faa', *prot[x]); fasta(f'{tmp}/db.faa', *prot[y])
                subprocess.run(['makeblastdb', '-in', f'{tmp}/db.faa', '-dbtype', 'prot'], check=True, capture_output=True)
                sel = combined(blast_ip(tmp, ['-comp_based_stats', '3', '-seg', 'yes', '-soft_masking', 'true']))
                second = [h for h in blast_ip(tmp, ['-comp_based_stats', '0', '-seg', 'no']) if (h['q'], h['s']) in sel]
                res[key] = [[h['q'], h['s'], h['bits'], h['e'], h['qlen'], h['slen'], h['q2'] - h['q1'] + 1, h['s2'] - h['s1'] + 1,
                             h['ident'], h['cols'], h['q1'], h['s1']] for h in second]
            w.write(json.dumps(res) + '\n')


if __name__ == '__main__':
    command, args = sys.argv[1], sys.argv[2:]
    if command == 'gen':
        first, count, n = map(int, args[:3])
        with open(args[3], 'w') as f:
            for seed in range(first, first + count):
                a, b = proteomes(seed, n)
                f.write(json.dumps({'a': a, 'b': b}) + '\n')
    elif command == 'compare':
        compare(*args)
    else:
        inparanoid(*args)
