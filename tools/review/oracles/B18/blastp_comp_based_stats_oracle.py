#!/usr/bin/env python3
"""Golden cases of ComparativeGenomics.SearchProteinHits from NCBI BLAST+ blastp (B18 WP5).

Runs `blastp -use_sw_tback -comp_based_stats {0,1,2,3}` (other options default) on random protein sets with biased
compositions, low-complexity stretches, ambiguity letters (X U B Z J O), diverged, truncated and near-identical copies.
Usage: python3 blastp_comp_based_stats_oracle.py OUT.jsonl.gz   (needs blastp and makeblastdb, e.g. apt ncbi-blast+)
Data were produced with BLAST+ 2.12.0+.
"""
import gzip, json, os, random, subprocess, sys, tempfile

AA = 'ARNDCQEGHILKMFPSTWYV'
BG = [0.078, 0.051, 0.043, 0.053, 0.019, 0.043, 0.063, 0.074, 0.022, 0.053,
      0.091, 0.059, 0.022, 0.039, 0.052, 0.071, 0.058, 0.013, 0.032, 0.066]


def rand(n, w=BG):
    return ''.join(random.choices(AA, w, k=n))


def biased():
    w = list(BG)
    for _ in range(random.randint(1, 4)):
        w[random.randrange(20)] *= random.choice([4, 8, 20])
    return w


def low_complexity(n):
    s = ''.join(random.sample(AA, random.randint(1, 3)))
    return ''.join(random.choice(s) for _ in range(n))


def mutate(s, p, indel, w=BG):
    out = []
    for c in s:
        if random.random() < indel:
            if random.random() < 0.5:
                continue
            out.append(c)
            out.append(rand(random.randint(1, 6), w))
            continue
        out.append(rand(1, w) if random.random() < p else c)
    return ''.join(out) or 'M'


def protein():
    n = int(random.choice([20, 40, 60, 100, 150, 250]) * random.uniform(.8, 1.3))
    s = rand(n, BG if random.random() < .5 else biased())
    if random.random() < .35:
        i = random.randrange(len(s))
        s = s[:i] + low_complexity(random.randint(8, 60)) + s[i:]
    if random.random() < .2:
        s = list(s)
        for _ in range(random.randint(1, 5)):
            s[random.randrange(len(s))] = random.choice('XUBZJO')
        s = ''.join(s)
    return s


def diverged_set():
    q = [protein() for _ in range(5)]
    db = [protein() for _ in range(3)]
    for s in q:
        for _ in range(random.randint(0, 3)):
            t = mutate(s, random.choice([0, .02, .05, .2, .4, .55, .65, .75]), random.choice([0, .01, .04]))
            r = random.random()
            if r < .25:
                t = rand(random.randint(10, 200), biased()) + t + rand(random.randint(0, 100))
            elif r < .4:
                a = random.randrange(len(t) // 2 + 1)
                t = t[a:a + random.randint(15, len(t))] or 'MK'
            db.append(t)
    random.shuffle(db)
    return q, db


def near_identical_set():
    q, db = [], []
    for _ in range(3):
        w = biased()
        s = rand(random.randint(60, 250), w)
        for _ in range(random.randint(1, 3)):
            k = random.randrange(len(s))
            s = s[:k] + low_complexity(random.randint(10, 60)) + s[k:]
        q.append(s)
        for _ in range(2):
            db.append(mutate(s, random.choice([0, .01, .02, .035, .045, .06, .1]), random.choice([0, 0, .005]), w))
    db += [protein() for _ in range(3)]
    random.shuffle(db)
    return q, db


def long_gap_set():
    """One pair whose Smith-Waterman score the X-drop traceback misses (a later local alignment outranks the first)."""
    random.seed(10024)
    q, db = [], []
    for _ in range(14):
        n = random.randint(40, 700)
        w = biased()
        s = rand(n, w)
        for _ in range(random.randint(1, 4)):
            k = random.randrange(len(s))
            s = s[:k] + low_complexity(random.randint(10, 80)) + s[k:]
        q.append(s)
        for _ in range(random.randint(1, 3)):
            t = mutate(s, random.choice([0, .01, .02, .035, .045, .06, .1, .3]), random.choice([0, 0, .002, .01]), w)
            if random.random() < .3:
                t = rand(random.randint(1, 200), biased()) + t + rand(random.randint(1, 200), biased())
            db.append(t)
    db += [protein_of_the_long_gap_run() for _ in range(8)]
    random.shuffle(db)
    return [q[4]], [db[4], db[19], db[20]]


def protein_of_the_long_gap_run():
    n = int(random.choice([20, 40, 60, 100, 150, 250, 400]) * random.uniform(.8, 1.3))
    s = rand(n, BG if random.random() < .5 else biased())
    if random.random() < .3:
        i = random.randrange(len(s))
        s = s[:i] + low_complexity(random.randint(8, 60)) + s[i:]
    if random.random() < .1:
        s = list(s)
        for _ in range(random.randint(1, 5)):
            s[random.randrange(len(s))] = random.choice('XUBZJO')
        s = ''.join(s)
    return s


def blastp(q, db, mode, evalue, tmp):
    for name, seqs in (('q', q), ('db', db)):
        with open(os.path.join(tmp, name + '.faa'), 'w') as f:
            f.write(''.join(f'>{name}{i}\n{s}\n' for i, s in enumerate(seqs)))
    subprocess.run(['makeblastdb', '-in', os.path.join(tmp, 'db.faa'), '-dbtype', 'prot'], check=True, capture_output=True)
    out = subprocess.run(
        ['blastp', '-query', os.path.join(tmp, 'q.faa'), '-db', os.path.join(tmp, 'db.faa'), '-use_sw_tback',
         '-comp_based_stats', str(mode), '-evalue', str(evalue), '-max_target_seqs', '100000', '-outfmt',
         '6 qseqid sseqid score evalue qstart qend sstart send length nident'],
        check=True, capture_output=True, text=True).stdout
    pairs = {}
    for line in out.splitlines():
        f = line.split('\t')
        pairs.setdefault((int(f[0][1:]), int(f[1][2:])), []).append(f[2:])
    hits = []
    for (qi, si), hsps in sorted(pairs.items()):
        best = max(int(h[0]) for h in hsps)
        tied = [[int(h[3]) - int(h[2]) + 1, int(h[5]) - int(h[4]) + 1, int(h[6]), int(h[7])]
                for h in hsps if int(h[0]) == best]
        hits.append([qi, si, best, float(min((h[1] for h in hsps if int(h[0]) == best), key=float)), tied])
    return hits


def main(path):
    cases = []
    for seed in range(8):
        random.seed(seed)
        cases.append(diverged_set() if seed % 2 == 0 else near_identical_set())
    cases.append(long_gap_set())
    with tempfile.TemporaryDirectory() as tmp, open(path, 'wb') as raw, gzip.GzipFile(fileobj=raw, mode='wb', mtime=0) as out:
        for q, db in cases:
            case = {'q': q, 'db': db, 'hits': [blastp(q, db, mode, 10, tmp) for mode in range(4)]}
            out.write((json.dumps(case, separators=(',', ':')) + '\n').encode())


if __name__ == '__main__':
    main(sys.argv[1])
