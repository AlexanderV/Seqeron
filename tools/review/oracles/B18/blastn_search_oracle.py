#!/usr/bin/env python3
"""BLASTN search of ComparativeGenomics against NCBI BLAST+ blastn (data produced with 2.12.0+), with IUPAC query codes,
whose composition changes the ungapped lambda / K (gap trigger, ungapped X-drop, -ungapped statistics).

    python3 -I blastn_search_oracle.py gen SEED SETS sets.jsonl
    dotnet run (blastn_search_driver.cs as Program.cs of a console project referencing Seqeron.Genomics.Analysis):
        sets.jsonl ours.jsonl
    python3 -I blastn_search_oracle.py compare sets.jsonl ours.jsonl
"""
import collections, json, random, subprocess, sys, tempfile

CODES = {'A': 'MRWDHV', 'C': 'MSYBHV', 'G': 'RSKBDV', 'T': 'WYKBDH'}

def dna(n, gc):
    return ''.join(random.choices('ACGT', [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2], k=n))

def mutate(s, rate, indel):
    out = []
    for c in s:
        r = random.random()
        if r < indel: continue
        if r < 2 * indel: out.append(dna(random.randint(1, 4), .5))
        out.append(random.choice('ACGT') if random.random() < rate else c)
    return ''.join(out)

def ambiguate(s, share, codes):
    s = list(s)
    for p in random.sample(range(len(s)), int(share * len(s))):
        s[p] = random.choice([x for x in CODES.get(s[p], 'N') if x in codes] or codes)
    return ''.join(s)

def gen(seed, sets, path):
    random.seed(seed)
    with open(path, 'w') as f:
        for _ in range(sets):
            gc = random.uniform(.3, .7)
            anc = [dna(random.randint(80, 900), gc) for _ in range(4)]
            # homologues from close to barely detectable, and long unrelated records full of chance words near the cut-offs
            d = [mutate(a, random.choice([.02, .1, .2, .3]), .01) for a in anc] + [dna(random.randint(100, 9000), gc) for _ in range(3)]
            q = []
            for a in anc[:3]:
                s = mutate(a, random.choice([.05, .15, .25, .3]), .01)
                codes = random.choice(['MRWSYKBDHVN', 'WS', 'MRYK', 'BDHV'])
                q.append(ambiguate(s, random.choice([.01, .03, .08, .15, .3]), codes))
            f.write(json.dumps({'q': q, 'd': d}) + '\n')

def blastn(q, d, tmp, extra, evalue=10):
    for name, seqs in (('q', q), ('d', d)):
        open(f'{tmp}/{name}.fa', 'w').write(''.join(f'>{name}{i}\n{s}\n' for i, s in enumerate(seqs)))
    subprocess.run(['makeblastdb', '-in', f'{tmp}/d.fa', '-dbtype', 'nucl'], check=True, capture_output=True)
    out = []
    for i, s in enumerate(q):  # one query per run, as the port searches
        open(f'{tmp}/one.fa', 'w').write(f'>q{i}\n{s}\n')
        r = subprocess.run(['blastn', '-task', 'blastn', '-query', f'{tmp}/one.fa', '-db', f'{tmp}/d.fa', '-evalue', str(evalue),
                            '-max_target_seqs', '100000', '-outfmt', '6 qseqid sseqid bitscore score qstart qend sstart send length nident'] + extra,
                           check=True, capture_output=True, text=True).stdout
        out += [l.split('\t') for l in r.splitlines()]
    return out

def compare(sets, ours):
    total = collections.Counter()
    with tempfile.TemporaryDirectory() as tmp:
        for line, mine in zip(open(sets), open(ours)):
            c = json.loads(line); o = json.loads(mine)
            for mode, extra in (('gapped', ['-dust', '20 64 1', '-soft_masking', 'true']), ('ungapped', ['-ungapped', '-dust', 'no'])):
                ref = blastn(c['q'], c['d'], tmp, extra, c.get('e', 10) if mode == 'gapped' else 10)
                span = lambda h: (abs(int(h[5]) - int(h[4])) + 1, abs(int(h[7]) - int(h[6])) + 1, int(h[8]), int(h[9]))
                if mode == 'gapped':  # bit score as blastn prints it: one decimal below 99.9, a whole number above
                    key = lambda v: str(int(v)) if v >= 99.9 else f'{v:.1f}'
                    a = collections.Counter((h[0], h[1], key(float(h[2]))) + span(h) for h in ref)
                    b = collections.Counter((h[0], h[1], key(h[2])) + tuple(h[3:]) for h in o[mode])
                else:  # raw scores
                    a = collections.Counter((h[0], h[1], int(h[3])) + span(h) for h in ref)
                    b = collections.Counter(tuple(h) for h in o[mode])
                total[mode + ' queries'] += len(c['q'])
                total[mode + ' HSPs blastn'] += sum(a.values())
                total[mode + ' missed'] += sum((a - b).values())
                total[mode + ' extra'] += sum((b - a).values())
                total[mode + ' queries differing'] += len({k[0] for k in (a - b) + (b - a)})
    for k, v in total.items():
        print(f'{k}: {v}')

if __name__ == '__main__':
    if sys.argv[1] == 'gen':
        gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    else:
        compare(sys.argv[2], sys.argv[3])
