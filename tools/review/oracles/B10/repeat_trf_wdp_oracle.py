import random, json, sys
def wdp_score(s, c, M=2, X=-7, G=-7):
    n, p = len(s), len(c); best = 0
    prev = [0]*p
    for i in range(n):
        cur = [0]*p
        for j in range(p):
            sc = M if s[i] == c[j] else X
            v = max(0, prev[(j-1) % p] + sc, prev[j] + G)
            cur[j] = v
        for _ in range(2):  # close the cyclic deletion (gap in sequence) loop
            for j in range(p):
                cur[j] = max(cur[j], cur[(j-1) % p] + G)
        best = max(best, max(cur)); prev = cur
    return best
def mutate(u, copies, sub, indel, rng):
    out = []
    for _ in range(copies):
        for ch in u:
            r = rng.random()
            if r < sub: out.append(rng.choice([x for x in 'ACGT' if x != ch]))
            elif r < sub + indel/2: pass
            elif r < sub + indel: out.append(ch); out.append(rng.choice('ACGT'))
            else: out.append(ch)
    return ''.join(out)
def gen(rng):
    p = rng.randint(2, 25); u = ''.join(rng.choice('ACGT') for _ in range(p))
    copies = rng.randint(4, 25); sub = rng.choice([0, .03, .08, .15]); indel = rng.choice([0, .02, .05])
    rep = mutate(u, copies, sub, indel, rng)
    left = ''.join(rng.choice('ACGT') for _ in range(rng.randint(10, 80)))
    right = ''.join(rng.choice('ACGT') for _ in range(rng.randint(10, 80)))
    return dict(seqs=[left + rep + right], unit=u, planted=(len(left), len(left)+len(rep)-1))
if __name__ == '__main__' and sys.argv[1] not in ('gen', 'verify'):
    rng = random.Random(int(sys.argv[1])); cs = [gen(rng) for _ in range(int(sys.argv[2]))]
    json.dump(cs, open(sys.argv[3], 'w'))

# R1-WP10 (A12-4): non-default TRF parameter sets.
#   python3 -I repeat_trf_wdp_oracle.py gen SEED N cases.json      (cases carry a parameter set Match/Mismatch/Delta)
#   <C# harness writes got.json: [[start, spanLength, consensus, score], ...] per case, with those parameters>
#   python3 -I repeat_trf_wdp_oracle.py verify cases.json got.json (WDP score of the reported interval under that set)
def gen_params(rng):
    c = gen(rng)
    c['M'], c['X'], c['G'] = rng.choice([(2, 3, 3), (2, 5, 5), (1, 3, 3), (3, 7, 7), (2, 7, 7), (2, 4, 6)])
    return c
def verify(cases_file, got_file):
    cases = json.load(open(cases_file)); got = json.load(open(got_file)); n = ok = bad = 0
    for c, rows in zip(cases, got):
        for st, span, cons, score in rows:
            if len(cons) > 20: continue          # TRF narrow band (declared)
            n += 1
            if wdp_score(c['seqs'][0][st:st + span], cons, c['M'], -c['X'], -c['G']) == score: ok += 1
            else: bad += 1
    print('rows', n, 'identical', ok, 'different', bad)

if __name__ == '__main__' and sys.argv[1] == 'gen':
    rng = random.Random(int(sys.argv[2])); json.dump([gen_params(rng) for _ in range(int(sys.argv[3]))], open(sys.argv[4], 'w'))
if __name__ == '__main__' and sys.argv[1] == 'verify':
    verify(sys.argv[2], sys.argv[3])
