import json, sys
def fold(r): return ''.join(c if c in 'ACGT' else 'A' for c in r.upper())
base = sys.argv[1]
cases = json.load(open(base + '.cases.json')); exp = json.load(open(base + '.exp.json')); got = json.load(open(base + '.got.json'))
n = len(cases); okh = okc = okr = 0; changed = auto = oobn = 0; exact_n = 0; exact_diff = 0
for c, e, g in zip(cases, exp, got):
    okh += e['hist'] == g['hist']; okc += e['cutoff'] == g['cutoff']
    same = [fold(x) for x in g['corrected']] == e['corrected']
    okr += same
    if not same: print('DIFF', c['k'], c['w'], c['exact'], c['reads'][:3])
    changed += any(fold(a) != fold(b) for a, b in zip(c['reads'], g['corrected']))
    auto += e['auto']; oobn += e['auto'] and e['oob']
print(f'cases {n}: histogram {okh}/{n}, cutoff {okc}/{n}, corrected reads {okr}/{n}; auto-cutoff cases {auto} (fallback / past-the-vector {oobn}); cases changing a read {changed}')
import collections
print('cutoff distribution (auto):', sorted(collections.Counter(e['cutoff'] for e in exp if e['auto']).items()))
