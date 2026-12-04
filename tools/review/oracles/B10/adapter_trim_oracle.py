#!/usr/bin/env python3
"""ASSEMBLY-TRIM-001 / R3-WP5 oracle: independent Python transcription of cutadapt's adapter model.

Sources (read as TEXT from raw.githubusercontent.com/marcelm/cutadapt, never run):
  src/cutadapt/_align.pyx   Aligner.locate (semi-global DP, cost/score/origin, Ukkonen cut-off, best-match rule),
                            PrefixComparer / SuffixComparer
  src/cutadapt/_match_tables.py   IUPAC / ACGT / upper translation tables
  src/cutadapt/adapters.py  SingleAdapter ctor (upper, U->T, I->N, max_errors>=1 -> rate, min_overlap), Where flags,
                            Front/Back/Anywhere/NonInternal/Prefix/Suffix/Rightmost adapters, MultipleAdapters.match_to
  src/cutadapt/modifiers.py AdapterCutter.match_and_trim (--times)
  doc/guide.rst             worked examples (LOCKED_GUIDE below, values printed in the documentation)

`python adapter_trim_oracle.py gen OUT.jsonl`   write >= 300 generated cases (expected from this transcription)
`python adapter_trim_oracle.py selftest`        assert the worked examples printed in doc/guide.rst
"""
import json, random, sys

MATCH, MISMATCH, INSERT, DELETE = 1, -1, -2, -2

# ---- _match_tables.py ---------------------------------------------------------------------------------------------
def acgt_table():
    d = dict(A=1, C=2, G=4, T=8, U=8)
    t = [0x80] * 256
    for c, v in d.items():
        t[ord(c)] = v; t[ord(c.lower())] = v
    return t

def iupac_table():
    A, C, G, T = 1, 2, 4, 8
    iupac = dict(X=0, A=A, C=C, G=G, T=T, U=T, R=A | G, Y=C | T, S=G | C, W=A | T, K=G | T, M=A | C,
                 B=C | G | T, D=A | G | T, H=A | C | T, V=A | C | G, N=A | C | G | T + 0x80)
    t = [0] * 256
    for c, v in iupac.items():
        t[ord(c)] = v; t[ord(c.lower())] = v
    return t

ACGT, IUPAC = acgt_table(), iupac_table()
UPPER = [ord(chr(i).upper()) if i < 128 and chr(i).isalpha() else i for i in range(256)]

def translate(s, table):
    return [table[ord(c)] for c in s]

# ---- _align.pyx Aligner.locate ------------------------------------------------------------------------------------
def locate(reference, query, max_error_rate, flags=15, wildcard_ref=False, wildcard_query=False,
           indel_cost=1, min_overlap=1):
    start_in_reference, start_in_query = bool(flags & 1), bool(flags & 2)
    stop_in_reference, stop_in_query = bool(flags & 4), bool(flags & 8)
    m = len(reference)
    n_counts = [0] * (m + 1)
    nc = 0
    for i in range(m):
        n_counts[i] = nc
        if reference[i] in 'nN':
            nc += 1
    n_counts[m] = nc
    effective_length = m
    if wildcard_ref:
        effective_length = m - nc
        assert effective_length > 0
        s1 = translate(reference, IUPAC)
    elif wildcard_query:
        s1 = translate(reference, ACGT)
    else:
        s1 = [ord(c) for c in reference]
    n = len(query)
    compare_ascii = False
    if wildcard_query:
        s2 = translate(query, IUPAC)
    elif wildcard_ref:
        s2 = translate(query, ACGT)
    else:
        s2 = [UPPER[ord(c)] for c in query]
        compare_ascii = True
    ins_cost = del_cost = indel_cost
    k = int(max_error_rate * m)
    max_n, min_n = n, 0
    if not start_in_query:
        max_n = min(n, m + k)
    if not stop_in_query:
        min_n = max(0, n - m - k)
    col = [dict(cost=0, score=0, origin=0) for _ in range(m + 1)]
    if not start_in_reference and not start_in_query:
        for i in range(m + 1):
            col[i] = dict(score=i * DELETE, cost=max(i, min_n) * del_cost, origin=0)
    elif start_in_reference and not start_in_query:
        for i in range(m + 1):
            col[i] = dict(score=0, cost=min_n * del_cost, origin=min(0, min_n - i))
    elif not start_in_reference and start_in_query:
        for i in range(m + 1):
            col[i] = dict(score=i * DELETE, cost=i * del_cost, origin=max(0, min_n - i))
    else:
        for i in range(m + 1):
            col[i] = dict(score=0, cost=min(i, min_n) * del_cost, origin=min_n - i)
    best = dict(ref_stop=m, query_stop=n, cost=m + n + 1, origin=0, score=0)
    last = min(m, k + 1)
    if start_in_reference:
        last = m
    last_filled_i = 0
    origin_inc = 1 if start_in_query else 0
    ins_cost_inc = 0 if start_in_query else ins_cost
    ins_score_inc = 0 if start_in_query else INSERT
    cost = score = origin = 0
    for j in range(min_n + 1, max_n + 1):
        diag = dict(col[0])
        col[0]['origin'] += origin_inc
        col[0]['cost'] += ins_cost_inc
        col[0]['score'] += ins_score_inc
        for i in range(1, last + 1):
            if compare_ascii:
                eq = s1[i - 1] == s2[j - 1]
            else:
                eq = (s1[i - 1] & s2[j - 1]) != 0
            if eq:
                cost, origin, score = diag['cost'], diag['origin'], diag['score'] + MATCH
            else:
                cur, prev = col[i], col[i - 1]
                c_diag = diag['cost'] + 1
                c_ins = cur['cost'] + ins_cost
                c_del = prev['cost'] + del_cost
                if c_diag <= c_del and c_diag <= c_ins:
                    cost, origin, score = c_diag, diag['origin'], diag['score'] + MISMATCH
                elif c_del <= c_ins:
                    cost, origin, score = c_del, prev['origin'], prev['score'] + DELETE
                else:
                    cost, origin, score = c_ins, cur['origin'], cur['score'] + INSERT
            diag = dict(col[i])
            col[i] = dict(cost=cost, origin=origin, score=score)
        last_filled_i = last
        while last >= 0 and col[last]['cost'] > k:
            last -= 1
        if last < m:
            last += 1
        elif stop_in_query:
            cost, score, origin = col[m]['cost'], col[m]['score'], col[m]['origin']
            length = m + min(origin, 0)
            cur_eff = length
            if wildcard_ref:
                if length < m:
                    cur_eff = length - (n_counts[m] - n_counts[m - length])
                else:
                    cur_eff = effective_length
            ok = length >= min_overlap and cost <= cur_eff * max_error_rate
            best_length = m + min(best['origin'], 0)
            if ok and (best['cost'] == m + n + 1
                       or (origin <= best['origin'] + m // 2 and score > best['score'])
                       or (length > best_length and score > best['score'])):
                best.update(score=score, cost=cost, origin=origin, ref_stop=m, query_stop=j)
                if cost == 0 and origin >= 0:
                    break
    if max_n == n:
        first_i = 0 if stop_in_reference else m
        for i in reversed(range(first_i, last_filled_i + 1)):
            length = i + min(col[i]['origin'], 0)
            cost, score = col[i]['cost'], col[i]['score']
            if wildcard_ref:
                if length < m:
                    ref_start = -min(col[i]['origin'], 0)
                    cur_eff = length - (n_counts[i] - n_counts[ref_start])
                else:
                    cur_eff = effective_length
            else:
                cur_eff = length
            ok = length >= min_overlap and cost <= cur_eff * max_error_rate
            best_length = best['ref_stop'] + min(best['origin'], 0)
            # NOTE: `origin` below is the stale loop variable exactly as in the Cython source (not col[i].origin)
            if ok and (best['cost'] == m + n + 1
                       or (origin <= best['origin'] + m // 2 and score > best['score'])
                       or (length > best_length and score > best['score'])):
                best.update(score=score, cost=cost, origin=col[i]['origin'], ref_stop=i, query_stop=n)
    if best['cost'] == m + n + 1:
        return None
    if best['origin'] >= 0:
        ref_start, query_start = 0, best['origin']
    else:
        ref_start, query_start = -best['origin'], 0
    return (ref_start, best['ref_stop'], query_start, best['query_stop'], best['score'], best['cost'])

def prefix_locate(reference, query, max_error_rate, wildcard_ref, wildcard_query, min_overlap):
    m = len(reference)
    eff = m
    if wildcard_ref:
        eff -= reference.count('N') - reference.count('n')
    max_k = int(max_error_rate * eff)
    if wildcard_ref:
        r = translate(reference, IUPAC)
    elif wildcard_query:
        r = translate(reference, ACGT)
    else:
        r = [UPPER[ord(c)] for c in reference]
    cmp_ascii = False
    if wildcard_query:
        q = translate(query, IUPAC)
    elif wildcard_ref:
        q = translate(query, ACGT)
    else:
        q = [UPPER[ord(c)] for c in query]; cmp_ascii = True
    length = min(m, len(query))
    errors = sum((r[i] != q[i]) if cmp_ascii else ((r[i] & q[i]) == 0) for i in range(length))
    if errors > max_k or length < min_overlap:
        return None
    return (0, length, 0, length, (length - errors) * MATCH + errors * MISMATCH, errors)

# ---- adapters.py ---------------------------------------------------------------------------------------------------
REFERENCE_START, QUERY_START, REFERENCE_END, QUERY_STOP, SEMIGLOBAL = 1, 2, 4, 8, 15
BACK = QUERY_START | QUERY_STOP | REFERENCE_END
FRONT = QUERY_START | QUERY_STOP | REFERENCE_START
PREFIX, SUFFIX = QUERY_STOP, QUERY_START
FRONT_NI, BACK_NI = REFERENCE_START | QUERY_STOP, QUERY_START | REFERENCE_END
ANYWHERE = SEMIGLOBAL
# type -> (kind of removal, flags)
TYPES = {'back': ('after', BACK), 'front': ('before', FRONT), 'anywhere': ('any', ANYWHERE),
         'noninternal_back': ('after', BACK_NI), 'noninternal_front': ('before', FRONT_NI),
         'anchored_back': ('after', SUFFIX), 'anchored_front': ('before', PREFIX)}

class Adapter:
    def __init__(self, sequence, type_='back', error_rate=0.1, min_overlap=3, indels=True,
                 adapter_wildcards=True, read_wildcards=False, rightmost=False):
        self.type, self.rightmost, self.indels = type_, rightmost, indels
        self.sequence = sequence.upper().replace('U', 'T').replace('I', 'N')
        if not self.sequence:
            raise ValueError('empty')
        me = error_rate
        if me >= 1 and self.sequence.count('N') != len(self.sequence):
            me /= len(self.sequence) - self.sequence.count('N')
        self.max_error_rate = me
        anchored = type_ in ('anchored_back', 'anchored_front')
        self.min_overlap = len(self.sequence) if anchored else min(min_overlap, len(self.sequence))
        iupac = set('ABCDGHKMNRSTUVWXY')
        if adapter_wildcards and not set(self.sequence) <= iupac:
            raise ValueError('invalid IUPAC')
        self.adapter_wildcards = adapter_wildcards and not set(self.sequence) <= set('ACGT')
        self.read_wildcards = read_wildcards

    def _loc(self, ref, query, flags):
        anchored = self.type in ('anchored_back', 'anchored_front')
        if anchored and not self.indels:
            if self.type == 'anchored_front':
                return prefix_locate(ref, query, self.max_error_rate, self.adapter_wildcards, self.read_wildcards, self.min_overlap)
            res = prefix_locate(ref[::-1], query[::-1], self.max_error_rate, self.adapter_wildcards, self.read_wildcards, self.min_overlap)
            if res is None:
                return None
            _, length, _, _, score, errors = res
            return (len(ref) - length, len(ref), len(query) - length, len(query), score, errors)
        return locate(ref, query, self.max_error_rate, flags, self.adapter_wildcards, self.read_wildcards,
                      1 if self.indels else 100000, self.min_overlap)

    def match_to(self, seq):
        """-> (rstart, rstop, astart, astop, score, errors, remove) or None; remove in {'before','after'}"""
        kind, flags = TYPES[self.type]
        if self.rightmost:
            rev = seq[::-1]
            rflags = BACK if self.type == 'front' else FRONT
            a = self._loc(self.sequence[::-1], rev, rflags)
            if a is None:
                return None
            rs, re_, qs, qe, sc, er = a
            L = len(self.sequence)
            a = (L - re_, L - rs, len(seq) - qe, len(seq) - qs, sc, er)
        else:
            q = seq.upper() if self.type == 'anywhere' else seq
            a = self._loc(self.sequence, q, flags)
            if a is None:
                return None
        astart, astop, rstart, rstop, score, errors = a
        if kind == 'any':
            kind = 'before' if rstart == 0 else 'after'
        return dict(rstart=rstart, rstop=rstop, astart=astart, astop=astop, score=score, errors=errors, remove=kind)

def best_match(adapters, seq):
    best = None
    for idx, ad in enumerate(adapters):
        m = ad.match_to(seq)
        if m is None:
            continue
        m['adapter'] = idx
        if best is None or m['score'] > best['score'] or (m['score'] == best['score'] and m['errors'] < best['errors']):
            best = m
    return best

def trim(adapters, seq, times=1):
    matches = []
    cur = seq
    for _ in range(times):
        m = best_match(adapters, cur)
        if m is None:
            break
        matches.append(m)
        cur = cur[m['rstop']:] if m['remove'] == 'before' else cur[:m['rstart']]
    return cur, matches

# ---- locked values printed in cutadapt doc/guide.rst (all run with -N, i.e. no IUPAC: 'ADAPTER' is not DNA) -------------
# (adapter spec type, adapter, read, expected trimmed read)
LOCKED_GUIDE = [
    # "Regular 3' adapters": -a ADAPTER
    ('back', 'ADAPTER', 'mysequen', 'mysequen'),
    ('back', 'ADAPTER', 'mysequenceADAP', 'mysequence'),
    ('back', 'ADAPTER', 'mysequenceADAPTER', 'mysequence'),
    ('back', 'ADAPTER', 'mysequenceADAPTERsomethingelse', 'mysequence'),
    ('back', 'ADAPTER', 'ADAPTERsomething', ''),
    # "Regular 5' adapters": -g ADAPTER
    ('front', 'ADAPTER', 'ADAPTERmysequence', 'mysequence'),
    ('front', 'ADAPTER', 'DAPTERmysequence', 'mysequence'),
    ('front', 'ADAPTER', 'TERmysequence', 'mysequence'),
    ('front', 'ADAPTER', 'somethingADAPTERmysequence', 'mysequence'),
    ('front', 'ADAPTER', 'somethingADAPTER', ''),
    # "Anchored 5' adapters": -g ^ADAPTER
    ('anchored_front', 'ADAPTER', 'ADAPTERsomething', 'something'),
    # "Anchored 3' adapters": -a ADAPTER$
    ('anchored_back', 'ADAPTER', 'mysequenceADAP', 'mysequenceADAP'),
    ('anchored_back', 'ADAPTER', 'mysequenceADAPTER', 'mysequence'),
    ('anchored_back', 'ADAPTER', 'mysequenceADAPTERsomethingelse', 'mysequenceADAPTERsomethingelse'),
    # "Non-internal" table, -a ADAPTERX
    ('noninternal_back', 'ADAPTER', 'mysequenceADAP', 'mysequence'),
    ('noninternal_back', 'ADAPTER', 'mysequenceADAPTER', 'mysequence'),
    ('noninternal_back', 'ADAPTER', 'mysequenceADAPTERsomethingelse', 'mysequenceADAPTERsomethingelse'),
    # "Non-internal" table, -g XADAPTER
    ('noninternal_front', 'ADAPTER', 'APTERmysequence', 'mysequence'),
    ('noninternal_front', 'ADAPTER', 'ADAPTERmysequence', 'mysequence'),
    ('noninternal_front', 'ADAPTER', 'somethingelseADAPTERmysequence', 'somethingelseADAPTERmysequence'),
    # "5' or 3' adapters" table, -b ADAPTER
    ('anywhere', 'ADAPTER', 'MYSEQUENCEADAPTERSOMETHING', 'MYSEQUENCE'),
    ('anywhere', 'ADAPTER', 'MYSEQUENCEADAPTER', 'MYSEQUENCE'),
    ('anywhere', 'ADAPTER', 'MYSEQUENCEADAP', 'MYSEQUENCE'),
    ('anywhere', 'ADAPTER', 'MADAPTER', 'M'),
    ('anywhere', 'ADAPTER', 'ADAPTERMYSEQUENCE', 'MYSEQUENCE'),
    ('anywhere', 'ADAPTER', 'PTERMYSEQUENCE', 'MYSEQUENCE'),
    ('anywhere', 'ADAPTER', 'TERMYSEQUENCE', 'MYSEQUENCE'),
    # "Multiple adapter occurrences": leftmost for 3' and 5'
    ('back', 'ADAPTER', 'cccccADAPTERgggggADAPTERttttt', 'ccccc'),
    ('front', 'ADAPTER', 'cccccADAPTERgggggADAPTERttttt', 'gggggADAPTERttttt'),
]
# "--times": ADAPTERADAPTERADAPTERmysequence with -g ^ADAPTER -n 5 -> mysequence
LOCKED_TIMES = ('anchored_front', 'ADAPTER', 'ADAPTERADAPTERADAPTERmysequence', 5, 'mysequence')

def guide_adapter(t, seq, **kw):
    return Adapter(seq, t, adapter_wildcards=False, **kw)

# ---- generation -----------------------------------------------------------------------------------------------------
IUPAC_CODES = 'ACGTRYSWKMBDHVN'

def mutate(rng, s, nerr, alphabet='ACGT'):
    s = list(s)
    for _ in range(nerr):
        if not s:
            break
        p = rng.randrange(len(s)); op = rng.randrange(3)
        if op == 0:
            s[p] = rng.choice(alphabet)
        elif op == 1:
            del s[p]
        else:
            s.insert(p, rng.choice(alphabet))
    return ''.join(s)

def gen(path, n=600, seed=20261204):
    rng = random.Random(seed)
    rows = []
    types = list(TYPES)
    while len(rows) < n:
        alen = rng.randint(6, 24)
        base = ''.join(rng.choice('ACGT') for _ in range(alen))
        kinds = rng.random()
        if kinds < 0.3:   # IUPAC adapter
            seq = ''.join(rng.choice(IUPAC_CODES) if rng.random() < 0.3 else c for c in base)
        else:
            seq = base
        nad = rng.choice([1, 1, 1, 2, 3])
        specs = []
        for a in range(nad):
            t = rng.choice(types)
            if a == 0 or rng.random() < 0.5:
                s = seq
            else:
                s = ''.join(rng.choice('ACGT') for _ in range(rng.randint(6, 20)))
            ee = rng.choice([0.1, 0.1, 0.1, 0.15, 0.2, 0.0, 1.0, 2.5])
            mo = rng.choice([3, 3, 3, 1, 5])
            sp = dict(sequence=s, type=t)
            if rng.random() < 0.25: sp['errorRate'] = ee
            if rng.random() < 0.2 and t not in ('anchored_back', 'anchored_front'): sp['minOverlap'] = mo  # cutadapt parser.py rejects it for anchored adapters
            if t in ('front', 'back') and rng.random() < 0.2: sp['rightmost'] = True
            specs.append(sp)
        opts = dict(errorRate=rng.choice([0.1, 0.1, 0.1, 0.2, 0.05]), minOverlap=rng.choice([3, 3, 3, 1, 5, 8]),
                    times=rng.choice([1, 1, 1, 2, 3]), indels=rng.random() > 0.2,
                    adapterWildcards=rng.random() > 0.1, readWildcards=rng.random() < 0.2)
        # build read from a concrete instance of the first adapter
        inst = ''.join(rng.choice('ACGT') if c not in 'ACGT' and c != 'X' else c
                       for c in (''.join({'R': 'AG', 'Y': 'CT', 'S': 'GC', 'W': 'AT', 'K': 'GT', 'M': 'AC', 'B': 'CGT',
                                          'D': 'AGT', 'H': 'ACT', 'V': 'ACG', 'N': 'ACGT'}.get(c, c)[rng.randrange(len({'R': 'AG', 'Y': 'CT', 'S': 'GC', 'W': 'AT', 'K': 'GT', 'M': 'AC', 'B': 'CGT', 'D': 'AGT', 'H': 'ACT', 'V': 'ACG', 'N': 'ACGT'}.get(c, c)))] for c in specs[0]['sequence'])))
        inst = mutate(rng, inst, rng.choice([0, 0, 1, 1, 2, 3]))
        mode = rng.randrange(7)
        flank = lambda: ''.join(rng.choice('ACGT') for _ in range(rng.randint(0, 40)))
        if mode == 0: read = flank() + inst + flank()
        elif mode == 1: read = flank() + inst
        elif mode == 2: read = flank() + inst[:rng.randint(1, len(inst))]
        elif mode == 3: read = inst[rng.randint(0, len(inst) - 1):] + flank()
        elif mode == 4: read = inst + flank()
        elif mode == 5: read = flank()
        else: read = flank() + inst + flank() + inst + flank()
        if rng.random() < 0.3:
            read = ''.join('N' if rng.random() < 0.05 else c for c in read)
        if rng.random() < 0.15:
            read = read.lower()
        if rng.random() < 0.1 and read:
            read = ''.join(rng.choice('RYSWKMBDHVN') if rng.random() < 0.04 else c for c in read)
        try:
            ads = [Adapter(s['sequence'], s['type'], s.get('errorRate', opts['errorRate']),
                           s.get('minOverlap', opts['minOverlap']), opts['indels'], opts['adapterWildcards'],
                           opts['readWildcards'], s.get('rightmost', False)) for s in specs]
        except (ValueError, AssertionError):
            continue
        try:
            out, matches = trim(ads, read, opts['times'])
        except AssertionError:
            continue
        rows.append(dict(read=read, adapters=specs, options=opts, trimmed=out,
                         matches=[{k: m[k] for k in ('adapter', 'rstart', 'rstop', 'astart', 'astop', 'score', 'errors')}
                                  for m in matches]))
    with open(path, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print('wrote', len(rows), 'cases', sum(1 for r in rows if r['matches']), 'with at least one match')

def selftest():
    for t, a, r, exp in LOCKED_GUIDE:
        out, _ = trim([guide_adapter(t, a)], r)
        assert out == exp, (t, a, r, out, exp)
    t, a, r, n, exp = LOCKED_TIMES
    out, _ = trim([guide_adapter(t, a)], r, n)
    assert out == exp
    print('guide examples OK', len(LOCKED_GUIDE) + 1)

if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'selftest'
    if cmd == 'gen': gen(sys.argv[2])
    else: selftest()
