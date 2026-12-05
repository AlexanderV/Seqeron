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
                 adapter_wildcards=True, read_wildcards=False, rightmost=False, force_anywhere=False, name=None):
        self.type, self.rightmost, self.indels = type_, rightmost, indels
        self.force_anywhere, self.name = force_anywhere, name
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
        if self.force_anywhere:
            flags = ANYWHERE
        if self.rightmost:
            rev = seq[::-1]
            rflags = ANYWHERE if self.force_anywhere else (BACK if self.type == 'front' else FRONT)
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

# =====================================================================================================================
# R3-WP9 extension: parser.py (notation, linked adapters, FASTA lists), adapters.py LinkedAdapter/LinkedMatch/remainder,
# modifiers.py AdapterCutter.match_and_trim (--action, --times) and ReverseComplementer (--revcomp), dnaio reverse_complement.
# Sources read as text: cutadapt src/cutadapt/{parser,adapters,modifiers,cli}.py, doc/guide.rst; marcelm/dnaio
# src/dnaio/_core.pyx + _conversions.h (NUCLEOTIDE_COMPLEMENTS).
# =====================================================================================================================
ALLOWED = {'e': 'max_error_rate', 'error_rate': 'max_errors', 'max_error_rate': 'max_errors', 'o': 'min_overlap',
           'max_errors': None, 'min_overlap': None, 'anywhere': None, 'required': None, 'optional': None,
           'indels': None, 'noindels': None, 'rightmost': None}

def parse_search_parameters(spec):
    result = {}
    for field in spec.split(';'):
        field = field.strip()
        if not field:
            continue
        key, equals, value = field.partition('=')
        key = key.strip()
        if key not in ALLOWED:
            raise KeyError("Unknown parameter '%s'" % key)
        if equals == '=' and value == '':
            raise ValueError("No value given for key '%s'" % key)
        while ALLOWED[key] is not None:
            key = ALLOWED[key]
        value = value.strip()
        if value == '':
            value = True
        else:
            try:
                value = int(value)
            except ValueError:
                value = float(value)
        if key in result:
            raise KeyError("Key '%s' specified twice" % key)
        result[key] = value
    if 'optional' in result and 'required' in result:
        raise ValueError('optional and required')
    if 'indels' in result and 'noindels' in result:
        raise ValueError('indels and noindels')
    if 'optional' in result:
        result['required'] = False
        del result['optional']
    if 'noindels' in result:
        result['indels'] = False
        del result['noindels']
    return result

def expand_braces(sequence):
    import re
    result = ''
    prev = None
    for s in re.split('([{}])', sequence):
        if s == '':
            continue
        if prev is None:
            if s == '{':
                raise ValueError('{ must be used after a character')
            if s == '}':
                raise ValueError('} cannot be used here')
            prev = s
            result += s
        elif prev == '{':
            prev = int(s)
            if not 0 <= prev <= 10000:
                raise ValueError('Value %d invalid' % prev)
        elif isinstance(prev, int):
            if s != '}':
                raise ValueError('} expected')
            result = result[:-1] + result[-1] * prev
            prev = None
        else:
            if s != '{':
                raise ValueError('Expected {')
            prev = '{'
    if isinstance(prev, int) or prev == '{':
        raise ValueError('Unterminated expression')
    return result

def parse_restrictions(spec):
    front = None
    if spec.startswith('^'):
        front = 'anchored'
        spec = spec[1:]
    if spec.upper().startswith('X'):
        if front is not None:
            raise ValueError('two front restrictions')
        front = 'noninternal'
        spec = spec.lstrip('xX')
    back = None
    if spec.endswith('$'):
        back = 'anchored'
        spec = spec[:-1]
    if spec.upper().endswith('X'):
        if back is not None:
            raise ValueError('two back restrictions')
        back = 'noninternal'
        spec = spec.rstrip('xX')
    if int(bool(front)) + int(bool(back)) > 1:
        raise ValueError('front and back restrictions')
    return front, back, spec

def parse_single(spec, adapter_type):
    """AdapterSpecification.parse -> (name, restriction, sequence, parameters, adapter_type, rightmost)"""
    assert adapter_type in ('front', 'back', 'anywhere')
    spec, _m, pspec = spec.partition(';')
    name = None
    fields = spec.split('=', 1)
    if len(fields) > 1:
        name, spec = fields
        name = name.strip()
    spec = spec.strip()
    parameters = parse_search_parameters(pspec)
    spec = expand_braces(spec)
    rightmost = parameters.pop('rightmost', False)
    if len(spec.strip('X')) == 0:
        return (name, None, spec, {}, adapter_type, False)
    front_r, back_r, spec = parse_restrictions(spec)
    if adapter_type == 'front' and back_r:
        raise ValueError('5 prime restriction')
    if adapter_type == 'back' and front_r:
        raise ValueError('3 prime restriction')
    restriction = front_r if front_r is not None else back_r
    if adapter_type == 'anywhere' and restriction is not None:
        raise ValueError('anywhere restriction')
    if 'min_overlap' in parameters and restriction == 'anchored':
        raise ValueError('min_overlap anchored')
    if parameters.get('min_overlap', 0) > len(spec):
        parameters['min_overlap'] = len(spec)
    if rightmost and (adapter_type not in ('front', 'back') or restriction is not None):
        raise ValueError('rightmost')
    return (name, restriction, spec, parameters, adapter_type, rightmost)

def class_of(adapter_type, restriction):
    if adapter_type == 'anywhere':
        return 'anywhere'
    pre = {'front': 'front', 'back': 'back'}[adapter_type]
    return {None: pre, 'anchored': 'anchored_' + pre, 'noninternal': 'noninternal_' + pre}[restriction]

class LinkedAdapter:
    def __init__(self, front, back, front_required, back_required, name):
        self.front, self.back = front, back
        self.front_required, self.back_required, self.name = front_required, back_required, name

    def match_to(self, seq):
        fm = self.front.match_to(seq)
        if self.front_required and fm is None:
            return None
        if fm is not None:
            seq = seq[fm['rstop']:]
        bm = self.back.match_to(seq)
        if bm is None and (self.back_required or fm is None):
            return None
        return dict(kind='linked', front=fm, back=bm, score=(fm['score'] if fm else 0) + (bm['score'] if bm else 0),
                    errors=(fm['errors'] if fm else 0) + (bm['errors'] if bm else 0))

def make_adapter_obj(sequence, adapter_type, restriction, rightmost, params, name, force_anywhere=False):
    t = class_of(adapter_type, restriction)
    return Adapter(sequence, t, params['max_errors'], params['min_overlap'], params['indels'],
                   params['adapter_wildcards'], params['read_wildcards'], rightmost,
                   force_anywhere and t in ('front', 'back'), name)

def make_adapter(spec, adapter_type, search, name=None):
    spec1, middle, spec2 = spec.partition('...')
    if middle == '...' and spec1 and spec2:
        if adapter_type == 'anywhere':
            raise ValueError('anywhere linked')
        fs = parse_single(spec1, 'front')
        bs = parse_single(spec2, 'back')
        if name is None:
            name = fs[0]
        fa, ba = fs[1] is not None, bs[1] is not None
        fp = dict(search); fp.update(fs[3])
        bp = dict(search); bp.update(bs[3])
        if adapter_type == 'front':
            fr, br = True, True
        else:
            fr, br = fa, ba
        fr = fp.pop('required', fr)
        br = bp.pop('required', br)
        if fp.pop('anywhere', None) is not None or bp.pop('anywhere', None) is not None:
            raise TypeError('anywhere in linked')
        front = make_adapter_obj(fs[2], 'front', fs[1], fs[5], fp, 'linked_front')
        back = make_adapter_obj(bs[2], 'back', bs[1], bs[5], bp, 'linked_back')
        return LinkedAdapter(front, back, bool(fr), bool(br), name)
    if middle == '...':
        if adapter_type == 'anywhere':
            raise ValueError('No ellipsis in anywhere adapters')
        if not spec1:
            if adapter_type == 'back':
                spec = spec2
            else:
                raise ValueError('Invalid adapter specification')
        elif not spec2:
            if adapter_type == 'back':
                adapter_type = 'front'
            spec = spec1
        else:
            raise ValueError('Expected either spec1 or spec2')
    else:
        spec = spec1
    aspec = parse_single(spec, adapter_type)
    force_any = bool(aspec[3].pop('anywhere', False)) and class_of(aspec[4], aspec[1]) in ('front', 'back')
    if 'required' in aspec[3]:
        raise ValueError('required only within linked adapters')
    params = dict(search); params.update(aspec[3])
    return make_adapter_obj(aspec[2], aspec[4], aspec[1], aspec[5], params, aspec[0] if name is None else name, force_any)

def read_fasta(text):
    recs = []
    name = None; seq = None
    for line in text.split('\n'):
        line = line.rstrip('\r')
        if line.startswith('>'):
            if seq is not None:
                recs.append((name, ''.join(seq)))
            h = line[1:].split(None, 1)
            name = h[0] if h else None
            seq = []
        elif line:
            if seq is None:
                raise ValueError('FASTA must start with >')
            seq.append(line.strip())
    if seq is not None:
        recs.append((name, ''.join(seq)))
    return recs

def make_adapters(option, spec, search, files):
    """make_adapters_from_one_specification; option in {'back','front','anywhere'}"""
    if spec.startswith(('file:', '^file:', 'file$:')):
        pre = suf = ''
        if spec.startswith('^'):
            spec = spec[1:]; pre = '^'
        elif spec.startswith('file$:'):
            spec = 'file:' + spec[6:]; suf = '$'
        path, _, pspec = spec[5:].partition(';')
        params = dict(search)
        fp = parse_search_parameters(pspec)
        assert 'anywhere' not in fp and 'rightmost' not in fp
        params.update(fp)
        return [make_adapter(pre + s + suf, option, params, name=n) for n, s in read_fasta(files[path])]
    return [make_adapter(spec, option, search)]

# ---- dnaio reverse complement (NUCLEOTIDE_COMPLEMENTS) -----------------------------------------------------------------
_RC = {}
for _a, _b in zip('ABCDGHKMRTUVY', 'TVGHCDMKYAABR'):
    _RC[_a] = _b; _RC[_a.lower()] = _b.lower()
def revcomp(s):
    return ''.join(_RC.get(c, c) for c in reversed(s))

# ---- adapters.py remainder / matches -----------------------------------------------------------------------------------
def remainder_interval(m, n):
    """interval of the read (length n) that remains after trimming match m"""
    if m.get('kind') == 'linked':
        ms = [x for x in (m['front'], m['back']) if x is not None]
        return remainder(ms, n)
    return (m['rstop'], n) if m['remove'] == 'before' else (0, m['rstart'])

def remainder(matches, n):
    start = 0
    cur = n
    for m in matches:
        ms, me = remainder_interval(m, cur)
        start += ms
        cur = me - ms  # only used for the next (dependent) match; matches of a linked pair are sequential
        last = (ms, me)
    return (start, start + (last[1] - last[0]))

def retained_interval(m, n):
    if m.get('kind') == 'linked':
        f, b = m['front'], m['back']
        if f:
            start = f['rstart']; offset = f['rstop']
        else:
            start = offset = 0
        end = b['rstop'] + offset if b else n
        return (start, end)
    return (m['rstart'], n) if m['remove'] == 'before' else (0, m['rstop'])

def trimmed(m, seq):
    if m.get('kind') == 'linked':
        if m['front']:
            seq = trimmed(m['front'], seq)
        if m['back']:
            seq = trimmed(m['back'], seq)
        return seq
    return seq[m['rstop']:] if m['remove'] == 'before' else seq[:m['rstart']]

def best_of(adapters, seq):
    best = None
    for idx, ad in enumerate(adapters):
        m = ad.match_to(seq)
        if m is None:
            continue
        if m.get('kind') != 'linked':
            m['kind'] = 'single'
        m['adapter'] = idx
        if best is None or m['score'] > best['score'] or (m['score'] == best['score'] and m['errors'] < best['errors']):
            best = m
    return best

def match_and_trim(adapters, read, times, action):
    """AdapterCutter.match_and_trim; action in trim/retain/mask/lowercase/crop/None"""
    if action in ('retain', 'crop') and times > 1:
        raise ValueError('retain and crop cannot be combined with times > 1')
    matches = []
    if action == 'lowercase':
        read = read.upper()
    cur = read
    for _ in range(times):
        m = best_of(adapters, cur)
        if m is None:
            break
        matches.append(m)
        cur = trimmed(m, cur)
    if not matches:
        return cur, []
    n = len(read)
    if action == 'trim':
        out = cur
    elif action == 'retain':
        a, b = retained_interval(matches[-1], n)
        out = read[a:b]
    elif action == 'mask':
        a, b = remainder(matches, n)
        out = 'N' * a + read[a:b] + 'N' * (n - b)
    elif action == 'lowercase':
        a, b = remainder(matches, n)
        out = read[:a].lower() + read[a:b].upper() + read[b:].lower()
    elif action == 'crop':
        m = matches[-1]
        if m.get('kind') == 'linked':
            raise AttributeError("LinkedMatch has no rstart")
        out = read[m['rstart']:m['rstop']]
    elif action is None:
        out = read
    else:
        raise ValueError(action)
    return out, matches

def run_case(adapters, read, times, action, rc):
    f_out, f_m = match_and_trim(adapters, read, times, action)
    if not rc:
        return f_out, f_m, False
    r_out, r_m = match_and_trim(adapters, revcomp(read), times, action)
    use = sum(m['score'] for m in r_m) > sum(m['score'] for m in f_m)
    return (r_out, r_m, True) if use else (f_out, f_m, False)

def dump_match(m):
    d = dict(adapter=m['adapter'], score=m['score'], errors=m['errors'])
    if m.get('kind') == 'linked':
        d['type'] = 'linked'
        d['parts'] = [dict(rstart=p['rstart'], rstop=p['rstop'], astart=p['astart'], astop=p['astop'], score=p['score'], errors=p['errors'])
                      for p in (m['front'], m['back']) if p is not None]
        d['nfront'] = 1 if m['front'] else 0
    else:
        d.update(type='single', rstart=m['rstart'], rstop=m['rstop'], astart=m['astart'], astop=m['astop'])
    return d

# ---- locked values printed in doc/guide.rst "Linked adapters" (run with -N: FIRST/SECOND are not DNA) ------------------------
# NOTE: the guide's literal adapter 'FIRST' contains an I, which cutadapt turns into N (SingleAdapter.__init__), so with -N the literal example
# does not match; the locked reads therefore use 'FARST' (I -> A), everything else is verbatim.
LOCKED_LINKED_READS = ['FARSTmysequenceSECONDextrabases', 'FARSTmysequenceSEC', 'FARSTmyseque', 'anotherreadSECOND']
LOCKED_LINKED = ['mysequence', 'mysequence', 'myseque', 'anotherreadSECOND']

def default_search(opts):
    return dict(max_errors=opts['errorRate'], min_overlap=opts['minOverlap'], indels=opts['indels'],
                adapter_wildcards=opts['adapterWildcards'], read_wildcards=opts['readWildcards'])

def build(specs, files, opts):
    out = []
    for option, text in specs:
        out.extend(make_adapters(option, text, default_search(opts), files))
    return out

def selftest2():
    opts = dict(errorRate=0.1, minOverlap=3, indels=True, adapterWildcards=False, readWildcards=False)
    ads = build([('back', '^FARST...SECOND')], {}, opts)
    got = [run_case(ads, r, 1, 'trim', False)[0] for r in LOCKED_LINKED_READS]
    assert got == LOCKED_LINKED, got
    # --action semantics described in guide.rst "--action changes what is done": 5'/3' trim, retain, mask, lowercase, crop, none
    ad = build([('back', 'ADAPTER')], {}, opts)
    r = 'mysequenceADAPTERsomething'
    assert run_case(ad, r, 1, 'trim', False)[0] == 'mysequence'
    assert run_case(ad, r, 1, 'retain', False)[0] == 'mysequenceADAPTER'
    assert run_case(ad, r, 1, 'mask', False)[0] == 'mysequence' + 'N' * 16
    assert run_case(ad, r, 1, 'lowercase', False)[0] == 'MYSEQUENCEadaptersomething'
    assert run_case(ad, r, 1, 'crop', False)[0] == 'ADAPTER'
    assert run_case(ad, r, 1, None, False)[0] == r
    # 5' adapter: preceding sequence and adapter removed; retain keeps the adapter
    fr = build([('front', 'ADAPTER')], {}, opts)
    assert run_case(fr, 'somethingADAPTERmysequence', 1, 'trim', False)[0] == 'mysequence'
    assert run_case(fr, 'somethingADAPTERmysequence', 1, 'retain', False)[0] == 'ADAPTERmysequence'
    # linked retain keeps both adapters, linked trim keeps only the sequence between them
    lk = build([('back', '^FARST...SECOND')], {}, opts)
    assert run_case(lk, 'FARSTmysequenceSECONDextrabases', 1, 'retain', False)[0] == 'FARSTmysequenceSECOND'
    # revcomp: reverse complement is searched when it matches better, IUPAC-aware, case kept
    assert revcomp('ACGTRYacgtry') == 'ryacgtRYACGT'
    print('R3-WP9 examples OK')

def gen2(path, n=520, seed=20261205):
    rng = random.Random(seed)
    rows = []
    comp = {'R': 'AG', 'Y': 'CT', 'S': 'GC', 'W': 'AT', 'K': 'GT', 'M': 'AC', 'B': 'CGT', 'D': 'AGT', 'H': 'ACT', 'V': 'ACG', 'N': 'ACGT'}
    def concrete(seq):
        return ''.join(rng.choice(comp[c]) if c in comp else (c if c in 'ACGT' else rng.choice('ACGT')) for c in seq)
    def rseq(lo=6, hi=18, iupac=False):
        b = ''.join(rng.choice('ACGT') for _ in range(rng.randint(lo, hi)))
        if iupac and rng.random() < 0.3:
            b = ''.join(rng.choice('RYSWKMBDHVN') if rng.random() < 0.25 else c for c in b)
        return b
    def flank(m=25):
        return ''.join(rng.choice('ACGT') for _ in range(rng.randint(0, m)))
    def noisy(s, k):
        return mutate(rng, s, k)
    def params(allow_min=True, anchored=False, linked_part=False):
        ps = []
        if rng.random() < 0.25: ps.append(rng.choice(['e=0.2', 'e=0.05', 'max_errors=1', 'error_rate=0.15', 'max_error_rate=2']))
        if allow_min and not anchored and rng.random() < 0.2: ps.append(rng.choice(['o=1', 'min_overlap=5', 'min_overlap=100']))
        if rng.random() < 0.12: ps.append(rng.choice(['noindels', 'indels']))
        if linked_part and rng.random() < 0.3: ps.append(rng.choice(['required', 'optional']))
        return (';' + ';'.join(ps)) if ps else ''
    case_no = 0
    while len(rows) < n:
        case_no += 1
        opts = dict(errorRate=rng.choice([0.1, 0.1, 0.15, 0.2]), minOverlap=rng.choice([3, 3, 3, 1, 5]),
                    indels=rng.random() > 0.15, adapterWildcards=rng.random() > 0.1, readWildcards=rng.random() < 0.15)
        times = rng.choice([1, 1, 1, 2, 3])
        action = rng.choice(['trim', 'trim', 'retain', 'mask', 'lowercase', 'crop', None])
        if action in ('retain', 'crop'):
            times = 1
        rc = rng.random() < 0.4
        files = {}
        specs = []
        a5, a3 = rseq(8, 16, True), rseq(8, 16, True)
        kind = rng.random()
        nspec = 1 if kind < 0.7 else rng.choice([2, 3])
        for i in range(nspec):
            r = rng.random()
            if r < 0.4:  # linked
                opt = rng.choice(['back', 'back', 'front'])
                s1 = rng.choice(['', '^', 'X']) if rng.random() < 0.7 else ''
                s3 = rng.choice(['', '$', 'X']) if rng.random() < 0.6 else ''
                if opt == 'front' and rng.random() < 0.3:
                    s1 = ''
                nm = rng.choice(['', '', 'nm=']) if i == 0 else ''
                t1 = nm + (s1 + a5 if s1 != 'X' else 'X' + a5) + params(True, s1 == '^', True)
                t3 = (a3 + s3) + params(True, s3 == '$', True)
                specs.append((opt, t1 + '...' + t3))
            elif r < 0.65:
                opt = rng.choice(['back', 'front', 'anywhere'])
                seq = rng.choice([a5, a3, rseq(6, 14)])
                pre = suf = ''
                if opt == 'back': suf = rng.choice(['', '', 'X', '$'])
                elif opt == 'front': pre = rng.choice(['', '', 'X', '^'])
                p = params(True, pre == '^' or suf == '$')
                if opt in ('back', 'front') and rng.random() < 0.1 and pre == suf == '': p += ';anywhere'
                if opt in ('back', 'front') and rng.random() < 0.1 and pre == suf == '' and ';anywhere' not in p: p += ';rightmost'
                nm = 'ad%d=' % i if rng.random() < 0.3 else ''
                specs.append((opt, nm + pre + seq + suf + p))
            elif r < 0.75:
                opt = rng.choice(['back', 'front'])
                tail = '...' if rng.random() < 0.5 else ''
                specs.append((opt, (a5 + '...') if opt == 'front' else ('...' + a3) if not tail else (a5 + '...')))
            elif r < 0.88:  # FASTA list
                nrec = rng.randint(1, 3)
                recs = []
                for j in range(nrec):
                    sq = rseq(6, 14, True)
                    if rng.random() < 0.2: sq += ';min_overlap=4' if rng.random() < 0.5 else ';noindels'
                    recs.append('>seq%d desc\n%s' % (j, sq))
                fname = 'f%d.fa' % i
                files[fname] = '\n'.join(recs) + '\n'
                opt = rng.choice(['back', 'front'])
                mod = ''
                if opt == 'front' and rng.random() < 0.3: mod = '^'
                fs = mod + 'file:' + fname
                if opt == 'back' and rng.random() < 0.3: fs = 'file$:' + fname
                if rng.random() < 0.4 and not mod and not fs.startswith('file$'):
                    fs += ';' + rng.choice(['o=3;noindels', 'e=0.2', 'min_overlap=2'])
                    if mod == '^' or fs.startswith('file$'): pass
                specs.append((opt, fs))
            else:  # X{n} braces
                opt = rng.choice(['back', 'front'])
                specs.append((opt, rng.choice(['N{3}', 'A{6}', 'ACG{4}T', 'CT{5}']) + (rng.choice(['', ';e=0.2']))))
        # read: linked structure with flanks
        if rng.random() < 0.8:
            body = flank(30)
            inst5, inst3 = noisy(concrete(a5), rng.choice([0, 0, 1])), noisy(concrete(a3), rng.choice([0, 0, 1]))
            m = rng.randrange(6)
            if m == 0: read = inst5 + body + inst3 + flank(10)
            elif m == 1: read = flank(10) + inst5 + body + inst3
            elif m == 2: read = inst5 + body + inst3[:rng.randint(1, len(inst3))]
            elif m == 3: read = inst5[rng.randint(0, len(inst5) - 1):] + body + inst3
            elif m == 4: read = body + inst3 + flank(5)
            else: read = inst5 + body
        else:
            read = flank(40)
        if rc and rng.random() < 0.5:
            read = revcomp(read)
        if rng.random() < 0.15: read = read.lower()
        if rng.random() < 0.2: read = ''.join('N' if rng.random() < 0.05 else c for c in read)
        if rng.random() < 0.08 and read:
            read = ''.join(rng.choice('RYSWKMBDHVN') if rng.random() < 0.05 else c for c in read)
        try:
            ads = build(specs, files, opts)
            out, matches, used = run_case(ads, read, times, action, rc)
            row = dict(read=read, specs=[dict(option=o, text=t) for o, t in specs], files=files, options=dict(opts, times=times, action=action or 'none', revcomp=rc),
                       sequence=out, reverseComplemented=used, matches=[dump_match(m) for m in matches])
        except (ValueError, KeyError, TypeError, AttributeError, AssertionError, IndexError) as e:
            if rng.random() < 0.12 and len(rows) > 5:  # keep a share of rejected inputs: the C# side must throw as well
                rows.append(dict(read=read, specs=[dict(option=o, text=t) for o, t in specs], files=files,
                                 options=dict(opts, times=times, action=action or 'none', revcomp=rc), error=type(e).__name__))
            continue
        rows.append(row)
    with open(path, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print('wrote', len(rows), 'cases;', sum(1 for r in rows if r.get('matches')), 'with a match;', sum(1 for r in rows if r.get('error')), 'rejected;',
          sum(1 for r in rows if r.get('reverseComplemented')), 'reverse-complemented;',
          sum(1 for r in rows if any(m['type'] == 'linked' for m in r.get('matches', []))), 'with a linked match')


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'selftest'
    if cmd == 'gen': gen(sys.argv[2])
    elif cmd == 'gen2': gen2(sys.argv[2])
    else:
        selftest()
        selftest2()
