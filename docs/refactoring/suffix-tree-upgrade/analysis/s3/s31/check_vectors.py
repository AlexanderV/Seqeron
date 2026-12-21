#!/usr/bin/env python3
"""S3.1: an independent re-computation of the golden vectors from DEFINITIONS.md alone (Python, no C# code, no library). It reads vectors/*.jsonl, recomputes the expected output of every case and compares.
usage: python3 check_vectors.py [vectors directory]      exit 0: every case equal; 1: a difference (the first ones are printed)"""
import json
import os
import sys

DNA_PAIRS = 'AT CG RY KM BV DH SS WW NN'.split()
RNA_PAIRS = 'AU CG RY KM BV DH SS WW NN'.split()


def table(pairs):
    t = {}
    for a, b in pairs:
        t[a] = b
        t[b] = a
    return t


TABLES = {'dna': table(DNA_PAIRS), 'rna': table(RNA_PAIRS)}


def occ(text, pat):
    if pat == '':
        return list(range(len(text)))  # the convention of DEFINITIONS.md section 0: the empty string occurs at 0 .. n - 1
    return [i for i in range(len(text) - len(pat) + 1) if text.startswith(pat, i)]


def rc(s, alpha):
    t = TABLES[alpha]
    for i, c in enumerate(s):
        if c not in t:
            return None, (c, i)
    return ''.join(t[c] for c in reversed(s)), None


def ms(text, query):
    out = []
    for i in range(len(query)):
        best = 0
        for r in range(len(text)):
            k = 0
            while r + k < len(text) and i + k < len(query) and text[r + k] == query[i + k]:
                k += 1
            best = max(best, k)
        pos = [r for r in range(len(text)) if best > 0 and text.startswith(query[i:i + best], r)]
        out.append((best, len(pos), pos))
    return out


def smem(text, query, mn):
    n = len(query)
    f = {(i, j) for i in range(n) for j in range(i + 1, n + 1) if query[i:j] in text}
    res = []
    for (i, j) in sorted(f):
        if j - i >= mn and not any((a, b) != (i, j) and a <= i and j <= b for (a, b) in f):
            res.append((i, j - i, len(occ(text, query[i:j])), occ(text, query[i:j])))
    return res


def mems(text, query, mn):
    res = []
    for q in range(len(query)):
        for r in range(len(text)):
            if text[r] != query[q] or (r > 0 and q > 0 and text[r - 1] == query[q - 1]):
                continue
            k = 1
            while r + k < len(text) and q + k < len(query) and text[r + k] == query[q + k]:
                k += 1
            if k >= mn:
                res.append((r, q, k))
    return res


def mums(text, query, mn, both):
    res = []
    for (r, q, k) in mems(text, query, mn):
        w = query[q:q + k]
        if len(occ(text, w)) == 1 and (not both or len(occ(query, w)) == 1):
            res.append((r, q, k))
    return res


def layout(docs, sep):
    text = (sep or '').join(docs)
    starts, p = [], 0
    for d in docs:
        starts.append(p)
        p += len(d) + (1 if sep else 0)
    return text, starts, [len(d) for d in docs]


def doc_of(starts, lens, p):
    for k in range(len(starts)):
        if starts[k] <= p < starts[k] + lens[k]:
            return [k, p - starts[k]]
    return None


def hits(docs, pat, alpha):
    fwd = [[k, o] for k, d in enumerate(docs) for o in occ(d, pat)]
    r, _ = rc(pat, alpha)
    rev = [[k, o, len(d) - (o + len(pat))] for k, d in enumerate(docs) for o in occ(d, r)] if r is not None else None
    return fwd, rev


def kcommon(docs):
    subs = {}
    for d in docs:
        for s in {d[i:j] for i in range(len(d)) for j in range(i + 1, len(d) + 1)}:
            subs[s] = subs.get(s, 0) + 1
    lens, sets = [], []
    for q in range(1, len(docs) + 1):
        best = max([len(s) for s, c in subs.items() if c >= q], default=0)
        lens.append(best)
        sets.append(sorted(s for s, c in subs.items() if c >= q and len(s) == best) if best else [])
    return lens, sets


def check(name, rec):
    if rec['id'] == 'format':
        return None
    if name == 'ms.jsonl':
        r = ms(rec['text'], rec['query'])
        return [x[0] for x in r] == rec['ms'] and [x[1] for x in r] == rec['count'] and [x[2] for x in r] == rec['positions']
    if name == 'smem.jsonl':
        return [list(x) for x in smem(rec['text'], rec['query'], rec['min'])] == rec['smem']
    if name == 'complement.jsonl':
        if 'complement' in rec:
            return TABLES[rec['alphabet']] == rec['complement']
        r, bad = rc(rec['string'], rec['alphabet'])
        return rec.get('rc') == r if bad is None else (rec['error'] == 'no_complement' and [rec['letter'], rec['index']] == [bad[0], bad[1]])
    if name == 'strand.jsonl':
        t, p, a = rec['text'], rec['pattern'], rec['alphabet']
        if occ(t, p) != rec['forward']:
            return False
        r, bad = rc(p, a)
        if bad is not None:
            return rec['error'] == 'no_complement' and [rec['letter'], rec['index']] == [bad[0], bad[1]]
        rev = occ(t, r)
        return (rev == rec['reverse'] and [len(t) - (x + len(p)) for x in rev] == rec['reverse_strand']
                and rec['count'] == {'forward': len(rec['forward']), 'reverse': len(rev), 'both': len(rec['forward']) + len(rev)} and rec['palindrome'] == (r == p))
    if name == 'strand_matches.jsonl':
        t, q, mn, a = rec['text'], rec['query'], rec['min'], rec['alphabet']
        r, bad = rc(q, a)
        if bad is not None:
            return rec['error'] == 'no_complement' and [rec['letter'], rec['index']] == [bad[0], bad[1]]
        for key, fn in (('mem', lambda s: mems(t, s, mn)), ('mum_both', lambda s: mums(t, s, mn, True)), ('mum_reference', lambda s: mums(t, s, mn, False))):
            fwd = [list(x) for x in fn(q)]
            rev = [[x, y, z, len(q) - (y + z)] for (x, y, z) in fn(r)]
            if rec[key] != {'forward': fwd, 'reverse': rev}:
                return False
        return True
    if name == 'collection_map.jsonl':
        if 'error' in rec:
            k = next(i for i, d in enumerate(rec['documents']) if rec['separator'] in d)
            return rec['error'] == 'separator_in_document' and rec['document'] == k and rec['offset'] == rec['documents'][k].index(rec['separator'])
        text, starts, lens = layout(rec['documents'], rec['separator'])
        return (text == rec['text'] and starts == rec['starts'] and lens == rec['lengths'] and [doc_of(starts, lens, p) for p in range(len(text))] == rec['document_of'])
    if name == 'collection_hits.jsonl':
        docs, pat = rec['documents'], rec['pattern']
        if 'error' in rec:
            if rec['error'] == 'separator_in_pattern':
                return '#' in pat
            if rec['error'] == 'empty_pattern':
                return pat == ''
            fwd, _ = hits(docs, pat, 'dna')
            r, bad = rc(pat, 'dna')
            return bad is not None and fwd == rec['forward'] and [rec['letter'], rec['index']] == [bad[0], bad[1]]
        fwd, rev = hits(docs, pat, 'dna')
        both = sorted({h[0] for h in fwd} | {h[0] for h in rev})
        return (fwd == rec['forward'] and rev == rec['reverse'] and rec['listing'] == {'forward': sorted({h[0] for h in fwd}), 'reverse': sorted({h[0] for h in rev}), 'both': both}
                and rec['count_documents'] == {'forward': len({h[0] for h in fwd}), 'reverse': len({h[0] for h in rev}), 'both': len(both)})
    if name == 'collection_border.jsonl':
        docs = rec['documents']
        text, starts, lens = layout(docs, None)
        if text != rec['text'] or starts != rec['starts'] or lens != rec['lengths']:
            return False
        for e in rec['patterns']:
            p = e['pattern']
            unf = occ(text, p)
            kept = []
            for x in unf:
                d = doc_of(starts, lens, x)
                if d is not None and d[1] + len(p) <= lens[d[0]]:
                    kept.append((x, d))
            if e['unfiltered'] != unf or e['count'] != len(kept) or e['locate'] != [k[0] for k in kept] or e['hits'] != [k[1] for k in kept]:
                return False
        return True
    if name == 'collection_kcommon.jsonl':
        lens, sets = kcommon(rec['documents'])
        return lens == rec['lengths'] and sets == rec['substrings']
    raise SystemExit('unknown file ' + name)


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'vectors')
    total = bad = 0
    for name in sorted(os.listdir(root)):
        if not name.endswith('.jsonl'):
            continue
        n = b = 0
        for line in open(os.path.join(root, name), encoding='ascii'):
            rec = json.loads(line)
            ok = check(name, rec)
            if ok is None:
                continue
            n += 1
            if not ok:
                b += 1
                if b <= 3:
                    print('DIFFERENT', name, rec['id'])
        print(f'{name}: {n} cases, {b} different')
        total += n
        bad += b
    print(f'{total} cases, {bad} different')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
