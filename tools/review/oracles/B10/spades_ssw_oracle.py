#!/usr/bin/env python3
"""Transcription of the striped Smith-Waterman library bundled with SPAdes (assembler/ext/src/ssw/ssw.c + ssw_cpp.cpp, tag v3.15.5; MIT licence, M. Zhao, Boston College) as used by `SWOverlapAnalyzer`
(path_extend/overlap_analysis.hpp): match 1, mismatch 3, gap open 4, gap extend 3, `Filter()` defaults (begin positions and cigar reported).  The SIMD forward / reverse passes are replaced by their
scalar equivalent (the score matrix of `sw_sse2_*` is the Gotoh matrix with E taken before the lazy-F correction; with a mismatch cost below two gap opens the two coincide), keeping the reported
coordinates of the reference: end_ref = first column with the maximum, end_read = smallest row of that column with the maximum; the reverse pass stops at the first column whose maximum equals the score;
`banded_sw` (traceback with doubling band) is transcribed literally.  `align(query, ref)` -> dict(score, query_begin, query_end, ref_begin, ref_end, matches) or None."""

MATCH, MISMATCH, GAP_O, GAP_E = 1, 3, 4, 3


def _score(a, b):
    if a == 'N' or b == 'N':
        return 0
    return MATCH if a == b else -MISMATCH


def _forward(read, ref, ref_dir, terminate):
    """Local DP of `read` against `ref` columns visited in ref_dir order; returns (max, end_col, end_row)."""
    m, n = len(read), len(ref)
    H_prev = [0] * (m + 1)
    E = [0] * (m + 1)   # E[i]: gap in direction of columns (horizontal), kept per row
    best, end_ref, end_read = 0, -1, m - 1
    cols = range(n) if ref_dir == 0 else range(n - 1, -1, -1)
    for c in cols:
        H = [0] * (m + 1)
        F = 0
        colmax = 0
        for i in range(1, m + 1):
            e = max(E[i] - GAP_E, H_prev[i] - GAP_O)
            e = max(e, 0)
            E[i] = e
            h = H_prev[i - 1] + _score(read[i - 1], ref[c])
            h = max(h, e, F, 0)
            H[i] = h
            f_open = H[i] - GAP_O
            F = max(F - GAP_E, f_open, 0)
            if h > colmax:
                colmax = h
        # lazy-F: corrected H values (cells whose value is raised by a vertical gap) feed the maximum / the end row but not E (as in the reference)
        if colmax > best:
            best = colmax
            end_ref = c
            end_read = m - 1
            for i in range(1, m + 1):
                if H[i] == best and i - 1 < end_read:
                    end_read = i - 1
        H_prev = H
        if colmax == terminate:
            break
    return best, end_ref, end_read


def _banded(ref, read, score, go, ge, bw):
    """banded_sw: returns the list of (op, length) of the traceback."""
    ref_len, read_len = len(ref), len(read)

    def sc(i, j):
        return _score(ref[j], read[i])
    s1 = 8
    h_b, e_b, h_c = [0] * 8, [0] * 8, [0] * 8
    s2 = 1024
    direction = [0] * s2
    while True:
        width, width_d = bw * 2 + 3, bw * 2 + 1
        while width >= s1:
            s1 += 1
            r = s1 - 1
            r |= r >> 1; r |= r >> 2; r |= r >> 4; r |= r >> 8; r |= r >> 16
            s1 = r + 1
            h_b += [0] * (s1 - len(h_b)); e_b += [0] * (s1 - len(e_b)); h_c += [0] * (s1 - len(h_c))
        while width_d * read_len * 3 >= s2:
            s2 += 1
            r = s2 - 1
            r |= r >> 1; r |= r >> 2; r |= r >> 4; r |= r >> 8; r |= r >> 16
            s2 = r + 1
            direction += [0] * (s2 - len(direction))
        for j in range(1, width - 1):
            h_b[j] = 0
        mx = 0
        for i in range(read_len):
            beg, end = 0, ref_len - 1
            beg = max(beg, i - bw)
            end = min(end, i + bw)
            edge = end + 1 if end + 1 < width - 1 else width - 1
            f = 0
            h_b[0] = e_b[0] = h_b[edge] = e_b[edge] = h_c[0] = 0
            base = width_d * i * 3
            u = 0
            for j in range(beg, end + 1):
                x = max(i - bw, 0)
                u = j - x + 1
                x1 = max(i - 1 - bw, 0)
                e = j - x1 + 1
                b = j - x + 1 - 1
                d = j - x1 + 1 - 1
                x2 = j - x
                de, df, dh = x2 * 3 + 0, x2 * 3 + 1, x2 * 3 + 2
                temp1 = -go if i == 0 else h_b[e] - go
                temp2 = -ge if i == 0 else e_b[e] - ge
                e_b[u] = temp1 if temp1 > temp2 else temp2
                direction[base + de] = 3 if temp1 > temp2 else 2
                temp1 = h_c[b] - go
                temp2 = f - ge
                f = temp1 if temp1 > temp2 else temp2
                direction[base + df] = 5 if temp1 > temp2 else 4
                e1 = e_b[u] if e_b[u] > 0 else 0
                f1 = f if f > 0 else 0
                temp1 = e1 if e1 > f1 else f1
                temp2 = h_b[d] + sc(i, j)
                h_c[u] = temp1 if temp1 > temp2 else temp2
                if h_c[u] > mx:
                    mx = h_c[u]
                if temp1 <= temp2:
                    direction[base + dh] = 1
                else:
                    direction[base + dh] = direction[base + de] if e1 > f1 else direction[base + df]
            for j in range(1, u + 1):
                h_b[j] = h_c[j]
        bw *= 2
        if not mx < score:
            break
    bw //= 2
    i, j = read_len - 1, ref_len - 1
    e = 0
    l = 0
    op = prev = 'M'
    temp2 = 2
    cig = []
    line = (read_len - 1) * width_d * 3
    while i > 0:
        x = max(i - bw, 0)
        t = (j - x) * 3 + temp2
        d = direction[line + t]
        if d == 1:
            i -= 1; j -= 1; temp2 = 2; line -= width_d * 3; op = 'M'
        elif d == 2:
            i -= 1; temp2 = 0; line -= width_d * 3; op = 'I'
        elif d == 3:
            i -= 1; temp2 = 2; line -= width_d * 3; op = 'I'
        elif d == 4:
            j -= 1; temp2 = 1; op = 'D'
        elif d == 5:
            j -= 1; temp2 = 2; op = 'D'
        else:
            raise AssertionError('trace back error')
        if op == prev:
            e += 1
        else:
            cig.append((prev, e))
            prev = op
            e = 1
    if op == 'M':
        cig.append((op, e + 1))
    else:
        cig.append((op, e))
        cig.append(('M', 1))
    cig.reverse()
    return cig


def align(query, ref):
    if not query or not ref:
        return None
    score, end_ref, end_read = _forward(query, ref, 0, -1)
    if score <= 0 or end_ref < 0:
        return None
    rq = query[:end_read + 1][::-1]
    rscore, rend_ref, rend_read = _forward(rq, ref[:end_ref + 1], 1, score)
    ref_begin = rend_ref
    query_begin = end_read - rend_read
    ref_len = end_ref - ref_begin + 1
    read_len = end_read - query_begin + 1
    bw = abs(ref_len - read_len) + 1
    cig = _banded(ref[ref_begin:end_ref + 1], query[query_begin:end_read + 1], score, GAP_O, GAP_E, bw)
    qi, ri, matches = query_begin, ref_begin, 0
    for op, ln in cig:
        if op == 'M':
            for _ in range(ln):
                if query[qi] == ref[ri]:
                    matches += 1
                qi += 1
                ri += 1
        elif op == 'I':
            qi += ln
        elif op == 'D':
            ri += ln
    return dict(score=score, query_begin=query_begin, query_end=end_read, ref_begin=ref_begin, ref_end=end_ref, matches=matches, cigar=cig)


def gen(outp, seed=14, n=400):
    """`gen OUT.jsonl [seed] [n]`: random query / reference pairs (planted overlaps with substitutions and indels, repeats, unrelated pairs) with the alignment of the transcription."""
    import json, random
    rng = random.Random(seed)

    def rs(k, alpha='ACGT'):
        return ''.join(rng.choice(alpha) for _ in range(k))

    def mutate(s, rate):
        out = []
        for c in s:
            r = rng.random()
            if r < rate * 0.6:
                out.append(rng.choice('ACGT'.replace(c, '')))
            elif r < rate * 0.8:
                continue
            elif r < rate:
                out.append(c)
                out.append(rng.choice('ACGT'))
            else:
                out.append(c)
        return ''.join(out)
    rows = []
    for i in range(n):
        kind = rng.choice(['overlap', 'overlap', 'overlap', 'random', 'repeat', 'short'])
        if kind == 'overlap':
            ov = rng.randint(8, 90)
            core = rs(ov)
            q = rs(rng.randint(0, 60)) + core
            r = mutate(core, rng.choice([0.0, 0.02, 0.05, 0.1])) + rs(rng.randint(0, 60))
        elif kind == 'random':
            q, r = rs(rng.randint(10, 100)), rs(rng.randint(10, 100))
        elif kind == 'repeat':
            unit = rs(rng.randint(1, 4))
            q = rs(rng.randint(0, 20)) + unit * rng.randint(3, 20)
            r = unit * rng.randint(3, 20) + rs(rng.randint(0, 20))
        else:
            q, r = rs(rng.randint(1, 12)), rs(rng.randint(1, 12))
        a = align(q, r)
        rows.append(dict(id=i, query=q, ref=r, expected=a and {k: a[k] for k in ('score', 'query_begin', 'query_end', 'ref_begin', 'ref_end', 'matches')}))
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')
    print('rows', len(rows), 'aligned', sum(1 for r in rows if r['expected']))


if __name__ == '__main__':
    import sys
    if sys.argv[1] == 'gen':
        gen(sys.argv[2], *(int(x) for x in sys.argv[3:]))
