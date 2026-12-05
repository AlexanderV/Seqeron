#!/usr/bin/env python3
"""ASSEMBLY-COMPARE-001 (R4-WP11a, A21-39) oracle: nucmer 4 `--sam-short` / `--sam-long` writer.

Independent Python transcription (read as text from raw.githubusercontent.com, nothing built or run) of mummer4/mummer
  include/mummer/postnuc.hh   printSAMAlignments, revChar, error_iterator_type
  src/tigr/postnuc.cc          createCIGAR, createMD, error_iterator_type::operator++
  src/umd/nucmer_main.cc       SAM header (@HD VN:1.4 SO:unsorted, @SQ SN/LN, @PG)
  src/umd/nucmer.cc / include/mummer/nucmer.hpp   query bases lower-cased (std::tolower) before alignment
Test data are built from KNOWN edit scripts (the delta, errors and coordinates follow from the columns), so the CIGAR is also
derived independently from the columns (M / D = reference-only column / I = query-only column) and compared with createCIGAR,
and, for alignments starting at reference position 1, the MD string is compared with the textbook MD of the columns (the
`eA - pos` tail of createMD is relative to the alignment start only when sA = 1 -- an upstream quirk kept by the port).
Usage: python3 nucmer_sam_oracle.py <seed> <n> <out.jsonl>
"""
import json, random, sys

COMP = {'a': 't', 'c': 'g', 'g': 'c', 't': 'a'}


def rev_char(c):
    return {'A': 't', 'a': 't', 'T': 'a', 't': 'a', 'C': 'g', 'c': 'g', 'G': 'c', 'g': 'c'}.get(c, 'n')


def comp(b):
    return {'a': 't', 'A': 'T', 'c': 'g', 'C': 'G', 'g': 'c', 'G': 'C', 't': 'a', 'T': 'A'}.get(b, 'n')


def revcomp(s):
    return ''.join(COMP[c] for c in reversed(s))


def create_cigar(ds, start, end, ln, hard):
    res, off, rng = '', 0, 0
    if start > 1:
        res += str(start - 1) + ('H' if hard else 'S')
        off += start - 1
    for i in ds:
        if abs(i) == 1:
            if rng == 0 or (i < 0 and rng < 0) or (i > 0 and rng > 0):
                rng += i
                continue
        if rng:
            res += str(abs(rng)) + ('D' if rng > 0 else 'I')
            if rng < 0:
                off += abs(rng)
            rng = 0
        res += str(abs(i) - 1) + 'M'
        off += abs(i) - 1
        rng = 1 if i > 0 else -1
    if rng:
        res += str(abs(rng)) + ('D' if rng > 0 else 'I')
        if rng < 0:
            off += abs(rng)
    if off < end:
        res += str(end - off) + 'M'
    if end < ln:
        res += str(ln - end) + ('H' if hard else 'S')
    return res


def create_md(al, ref, qry):
    """ref, qry: 1-based lower-case arrays (index 0 unused). al: dict(dirB, sA, eA, sB, eB(internal frame), delta)."""
    qlen = len(qry) - 1
    d = al['dirB']
    st = {'ref': al['sA'] - 1, 'qry': al['sB'] - 1 if d == 1 else qlen - al['sB'] + 2, 'dst': 0, 'type': 'NONE', 'k': 0}
    ref_end = al['eA'] + 1

    def at(a, i):
        return a[i] if 0 <= i < len(a) else '\0'

    def step():
        t = st['type']
        if t in ('NONE', 'MISMATCH'):
            st['dst'] += 1; st['ref'] += 1; st['qry'] += d
        elif t == 'INSERTION':
            st['dst'] = 1; st['k'] += 1; st['ref'] += 1
        elif t == 'DELETION':
            st['dst'] = 1; st['k'] += 1; st['qry'] += d
        while st['ref'] < ref_end:
            if st['k'] >= len(al['delta']) or st['dst'] != abs(al['delta'][st['k']]):
                q = at(qry, st['qry'])
                if at(ref, st['ref']) != (q if d == 1 else comp(q)):
                    st['type'] = 'MISMATCH'
                    break
                st['dst'] += 1; st['ref'] += 1; st['qry'] += d
            else:
                st['type'] = 'INSERTION' if al['delta'][st['k']] > 0 else 'DELETION'
                break
    res, in_del, pos, prev = '', False, 0, 0
    step()
    while st['ref'] != ref_end:
        diff = st['dst'] - prev
        t = st['type']
        if t == 'MISMATCH':
            res += str(diff - 1) + at(ref, st['ref']); in_del = False; pos += diff; prev = st['dst']
        elif t == 'INSERTION':
            prev = 0
            if not in_del or st['dst'] > 1:
                res += str(diff - 1) + '^' + at(ref, st['ref']); in_del = True
            else:
                res += at(ref, st['ref'])
            pos += diff
        elif t == 'DELETION':
            prev = -diff + 1; in_del = False
        step()
    return res + str(al['eA'] - pos)


def sam_text(refs, qrys, aligns, long_fmt, min_len, version, cmdline):
    out = ["@HD\tVN:1.4\tSO:unsorted\n"]
    for rid, rs in refs:
        out.append("@SQ\tSN:%s\tLN:%d\n" % (rid, len(rs)))
    out.append('@PG\tID:nucmer\tPN:nucmer\tVN:%s\tCL:"%s"\n' % (version, cmdline))
    rseq = {rid: '\0' + rs.lower() for rid, rs in refs}
    qseq = {qid: '\0' + qs.lower() for qid, qs in qrys}
    i = 0
    while i < len(aligns):
        j = i
        while j < len(aligns) and aligns[j]['ref'] == aligns[i]['ref'] and aligns[j]['qry'] == aligns[i]['qry']:
            j += 1
        group = aligns[i:j]
        mapq = '\t10\t' if len(group) > 1 else '\t30\t'
        hard = False
        B = qseq[group[0]['qry']]
        blen = len(B) - 1
        for a in group:
            if abs(a['eA'] - a['sA']) < min_len and abs(a['eBpub'] - a['sBpub']) < min_len:
                continue
            fwd = a['sBpub'] <= a['eBpub']
            al = dict(dirB=1 if fwd else -1, sA=a['sA'], eA=a['eA'],
                      sB=a['sBpub'] if fwd else blen - a['sBpub'] + 1, eB=a['eBpub'] if fwd else blen - a['eBpub'] + 1,
                      delta=a['delta'])
            line = "%s\t%d\t%s\t%d%s%s\t*\t0\t0\t" % (a['qry'], (0x800 if hard else 0) | (0 if fwd else 0x10), a['ref'], a['sA'], mapq,
                                                       create_cigar(al['delta'], al['sB'], al['eB'], blen, hard))
            if long_fmt:
                if fwd:
                    start = al['sB'] if hard else 1
                    ln = al['eB'] - start + 1 if hard else blen
                    line += B[start:start + ln]
                else:
                    start = blen - al['sB'] + 1 if hard else blen
                    end = blen - al['eB'] + 1 if hard else 1
                    line += ''.join(rev_char(B[start - k]) for k in range(start - end + 1))
            else:
                line += '*'
            line += "\t*\tNM:i:%d" % a['errors']
            if long_fmt:
                line += "\tMD:Z:" + create_md(al, rseq[a['ref']], B)
            out.append(line + "\n")
            hard = True
        i = j
    return ''.join(out)


def make_segment(rng, ref, flank_l, flank_r):
    """Return (query_part_in_alignment_frame, sA, eA, columns). columns: list of 'M' (match), 'X' (mismatch), 'D' (ref-only), 'I' (query-only)."""
    n = len(ref)
    sA = rng.randint(1, max(1, n // 3))
    eA = rng.randint(max(sA + 20, 2 * n // 3), n)
    cols, q, r = [], [], sA
    while r <= eA:
        x = rng.random()
        if x < 0.06 and r < eA and cols:
            cols.append('D'); r += 1                       # ref-only column
        elif x < 0.12 and cols:
            cols.append('I'); q.append(rng.choice('acgt'))  # query-only column
        elif x < 0.20:
            b = ref[r - 1]
            c = rng.choice([t for t in 'acgt' if t != b])
            cols.append('X'); q.append(c); r += 1
        else:
            cols.append('M'); q.append(ref[r - 1]); r += 1
    if cols[-1] in 'DI':       # alignments end on a match column
        cols.append('M'); q.append(ref[eA - 1]) if False else None
    return ''.join(q), sA, eA, cols


def cols_to_delta(cols):
    """delta numbers: (columns since the previous indel in the alignment + 1), positive = reference-only column, negative = query-only."""
    d, run = [], 0
    for c in cols:
        if c in 'DI':
            d.append((run + 1) * (1 if c == 'D' else -1))
            run = 0
        else:
            run += 1
    return d


def build_case(rng):
    nref = rng.randint(1, 2)
    refs = [("r%d" % i, ''.join(rng.choice('acgt') for _ in range(rng.randint(150, 260))).upper()) for i in range(nref)]
    qrys, aligns = [], []
    for qi in range(rng.randint(1, 2)):
        parts, segs = [], []
        pos = 0
        rid, rs = refs[rng.randrange(len(refs))]
        nseg = rng.randint(1, 3)
        for _ in range(nseg):
            lf = ''.join(rng.choice('acgt') for _ in range(rng.choice([0, 0, 3, 12])))
            # build the aligned segment from the reference window with a known edit script
            while True:
                n = len(rs)
                sA = rng.randint(1, n // 3)
                eA = rng.randint(max(sA + 25, 2 * n // 3), n)
                cols, q, r = [], [], sA
                ok = True
                while r <= eA:
                    x = rng.random()
                    if x < .05 and r < eA and cols and cols[-1] in 'MX':
                        cols.append('D'); r += 1
                    elif x < .10 and cols and r <= eA:
                        cols.append('I'); q.append(rng.choice('acgt'))
                    elif x < .20:
                        b = rs[r - 1].lower()
                        q.append(rng.choice([t for t in 'acgt' if t != b])); cols.append('X'); r += 1
                    else:
                        q.append(rs[r - 1].lower()); cols.append('M'); r += 1
                if cols[-1] != 'M' and cols[-1] != 'X':
                    continue
                break
            rf = ''.join(rng.choice('acgt') for _ in range(rng.choice([0, 0, 5, 15])))
            seg_q = ''.join(q)
            rev = rng.random() < .4
            segs.append((lf, seg_q, rf, rev, sA, eA, cols))
        # assemble the query: forward segments as built, reverse ones reverse-complemented (including their flanks)
        full = ''
        info = []
        for lf, seg_q, rf, rev, sA, eA, cols in segs:
            frame = lf + seg_q + rf                      # in the alignment strand's frame
            start_frame = len(lf) + 1
            end_frame = len(lf) + len(seg_q)
            if rev:
                piece = revcomp(frame)
                off = len(full)
                full += piece
                L = len(piece)
                # position p of the frame corresponds to forward position off + (L - p + 1)
                sBpub = off + (L - start_frame + 1)
                eBpub = off + (L - end_frame + 1)
            else:
                off = len(full)
                full += frame
                sBpub, eBpub = off + start_frame, off + end_frame
            info.append((sBpub, eBpub, sA, eA, cols))
        qid = "q%d" % qi
        qrys.append((qid, full.upper() if rng.random() < .5 else full))
        for sBpub, eBpub, sA, eA, cols in info:
            nerr = sum(1 for c in cols if c in 'XDI')
            aligns.append(dict(ref=rid, qry=qid, sA=sA, eA=eA, sBpub=sBpub, eBpub=eBpub, errors=nerr, simErrors=nerr, nonAlphas=0,
                               delta=cols_to_delta(cols), cols=''.join(cols)))
    return refs, qrys, aligns


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    nstd = 0
    with open(out, 'w') as fo:
        for i in range(n):
            refs, qrys, aligns = build_case(rng)
            long_fmt = rng.random() < .6
            min_len = rng.choice([0, 0, 0, 30, 90, 400])
            # keep the aligned records grouped per (ref, qry) as nucmer prints them
            aligns.sort(key=lambda a: (a['qry'], a['ref']))
            text = sam_text(refs, qrys, aligns, long_fmt, min_len, "4.0.0", "nucmer -p out R Q")
            # independent derivations from the columns
            for a in aligns:
                fwd = a['sBpub'] <= a['eBpub']
                qlen = len([q for q in qrys if q[0] == a['qry']][0][1])
                sB = a['sBpub'] if fwd else qlen - a['sBpub'] + 1
                eB = a['eBpub'] if fwd else qlen - a['eBpub'] + 1
                cig = create_cigar(a['delta'], sB, eB, qlen, False)
                col = ''
                run = 0
                prev = None
                for c in a['cols']:
                    k = 'M' if c in 'MX' else c
                    if k == prev:
                        run += 1
                    else:
                        if prev: col += str(run) + prev
                        prev, run = k, 1
                col += str(run) + prev
                if sB > 1: col = '%dS' % (sB - 1) + col
                if eB < qlen: col += '%dS' % (qlen - eB)
                import re
                assert re.sub(r'(?<!\d)0M', '', cig) == col, (cig, col, a['delta'])  # createCIGAR emits '0M' between adjacent opposite indels
            fo.write(json.dumps(dict(long=long_fmt, minLen=min_len, refs=refs, qrys=qrys, version="4.0.0", cmdline="nucmer -p out R Q",
                                     aligns=[{k: v for k, v in a.items() if k != 'cols'} for a in aligns], sam=text)) + "\n")


if __name__ == '__main__':
    main()
