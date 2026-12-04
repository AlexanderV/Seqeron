#!/usr/bin/env python3
"""Independent Python port of the QUAST (ablab/quast master) reference-based contig analysis used to
cross-check GenomeAssemblyAnalyzer.AnalyzeAlignments (B10 R1-WP26, A14-1).

Ported (logic only, no QUAST import / no execution of downloaded code) from:
  quast_libs/ca_utils/analyze_contigs.py      analyze_contigs, check_partially_unaligned
  quast_libs/ca_utils/analyze_misassemblies.py Mapping, distance_between_alignments, cyclic_back_ends_overlap,
                                               is_misassembly, check_is_scaffold_gap, exclude_internal_overlaps (cigar-free),
                                               count_ns_and_not_ns_between_aligns, process_misassembled_contig
  quast_libs/ca_utils/best_set_selection.py    get_best_aligns_sets (stage 1 DP + stage 2 DFS, --ambiguity-usage none/one/all,
                                               PSA "solid alignment" speed-up and the "ambiguity not checked" shortcut for
                                               > BSS_critical_number_of_aligns = 100 alignments, B10 R2-WP5 A19-18), get_score, get_added_len
  quast_libs/contigs_analyzer.py               analyze_coverage (genome_mapping), genome_size (skip_ns=True)
  quast_libs/ca_utils/save_results.py          genome fraction, duplication ratio
  quast_libs/aligned_stats.py + N50.py         NA50 / NGA50 / LA50 / LGA50
Usage:  python quast_misassembly_oracle.py selftest      -> hand-derivable checks
        python quast_misassembly_oracle.py gen SEED N    -> JSON cases with expected results on stdout
"""
import heapq, json, random, sys
from collections import OrderedDict

DEFAULTS = dict(ext=1000, local=200, scaffold=10000, min_alignment=65, min_idy=95.0, ambiguity_score=0.99,
                unaligned_part=500, unaligned_mis_threshold=0.5, ns_break=10, cyclic=True, strict_na=False,
                bss_max_sets=10, bss_ext_pen=250, bss_loc_pen=25, bss_critical=100, ambiguity_usage='one')

class M:
    __slots__ = ("s1", "e1", "s2", "e2", "len1", "len2", "idy", "ref", "contig")
    def __init__(s, ref, contig, s1, e1, s2, e2, idy):
        s.ref, s.contig, s.s1, s.e1, s.s2, s.e2, s.idy = ref, contig, s1, e1, s2, e2, idy
        s.len1 = e1 - s1 + 1; s.len2 = abs(e2 - s2) + 1
    def clone(s): return M(s.ref, s.contig, s.s1, s.e1, s.s2, s.e2, s.idy)
    def start(s): return min(s.s2, s.e2)
    def end(s): return max(s.s2, s.e2)
    def pos(s): return s.s2 < s.e2

def score_single(a, ctg_len=None):
    if ctg_len is None: ctg_len = a.len2
    return ctg_len * a.idy / 100.0

def dist(a1, a2, P, cyc_len=None):
    d12 = a2.s1 - a1.e1 - 1; d21 = a1.s1 - a2.e1 - 1
    if a1.pos() and a2.pos(): d = d12
    elif not a1.pos() and not a2.pos(): d = d21
    else: d = d12 if a2.s1 > a1.s1 else d21
    cm = False
    if cyc_len is not None:
        cd = d
        if a1.e1 < a2.e1 and (cyc_len + d21) < P['ext']: cd = cyc_len + d21
        elif a1.e1 >= a2.e1 and (cyc_len + d12) < P['ext']: cd = cyc_len + d12
        if abs(cd) < abs(d): d = cd; cm = True
    return d, cm

def cyc_overlap(a1, a2):
    d12 = a2.s1 - a1.e1 - 1; d21 = a1.s1 - a2.e1 - 1
    return max(0, -d12) if a2.s1 > a1.s1 else max(0, -d21)

def is_gap_ns(seq, a1, a2, P):
    return 'N' * P['ns_break'] in seq[a1.end(): a2.start() - 1]

def is_scaffold_gap(inc, seq, a1, a2, P):
    return abs(inc) <= P['scaffold'] and a1.ref == a2.ref and a1.pos() == a2.pos() and a1.pos() == (a1.s1 < a2.s1) and is_gap_ns(seq, a1, a2, P)

def is_mis(a1, a2, seq, ref_lens, P, cyclic_contig=False):
    dc = a2.start() - a1.end() - 1
    if cyclic_contig: dc += len(seq)
    if P['cyclic'] and a1.ref == a2.ref: dr, cm = dist(a1, a2, P, ref_lens[a1.ref])
    else: dr, cm = dist(a1, a2, P)
    mio = 0
    if dc < 0:
        if dr >= 0: mio = -dc
        elif -dr < -dc: mio = dr - dc
    s1 = a1.s2 <= a1.e2; s2 = a2.s2 <= a2.e2
    inc = dr - dc
    aux = dict(inconsistency=inc, distance_on_contig=dc, mio=mio, cyclic_moment=cm, is_sv=False, is_scaffold_gap=False)
    if seq and is_scaffold_gap(inc, seq, a1, a2, P):
        aux['is_scaffold_gap'] = True; return False, aux
    if cm and cyc_overlap(a1, a2) > abs(inc): aux['inconsistency'] = -cyc_overlap(a1, a2)
    if a1.ref != a2.ref or abs(aux['inconsistency']) > P['ext'] or s1 != s2: return True, aux
    return False, aux

def excl_overlap(a1, a2):
    dc = a2.start() - a1.end() - 1
    if dc >= 0: return 0
    prev = a1.len2
    if a1.len2 >= a2.len2:      # shift start of a2
        ns = a1.end() + 1
        if a2.s2 < a2.e2: a2.s1 += (ns - a2.s2); a2.s2 = ns; a2.len2 = a2.e2 - a2.s2 + 1
        else: a2.e1 -= (ns - a2.e2); a2.e2 = ns; a2.len2 = a2.s2 - a2.e2 + 1
        a2.len1 = a2.e1 - a2.s1 + 1
    else:                       # shift end of a1
        ne = a2.start() - 1
        if a1.s2 < a1.e2: a1.e1 -= (a1.e2 - ne); a1.e2 = ne; a1.len2 = a1.e2 - a1.s2 + 1
        else: a1.s1 += (a1.s2 - ne); a1.s2 = ne; a1.len2 = a1.s2 - a1.e2 + 1
        a1.len1 = a1.e1 - a1.s1 + 1
    return prev - a1.len2

def added_len(aligns, cur):
    idx = -2; last = aligns[idx]
    right = cur.end() - max(cur.start() - 1, last.end()); left = 0
    while cur.start() < last.start():
        left += last.start() - cur.start(); idx -= 1
        if -idx <= len(aligns):
            ps = last.start(); last = aligns[idx]
            left -= max(0, min(ps, last.end()) - cur.start() + 1)
        else: break
    return right + left

def get_score(score, aligns, ref_lens, unc, seq, pen, P):
    if len(aligns) > 1:
        a1 = aligns[-2] = aligns[-2].clone(); a2 = aligns[-1] = aligns[-1].clone()
        ov = max(0, a1.end() - a2.start() + 1)
        if len(aligns) > 2:
            aligns[-3] = aligns[-3].clone(); excl_overlap(aligns[-3], a1)
        red = excl_overlap(a1, a2)
        if min(a1.len2, a2.len2) < P['min_alignment']: return None, None
        al = added_len(aligns, aligns[-1])
        unc -= (al - red)
        score += score_single(a2, al) - score_single(a1, red)
        ext, aux = is_mis(a1, a2, seq, ref_lens, P)
        if ext:
            mp = pen['extensive']
            if a1.ref != a2.ref: mis = 3
            elif abs(aux['inconsistency']) > P['ext']:
                mis = 2; score -= float(abs(aux['inconsistency'])) / ref_lens[a1.ref]
            else: mis = 1
            score -= mis - 1
        elif abs(aux['inconsistency']) >= P['local'] and not aux['is_scaffold_gap']: mp = pen['local']
        elif aux['is_scaffold_gap']: mp = pen['scaffold']
        else: mp = 0
        score -= (mp + min(ov * pen['overlap_multiplier'], mp))
    else:
        score += score_single(aligns[-1]); unc -= aligns[-1].len2
    return score, unc

class PBS:
    __slots__ = ("indexes", "drop", "unc")
    def __init__(s, i, d, u): s.indexes, s.drop, s.unc = i, d, u
    def __lt__(s, o): return (s.drop, s.unc) < (o.drop, o.unc)

class PSA:
    """Possibly Solid Alignment (best_set_selection.PSA)."""
    max_single = 0; coeff = 0.0; min_unique = 0
    def __init__(s, al, ctg_unique_end=None, num_sides=2):
        s.align = al; s.num_sides = num_sides; s.start = al.start()
        s.unique_end = al.end() if ctg_unique_end is None else min(al.end(), ctg_unique_end)
        s.total_unique_len = 0
        eo = 0 if ctg_unique_end is None else max(0, al.end() - ctg_unique_end)
        s.end_pen = min(eo * PSA.coeff, PSA.max_single); s.start_pen = PSA.max_single
    def is_solid(s):
        return s.total_unique_len > max(PSA.min_unique - 1, s.num_sides * PSA.max_single + s.start_pen + s.end_pen)
    def could_be_solid(s):
        return (s.unique_end - s.start + 1) + s.total_unique_len > s.num_sides * PSA.max_single + s.start_pen + s.end_pen
    def intersect(s, o):
        s.total_unique_len += max(0, s.unique_end - max(o.end(), s.start - 1))
        s.unique_end = max(s.start - 1, min(s.unique_end, o.start() - 1))
        if o.start() < s.start:
            so = max(0, o.end() - s.start + 1); s.start_pen = min(so * PSA.coeff, PSA.max_single)

def best_sets(aligns, ctg_len, seq, ref_lens, P):
    """-> (is_ambiguous, too_much_best_sets, sorted aligns, best sets [(score, indexes, uncovered)])."""
    usage = P['ambiguity_usage']
    pen = dict(extensive=max(50, min(P['bss_ext_pen'], int(round(ctg_len * 0.05)))) - 1,
               local=max(2, min(P['bss_loc_pen'], int(round(ctg_len * 0.01)))) - 1, scaffold=5, overlap_multiplier=0.5)
    aligns = sorted(aligns, key=lambda x: (x.end(), x.len2))
    solids = []
    if len(aligns) > P['bss_critical']:
        PSA.max_single = pen['extensive']; PSA.coeff = pen['overlap_multiplier']; PSA.min_unique = P['min_alignment']
        cur = PSA(aligns[-1], num_sides=1); cue = cur.start
        for al in reversed(aligns[:-1]):
            if not cur or not cur.could_be_solid():
                if al.start() < cue: cur = PSA(al, cue); cue = cur.start
                continue
            cur.intersect(al)
            if cur.is_solid(): solids.append(cur.align); cur = None
            if al.start() < cue: cur = PSA(al, cue); cue = cur.start
        if cur:
            cur.num_sides = 1; cur.start_pen = 0
            if cur.could_be_solid(): solids.append(cur.align)
        if len(solids):
            regions = []; rs = [solids[0].start(), solids[0].end()]
            for al in solids[1:]:
                if al.end() + 1 < rs[0]: regions.append(rs); rs = [al.start(), al.end()]
                else: rs[0] = al.start()
            regions.append(rs)
            filt = list(solids); idx = 0
            try:
                rs = regions.pop()
                for idx, al in enumerate(aligns):
                    if any(al is x for x in solids): continue
                    while not (rs[0] <= al.start() and al.end() <= rs[1]):
                        if al.start() > rs[1]: rs = regions.pop(); continue
                        filt.append(al); break
            except IndexError:
                filt += aligns[idx:]
            aligns = sorted(filt, key=lambda x: (x.end(), x.len2))
    sets = [(0, [], ctg_len)]; mx = 0
    cur_solid = -1; next_solid = -1
    solids = sorted(solids, key=lambda x: (x.end(), x.len2), reverse=True)
    for idx, al in enumerate(aligns):
        lm = 0; new = None
        if solids and al is solids[-1]: next_solid = idx; del solids[-1]
        for (sc, ix, unc) in reversed(sets):
            if ix and ix[-1] < cur_solid: break
            cur = [aligns[i] for i in ix] + [al]
            s, u = get_score(sc, cur, ref_lens, unc, seq, pen, P)
            if s is None: continue
            if s > lm: lm = s; new = (s, ix + [idx], u)
        if new:
            sets.append(new)
            if lm > mx: mx = lm
        if next_solid != cur_solid: cur_solid = next_solid
    if len(aligns) > P['bss_critical'] and usage != 'all':
        i = len(sets) - 1
        while sets[i][0] != mx: i -= 1
        return False, False, aligns, [sets[i]]
    allowed = mx - mx * P['ambiguity_score']
    put = []; best = []
    for (sc, ix, unc) in sets:
        d = mx - sc
        if d <= allowed: heapq.heappush(put, PBS([ix[-1]], d, unc))
    check = True; many = False
    while put:
        p = heapq.heappop(put)
        if p.indexes[0] == -1:
            best.append((mx - p.drop, p.indexes[1:], p.unc))
            if check and len(best) == 1:
                if not put: return False, many, aligns, best
                elif usage != 'all': return True, many, aligns, best
                check = False
            if len(best) >= P['bss_max_sets']:
                many = len(put) > 0; break
            continue
        al = aligns[p.indexes[0]]; lm = 0; lu = p.unc; preds = OrderedDict()
        for si, (sc, ix, unc) in enumerate(sets):
            if ix and ix[-1] >= p.indexes[0]: break
            cur = [aligns[i] for i in ix] + [al]
            s, u = get_score(sc, cur, ref_lens, unc, seq, pen, P)
            if s is not None:
                preds[si] = (s, u)
                if s > lm: lm = s; lu = u
                elif s == lm and u < lu: lu = u
        for si, (s, u) in preds.items():
            d = lm - s + p.drop
            if d > allowed: continue
            ix = sets[si][1]
            ni = ix[-1] if ix else -1
            heapq.heappush(put, PBS([ni] + p.indexes, d, u + (p.unc - lu)))
    return True, many, aligns, best

def nx(lengths, total, pct=50.0):
    s = total; limit = total * (100.0 - pct) / 100.0; l50 = 0
    for l in lengths:
        s -= l; l50 += 1
        if s <= limit: return l, l50
    return 0, 0

def analyze(ref_lens, ref_ns, contigs, aligns, **kw):
    """ref_lens: {name: len}; ref_ns: {name: set of 1-based N positions}; contigs: [(name, seq)]; aligns: list of dict."""
    P = dict(DEFAULTS); P.update(kw)
    by = {}
    for a in aligns:
        by.setdefault(a['contig'], []).append(M(a['ref'], a['contig'], a['s1'], a['e1'], a['s2'], a['e2'], a['idy']))
    R = dict(local=0, reloc=0, inv=0, trans=0, scf_ext=0, scf_loc=0, scf_reloc=0, scf_inv=0, scf_trans=0,
             mis_contigs=0, mis_bases=0, mio=0, unaligned=0, part=0, part_bases=0, full_bases=0, amb=0, amb_len=0, amb_extra=0,
             half=0)
    ref_aligns = []; aligned_lengths = []; ctg_aligned = 0
    for name, seq in contigs:
        L = len(seq); filt = [a for a in by.get(name, []) if a.len2 >= P['min_alignment'] and a.idy >= P['min_idy']]
        if not filt:
            R['unaligned'] += 1; R['full_bases'] += L - seq.count('N'); continue
        srt = sorted(filt, key=lambda x: (score_single(x), x.len2), reverse=True)
        top_len = srt[0].len2; top_score = score_single(srt[0])
        if top_len > L * 0.99 or L - top_len < 10:
            top = [srt[0]]; srt = srt[1:]
            while srt and score_single(srt[0]) >= P['ambiguity_score'] * top_score:
                top.append(srt[0]); srt = srt[1:]
            if len(top) == 1:
                ref_aligns.append(top[0]); aligned_lengths.append(top[0].len2); ctg_aligned += top[0].len2
            else:
                R['amb'] += 1; R['amb_len'] += L
                if P['ambiguity_usage'] == 'one':
                    ref_aligns.append(top[0]); aligned_lengths.append(top[0].len2); ctg_aligned += top[0].len2
                elif P['ambiguity_usage'] == 'all':
                    R['amb_extra'] -= top[0].len2
                    for k, t in enumerate(top):
                        ref_aligns.append(t)
                        if k == 0: aligned_lengths.append(t.len2); ctg_aligned += t.len2
                        R['amb_extra'] += t.len2
            continue
        amb, many, srt, bsets = best_sets(srt, L, seq, ref_lens, P)
        sc, ix, unc = bsets[0]
        used = set(range(len(srt))) if many else {i for b in bsets for i in b[1]}
        if amb:
            R['amb'] += 1; R['amb_len'] += L
            if P['ambiguity_usage'] == 'none':
                R['amb_extra'] -= (L - unc); continue
            elif P['ambiguity_usage'] == 'all':
                for i in sorted(used - set(ix)):
                    ref_aligns.append(srt[i]); R['amb_extra'] += srt[i].len2
        real = [srt[i] for i in ix]
        def part_unal(sa):
            pe = 0
            for a in sa:
                if a.start() - pe - 1 - seq[pe:a.start()].count('N') >= P['unaligned_part']: return True
                pe = a.end()
            return L - pe - 1 - seq[pe:].count('N') >= P['unaligned_part']
        if len(real) == 1:
            a = real[0]; aligned_lengths.append(a.len2); ctg_aligned += a.len2
            b, e = a.start(), a.end(); ub = (b - 1) + (L - e); nn = seq[:b - 1].count('N') + seq[e:].count('N')
            if part_unal(real): R['part'] += 1; R['part_bases'] += ub - nn
            ref_aligns.append(a); continue
        srt2 = sorted(real, key=lambda x: (x.end(), x.start()))
        ub = unc; nn = 0; pp = 0
        for a in srt2: nn += seq[pp:a.start() - 1].count('N'); pp = a.end()
        nn += seq[pp:].count('N')
        abc = L - ub; acgt = L - seq.count('N')
        if part_unal(srt2): R['part'] += 1; R['part_bases'] += ub - nn
        if abc < P['unaligned_mis_threshold'] * acgt:
            ctg_aligned += sum(a.len2 for a in srt2)
            for a in srt2: aligned_lengths.append(a.len2); ref_aligns.append(a)
            R['half'] += 1; continue
        # process_misassembled_contig
        prev = srt2[0]; cur_len = prev.len2; is_mis_c = False; cnt = 0; info = []
        for i in range(len(srt2) - 1):
            nxt = srt2[i + 1]
            io = excl_overlap(prev, nxt)
            ext, aux = is_mis(prev, nxt, seq, ref_lens, P)
            if ext:
                if prev.ref != nxt.ref: t = 'trans'
                elif abs(aux['inconsistency']) > P['ext']: t = 'reloc'
                else: t = 'inv'
            else: t = ''
            info.append((io, ext, aux, t)); prev = nxt
        prev = srt2[0]; cal = []
        for i in range(len(srt2) - 1):
            nxt = srt2[i + 1]; io, ext, aux, t = info[i]
            if io: cur_len -= io          # overlap_msg is non-empty iff an overlap was excluded
            inc = aux['inconsistency']; dc = aux['distance_on_contig']; R['mio'] += aux['mio']
            ref_aligns.append(prev)
            if aux['is_scaffold_gap']:
                if abs(inc) > P['ext']: R['scf_ext'] += 1
                else: R['scf_loc'] += 1
            elif ext:
                is_mis_c = True; cnt += 1; cal.append(cur_len); cur_len = 0
                R[{'trans': 'trans', 'reloc': 'reloc', 'inv': 'inv'}[t]] += 1
                if is_gap_ns(seq, prev, nxt, P): R['scf_' + t] += 1
            else:
                cm = aux['cyclic_moment']
                if inc == 0 and cm: pass
                elif abs(inc) < P['local'] and (len(seq[prev.end(): nxt.start() - 1]) - seq[prev.end(): nxt.start() - 1].count('N')) <= max(P['min_alignment'], P['local'] - 1):
                    pass  # stretch of mismatches / indel (not a misassembly)
                else:
                    if P['strict_na']: cal.append(cur_len); cur_len = 0
                    R['local'] += 1
            prev = nxt
            cur_len += prev.len2 - (-dc if dc < 0 else 0)
        ref_aligns.append(nxt); cal.append(cur_len)
        cl = sum(cal)
        if P['cyclic'] and len(cal) > 1 and srt2[-1].ref == srt2[0].ref and cl >= 0.95 * ref_lens[srt2[0].ref]:
            ext, aux = is_mis(srt2[-1], srt2[0], seq, ref_lens, P, cyclic_contig=True)
            if not ext and not aux['is_scaffold_gap']:
                if not P['strict_na'] or abs(aux['inconsistency']) < P['local']:
                    cal[0] += cal[-1]; cal = cal[:-1]
        aligned_lengths.extend(cal); ctg_aligned += cl
        if is_mis_c: R['mis_contigs'] += 1; R['mis_bases'] += L
    # coverage
    cov = 0
    gm = {n: [0] * (l + 1) for n, l in ref_lens.items()}
    for a in ref_aligns:
        if a.s1 < a.e1:
            for p in range(a.s1, a.e1 + 1): gm[a.ref][p] = 1
        else:
            for p in range(a.s1, len(gm[a.ref])): gm[a.ref][p] = 1
            for p in range(1, a.e1 + 1): gm[a.ref][p] = 1
    for n in gm:
        for p in ref_ns.get(n, ()): gm[n][p] = 0
    cov = sum(sum(v) for v in gm.values())
    genome_size = sum(ref_lens.values()) - sum(len(v) for v in ref_ns.values())
    ref_total = sum(ref_lens.values()); asm_total = sum(len(s) for _, s in contigs)
    sl = sorted(aligned_lengths, reverse=True)
    na50, la50 = nx(sl, asm_total); nga50, lga50 = nx(sl, ref_total)
    out = dict(R); out.update(aligned_ref_bases=cov, aligned_assembly_bases=ctg_aligned, genome_size=genome_size,
                              na50=na50, la50=la50, nga50=nga50, lga50=lga50,
                              aligned_lengths=sorted(aligned_lengths, reverse=True))
    out['genome_fraction'] = cov * 100.0 / genome_size if cov else 0.0
    out['duplication_ratio'] = (ctg_aligned + R['mio'] + R['amb_extra']) / cov if cov else 0.0
    return out

def selftest():
    # contig 3000: two 1500-bp blocks, second one 5000 bp downstream on the reference => relocation (inconsistency -5000... )
    rl = {'r': 20000}; seq = 'A' * 3000
    al = [dict(contig='c', ref='r', s1=1, e1=1500, s2=1, e2=1500, idy=100.0),
          dict(contig='c', ref='r', s1=6501, e1=8000, s2=1501, e2=3000, idy=100.0)]
    o = analyze(rl, {}, [('c', seq)], al, cyclic=False)
    assert (o['reloc'], o['inv'], o['trans'], o['local']) == (1, 0, 0, 0), o
    assert o['aligned_lengths'] == [1500, 1500] and o['na50'] == 1500 and o['aligned_ref_bases'] == 3000
    assert abs(o['genome_fraction'] - 15.0) < 1e-12 and abs(o['duplication_ratio'] - 1.0) < 1e-12
    # inversion: second block reverse strand, adjacent on reference
    al2 = [dict(contig='c', ref='r', s1=1, e1=1500, s2=1, e2=1500, idy=100.0),
           dict(contig='c', ref='r', s1=1501, e1=3000, s2=3000, e2=1501, idy=100.0)]
    o = analyze(rl, {}, [('c', seq)], al2, cyclic=False)
    assert (o['reloc'], o['inv'], o['trans']) == (0, 1, 0), o
    # translocation
    rl2 = {'r': 20000, 'q': 20000}
    al3 = [dict(contig='c', ref='r', s1=1, e1=1500, s2=1, e2=1500, idy=100.0),
           dict(contig='c', ref='q', s1=1, e1=1500, s2=1501, e2=3000, idy=100.0)]
    o = analyze(rl2, {}, [('c', seq)], al3, cyclic=False)
    assert (o['trans'], o['mis_contigs'], o['mis_bases']) == (1, 1, 3000), o
    # local misassembly: 300-bp gap on both contig and reference differs by 300 (>= 200) but <= 1000
    al4 = [dict(contig='c', ref='r', s1=1, e1=1500, s2=1, e2=1500, idy=100.0),
           dict(contig='c', ref='r', s1=1801, e1=3300, s2=1501, e2=3000, idy=100.0)]
    o = analyze(rl, {}, [('c', seq)], al4, cyclic=False)
    assert (o['local'], o['reloc']) == (1, 0), o
    # scaffold gap: 100 Ns in contig, reference gap 500 -> inconsistency 400 <= 10000 and N-run => scaffold gap, not misassembly
    seq5 = 'A' * 1500 + 'N' * 100 + 'A' * 1500
    al5 = [dict(contig='c', ref='r', s1=1, e1=1500, s2=1, e2=1500, idy=100.0),
           dict(contig='c', ref='r', s1=2101, e1=3600, s2=1601, e2=3100, idy=100.0)]
    o = analyze(rl, {}, [('c', seq5)], al5, cyclic=False)
    assert (o['reloc'], o['scf_loc'], o['local']) == (0, 1, 0), o
    # N50 / NG50 hand case (QUAST N50.py): lengths 40,30,20,10 total 100 -> N50 = 30 (40 < 50 <= 70), NG50(200) = 10 (reached at the last contig), NG50(1000) = None -> 0
    assert nx([40, 30, 20, 10], 100) == (30, 2) and nx([40, 30, 20, 10], 200) == (10, 4) and nx([40, 30, 20, 10], 1000) == (0, 0) and nx([40, 30, 20, 10], 150) == (20, 3)
    print("selftest OK")

def gen(seed, n):
    rnd = random.Random(seed); cases = []
    for k in range(n):
        nref = rnd.choice([1, 1, 2, 3]); rl = {'r%d' % i: rnd.randint(3000, 12000) for i in range(nref)}
        ref_ns = {}
        for nme, l in rl.items():
            if rnd.random() < 0.3:
                st = rnd.randint(1, max(1, l - 60)); ref_ns[nme] = sorted(range(st, min(l, st + rnd.randint(1, 50)) + 1))
        contigs = []; aligns = []; cruns = []
        for c in range(rnd.randint(1, 5)):
            L = rnd.randint(800, 6000); seq = ['A'] * L; nruns = []
            for _ in range(rnd.randint(0, 2)):
                if L > 150:
                    st = rnd.randint(0, L - 120); ln = rnd.choice([5, 10, 40, 100]); ln = min(ln, L - st)
                    for p in range(st, st + ln): seq[p] = 'N'
                    nruns.append([st, ln])
            seq = ''.join(seq); nm = 'c%d' % c; contigs.append((nm, seq)); cruns.append(nruns)
            pos = 1
            for _ in range(rnd.choice([1, 1, 2, 2, 3, 4])):
                if pos > L - 70: break
                ln = rnd.randint(60, max(61, min(3000, L - pos + 1))); ln = min(ln, L - pos + 1)
                r = rnd.choice(list(rl)); rpos = rnd.randint(1, max(1, rl[r] - ln)) if rnd.random() < 0.6 else None
                if rpos is None:
                    rpos = rnd.randint(1, max(1, rl[r] - ln)); 
                strand = rnd.random() < 0.8
                s2, e2 = (pos, pos + ln - 1) if strand else (pos + ln - 1, pos)
                e1 = min(rl[r], rpos + ln - 1)
                idy = rnd.choice([100.0, 99.5, 98.0, 96.0, 94.0])
                aligns.append(dict(contig=nm, ref=r, s1=rpos, e1=e1, s2=s2, e2=e2, idy=idy))
                pos += ln + rnd.choice([0, 0, -30, -5, 3, 50, 150, 300])
                pos = max(1, pos)
            # extra spurious alignment
            if rnd.random() < 0.3 and L > 300:
                r = rnd.choice(list(rl)); ln = rnd.randint(65, 250); a0 = rnd.randint(1, L - ln); b0 = rnd.randint(1, max(1, rl[r] - ln))
                aligns.append(dict(contig=nm, ref=r, s1=b0, e1=min(rl[r], b0 + ln - 1), s2=a0, e2=a0 + ln - 1, idy=rnd.choice([100.0, 97.0])))
        # drop alignments whose ref span is shorter than their contig span (keep len1 == len2 not required by QUAST)
        kw = dict(cyclic=rnd.random() < 0.5, strict_na=rnd.random() < 0.2,
                  ext=rnd.choice([1000, 1000, 500, 2000]), local=rnd.choice([200, 200, 100]),
                  scaffold=rnd.choice([10000, 10000, 1000]), min_alignment=rnd.choice([65, 65, 100]))
        exp = analyze(rl, {k2: set(v) for k2, v in ref_ns.items()}, contigs, aligns, **kw)
        cases.append(dict(refs=rl, ref_ns={k2: v for k2, v in ref_ns.items()}, contigs=[[n, len(sq), r] for (n, sq), r in zip(contigs, cruns)], aligns=aligns, opts=kw, expected=exp))
    return cases


def gen_amb(seed, n):
    """B10 R2-WP5 (A19-18): cases for --ambiguity-usage none/one/all, --ambiguity-score and the > 100-alignment
    speed-up (PSA solid alignments + skipped ambiguity check)."""
    rnd = random.Random(seed); cases = []
    k = -1
    while len(cases) < n:
        k += 1
        kind = ['top', 'sets', 'heavy', 'heavy'][k % 4]
        nref = rnd.choice([1, 2, 3]); rl = {'r%d' % i: rnd.randint(30000 if kind == 'heavy' else 6000, 60000 if kind == 'heavy' else 15000) for i in range(nref)}
        ref_ns = {}
        if rnd.random() < 0.3:
            nme = rnd.choice(list(rl)); st = rnd.randint(1, rl[nme] - 60); ref_ns[nme] = list(range(st, st + rnd.randint(1, 50)))
        contigs = []; aligns = []; cruns = []
        for c in range(rnd.randint(1, 2) if kind == 'heavy' else rnd.randint(1, 3)):
            nm = 'c%d' % c
            if kind == 'heavy': L = rnd.randint(15000, 30000)
            else: L = rnd.randint(1500, 7000)
            seq = ['A'] * L; nruns = []
            if rnd.random() < 0.4 and L > 400:
                st = rnd.randint(0, L - 300); ln = rnd.choice([5, 10, 40]); nruns.append([st, ln])
                for q in range(st, st + ln): seq[q] = 'N'
            contigs.append((nm, ''.join(seq))); cruns.append(nruns)
            def add(r, s2, e2, idy):
                ln = abs(e2 - s2) + 1; rp = rnd.randint(1, max(1, rl[r] - ln)); strand = rnd.random() < 0.85
                aligns.append(dict(contig=nm, ref=r, s1=rp, e1=min(rl[r], rp + ln - 1), s2=s2 if strand else e2, e2=e2 if strand else s2, idy=idy))
            if kind == 'top':
                ln = L - rnd.choice([0, 0, 3, 8, 30]); st = 1
                base = rnd.choice([100.0, 99.0, 98.5])
                for _ in range(rnd.randint(1, 4)):
                    add(rnd.choice(list(rl)), st, st + ln - 1, rnd.choice([base, base, base - 0.5, base - 2.0]))
                if rnd.random() < 0.5:
                    add(rnd.choice(list(rl)), 1, rnd.randint(65, max(66, L // 3)), 100.0)
            elif kind == 'sets':
                pos = 1; segs = []
                for _ in range(rnd.randint(2, 4)):
                    ln = rnd.randint(300, max(301, L // 2)); ln = min(ln, L - pos + 1)
                    if ln < 70: break
                    segs.append((pos, pos + ln - 1)); pos += ln + rnd.choice([0, 0, 50, -20])
                    pos = max(1, pos)
                for (a, b) in segs:
                    for _ in range(rnd.choice([1, 2, 2, 3])):
                        add(rnd.choice(list(rl)), a, b, rnd.choice([100.0, 100.0, 99.5, 98.0]))
            else:
                npl = rnd.randint(101, 135); pos = 1
                step = max(60, L // (npl // 2 + 1))
                for i in range(npl):
                    a = rnd.randint(1, max(1, L - 70)); ln = rnd.randint(65, min(2500, L - a + 1)) if rnd.random() < 0.7 else rnd.randint(65, min(400, L - a + 1))
                    add(rnd.choice(list(rl)), a, a + ln - 1, rnd.choice([100.0, 100.0, 99.0, 97.0, 95.5]))
                for q in range(rnd.randint(0, 4)):   # long solid-like blocks
                    a = rnd.randint(1, L // 2); ln = rnd.randint(2000, L - a + 1); add(rnd.choice(list(rl)), a, a + ln - 1, 100.0)
        kw = dict(cyclic=rnd.random() < 0.5, strict_na=rnd.random() < 0.2, ext=rnd.choice([1000, 1000, 500]),
                  local=rnd.choice([200, 200, 100]), scaffold=rnd.choice([10000, 1000]), min_alignment=rnd.choice([65, 65, 100]),
                  ambiguity_usage=['none', 'one', 'all'][(k // 4) % 3 if rnd.random() < 0.8 else rnd.randint(0, 2)],
                  ambiguity_score=rnd.choice([0.99, 0.99, 0.9, 0.95]))
        exp = analyze(rl, {k2: set(v) for k2, v in ref_ns.items()}, contigs, aligns, **kw)
        if any(x < 0 for x in exp['aligned_lengths']): continue   # QUAST can emit negative block lengths for pathological overlaps; the C# Nx helper rejects them
        cases.append(dict(kind=kind, refs=rl, ref_ns=ref_ns, contigs=[[n_, len(sq), r] for (n_, sq), r in zip(contigs, cruns)], aligns=aligns, opts=kw, expected=exp))
    return cases

if __name__ == '__main__':
    if sys.argv[1] == 'selftest': selftest()
    elif sys.argv[1] == 'genamb': json.dump(gen_amb(int(sys.argv[2]), int(sys.argv[3])), sys.stdout, separators=(',', ':'))
    else: json.dump(gen(int(sys.argv[2]), int(sys.argv[3])), sys.stdout)
