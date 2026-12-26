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
        python quast_misassembly_oracle.py genmeta SEED N -> metaQUAST -R cases (metaquast.py / metautils.py /
                                                             save_results.py, combined-reference mode), JSON lines
"""
import heapq, json, os, random, re, sys
from collections import OrderedDict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from show_snps_oracle import cmp_iupac, norm_seq, rev_comp   # B10 R4-WP6: show-snps decode (independent transcription, same folder)

DEFAULTS = dict(ext=1000, local=200, scaffold=10000, min_alignment=65, min_idy=95.0, ambiguity_score=0.99,
                unaligned_part=500, unaligned_mis_threshold=0.5, ns_break=10, cyclic=True, strict_na=False,
                bss_max_sets=10, bss_ext_pen=250, bss_loc_pen=25, bss_critical=100, ambiguity_usage='one',
                large=False, fragmented=False, frag_indent=200, min_contig=0, svs=None, features=None, min_gene_overlap=100,
                labels=None)   # labels = ref_labels_by_chromosomes: not None = combined-reference (metaQUAST) mode

class M:
    __slots__ = ("s1", "e1", "s2", "e2", "len1", "len2", "idy", "ref", "contig", "cigar")
    def __init__(s, ref, contig, s1, e1, s2, e2, idy, cigar=None):
        s.ref, s.contig, s.s1, s.e1, s.s2, s.e2, s.idy = ref, contig, s1, e1, s2, e2, idy
        s.len1 = e1 - s1 + 1; s.len2 = abs(e2 - s2) + 1; s.cigar = cigar
    def clone(s): return M(s.ref, s.contig, s.s1, s.e1, s.s2, s.e2, s.idy, s.cigar)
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

def is_mis(a1, a2, seq, ref_lens, P, cyclic_contig=False, fake=False):
    dc = a2.start() - a1.end() - 1
    if cyclic_contig: dc += len(seq)
    if P['cyclic'] and not P['fragmented'] and a1.ref == a2.ref: dr, cm = dist(a1, a2, P, ref_lens[a1.ref])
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
    if P['svs'] and check_sv(a1, a2, inc, P):
        aux['is_sv'] = True; return False, aux
    if fake:
        aux['inconsistency'] = sum(border_gaps(a1, a2, ref_lens)); return False, aux
    if cm and cyc_overlap(a1, a2) > abs(inc): aux['inconsistency'] = -cyc_overlap(a1, a2)
    if a1.ref != a2.ref or abs(aux['inconsistency']) > P['ext'] or s1 != s2: return True, aux
    return False, aux

CS = re.compile(r':\d+|\*[a-z]+|\-[a-z]+|\+[a-z]+')

def shift_cigar(align, new_start=None, new_end=None):
    """analyze_misassemblies.py exclude_internal_overlaps.__shift_cigar (master), verbatim logic incl. Python slicing."""
    new_cigar = 'cs:Z:'; ctg_pos = align.s2; sd = 1 if align.s2 < align.e2 else -1; diff_len = 0
    if not align.cigar: return diff_len
    for op in CS.findall(align.cigar):
        if op.startswith('*'):
            if (new_start and ctg_pos >= new_start) or (new_end and ctg_pos <= new_end): new_cigar += op
            ctg_pos += 1 * sd
        else:
            n_bases = int(op[1:]) if op.startswith(':') else len(op) - 1
            corr = n_bases
            if new_end and (ctg_pos + n_bases * sd > new_end or ctg_pos > new_end):
                corr = new_end - ctg_pos + (n_bases if sd == -1 else 1)
            elif new_start and (ctg_pos < new_start or ctg_pos + n_bases * sd < new_start):
                corr = ctg_pos + (n_bases if sd == 1 else 1) - new_start
            if corr < 1:
                if not op.startswith('-'): ctg_pos += n_bases * sd
                if op.startswith('-'): diff_len -= n_bases
                if op.startswith('+'): diff_len += n_bases
                continue
            if op.startswith('+'):
                ctg_pos += n_bases * sd; diff_len += (n_bases - corr)
                if new_start: new_cigar += '+' + op[1 + (corr - n_bases):]
                elif new_end: new_cigar += op[:corr + 1]
            elif op.startswith('-'):
                diff_len -= (n_bases - corr)
                if new_start: new_cigar += '-' + op[1 + (corr - n_bases):]
                elif new_end: new_cigar += op[:corr + 1]
            elif op.startswith(':'):
                ctg_pos += n_bases * sd; new_cigar += ':' + str(corr)
    align.cigar = new_cigar
    return diff_len

def excl_overlap(a1, a2):
    dc = a2.start() - a1.end() - 1
    if dc >= 0: return 0
    prev = a1.len2
    if a1.len2 >= a2.len2:      # shift start of a2
        ns = a1.end() + 1
        diff = shift_cigar(a2, new_start=ns)
        if a2.s2 < a2.e2: a2.s1 += (ns - a2.s2) - diff; a2.s2 = ns; a2.len2 = a2.e2 - a2.s2 + 1
        else: a2.e1 -= (ns - a2.e2) - diff; a2.e2 = ns; a2.len2 = a2.s2 - a2.e2 + 1
        a2.len1 = a2.e1 - a2.s1 + 1
    else:                       # shift end of a1
        ne = a2.start() - 1
        diff = shift_cigar(a1, new_end=ne)
        if a1.s2 < a1.e2: a1.e1 -= (a1.e2 - ne) - diff; a1.e2 = ne; a1.len2 = a1.e2 - a1.s2 + 1
        else: a1.s1 += (a1.s2 - ne) - diff; a1.s2 = ne; a1.len2 = a1.s2 - a1.e2 + 1
        a1.len1 = a1.e1 - a1.s1 + 1
    return prev - a1.len2

def border_gaps(a1, a2, ref_lens):
    g1 = ref_lens[a1.ref] - a1.e1 if a1.pos() else a1.s1 - 1
    g2 = a2.s1 - 1 if a2.pos() else ref_lens[a2.ref] - a2.e1
    return [g1, g2]

def frag_fake(a1, a2, ref_lens, P):
    if a1.ref == a2.ref: return False
    if P['labels'] and P['labels'][a1.ref] != P['labels'][a2.ref]: return False
    if P['fragmented'] and all(d <= P['frag_indent'] for d in border_gaps(a1, a2, ref_lens)): return True
    return False

def check_sv(a1, a2, inc, P):
    svs = P['svs']; ext = P['ext']; max_gap = ext // 4
    def ci(pos, sv): me = 250 if sv['type'] == 'QuastDEL' else 100; return sv['s'] - me <= pos <= sv['e'] + me
    def trans(x, y, sv): return sv[0]['ref'] == x.ref and sv[1]['ref'] == y.ref and ci(x.e1, sv[0]) and ci(y.s1, sv[1])
    def inv(a, sv):
        if ci(a.s1, sv[0]) and sv[0]['s'] <= a.e1 <= sv[1]['e']: return True
        if ci(a.e1, sv[1]) and sv[0]['s'] <= a.s1 <= sv[1]['e']: return True
        return False
    if a1.ref != a2.ref:
        for sv in svs['trans']:
            if trans(a1, a2, sv) or trans(a2, a1, sv): return True
    elif (a1.s2 < a1.e2) != (a2.s2 < a2.e2) and abs(inc) < ext:
        for sv in svs['inv']:
            if a1.ref == sv[0]['ref'] and (inv(a1, sv) or inv(a2, sv)): return True
    else:
        var = svs['reloc']
        if a2.s1 < a1.s1: ss, se = a2.s1, a1.e1
        else: ss, se = a1.e1, a2.s1
        for index, sv in enumerate(var):
            if sv[0]['ref'] == a1.ref and ci(ss, sv[0]):
                if ci(se, sv[1]): return True
                if sv[0]['type'] == 'QuastDEL':
                    pe = sv[1]['e']; k = index + 1
                    while k < len(var) and var[k][0]['s'] - pe <= max_gap and var[k][0]['ref'] == a1.ref:
                        sv = var[k]
                        if ci(se, sv[1]): return True
                        pe = sv[1]['e']; k += 1
    return False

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
        fake = frag_fake(a1, a2, ref_lens, P)
        ov = max(0, a1.end() - a2.start() + 1)
        if len(aligns) > 2:
            aligns[-3] = aligns[-3].clone(); excl_overlap(aligns[-3], a1)
        red = excl_overlap(a1, a2)
        if min(a1.len2, a2.len2) < P['min_alignment']: return None, None
        al = added_len(aligns, aligns[-1])
        unc -= (al - red)
        score += score_single(a2, al) - score_single(a1, red)
        ext, aux = is_mis(a1, a2, seq, ref_lens, P, fake=fake)
        if ext:
            mp = pen['extensive']
            if a1.ref != a2.ref: mis = 4 if P['labels'] and P['labels'][a1.ref] != P['labels'][a2.ref] else 3
            elif abs(aux['inconsistency']) > P['ext']:
                mis = 2; score -= float(abs(aux['inconsistency'])) / ref_lens[a1.ref]
            else: mis = 1
            score -= mis - 1
        elif aux['is_sv']: mp = 0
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

def build_cs(a, refseq, ctgseq):
    """minimap2-style cs string of a delta-encoded alignment, decoded as show-snps does (independent transcription, B10 R4-WP6)."""
    rev = a['s2'] > a['e2']
    R = ' ' + norm_seq(refseq)
    Qn = norm_seq(ctgseq)
    Q = ' ' + (rev_comp(Qn) if rev else Qn)
    lenQ = len(ctgseq)
    rpos = a['s1']; qpos = (lenQ - a['s2'] + 1) if rev else a['s2']
    remain = a['e1'] - a['s1'] + 1
    out = []; run = 0; last = 0
    def L(c): return c if 'a' <= c <= 'z' else 'n'
    def flush():
        nonlocal run
        if run: out.append(':%d' % run)
        run = 0
    def column():
        nonlocal rpos, qpos, run, last
        r, q = R[rpos], Q[qpos]; rpos += 1; qpos += 1
        if r != q and not cmp_iupac(r, q):
            flush(); out.append('*' + L(r) + L(q)); last = 0
        else:
            run += 1; last = 0
    for d in a['delta']:
        sign = 1 if d > 0 else -1; delta = abs(d)
        for _ in range(delta - 1): column()
        if not (delta == 1 and last == sign):
            flush(); out.append('-' if sign > 0 else '+')
        if sign > 0:
            out[-1] += L(R[rpos]); rpos += 1; remain -= delta
        else:
            out[-1] += L(Q[qpos]); qpos += 1; remain -= delta - 1
        last = sign
    for _ in range(remain): column()
    flush()
    return 'cs:Z:' + ''.join(out)

def analyze(ref_lens, ref_ns, contigs, aligns, **kw):
    """ref_lens: {name: len}; ref_ns: {name: set of 1-based N positions}; contigs: [(name, seq)]; aligns: list of dict."""
    P = dict(DEFAULTS); P.update(kw)
    by = {}
    cseq = dict(contigs)
    contigs = [(n, q) for n, q in contigs if len(q) >= P['min_contig']]
    for a in aligns:
        cs = build_cs(a, P['ref_seqs'][a['ref']], cseq[a['contig']]) if a.get('delta') is not None else None
        by.setdefault(a['contig'], []).append(M(a['ref'], a['contig'], a['s1'], a['e1'], a['s2'], a['e2'], a['idy'], cs))
    R = dict(local=0, reloc=0, inv=0, trans=0, scf_ext=0, scf_loc=0, scf_reloc=0, scf_inv=0, scf_trans=0,
             mis_contigs=0, mis_bases=0, mio=0, unaligned=0, part=0, part_bases=0, full_bases=0, amb=0, amb_len=0, amb_extra=0,
             half=0, matched_sv=0, mge=0, fragmented=0)
    local_mism = 0; local_ins = 0; local_del = 0; local_indels = []; events = []
    # combined-reference mode (analyze_contigs.py / analyze_misassemblies.py, is_combined_ref)
    labels = P['labels']
    by_ref = {l: [] for l in (labels.values() if labels else [])}
    pairs = {}; combined = dict(istrans=0, scf_istrans=0, potential=0, possible=0)
    def tally(ref, what):
        if labels: by_ref[labels[ref]].append(what)
    def check_potential(seq, sorted_aligns):          # check_for_potential_translocation
        if not labels: return
        prev_end = 0; total = 0; refs = set(); L = len(seq)
        def process(part, align, second=None):
            nonlocal total
            if len(part) - part.count('N') >= P['unaligned_part']:
                for al in [align] + ([second] if second else []):
                    total += 1; tally(al.ref, 'possible'); refs.add(labels[al.ref])
        for i, al in enumerate(sorted_aligns):
            if al.start() > prev_end + 1:
                process(seq[prev_end: al.start()], al, sorted_aligns[i - 1] if i > 0 else None)
            prev_end = al.end()
        if L > prev_end: process(seq[prev_end: L], sorted_aligns[-1])
        if not total: return
        combined['potential'] += 1; combined['possible'] += total
        for r in refs: by_ref[r].append('potential')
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
            if part_unal(real):
                R['part'] += 1; R['part_bases'] += ub - nn
                check_potential(seq, real)
            ref_aligns.append(a); continue
        srt2 = sorted(real, key=lambda x: (x.end(), x.start()))
        ub = unc; nn = 0; pp = 0
        for a in srt2: nn += seq[pp:a.start() - 1].count('N'); pp = a.end()
        nn += seq[pp:].count('N')
        abc = L - ub; acgt = L - seq.count('N')
        is_part = part_unal(srt2)
        if is_part: R['part'] += 1; R['part_bases'] += ub - nn
        if abc < P['unaligned_mis_threshold'] * acgt:
            ctg_aligned += sum(a.len2 for a in srt2)
            for a in srt2: aligned_lengths.append(a.len2); ref_aligns.append(a)
            R['half'] += 1; continue
        # process_misassembled_contig
        prev = srt2[0]; cur_len = prev.len2; is_mis_c = False; cnt = 0; info = []
        for i in range(len(srt2) - 1):
            nxt = srt2[i + 1]
            fake = frag_fake(prev, nxt, ref_lens, P)
            io = excl_overlap(prev, nxt)
            ext, aux = is_mis(prev, nxt, seq, ref_lens, P, fake=fake)
            if ext:
                if prev.ref != nxt.ref: t = 'istrans' if labels and labels[prev.ref] != labels[nxt.ref] else 'trans'
                elif abs(aux['inconsistency']) > P['ext']: t = 'reloc'
                else: t = 'inv'
            else: t = ''
            info.append((io, ext, aux, t, nxt.len2)); prev = nxt
        mge = [False] * len(info)
        if P['large']:
            mge = []
            while len(mge) < len(info):
                idx = len(mge)
                if not info[idx][1] or idx + 1 >= len(info) or not info[idx + 1][1]:
                    mge.append(False); continue
                al1 = srt2[idx]; al2 = srt2[idx + 2]
                if info[idx][3] == info[idx + 1][3] and info[idx][4] <= P['ext'] and al1.ref == al2.ref and al1.pos() == al2.pos():
                    dcc = al2.start() - al1.end() - 1
                    dr2, _ = dist(al1, al2, P)
                    if abs(dr2 - dcc) <= P['ext']:
                        mge.append(True); mge.append(True); continue
                mge.append(False)
        prev = srt2[0]; cal = []
        for i in range(len(srt2) - 1):
            nxt = srt2[i + 1]; io, ext, aux, t, _ = info[i]
            if io: cur_len -= io          # overlap_msg is non-empty iff an overlap was excluded
            inc = aux['inconsistency']; dc = aux['distance_on_contig']; R['mio'] += aux['mio']
            ref_aligns.append(prev)
            if aux['is_sv']:
                R['matched_sv'] += 1
            elif aux['is_scaffold_gap']:
                if abs(inc) > P['ext']: R['scf_ext'] += 1; tally(prev.ref, 'scf_ext')
                else: R['scf_loc'] += 1; tally(prev.ref, 'scf_loc')
            elif ext and mge[i]:
                R['mge'] += 1
            elif ext:
                is_mis_c = True; cnt += 1; cal.append(cur_len); cur_len = 0
                gapns = is_gap_ns(seq, prev, nxt, P)
                if t == 'istrans':
                    combined['istrans'] += 1
                    if gapns: combined['scf_istrans'] += 1
                    a_, b_ = labels[prev.ref], labels[nxt.ref]
                    pairs[(a_, b_)] = pairs.get((a_, b_), 0) + 1; pairs[(b_, a_)] = pairs.get((b_, a_), 0) + 1
                    tally(prev.ref, 'istrans'); tally(nxt.ref, 'istrans')
                else:
                    R[t] += 1; tally(prev.ref, t)
                    if gapns: R['scf_' + t] += 1
                msg = ''
                if t == 'reloc': msg = ', inconsistency = ' + str(inc) + (' [linear representation of circular genome]' if aux['cyclic_moment'] else '')
                if gapns: msg += ', scaffold gap is present'
                note = ','.join(map(lambda x: x.strip().replace('=', 'is'), msg[1:].split(','))) if msg else ''
                events.append(dict(contig=prev.contig, type={'istrans': 'interspecies translocation', 'trans': 'translocation', 'reloc': 'relocation', 'inv': 'inversion'}[t],
                                   start=prev.end(), end=nxt.start(), note=note))
            else:
                cm = aux['cyclic_moment']
                gap_seq = seq[prev.end(): nxt.start() - 1]
                ns_n = gap_seq.count('N'); not_ns = len(gap_seq) - ns_n
                if inc == 0 and cm: pass
                elif inc == 0 and prev.ref != nxt.ref: R['fragmented'] += 1; tally(prev.ref, 'fragmented')
                elif abs(inc) < P['local'] and not_ns <= max(P['min_alignment'], P['local'] - 1):
                    if inc == 0: local_mism += not_ns
                    else:
                        il = abs(inc); local_indels.append(il)
                        if inc < 0: local_ins += il
                        else: local_del += il
                        local_mism += max(0, not_ns - il)
                else:
                    if P['strict_na']: cal.append(cur_len); cur_len = 0
                    R['local'] += 1; tally(prev.ref, 'local')
            prev = nxt
            cur_len += prev.len2 - (-dc if dc < 0 else 0)
        ref_aligns.append(nxt); cal.append(cur_len)
        cl = sum(cal)
        if P['cyclic'] and not P['fragmented'] and len(cal) > 1 and srt2[-1].ref == srt2[0].ref and cl >= 0.95 * ref_lens[srt2[0].ref]:
            ext, aux = is_mis(srt2[-1], srt2[0], seq, ref_lens, P, cyclic_contig=True)
            if not ext and not aux['is_scaffold_gap'] and not aux['is_sv']:
                if not P['strict_na'] or abs(aux['inconsistency']) < P['local']:
                    cal[0] += cal[-1]; cal = cal[:-1]
        aligned_lengths.extend(cal); ctg_aligned += cl
        if is_mis_c: R['mis_contigs'] += 1; R['mis_bases'] += L
        if is_part: check_potential(seq, srt2)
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
    out = dict(R); out.update(combined)
    out.update(by_ref={l: {k: v.count(k) for k in ('reloc', 'trans', 'inv', 'istrans', 'local', 'possible', 'potential', 'scf_ext', 'scf_loc', 'fragmented')} for l, v in by_ref.items()},
               pairs=pairs, used=[[a.ref, a.contig] for a in ref_aligns])
    out.update(aligned_ref_bases=cov, aligned_assembly_bases=ctg_aligned, genome_size=genome_size,
                              na50=na50, la50=la50, nga50=nga50, lga50=lga50,
                              aligned_lengths=sorted(aligned_lengths, reverse=True))
    # analyze_coverage (contigs_analyzer.py master): per-base counts from the cs strings of the used alignments
    mism, ins, dele, indels = local_mism, local_ins, local_del, list(local_indels)
    for a in ref_aligns:
        if a.cigar is None: continue
        for op in CS.findall(a.cigar):
            n = int(op[1:]) if op.startswith(':') else len(op) - 1
            if op.startswith('*'):
                if op[2].upper() != 'N' and op[1].upper() != 'N': mism += 1
            elif op.startswith('+'): indels.append(n); ins += n
            elif op.startswith('-'): indels.append(n); dele += n
    out.update(mismatches=mism, insertions=ins, deletions=dele, indel_lengths=indels, indels=len(indels), indels_length=sum(indels),
               short_indels=sum(1 for i in indels if i <= 5), long_indels=sum(1 for i in indels if i > 5),
               edits_available=all(a.cigar is not None for a in ref_aligns))
    out['subs_per_100kbp'] = mism * 100000.0 / ctg_aligned if cov and ctg_aligned else 0.0
    out['indels_per_100kbp'] = len(indels) * 100000.0 / ctg_aligned if cov and ctg_aligned else 0.0
    n_ns = sum(q.count('N') for _, q in contigs); asm_len = sum(len(q) for _, q in contigs)
    out['uncalled'] = n_ns; out['ns_per_100kbp'] = n_ns * 100000.0 / asm_len if asm_len else 0.0
    out['events'] = events
    out['gff'] = ''.join('\t'.join(map(str, [e['contig'], 'QUAST', 'possible_assembly_error', e['start'], e['end'], '.', '.', '.',
                         ';'.join(['Name=Extensive misassembly', 'type=%s' % e['type']] + (['Note=' + e['note']] if e['note'] else []))])) + '\n' for e in events)
    # genome_analyzer.py: feature coverage
    full = part = total = 0
    feats = P['features']
    if feats:
        regions = [(f[0], f[1], f[2]) for f in feats]
        names = sorted(set(r[0] for r in regions))
        if len(ref_lens) == 1 and len(names) == 1 and names[0] not in ref_lens:
            only = list(ref_lens)[0]; regions = [(only, r[1], r[2]) for r in regions]
        order = [n for n, _ in sorted(contigs, key=lambda c: len(c[1]), reverse=True)]
        blocks = {n: [] for n in order}
        for a in ref_aligns: blocks[a.contig].append(a)
        for (rn, rs, re_) in regions:
            found = 0; done = False
            for n in order:
                for b in blocks[n]:
                    if b.ref != rn: continue
                    if re_ <= b.s1 or b.e1 <= rs: continue
                    elif b.s1 <= rs and re_ <= b.e1:
                        if found == 2: part -= 1
                        found = 1; full += 1; done = True; break
                    elif min(re_, b.e1) - max(rs, b.s1) >= P['min_gene_overlap']:
                        if found == 0: found = 2; part += 1
                if done: break
        total = len(regions)
    out.update(features_full=full, features_partial=part, features_total=total)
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

# ---------------------------------------------------------------------------- B10 R4-WP6 generators
GFF_RE = re.compile(r'(?P<seqname>\S+)\s+\S+\s+(?P<feature>\S+)\s+(?P<start>\d+)\s+(?P<end>\d+)\s+\S+\s+(?P<strand>[\+\-\.]?)\s+\S+\s+(?P<attributes>.+)$', re.I)

def parse_gff_features(text, ftype='all'):
    out = []
    for line in text.split('\n'):
        m = GFF_RE.match(line.rstrip())
        if m and (ftype == 'all' or m.group('feature').lower() == ftype.lower()):
            out.append((re.sub(r'[^\w\._\-]', '_', m.group('seqname').strip()), int(m.group('start')), int(m.group('end'))))
    return out

def parse_sv_bed(text):
    svs = dict(trans=[], inv=[], reloc=[])
    for line in text.split('\n'):
        if line.startswith('#'): continue
        fs = line.split('\t')
        if len(fs) < 7: continue
        try:
            a1 = dict(s=int(fs[1]), e=int(fs[2]), ref=re.sub(r'[^\w\._\-]', '_', fs[0].strip()), type=fs[6])
            a2 = dict(s=int(fs[4]), e=int(fs[5]), ref=re.sub(r'[^\w\._\-]', '_', fs[3].strip()), type=fs[6])
        except ValueError:
            continue
        if a1['ref'] != a2['ref']: svs['trans'].append((a1, a2))
        elif 'INV' in fs[6]: svs['inv'].append((a1, a2))
        elif 'DEL' in fs[6] or 'INS' in fs[6] or 'BND' in fs[6]: svs['reloc'].append((a1, a2))
    return svs

def mutated_alignment_seq(r, refseq, s1, e1, delta, mut):
    """contig bases of an alignment: reference bases with the deletions removed, insertions added, and substitutions (N / IUPAC / other base)."""
    out = []; i = s1 - 1; run_left = None
    d_iter = list(delta); k = 0
    cols_to_next = abs(d_iter[0]) - 1 if d_iter else None
    while i < e1:
        if k < len(d_iter) and cols_to_next == 0:
            d = d_iter[k]; k += 1
            if d > 0: i += 1                           # deletion: reference base absent in the contig
            else: out.append(r.choice('ACGT'))        # insertion
            cols_to_next = abs(d_iter[k]) - 1 if k < len(d_iter) else None
            continue
        c = refseq[i]
        x = r.random()
        if x < mut: c = r.choice([b for b in 'ACGTNRY' if b != c.upper()])
        out.append(c); i += 1
        if cols_to_next is not None: cols_to_next -= 1
    while k < len(d_iter):   # trailing indels cannot occur (delta ends before the last column)
        k += 1
    return ''.join(out)

def rc_seq(sq):
    comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'R': 'Y', 'Y': 'R', 'N': 'N'}
    return ''.join(comp.get(c, c) for c in reversed(sq))

def rand_delta(r, span, dens):
    """delta list for a ref span: a few single-base indels (some consecutive, forming longer indels) not at the ends."""
    delta = []; pos = 0; ins = dele = 0
    while True:
        gap = int(r.expovariate(dens)) + 1
        pos += gap
        if pos >= span - 3: break
        sign = r.choice([1, -1]); run = min(r.choice([1, 1, 1, 2, 3, 7]), span - 4 - pos)
        if run < 1: break
        for k in range(run):
            delta.append((gap if k == 0 else 1) * sign)
            if sign > 0: dele += 1
            else: ins += 1
        pos += run
    return delta, dele, ins

def scenario(r, kind):
    nref = r.choice([1, 2, 2, 3])
    refs = {}
    for i in range(nref):
        L = r.randint(1500, 3000); sq = list(''.join(r.choice('ACGT') for _ in range(L)))
        if r.random() < 0.3:
            st = r.randint(1, L - 60); [sq.__setitem__(p, 'N') for p in range(st, st + r.randint(1, 40))]
        refs['r%d' % i] = ''.join(sq)
    names = list(refs)
    contigs = {}; aligns = []; plan_junctions = []
    for c in range(r.randint(1, 3)):
        parts = []     # (contig bases, align dict without contig coords)
        segs = []
        n = r.choice([2, 3, 3, 4, 5])
        if kind == 'large' and r.random() < 0.6:
            rn = r.choice(names); L = len(refs[rn])
            a1 = r.randint(1, max(1, L // 3)); la = r.randint(120, 300); lm = r.randint(70, 250); lb = r.randint(120, 300)
            mref = r.choice(names)
            st_m = r.randint(1, max(1, len(refs[mref]) - lm - 1))
            if mref == rn: st_m = r.randint(min(L - lm - 1, a1 + la + lb + 800), L - lm - 1) if L - lm - 1 > a1 + la + lb + 800 else st_m
            segs = [(rn, a1, a1 + la - 1, True), (mref, st_m, st_m + lm - 1, r.random() < 0.6), (rn, a1 + la, a1 + la + lb - 1, True)]
            if r.random() < 0.5: segs.append((r.choice(names), r.randint(1, 500), r.randint(600, 900), True))
        elif kind == 'frag' and r.random() < 0.7 and len(names) > 1:
            a, b = r.sample(names, 2); la = r.randint(100, 300); lb = r.randint(100, 300)
            ind1 = r.choice([0, 3, 50, 190, 260]); ind2 = r.choice([0, 3, 50, 190, 260])
            segs = [(a, len(refs[a]) - ind1 - la + 1, len(refs[a]) - ind1, True), (b, 1 + ind2, ind2 + lb, True)]
            if r.random() < 0.4: segs.append((r.choice(names), r.randint(1, 500), r.randint(600, 900), r.random() < 0.7))
        else:
            for _ in range(n):
                rn = r.choice(names); L = len(refs[rn]); ln = r.randint(70, 400)
                s1 = r.randint(1, L - ln - 1)
                segs.append((rn, s1, s1 + ln - 1, r.random() < 0.8))
        # build contig + alignments; gaps/overlaps between consecutive segments in the contig
        contig = ''; coords = []
        for (rn, s1, e1, fw) in segs:
            span = e1 - s1 + 1
            delta, dele, ins = rand_delta(r, span, r.choice([0.0, 0.005, 0.02, 0.05]) or 1e-9)
            piece = mutated_alignment_seq(r, refs[rn], s1, e1, delta, r.choice([0.0, 0.01, 0.04]))
            if not fw: piece = rc_seq(piece)
            gap = r.choice([0, 0, 0, -30, -5, 3, 40, 120, 250])
            if gap > 0:
                nrun = r.random() < 0.3
                contig += ('N' * gap) if nrun else ''.join(r.choice('ACGT') for _ in range(gap))
            start = len(contig) + 1
            if gap < 0 and len(contig) + gap >= 0:
                contig = contig[:len(contig) + gap]; start = len(contig) + 1
            contig += piece
            end = len(contig)
            coords.append((rn, s1, e1, start, end, fw, delta))
        name = 'c%d' % c
        contigs[name] = contig
        for (rn, s1, e1, st, en, fw, delta) in coords:
            s2, e2 = (st, en) if fw else (en, st)
            aligns.append(dict(contig=name, ref=rn, s1=s1, e1=e1, s2=s2, e2=e2, idy=r.choice([100.0, 99.5, 98.0, 97.0]), delta=delta))
        plan_junctions.append((name, coords))
    return refs, contigs, aligns, plan_junctions

def svs_text(r, plan):
    rows = []
    for name, coords in plan:
        for (a, b) in zip(coords, coords[1:]):
            if r.random() < 0.6:
                j = lambda: r.randint(-120, 120)
                if a[0] != b[0]:
                    rows.append('\t'.join(map(str, [a[0], max(1, a[2] + j()), a[2] + 30, b[0], max(1, b[1] + j()), b[1] + 30, 'BND'])))
                elif a[5] != b[5]:
                    lo, hi = min(a[1], a[2], b[1], b[2]), max(a[1], a[2], b[1], b[2])
                    rows.append('\t'.join(map(str, [a[0], max(1, lo + j()), lo + 40, a[0], hi - 40, hi + j() if hi + j() > 0 else hi, 'INV'])))
                else:
                    ss = min(a[2], b[1]); se = max(a[2], b[1])
                    rows.append('\t'.join(map(str, [a[0], max(1, ss + j()), ss + 20, a[0], max(1, se + j()), se + 20, r.choice(['DEL', 'INS', 'BND', 'DEL', 'QuastDEL'])])))
    if r.random() < 0.3: rows.append('# comment')
    if r.random() < 0.3: rows.append('chrX\tabc\t12\tchrX\t30\t40\tDEL')
    return '\n'.join(rows) + '\n'

def gen_wp6(seed, n, kind):
    out = []
    for k in range(n):
        r = random.Random(seed * 100003 + k * 7919 + hash(kind) % 1000 * 0)
        refs, contigs, aligns, plan = scenario(r, kind)
        # ref N sets
        ref_ns = {nm: {i + 1 for i, ch in enumerate(sq) if ch == 'N'} for nm, sq in refs.items()}
        opts = dict(cyclic=r.random() < 0.5, strict_na=r.random() < 0.2, ext=r.choice([1000, 1000, 500, 2000]), local=r.choice([200, 200, 100]),
                    scaffold=r.choice([10000, 1000]), min_alignment=r.choice([65, 65, 100]),
                    ambiguity_usage=r.choice(['one', 'one', 'all', 'none']))
        extra = {}
        if kind == 'large':
            opts.update(large=True, ext=r.choice([1000, 7000]), cyclic=False, min_alignment=r.choice([65, 500]), min_contig=r.choice([0, 0, 200]))
        if kind == 'frag':
            opts.update(fragmented=True, frag_indent=r.choice([200, 200, 50, 0, 300]), ext=max(opts['ext'], 500))
            opts['frag_indent'] = min(opts['frag_indent'], opts['ext'])
        if kind == 'sv':
            txt = svs_text(r, plan); extra['sv_bed'] = txt; opts['svs'] = parse_sv_bed(txt)
        if kind == 'feat':
            lines = []
            for i in range(r.randint(3, 25)):
                rn = r.choice(list(refs)); L = len(refs[rn]); ln = r.randint(80, 500); st = r.randint(1, L - ln - 1)
                lines.append('%s\tsrc\t%s\t%d\t%d\t.\t+\t.\tID=g%d;Name=x' % (rn, r.choice(['gene', 'gene', 'CDS']), st, st + ln - 1, i))
            if r.random() < 0.2:
                lines = [l.replace('r0', 'chrUnknown') for l in lines]
            txt = '\n'.join(lines) + '\n'; ftype = r.choice(['gene', 'all']); extra['features_gff'] = txt; extra['feature_type'] = ftype
            opts['features'] = parse_gff_features(txt, ftype); opts['min_gene_overlap'] = r.choice([100, 100, 30])
        exp = analyze({k2: len(v) for k2, v in refs.items()}, ref_ns, list(contigs.items()), aligns, ref_seqs=refs, **opts)
        o2 = {k2: v for k2, v in opts.items() if k2 not in ('svs', 'features')}
        out.append(dict(kind=kind, refs=refs, contigs=contigs, aligns=aligns, opts=o2, extra=extra, expected=exp))
    return out

# ---------------------------------------------------------------------------- R33a: metaQUAST with -R (metaquast.py)
def meta(refs, contigs, aligns, unique_mapping=False, **kw):
    """refs: {ref name: {sequence id: length}}; aligns use combined names <ref>_<seq> (correct_meta_references).
    Combined run (--combined-ref, --ambiguity-usage all), partition_contigs, per-reference runs that reuse the combined
    alignments (--reuse-combined-alignments), the summary of save_combined_ref_stats."""
    opts = dict(min_idy=90.0, min_contig=500); opts.update(kw)
    lens = {r + '_' + s: l for r, m in refs.items() for s, l in m.items()}
    labels = {r + '_' + s: r for r, m in refs.items() for s in m}
    copts = dict(opts)
    if not unique_mapping: copts['ambiguity_usage'] = 'all'
    comb = analyze(lens, {}, contigs, aligns, labels=labels, **copts)
    names = sorted(refs)
    aligned = {r: set() for r in names}
    for ref, contig in comb['used']: aligned[labels[ref]].add(contig)
    per = []
    for r in names:
        sub = [(n, q) for n, q in contigs if n in aligned[r]]
        rl = {r + '_' + s: l for s, l in refs[r].items()}
        ids = {n for n, _ in sub}
        single = analyze(rl, {}, sub, [a for a in aligns if a['ref'] in rl and a['contig'] in ids], **opts) if sub else None
        per.append(dict(name=r, contigs=[n for n, _ in sub], report=single,
                        combined=comb['by_ref'][r]))
    matrix = [[comb['pairs'].get((a, b), 0) if a != b else 0 for b in names] for a in names]
    inter = [sum(matrix[i]) + comb['by_ref'][r]['possible'] for i, r in enumerate(names)]
    used = set().union(*aligned.values()) if aligned else set()
    return dict(references=names, combined=comb, per_reference=per, matrix=matrix, intergenomic=inter,
                not_aligned=[n for n, _ in contigs if n not in used])

def gen_meta(seed, n):
    rnd = random.Random(seed); cases = []
    pool = ['ecoli', 'bsub', 'yeast-1', 'Acid.b']
    while len(cases) < n:
        names = rnd.sample(pool, rnd.choice([2, 2, 3]))
        refs = {r: {'s%d' % i: rnd.randint(4000, 12000) for i in range(rnd.choice([1, 1, 2]))} for r in names}
        chroms = [(r + '_' + s, l) for r, m in refs.items() for s, l in m.items()]
        kw = dict(cyclic=rnd.random() < 0.5, strict_na=rnd.random() < 0.15, fragmented=rnd.random() < 0.25,
                  ext=rnd.choice([1000, 1000, 500]), local=rnd.choice([200, 200, 100]), scaffold=rnd.choice([10000, 1000]),
                  min_alignment=rnd.choice([65, 65, 100]), unaligned_part=rnd.choice([500, 500, 200]))
        unique = rnd.random() < 0.2
        contigs = []; aligns = []; cruns = []
        for c in range(rnd.randint(2, 6)):
            L = rnd.choice([rnd.randint(200, 499), rnd.randint(800, 6000), rnd.randint(1500, 6000)])
            seq = ['A'] * L; nruns = []
            for _ in range(rnd.choice([0, 0, 1, 2])):
                if L > 250:
                    st = rnd.randint(0, L - 220); ln = min(rnd.choice([5, 10, 40, 200]), L - st)
                    for p in range(st, st + ln): seq[p] = 'N'
                    nruns.append([st, ln])
            nm = 'c%d' % c; contigs.append((nm, ''.join(seq))); cruns.append(nruns)
            def add(ch, cs, ln, idy, at_end=False):
                name, rl = ch; ln = min(ln, L - cs + 1, rl - 1)
                if ln < 40: return
                rp = rnd.randint(1, rl - ln)
                strand = rnd.random() < 0.8
                if at_end:
                    off = rnd.choice([0, 0, rnd.randint(0, 150), rnd.randint(150, 400)])
                    rp = max(1, (rl - ln + 1 - off) if at_end == 'tail' else 1 + off); strand = True
                s2, e2 = (cs, cs + ln - 1) if strand else (cs + ln - 1, cs)
                aligns.append(dict(contig=nm, ref=name, s1=rp, e1=rp + ln - 1, s2=s2, e2=e2, idy=idy))
            mode = rnd.choice(['chain', 'chain', 'chain', 'repeat', 'full', 'none', 'frag'])
            if mode == 'none': continue
            if mode == 'full':
                ln = L - rnd.choice([0, 0, 3, 8])
                for _ in range(rnd.randint(1, 3)): add(rnd.choice(chroms), 1, ln, rnd.choice([100.0, 100.0, 99.5, 91.0]))
            elif mode == 'frag':
                half = L // 2
                first = rnd.choice(chroms)
                same = [c_ for c_ in chroms if c_[0] != first[0] and c_[0].split('_')[0] == first[0].split('_')[0]]
                add(first, 1, half, 100.0, 'tail')
                add(rnd.choice(same) if same and rnd.random() < 0.7 else rnd.choice(chroms), half + 1, L - half, 100.0, 'head')
            else:
                pos = rnd.choice([1, 1, 300, 700])
                prev = rnd.choice(chroms)
                for _ in range(rnd.choice([1, 2, 2, 3, 4])):
                    if pos > L - 70: break
                    ln = rnd.randint(65, max(66, min(2500, L - pos + 1)))
                    ch = prev if rnd.random() < 0.45 else rnd.choice(chroms); prev = ch
                    idy = rnd.choice([100.0, 99.5, 96.0, 92.0, 89.0])
                    add(ch, pos, ln, idy)
                    if mode == 'repeat' and rnd.random() < 0.6: add(rnd.choice(chroms), pos, ln, idy)
                    pos = max(1, pos + ln + rnd.choice([0, 0, -30, 3, 150, 300, 700]))
        exp = meta(refs, contigs, aligns, unique_mapping=unique, **kw)
        reports = [exp['combined']] + [p['report'] for p in exp['per_reference'] if p['report']]
        if any(x < 0 for r in reports for x in r['aligned_lengths']): continue
        keys = ('reloc', 'inv', 'trans', 'istrans', 'scf_istrans', 'potential', 'possible', 'local', 'scf_ext', 'scf_loc', 'scf_reloc', 'scf_inv', 'scf_trans',
                'mis_contigs', 'mis_bases', 'mio', 'unaligned', 'part', 'full_bases', 'part_bases', 'amb', 'amb_extra', 'fragmented',
                'aligned_assembly_bases', 'aligned_ref_bases', 'genome_size', 'na50', 'nga50', 'la50', 'lga50', 'aligned_lengths', 'genome_fraction', 'duplication_ratio')
        slim = lambda r: {k: r[k] for k in keys} if r else None
        exp['combined'] = dict(slim(exp['combined']), events=[[e['contig'], e['type'], e['start'], e['end']] for e in exp['combined']['events']])
        for p in exp['per_reference']: p['report'] = slim(p['report'])
        cases.append(dict(refs=refs, contigs=[[nm_, len(q), r] for (nm_, q), r in zip(contigs, cruns)], aligns=aligns, opts=kw, unique=unique, expected=exp))
    return cases

if __name__ == '__main__' and sys.argv[1] == 'genwp6':
    for c in gen_wp6(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]):
        print(json.dumps(c, separators=(',', ':')))
    sys.exit(0)

if __name__ == '__main__':
    if sys.argv[1] == 'selftest': selftest()
    elif sys.argv[1] == 'genmeta':           # R33a: metaQUAST -R (combined reference), one JSON case per line
        for c in gen_meta(int(sys.argv[2]), int(sys.argv[3])): print(json.dumps(c, separators=(',', ':')))
    elif sys.argv[1] == 'genamb': json.dump(gen_amb(int(sys.argv[2]), int(sys.argv[3])), sys.stdout, separators=(',', ':'))
    else: json.dump(gen(int(sys.argv[2]), int(sys.argv[3])), sys.stdout)
