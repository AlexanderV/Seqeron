#!/usr/bin/env python3
"""R10 oracle for the -variants.fa output of SGA's SGSmoothingVisitor (jts/sga master src/StringGraph/SGVisitors.cpp l.524-790, SGWalk.cpp getString, Edge.cpp getLabel,
Util.cpp writeFastaRecord, Thirdparty/stdaln.c; read as text, never compiled).  Same graphs and sga assemble order as sga_smooth_oracle.py (containment rounds, simplify, N smoothing
rounds with ONE visitor object, simplify); the walk search is the transcription of string_graph_oracle.py (variant_walks).  What is new and independent of the C# code:
  * the walk strings are built natively from the model graph's Edge objects exactly as SGWalk::getString does (start sequence, label = unmatched twin coordinate of the end sequence,
    reverse-complement when the running comp flips, reverseAll for an antisense first edge) -- not from oriented nodes;
  * the interior offsets (sense / antisense branches of SGSmoothingVisitor::visit), the kept-walk choice, the empty-interior shortcut, aln_stdaln via sga_stdaln_oracle.stdaln,
    the cumulative gap length, the checks and the record text: header 'variant-N/0' for the kept walk, 'variant-N/i IGD:<double> ITD:<double> MID: <int> InternalCigar:<cigar>' for the others
    (C++ ostream double = %g with 6 significant digits), writeFastaRecord ('>' id ' ' length, 80 columns), N = m_numRemovedTotal (incremented per removed bubble over all rounds).
usage: sga_variants_oracle.py <seed> <n_cases> <out.jsonl>
"""
import json, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sga_remodel_oracle as R  # noqa: E402
import sga_simplify_oracle as P  # noqa: E402
import string_graph_oracle as S  # noqa: E402
import sga_smooth_oracle as SM  # noqa: E402
import sga_stdaln_oracle as AL  # noqa: E402

SENSE, ANTISENSE = 0, 1


def label(e):
    """Edge::getLabel"""
    seq = e.twin.coord.complement().sub(e.end.seq)
    return R.rc(seq) if e.comp == 1 else seq


def walk_string(start, edges):
    """SGWalk::getString(SGWT_START_TO_END)"""
    out = start.seq
    rev_all = bool(edges) and edges[0].dir == ANTISENSE
    if rev_all:
        out = out[::-1]
    cur = 0
    for e in edges:
        s = label(e)
        if cur == 1:
            s = R.rc(s)
        if rev_all:
            s = s[::-1]
        cur = cur if e.comp == 0 else 1 - cur
        out += s
    return out[::-1] if rev_all else out


class Units(SM.ModelUnits):
    def __init__(self, g):
        super().__init__(g)
        self.out = [[] for _ in range(2 * self.units)]
        idx = {v.id: i for i, v in enumerate(self.vs)}
        for i, v in enumerate(self.vs):
            for e in v.edges:
                frm = 2 * i + e.dir
                to = 2 * idx[e.end.id] + (e.dir ^ e.comp)
                self.out[frm].append([frm, to, e.seqlen(), e.coord.length(), e.twin.coord.length(), frm, to, e])   # [7] = the model Edge


def pct(x):
    return 'nan' if x != x else '%g' % x


def smooth_vertex(mu, u, o, red, cnt, log):
    if mu.dead[u] or u in red:
        return
    for d in range(2):
        x = u * 2 + d
        if len(mu.out[x]) <= 1:
            continue
        if any(e[1] // 2 in red for e in mu.out[x]):
            return
        walks = S.variant_walks(mu, x, o)
        if not walks:
            continue
        medges = [[e[7] for e in w] for w in walks]            # model Edge lists
        start = mu.vs[u]
        degenerate, sel, selcov = False, -1, 0
        mox, moy = 10 ** 9, 10 ** 9
        for i, w in enumerate(medges):
            if len(w) <= 1:
                degenerate = True
            cov = sum(w[j].end.cov for j in range(len(w) - 1))
            if cov > selcov or selcov == 0:
                sel, selcov = i, cov
            mox = min(mox, w[0].coord.length())
            moy = min(moy, w[-1].twin.coord.length())
        fulls, inter = [], []
        for w in medges:
            full = walk_string(start, w)
            last = w[-1].end
            if w[0].dir == ANTISENSE:
                ps, pe = len(last.seq) - moy, len(full) - (len(start.seq) - mox)
            else:
                ps, pe = len(start.seq) - mox, len(full) - (len(last.seq) - moy)
            fulls.append(full)
            inter.append(full[ps:pe] if pe > ps else '')
        stats = [None] * len(walks)
        fail = degenerate
        for i in range(len(walks)):
            if i == sel:
                continue
            a, b = inter[sel], inter[i]
            if not a or not b:
                ml = max(len(a), len(b)); st = dict(cols=ml, diff=ml, gap=ml, maxgap=0, cigar='')
            else:
                r = AL.stdaln(a, b)
                st = dict(cols=r['columns'], diff=r['diff'], gap=r['gap'], maxgap=r['maxgap'], cigar=r['cigar'])
            stats[i] = st
            pd = st['diff'] / st['cols'] if st['cols'] else float('nan')
            pg = st['gap'] / st['cols'] if st['cols'] else float('nan')
            if pd > o['maxdiv']: fail = True
            if pg > o['maxgapdiv']: fail = True
            if st['maxgap'] > o['maxindel']: fail = True
        if fail:
            continue
        def rec(name, seq):
            lines = ''.join(seq[k:k + 80] + '\n' for k in range(0, len(seq), 80))
            return '>%s %d\n%s' % (name, len(seq), lines)
        k = 0
        log['text'] += rec('variant-%d/%d' % (log['n'], k), fulls[sel]); k += 1
        for i in range(len(walks)):
            if i == sel:
                continue
            st = stats[i]
            ig = st['gap'] / st['cols'] if st['cols'] else float('nan')
            it = st['diff'] / st['cols'] if st['cols'] else float('nan')
            log['text'] += rec('variant-%d/%d IGD:%s ITD:%s MID: %d InternalCigar:%s' % (log['n'], k, pct(ig), pct(it), st['maxgap'], st['cigar']), fulls[i]); k += 1
        onsel = {e[1] // 2 for e in walks[sel]}
        for i, w in enumerate(walks):
            if i == sel:
                continue
            for j in range(len(w) - 1):
                un = w[j][1] // 2
                if un not in onsel:
                    red.add(un)
        cnt['complex' if len(walks) > 2 else 'simple'] += 1
        log['n'] += 1


def run(c):
    g = P.load(c)
    P.simplify(g)
    o = dict(maxdist=5000, maxwalks=10, maxdiv=c.get('maxdiv', SM.f32(0.05)), maxgapdiv=c.get('maxgapdiv', SM.f32(0.01)), maxindel=c.get('maxindel', 20), cumulative=True)
    cnt = dict(simple=0, complex=0)
    log = dict(text='', n=0)
    for _ in range(c['rounds']):
        mu = Units(g)
        red = set()
        for u in range(mu.units):
            smooth_vertex(mu, u, o, red, cnt, log)
        for u in sorted(red):
            v = mu.vs[u]
            for e in list(v.edges):
                e.end.edges.remove(e.twin)
            v.edges = []
            del g.V[v.id]
    P.simplify(g)
    return dict(vertices=P.dump(g), simple=cnt['simple'], complex=cnt['complex'], variants=log['text'])


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    rows, tries = [], 0
    while len(rows) < n and tries < n * 20:
        tries += 1
        try:
            c = SM.gen_case(rng)
            c['rounds'] = rng.choice([3, 3, 1, 2])
            c['maxdiv'] = rng.choice([SM.f32(0.05), SM.f32(0.05), 0.15])          # -d (default 0.05f)
            c['maxgapdiv'] = rng.choice([SM.f32(0.01), SM.f32(0.01), 0.12])        # -g (default 0.01f); relaxed so that indel branches (gap fraction > 0.01 on ~50 columns) are removed and logged with I/D cigars
            c['maxindel'] = rng.choice([20, 20, 2])                                # --max-indel (cumulative gap length)
            c['exp'] = run(c)
        except (AssertionError, KeyError, ValueError):
            continue
        rows.append(c)
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print(len(rows), 'cases', tries, 'tries;', sum(1 for r in rows if r['exp']['variants']), 'with variants;', sum(r['exp']['simple'] for r in rows), 'simple',
          sum(r['exp']['complex'] for r in rows), 'complex', file=sys.stderr)


if __name__ == '__main__':
    main()
