#!/usr/bin/env python3
"""Independent oracle for SGA ASQG text (R7-WP3): SGUtil::loadASQG record loop (ASQG::HeaderRecord / VertexRecord / EdgeRecord::parse, SQG tokenizeRecord and
TagValue::fromString, Overlap/Match/SeqCoord/Interval operator>>) and Bigraph::writeASQG (HeaderRecord / VertexRecord / EdgeRecord::write, TagValue::toTagString, C++ float
output). Transcribed from the text of jts/sga master (read via curl, nothing compiled or run). The graph itself is the model of sga_remodel_oracle.py (same directory):
its Graph is built from the PARSED text, processed (super repeats, duplicates, optional identical removal, containment rounds) and written.

usage: sga_asqg_oracle.py <seed> <n_cases> <out.jsonl>
"""
import json
import os
import random
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sga_remodel_oracle as R  # noqa: E402


def f32(x):
    return struct.unpack('f', struct.pack('f', x))[0]


def cfloat(x):
    return '%g' % f32(x)  # ostream << float: precision 6, %g


class AsqgError(Exception):
    pass


def tag_value(field, typ):
    parts = field.split(':')
    if len(parts) != 3:
        raise AsqgError('tag ' + field)
    v = parts[2]
    # stringstream >> int / float: the longest valid numeric prefix; no digits = failure
    import re
    m = re.match(r'[+-]?\d+' if typ == 'i' else r'[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?', v)
    if not m:
        raise AsqgError('tag value ' + field)
    return int(m.group(0)) if typ == 'i' else f32(float(m.group(0)))


def parse_asqg(text, load_min, max_edges, exact):
    lines = text.split('\n')
    if lines and lines[-1] == '':
        lines.pop()
    stage = 0
    ol = er = cn = te = None
    vertices, overlaps, warnings = [], [], []
    for ln, rec in enumerate(lines):
        if len(rec) < 2:
            raise AsqgError('short record')
        tag = rec[:2]
        toks = rec.split('\t')
        if tag == 'HT':
            if stage != 0:
                raise AsqgError('header')
            for t in toks[1:]:
                f = t[:2]
                if f == 'OL': ol = tag_value(t, 'i')
                if f == 'ER': er = tag_value(t, 'f')
                if f == 'CN': cn = tag_value(t, 'i')
                if f == 'TE': te = tag_value(t, 'i')
        elif tag == 'VT':
            if stage == 0:
                stage = 1
            if stage != 1:
                raise AsqgError('vertex')
            if len(toks) < 3:
                raise AsqgError('vertex incomplete')
            ss = False
            for t in toks[3:]:
                if t[:2] == 'SS':
                    ss = tag_value(t, 'i') == 1
            vertices.append([toks[1], toks[2], ss])
        elif tag == 'ED':
            if stage == 1:
                stage = 2
            if stage != 2:
                raise AsqgError('edge')
            if len(toks) < 2:
                raise AsqgError('edge incomplete')
            f = toks[1].split()
            if len(f) < 10:
                raise AsqgError('overlap')
            overlaps.append([f[0], f[1]] + [int(x) for x in f[2:8]] + [int(f[8]) != 0, int(f[9])])
        else:
            raise AsqgError('unknown tag')
    if te is None:
        warnings.append('Warning: ASQG does not have transitive tag')
    opts = dict(errorRate=er if er is not None else 0.0, minOverlap=ol if ol is not None else 0, hasTransitive=True if te is None else te != 0,
                exactMode=exact, loadMinOverlap=load_min, maxEdges=max_edges, containmentHeader=None if cn is None else cn != 0)
    return opts, vertices, overlaps, warnings


def small_repeat_resolve(g, min_diff):
    """SGSmallRepeatResolveVisitor (SGVisitors.cpp) over StringGraph::visit: returns whether any edge pair was deleted; postvisit sweeps red edges."""
    modified = False
    for x in g.vs():
        changed = False
        for d in (0, 1):
            xe = [e for e in x.edges if e.dir == d]
            if len(xe) < 2 or len(xe) > 10:
                continue
            xy = xe[-1]
            xy_len, x_longest = xy.coord.length(), xe[0].coord.length()
            if xy_len == x_longest:
                continue
            yx, y = xy.twin, xy.end
            ye = [e for e in y.edges if e.dir == yx.dir]
            if len(ye) > 10:
                continue
            yx_len = yx.coord.length()
            y_longest = 0
            for yz in ye:
                if yz is yx:
                    continue
                y_longest = max(y_longest, yz.coord.length())
            if y_longest > yx_len and x_longest - xy_len > min_diff and y_longest - yx_len > min_diff:
                x.edges.remove(xy)
                y.edges.remove(yx)
                changed = True
        modified = changed or modified
    for v in g.vs():
        v.edges = [e for e in v.edges if e.color != R.RED]
    return modified


def process_and_write(opts, vertices, overlaps, remove_identical, remove_contained, resolve=0):
    g = R.Graph(opts['errorRate'], opts['minOverlap'], opts['hasTransitive'], opts['exactMode'])
    if opts['containmentHeader'] is not None:
        g.has_containment = opts['containmentHeader']
    for vid, seq, ss in vertices:
        v = R.Vertex(vid, seq)
        if ss:
            v.contained = True
            g.has_containment = True
        g.V[vid] = v
    for (i1, i2, s1, e1, l1, s2, e2, l2, rc_, nd) in overlaps:
        o = R.Overlap(i1, i2, R.Match(R.Coord(s1, e1, l1), R.Coord(s2, e2, l2), rc_, nd))
        if o.m.min_len() >= opts['loadMinOverlap']:
            g.create_edges(o, True, opts['maxEdges'])
    g.super_repeat()
    g.duplicate()
    if remove_identical:
        g.identical()
    if remove_contained:
        while g.has_containment:
            g.contain_remove()
    resolved = 0
    if resolve > 0:
        for v in g.vs():
            R.A.std_sort(v.edges, lambda a, b: a.seqlen() < b.seqlen())
        while small_repeat_resolve(g, resolve):
            resolved += 1
    out = ['\t'.join(['HT', 'VN:i:1', 'ER:f:' + cfloat(opts['errorRate']), 'OL:i:%d' % opts['minOverlap'], 'CN:i:%d' % (1 if g.has_containment else 0),
                      'TE:i:%d' % (1 if opts['hasTransitive'] else 0)])]
    for v in g.vs():
        out.append('\t'.join(['VT', v.id, v.seq]))
    for v in g.vs():
        for e in v.edges:
            ovr = e.overlap()
            if ovr.id[0] <= ovr.id[1]:
                if not ovr.m.containment() or e.dir == 0:
                    m = ovr.m
                    out.append('ED\t%s %s %d %d %d %d %d %d %d %d' % (ovr.id[0], ovr.id[1], m.c[0].s, m.c[0].e, m.c[0].l, m.c[1].s, m.c[1].e, m.c[1].l, 1 if m.rc else 0, m.nd))
    return '\n'.join(out) + '\n'


def render(c, rng):
    """ASQG text of a generated graph case with randomised header tags."""
    lines = []
    hdr = ['HT', 'VN:i:1']
    if rng.random() < 0.9:
        hdr.append('ER:f:%s' % rng.choice([cfloat(c['errorRate']), '%.3f' % c['errorRate'], '%e' % c['errorRate']]))
    if rng.random() < 0.9:
        hdr.append('OL:i:%d' % c['minOverlap'])
    if rng.random() < 0.3:
        hdr.append('IN:Z:reads.fa')
    if rng.random() < 0.6:
        hdr.append('CN:i:%d' % rng.choice([0, 1]))
    if rng.random() < 0.7:
        hdr.append('TE:i:%d' % (1 if c['hasTransitive'] else 0))
    if rng.random() < 0.1:
        pass
    else:
        lines.append('\t'.join(hdr))
    for vid, seq, ss in c['vertices']:
        lines.append('\t'.join(['VT', vid, seq] + (['SS:i:1'] if ss else (['SS:i:0'] if rng.random() < 0.2 else []))))
    for o in c['overlaps']:
        lines.append('ED\t%s %s %d %d %d %d %d %d %d %d' % (o[0], o[1], o[2], o[3], o[4], o[5], o[6], o[7], 1 if o[8] else 0, o[9]))
    text = '\n'.join(lines)
    return text + ('\n' if rng.random() < 0.85 else '')


def error_cases():
    base = 'HT\tVN:i:1\tER:f:0.05\tOL:i:10\tTE:i:0\nVT\tr1\tACGTACGTAC\nVT\tr2\tCGTACGTACG\n'
    bad = [
        ('XX\tfoo\n', 'unknown tag'),
        ('H\n', 'short record'),
        ('VT\tr1\tACGT\nHT\tVN:i:1\n', 'header after vertex'),
        ('HT\tVN:i:1\nED\ta b 0 3 4 0 3 4 0 0\n', 'edge before any vertex'),
        (base + 'ED\tr1 r2 1 9 10 0 8 10 0 0\nVT\tr3\tACGT\n', 'vertex after edge'),
        ('HT\tVN:i:1\nVT\tr1\n', 'incomplete vertex'),
        ('HT\tVN:i:1\tOL:i\nVT\tr1\tAC\n', 'bad tag'),
        ('HT\tVN:i:1\tOL:i:x\nVT\tr1\tAC\n', 'non numeric tag'),
        (base + 'ED\tr1 r2 1 9 10 0 8\n', 'short overlap'),
        (base + 'ED\n', 'edge incomplete'),
        (base + '\nVT\tr9\tAC\n', 'empty line'),
    ]
    return [dict(kind='error', text=t, loadMinOverlap=0, maxEdges=128, exact=False, note=n) for t, n in bad]


def main():
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    rows = []
    tries = 0
    while len(rows) < n and tries < n * 12:
        tries += 1
        try:
            c = R.gen_case(rng)
            text = render(c, rng)
            load_min = c['loadMinOverlap']
            resolve = rng.choice([0, 0, 0, 1, 3, 5, 10, 20])
            opts, verts, ovs, warns = parse_asqg(text, load_min, c['maxEdges'], c['exact'])
            written = process_and_write(opts, verts, ovs, c['removeIdentical'], c['removeContained'], resolve)
        except (AssertionError, AsqgError):
            continue
        rows.append(dict(kind='ok', text=text, loadMinOverlap=load_min, maxEdges=c['maxEdges'], exact=c['exact'], removeIdentical=c['removeIdentical'],
                         removeContained=c['removeContained'], resolveSmallRepeatLength=resolve, options=opts, vertices=verts, overlaps=ovs, warnings=warns, written=written))
    for e in error_cases():
        try:
            parse_asqg(e['text'], 0, 128, False)
            raise SystemExit('error case parsed: ' + e['note'])
        except AsqgError:
            rows.append(e)
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print(len(rows), 'cases', sum(1 for r in rows if r['kind'] == 'ok'), 'ok', tries, 'tries', file=sys.stderr)


if __name__ == '__main__':
    main()
