"""Oracle for B10 R6-WP2: IDBA-UD --pre_correction, ScaffoldGraph scaffolding, long reads (SequenceAssembler.AssembleIdbaUd / ScaffoldIdba).

Independent transcription of loneknightpy/idba (master, opened as text with curl):
  release/idba_ud.cpp            main (pre_correction branch, read_level_2..5 -> long_reads), Scaffold, AddPairs, AlignReads(library)
  graph/scaffold_graph.cpp/.h    ScaffoldGraph: Initialize, BuildContigToScaffoldMap, BuildEdges, AddEdge, RefreshEdges, ParseEdges,
                                 FilterEdges, IsConnected, RemoveTransitiveConnections, ExtendPath, Assemble, ExpectedEdges
  graph/scaffold_graph_path.h, scaffold_graph_vertex.h, contig_graph_path.h, contig_builder.h   (path size, Append, ReverseComplement, Assemble)
  basic/math.cpp                 NormalCDF + normal_cdf_table (idba_normal_cdf_table.txt = the 5000 table values digit for digit)
  assembly/assembly_utility.cpp  AlignReads (unique placements), EstimateDistance, ReadHashAlignerRecords, AssemblyInfo::read_length
  sequence/sequence_io.cpp       ReadLibrary (TrimN), misc/hash_aligner.h HashAlignerRecord::ReverseComplement
The hash graph / HashAligner / CorrectReads / EstimateDistance and the ContigGraph pipeline are imported from idba_oracle.py / idba_contig_graph_oracle.py
(verified in R4-WP9a/b).  Conventions fixed because the reference is not reproducible: single thread; a trailing odd read of a library is ignored;
sd = 0 libraries are not generated (NormalCDF of +-inf / NaN is undefined behaviour in the reference).

  python3 idba_scaffold_oracle.py scaffold <seed> <n> <out.jsonl>     scaffolding of given contigs + libraries
  python3 idba_scaffold_oracle.py pipeline <seed> <n> <out.jsonl>     pre-correction + contig-graph pipeline + long reads + scaffolds
"""
import json, math, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import idba_oracle as B
import idba_contig_graph_oracle as A

rc = B.rc
CDF = [float(x) for x in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'idba_normal_cdf_table.txt')).read().split(',')]
M32 = 0xFFFFFFFF


def s32(x):
    x &= M32
    return x - (1 << 32) if x >= (1 << 31) else x


def normal_cdf(x):
    if x < 0:
        return 1 - normal_cdf(-x)
    index = int(x * 1000 + 0.5)
    return 1 if index >= 5 * 1000 else CDF[index]


def trim_n(read):
    n = len(read)
    while n > 0 and read[n - 1] not in 'ACGT':
        n -= 1
    return read[:n]


def hash_record_rc(r):
    """HashAlignerRecord::ReverseComplement"""
    to = r['ref_length'] - r['ref_from']
    frm = r['ref_length'] - r['ref_to']
    r['ref_from'], r['ref_to'] = frm, to
    to = r['query_length'] - r['query_from']
    frm = r['query_length'] - r['query_to']
    r['query_from'], r['query_to'] = frm, to
    r['is_reverse'] = not r['is_reverse']
    return r


# ----------------------------------------------------------------------------------------------------------------
# ScaffoldGraph
# ----------------------------------------------------------------------------------------------------------------

class SV:
    def __init__(self, vid, nodes, dists):
        self.id, self.nodes, self.dists, self.used = vid, list(nodes), list(dists), False


def path_rc(nodes, dists):
    return [(c, not r) for c, r in reversed(nodes)], list(reversed(dists))


class ScaffoldGraph:
    def __init__(self, k, contigs, min_pairs):
        self.k, self.contigs, self.min_pairs = k, contigs, min_pairs
        self.vertices = [SV(i, [(i, False)], []) for i in range(len(contigs))]
        self.pairs = []
        self.info = []  # (read_length, coverage, mean, sd) per level

    def csize(self, a):
        return len(self.contigs[a[0]])

    def path_size(self, nodes, dists):
        return (sum(len(self.contigs[c]) for c, _ in nodes) + sum(dists)) & M32

    def set_library_info(self, level, read_length, coverage, mean, sd):
        while len(self.info) < level + 1:
            self.info.append((0, 0.0, 0.0, 0.0))
        self.info[level] = (read_length, coverage, mean, sd)

    def lib(self, level):
        return self.info[level] if level < len(self.info) else (0, 0.0, 0.0, 0.0)

    def adaptor_path(self, a):
        v = self.vertices[a[0]]
        return path_rc(v.nodes, v.dists) if a[1] else (v.nodes, v.dists)

    def build_map(self):
        self.c2s, self.c2p = {}, {}
        for v in self.vertices:
            for strand in range(2):
                cur = (v.id, bool(strand))
                nodes, dists = self.adaptor_path(cur)
                d = 0
                for j, n in enumerate(nodes):
                    if n in self.c2s:
                        self.c2s[n] = None
                        self.c2p[n] = -1
                    else:
                        self.c2s[n] = cur
                        self.c2p[n] = d
                    if j + 1 < len(nodes):
                        d += self.csize(n)
                        d += dists[j]

    def get_edges(self, a):
        return self.out_edges[a[0]] if not a[1] else self.in_edges[a[0]]

    def edge_from(self, e):
        edge, rev = e
        return (edge['to'][0], not edge['to'][1]) if rev else edge['from']

    def edge_to(self, e):
        edge, rev = e
        return (edge['from'][0], not edge['from'][1]) if rev else edge['to']

    def add_edge(self, level, frm, to, d):
        for e in self.get_edges(frm):
            if e[0]['level'] == level and self.edge_to(e) == to:
                e[0]['values'].append(d)
                return
        edge = dict(level=level, **{'from': frm, 'to': to}, values=[d], dead=False, distance=0)
        self.edge_data.append(edge)
        a = (edge, False)
        self.get_edges(self.edge_from(a)).append(a)
        a = (edge, True)
        self.get_edges(self.edge_from(a)).append(a)

    def build_edges(self):
        self.build_map()
        self.in_edges = [[] for _ in self.vertices]
        self.out_edges = [[] for _ in self.vertices]
        self.edge_data = []
        for level, pf, pt, pd in self.pairs:
            cf = (pf >> 1, bool(pf & 1))
            ct = (pt >> 1, bool(pt & 1))
            f, t = self.c2s.get(cf), self.c2s.get(ct)
            if f is None or t is None or f[0] == t[0]:
                continue
            nodes, dists = self.adaptor_path(f)
            ps = self.path_size(nodes, dists)
            dist = s32(pd - ((ps - ((self.c2p[cf] + self.csize(cf)) & M32)) & M32) - self.c2p[ct])
            self.add_edge(level, f, t, dist)

    def refresh_edges(self):
        for v in self.vertices:
            for strand in range(2):
                lst = self.get_edges((v.id, bool(strand)))
                lst[:] = [e for e in lst if not e[0]['dead']]

    def filter_edges(self, min_pairs, min_length):
        for v in self.vertices:
            for strand in range(2):
                for e in self.get_edges((v.id, bool(strand))):
                    if e[0]['dead']:
                        continue
                    f, t = self.edge_from(e), self.edge_to(e)
                    fv, tv = self.vertices[f[0]], self.vertices[t[0]]
                    if (len(e[0]['values']) < min_pairs
                            or s32(self.path_size(fv.nodes, fv.dists)) < min_length
                            or s32(self.path_size(tv.nodes, tv.dists)) < min_length):
                        e[0]['dead'] = True
        self.refresh_edges()

    def expected_edges(self, level, len1, len2, distance):
        read_length, coverage, mean, sd = self.lib(level)
        frm = max(0, int(len1 - mean - 2 * sd))
        to = max(0, len1 - read_length)
        frm = frm - len1 - distance
        to = to - len1 - distance
        total = 0.0
        for i in range(frm, to):
            expected = i + mean
            left = read_length - expected
            right = min(len2, int(mean + 2 * sd)) - expected
            total += normal_cdf(right / sd) - normal_cdf(left / sd)
        if to - frm == 0:
            return float('nan')
        p = total / (to - frm)
        return p * (to - frm) * coverage / 2

    def parse_edges(self):
        for v in self.vertices:
            for strand in range(2):
                for e in self.get_edges((v.id, bool(strand))):
                    edge = e[0]
                    if edge['dead']:
                        continue
                    edge['values'].sort()
                    edge['distance'] = (1 << 30) if not edge['values'] else edge['values'][len(edge['values']) // 2]
                    f, t = self.edge_from(e), self.edge_to(e)
                    fv, tv = self.vertices[f[0]], self.vertices[t[0]]
                    expected = self.expected_edges(edge['level'], s32(self.path_size(fv.nodes, fv.dists)),
                                                   s32(self.path_size(tv.nodes, tv.dists)), edge['distance'])
                    _, _, mean, sd = self.lib(edge['level'])
                    rate = 0.3
                    if (len(edge['values']) < expected * rate
                            or edge['distance'] > 0.75 * mean
                            or edge['distance'] < -2 * sd - self.k):
                        edge['dead'] = True
        self.refresh_edges()

    def live_edges(self, level, cur):
        return [e for e in self.get_edges(cur) if e[0]['level'] == level and not e[0]['dead']]

    def is_connected(self, level, frm, to):
        qu = [frm]
        self.vertices[frm[0]].used = True
        time, index, found = 0, 0, False
        while True:
            time += 1
            if not (time < 500 and index < len(qu) and not found):
                break
            cur = qu[index]
            index += 1
            for e in self.live_edges(level, cur):
                t = self.edge_to(e)
                if t == to:
                    found = True
                    break
                elif not self.vertices[t[0]].used:
                    qu.append(t)
                    self.vertices[t[0]].used = True
        for q in qu:
            self.vertices[q[0]].used = False
        return found

    def remove_transitive(self, level):
        for v in self.vertices:
            for strand in range(2):
                cur = (v.id, bool(strand))
                edges = self.live_edges(level, cur)
                if len(edges) < 2:
                    continue
                for e in edges:
                    e[0]['dead'] = True
                    if not self.is_connected(level, cur, self.edge_to(e)):
                        e[0]['dead'] = False

    def extend_path(self, level, nodes, dists):
        cur = nodes[-1]
        edges = self.live_edges(level, cur)
        if len(edges) != 1:
            return False
        nxt = self.edge_to(edges[0])
        rev_next = (nxt[0], not nxt[1])
        if len(self.live_edges(level, rev_next)) != 1:
            return False
        if self.vertices[nxt[0]].used:
            return False
        self.vertices[nxt[0]].used = True
        nodes.append(nxt)
        dists.append(edges[0][0]['distance'])
        return True

    def assemble(self, level):
        paths = []
        for v in self.vertices:
            if v.used:
                continue
            nodes, dists = [(v.id, False)], []
            v.used = True
            for strand in range(2):
                while self.extend_path(level, nodes, dists):
                    pass
                nodes[:] = [(c, not r) for c, r in reversed(nodes)]
                dists.reverse()
            path_nodes, path_dists = [], []
            for i, a in enumerate(nodes):
                sn, sd_ = self.adaptor_path(a)
                for j, n in enumerate(sn):
                    path_nodes.append(n)
                    if len(path_nodes) > 1:
                        path_dists.append((0 if i == 0 else dists[i - 1]) if j == 0 else sd_[j - 1])
            paths.append((path_nodes, path_dists))
        for v in self.vertices:
            v.used = False
        return paths

    def sequence(self, nodes, dists):
        out = ''
        for i, (c, r) in enumerate(nodes):
            s = rc(self.contigs[c]) if r else self.contigs[c]
            if i == 0:
                out = s
            else:
                d = dists[i - 1]
                if d <= 0:
                    out += s[min(-d, len(s)):]
                else:
                    out += 'N' * d + s
        return out

    def initialize(self, paths):
        self.vertices = [SV(i, n, d) for i, (n, d) in enumerate(paths)]


def add_pairs(g, level, reads, contigs, o, read_length):
    ali = B.Aligner(o['seed'], o['minLen'], 2, contigs)
    recs = []
    for r in reads:
        a = ali.align(r, int(len(r) * o['similar']))
        recs.append(None if a is None else dict(query_from=0, query_to=len(r), query_length=len(r), ref_id=a['cid'], ref_from=a['ref_from'],
                                                  ref_to=a['ref_to'], ref_length=a['n'], match_length=a['match'], is_reverse=a['rev']))
    mean, sd, _ = B.estimate_distance(reads, contigs, o['seed'], o['minLen'], o['similar'])
    if mean < 0 or mean != mean or sd != sd or sd > 2 * mean:
        return None
    aligned = [0] * len(contigs)
    for r in recs:
        if r is not None:
            aligned[r['ref_id']] += 1
    sum_cov = sum_len = 0.0
    for i, c in enumerate(contigs):
        if len(c) > o['minLen']:
            sum_cov += aligned[i]
            sum_len += len(c) - read_length + 1
    mean_cov = sum_cov / sum_len if sum_len != 0 else float('nan')
    for i in range(0, len(reads) - 1, 2):
        r1, r2 = recs[i], recs[i + 1]
        if r1 is None or r2 is None:
            continue
        r2 = dict(r2)
        hash_record_rc(r2)
        if (r1['ref_length'] > o['minLen'] and r2['ref_length'] > o['minLen']
                and r1['ref_from'] - r1['query_from'] > r1['ref_length'] - mean - 3 * sd
                and r2['ref_to'] + r2['query_length'] - r2['query_to'] < mean + 3 * sd
                and r1['ref_id'] != r2['ref_id']):
            d = int(mean - (r1['ref_length'] - (r1['ref_from'] - r1['query_from'])) - (r2['ref_to'] + r2['query_length'] - r2['query_to']))
            g.pairs.append((level, r1['ref_id'] * 2 + int(r1['is_reverse']), r2['ref_id'] * 2 + int(r2['is_reverse']), d))
    g.set_library_info(level, read_length, mean_cov, mean, sd)
    return [mean, sd]


def scaffold(contigs, maxk, libraries, o):
    """idba_ud.cpp Scaffold: returns [per level: {scaffolds, lib, edges}]"""
    libs = [[trim_n(r) for r in lib] for lib in libraries]
    g = ScaffoldGraph(maxk, contigs, o['minPairs'])
    main = libs[0]
    read_length = sorted(len(r) for r in main)[len(main) // 2] if main else 0
    infos = []
    for level, lib in enumerate(libs):
        infos.append(add_pairs(g, level, lib, contigs, o, read_length))
    out = []
    for level in range(len(libs)):
        g.build_edges()
        g.filter_edges(g.min_pairs, int(g.lib(level)[3] * 4))
        g.parse_edges()
        edges = sum(1 for e in g.edge_data if not e['dead'] and e['level'] == level)
        g.remove_transitive(level)
        paths = g.assemble(level)
        out.append(dict(scaffolds=[g.sequence(n, d) for n, d in paths], lib=infos[level], edges=edges))
        g.initialize(paths)
    return out


# ----------------------------------------------------------------------------------------------------------------
# idba_ud main with --pre_correction, long reads, scaffolding
# ----------------------------------------------------------------------------------------------------------------

def idba_ud(c):
    o = A.Opt(c)
    reads = list(c['reads'])
    longs = list(c.get('longReads', [])) + [r for lib in c.get('libs', []) for r in lib]
    ks = c['ks']
    lens = sorted(len(r) for r in reads)
    read_length = lens[len(lens) // 2]
    if c.get('pre') and not o.no_correct:
        k = (ks[0] + ks[-1]) // 2
        hg = A.first_graph(reads + longs, k, o.min_count)
        hg.first = (k == ks[0])
        _, contigs, _ = A.assemble_stage(hg, k, ks[-1], o)
        reads, _ = B.correct_reads(reads, contigs, o.seed, o.min_contig, o.similar, o.max_mismatch)
    old_extra = []
    old_k = 0
    contigs = graph_contigs = None
    for idx, k in enumerate(ks):
        if idx == 0:
            hg = A.first_graph(reads + longs, k, o.min_count)
            hg.first = True
        else:
            pieces = list(contigs) + old_extra + list(graph_contigs)
            hg = A.iterate_graph(reads + longs, pieces, sum(map(len, contigs)), old_k, k, o.min_support)
            hg.first = False
        graph_contigs, contigs, infos = A.assemble_stage(hg, k, ks[-1], o)
        if idx < len(ks) - 1:
            ali = B.Aligner(o.seed, o.min_contig, 2, contigs)
            recs = [ali.align(r, int(len(r) * o.similar)) for r in reads]
            mean, sd, pairs = B.estimate_distance(reads, contigs, o.seed, o.min_contig, o.similar)
            if not o.no_correct:
                reads, contigs = B.correct_reads(reads, contigs, o.seed, o.min_contig, o.similar, o.max_mismatch)
            valid = not (mean < 0 or mean != mean or sd != sd or sd > 2 * mean)
            old_extra = []
            if valid and not o.no_local:
                local = A.local_assembly(reads, contigs, recs, ks[idx + 1], o, mean, sd, read_length)
                old_extra = [p for lst in local for p in lst]
        old_k = k
    final = [x for x in contigs if len(x) >= o.min_contig]
    res = dict(final=final, lastContigs=list(contigs))
    if c.get('scaffold'):
        so = dict(seed=o.seed, minLen=o.min_contig, similar=o.similar, minPairs=c['minPairs'])
        res['scaffold'] = scaffold(list(contigs), ks[-1], [c['reads']] + [lib for lib in c.get('libs', []) if lib], so)
    return res


# ----------------------------------------------------------------------------------------------------------------
# case generation
# ----------------------------------------------------------------------------------------------------------------

def gen_pairs(rng, g, n_pairs, rl, ins, ins_sd, err):
    n = len(g)
    reads = []
    for _ in range(n_pairs):
        f = int(rng.gauss(ins, ins_sd))
        f = max(rl + 5, min(f, n))
        s = rng.randrange(0, n - f + 1)
        frag = g[s:s + f]
        if rng.random() < 0.5:
            frag = rc(frag)
        reads.append(A.mutate(frag[:rl], rng, err))
        reads.append(A.mutate(rc(frag)[:rl], rng, err))
    return reads


def gen_scaffold_case(rng):
    n = rng.randint(900, 1500)
    g = ''.join(rng.choice('ACGT') for _ in range(n))
    rl = rng.randint(36, 56)
    cuts = sorted(rng.sample(range(120, n - 120), rng.randint(2, 6)))
    contigs, prev = [], 0
    for c in cuts:
        gap = rng.choice([-12, -3, 0, 4, 10, 25, 40])
        end = c
        if end - prev >= 30:
            contigs.append(g[prev:end])
        prev = max(end + gap, prev)
    contigs.append(g[prev:])
    contigs = [x if rng.random() < 0.5 else rc(x) for x in contigs]
    order = list(range(len(contigs)))
    rng.shuffle(order)
    contigs = [contigs[i] for i in order]
    nlib = rng.choice([1, 1, 2, 3])
    libs = []
    for lv in range(nlib):
        ins = [rng.choice([160, 200, 260]), rng.choice([400, 550]), rng.choice([700, 850])][lv]
        sd = [rng.choice([8, 15, 25]), rng.choice([30, 50]), rng.choice([60, 90])][lv]
        cov = rng.choice([10, 14, 20])
        npairs = max(10, n * cov // (2 * rl))
        libs.append(gen_pairs(rng, g, npairs, rl, ins, sd, rng.choice([0.0, 0.003, 0.01])))
    if rng.random() < 0.08:
        libs[-1] = libs[-1][:6]  # too few pairs -> invalid / empty library
    return dict(contigs=contigs, maxk=rng.choice([21, 31, 41]), libs=libs, minLen=rng.choice([30, 60, 100, 200]),
                minPairs=rng.choice([1, 2, 3, 3, 3, 5]), seed=rng.choice([16, 20, 30]), similar=rng.choice([0.9, 0.95]))


def gen_pipeline_case(rng):
    n = rng.randint(500, 1000)
    g = A.gen_genome(rng, n)
    rl = rng.randint(50, 70)
    dips = [rng.randrange(0, n - 120) for _ in range(rng.choice([1, 2, 3]))]
    reads = A.gen_reads(rng, g, rl, rng.choice([22, 30, 40]), rng.choice([180, 250, 300]), rng.choice([8, 15, 25]),
                        rng.choice([0.003, 0.01, 0.02]), dips)
    kmin = rng.choice([15, 17, 21])
    ks = [kmin]
    for _ in range(rng.randint(1, 3)):
        ks.append(ks[-1] + rng.choice([4, 6, 8]))
    ks = [x for x in ks if x < rl]
    c = dict(reads=reads, ks=ks, minLen=rng.choice([30, 45, 60]), minSupport=rng.choice([1, 1, 2]), minCount=rng.choice([2, 2, 3]),
             correct=rng.random() < 0.9, seed=rng.choice([14, 16, 20]), similar=rng.choice([0.9, 0.95]), maxMismatch=rng.choice([2, 3]),
             bubble=rng.random() < 0.85, coverage=rng.random() < 0.85, local=rng.random() < 0.85,
             innerMinK=rng.choice([10, 11, 13]), innerStep=rng.choice([4, 5, 6]),
             pre=rng.random() < 0.75, scaffold=rng.random() < 0.8, minPairs=rng.choice([1, 2, 3]))
    if rng.random() < 0.3:
        c['longReads'] = [g[s:s + rng.randint(150, 300)] for s in (rng.randrange(0, n - 300) for _ in range(rng.randint(2, 6)))]
    if rng.random() < 0.35:
        c['libs'] = [gen_pairs(rng, g, max(10, n * 20 // (2 * rl)), rl, rng.choice([400, 480]), rng.choice([20, 40]), 0.005)]
    return c


def main():
    mode = sys.argv[1]
    seed, n, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    rows, tries = [], 0
    while len(rows) < n and tries < n * 8:
        tries += 1
        try:
            if mode == 'scaffold':
                c = gen_scaffold_case(rng)
                o = dict(seed=c['seed'], minLen=c['minLen'], similar=c['similar'], minPairs=c['minPairs'])
                c['exp'] = scaffold(c['contigs'], c['maxk'], c['libs'], o)
            else:
                c = gen_pipeline_case(rng)
                if len(c['ks']) < 2 or ((c['ks'][0] + c['ks'][-1]) // 2) % 2 == 0:
                    continue
                r = idba_ud(c)
                c['exp'] = r['final']
                if 'scaffold' in r:
                    c['expScaffold'] = r['scaffold']
        except (B.Cycle, ZeroDivisionError):
            continue
        rows.append(c)
    with open(out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print(mode, len(rows), 'cases', tries, 'tries', file=sys.stderr)


if __name__ == '__main__':
    main()
