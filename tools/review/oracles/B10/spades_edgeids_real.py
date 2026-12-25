#!/usr/bin/env python3
"""Real-binary edge-id oracle of the SPAdes graph (R20a, F1403): the integer ids of the edges of the final graph of the apt `spades.py --only-assembler -t 1` 3.15.5.

Every row is a generated genome (modes long | short | tangle of spades_mp_real.make_genome), one paired-end library (insert 300, sd 25, fr), the real `-k` list, and
`real` = [[id, sequence], ...] read from `assembly_graph_after_simplification.gfa` (segment names are `EdgeId::int_id()`, one per conjugate pair, sequence of that edge).
`log` = the counters of spades_paired_real.parse_log (edge pairs, index sizes, ...).

usage:  python3 -I spades_edgeids_real.py gen SEED_START N OUT.jsonl          N seeds x 3 modes (rows are numbered by seed * 10 + mode)
        python3 -I spades_edgeids_real.py saves ROW.jsonl ROW_ID OUTDIR       one real run with the checkpoints of the graph pack written to OUTDIR/out/K*/saves/
                                                                              (a patched copy of /usr/share/spades/configs: info_printers.*.save_graph_pack true), and
                                                                              `ids` of every saved stage (00 construction, 01 raw simplification, 02 simplification, ...)
Row format: reads = start * 2 + strand, sparse edits (spades_paired_real.materialize). Nothing here is built from downloaded code (the binary is the installed apt package)."""
import json, os, random, shutil, struct, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_paired_real as pr, spades_mp_real as mr  # noqa: E402


def gfa(path):
    out = []
    for l in open(path):
        if l.startswith('S\t'):
            p = l.rstrip('\n').split('\t')
            out.append((int(p[1]), p[2]))
    return out


def one(seed, mode):
    rng = random.Random(seed)
    ks = rng.choice([[21], [21], [33], [25], [21, 33], [21, 33, 55]])
    rl = 100
    err = rng.choice([0.0, 0.002, 0.004])
    if mode == 'gaps':
        # coverage holes that the gap closer joins with spanning pairs: several merges in one CompressAllVertices (B10 r30a, F2707)
        k = ks[0]
        genome, segs = '', []
        for i in range(rng.randint(3, 6)):
            ln = rng.randint(350, 800)
            if i:
                ov = rng.randint(12, k - 1)
                genome += pr.rs(rng, ln)
                segs.append([segs[-1][1] - ov, len(genome)])
            else:
                genome = pr.rs(rng, ln)
                segs.append([0, ln])
        pairs = pr.sim_pairs(rng, genome, segs, rl, 300, 25, rng.choice([20, 30]), err, 'fr', 12)
    else:
        genome = mr.make_genome(rng, mode)
        pairs = pr.sim_pairs(rng, genome, [[0, len(genome)]], rl, 300, 25, rng.choice([20, 30, 60]), err, 'fr', 0)
    specs = []
    with tempfile.TemporaryDirectory() as w:
        with open(w + '/1.fa', 'w') as a, open(w + '/2.fa', 'w') as b:
            for j, (x, y) in enumerate(pairs):
                specs += [x, y]
                a.write(f'>p{j}/1\n{pr.materialize(genome, rl, x)}\n')
                b.write(f'>p{j}/2\n{pr.materialize(genome, rl, y)}\n')
        args = ['spades.py', '--only-assembler', '-o', w + '/out', '-k', ','.join(map(str, ks)), '-t', '1', '--disable-gzip-output',
                '--pe1-1', w + '/1.fa', '--pe1-2', w + '/2.fa', '--pe1-fr']
        subprocess.run(args, capture_output=True, text=True)
        g = w + '/out/assembly_graph_after_simplification.gfa'
        if not os.path.exists(g):
            return None
        log = pr.parse_log(w + '/out/spades.log')
        return dict(id=seed, mode=mode, ks=ks, genome=genome, readLength=rl, reads=[sp[0] * 2 + sp[1] for sp in specs],
                    edits={str(i): sp[2] for i, sp in enumerate(specs) if sp[2]},
                    libs=[dict(idx=[0, len(pairs)], orient='fr', type='pe', insert=300.0, sd=25.0)], real=gfa(g), log=log)


def uleb(b, p):
    v = s = 0
    while True:
        c = b[p]
        p += 1
        v |= (c & 0x7f) << s
        s += 7
        if not c & 0x80:
            return v, p


def parse_grseq(path):
    """`io::binary::GraphIO` (.grseq): reserved vertex / edge ids, vertex count, per vertex (id, conj id) and its outgoing pairs (edge id, conj id, end vertex, conj start, `Sequence` = 8-byte size + 2-bit words)."""
    b = open(path, 'rb').read()
    p = 0
    vres, p = uleb(b, p)
    eres, p = uleb(b, p)
    vc, p = uleb(b, p)
    edges = []
    for _ in range(vc):
        v1, p = uleb(b, p)
        v2, p = uleb(b, p)
        while True:
            e1, p = uleb(b, p)
            if e1 == 0:
                break
            e2, p = uleb(b, p)
            en1, p = uleb(b, p)
            en2, p = uleb(b, p)
            n = struct.unpack_from('<Q', b, p)[0]
            p += 8
            nw = (n + 31) // 32
            words = struct.unpack_from('<%dQ' % nw, b, p)
            p += 8 * nw
            seq = ''.join('ACGT'[(words[i // 32] >> (2 * (i % 32))) & 3] for i in range(n))
            edges.append((e1, e2, v1, en1, seq))
    return vres, eres, edges


def saves(src, row_id, out):
    row = next(r for r in map(json.loads, open(src)) if str(r['id']) == row_id)
    cfg = out + '/cfg'
    shutil.copytree('/usr/share/spades/configs', cfg)
    p = cfg + '/debruijn/detail_info_printer.info'
    txt = open(p).read()
    for name in ['before_first_gap_closer', 'before_simplification', 'before_post_simplification', 'final_simplified', 'final_gap_closed', 'before_repeat_resolution']:
        i = txt.index(name)
        j = txt.index('{', i) + 1
        txt = txt[:j] + '\n       save_graph_pack true' + txt[j:]
    open(p, 'w').write(txt)
    reads = [pr.materialize(row['genome'], row['readLength'], [v // 2, v % 2, row['edits'].get(str(i), [])]) for i, v in enumerate(row['reads'])]
    with open(out + '/1.fa', 'w') as a, open(out + '/2.fa', 'w') as b:
        for j in range(len(reads) // 2):
            a.write(f'>p{j}/1\n{reads[2 * j]}\n')
            b.write(f'>p{j}/2\n{reads[2 * j + 1]}\n')
    subprocess.run(['spades.py', '--only-assembler', '-o', out + '/out', '-k', ','.join(map(str, row['ks'])), '-t', '1', '--disable-gzip-output',
                    '--pe1-1', out + '/1.fa', '--pe1-2', out + '/2.fa', '--pe1-fr', '--configs-dir', cfg], capture_output=True, text=True)
    for d in sorted(os.listdir(glob_k(out) + '/saves')):
        _, _, ed = parse_grseq(f'{glob_k(out)}/saves/{d}/graph_pack.grseq')
        print(d, len(ed), sorted(min(e[0], e[1]) for e in ed)[:12])


def glob_k(out):
    return out + '/out/' + sorted(x for x in os.listdir(out + '/out') if x.startswith('K'))[-1]


if __name__ == '__main__':
    if sys.argv[1] == 'gen':
        s0, n, outp = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
        with open(outp, 'a') as f:
            for s in range(s0, s0 + n):
                for mi, mode in ([(3, 'gaps')] if os.environ.get('GAPS') else enumerate(('long', 'short', 'tangle'))):
                    r = one(s * 10 + mi, mode)
                    if r:
                        f.write(json.dumps(r, separators=(',', ':')) + '\n')
    else:
        saves(sys.argv[2], sys.argv[3], sys.argv[4])
