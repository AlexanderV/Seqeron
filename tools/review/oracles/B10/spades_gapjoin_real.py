#!/usr/bin/env python3
"""Real-binary search for rows where the SSW (local alignment) gap joiner changes the SPAdes scaffolds, i.e. where `LAGapJoiner` and `HammingGapJoiner` of `CompositeGapAnalyzer` differ (R22b, F1312).

Two haplotypes differ by a 1-3 base deletion (or insertion) inside a short overlap (24-44 bases) of two contigs: the left contig is covered by reads of haplotype H1, the right one by reads of haplotype H2 (H2 = H1 with the indel),
paired fragments span the junction (mate 1 read from H1, mate 2 from H2).  The two contigs share no (k+1)-mer (both halves of the overlap are shorter than k+1), so they are scaffolded, and joining them needs an alignment
with an indel.  The row's `genome` is H1 + H2; read specs index into that string (the compact form of spades_paired_real.py).
Variants (patched K*/configs/pe_params.info as in spades_pe_variants_real.py, then `spades-core` again): base and nola (`use_la_gap_joiner false`: Hamming only).
Usage: python3 -I spades_gapjoin_real.py SEED N OUT.jsonl"""
import json, os, random, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_paired_real as pr  # noqa: E402
import spades_mp_real as mr  # noqa: E402
import spades_pe_variants_real as pv  # noqa: E402


def run_nola(row):
    reads = pv.rows_reads(row)
    libs = [dict(l, idx=list(range(l['idx'][0], l['idx'][1])), type='pe') for l in row['libs']]
    with tempfile.TemporaryDirectory() as w:
        base = mr.run_real(w, row['ks'], libs, reads)
        if base is None:
            return None
        k = row['ks'][-1]
        cfg = f'{w}/out/K{k}/configs/pe_params.info'
        txt = open(cfg).read()
        assert 'use_la_gap_joiner true' in txt
        open(cfg, 'w').write(txt.replace('use_la_gap_joiner true', 'use_la_gap_joiner false', 1))
        for stale in (f'{w}/out/K{k}/final_contigs.fasta', f'{w}/out/K{k}/scaffolds.fasta'):
            os.path.exists(stale) and os.remove(stale)
        subprocess.run(['/usr/libexec/spades/spades-core', f'{w}/out/K{k}/configs/config.info'], cwd=w, capture_output=True, text=True)
        fc, fs = f'{w}/out/K{k}/final_contigs.fasta', f'{w}/out/K{k}/scaffolds.fasta'
        nola = dict(contigs=pr.fasta(fc) if os.path.exists(fc) else [], scaffolds=pr.fasta(fs) if os.path.exists(fs) else [])
        return dict(base=dict(contigs=base['contigs'], scaffolds=base['scaffolds']), nola=nola, beforeRr=base['before_rr'], log=base['log'], libData=base['lib_data'])


def gen(seed, n, outp):
    rng = random.Random(seed)
    rows, tried = [], 0
    while len(rows) < n:
        tried += 1
        k = rng.choice([21, 25, 33])
        ks = [k] if rng.random() < 0.7 else [21, k] if k > 21 else [21]
        rl = 100
        ov = rng.randint(2 * 10, min(2 * k, 56))
        indel = rng.choice([1, 1, 2, 3]) * rng.choice([1, -1])
        left, right = rng.randint(900, 1500), rng.randint(900, 1500)
        g = pr.rs(rng, left + right)                     # H1 over G coordinates [0, left + right)
        lend = left                                       # contig A = G[0, lend), contig B starts at lend - ov
        p = rng.randint(lend - ov + 8, lend - 8)          # indel position inside the overlap
        if indel < 0:
            h2 = g[:p] + g[p - indel:]                    # deletion of -indel bases
        else:
            h2 = g[:p] + pr.rs(rng, indel) + g[p:]        # insertion
        shift = lambda x: x if x <= p else x + indel      # G coordinate -> H2 coordinate
        genome = g + h2
        off2 = len(g)
        ins, sd = rng.choice([250, 300, 400]), 20
        cov = rng.choice([24, 30, 40])
        def spec(start, strand):
            return [start, strand, []]
        # left-only fragments (H1), right-only (H2), spanning (mate 1 from H1, mate 2 from H2)
        nl = int(cov * lend / (2 * rl)); nr = int(cov * (len(h2) - (lend - ov + 0)) / (2 * rl)); nsp = int(cov * ins / (2 * rl) * 2)
        frags = []
        for _ in range(nl):
            fl = max(rl + 2, int(rng.gauss(ins, sd)))
            if fl > lend: continue
            f0 = rng.randint(0, lend - fl); frags.append((f0, f0 + fl, 0, 0))
        for _ in range(nr):
            fl = max(rl + 2, int(rng.gauss(ins, sd)))
            lo = shift(lend - ov)
            if fl > len(h2) - lo: continue
            f0 = rng.randint(lo, len(h2) - fl); frags.append((f0, f0 + fl, 1, 1))
        for _ in range(nsp):
            fl = max(2 * rl + 2, int(rng.gauss(ins, sd)))
            f0 = rng.randint(max(0, lend - fl + 20), lend - rl)           # mate 1 inside A (H1 coordinates, ends before lend)
            f1 = shift(f0 + fl)                                           # fragment end in H2 coordinates
            if f1 - rl < shift(lend - ov) or f1 > len(h2): continue
            frags.append((f0, f1, 0, 1))
        reads = []
        for f0, f1, h1, h2_ in frags:
            fwd = rng.random() < 0.5
            if h1 == 0 and h2_ == 0:
                a, b = f0, f1 - rl
            elif h1 == 1 and h2_ == 1:
                a, b = f0 + off2, f1 - rl + off2
            else:
                a, b = f0, f1 - rl + off2
            first, second = (spec(a, 0), spec(b, 1)) if fwd else (spec(b, 1), spec(a, 0))
            reads += [first, second]
        libs = [dict(idx=[0, len(reads) // 2], orient='fr', type='pe', insert=float(ins), sd=float(sd))]
        row = dict(id=len(rows), mode='gapjoin', ks=ks, genome=genome, readLength=rl, reads=[sp[0] * 2 + sp[1] for sp in reads], edits={}, libs=libs,
                   overlap=ov, indel=indel, indelPos=p - (lend - ov))
        res = run_nola(row)
        if res is None:
            continue
        row.update(res)
        diff = res['base']['scaffolds'] != res['nola']['scaffolds'] or res['base']['contigs'] != res['nola']['contigs']
        row['differs'] = diff
        rows.append(row)
        print(len(rows), 'tried', tried, 'ov', ov, 'indel', indel, 'DIFF' if diff else 'same', 'scaffolds', [len(s) for s in res['base']['scaffolds']], flush=True)
    with open(outp, 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')


if __name__ == '__main__':
    gen(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3])
