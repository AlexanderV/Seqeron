#!/usr/bin/env python3
"""Real-binary oracle for `velveth -strand_specific` and `velveth -sam` / `-bam` (R15b, F1250-F1251): velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8; the banner prints 1.2.09; samtools only converts
the SAM text into the BAM the same velveth reads).

One row per assembly (jsonl):
  kind strand : `velveth o k -strand_specific [-reference ref.fa] -short|-shortPaired -fasta reads.fa` + `velvetg o -exp_cov auto ...`.
                Fields: name, polya (reads starting with A^k: velvetg's undefined unguarded read, F1190, decides there; see the test), k, refs, reads, paired, ins, sd, cut, roadmaps (Roadmaps file, header field double_strand = 0), pregraph, contigs (as written, not canonicalised), binary.
  kind sam    : `velveth o k -reference -fasta ref.fa -short|-shortPaired -sam x.sam` and the same with `-bam x.bam`.
                Fields: name, k, refheaders (the FASTA header lines), refs, sam (the lines of x.sam), bam (base64 of x.bam), paired, ins, sd, cut, strand (also -strand_specific), seqs (the read part of the Sequences file:
                [name, category, sequence, [[refid, pos], ...]]), roadmaps, pregraph, contigs, contigs_bam (the BAM run must equal), binary.
Scenarios: strand = unpaired reads of one orientation, reads of both orientations, pairs (second read hashed as its reverse complement), with and without a reference; sam = exact / diverged / repeat-bearing references,
soft clips, deletions, insertions, secondary records of one read (same name, same flag), unmapped records, reverse-strand records, pairs with /1 /2 flags, singletons in a paired file, lower-case and N bases,
references named name:start-finish (both strands), several references.

Usage: python3 -I velvet_sam_strand_real_oracle.py OUT.jsonl [SEED [COUNT]]      (needs velveth velvetg samtools on PATH; the rows are then gzipped with gzip_corpora.py)."""
import base64, json, os, random, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))


def fasta(fn):
    out, s = [], []
    if not os.path.exists(fn):
        return out
    for l in open(fn):
        if l.startswith('>'):
            if s: out.append(''.join(s)); s = []
        else: s.append(l.strip())
    if s: out.append(''.join(s))
    return out


def run(cmd, cwd): return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)


def genome(rng, G, repeat):
    g = ''.join(rng.choice('ACGT') for _ in range(G))
    if repeat:
        L0 = rng.choice([40, 60, 100]); a = rng.randrange(0, G // 2 - L0); b = rng.randrange(G // 2, G - L0)
        g = g[:b] + g[a:a + L0] + g[b + L0:]
    return g


def mutate(rng, r, err):
    return ''.join(rng.choice([x for x in 'ACGT' if x != c]) if rng.random() < err else c for c in r) if err else r


def diverge(rng, g, snp):
    return ''.join(rng.choice([b for b in 'ACGT' if b != c]) if rng.random() < snp else c for c in g)


def parse_sequences(path):
    """The read part of the Sequences file: [name, category, sequence, maps]; references (category 6) are skipped."""
    rows, cur = [], None
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('>'):
            name, idx, cat = line[1:].split('\t')
            cur = [name, int(cat), '', []]
            rows.append(cur)
        elif line.startswith('M\t'):
            _, rid, pos = line.split('\t')
            cur[3].append([int(rid), int(pos)])
        else:
            cur[2] += line
    return [r for r in rows if r[1] != 6]


def write_fasta(path, seqs, headers=None):
    open(path, 'w').write(''.join(f'>{headers[i] if headers else "r" + str(i)}\n{s}\n' for i, s in enumerate(seqs)))


def sim_single(rng, g, L, cov, err):
    reads = []
    for _ in range(int(len(g) * cov / L)):
        st = rng.randrange(0, len(g) - L + 1); r = mutate(rng, g[st:st + L], err)
        reads.append(rc(r) if rng.random() < 0.5 else r)
    return reads


def sim_pairs(rng, g, L, cov, ins, sd, err, aligned_second=True):
    reads = []
    for _ in range(int(len(g) * cov / (2 * L))):
        f = max(int(rng.gauss(ins, sd)), L + 1); f = min(f, len(g)); st = rng.randrange(0, len(g) - f + 1); frag = g[st:st + f]
        a, b = frag[:L], rc(frag[-L:])
        if rng.random() < 0.5: a, b = rc(b), rc(a)
        reads += [mutate(rng, a, err), mutate(rng, b, err)]
    return reads


def strand_row(rng, ci):
    g = genome(rng, rng.choice([500, 800, 1200]), rng.random() < 0.6)
    L = rng.choice([36, 50, 75]); k = rng.choice([13, 17, 19, 21, 25, 29]); k = min(k, L - 4)
    if k % 2 == 0: k -= 1
    cov = rng.choice([8, 15, 25]); err = rng.choice([0, 0, 0.004])
    mode = ci % 4
    paired = mode in (2, 3)
    ins = rng.choice([200, 300]); sd = ins // 10
    if mode == 0:     # one orientation (a strand-specific library)
        reads = []
        for _ in range(int(len(g) * cov / L)):
            st = rng.randrange(0, len(g) - L + 1); reads.append(mutate(rng, g[st:st + L], err))
    elif mode == 1:
        reads = sim_single(rng, g, L, cov, err)
    else:             # pairs: the second read already antisense (as strand-specific protocols give it) or random
        reads = []
        for _ in range(int(len(g) * cov / (2 * L))):
            f = min(max(int(rng.gauss(ins, sd)), L + 1), len(g)); st = rng.randrange(0, len(g) - f + 1); frag = g[st:st + f]
            a, b = frag[:L], rc(frag[-L:])
            if mode == 3 and rng.random() < 0.5: a, b = rc(b), rc(a)
            reads += [mutate(rng, a, err), mutate(rng, b, err)]
    refs = [g[:rng.randrange(len(g) // 2, len(g))]] if ci % 3 == 1 else []
    polya = ci % 5 == 3
    if polya:
        reads = [('A' * k + r) if i % 9 == 0 else r for i, r in enumerate(reads)]
    cut = rng.choice(['0', 'auto', '2'])
    with tempfile.TemporaryDirectory() as w:
        write_fasta(f'{w}/r.fa', reads)
        cmd = ['velveth', 'o', str(k), '-strand_specific']
        if refs:
            write_fasta(f'{w}/ref.fa', refs, ['ref0']); cmd += ['-reference', '-fasta', 'ref.fa']
        run(cmd + ['-shortPaired' if paired else '-short', '-fasta', 'r.fa'], w)
        args = ['-exp_cov', 'auto', '-cov_cutoff', cut, '-coverage_mask', '0']
        if paired: args += ['-ins_length', str(ins), '-ins_length_sd', str(sd)]
        run(['velvetg', 'o'] + args, w)
        rd = lambda f: open(f'{w}/o/{f}').read() if os.path.exists(f'{w}/o/{f}') else None
        return dict(kind='strand', name=f'strand{ci}', polya=polya, k=k, refs=refs, reads=reads, paired=paired, ins=ins, sd=sd, cut=cut,
                    roadmaps=rd('Roadmaps'), pregraph=rd('PreGraph'), contigs=fasta(f'{w}/o/contigs.fa'))


def sam_line(qname, flag, rname, pos, cigar, seq):
    return '\t'.join([qname, str(flag), rname, str(pos), '60', cigar, '*', '0', '0', seq, 'I' * len(seq)])


def cigar_variant(rng, L):
    """(cigar, extra) - clip / indel variants; the read length stays L."""
    x = rng.random()
    if x < 0.6: return f'{L}M'
    if x < 0.7:
        s = rng.randrange(1, 6); return f'{s}S{L - s}M'
    if x < 0.8:
        s = rng.randrange(1, 6); return f'{L - s}M{s}S'
    if x < 0.9:
        a = rng.randrange(10, L - 10); d = rng.randrange(1, 4); return f'{a}M{d}D{L - a}M'
    a = rng.randrange(10, L - 12); i = rng.randrange(1, 4); return f'{a}M{i}I{L - a - i}M'


def sam_row(rng, ci):
    g = genome(rng, rng.choice([500, 800, 1200]), True)
    L = rng.choice([36, 50, 75]); k = rng.choice([13, 17, 19, 21, 25, 29]); k = min(k, L - 4)
    if k % 2 == 0: k -= 1
    cov = rng.choice([8, 15, 25]); err = rng.choice([0, 0, 0.004])
    paired = ci % 3 == 2
    ins = rng.choice([200, 300]); sd = ins // 10
    layout = ci % 6   # 0 plain, 1 diverged ref, 2 coordinate headers (+ strand), 3 two references, 4 plain+extras, 5 plain
    if layout == 1: refseq = [diverge(rng, g, 0.01)]
    elif layout == 3: h = len(g) // 2; refseq = [g[:h + 40], g[h - 40:]]; offsets = [0, h - 40]
    else: refseq = [g]
    offsets = [0] if layout != 3 else [0, len(g) // 2 - 40]
    names = [f'chr{i + 1}' for i in range(len(refseq))]
    headers = list(names)
    seqs_for_ref = list(refseq)
    base = 0
    if layout == 2:
        a = rng.randrange(0, 60); b = len(g) - rng.randrange(0, 60)
        if ci % 4 == 0:
            headers = [f'chr1:{a + 1}-{b}']; seqs_for_ref = [g[a:b]]
        else:
            headers = [f'chr1:{b}-{a + 1}']; seqs_for_ref = [rc(g[a:b])]
    recs = []
    reads_n = 0
    def mapping(st, L_):  # (ref index, 1-based pos on the SAM reference (the chr))
        if layout == 3:
            for i in (1, 0):
                if st >= offsets[i] and st + L_ <= offsets[i] + len(refseq[i]): return i, st - offsets[i] + 1
            return 0, st + 1
        return 0, st + 1
    qi = 0
    n_units = int(len(g) * cov / ((2 if paired else 1) * L))
    for _ in range(n_units):
        qi += 1
        if paired:
            f = min(max(int(rng.gauss(ins, sd)), L + 1), len(g)); st = rng.randrange(0, len(g) - f + 1)
            a_st, b_st = st, st + f - L
            a_seq = mutate(rng, g[a_st:a_st + L], err); b_seq = mutate(rng, g[b_st:b_st + L], err)
            swap = rng.random() < 0.5
            parts = [(a_st, a_seq, 0), (b_st, b_seq, 16)]
            if swap: parts = [(b_st, b_seq, 16), (a_st, a_seq, 0)]
            if rng.random() < 0.08: parts = parts[:1]   # a singleton in a paired file
            for j, (s_, seq, fl) in enumerate(parts):
                ri, pos = mapping(s_, L)
                flag = fl | (0x1 | 0x40 if j == 0 else 0x1 | 0x80) if len(parts) == 2 else fl
                recs.append((f'p{qi}', flag, names[ri], pos, cigar_variant(rng, L), seq))
        else:
            st = rng.randrange(0, len(g) - L + 1); seq = mutate(rng, g[st:st + L], err)
            rev = rng.random() < 0.5
            ri, pos = mapping(st, L)
            x = rng.random()
            if x < 0.05:
                recs.append((f'u{qi}', 4, '*', 0, '*', seq))   # unmapped
            else:
                recs.append((f'q{qi}', 16 if rev else 0, names[ri], pos, cigar_variant(rng, L), seq))
                if layout == 4 and rng.random() < 0.1:
                    # a secondary record of the same read: same name and flag, another place (two M lines in one read)
                    st2 = rng.randrange(0, len(g) - L + 1); ri2, pos2 = mapping(st2, L)
                    recs.append((f'q{qi}', 16 if rev else 0, names[ri2], pos2, f'{L}M', seq))
    if layout == 4:   # lower case and N bases
        recs = [(q, f, r, p, c, (s[:5].lower() + s[5:10] + 'N' + s[11:]) if i % 7 == 0 else s) for i, (q, f, r, p, c, s) in enumerate(recs)]
    if layout == 2:   # the SAM positions refer to the full chromosome named chr1 (headers carry the stretch)
        recs = [(q, f, r, p, c, s) for (q, f, r, p, c, s) in recs]
    ref_len = {n: len(s) for n, s in zip(names, refseq)}
    cut = rng.choice(['0', 'auto', '2'])
    strand = ci % 11 == 5
    lines = ['@HD\tVN:1.6\tSO:unsorted'] + [f'@SQ\tSN:{n}\tLN:{ref_len[n]}' for n in names] + [sam_line(*r) for r in recs]
    with tempfile.TemporaryDirectory() as w:
        write_fasta(f'{w}/ref.fa', seqs_for_ref, headers)
        open(f'{w}/x.sam', 'w').write('\n'.join(lines) + '\n')
        bam = subprocess.run(['samtools', 'view', '-b', f'{w}/x.sam'], capture_output=True).stdout
        open(f'{w}/x.bam', 'wb').write(bam)
        out = {}
        for fmt, fn in (('sam', 'x.sam'), ('bam', 'x.bam')):
            cmd = ['velveth', 'o' + fmt, str(k), '-reference', '-fasta', 'ref.fa', '-shortPaired' if paired else '-short', '-' + fmt, fn]
            if strand: cmd.append('-strand_specific')
            run(cmd, w)
            args = ['-exp_cov', 'auto', '-cov_cutoff', cut, '-coverage_mask', '0']
            if paired: args += ['-ins_length', str(ins), '-ins_length_sd', str(sd)]
            run(['velvetg', 'o' + fmt] + args, w)
            rd = lambda f: open(f'{w}/o{fmt}/{f}').read() if os.path.exists(f'{w}/o{fmt}/{f}') else None
            out[fmt] = dict(seqs=parse_sequences(f'{w}/o{fmt}/Sequences'), roadmaps=rd('Roadmaps'), pregraph=rd('PreGraph'), contigs=fasta(f'{w}/o{fmt}/contigs.fa'))
        row = dict(kind='sam', name=f'sam{ci}', k=k, refheaders=headers, refs=seqs_for_ref, sam=lines, bam=base64.b64encode(bam).decode(), paired=paired, ins=ins, sd=sd, cut=cut, strand=strand,
                   seqs=out['sam']['seqs'], roadmaps=out['sam']['roadmaps'], pregraph=out['sam']['pregraph'], contigs=out['sam']['contigs'],
                   bam_seqs=out['bam']['seqs'], bam_roadmaps=out['bam']['roadmaps'], contigs_bam=out['bam']['contigs'])
    return row


def main():
    out = open(sys.argv[1], 'w')
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'velvet'], capture_output=True, text=True).stdout
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 150101
    count = int(sys.argv[3]) if len(sys.argv) > 3 else 48
    rng = random.Random(seed)
    for ci in range(count):
        row = strand_row(rng, ci); row['binary'] = 'velvet ' + ver
        out.write(json.dumps(row) + '\n')
    for ci in range(count):
        row = sam_row(rng, ci); row['binary'] = 'velvet ' + ver
        out.write(json.dumps(row) + '\n')


if __name__ == '__main__':
    main()
