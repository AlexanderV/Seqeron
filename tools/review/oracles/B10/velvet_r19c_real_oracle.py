#!/usr/bin/env python3
"""Real-binary oracle for the Velvet read categories and velvetg options (R19c, F1640-F1669): velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8; the banner prints 1.2.09; CATEGORIES = 2, MAXKMERLENGTH = 31).

One row per velveth + velvetg run (jsonl). The row records the files exactly as handed to velveth, the options of velvetg and everything the real programs wrote:
  feature  long | longpaired | reference | formats | sam
  name, k
  files    [{flag: -short|-shortPaired|-short2|-shortPaired2|-long|-longPaired|-reference|-sam|-bam, fmt: fasta|fastq|fasta.gz|fastq.gz|raw|raw.gz|auto|sam|bam, b64, mate (b64 or null: -separate), sep}]
  vg       velvetg options as a dict: exp_cov ('auto' or number), cov_cutoff ('0' | 'auto' | number), long_mult (-long_mult_cutoff or null), long_cov (-long_cov_cutoff or null), min_pair (-min_pair_count or null),
           ins1 / sd1 / ins2 / sd2 (-ins_length[2][_sd] or null), ins_long / sd_long (-ins_length_long[_sd] or null), minlen (-min_contig_lgth), mask (-coverage_mask)
  velveth_exit, seqs (the Sequences file), roadmaps, stats (stats.txt), lastgraph, graph2, contigs (contigs.fa sequences)
Usage: python3 -I velvet_r19c_real_oracle.py FEATURE OUT.jsonl [SEED [COUNT]]      (needs velveth velvetg samtools bzip2 on PATH; the rows are then gzipped with gzip_corpora.py)."""
import base64, gzip, hashlib, json, os, random, subprocess, sys, tempfile

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))
B64 = lambda b: base64.b64encode(b).decode()


def fasta_names(fn):
    out, s = [], []
    if not os.path.exists(fn): return out
    for l in open(fn):
        if l.startswith('>'):
            if s: out.append(''.join(s)); s = []
        else: s.append(l.strip())
    if s: out.append(''.join(s))
    return out


def genome(rng, G, repeats):
    g = ''.join(rng.choice('ACGT') for _ in range(G))
    for _ in range(repeats):
        L0 = rng.choice([40, 80, 140]); a = rng.randrange(0, G // 2 - L0); b = rng.randrange(G // 2, G - L0)
        g = g[:b] + g[a:a + L0] + g[b + L0:]
    return g


def mutate(rng, r, err):
    return ''.join(rng.choice([x for x in 'ACGT' if x != c]) if rng.random() < err else c for c in r) if err else r


def sim_single(rng, g, L, cov, err):
    reads = []
    for _ in range(max(2, int(len(g) * cov / L))):
        st = rng.randrange(0, len(g) - L + 1); r = mutate(rng, g[st:st + L], err)
        reads.append(rc(r) if rng.random() < 0.5 else r)
    return reads


def sim_pairs(rng, g, L, cov, ins, sd, err):
    reads = []
    for _ in range(max(2, int(len(g) * cov / (2 * L)))):
        f = min(max(int(rng.gauss(ins, sd)), L + 1), len(g)); st = rng.randrange(0, len(g) - f + 1); frag = g[st:st + f]
        a, b = frag[:L], rc(frag[-L:])
        if rng.random() < 0.5: a, b = rc(b), rc(a)
        reads += [mutate(rng, a, err), mutate(rng, b, err)]
    return reads


def fa(seqs, prefix, crlf=False):
    nl = '\r\n' if crlf else '\n'
    return ''.join(f'>{prefix}{i}{nl}{s}{nl}' for i, s in enumerate(seqs)).encode()


def fq(seqs, prefix):
    return ''.join(f'@{prefix}{i} x\n{s}\n+\n{"I" * len(s)}\n' for i, s in enumerate(seqs)).encode()


def encode(rng, seqs, prefix, fmt):
    """The bytes of a read file in the given format flag."""
    if fmt == 'fasta': return fa(seqs, prefix, rng.random() < 0.15)
    if fmt == 'fastq': return fq(seqs, prefix)
    if fmt == 'fasta.gz': return gzip.compress(fa(seqs, prefix), mtime=0)
    if fmt == 'fastq.gz': return gzip.compress(fq(seqs, prefix), mtime=0)
    if fmt == 'raw': return ('\n'.join(seqs) + '\n').encode()
    if fmt == 'raw.gz': return gzip.compress(('\n'.join(seqs) + '\n').encode(), mtime=0)
    if fmt.startswith('auto'):   # auto:plain | auto:gz | auto:bz2 (FastA)
        data = fa(seqs, prefix)
        mode = fmt.split(':')[1] if ':' in fmt else 'plain'
        if mode == 'gz': return gzip.compress(data, mtime=0)
        if mode == 'bz2':
            return subprocess.run(['bzip2', '-c'], input=data, capture_output=True).stdout
        if mode == 'fq': return fq(seqs, prefix)
        return data
    raise ValueError(fmt)


FLAGS = {'fasta': '-fasta', 'fastq': '-fastq', 'fasta.gz': '-fasta.gz', 'fastq.gz': '-fastq.gz', 'raw': '-raw', 'raw.gz': '-raw.gz', 'sam': '-sam', 'bam': '-bam'}


def fmt_flag(fmt): return '-fmtAuto' if fmt.startswith('auto') else FLAGS[fmt]


def vg_args(vg):
    a = ['-exp_cov', str(vg['exp_cov']), '-cov_cutoff', str(vg['cov_cutoff']), '-coverage_mask', str(vg['mask'])]
    for key, opt in (('long_mult', '-long_mult_cutoff'), ('long_cov', '-long_cov_cutoff'), ('min_pair', '-min_pair_count'), ('ins1', '-ins_length'), ('sd1', '-ins_length_sd'), ('ins2', '-ins_length2'),
                     ('sd2', '-ins_length2_sd'), ('ins_long', '-ins_length_long'), ('sd_long', '-ins_length_long_sd')):
        if vg.get(key) is not None: a += [opt, str(vg[key])]
    if vg['minlen']: a += ['-min_contig_lgth', str(vg['minlen'])]
    return a


def execute(row):
    with tempfile.TemporaryDirectory() as w:
        cmd = ['velveth', 'o', str(row['k'])]
        for i, f in enumerate(row['files']):
            data = base64.b64decode(f['b64'])
            ext = {'sam': 'sam', 'bam': 'bam'}.get(f['fmt'], 'dat')
            open(f'{w}/f{i}.{ext}', 'wb').write(data)
            cmd.append(f['flag'])
            if f['fmt'] in ('sam', 'bam'):
                cmd += ['-' + f['fmt'], f'f{i}.{ext}']; continue
            cmd.append(fmt_flag(f['fmt']))
            if f.get('mate'):
                open(f'{w}/m{i}.dat', 'wb').write(base64.b64decode(f['mate'])); cmd += ['-separate', f'f{i}.dat', f'm{i}.dat']
            else:
                cmd += ['-interleaved', f'f{i}.dat']   # -separate stays in force for the following files until -interleaved
        r1 = subprocess.run(cmd, cwd=w, capture_output=True)
        row['velveth_exit'] = r1.returncode
        rd = lambda f: open(f'{w}/o/{f}').read() if os.path.exists(f'{w}/o/{f}') else None
        row['seqs'] = rd('Sequences'); row['roadmaps'] = rd('Roadmaps')
        if r1.returncode == 0:
            r2 = subprocess.run(['velvetg', 'o'] + vg_args(row['vg']), cwd=w, capture_output=True)
            row['velvetg_exit'] = r2.returncode
        else:
            row['velvetg_exit'] = None
        row.update(stats=rd('stats.txt'), lastgraph=rd('LastGraph'), graph2=rd('Graph2'), contigs=fasta_names(f'{w}/o/contigs.fa'))
    # size: the corpora keep the SHA-256 of the big files (LastGraph, Graph2, Sequences of the plain features); VR_FULL=1 keeps the texts (debugging)
    sha = lambda t: None if t is None else hashlib.sha256(t.encode()).hexdigest()
    row['lastgraph_sha256'] = sha(row['lastgraph']); row['graph2_sha256'] = sha(row['graph2']); row['seqs_sha256'] = sha(row['seqs'])
    if not os.environ.get('VR_FULL'):
        row['lastgraph'] = row['graph2'] = None
        row['roadmaps'] = None
        if row['feature'] not in ('formats', 'forkflush', 'sam'): row['seqs'] = None
    return row


def knobs(rng, feature, have_long, have_short_paired, have_long_paired, k):
    vg = dict(exp_cov=rng.choice(['auto', 'auto', 'auto', rng.choice([8, 12, 20, 30])]), cov_cutoff=rng.choice(['0', '0', 'auto', '2', '3']), mask=rng.choice([0, 0, 0, 1, 2]),
              long_mult=None, long_cov=None, min_pair=None, ins1=None, sd1=None, ins2=None, sd2=None, ins_long=None, sd_long=None, minlen=rng.choice([0, 0, 0, 80, 150]))
    if vg['exp_cov'] != 'auto' and vg['cov_cutoff'] == 'auto': vg['cov_cutoff'] = '2'
    if have_long:
        vg['long_mult'] = rng.choice([None, 0, 1, 2, 3, 4, 6]); vg['long_cov'] = rng.choice([None, None, None, 0.5, 1, 2])
    vg['min_pair'] = rng.choice([None, None, 1, 2, 3, 5, 8, 15]) if (have_short_paired or have_long_paired) else rng.choice([None, 3])
    return vg


def build(rng, feature, ci, late=False):
    k = rng.choice([15, 19, 21, 25, 27, 27, 16, 20, 24, 26] if feature in ('long', 'longpaired') else [15, 19, 21, 25, 27])
    files = []
    if feature == 'forkflush':
        # a bzip2 -fmtAuto file behind a Sequences file of arbitrary length: the packaged velveth flushes the pending part of its stdio buffer a second time (F1650)
        k = rng.choice([15, 19, 21])
        g = genome(rng, 700, 0)
        n = rng.randrange(1, 120)
        reads = sim_single(rng, g, rng.choice([30, 45, 60, 75]), 40, 0.0)[:n] if n < 40 else sim_single(rng, g, rng.choice([30, 45, 60, 75]), 10 + n // 8, 0.0)
        fmt = rng.choice(['fasta', 'raw', 'fastq'])
        files = [dict(flag='-short', fmt=fmt, b64=B64(encode(rng, reads, 's' * rng.randrange(1, 6), fmt)), mate=None)]
        if rng.random() < 0.3:
            files.append(dict(flag='-short', fmt='auto:bz2', b64=B64(encode(rng, sim_single(rng, g, 40, 3, 0.0), 'q', 'auto:bz2')), mate=None))
        longs = sim_single(rng, g, rng.choice([100, 200]), rng.choice([1, 2, 3]), 0.0)
        files.append(dict(flag='-long', fmt='auto:bz2', b64=B64(encode(rng, longs, 'l', 'auto:bz2')), mate=None))
        vg = knobs(rng, 'formats', True, False, False, k)
        return dict(feature='forkflush', name=f'forkflush{ci}', k=k, files=files, vg=vg)
    if feature == 'latequirk': feature = 'reference'; late = True
    if feature in ('long', 'longpaired', 'reference', 'formats'):
        G = rng.choice([600, 800, 1000, 1300]) if feature != 'longpaired' else rng.choice([1200, 1600, 2000])
        g = genome(rng, G, rng.choice([0, 1, 1, 2]))
        L = rng.choice([36, 50, 60]); k = min(k, L - 4)
        cov = rng.choice([10, 16, 24])
        err = rng.choice([0, 0.003, 0.01])
        short_paired = rng.random() < 0.4 if feature != 'longpaired' else rng.random() < 0.5
        ins1 = rng.choice([200, 300, 400])
        shorts = sim_pairs(rng, g, L, cov, ins1, ins1 // 10, err) if short_paired else sim_single(rng, g, L, cov, err)
        sfmt = rng.choice(['fasta', 'fasta', 'fastq', 'fastq.gz', 'fasta.gz', 'raw'] if feature == 'formats' else ['fasta', 'fastq'])
        two_libs = feature == 'formats' and short_paired and rng.random() < 0.3
        ins2 = None
        shorts2 = []
        if two_libs:
            ins2 = rng.choice([500, 700]); shorts2 = sim_pairs(rng, g, L, cov // 2 + 4, ins2, ins2 // 10, err)
        long_paired = feature == 'longpaired'
        longs, lins = [], None
        ll = rng.choice([150, 250, 400, 600]) if feature != 'longpaired' else rng.choice([200, 300, 400])
        if feature == 'longpaired':
            lins = rng.choice([700, 1000, 1400, 1800]); lins = min(lins, G - 50)
            longs = sim_pairs(rng, g, ll, rng.choice([4, 8, 14]), lins, max(30, lins // 10), 0.001)
        elif feature in ('long', 'formats') or late or (feature == 'reference' and rng.random() < 0.4):
            longs = sim_single(rng, g, ll, rng.choice([3, 5, 8]), 0.001)
        refs = []
        if feature == 'reference' or late or (feature == 'formats' and rng.random() < 0.4):
            a = rng.randrange(0, G // 6); b = G - rng.randrange(0, G // 6)
            kind = rng.choice(['exact', 'partial', 'rc', 'two', 'diverged'])
            if kind == 'exact': refs = [g]
            elif kind == 'partial': refs = [g[a:b]]
            elif kind == 'rc': refs = [rc(g[a:b])]
            elif kind == 'two': refs = [g[:G // 2 + 40], g[G // 2 - 40:]]
            else: refs = [mutate(rng, g[a:b], 0.02)]
        body = rng.sample(['short', 'long'], 2) if rng.random() < 0.3 else ['short', 'long']
        order = ['ref'] + body if rng.random() < 0.75 else body + ['ref']
        if late:   # a -reference file after another read (not hashed by velveth, the reads behind it get no ROADMAP block)
            order = body[:1] + ['ref'] + body[1:] if rng.random() < 0.5 else ['ref'] + body[:1] + ['ref'] + body[1:]
            if order[0] == 'ref' and len(order) == 4: order = order[1:]
        auto_fmt = lambda: rng.choice(['auto:plain', 'auto:gz', 'auto:bz2'])
        for part in order:
            sep = None
            if part == 'ref' and refs:
                fmt = rng.choice(['fasta', 'fasta.gz', 'auto:bz2']) if feature == 'formats' else 'fasta'
                files.append(dict(flag='-reference', fmt=fmt, b64=B64(encode(rng, refs, 'ref', fmt)), mate=None))
            elif part == 'short':
                if sfmt == 'raw' and False: pass
                fmt = sfmt
                if feature == 'formats' and rng.random() < 0.25: fmt = auto_fmt()
                if short_paired and fmt.startswith('fast') and feature == 'formats' and rng.random() < 0.4:
                    left, right = shorts[0::2], shorts[1::2]
                    files.append(dict(flag='-shortPaired', fmt=fmt, b64=B64(encode(rng, left, 's', fmt)), mate=B64(encode(rng, right, 's', fmt))))
                else:
                    files.append(dict(flag='-shortPaired' if short_paired else '-short', fmt=fmt, b64=B64(encode(rng, shorts, 's', fmt)), mate=None))
                if two_libs:
                    files.append(dict(flag='-shortPaired2', fmt=fmt, b64=B64(encode(rng, shorts2, 't', fmt)), mate=None))
            elif part == 'long' and longs:
                fmt = rng.choice(['fasta', 'fastq', 'fasta.gz', 'fastq.gz', 'auto:gz', 'auto:bz2', 'raw']) if feature == 'formats' else rng.choice(['fasta', 'fastq'])
                if feature == 'formats' and long_paired is False and rng.random() < 0.3:
                    fmt = 'fasta'
                files.append(dict(flag='-longPaired' if long_paired else '-long', fmt=fmt, b64=B64(encode(rng, longs, 'l', fmt)), mate=None))
        if feature == 'formats' and not any(f['flag'] in ('-long', '-longPaired') for f in files) and longs == [] and rng.random() < 0.3:
            pass
        vg = knobs(rng, feature, bool(longs), short_paired, long_paired, k)
        if short_paired:
            if rng.random() < 0.8: vg['ins1'] = ins1; vg['sd1'] = rng.choice([None, ins1 // 10, ins1 // 5])
            if two_libs and rng.random() < 0.8: vg['ins2'] = ins2; vg['sd2'] = rng.choice([None, ins2 // 10])
        if long_paired and rng.random() < 0.75:
            vg['ins_long'] = lins; vg['sd_long'] = rng.choice([None, lins // 10, lins // 5])
        return dict(feature='latequirk' if late else feature, name=f'{"latequirk" if late else feature}{ci}', k=k, files=files, vg=vg)
    # sam: reads from a SAM / BAM file of a (partial) alignment to a reference, optional long reads and short reads of another file
    G = rng.choice([500, 700, 900]); g = genome(rng, G, rng.choice([0, 1]))
    L = rng.choice([36, 50]); k = min(k, L - 4)
    refname = 'chrA'
    paired = rng.random() < 0.5
    ins = rng.choice([200, 300])
    reads_sam = []   # (qname, flag, pos1, cigar, seq)
    n = max(8, int(G * rng.choice([8, 14]) / L))
    for i in range(n):
        if paired:
            f = min(max(int(rng.gauss(ins, ins // 10)), L + 1), G); st = rng.randrange(0, G - f + 1)
            a = g[st:st + L]; b = rc(g[st + f - L:st + f])
            if rng.random() < 0.5: reads_sam.append((f'p{i}', 99, st + 1, f'{L}M', a)); reads_sam.append((f'p{i}', 147, st + f - L + 1, f'{L}M', g[st + f - L:st + f]))
            else: reads_sam.append((f'p{i}', 163, st + f - L + 1, f'{L}M', g[st + f - L:st + f])); reads_sam.append((f'p{i}', 83, st + 1, f'{L}M', a))
        else:
            st = rng.randrange(0, G - L + 1); rd = mutate(rng, g[st:st + L], 0.003)
            if rng.random() < 0.5: reads_sam.append((f'r{i}', 0, st + 1, f'{L}M', rd))
            else: reads_sam.append((f'r{i}', 16, st + 1, f'{L}M', rc(rd)))
    # -sam stores a reverse-strand record as its reverse complement (the 0x10 flag): the record carries the sequence as aligned to the reference
    lines = [f'@HD\tVN:1.6\tSO:unsorted', f'@SQ\tSN:{refname}\tLN:{G}']
    for q, fl, pos, cig, seq in reads_sam:
        # the SAM SEQ field of a reverse record is the reference-strand sequence; keep the simulated read as the strand it was read from
        lines.append(f'{q}\t{fl}\t{refname}\t{pos}\t60\t{cig}\t*\t0\t0\t{seq}\t{"I" * len(seq)}')
    text = ('\n'.join(lines) + '\n').encode()
    use_bam = rng.random() < 0.4
    with tempfile.TemporaryDirectory() as w:
        open(f'{w}/a.sam', 'wb').write(text)
        if use_bam:
            subprocess.run(['samtools', 'view', '-b', '-o', f'{w}/a.bam', f'{w}/a.sam'], capture_output=True)
            data = open(f'{w}/a.bam', 'rb').read()
        else: data = text
    ref_fraction = float(os.environ.get('VR_REFFRAC', '0.9'))
    reffile = dict(flag='-reference', fmt='fasta', b64=B64(f'>{refname}\n{g[:int(G * ref_fraction)]}\n'.encode()), mate=None)
    files = [reffile, dict(flag='-shortPaired' if paired else '-short', fmt='bam' if use_bam else 'sam', b64=B64(data), mate=None)]
    vg = knobs(rng, feature, False, paired, False, k)
    if paired and rng.random() < 0.8: vg['ins1'] = ins; vg['sd1'] = ins // 10
    return dict(feature=feature, name=f'sam{ci}', k=k, files=files, vg=vg, paired=paired)


def main():
    feature, out = sys.argv[1], sys.argv[2]
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else {'long': 190401, 'longpaired': 190402, 'reference': 190403, 'formats': 190404, 'sam': 190405, 'latequirk': 190406, 'forkflush': 190407}[feature]
    count = int(sys.argv[4]) if len(sys.argv) > 4 else 110
    ver = subprocess.run(['dpkg-query', '-W', '-f=${Version}', 'velvet'], capture_output=True, text=True).stdout
    rng = random.Random(seed)
    with open(out, 'w') as f:
        for ci in range(count):
            row = build(rng, feature, ci)
            row['binary'] = 'velvet ' + ver
            f.write(json.dumps(execute(row)) + '\n')


if __name__ == '__main__':
    main()
