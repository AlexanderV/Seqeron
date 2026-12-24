#!/usr/bin/env python3
"""Real-binary oracle for the rest of `bwa mem` (R26c, F2480-F2499): ALT contigs (<prefix>.alt, -j, pa tag), -p smart pairing, -H, -V / -C, and the on-disk `bwa index` files.

Every row writes the references (with FASTA comments), runs the apt `bwa index` (0.7.17; various -a / -6 / bwt2sa -i variants), optionally a .alt file, runs `bwa mem -t 1` with the option set
of the row and freezes: every SAM record line unchanged, the header lines except @PG, and the index files (.amb .ann .bwt .pac .sa, base64).

Usage:  python3 -I bwa_mem_r26c_oracle.py SEED N_ROWS UNITS_PER_ROW OUT.jsonl MODE
        MODE = alt (ALT contigs; single end, paired end, smart pairing) | smart (-p) | hdr (-H -R -V -C, comments, index variants)
Nothing here is built or run from downloaded code (the binary is the installed apt package)."""
import base64, importlib.util, json, os, random, subprocess, sys, tempfile

_spec = importlib.util.spec_from_file_location('sam', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bwa_mem_sam_real_oracle.py'))
base = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(base)
rc, rs, mutate, qual, window, noisy, write_reads = base.rc, base.rs, base.mutate, base.qual, base.window, base.noisy, base.write_reads

COMMENTS = ['', '', 'a description', 'two  spaces and trailing ', 'tab\tseparated\tfields', '(null)', 'x', ' leading', 'AS:GRCh38 LN:100 "q"']


def make_alt_refs(rng):
    """Primary contigs with repeats, ALT contigs derived from them (and sometimes novel ones); returns (names, sequences, alt names)."""
    units = [rs(rng, rng.choice([80, 150, 300])) for _ in range(2)]
    prim = []
    copies = rng.choice([1, 2, 3, 4, 8, 14])
    for _ in range(rng.randint(1, 2)):
        parts = [rs(rng, rng.randint(500, 1500))]
        for _ in range(copies if not prim else rng.randint(0, 2)):
            u = mutate(rng, units[0] if rng.random() < 0.8 else units[1], rng.choice([0.0, 0.0, 0.005, 0.02]), 0.001)
            parts.append(rc(u) if rng.random() < 0.3 else u)
            parts.append(rs(rng, rng.randint(20, 300)))
        parts.append(rs(rng, rng.randint(200, 800)))
        prim.append(''.join(parts))
    alts = []
    for _ in range(rng.randint(1, 4)):
        r = rng.random()
        if r < 0.85:
            p = rng.choice(prim)
            n = rng.randint(400, min(1500, len(p)))
            st = rng.randint(0, len(p) - n)
            s = mutate(rng, p[st:st + n], rng.choice([0.0, 0.003, 0.01, 0.03]), rng.choice([0.0, 0.001, 0.005]))
            if rng.random() < 0.5:
                cut = rng.randint(50, len(s) - 50)
                s = s[:cut] + rs(rng, rng.randint(20, 400)) + s[cut:]
            if rng.random() < 0.2:
                s = rc(s)
        elif r < 0.95:
            s = rs(rng, rng.randint(200, 900))
        else:
            s = units[0] * rng.randint(1, 4)
        alts.append(s)
    names = [f'chr{i + 1}' for i in range(len(prim))] + [f'chr1_alt{i}' for i in range(len(alts))]
    seqs = prim + alts
    altn = names[len(prim):]
    if rng.random() < 0.08:
        altn = names[:]                       # every contig is ALT
    order = list(range(len(names)))
    if rng.random() < 0.3:
        rng.shuffle(order)
    return [names[i] for i in order], [seqs[i] for i in order], altn, units


def alt_text(rng, altn):
    nl = rng.choice(['\n', '\n', '\n', '\r\n'])
    lines = ['@HD\tVN:1.0', '@SQ\tSN:chr1\tLN:1']
    for a in altn:
        lines.append(a + '\t0\tchr1\t1\t60\t100M\t*\t0\t0\t*\t*' if rng.random() < 0.85 else a)
    if rng.random() < 0.2:
        lines.append('not_in_index\t0\tchr1')
    if rng.random() < 0.15:
        lines.insert(2, '')
    return nl.join(lines) + (nl if rng.random() < 0.85 else '')


ALT_OPTS = [[], [], [], [], ['-a'], ['-a'], ['-h', '1'], ['-h', '2,3'], ['-h', '1,20'], ['-h', '30'], ['-h', '3,0'], ['-j'], ['-j', '-a'], ['-M'], ['-5'], ['-q'], ['-Y'], ['-a', '-Y'],
            ['-T', '0'], ['-T', '60'], ['-C'], ['-V'], ['-k', '15'], ['-A', '2'], ['-a', '-M'], ['-5', '-a']]
ALT_PE_OPTS = ALT_OPTS + [['-S'], ['-P'], ['-S', '-P'], ['-U', '0'], ['-U', '100'], ['-I', '300,30'], ['-K', '3000'], ['-m', '1']]
SMART_OPTS = [[], [], [], ['-a'], ['-M'], ['-S'], ['-P'], ['-Y'], ['-5'], ['-K', '100'], ['-K', '700'], ['-K', '1999'], ['-K', '5000'], ['-I', '300,30'], ['-U', '0'], ['-C'], ['-T', '0']]


def se_reads(rng, seqs, units, n):
    reads = []
    for i in range(n):
        ln = rng.choice([40, 75, 100, 100, 150, 150, 250])
        kind = rng.choice(base.SE_KINDS + ['exact', 'sub', 'repeat', 'repeat'])
        if kind == 'repeat':
            u = units[0]
            ln = min(ln, len(u))
            st = rng.randint(0, len(u) - ln)
            s = mutate(rng, u[st:st + ln], rng.choice([0.0, 0.01, 0.03]), 0.0)
        else:
            s = noisy(rng, seqs, window(rng, seqs, ln), kind)
        if rng.random() < 0.5:
            s = rc(s)
        reads.append([f'q{i}', s, qual(rng, len(s))])
    return reads


def pe_reads(rng, seqs, units, n, prefix='p'):
    mean = rng.choice([220, 300, 450])
    sd = rng.choice([1, 15, 40])
    rl = rng.choice([50, 75, 100, 150])
    out = []
    for i in range(n):
        kind = rng.choice(['proper'] * 10 + ['discord', 'junk1', 'junkboth', 'noseed1', 'noseed2', 'chim', 'repeat', 'repeat'])
        ln = max(rl, int(rng.gauss(mean, sd)))
        frag = window(rng, seqs, ln)
        a, b = frag[:rl], frag[-rl:]
        if kind == 'discord':
            b = window(rng, seqs, rl)
        if kind == 'repeat':
            u = units[0]
            a = u[:rl]
        m1, m2 = a, rc(b)
        if rng.random() < 0.5:
            m1, m2 = m2, m1
        ends = []
        for j, m in enumerate((m1, m2)):
            k = rng.choice(['exact', 'exact', 'sub', 'sub', 'indel', 'tail', 'nbase'])
            if (kind == 'junk1' and j == 1) or kind == 'junkboth':
                k = 'junk'
            if (kind == 'noseed1' and j == 0) or (kind == 'noseed2' and j == 1):
                k = 'noseed'
            if kind == 'chim' and j == 0:
                k = 'chim'
            if len(m) < 30 and k == 'tail':
                k = 'exact'
            ends.append(noisy(rng, seqs, m, k))
        out.append([[f'{prefix}{i}', ends[0], qual(rng, len(ends[0]))], [f'{prefix}{i}', ends[1], qual(rng, len(ends[1]))]])
    return out


def interleaved(rng, seqs, units, n):
    """Pairs, single reads, a name used three or four times, /1 /2 suffixes, reads without qualities."""
    pairs = pe_reads(rng, seqs, units, n)
    singles = se_reads(rng, seqs, units, n)
    out = []
    share = rng.choice([0.0, 0.1, 0.35, 0.7, 1.0])
    for i in range(n):
        r = rng.random()
        if r < share:
            out.append(singles[i])
            continue
        a, b = pairs[i]
        if rng.random() < 0.15:
            a[0] += '/1'
            b[0] += '/2'
        out += [a, b]
        if rng.random() < 0.05:
            out.append([b[0], singles[i][1], singles[i][2]])
    if rng.random() < 0.3:
        for r in out:
            r[2] = None
    return out


def add_comments(rng, reads):
    for r in reads:
        r.append(rng.choice(['', 'XX:Z:abc', 'BC:Z:ACGT', 'plain words']) or None)


def index_variant(rng):
    v = rng.choice([[], [], [], ['-a', 'is'], ['-a', 'bwtsw'], ['-6']])
    sa = rng.choice([32, 32, 32, 1, 8, 128])
    return v, sa


def run(refs, comments, alt, reads, args, mode, variant, hdr_files):
    with tempfile.TemporaryDirectory() as w:
        with open(f'{w}/ref.fa', 'w', newline='') as f:
            for (n, s), c in zip(refs, comments):
                sep = '\t' if c.startswith('tab') else ' '
                f.write(f'>{n}' + (sep + c if c else '') + f'\n{s}\n')
        iargs, sa = variant
        subprocess.run(['bwa', 'index', *iargs, f'{w}/ref.fa'], capture_output=True, check=True)
        prefix = f'{w}/ref.fa' + ('.64' if '-6' in iargs else '')
        if sa != 32:
            subprocess.run(['bwa', 'bwt2sa', '-i', str(sa), prefix + '.bwt', prefix + '.sa'], capture_output=True, check=True)
        files = {}
        for ext in ['amb', 'ann', 'bwt', 'pac', 'sa']:
            with open(f'{prefix}.{ext}', 'rb') as f:
                files[ext] = base64.b64encode(f.read()).decode()
        if alt is not None:
            with open(prefix + '.alt', 'w', newline='') as f:
                f.write(alt)
        if mode == 'pe':
            write_reads(f'{w}/1.fq', [p[0] for p in reads])
            write_reads(f'{w}/2.fq', [p[1] for p in reads])
            inputs = [f'{w}/1.fq', f'{w}/2.fq']
        else:
            write_reads(f'{w}/1.fq', reads)
            inputs = [f'{w}/1.fq']
        cmd = list(args)
        for i, content in enumerate(hdr_files):
            with open(f'{w}/h{i}.txt', 'w', newline='') as f:
                f.write(content)
            cmd += ['-H', f'{w}/h{i}.txt']
        p = subprocess.run(['bwa', 'mem', '-t', '1', *cmd, f'{w}/ref.fa', *inputs], capture_output=True, text=True, errors='surrogateescape')
        if p.returncode != 0:
            raise RuntimeError(f'bwa mem {cmd}: {p.stderr[-2000:]}')
        lines = [l for l in p.stdout.split('\n') if l]
        pg = next(i for i, l in enumerate(lines) if l.startswith('@PG\tID:bwa'))
        return lines[pg + 1:], lines[:pg], files


def row(rng, units_per_row, mode):
    hdr_files = []
    alt = None
    if mode == 'alt':
        names, seqs, altn, units = make_alt_refs(rng)
        alt = alt_text(rng, altn)
        layout = rng.choice(['se', 'se', 'pe', 'pe', 'smart'])
        comments = [rng.choice(COMMENTS) for _ in names]
        if layout == 'se':
            reads, args = se_reads(rng, seqs, units, units_per_row), rng.choice(ALT_OPTS)
        elif layout == 'pe':
            reads, args = pe_reads(rng, seqs, units, units_per_row), rng.choice(ALT_PE_OPTS)
        else:
            reads, args = interleaved(rng, seqs, units, units_per_row // 2), ['-p'] + rng.choice(ALT_PE_OPTS)
        variant = ([], 32)
    elif mode == 'smart':
        seqs = base.make_refs(rng, 800, 2500)
        names = [f'r{i}' for i in range(len(seqs))]
        units = [seqs[0][:200]]
        comments = ['' for _ in names]
        layout = 'smart'
        reads = interleaved(rng, seqs, units, units_per_row)
        args = ['-p'] + rng.choice(SMART_OPTS)
        variant = ([], 32)
    else:
        seqs = [rs(rng, rng.randint(1, 3)) if rng.random() < 0.1 else window(rng, base.make_refs(rng, 300, 900), rng.randint(200, 900)) for _ in range(rng.randint(1, 12))]
        if rng.random() < 0.3:
            seqs[0] = 'N' * 5 + seqs[0] + 'NNRYN' + seqs[0]
        if not any(len(s) > 150 for s in seqs):
            seqs.append(rs(rng, 500))
        names = [f'r{i}' for i in range(len(seqs))]
        units = [max(seqs, key=len)[:150]]
        comments = [rng.choice(COMMENTS) for _ in names]
        layout = rng.choice(['se', 'se', 'pe', 'smart'])
        long = [s for s in seqs if len(s) > 150]
        reads = se_reads(rng, long, units, units_per_row) if layout == 'se' else pe_reads(rng, long, units, units_per_row) if layout == 'pe' else interleaved(rng, long, units, units_per_row // 2)
        args = ['-p'] if layout == 'smart' else []
        if rng.random() < 0.5:
            args += ['-V']
        if rng.random() < 0.3:
            args += ['-C']
        for _ in range(rng.choice([0, 0, 1, 1, 2, 3])):
            args += ['-H', rng.choice(['@CO\tplain', '@CO\\tescaped\\tfields', 'ignored', '@CO\\\\tdouble', '@CO\\nstill', '@SQ\tSN:x\tLN:5', '@SQ\\tSN:y\\tLN:7',
                                       '@CO\tbad\\qescape', '@CO\t@SQ\tSN:z'])]
        if rng.random() < 0.3:
            args += ['-R', rng.choice(['@RG\\tID:g1', '@RG\\tID:g2\\tSM:s', '@RG\\tSM:s\\tID:g3\\tLB:l', '@RG\\tID:a\\\\\\\\b', '@RG\\tID:m\\nPU:u'])]
        if rng.random() < 0.3:
            hdr_files.append(rng.choice(['@CO\tfrom file\n@CO\\tescaped file\nnot a header\n', '@SQ\tSN:f\tLN:1\n', '@CO\tone\n\n@CO\ttwo\n']))
        variant = index_variant(rng)
        if rng.random() < 0.15:
            alt = alt_text(rng, rng.sample(names, rng.randint(1, len(names))))
    if '-C' in args:
        for r in (reads if layout != 'pe' else [e for p in reads for e in p]):
            add_comments(rng, [r])
    return names, seqs, comments, alt, layout, reads, args, variant, hdr_files


def gen(seed, n_rows, units, outp, mode):
    rng = random.Random(seed)
    records = 0
    with open(outp, 'w') as f:
        for i in range(n_rows):
            names, seqs, comments, alt, layout, reads, args, variant, hdr_files = row(rng, units, mode)
            sam, header, files = run(list(zip(names, seqs)), comments, alt, reads, args, layout, variant, hdr_files)
            records += len(sam)
            f.write(json.dumps(dict(id=i, mode=layout, args=args, refs=[[n, s, c] for n, s, c in zip(names, seqs, comments)], alt=alt, hdrfiles=hdr_files, index=variant,
                                    reads=reads, header=header, sam=sam, files=files), separators=(',', ':')) + '\n')
    print('rows', n_rows, 'records', records)


if __name__ == '__main__':
    gen(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5])
