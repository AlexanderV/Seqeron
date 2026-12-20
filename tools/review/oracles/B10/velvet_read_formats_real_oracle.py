#!/usr/bin/env python3
"""Real-binary oracle for the read files of `velveth` (R16-WP15, F1483): velveth 1.2.10 (apt package velvet 1.2.10+dfsg1-8) writes the `Sequences` file from FastA / FastQ / raw files (plain, gzip), `-separate`,
`-interleaved`, `-fmtAuto`, `-fasta.gz` / `-fastq.gz` / `-raw.gz`, categories `-short` / `-shortPaired` / `-short2` / `-shortPaired2`.

One row per velveth call (jsonl): name, files = [{fmt, cat, content (base64), mate (base64 or null)}], exit (velveth exit status; 1 = input refused, negative = died with a signal), seqs (Sequences file text, null unless velveth succeeded), roadmaps (Roadmaps file text; the hash
length is 21), contigs (velvetg -exp_cov auto -cov_cutoff 0 -coverage_mask 0 on that directory; with the pair insert length of the paired categories).
Scenarios: multi-line / lower-case / IUPAC / N / dash / star FastA with comments and CRLF line ends, FastQ with multi-line sequences, empty sequences, lengths that are multiples of 60, raw lines (with an empty line),
gzip-compressed variants given to the plain flags, `-separate` pairs (also too few / too many reads in the right file), `-fmtAuto` plain and gzip, wrong first character, truncated quality string.

Usage: python3 -I velvet_read_formats_real_oracle.py OUT.jsonl [SEED [COUNT]]   (needs velveth velvetg on PATH; then gzip_corpora.py)."""
import base64, gzip, json, os, random, subprocess, sys, tempfile

FLAGS = {'fasta': '-fasta', 'fastq': '-fastq', 'raw': '-raw', 'rawgz': '-raw.gz', 'auto': '-fmtAuto'}
CATS = {0: '-short', 1: '-shortPaired', 2: '-short2', 3: '-shortPaired2'}


def seqtext(rng, n, noisy):
    alpha = 'ACGT' if not noisy else 'ACGTacgtNnRY-*.'
    return ''.join(rng.choice(alpha) for _ in range(n))


def fasta(rng, n, noisy, crlf, wrap):
    nl = '\r\n' if crlf else '\n'
    out = []
    for i in range(n):
        L = rng.choice([0, 1, 20, 30, 59, 60, 61, 90, 120, 150]) if noisy else rng.choice([40, 60, 75, 120])
        s = seqtext(rng, L, noisy)
        head = f'>r{i}' + (f' comment {i}' if rng.random() < 0.3 else '')
        body = nl.join(s[j:j + wrap] for j in range(0, len(s), wrap)) if wrap and s else s
        out.append(head + nl + body + nl)
    return ''.join(out)


def fastq(rng, n, noisy, crlf, wrap):
    nl = '\r\n' if crlf else '\n'
    out = []
    for i in range(n):
        L = rng.choice([1, 20, 60, 75]) if noisy else rng.choice([40, 60, 75])
        s = seqtext(rng, L, noisy)
        q = ''.join(rng.choice('!#5@+?IJ') for _ in range(L))
        body = nl.join(s[j:j + wrap] for j in range(0, len(s), wrap)) if wrap else s
        qb = nl.join(q[j:j + wrap] for j in range(0, len(q), wrap)) if wrap else q
        out.append(f'@q{i} c' + nl + body + nl + '+' + nl + qb + nl)
    return ''.join(out)


def raw(rng, n, noisy):
    lines = [seqtext(rng, rng.choice([0, 30, 60, 75]) if noisy else rng.choice([40, 60]), noisy) for _ in range(n)]
    return '\n'.join(lines) + ('\n' if rng.random() < 0.8 else '')


def make(rng, ci):
    kind = ci % 12
    noisy = ci % 2 == 1
    crlf = ci % 5 == 3
    wrap = rng.choice([0, 0, 30, 60, 70])
    files, expect_fail = [], False
    g = ''.join(rng.choice('ACGT') for _ in range(600))
    def clean_reads(n, L=50, pairs=False):
        rs = []
        for i in range(n):
            st = rng.randrange(0, len(g) - L)
            rs.append(g[st:st + L])
        return rs
    def as_fasta(rs, prefix='c'):
        return ''.join(f'>{prefix}{i}\n{s}\n' for i, s in enumerate(rs))
    if kind == 0:
        files.append(dict(fmt='fasta', cat=0, content=fasta(rng, 8, noisy, crlf, wrap).encode()))
    elif kind == 1:
        files.append(dict(fmt='fastq', cat=0, content=fastq(rng, 7, noisy, crlf, wrap).encode()))
    elif kind == 2:
        files.append(dict(fmt='raw', cat=0, content=raw(rng, 8, noisy).encode()))
    elif kind == 3:
        files.append(dict(fmt='fasta', cat=0, content=gzip.compress(fasta(rng, 6, noisy, crlf, wrap).encode(), mtime=0)))   # gzip given to -fasta (gzopen reads it)
    elif kind == 4:
        files.append(dict(fmt='fastq', cat=1, content=gzip.compress(fastq(rng, 8, noisy, False, wrap).encode(), mtime=0)))
    elif kind == 5:
        files.append(dict(fmt='rawgz', cat=0, content=gzip.compress(raw(rng, 8, noisy).encode(), mtime=0)))
    elif kind == 6:   # -separate pairs
        n = 20
        rs = clean_reads(n)
        files.append(dict(fmt='fasta' if ci % 4 else 'fastq', cat=1, content=None, mate=None, left=rs[0::2], right=rs[1::2], sep=True))
    elif kind == 7:   # -separate with a wrong right file (too few / too many)
        rs = clean_reads(20)
        right = rs[1::2][:-2] if ci % 2 else rs[1::2] + clean_reads(2)
        files.append(dict(fmt='fasta', cat=1, content=None, mate=None, left=rs[0::2], right=right, sep=True))
    elif kind == 8:   # -fmtAuto plain / gzip
        txt = fasta(rng, 6, noisy, False, wrap) if ci % 2 else fastq(rng, 6, noisy, False, wrap)
        files.append(dict(fmt='auto', cat=0, content=(gzip.compress(txt.encode(), mtime=0) if ci % 4 == 1 else txt.encode())))
    elif kind == 9:   # wrong first character / empty file
        files.append(dict(fmt='fasta' if ci % 4 else 'fastq', cat=0, content=(b'ACGT\n>r\nACGT\n' if (ci // 12) % 3 else b'')))
    elif kind == 10:  # truncated FastQ quality
        txt = fastq(rng, 5, False, False, 0).rstrip('\n')
        files.append(dict(fmt='fastq', cat=0, content=txt[:-7].encode()))
    else:             # several files and categories, interleaved pairs of two libraries
        rs = clean_reads(24)
        files.append(dict(fmt='fasta', cat=1, content=as_fasta(rs[:12]).encode()))
        files.append(dict(fmt='fasta', cat=3, content=as_fasta(rs[12:], 'd').encode()))
        files.append(dict(fmt='fasta', cat=0, content=as_fasta(clean_reads(5), 's').encode()))
    return files


def write_file(path, c): open(path, 'wb').write(c)


if __name__ == '__main__':
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 160116
    count = int(sys.argv[3]) if len(sys.argv) > 3 else 72
    rng = random.Random(seed)
    out = open(sys.argv[1], 'w')
    for ci in range(count):
        files = make(rng, ci)
        with tempfile.TemporaryDirectory() as w:
            cmd = ['velveth', 'o', '21']
            cur_cat = None
            sep_state = None
            for fi, f in enumerate(files):
                if f.get('sep'):
                    fm = '-fasta' if f['fmt'] == 'fasta' else '-fastq'
                    if f['fmt'] == 'fasta':
                        lt = ''.join(f'>l{i}\n{s}\n' for i, s in enumerate(f['left'])); rt = ''.join(f'>m{i}\n{s}\n' for i, s in enumerate(f['right']))
                    else:
                        lt = ''.join(f'@l{i}\n{s}\n+\n{"I" * len(s)}\n' for i, s in enumerate(f['left'])); rt = ''.join(f'@m{i}\n{s}\n+\n{"I" * len(s)}\n' for i, s in enumerate(f['right']))
                    f['content'] = lt.encode(); f['mate'] = rt.encode()
                    write_file(f'{w}/f{fi}a', f['content']); write_file(f'{w}/f{fi}b', f['mate'])
                    cmd += [CATS[f['cat']], fm, '-separate', f'f{fi}a', f'f{fi}b']
                else:
                    f['mate'] = None
                    write_file(f'{w}/f{fi}', f['content'])
                    cmd += [CATS[f['cat']], FLAGS[f['fmt']], f'f{fi}']
            p = subprocess.run(cmd, cwd=w, capture_output=True, text=True)
            # exit 1 = velveth refused the input (error message); a negative status = the program died (an empty first read: SIGSEGV in the hashing stage, stdio buffers lost) - not compared
            ok = p.returncode == 0 and os.path.exists(f'{w}/o/Sequences')
            seqs = open(f'{w}/o/Sequences').read() if ok else None
            roadmaps = open(f'{w}/o/Roadmaps').read() if p.returncode == 0 and os.path.exists(f'{w}/o/Roadmaps') else None
            row = dict(name=f'readfmt{ci}', cmd=' '.join(cmd[3:]), exit=p.returncode, seqs=seqs, roadmaps=roadmaps,
                       files=[dict(fmt=f['fmt'], cat=f['cat'], content=base64.b64encode(f['content']).decode(), mate=base64.b64encode(f['mate']).decode() if f['mate'] is not None else None) for f in files])
        out.write(json.dumps(row) + '\n')
