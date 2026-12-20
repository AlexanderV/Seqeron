#!/usr/bin/env python3
"""Real-binary oracle for the fixed buffers of velveth `-sam` / `-bam` (R16-WP15, F1482): velveth 1.2.10 (apt package velvet 1.2.10+dfsg1-8; samtools makes the BAM from the SAM text).

`readSAMFile` reads with `fgets(line, 5000)`: a record line of 4999 or more characters arrives in pieces, the second piece has no tab-separated 4th field and `sscanf(strtok(NULL, ...))` dereferences a null pointer
(SIGSEGV). `readBAMFile` copies the read into `previous_seq[5000]` and the CIGAR text into `cigar[5000]` with fortified `strcpy` / `strcat`: 5000 or more bases / characters abort ("buffer overflow detected").

One row per velveth call (jsonl): name, kind (sam | bam), what (line | read | cigar), size (the quantity that is varied), sam (the lines), bam (base64), paired, exit (0, -11 SIGSEGV, -6 SIGABRT),
seqs (the Sequences file text of a successful call, references skipped: [name, category, sequence, [[refid, pos], ...]], else null).

Usage: python3 -I velvet_sam_limits_real_oracle.py OUT.jsonl [SEED]   (needs velveth samtools on PATH; then gzip_corpora.py)."""
import base64, json, os, random, subprocess, sys, tempfile

REF = None


def parse_sequences(path):
    rows, cur = [], None
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('>'):
            name, idx, cat = line[1:].split('\t'); cur = [name, int(cat), '', []]; rows.append(cur)
        elif line.startswith('M\t'):
            _, rid, pos = line.split('\t'); cur[3].append([int(rid), int(pos)])
        else:
            cur[2] += line
    return [r for r in rows if r[1] != 6]


def sam_record(name, flag, pos, seq, cigar=None):
    return '\t'.join([name, str(flag), 'chr1', str(pos), '60', cigar or f'{len(seq)}M', '*', '0', '0', seq, 'I' * len(seq)])


def run_case(kind, lines, paired, what, size, ref):
    with tempfile.TemporaryDirectory() as w:
        open(f'{w}/ref.fa', 'w').write('>chr1\n' + ref + '\n')
        text = '@HD\tVN:1.0\n@SQ\tSN:chr1\tLN:%d\n' % len(ref) + ''.join(l + '\n' for l in lines)
        open(f'{w}/x.sam', 'w').write(text)
        fn = 'x.sam'
        if kind == 'bam':
            subprocess.run(['samtools', 'view', '-b', '-o', f'{w}/x.bam', f'{w}/x.sam'], capture_output=True)
            fn = 'x.bam'
        p = subprocess.run(['velveth', 'o', '21', '-reference', '-fasta', 'ref.fa', '-shortPaired' if paired else '-short', '-' + kind, fn], cwd=w, capture_output=True, text=True)
        row = dict(kind=kind, what=what, size=size, sam=lines, paired=paired, exit=p.returncode, refheaders=['chr1'], ref=ref)
        row['bam'] = base64.b64encode(open(f'{w}/x.bam', 'rb').read()).decode() if kind == 'bam' else None
        row['seqs'] = parse_sequences(f'{w}/o/Sequences') if p.returncode == 0 else None
        return row


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 160117)
    ref = ''.join(rng.choice('ACGT') for _ in range(30000))
    out = open(sys.argv[1], 'w')
    rows = []
    # SAM: a record line of exactly `target` characters (without the line end); the qname is padded
    for target in (3000, 4000, 4900, 4990, 4996, 4997, 4998, 4999, 5000, 5001, 5100, 6000):
        L = 1000 if target < 4000 else 2400
        base = len(sam_record('x', 0, 101, ref[100:100 + L]))
        if target < base:
            L = (target - 40) // 2
            base = len(sam_record('x', 0, 101, ref[100:100 + L]))
        q = 'x' * (1 + target - base)
        lines = [sam_record(q, 0, 101, ref[100:100 + L]), sam_record('r2', 0, 201, ref[200:260])]
        assert len(lines[0]) == target, (target, len(lines[0]))
        rows.append(run_case('sam', lines, False, 'line', target, ref))
    # SAM: a very long read (the line is far over the limit), paired mates, a '@' in the continuation piece (quality starting with '@')
    for L in (2600, 4000):
        rows.append(run_case('sam', [sam_record('r1', 0, 101, ref[100:100 + L]), sam_record('r2', 0, 201, ref[200:260])], False, 'line', 2 * L + 40, ref))
    # BAM: read length around 5000
    for L in (4000, 4990, 4998, 4999, 5000, 5001, 5100, 9000):
        rows.append(run_case('bam', [sam_record('r1', 0, 101, ref[100:100 + L]), sam_record('r2', 0, 201, ref[200:260])], False, 'read', L, ref))
    rows.append(run_case('bam', [sam_record('p1', 0x41, 101, ref[100:160]), sam_record('p1', 0x81, 301, ref[300:360]), sam_record('p2', 0x41, 401, ref[400:460]), sam_record('p2', 0x81, 601, ref[600:6060 if False else 5600 + 160])], True, 'read', 5160, ref))
    # BAM: CIGAR text around 5000 characters ("1M1I" x n then a long M)
    for n in (200, 800, 1200, 1240, 1248, 1249, 1250, 1251, 1300):
        s = ref[100:100 + 3 * n + 60]
        cig = '1M1I' * n + '%dM' % (len(s) - 2 * n)
        rows.append(run_case('bam', [sam_record('r1', 0, 101, s, cig), sam_record('r2', 0, 201, ref[200:260])], False, 'cigar', len(cig), ref))
    for r in rows:
        out.write(json.dumps(r) + '\n')
