#!/usr/bin/env python3
"""R10-WP7 (F861): run the REAL bowtie2 (2.5.2) on every row of the frozen Bowtie 2 oracle corpora (rows produced by the Python transcription
of the Bowtie 2 sources) and compare POS/CIGAR/AS/XS/MAPQ/strand.  Usage: bowtie2_real_vs_frozen.py DATADIR [file-stem ...]  (prints one line per
file and the first differing rows; --dump FILE writes every differing row as jsonl).  Needs `bowtie2`, `bowtie2-build` on PATH."""
import gzip, json, os, re, subprocess, sys, tempfile
FILES = {  # stem: default local flag
    'bowtie2_ties_oracle': False, 'bowtie2_onemm_oracle': False, 'bowtie2_local_oracle': True, 'bowtie2_local_ties_oracle': True,
    'bowtie2_local_onemm_oracle': True, 'bowtie2_local_sat_oracle': True, 'bowtie2_heuristic_oracle': False,
    'bowtie2_ungapped_oracle': True, 'bowtie2_nceil_oracle': False}


def run_row(row, local, work):
    open(f'{work}/ref.fa', 'w').write('>ref\n' + row['ref'] + '\n')
    subprocess.run(['bowtie2-build', '-q', f'{work}/ref.fa', f'{work}/ref'], check=True, stdout=subprocess.DEVNULL)
    q = row.get('qual') or 'I' * len(row['read'])
    open(f'{work}/r.fq', 'w').write(f"@{row['name']}\n{row['read']}\n+\n{q}\n")
    o = row.get('opts', {})
    cmd = ['bowtie2', '--local' if (o.get('local', local)) else '--end-to-end', '--no-hd', '-x', f'{work}/ref', '-U', f'{work}/r.fq']
    if 'rdg' in o: cmd += ['--rdg', ','.join(map(str, o['rdg'])), '--rfg', ','.join(map(str, o['rfg']))]
    if row.get('nceil'): cmd += ['--n-ceil', row['nceil']]
    if row.get('ignore_quals'): cmd += ['--ignore-quals']
    sam = subprocess.run(cmd, capture_output=True, text=True).stdout.strip().split('\n')[0].split('\t')
    if sam[1] == '4': return None
    l = '\t'.join(sam)
    xs = re.search(r'XS:i:(-?\d+)', l)
    return {'pos': int(sam[3]) - 1, 'cigar': sam[5], 'score': int(re.search(r'AS:i:(-?\d+)', l).group(1)),
            'second': int(xs.group(1)) if xs else None, 'mapq': int(sam[4]), 'reverse': bool(int(sam[1]) & 16)}


def main():
    d = sys.argv[1]; stems = [a for a in sys.argv[2:] if not a.startswith('--')] or list(FILES)
    dump = open(sys.argv[sys.argv.index('--dump') + 1], 'w') if '--dump' in sys.argv else None
    if dump: stems = [s for s in stems if s != sys.argv[sys.argv.index('--dump') + 1]]
    for stem in stems:
        fp = os.path.join(d, stem + '.jsonl')   # the embedded corpora are stored gzipped (gzip_corpora.py)
        rows = [json.loads(l) for l in (gzip.open(fp + '.gz', 'rt') if os.path.exists(fp + '.gz') else open(fp))]
        same = diff = 0; fields = {}
        for row in rows:
            with tempfile.TemporaryDirectory() as w:
                real = run_row(row, FILES[stem], w)
            exp = row['expected']
            e = None if exp is None else {k: exp[k] for k in ('pos', 'cigar', 'score', 'second', 'mapq', 'reverse')}
            if real == e: same += 1; continue
            diff += 1
            if real is not None and e is not None:
                for k in e:
                    if real[k] != e[k]: fields[k] = fields.get(k, 0) + 1
            else: fields['aligned-vs-unaligned'] = fields.get('aligned-vs-unaligned', 0) + 1
            if dump: dump.write(json.dumps({'file': stem, 'name': row['name'], 'real': real, 'frozen': e}) + '\n')
        print(f'{stem}: rows {len(rows)} identical {same} different {diff} {fields}', flush=True)


if __name__ == '__main__':
    main()
