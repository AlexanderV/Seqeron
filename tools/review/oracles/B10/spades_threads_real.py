#!/usr/bin/env python3
"""Real-binary check of the thread-chunk deviation of the SPAdes pair info improver (R22b, F1845; B21): `-t 1` against `-t 16` on the same rows.

DistanceEstimation's PairInfoImprover::FillMissing splits the edges into `max_threads` chunks (16 chunks for `-t 16`; the port processes one chunk) and merges the buffers in chunk order; the real binary is run
with `-t 1` (the reference of every other oracle) and `-t 16` on rows of an existing corpus and the final contigs / scaffolds / before_rr and the improver counters of spades.log are compared.
Usage: python3 -I spades_threads_real.py IN.jsonl[:N] OUT.jsonl      (IN rows are compact rows of spades_paired_real.py / spades_mp_real.py / spades_coord_real.py: genome, reads = start * 2 + strand, sparse edits, libs idx = [a, b))"""
import json, os, re, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spades_paired_real as pr  # noqa: E402
import spades_mp_real as mr  # noqa: E402
import spades_pe_variants_real as pv  # noqa: E402


def run(row, threads):
    reads = pv.rows_reads(row)
    libs = []
    for l in row['libs']:
        l = dict(l, idx=list(range(l['idx'][0], l['idx'][1])) if len(l['idx']) == 2 else l['idx'])
        l.setdefault('type', 'pe')
        libs.append(l)
    with tempfile.TemporaryDirectory() as w:
        args = ['spades.py', '--only-assembler', '-o', 'out', '-k', ','.join(map(str, row['ks'])), '-t', str(threads), '--disable-gzip-output']
        counts = {'pe': 0, 'hqmp': 0}
        for li, lib in enumerate(libs):
            counts[lib['type']] += 1
            n = counts[lib['type']]
            f1, f2 = f'{w}/l{li}_1.fa', f'{w}/l{li}_2.fa'
            with open(f1, 'w') as a, open(f2, 'w') as b:
                for j in lib['idx']:
                    a.write(f'>p{j}/1\n{reads[2 * j]}\n')
                    b.write(f'>p{j}/2\n{reads[2 * j + 1]}\n')
            args += [f'--{lib["type"]}{n}-1', f1, f'--{lib["type"]}{n}-2', f2, f'--{lib["type"]}{n}-{lib["orient"]}']
        subprocess.run(args, cwd=w, capture_output=True, text=True)
        out = f'{w}/out'
        if not os.path.exists(f'{out}/scaffolds.fasta'):
            return None
        txt = open(f'{out}/spades.log', errors='replace').read()
        return dict(before_rr=pr.fasta(f'{out}/before_rr.fasta'), contigs=pr.fasta(f'{out}/contigs.fasta'), scaffolds=pr.fasta(f'{out}/scaffolds.fasta'),
                    improver=re.findall(r'Paired info stats: missing = (\d+); contradictional = (\d+)', txt), index=re.findall(r'(?:Start|Done) filtering; library index size: (\d+)', txt))


def main():
    src, _, n = sys.argv[1].partition(':')
    rows = []
    for line in open(src):
        r = json.loads(line)
        a, b = run(r, 1), run(r, 16)
        if a is None or b is None:
            continue
        rows.append(dict(id=len(rows), source=os.path.basename(src), ks=r['ks'], genome=r['genome'], readLength=r['readLength'], reads=r['reads'], edits=r['edits'], libs=r['libs'], t1=a, t16=b))
        print(len(rows), 'same' if a == b else 'DIFF', flush=True)
        if n and len(rows) >= int(n):
            break
    with open(sys.argv[2], 'w') as f:
        for r in rows:
            f.write(json.dumps(r, separators=(',', ':')) + '\n')


if __name__ == '__main__':
    main()
