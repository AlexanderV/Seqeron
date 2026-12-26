#!/usr/bin/env python3
"""BlastProteinSearch against NCBI BLAST+ blastp (produced with 2.12.0+): restricted preliminary alignment,
-soft_masking and -use_sw_tback.

    python3 -I blastp_search_oracle.py gen FIRST LAST N SETS            # proteome pairs of the B18 generator
    python3 -I blastp_search_oracle.py run SETS DRIVER_DLL [EVALUES]    # every configuration x E-value, HSP lists

DRIVER_DLL is blastp_search_driver.cs built as Program.cs of a console project referencing Seqeron.Genomics.Alignment.
"""
import collections, json, os, subprocess, sys, tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'B18'))
from protein_search_oracle import proteomes, etol

# name: (cbs, seg, soft, sw)
CONFIGS = {
    'plain': (0, 0, 0, 0), 'cbs2': (2, 0, 0, 0), 'seg': (0, 1, 0, 0), 'soft': (0, 1, 1, 0), 'softcbs2': (2, 1, 1, 0),
    'sw': (0, 0, 0, 1), 'swcbs2': (2, 0, 0, 1), 'softsw': (0, 1, 1, 1), 'softswcbs2': (2, 1, 1, 1),
}

def blastp(tmp, evalue, cbs, seg, soft, sw):
    cmd = ['blastp', '-query', f'{tmp}/q.faa', '-db', f'{tmp}/db.faa', '-evalue', evalue, '-max_target_seqs', '100000',
           '-comp_based_stats', str(cbs), '-seg', 'yes' if seg else 'no', '-soft_masking', 'true' if soft else 'false',
           '-outfmt', '6 qseqid sseqid score evalue qstart qend sstart send length nident'] + (['-use_sw_tback'] if sw else [])
    out = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    rows = []
    for line in out.splitlines():
        f = line.split('\t')
        rows.append([int(f[0][1:]), int(f[1][1:]), int(f[2]), float(f[3]),
                     int(f[4]) - 1, int(f[5]) - 1, int(f[6]) - 1, int(f[7]) - 1, int(f[8]), int(f[9])])
    return rows

def key(r):
    return (r[0], r[1], r[2], r[4], r[5], r[6], r[7], r[8], r[9])

def run(sets, dll, evalues, names):
    total = collections.defaultdict(collections.Counter)
    lines = open(sets).read().splitlines()
    for name in names:
        cbs, seg, soft, sw = CONFIGS[name]
        for evalue in evalues:
            with tempfile.TemporaryDirectory() as tmp:
                subprocess.run(['dotnet', dll, sets, f'{tmp}/ours.jsonl', evalue, str(cbs), str(seg), str(soft), str(sw)], check=True)
                c = total[(name, evalue)]
                for line, ours in zip(lines, open(f'{tmp}/ours.jsonl')):
                    s = json.loads(line)
                    for prefix, fn, seqs in (('a', 'q', s['a']), ('b', 'db', s['b'])):
                        with open(f'{tmp}/{fn}.faa', 'w') as f:
                            f.write(''.join(f'>{prefix}{i}\n{x}\n' for i, x in enumerate(seqs)))
                    subprocess.run(['makeblastdb', '-in', f'{tmp}/db.faa', '-dbtype', 'prot'], check=True, capture_output=True)
                    theirs = blastp(tmp, evalue, cbs, seg, soft, sw)
                    mine = json.loads(ours)
                    a, b = collections.Counter(map(key, theirs)), collections.Counter(map(key, mine))
                    c['blastp'] += len(theirs); c['ours'] += len(mine); c['equal'] += sum((a & b).values())
                    c['missing'] += sum((a - b).values()); c['extra'] += sum((b - a).values())
                    e = {key(r): r[3] for r in theirs}
                    c['evalue_diff'] += sum(1 for r in mine if key(r) in e and abs(r[3] - e[key(r)]) > etol(e[key(r)]))
                print(name, evalue, dict(c), flush=True)

if __name__ == '__main__':
    if sys.argv[1] == 'gen':
        with open(sys.argv[5], 'w') as f:
            for seed in range(int(sys.argv[2]), int(sys.argv[3]) + 1):
                a, b = proteomes(seed, int(sys.argv[4]))
                f.write(json.dumps({'a': a, 'b': b}) + '\n')
    else:
        evalues = sys.argv[4].split(',') if len(sys.argv) > 4 else ['10', '1e-3', '2e-4', '1e-6', '1e-10']
        names = sys.argv[5].split(',') if len(sys.argv) > 5 else list(CONFIGS)
        run(sys.argv[2], os.path.abspath(sys.argv[3]), evalues, names)
