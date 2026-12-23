#!/usr/bin/env python3
"""Real-binary regression rows for the single-precision domain definition of Plan7ProfileHmm (round 24d, F2290-F2299): HMMER 3.4 (apt: hmmer 3.4+dfsg-2).

Regenerates fresh corpora with hmmer_h74_oracle.py (seeds 9101-9103, 8 families x 400 repeat / overlap targets) and keeps the targets on which the double-precision
port differed from hmmsearch (domain count, envelope, alignment or HMM coordinates, score, bias): the profile text, the sequence and the hit of the 'all' option set
(-E 1e9 --domE 1e9; 'max' for the one degenerate row); envelope, coordinates, scores and bias do not depend on the number of targets.
Usage: python3 -I hmmer_r24d_sp_oracle.py OUT.jsonl   (needs hmmbuild/hmmsearch)"""
import json, os, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
PICK = {
    9101: 'f1_t99 f1_t139 f2_t227 f2_t107 f2_t163 f4_t155 f5_t43 f5_t235 f5_t115 f7_t355',
    9102: 'f0_t112 f4_t27 f4_t387 f7_t3 f7_t59 f7_t387 f7_t91',
    9103: 'f0_t27 f2_t147 f2_t347 f6_t336',
}
# one row of hmmer_degenerate_oracle.py run with every random.Random seed x replaced by x * 1000003 + 78 (option set 'max'): a 0.05-bit printed tie
DEGENERATE = (78, 'max', 'f4_t15')
SEEDED = '''import random, runpy, sys
_R, OFFSET = random.Random, int(sys.argv[1])
class R(_R):
    def __init__(self, x=None): super().__init__(None if x is None else x * 1000003 + OFFSET)
random.Random = R
sys.argv = sys.argv[2:]
runpy.run_path(sys.argv[0], run_name='__main__')'''


def main():
    work = tempfile.mkdtemp()
    with open(sys.argv[1], 'w') as out:
        for seed, names in PICK.items():
            corpus = f'{work}/h74_{seed}.jsonl'
            subprocess.run([sys.executable, '-I', os.path.join(HERE, 'hmmer_h74_oracle.py'), corpus, str(seed)], check=True)
            hmms, targets, runs = {}, {}, {}
            for line in open(corpus):
                r = json.loads(line)
                if r['kind'] == 'hmm': hmms[r['fam']] = r['text']
                elif r['kind'] == 'target': targets[(r['fam'], r['name'])] = r['seq']
                elif r['config'] == 'all': runs[r['fam']] = r
            for name in names.split():
                fam = int(name[1:name.index('_')])
                out.write(json.dumps({'seed': seed, 'name': name, 'hmm': hmms[fam], 'seq': targets[(fam, name)],
                                      'hit': next((x for x in runs[fam]['seqs'] if x['name'] == name), None), 'doms': runs[fam]['doms'].get(name, [])}) + '\n')
        offset, config, name = DEGENERATE
        corpus = f'{work}/deg_{offset}.jsonl'
        subprocess.run([sys.executable, '-I', '-c', SEEDED, str(offset), os.path.join(HERE, 'hmmer_degenerate_oracle.py'), corpus], check=True)
        rows = [json.loads(line) for line in open(corpus)]
        fam = int(name[1:name.index('_')])
        run = next(r for r in rows if r['kind'] == 'run' and r['fam'] == fam and r['config'] == config)
        out.write(json.dumps({'seed': offset, 'name': name, 'hmm': next(r['text'] for r in rows if r['kind'] == 'hmm' and r['fam'] == fam),
                              'seq': next(r['seq'] for r in rows if r['kind'] == 'target' and r['fam'] == fam and r['name'] == name),
                              'max': True, 'hit': next(x for x in run['seqs'] if x['name'] == name), 'doms': run['doms'][name]}) + '\n')


if __name__ == '__main__':
    main()
