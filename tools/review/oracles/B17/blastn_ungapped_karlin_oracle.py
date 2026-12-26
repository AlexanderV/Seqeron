#!/usr/bin/env python3
"""BlastUngappedKarlin.ComputeNucleotide against NCBI BLAST+ blastn -ungapped (produced with 2.12.0+): the query-specific
ungapped lambda / K / H of the XML report for random queries with IUPAC codes and several reward / penalty pairs.

    python3 -I blastn_ungapped_karlin_oracle.py gen SEED N CASES           # "reward penalty query" lines
    python3 -I blastn_ungapped_karlin_oracle.py compare CASES DRIVER_DLL   # driver: blastn_ungapped_karlin_driver.cs
"""
import json, random, re, subprocess, sys, tempfile

SCORES = [(2, -3), (1, -2), (1, -3), (4, -5), (1, -1), (5, -4), (1, -4), (3, -2)]

def gen(seed, n, path):
    rng = random.Random(seed)
    with open(path, 'w') as f:
        for i in range(n):
            reward, penalty = SCORES[i % len(SCORES)]
            length = rng.randint(30, 600)
            at = rng.uniform(.1, .9)
            weights = [at / 2, (1 - at) / 2, (1 - at) / 2, at / 2]
            q = rng.choices('ACGT', weights, k=length)
            for code, share in zip('RYMKSWBDHVN', [rng.random() * rng.choice([0, 0, .02, .1]) for _ in range(11)]):
                for p in rng.sample(range(length), int(share * length)):
                    q[p] = code
            f.write(f'{reward} {penalty} {"".join(q)}\n')

def reference(reward, penalty, query, tmp):
    open(f'{tmp}/q.fa', 'w').write(f'>q\n{query}\n')
    open(f'{tmp}/s.fa', 'w').write(f'>s\n{query}\n')
    cmd = ['blastn', '-task', 'blastn', '-query', f'{tmp}/q.fa', '-subject', f'{tmp}/s.fa', '-ungapped', '-dust', 'no',
           '-soft_masking', 'false', '-reward', str(reward), '-penalty', str(penalty), '-outfmt', '5']
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        return None
    values = [re.search(rf'<Statistics_{n}>([^<]+)<', r.stdout) for n in ('lambda', 'kappa', 'entropy')]
    return None if any(v is None for v in values) else [float(v.group(1)) for v in values]

def compare(cases, dll):
    ours = subprocess.run(['dotnet', dll, cases], capture_output=True, text=True, check=True).stdout.splitlines()
    checked = different = skipped = 0
    with tempfile.TemporaryDirectory() as tmp:
        for line, mine in zip(open(cases), ours):
            reward, penalty, query = line.split()
            ref = reference(int(reward), int(penalty), query, tmp)
            mine = json.loads(mine)
            if ref is None or ref[0] <= 0:
                skipped += 1
                continue
            checked += 1
            if mine is None or any(abs(a - b) > 1e-9 * max(abs(b), 1e-3) for a, b in zip(mine, ref)):
                different += 1
                if different <= 5:
                    print(reward, penalty, query[:80], ref, mine)
    print(f'checked {checked}, different {different}, not reported by blastn {skipped}')

if __name__ == '__main__':
    if sys.argv[1] == 'gen':
        gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    else:
        compare(sys.argv[2], sys.argv[3])
