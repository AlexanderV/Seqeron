"""B10 R3-WP12 oracle: NCBI SEG (BLAST+ segmasker 2.12.0, window 10 / locut 1.8 / hicut 2.1 as in blast_kappa.c BLASTP_MASK_INSTRUCTIONS) on random,
biased and low-complexity proteins.  Output: one JSON line {seq, masked: [[start, end], ...]} (0-based inclusive intervals as printed by `-outfmt interval`).
Usage: seg_oracle.py OUT.jsonl SEED N   (needs blast+ segmasker on PATH)."""
import json, random, subprocess, sys, tempfile, os
AA = "ACDEFGHIKLMNPQRSTVWY"
ROB = dict(A=78.05, C=19.25, D=53.64, E=62.95, F=38.56, G=73.77, H=21.99, I=51.42, K=57.44, L=90.19, M=22.43, N=44.87, P=52.03, Q=42.64, R=51.29, S=71.20, T=58.41, V=64.41, W=13.30, Y=32.16)

def make(rng):
    n = rng.randint(15, 420)
    w = [ROB[a] for a in AA]
    fav = rng.sample(AA, rng.choice([1, 2, 3, 5]))
    strength = rng.choice([0.0, 0.3, 0.55, 0.8])
    out = []
    while len(out) < n:
        r = rng.random()
        if r < 0.03:
            out.extend(rng.choice(AA) * rng.randint(4, 25))
        elif r < 0.05:
            unit = "".join(rng.choice(AA) for _ in range(rng.randint(2, 4)))
            out.extend(unit * rng.randint(3, 8))
        elif r < 0.06:
            out.extend("X" * rng.randint(1, 4))
        elif rng.random() < strength:
            out.append(rng.choice(fav))
        else:
            out.append(rng.choices(AA, weights=w)[0])
    return "".join(out[:n])

def main():
    out, seed, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    rng = random.Random(seed)
    seqs = [make(rng) for _ in range(n)]
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "s.fa")
        open(fa, "w").write("".join(f">s{i}\n{s}\n" for i, s in enumerate(seqs)))
        res = subprocess.run(["segmasker", "-in", fa, "-window", "10", "-locut", "1.8", "-hicut", "2.1", "-outfmt", "interval"],
                             check=True, capture_output=True, text=True).stdout.splitlines()
    masks = {i: [] for i in range(n)}
    cur = None
    for line in res:
        if line.startswith(">"):
            cur = int(line[2:].split()[0])
        elif line.strip():
            a, b = line.replace("-", " ").split()
            masks[cur].append([int(a), int(b)])
    with open(out, "w") as fh:
        for i, s in enumerate(seqs):
            fh.write(json.dumps(dict(seq=s, masked=masks[i])) + "\n")
main()
