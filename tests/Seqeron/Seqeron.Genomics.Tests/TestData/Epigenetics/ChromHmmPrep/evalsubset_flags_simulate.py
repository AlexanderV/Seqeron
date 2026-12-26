# Generator of evalsubset_flags_oracle.txt (audit R3-A4: ChromHMM EvalSubset -many / -scalebeta / -lowmem).
#   python3 evalsubset_flags_simulate.py OUT      -> OUT/model.txt, OUT/data/cellA_chr{1,2}_binary.txt
# The oracle is ChromHMM v1.28 built from its Java source (ChromHMM.java, StateAnalysis.java, Util.java, Preprocessing.java,
# BrowserOutput.java, ConvertGeneTable.java, NestedEliminateInitialize.java of github.com/jernst98/ChromHMM; the image/BAM libraries
# were replaced by empty stubs because -noimage / text input never touches them):
#   java -cp build edu.mit.compbio.ChromHMM.ChromHMM MakeSegmentation -many -printposterior -printstatebyline OUT/model.txt OUT/data OUT/seg
#   java -cp build edu.mit.compbio.ChromHMM.ChromHMM EvalSubset -noimage [-many] [-scalebeta] [-lowmem] [-readstatesbyline|-readposterior] \
#        OUT/model.txt OUT/data OUT/seg PREFIX MASK
#   java -cp build ... MakeSegmentation [-many] [-scalebeta] -printstatebyline OUT/model.txt OUT/data OUT/ms_TAG   (blocks makeseg/TAG/*)
# for the 8 flag combinations x 3 input modes x the masks of the 'masks.txt' block; the files of the oracle are the PREFIX.txt outputs.
"""Generates the ChromHMM EvalSubset stress corpus (model + binarized data) whose emission products underflow double precision,
so that the -many / -scalebeta paths of the jar differ from the default path.  Deterministic (numpy seed)."""
import numpy as np, os, sys
out = sys.argv[1]
S, K = 5, 300
rng = np.random.default_rng(20261225)
# P(present) log-uniform over [1e-12, 0.5) for a low state/mark and its complement for a high one (no exact ties between states)
low = 10.0 ** rng.uniform(-12, np.log10(0.5), size=(S, K))
pres = np.where(rng.random((S, K)) < 0.5, low, 1 - low)
T = np.full((S, S), 0.02 / (S - 1)); np.fill_diagonal(T, 0.98)
init = np.full(S, 1.0 / S)
marks = [f"M{k+1}" for k in range(K)]
os.makedirs(out + "/data", exist_ok=True)
with open(out + "/model.txt", "w", newline="") as f:
    f.write(f"{S}\t{K}\tE\t-1000.0\t5\n")
    for s in range(S): f.write(f"probinit\t{s+1}\t{float(init[s])!r}\n")
    for s in range(S):
        for t in range(S): f.write(f"transitionprobs\t{s+1}\t{t+1}\t{float(T[s,t])!r}\n")
    for s in range(S):
        for k in range(K):
            f.write(f"emissionprobs\t{s+1}\t{k}\t{marks[k]}\t0\t{float(1-pres[s,k])!r}\n")
            f.write(f"emissionprobs\t{s+1}\t{k}\t{marks[k]}\t1\t{float(pres[s,k])!r}\n")
for chrom, n in (("chr1", 80), ("chr2", 60)):
    path = [rng.integers(0, S)]
    for _ in range(n - 1):
        path.append(path[-1] if rng.random() < 0.9 else rng.integers(0, S))
    rows = []
    for s in path:
        noise = 0.45 if rng.random() < 0.3 else 0.12     # a third of the bins is very noisy
        row = (rng.random(K) < pres[s]).astype(int)
        flip = rng.random(K) < noise
        row = np.where(flip, 1 - row, row)
        row = np.where(rng.random(K) < 0.03, 2, row)
        rows.append(row)
    with open(f"{out}/data/cellA_{chrom}_binary.txt", "w", newline="") as f:
        f.write(f"cellA\t{chrom}\n" + "\t".join(marks) + "\n")
        for r in rows: f.write("\t".join(map(str, r)) + "\n")
