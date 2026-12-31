#!/usr/bin/env python3
"""PSIPRED 4.1 single-sequence oracle (seq2mtx -> psipred x3 -> psipass2), built from the public source (build_psipred.sh).
usage: gen_psipred_oracle.py <work-dir> <out.tsv> [<real-weights-dir>]
 - synthetic weights (synth.py: real topology, random values) are always used and written to <work-dir>/synth/ (weights.dat, .dat2, .dat3, weights_p2.dat)
 - <real-weights-dir> (psipred/data) adds the rows of the real trained networks.
TSV: set, id, sequence, iterations, dca, dcb, pass2 states, then the ss2 columns C/H/E (3-decimal text exactly as psipass2 prints them), then the pass-1 .ss columns C/H/E.
"""
import os, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from synth import write_weights

SEQS = [
    ("p05", "MKTAY"),
    ("p07", "ACDEFGH"),
    ("p20", "MKTAYIAKQRQISFVKSHFS"),
    ("p33", "GSHMLEDPAKRQLLKAVGDGSWTEELQKHYE"),
    ("p60", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK"),
    ("p61x", "ACDEFGHIKLMNPQRSTVWYBZXUOJACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYX"),
    ("p120", "MSDKIIHLTDDSFDTDVLKADGAILVDFWAEWCGPCKMIAPILDEIADEYQGKLTVAKLNIDQNPGTAPKYGIRGIPTLLLFKNGEVAATKVGALSKGQLKEFLDANLAGSGSGHMHHHHHHSSGLVPRGSHM"),
    ("p250", ("MGSSHHHHHHSSGLVPRGSHMASMTGGQQMGRGSEFELRRQACGRTRAPPPPPLRSGCGSDSEEEGPPGAAGG" * 4)[:250]),
]
SCALE = 40000  # weights uniform in +-0.4 (five decimals); the default +-0.1 left all outputs within 0.03 of 0.5
VARIANTS = [(1, "1.0", "1.0"), (3, "1.0", "1.0"), (2, "1.2", "0.8")]

def run(binary_dir, wdir, names, seq, sid, tmp, iters, dca, dcb):
    fa = os.path.join(tmp, "x.fasta"); open(fa, "w").write(f">{sid}\n{seq}\n")
    mtx = os.path.join(tmp, "x.mtx"); ss = os.path.join(tmp, "x.ss"); ss2 = os.path.join(tmp, "x.ss2")
    with open(mtx, "w") as f: subprocess.run([f"{binary_dir}/seq2mtx", fa], stdout=f, check=True)
    with open(ss, "w") as f: subprocess.run([f"{binary_dir}/psipred", mtx] + [os.path.join(wdir, n) for n in names[:3]], stdout=f, check=True)
    subprocess.run([f"{binary_dir}/psipass2", os.path.join(wdir, names[3]), str(iters), dca, dcb, ss2, ss], stdout=subprocess.DEVNULL, check=True)
    def cols(path, first):
        rows = [l.split() for l in open(path).read().splitlines()[first:] if l.strip()]
        return "".join(r[2] for r in rows), [r[3:6] for r in rows]
    st1, p1 = cols(ss, 0)
    st2, p2 = cols(ss2, 2)
    return st2, p2, p1

def main():
    work, out = sys.argv[1], sys.argv[2]
    real = sys.argv[3] if len(sys.argv) > 3 else None
    b = os.path.join(work, "bin")
    synth = os.path.join(work, "synth"); os.makedirs(synth, exist_ok=True)
    names = ["weights.dat", "weights.dat2", "weights.dat3", "weights_p2.dat"]
    for n, seed, cnt in zip(names, (11, 22, 33, 44), (498313, 498313, 498313, 1703)):
        write_weights(os.path.join(synth, n), seed * 1_000_003, cnt, SCALE)
    sets = [("synthetic", synth)] + ([("real", real)] if real else [])
    with open(out, "w", newline="\n") as f, tempfile.TemporaryDirectory() as tmp:
        f.write("# set\tid\tsequence\titerations\tdca\tdcb\tpass2_states\tC\tH\tE (pass 2, 3-decimal text of the .ss2 file)\tC\tH\tE (pass 1 .ss file)\n")
        for sname, wdir in sets:
            for sid, seq in SEQS:
                for iters, dca, dcb in (VARIANTS if sname == "synthetic" and sid in ("p33", "p60") else VARIANTS[:1]):
                    st, p2, p1 = run(b, wdir, names, seq, sid, tmp, iters, dca, dcb)
                    cols = [",".join(r[k] for r in p2) for k in range(3)] + [",".join(r[k] for r in p1) for k in range(3)]
                    f.write("\t".join([sname, sid, seq, str(iters), dca, dcb, st] + cols) + "\n")

main()
