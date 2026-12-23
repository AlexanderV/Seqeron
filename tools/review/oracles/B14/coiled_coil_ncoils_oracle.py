#!/usr/bin/env python3
"""PROTMOTIF-CC-001 oracle: independent port of COILS, checked against the ncoils and pepcoil binaries.

Requires the Debian/Ubuntu packages `ncoils` (R. B. Russell and A. N. Lupas, 2002) and `emboss` (pepcoil), and numpy.
The matrices and the score distributions are read from the installed data files, not copied here.

  coiled_coil_ncoils_oracle.py check FASTA   compare the port with the ncoils binary, residue by residue
  coiled_coil_ncoils_oracle.py pepcoil FASTA compare the seven-register rule with pepcoil (stretch maxima)
  coiled_coil_ncoils_oracle.py calib FASTA   mean/sd of the residue scores of (globular) proteins for both register rules
  coiled_coil_ncoils_oracle.py dump  FASTA   JSON lines for the C# comparison (all matrices, windows, weights)
  coiled_coil_ncoils_oracle.py regions FASTA regions (0-based, inclusive) of the default settings
"""
import json
import math
import re
import subprocess
import sys

import numpy as np

DATA = "/usr/share/ncoils"
FILES = {"MTIDK": "new.mat", "MTK": "old.mat"}
AA = "ACDEFGHIKLMNPQRSTVWY"


def read_matrix(name, zero=None):
    """Frequencies and score distributions. A zero frequency becomes `zero`, or the smallest non-zero one (ncoils)."""
    table, fits = {}, {}
    for line in open(f"{DATA}/{FILES[name]}"):
        f = line.split()
        if not f or f[0].startswith("%"):
            continue
        if f[0] in ("w", "uw"):
            fits[(int(f[1]), f[0] == "w")] = tuple(map(float, f[2:7]))
        else:
            table[f[0]] = list(map(float, f[1:8]))
    zero = zero or min(v for row in table.values() for v in row if v > 0)
    return {a: [v if v > 0 else zero for v in row] for a, row in table.items()}, fits


def read_fasta(path):
    out, name = [], None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            out.append([name, ""])
        elif name:
            out[-1][1] += line.upper()
    return out


def profile(seq, matrix="MTIDK", window=28, weighted=False, all_registers=True, keep_zeros=False):
    """Residue scores, probabilities and heptad letters. keep_zeros: a zero frequency makes the mean 0 (pepcoil)."""
    table, fits = read_matrix(matrix, 1e-300 if keep_zeros else None)
    n = len(seq)
    score, hept = [0.0] * n, ["x"] * n
    known = np.array([c in AA for c in seq], bool)
    weights = np.array([2.5 if weighted and p in (0, 3) else 1.0 for p in range(7)])
    logs = np.array([[math.log(v) for v in table[c]] if c in AA else [0.0] * 7 for c in seq]).reshape(n, 7) * weights
    for w in range(n - window + 1):
        for frame in range(7 if all_registers else 1):
            pos = (np.arange(window) + frame) % 7
            total = float(np.dot(weights[pos], known[w:w + window]))
            if total == 0:
                continue
            s = math.exp(logs[np.arange(w, w + window), pos].sum() / total)
            for j in range(window):
                if known[w + j] and s > score[w + j]:
                    score[w + j], hept[w + j] = s, "abcdefg"[pos[j]]
    m_cc, sd_cc, m_g, sd_g, ratio = fits[(window, weighted)]
    prob = []
    for s in score:
        cc = math.exp(-0.5 * ((s - m_cc) / sd_cc) ** 2) / sd_cc
        g = math.exp(-0.5 * ((s - m_g) / sd_g) ** 2) / sd_g
        prob.append(cc / (ratio * g + cc))
    return score, prob, hept


def ncoils(records, matrix, window, weighted):
    args = ["ncoils", "-m", f"{DATA}/{FILES[matrix]}", "-win", str(window)] + (["-w"] if weighted else [])
    text = "".join(f">{n}\n{s}\n" for n, s in records)
    out = subprocess.run(args, input=text, text=True, capture_output=True, env={"COILSDIR": DATA, "PATH": "/usr/bin"}).stdout
    rows = [l.split() for l in out.splitlines() if re.match(r"\s*\d+ ", l)]
    return [(float(r[3]), float(r[4]), r[2]) for r in rows]


def pepcoil(seq, window):
    """[start, end, max score] of every coiled and non-coiled stretch, 1-based.

    pepcoil reports a coil from its last register change on, but with the maximum of the whole coil; the start is
    therefore moved back to the end of the previous stretch.
    """
    out = subprocess.run(["pepcoil", "-filter", "-window", str(window), "-other", "-noframe", "-rformat", "excel"],
                         input=f">s\n{seq}\n", text=True, capture_output=True).stdout
    rows, end = [], 0
    for f in (l.split("\t") for l in out.splitlines()[1:]):
        if len(f) > 3:
            rows.append((end + 1, int(f[2]), float(f[3])))
            end = int(f[2])
    return rows


def regions(prob, threshold=0.5):
    out, start = [], None
    for i, p in enumerate(prob + [-1.0]):
        if p >= threshold and start is None:
            start = i
        elif p < threshold and start is not None:
            out.append((start, i - 1, max(prob[start:i])))
            start = None
    return out


def main():
    mode, records = sys.argv[1], read_fasta(sys.argv[2])
    if mode == "check":
        for matrix in FILES:
            for window in (14, 21, 28):
                for weighted in (False, True):
                    ref, k = ncoils(records, matrix, window, weighted), 0
                    ds = dp = heptad = 0
                    for _, s in records:
                        for a, b, c in zip(*profile(s, matrix, window, weighted, all_registers=False)):
                            rs, rp, rh = ref[k]
                            k += 1
                            ds, dp, heptad = max(ds, abs(a - rs)), max(dp, abs(b - rp)), heptad + (c != rh)
                    print(f"ncoils {matrix} win {window} weighted {weighted}: residues {k}/{len(ref)} "
                          f"max score diff {ds:.5f} max P diff {dp:.5f} heptad letters different {heptad}")
    elif mode == "pepcoil":
        n = equal = 0
        for name, s in records:
            # pepcoil also scores one window that starts one residue too late and reads past the end; leave its residues out
            sc = profile(s, "MTK", 28, False, True, keep_zeros=True)[0]
            for a, b, v in pepcoil(s, 28):
                if b > len(s) - 28:
                    continue
                n += 1
                equal += abs(max(sc[a - 1:b]) - v) < 6e-4
                if abs(max(sc[a - 1:b]) - v) >= 6e-4:
                    print(name, a, b, v, round(max(sc[a - 1:b]), 3))
        print(f"pepcoil, all seven registers, MTK 28: {equal}/{n} stretches have the same maximum score")
    elif mode == "calib":
        for matrix in FILES:
            for window in (14, 21, 28):
                for weighted in (False, True):
                    row = []
                    for every in (False, True):
                        v = np.concatenate([profile(s, matrix, window, weighted, every)[0] for _, s in records if len(s) >= window])
                        row.append(f"{v.mean():.3f}/{v.std():.3f}")
                    fit = read_matrix(matrix)[1][(window, weighted)]
                    print(matrix, window, "w" if weighted else "uw", "published globular", fit[2], fit[3],
                          "| window start = a only", row[0], "| all frames", row[1], flush=True)
    elif mode == "dump":
        for n, s in records:
            for matrix in FILES:
                for window in (14, 21, 28):
                    for weighted in (False, True):
                        for every in (False, True):
                            sc, p, h = profile(s, matrix, window, weighted, every)
                            print(json.dumps(dict(id=n, seq=s, matrix=matrix, window=window, weighted=weighted,
                                                  allRegisters=every, score=sc, prob=p, heptad="".join(h))))
    elif mode == "regions":
        for n, s in records:
            for every in (False, True):
                print(n, len(s), "all" if every else "a-only", regions(profile(s, all_registers=every)[1]))


if __name__ == "__main__":
    main()
