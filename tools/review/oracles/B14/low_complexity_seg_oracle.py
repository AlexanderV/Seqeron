#!/usr/bin/env python3
"""Oracle for PROTMOTIF-LC-001 (ProteinMotifFinder.FindLowComplexityRegions).

Reference programs (Ubuntu packages): `segmasker` (ncbi-blast+ 2.12.0, blast_seg.c) and
`ncbi-seg` (0.0.20000620, the original seg.c of Wootton & Federhen).

  low_complexity_seg_oracle.py table                 regions of the sequences locked in the unit tests
  low_complexity_seg_oracle.py cases N SEED [ALPHA]  random cases, one per line: name W K1 K2 sequence (tab separated)
  low_complexity_seg_oracle.py compare CASES OURS    OURS lines: name <tab> start-end:complexity,...
  low_complexity_seg_oracle.py seg CASES OURS FLAG.. the same against `ncbi-seg -l` with the given flags (-t N, -m N, -o)
  low_complexity_seg_oracle.py masker CASES OURS     the same against the unmerged list that segmasker prints
  low_complexity_seg_oracle.py options               regions of the option cases locked in the unit tests

SegOptions settings: seg = SegOptions.NcbiSeg with MaxTrim = -t, MinHighComplexityLength = -m, MergeOverlaps = not -o;
masker = Compatibility BlastPlus, MergeOverlaps false.
"""
import math
import random
import subprocess
import sys
import tempfile

PRIO_HUMAN = (  # seg.doc, section EXAMPLES
    "MANLGCWMLVLFVATWSDLGLCKKRPKPGGWNTGGSRYPGQGSPGGNRYPPQGGGGWGQPHGGGWGQPHGGGWGQPHGGGWGQPHGGGWGQGGGTHSQWN"
    "KPSKPKTNMKHMAGAAAAGAVVGGLGGYMLGSAMSRPIIHFGSDYEDRYYRENMHRYPNQVYYRPMDEYSNQNNFVHDCVNITIKQHTVTTTTKGENFTE"
    "TDVKMMERVVEQMCITQYERESQAYYQRGSSMVLFSSPPVILLISFLIFLIVG")
FLANK, KNALF = "ACDEFGHIKLMN", "NMLKIHGFEDCA"
LOCKED = [
    ("prio_human", 12, 2.2, 2.5, PRIO_HUMAN),
    ("polyQ20_flanked", 12, 2.2, 2.5, FLANK + "Q" * 20 + KNALF),
    ("polyA12_flanked", 12, 2.2, 2.5, FLANK + "A" * 12 + KNALF),
    ("polyP20_flanked", 12, 2.2, 2.5, FLANK + "P" * 20 + KNALF),
    ("G14_spacer_S14", 12, 2.2, 2.5, "G" * 14 + FLANK + "S" * 14),
    ("A10W2N14", 12, 2.2, 2.5, FLANK + "A" * 10 + "WW" + "N" * 14),
    ("extension_only", 12, 2.2, 2.5, "AAACCCDDEEFF"),
    ("A11C", 12, 2.2, 2.5, "A" * 11 + "C"),
    ("A6C6", 12, 2.2, 2.5, "A" * 6 + "C" * 6),
    ("all20", 12, 2.2, 2.5, "ACDEFGHIKLMNPQRSTVWY"),
    ("W8_K2_tie_2.5", 8, 2.5, 2.5, "AACCDEFG"),
    ("X2_in_Q", 12, 2.2, 2.5, "QQQQQXXQQQQQ"),
    ("X3_in_Q", 12, 2.2, 2.5, "QQQQXXXQQQQQ"),
    ("polyX", 12, 2.2, 2.5, "X" * 20),
    ("homopolymer7", 7, 0.0, 0.0, "MKLA" + "S" * 9 + "DEFGHIK"),
]


LEFT_TRIM = "WSQQSSSWWSSEMMMEEMFFFFMEEFEFERRRRVVRVVVVVVVVRVRRVRVVVVRVVVRVVV"
LEFT_TRIM_2 = "PPQQQQPQPQQIYIIGKGKGMKKKG" + "L" * 20
LONG_RAW = "TRTETETRTKRNRTNEEEERRTNTKRNKNTNTEEERRNKRKEKKKLKLKLKLCLKKKCKDSSSDDSDSDSSDDSDSSDDSDDDDDSSDSDSDDDDDSSSDDSSD"
MERGE_INSIDE = "IFQLGIICIFGILCCCKFFFILILFFKLQCLFLIIKQQF"
OPTION_CASES = [
    ("prio_m31", PRIO_HUMAN, 12, 2.2, 2.5, ["-m", "31"]),
    ("prio_m36", PRIO_HUMAN, 12, 2.2, 2.5, ["-m", "36"]),
    ("polyQ_m13", FLANK + "Q" * 20 + KNALF, 12, 2.2, 2.5, ["-m", "13"]),
    ("polyQ_m12", FLANK + "Q" * 20 + KNALF, 12, 2.2, 2.5, ["-m", "12"]),
    ("long_t100", LONG_RAW, 12, 2.2, 2.5, []),
    ("long_t50", LONG_RAW, 12, 2.2, 2.5, ["-t", "50"]),
    ("long_t0", LONG_RAW, 12, 2.2, 2.5, ["-t", "0"]),
    ("merge_inside", MERGE_INSIDE, 7, 2.2, 2.5, []),
    ("X3_in_Q", "QQQQXXXQQQQQ", 12, 2.2, 2.5, []),
    ("gap_in_Q", "QQQQQQ-QQQQQ", 12, 2.2, 2.5, []),
    ("W12_tie_2.0", "AAACCCDDDEEE", 12, 2.0, 2.0, []),
    ("W10_tie_1.0", "AAAAACCCCC", 10, 1.0, 1.0, []),
    ("left_trim", LEFT_TRIM, 10, 1.8, 2.1, []),
    ("left_trim_2", LEFT_TRIM_2, 12, 2.2, 2.5, []),
]


def run_seg(name, window, k1, k2, seq, flags):
    """0-based regions of `ncbi-seg -l`; None if the program crashes."""
    with tempfile.NamedTemporaryFile("w", suffix=".fa") as f:
        f.write(f">{name}\n{seq}\n")
        f.flush()
        p = subprocess.run(["ncbi-seg", f.name, str(window), str(k1), str(k2), "-l", *flags], capture_output=True, text=True)
    if p.returncode < 0:
        return None
    heads = [line for line in p.stdout.splitlines() if line.startswith(">")]
    spans = [h[h.rindex("(", 0, h.index(" complexity")) + 1:h.index(") complexity")].split("-") for h in heads]
    return sorted((int(a) - 1, int(b) - 1, h.split("complexity=")[1].split()[0]) for h, (a, b) in zip(heads, spans))


def run_masker(name, window, k1, k2, seq):
    """0-based segments that segmasker prints, not merged."""
    with tempfile.NamedTemporaryFile("w", suffix=".fa") as f:
        f.write(f">{name}\n{seq}\n")
        f.flush()
        out = subprocess.run(["segmasker", "-in", f.name, "-window", str(window), "-locut", str(k1), "-hicut", str(k2)],
                             capture_output=True, text=True, check=True).stdout
    return sorted(tuple(int(x) for x in line.split(" - ")) for line in out.splitlines()[1:] if line.strip())


def compare_options(mode, cases_file, ours_file, flags):
    ours = dict(line.rstrip("\n").split("\t") for line in open(ours_file))
    n = regions = bad = crashed = bad_k = 0
    for line in open(cases_file):
        name, w, k1, k2, seq = line.rstrip("\n").split("\t")
        got = sorted((*(int(x) for x in r.split(":")[0].split("-")), float(r.split(":")[1])) for r in ours[name].split(",") if r)
        ref = run_seg(name, w, k1, k2, seq, flags) if mode == "seg" else run_masker(name, w, k1, k2, seq)
        n += 1
        if ref is None:
            crashed += 1
            continue
        regions += len(ref)
        if [g[:2] for g in got] != [r[:2] for r in ref]:
            bad += 1
            if bad <= 5:
                print("DIFF", name, w, k1, k2, seq, "\n  ours", got, "\n  reference", ref)
        elif mode == "seg":
            bad_k += sum(abs(g[2] - float(r[2])) > 0.00501 for g, r in zip(got, ref))
    print(f"{mode} {' '.join(flags)}: {n} cases, {regions} regions, {bad} differ, {bad_k} complexity mismatches, {crashed} reference crashes")


def run(tool, name, window, k1, k2, seq):
    with tempfile.NamedTemporaryFile("w", suffix=".fa") as f:
        f.write(f">{name}\n{seq}\n")
        f.flush()
        if tool == "segmasker":
            out = subprocess.run(["segmasker", "-in", f.name, "-window", str(window), "-locut", str(k1), "-hicut", str(k2)],
                                 capture_output=True, text=True, check=True).stdout
            # segmasker lists overlapping segments one by one; their union is what it masks
            merged = []
            for a, b in sorted(tuple(int(x) for x in line.split(" - ")) for line in out.splitlines()[1:] if line.strip()):
                if merged and a <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], b))
                else:
                    merged.append((a, b))
            return merged
        out = subprocess.run(["ncbi-seg", f.name, str(window), str(k1), str(k2), "-l"], capture_output=True, text=True).stdout
        regions = []
        for line in out.splitlines():
            if line.startswith(">"):
                a, b = line[line.rindex("(", 0, line.index(" complexity")) + 1:line.index(") complexity")].split("-")
                regions.append((int(a) - 1, int(b) - 1, line.split("complexity=")[1].split()[0]))
        return regions


def entropy(s):
    counts = [n for n in (s.upper().count(a) for a in "ACDEFGHIKLMNPQRSTVWY") if n]
    total = sum(counts)
    return math.log2(total) - sum(n * math.log2(n) for n in counts) / total if total else 0.0


def cases(n, seed, alphabet):
    rng = random.Random(seed)
    for i in range(n):
        parts = []
        for _ in range(rng.randint(1, 8)):
            k = rng.choice([1, 1, 2, 2, 3, 4, 5, 7, 20])
            pool = [rng.choice(alphabet) for _ in range(k)]
            parts.append("".join(rng.choice(pool) for _ in range(rng.randint(3, 60))))
        window = rng.choice([12, 12, 12, 12, 8, 10, 25, 7, 15, 16, 45])
        k1, k2 = rng.choice([(2.2, 2.5)] * 6 + [(1.8, 2.1), (2.5, 2.5), (3.0, 3.3), (0, 0), (1.5, 1.8), (3.4, 3.75), (2.0, 3.0)])
        yield f"c{i}", window, k1, k2, "".join(parts)


def main():
    mode = sys.argv[1]
    if mode == "table":
        for name, w, k1, k2, seq in LOCKED:
            seg = run("segmasker", name, w, k1, k2, seq)
            print(name, "| segmasker", [(a, b, round(entropy(seq[a:b + 1]), 12)) for a, b in seg],
                  "| ncbi-seg", run("ncbi-seg", name, w, k1, k2, seq))
    elif mode == "cases":
        for c in cases(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4] if len(sys.argv) > 4 else "ACDEFGHIKLMNPQRSTVWY"):
            print(*c, sep="\t")
    elif mode in ("seg", "masker"):
        compare_options(mode, sys.argv[2], sys.argv[3], sys.argv[4:])
    elif mode == "options":
        for name, seq, w, k1, k2, flags in OPTION_CASES:
            print(name, w, k1, k2, *flags, "| merged", run_seg(name, w, k1, k2, seq, flags),
                  "| -o", run_seg(name, w, k1, k2, seq, [*flags, "-o"]), "| segmasker list", run_masker(name, w, k1, k2, seq))
    elif mode == "compare":
        ours = dict(line.rstrip("\n").split("\t") for line in open(sys.argv[3]))
        n = bad = bad_seg = regions = bad_k = 0
        for line in open(sys.argv[2]):
            name, w, k1, k2, seq = line.rstrip("\n").split("\t")
            got = [r.split(":") for r in ours[name].split(",") if r]
            spans = [tuple(int(x) for x in r[0].split("-")) for r in got]
            ref = run("segmasker", name, w, k1, k2, seq)
            seg = run("ncbi-seg", name, w, k1, k2, seq)
            n += 1
            regions += len(ref)
            bad_k += sum(abs(float(r[1]) - entropy(seq[a:b + 1])) > 1e-9 for r, (a, b) in zip(got, spans))
            if spans == [s[:2] for s in seg]:
                bad_k += sum(abs(float(r[1]) - float(s[2])) > 0.00501 for r, s in zip(got, seg))
            else:
                bad_seg += 1
            if spans != ref:
                bad += 1
                if bad <= 5:
                    print("DIFF", name, w, k1, k2, seq, "\n  ours", spans, "\n  segmasker", ref, "\n  ncbi-seg", seg)
        print(f"{n} cases, {regions} segmasker regions: {bad} differ from segmasker, {bad_seg} from ncbi-seg, "
              f"{bad_k} complexity mismatches")


if __name__ == "__main__":
    main()
