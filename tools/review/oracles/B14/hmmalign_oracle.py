#!/usr/bin/env python3
"""PROTMOTIF-HMM-001 oracle: Plan7ProfileHmm.AlignSequence against the real HMMER 3.4 hmmalign (and hmmbuild).

Usage: hmmalign_oracle.py <repo> <empty tmp dir> [random profiles] [seed]
Profiles: the bundled Pfam HMMs of Analysis and Metagenomics plus random ones built with hmmbuild. Sequences per profile:
noisy consensus copies, fragments, insertions, two or three concatenated copies (these overflow p7_Decoding and take
hmmalign's generic fallback), shuffled / random background, degenerate letters, '*', lower case, long flanks.
Every sequence's hmmalign row (match columns, inserted residues of the aligned region, PP codes) is compared with ours.
"""
import glob, json, os, random, subprocess, sys

repo, tmp = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
count = int(sys.argv[3]) if len(sys.argv) > 3 else 60
rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
os.makedirs(tmp, exist_ok=True)
AA = "ACDEFGHIKLMNPQRSTVWY"


def mutate(s, rate, indel, longest=4):
    out = []
    for c in s:
        if rng.random() < indel:
            if rng.random() < 0.5:
                continue
            out.append("".join(rng.choice(AA) for _ in range(rng.randint(1, longest))))
        out.append(rng.choice(AA) if rng.random() < rate else c)
    return "".join(out)


def noise(n):
    return "".join(rng.choice(AA) for _ in range(n))


def random_profile(index):
    m = rng.choice([1, 2, 3, 4, 5, 8, 9, 12, 17, 25, 40, 63, 64, 65, 90, 130, 200, 320]) if index % 3 else rng.randint(1, 150)
    root = noise(m)
    rows = []
    for r in range(rng.randint(1, 12)):
        cols = [rng.choice(AA) if rng.random() < 0.25 else c for c in root]
        cols = ["-" if rng.random() < 0.08 and r else c for c in cols]
        rows.append(cols)
    inserts = [rng.randint(0, m - 1) for _ in range(rng.randint(0, 3))]
    sto = os.path.join(tmp, "r%d.sto" % index)
    with open(sto, "w") as f:
        f.write("# STOCKHOLM 1.0\n#=GF ID r%d\n" % index)
        rf = None
        for r, cols in enumerate(rows):
            text, mask = "", ""
            for k, c in enumerate(cols):
                text += c
                mask += "x"
                for p in inserts:
                    if p == k:
                        text += noise(2) if r % 3 == 1 else "--"
                        mask += ".."
            rf = mask
            f.write("s%d %s\n" % (r, text if text.strip("-") else root + "-" * (len(text) - m)))
        f.write("#=GC RF %s\n//\n" % rf)
    hmm = os.path.join(tmp, "r%d.hmm" % index)
    subprocess.run(["hmmbuild", "--amino", "--hand", "--seed", "42", hmm, sto], check=True, stdout=subprocess.DEVNULL)
    return hmm


def consensus(hmm):
    out, lines, i = [], open(hmm).read().splitlines(), 0
    while not lines[i].startswith("HMM "):
        i += 1
    i += 3
    if lines[i].split()[0] == "COMPO":
        i += 1
    i += 2  # node 0 insert emissions and transitions
    k = 1
    while lines[i].strip() != "//":
        fields = lines[i].split()
        assert int(fields[0]) == k
        values = [float("inf") if v == "*" else float(v) for v in fields[1:21]]
        out.append(AA[values.index(min(values))])
        i += 3
        k += 1
    return "".join(out)


def sequences(cons):
    m = len(cons)
    copy = lambda rate=0.15, indel=0.03: mutate(cons, rate, indel)
    seqs = [cons, copy(), copy(0.4, 0.08), copy(0.6, 0.1), noise(rng.randint(1, 30)) + copy() + noise(rng.randint(1, 30))]
    for _ in range(4):
        i = rng.randrange(m)
        j = rng.randint(i + 1, m)
        seqs.append(noise(rng.choice([0, 0, 7])) + mutate(cons[i:j], 0.2, 0.04) + noise(rng.choice([0, 0, 7])))
    cut = rng.randrange(1, m) if m > 1 else 1
    seqs += [copy()[:cut] + noise(rng.randint(5, 60)) + copy()[cut:], copy(0.1, 0.15),
             cons[cut:] + noise(3) + cons[:cut],
             copy() + copy(), copy() + noise(20) + copy(0.3) + noise(5) + copy(),
             copy(0.02, 0.0) + noise(2) + copy(0.02, 0.0) + copy(0.02, 0.0),
             copy(0.02, 0) * rng.randint(2, 5), noise(5) + mutate(cons, 0.1, 0.02) + cons[: m // 2] + noise(4) + cons,
             noise(rng.randint(1, 3 * m + 20)), "".join(rng.sample(cons, m)), rng.choice(AA) * rng.randint(1, 40),
             noise(rng.randint(200, 900)) + copy() + noise(rng.randint(200, 900)),
             "".join(rng.choice("BJZXOU") if rng.random() < 0.1 else c for c in copy()),
             copy()[: m // 2] + "*" + copy()[m // 2:], copy() + "*", "*" + copy() + "**" + copy(),
             copy().lower(), rng.choice(AA), cons[: max(1, m // 3)]]
    return [s for s in seqs if s.strip("*")]  # hmmalign aborts (p7_Forward underflow) on a sequence no path emits


def hmmalign(hmm, seqs, index):
    fasta = os.path.join(tmp, "q%d.fa" % index)
    open(fasta, "w").write("".join(">q%d\n%s\n" % (i, s) for i, s in enumerate(seqs)))
    text = subprocess.run(["hmmalign", "--outformat", "Pfam", hmm, fasta], check=True, capture_output=True, text=True).stdout
    rows, pp, rf = {}, {}, None
    for line in text.splitlines():
        f = line.split()
        if not f or f[0] == "//":
            continue
        if line.startswith("#=GC RF"):
            rf = f[2]
        elif line.startswith("#=GR") and f[2] == "PP":
            pp[f[1]] = f[3]
        elif not line.startswith("#"):
            rows[f[0]] = f[1]
    return [(rows["q%d" % i], pp["q%d" % i], rf) for i in range(len(seqs))]


def compare(expected, got, sequence):
    """hmmalign row -> (match columns, region from first to last match residue, its PP) and the same from AlignSequence."""
    row, pp, rf = expected
    residues = [(c, p, mask != ".") for c, p, mask in zip(row, pp, rf) if c not in ".-"]
    assert "".join(c for c, _, _ in residues).upper() == sequence.upper(), "hmmalign row is not the sequence"
    matched = [i for i, (_, _, match) in enumerate(residues) if match]
    columns = "".join(c for c, mask in zip(row, rf) if mask != ".")
    if got is None:
        return not matched
    start, end, hmm_from, hmm_to, path, target, post, ours = got
    region = residues[matched[0]:matched[-1] + 1]
    occupied = [k + 1 for k, c in enumerate(columns) if c != "-"]
    return (ours == columns
            and (start, end) == (matched[0] + 1, matched[-1] + 1)
            and (hmm_from, hmm_to) == (occupied[0], occupied[-1])
            and target.replace("-", "") == "".join(c for c, _, _ in region)
            and post.replace(".", "") == "".join(p for _, p, _ in region)
            and [s for s in path if s != "D"] == ["M" if match else "I" for _, _, match in region]
            and len(path) == len(target) == len(post)
            and all((s == "D") == (t == "-") == (q == ".") for s, t, q in zip(path, target, post)))


profiles = sorted(glob.glob(os.path.join(repo, "src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/Resources/*.hmm"))
                  + glob.glob(os.path.join(repo, "src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Resources/*.hmm")))
profiles += [random_profile(i) for i in range(count)]
cases, expected = [], []
for n, hmm in enumerate(profiles):
    seqs = sequences(consensus(hmm))
    cases.append({"hmm": hmm, "seqs": seqs})
    expected.append(hmmalign(hmm, seqs, n))
with open(os.path.join(tmp, "cases.jsonl"), "w") as f:
    f.write("".join(json.dumps(c) + "\n" for c in cases))
subprocess.run(["dotnet", "run", "--no-cache", "-c", "Release", os.path.join(repo, "tools/review/oracles/B14/hmmalign_driver.cs"), "--",
                os.path.join(tmp, "cases.jsonl"), os.path.join(tmp, "results.jsonl")], check=True, cwd=tmp)
total = bad = 0
with open(os.path.join(tmp, "results.jsonl")) as f:
    for n, line in enumerate(f):
        for i, got in enumerate(json.loads(line)):
            total += 1
            if not compare(expected[n][i], got, cases[n]["seqs"][i]):
                bad += 1
                if bad <= 8:
                    print("MISMATCH", cases[n]["hmm"], i, cases[n]["seqs"][i], expected[n][i], got)
print("profiles", len(profiles), "pairs", total, "mismatches", bad)
sys.exit(1 if bad else 0)
