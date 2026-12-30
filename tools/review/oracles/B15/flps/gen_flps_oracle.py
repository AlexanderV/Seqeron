#!/usr/bin/env python3
"""Oracle for DisorderPredictor.DetectCompositionalBias / FormatCompositionalBias (audit R6-A2, F204).

usage: gen_flps_oracle.py <workdir> <outdir>

Downloads the fLPS package (BSD-3, https://github.com/pmharrison/flps, tarball from codeload.github.com), builds the UNMODIFIED
`src/fLPS.c` with `gcc -O2 -o fLPS fLPS.c -lm` (no -march=native: no FMA contraction), picks 30 real sequences from the package's own
examples/input/YEAST.fasta and generates 100 random sequences (seeded), then runs the binary ONCE PER SEQUENCE (a fresh process: the program
keeps a stale, uncleared residue buffer between sequences that its long format reads one residue past the sequence end) for every
configuration below and concatenates the outputs.

A sequence is kept only if no configuration makes the program index its threshold table beyond row 1001 (undefined behaviour in
fLPS.c l. 775/795: `table[i-1][rt]` with i > 1001; detected with an instrumented COPY of fLPS.c that prints a marker; the oracle binary is
the unmodified source).

Writes outdir/flps_oracle_input.fasta and outdir/flps_oracle.txt.gz (sections "@@CONFIG<TAB>name<TAB>args" followed by the program output).
"""
import gzip, os, random, subprocess, sys, tarfile, urllib.request

CONFIGS = [
    ("default_short", []),
    ("default_long", ["-o", "long"]),
    ("default_masked", ["-o", "masked"]),
    ("single_long", ["-s", "-o", "long"]),
    ("single_masked", ["-s", "-o", "masked"]),
    ("equal_long", ["-c", "equal", "-o", "long"]),
    ("m5M100_long", ["-m", "5", "-M", "100", "-o", "long"]),
    ("m30M200_masked", ["-m", "30", "-M", "200", "-o", "masked"]),
    ("t1e-8_short", ["-t", "1e-8"]),
    ("t1e-5_masked", ["-t", "1e-5", "-o", "masked"]),
    ("d_short", ["-d"]),
    ("d_long", ["-d", "-o", "long"]),
    ("d_masked", ["-d", "-o", "masked"]),
    ("user_long", ["-c", "COMPOSITION", "-o", "long"]),
    ("badwindows_short", ["-m", "3", "-M", "2000"]),
    ("badthreshold_short", ["-t", "0.5"]),
    ("minoverMax_long", ["-m", "600", "-M", "500", "-o", "long"]),
]

AA = "ACDEFGHIKLMNPQRSTVWY"
DOMAIN = [0.0784, 0.0160, 0.0556, 0.0650, 0.0391, 0.0663, 0.0218, 0.0493, 0.0618, 0.0920, 0.0218, 0.0431, 0.0467, 0.0433, 0.0479, 0.0721, 0.0620, 0.0649, 0.0149, 0.0377]


def random_sequences(n, seed=20261230):
    rng = random.Random(seed)
    out = []
    for i in range(n):
        length = rng.choice([30, 60, 90, 150, 250, 400, 600, 900, 1300])
        s = rng.choices(AA, DOMAIN, k=length)
        for _ in range(rng.choice([0, 1, 1, 2, 3, 4])):
            seg = rng.randint(12, max(14, min(200, length // 2)))
            at = rng.randint(0, length - seg)
            residues = rng.sample(AA, rng.choice([1, 1, 2, 3]))
            purity = rng.choice([0.6, 0.75, 0.9, 1.0])
            for j in range(at, at + seg):
                if rng.random() < purity:
                    s[j] = rng.choice(residues)
        if i % 17 == 3:
            s = rng.choices(AA[:4], k=length)            # whole-sequence bias
        seq = "".join(s)
        if i % 11 == 5:                                  # dropped characters, lower case, X
            seq = seq[:20].lower() + "BZ*-" + seq[20:40] + "XX" + seq[40:]
        out.append((f"rnd{i:03d} random sequence {i}", seq))
    return out


def main():
    work, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(work, exist_ok=True); os.makedirs(outdir, exist_ok=True)
    tgz = os.path.join(work, "flps.tgz")
    if not os.path.exists(tgz):
        req = urllib.request.Request("https://codeload.github.com/pmharrison/flps/tar.gz/refs/heads/master", headers={"User-Agent": "Seqeron-review/1.0"})
        open(tgz, "wb").write(urllib.request.urlopen(req).read())
    tarfile.open(tgz).extractall(work, filter="data")
    top = os.path.join(work, "flps-master")
    for t in ("fLPS.tar.gz", "examples.tar.gz"):
        tarfile.open(os.path.join(top, t)).extractall(top, filter="data")
    src = os.path.join(top, "fLPS", "src")
    exe, exe_i = os.path.join(work, "fLPS"), os.path.join(work, "fLPS_instr")
    subprocess.run(["gcc", "-O2", "-o", exe, os.path.join(src, "fLPS.c"), "-lm"], check=True, stderr=subprocess.DEVNULL)
    text = open(os.path.join(src, "fLPS.c")).read()
    key = "   if(current_count >= table[i-1][rt])  \n"
    assert key in text
    open(os.path.join(src, "fLPS_instr.c"), "w").write(text.replace(key, '   if(i-1>=MAXIMUMWINDOW) { fprintf(stderr,"OOBROW\\n"); }\n' + key))
    subprocess.run(["gcc", "-O2", "-o", exe_i, os.path.join(src, "fLPS_instr.c"), "-lm"], check=True, stderr=subprocess.DEVNULL)

    comp = os.path.join(top, "examples", "input", "YEAST.composition")
    args_of = lambda a: [comp if x == "COMPOSITION" else x for x in a]

    recs, cur = [], None
    for line in open(os.path.join(top, "examples", "input", "YEAST.fasta")):
        if line.startswith(">"): cur = [line.strip(), []]; recs.append(cur)
        else: cur[1].append(line.strip())
    real = [(h, "".join(s)) for h, s in recs]

    def clean(h, s):
        fa = os.path.join(work, "one.fa"); open(fa, "w").write(f"{h}\n{s}\n")
        for _, a in CONFIGS:
            if b"OOBROW" in subprocess.run([exe_i] + args_of(a) + [fa], capture_output=True).stderr: return False
        return True

    # 30 real: 150-1500 residues, spread over the file, at least one multiple-residue LPS under the default configuration
    chosen = []
    for h, s in real[::97]:
        if 150 <= len(s) <= 1500 and clean(h, s) and len(chosen) < 30:
            fa = os.path.join(work, "one.fa"); open(fa, "w").write(f"{h}\n{s}\n")
            if b"\tMULTIPLE\t" in subprocess.run([exe, fa], capture_output=True).stdout: chosen.append((h, s))
    for h, s in real[3::53]:
        if len(chosen) >= 30: break
        if 150 <= len(s) <= 1500 and (h, s) not in chosen and clean(h, s): chosen.append((h, s))
    rnd = [(">" + h, s) for h, s in random_sequences(130) if clean(">" + h, s)][:100]
    seqs = chosen + rnd
    assert len(chosen) == 30 and len(rnd) == 100, (len(chosen), len(rnd))
    with open(os.path.join(outdir, "flps_oracle_input.fasta"), "w") as f:
        for h, s in seqs:
            f.write(h + "\n")
            for i in range(0, len(s), 60): f.write(s[i:i + 60] + "\n")

    out = [f"@@COMPOSITION\n{open(comp).read()}"]
    for name, a in CONFIGS:
        body = []
        for k, (h, s) in enumerate(seqs):
            fa = os.path.join(work, "one.fa"); open(fa, "w").write(h + "\n" + s + "\n")
            o = subprocess.run([exe] + args_of(a) + [fa], capture_output=True, check=True).stdout.decode("latin1")
            if "-d" in a and k > 0:                      # one header block per file, as in a single database run
                o = "".join(l for l in o.splitlines(True) if not (l.startswith("##") and k > 0))
            body.append(o)
        out.append(f"@@CONFIG\t{name}\t{' '.join(a)}\n" + "".join(body))
    # published example outputs of the package (examples/output, produced on macOS: an unstable qsort orders equal P-values differently, so
    # only the real sequences whose published rows equal the glibc build's rows as a set are kept as a second, independent oracle)
    def blocks(path, masked):
        d, name = {}, None
        for line in open(path, encoding="latin1"):
            line = line.rstrip("\n")
            if masked:
                if line.startswith(">"): name = line[1:].split("\t")[0]; d[name] = [line]
                elif name: d[name].append(line)
            else:
                d.setdefault(line.split("\t")[0], []).append(line)
        return d

    def norm(lines, masked):
        if masked: return [sorted(lines[0].split(" "))] + lines[1:]
        return sorted("\t".join(l.split("\t")[:2] + l.split("\t")[3:]) for l in lines)

    published = []
    for pname, a, fname, masked in (("M25_short", ["-M", "25"], "YEAST.fLPS.M25.oshort.out", False),
                                    ("M25_long", ["-M", "25", "-o", "long"], "YEAST.fLPS.M25.olong.out", False),
                                    ("M25_t1e-05_masked", ["-M", "25", "-t1e-05", "-o", "masked"], "YEAST.fLPS.M25.t1e-05.omasked.out", True)):
        pub = blocks(os.path.join(top, "examples", "output", fname), masked)
        body, kept = [], 0
        for h, s in chosen:
            nm = h[1:].split()[0]
            fa = os.path.join(work, "one.fa"); open(fa, "w").write(h + "\n" + s + "\n")
            mine = subprocess.run([exe] + a + [fa], capture_output=True, check=True).stdout.decode("latin1").splitlines()
            ref = pub.get(nm, [])
            if masked: ref_n, mine_n = norm(ref, True) if ref else [], norm(mine, True) if mine else []
            else: ref_n, mine_n = norm(ref, False), norm(mine, False)
            if ref_n == mine_n:
                body.append("\n".join(ref) + ("\n" if ref else "")); kept += 1
        published.append(f"@@PUBLISHED\t{pname}\t{' '.join(a)}\t{kept}\n" + "".join(body))
    out.extend(published)

    with gzip.open(os.path.join(outdir, "flps_oracle.txt.gz"), "wb", compresslevel=9) as g:
        g.write("".join(out).encode("latin1"))


main()
