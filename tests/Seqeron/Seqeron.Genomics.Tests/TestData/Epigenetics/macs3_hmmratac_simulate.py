# Oracle generator for `macs3 hmmratac` (MACS3 3.1.0, hmmlearn 0.3.3, scikit-learn 1.10, numpy) on simulated ATAC-seq fragments.
# Usage: python3 macs3_hmmratac_simulate.py OUT.tsv.gz   (needs macs3 on PATH; runs `macs3 hmmratac` and stores every file it writes)
# Output rows (tab separated, '|' joins lines of a payload, '#' lines are comments):
#   DATA   name  payload                       the input file (BEDPE: chrom,left,right ; FRAG: chrom,left,right,barcode,count)
#   CASE   id  data  args  [-e blacklist payload]   one macs3 command (the test maps every option onto HmmRatacOptions)
#   FILE   id  suffix  payload                  one output file of case id (NAME_<suffix>), as written by macs3
import gzip, json, os, random, shutil, subprocess, sys, tempfile
import numpy as np

def simulate(seed, chroms, n_open, n_bg_frag):
    rng = np.random.default_rng(seed)
    frags = []
    for name, L in chroms:
        centers = np.sort(rng.integers(3000, L - 3000, n_open))
        for c in centers:
            for _ in range(rng.integers(40, 90)):
                ln = int(np.clip(rng.normal(50, 20), 20, 120)); mid = int(rng.normal(c, 120)); frags.append((name, mid - ln // 2, mid - ln // 2 + ln))
            for _ in range(rng.integers(20, 40)):
                ln = int(np.clip(rng.normal(190, 25), 120, 320)); mid = int(rng.normal(c, 200)); frags.append((name, mid - ln // 2, mid - ln // 2 + ln))
            for off in (-350, 350):
                for _ in range(rng.integers(15, 30)):
                    ln = int(np.clip(rng.normal(190, 25), 120, 320)); mid = int(rng.normal(c + off, 60)); frags.append((name, mid - ln // 2, mid - ln // 2 + ln))
            for _ in range(rng.integers(5, 12)):
                ln = int(np.clip(rng.normal(390, 30), 300, 520)); mid = int(rng.normal(c, 300)); frags.append((name, mid - ln // 2, mid - ln // 2 + ln))
            for _ in range(rng.integers(2, 6)):
                ln = int(np.clip(rng.normal(590, 40), 480, 760)); mid = int(rng.normal(c, 300)); frags.append((name, mid - ln // 2, mid - ln // 2 + ln))
        for _ in range(n_bg_frag * L // 100000):
            ln = int(np.clip(rng.choice([50, 190, 390, 600]) + rng.normal(0, 25), 20, 800)); mid = int(rng.integers(ln, L - ln))
            frags.append((name, mid - ln // 2, mid - ln // 2 + ln))
    out = [(c, max(l, 0), r) for c, l, r in frags if r > l]
    rng.shuffle(out)
    return out

def main(dest):
    py = random.Random(20261225)
    base = simulate(2, [("chr10", 40000), ("chr2", 30000)], 7, 500)
    base += py.sample(base, 120)                       # duplicated fragments (--remove-dup)
    py.shuffle(base)
    barcodes = [f"BC{i:02d}" for i in range(12)]
    frag = [(c, l, r, py.choice(barcodes), py.choice([1, 1, 1, 2, 3, 5])) for c, l, r in base]
    for j, n in enumerate([5, 25, 15]):                # chromosomes whose 10 % sample size is a tie (round half to even)
        for k in range(n):
            l = 1000 + k * 400; frag.append((f"tiny{j}", l, l + py.randint(120, 900), "BC01", 1))
    bed = [f"{c}\t{l}\t{r}" for c, l, r in base]
    frg = [f"{c}\t{l}\t{r}\t{b}\t{n}" for c, l, r, b, n in frag]
    blacklist = ["chr10\t10000\t14000", "chr10\t30000\t30500", "chr2\t20000\t21000"]
    work = tempfile.mkdtemp()
    def write(name, lines):
        p = os.path.join(work, name); open(p, "w").write("\n".join(lines) + "\n"); return p
    data = {"A": ("BEDPE", write("a.bedpe", bed)), "F": ("FRAG", write("f.frag", frg))}
    bl = write("bl.bed", blacklist)
    rows = [["DATA", "A", "|".join(bed)], ["DATA", "F", "|".join(frg)], ["DATA", "BL", "|".join(blacklist)]]
    cases = [
        ("a1", "A", "-l 3 -u 30"), ("a2", "A", "-l 3 -u 30 --no-fragem"), ("a3", "A", "-l 3 -u 30 --pileup-short"),
        ("a4", "A", "-l 3 -u 30 --remove-dup"), ("a5", "A", "-l 3 -u 30 -e BL"), ("a6", "A", "-l 3 -u 30 --binsize 20 --minlen 150"),
        ("a7", "A", "-l 3 -u 30 --decoding-steps 3"), ("a8", "A", "-l 3 -u 30 --hmm-type poisson"), ("a9", "A", "-l 3 -u 30 --randomSeed 7"),
        ("a10", "A", "-l 3 -u 30 -t TRAINING"), ("a11", "A", "-l 3 -u 30 --model MODEL"),
        ("a12", "A", "--cutoff-analysis-only --cutoff-analysis-max 20 --cutoff-analysis-steps 50"),
        ("f1", "F", "-l 3 -u 30"), ("f2", "F", "-l 3 -u 30 --barcodes BARCODES --max-count 2 -e BL"),
        ("f3", "F", "-l 3 -u 30 --pileup-short --no-fragem"), ("f4", "F", "--cutoff-analysis-only"),
    ]
    first = {}
    for cid, dname, args in cases:
        fmt, path = data[dname]
        out = os.path.join(work, "out_" + cid); os.makedirs(out)
        a = args.replace(" BL", " " + bl)
        if "TRAINING" in a:
            tr = first["a1"] + "/a1_training_regions.bed"; sub = write("tr.bed", open(tr).read().splitlines()[:14])
            a = a.replace("TRAINING", sub); rows.append(["CASE", cid, dname, args.replace("TRAINING", "|".join(open(sub).read().splitlines()))])
        elif "MODEL" in a:
            a = a.replace("MODEL", first["a1"] + "/a1_model.json"); rows.append(["CASE", cid, dname, args.replace("MODEL", json.dumps(json.load(open(first["a1"] + "/a1_model.json")), separators=(",", ":")))])
        elif "BARCODES" in a:
            bc = write("bc.txt", barcodes[:9]); a = a.replace("BARCODES", bc); rows.append(["CASE", cid, dname, args.replace("BARCODES", ",".join(barcodes[:9]))])
        else:
            rows.append(["CASE", cid, dname, args])
        extra = [] if "cutoff-analysis-only" in a else ["--save-digested", "--save-states", "--save-likelihoods", "--save-training-data"]
        subprocess.run(["macs3", "hmmratac", "-i", path, "-f", fmt, "-n", cid, "--outdir", out] + a.split() + extra, check=True, capture_output=True)
        first[cid] = out
        for fn in sorted(os.listdir(out)):
            if fn.endswith(("_training_data.txt", "_training_lengths.txt")): continue
            if "_digested_" in fn and cid not in ("a1", "a3", "f1"): continue      # the digested signals of three cases keep the file small
            rows.append(["FILE", cid, fn[len(cid) + 1:], "|".join(open(os.path.join(out, fn)).read().splitlines())])
    with gzip.open(dest, "wt", compresslevel=9) as f:
        f.write("# macs3 hmmratac oracle (generator macs3_hmmratac_simulate.py)\n")
        for r in rows: f.write("\t".join(r) + "\n")
    shutil.rmtree(work)

if __name__ == "__main__":
    main(sys.argv[1])
