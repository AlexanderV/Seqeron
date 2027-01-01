#!/usr/bin/env python3
"""Real-binary oracle (B10 P35) for the abyss-pe goals scaftigs and seal-scaffolds of ABySS 2.3.7:
rows of kind "agp" run /usr/lib/abyss/abyss-fatoagp on random scaffolds; rows of kind "pe" run the whole `abyss-pe ... scaffolds scaffolds-graph scaftigs
seal-scaffolds` on a library of abyss_pe_real_oracle.py with random SEALER_OPTIONS / FATOAGP_OPTIONS and record the files of the two goals.

usage: python3 -I abyss_goals_real_oracle.py OUT.jsonl[.gz] [--agp N] [--pe N] [--seed S]     (apt package abyss 2.3.7)
"""
import argparse, gzip, importlib.util, json, os, random, shutil, subprocess, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("pe", os.path.join(HERE, "abyss_pe_real_oracle.py"))
pe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pe)


def agp_case(rng):
    records = []
    for i in range(rng.randint(1, 5)):
        parts = []
        for _ in range(rng.randint(1, 8)):
            if rng.random() < .55:
                n = rng.choice([rng.randint(1, 60), rng.randint(40, 300), rng.choice([49, 50, 51, 199, 200, 201])])
                parts.append("".join(rng.choice("ACGT" if rng.random() < .9 else "acgtRYKMn") for _ in range(n)))
            else:
                parts.append(rng.choice("Nn") * rng.randint(1, 60))
        comment = rng.choice(["", " 300 10", " 12 3 1+,2-"])
        records.append(">%d%s\n%s\n" % (i, comment, "".join(parts)))
    if rng.random() < .1:
        records.append(">empty\n\n")
    fasta = "".join(records)
    o = {}
    if rng.random() < .6:
        o["s"] = rng.choice([0, 1, 50, 100, 200, 500])
    if rng.random() < .6:
        o["S"] = rng.choice([0, 1, 10, 50, 60, 200])
    return fasta, o


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--agp", type=int, default=200)
    ap.add_argument("--pe", type=int, default=24)
    ap.add_argument("--seed", type=int, default=3)
    a = ap.parse_args()
    opener = gzip.open if a.out.endswith(".gz") else open
    with opener(a.out, "wt") as out:
        def emit(row):
            out.write(json.dumps(row, separators=(",", ":")) + "\n")
        example = ">0 300 10\n" + "ACGT" * 60 + "N" * 12 + "ACGTACGTAC" + "nnnnn" + "GGCC" * 20 + "\n"
        work = tempfile.mkdtemp(prefix="goals")
        try:
            for c in range(a.agp):
                fasta, o = (example, {}) if c == 0 else agp_case(random.Random(a.seed * 1009 + c))
                open(os.path.join(work, "s.fa"), "w").write(fasta)
                cmd = ["/usr/lib/abyss/abyss-fatoagp"] + ["-%s%d" % kv for kv in o.items()] + ["-f", "c.fa", "s.fa"]
                p = subprocess.run(cmd, cwd=work, capture_output=True, text=True, check=True)
                emit({"kind": "agp", "fasta": fasta, "o": o, "agp": p.stdout, "contigs": open(os.path.join(work, "c.fa")).read()})
        finally:
            shutil.rmtree(work)
        done, ci = 0, 0
        while done < a.pe:
            ci += 1
            rng = random.Random(a.seed * 7919 + ci)
            params, r1, r2, _ = pe.library(ci, a.seed * 100000)
            if params["k"] > 40:
                continue
            ks = rng.choice([None, None, [21], [31, 21], [41, 31, 25, 19]])
            sealer = {"b": rng.choice(["200k", "1M", "50k"])}
            if rng.random() < .4:
                sealer["P"] = rng.choice([1, 5, 20])
            if rng.random() < .3:
                sealer["L"] = rng.choice([50, 150])
            if rng.random() < .3:
                sealer["G"] = rng.choice([100, 2000])
            agp = {"s": rng.choice([100, 200]), "S": rng.choice([50, 10, 120])} if rng.random() < .5 else {}
            work = tempfile.mkdtemp(prefix="goals")
            try:
                for name, reads, mate in (("p1.fa", r1, 1), ("p2.fa", r2, 2)):
                    open(os.path.join(work, name), "w").write("".join(">q%d/%d\n%s\n" % (i, mate, s) for i, s in enumerate(reads)))
                cmd = ["abyss-pe", "-C", work, "name=x", "j=1"] + ["%s=%s" % kv for kv in params.items()]
                cmd += ["lib=pe1", "pe1=p1.fa p2.fa", "SEALER_OPTIONS=" + " ".join("-%s%s" % kv for kv in sealer.items())]
                if ks:
                    cmd.append("sealer_ks=" + " ".join("-k%d" % k for k in ks))
                if agp:
                    cmd.append("FATOAGP_OPTIONS=" + " ".join("-%s%d" % kv for kv in agp.items()))
                cmd += ["scaffolds", "scaffolds-graph", "scaftigs", "seal-scaffolds"]
                p = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
                if p.returncode != 0:
                    continue
                files = {f: open(os.path.join(work, f)).read() for f in
                         ("x-scaffolds.fa", "x-scaftigs.fa", "x-scaftigs.agp", "x-scaffolds-sealed.fa", "x-8_merged.fa", "x-8_log.txt",
                          "x-8_flanks_1.fa", "x-8_flanks_2.fa")}
                emit({"kind": "pe", "params": params, "r1": r1, "r2": r2, "ks": ks, "sealer": sealer, "agp": agp, "files": files})
                done += 1
            finally:
                shutil.rmtree(work)


if __name__ == "__main__":
    main()
