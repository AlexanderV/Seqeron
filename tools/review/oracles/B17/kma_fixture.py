"""Builds the fixture of MetagenomicsAnalyzer_ReadResistance_Tests and prints ResFinder 4.7.3's (read input, KMA
1.4.14) and `kma`'s answers for it.

    python3 -I kma_fixture.py resfinder_python resfinder_db work_dir

The PointFinder database and contigs are those of pointfinder_fixture.py. The acquired-gene database (two classes) is
random. Reads are tiled deterministically from each contig (the test tiles them the same way).
"""
import importlib.util
import json
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location("pf", Path(__file__).resolve().parent / "pointfinder_fixture.py")
pf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pf)


def tile(sources, paired):
    """Single-end: 100 bp every 9 bp, every second read reverse complemented. Paired: the two 80 bp ends of 220 bp
    fragments every 11 bp. All qualities 'I'."""
    reads, mates = [], []
    for source in sources:
        if paired:
            for start in range(0, len(source) - 220 + 1, 11):
                fragment = source[start:start + 220]
                reads.append(fragment[:80])
                mates.append(pf.rc(fragment)[:80])
        else:
            for i, start in enumerate(range(0, len(source) - 100 + 1, 9)):
                read = source[start:start + 100]
                reads.append(pf.rc(read) if i % 2 else read)
    return reads, mates


def acquired():
    rng = random.Random(20261225)
    qnr = "ATG" + "".join(rng.choice("ACGT") for _ in range(294)) + "TAA"
    qnr2 = list(qnr)
    for at in (20, 70, 150, 200, 260):
        qnr2[at] = "ACGT"[("ACGT".index(qnr2[at]) + 1) % 4]
    erm = "ATG" + "".join(rng.choice("ACGT") for _ in range(234)) + "TAG"
    db = {"quinolone": [("qnrX_1_FIX010", qnr), ("qnrX_2_FIX011", "".join(qnr2))],
          "macrolide": [("ermY_1_FIX020", erm)]}
    mutated = qnr[:40] + ("A" if qnr[40] != "A" else "C") + qnr[41:]
    flanks = ["".join(rng.choice("ACGT") for _ in range(150)) for _ in range(4)]
    contigs = [flanks[0] + mutated + flanks[1], flanks[2] + erm[:190] + flanks[3]]
    return db, contigs


def main():
    python, res_db, work = sys.argv[1], Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve()
    point = pf.write_db(work)
    kma = shutil.which("kma")
    records = sorted((point / "fixture").glob("*.fsa"))
    subprocess.run([kma, "index", "-i", *map(str, records), "-o", str(point / "fixture" / "fixture")], check=True,
                   capture_output=True)
    db, acquired_contigs = acquired()
    acq = work / "acq"
    acq.mkdir(parents=True, exist_ok=True)
    for name in ("antibiotic_classes.txt", "phenotype_panels.txt", "notes.txt"):
        shutil.copy(res_db / name, acq / name)
    header = (res_db / "phenotypes.txt").read_text().splitlines()[0]
    (acq / "phenotypes.txt").write_text(header + "\n" + "".join(
        "\t".join([g, "Quinolone", "Ciprofloxacin", "1", "Target protection"] + [""] * (len(header.split("\t")) - 5)) + "\n"
        for genes in db.values() for g, _ in genes))
    (acq / "config").write_text("quinolone\tFluoroquinolone\tQuinolone\nmacrolide\tMacrolide\tMacrolide\n")
    for name, genes in db.items():
        (acq / f"{name}.fsa").write_text("".join(f">{g}\n{s}\n" for g, s in genes))
        subprocess.run([kma, "index", "-i", str(acq / f"{name}.fsa"), "-o", str(acq / name)], check=True, capture_output=True)

    contigs = pf.scenarios()
    out = {}
    for name, paired, unknown in (("substitutions", False, False), ("substitutions", False, True), ("required_present", True, False),
                                  ("frameshift", False, True), ("inframe_deletion", False, False), ("rna", False, True),
                                  ("promoter", True, True)):
        label = f"{name}/{'pe' if paired else 'se'}/{'unknown' if unknown else 'default'}"
        w = work / "runs" / label.replace("/", "_")
        w.mkdir(parents=True, exist_ok=True)
        reads, mates = tile([s for _, s in contigs[name]] + acquired_contigs, paired)
        inputs = []
        for file, rs in (("r1.fq", reads), ("r2.fq", mates)):
            if rs:
                (w / file).write_text("".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(rs)))
                inputs.append(str(w / file))
        cmd = [python, "-I", "-W", "ignore", "-m", "resfinder", "-ifq", *inputs, "-o", str(w / "out"), "-c", "-acq", "-s",
               "fixture", "-db_point", str(point), "-db_res", str(acq), "-db_res_kma", str(acq), "-k", kma,
               "-j", str(w / "out.json"), "-t", "0.75", "-l", "0.6", "-t_p", "0.8"] + (["-u"] if unknown else [])
        r = subprocess.run(cmd, capture_output=True, text=True, cwd=w, env={**os.environ, "PYTHONWARNINGS": "ignore"})
        if r.returncode:
            raise SystemExit(r.stderr[-2000:])
        j = json.loads((w / "out.json").read_text())

        def region(g):
            return [g["ref_id"], g["identity"], g["coverage"], g["depth"], g["ref_start_pos"], g["ref_end_pos"],
                    g["alignment_length"]]

        regions = list(j.get("seq_regions", {}).values())
        out[label] = {
            "reads": len(reads),
            "acquired": [region(g) for g in regions if g["ref_database"][0].startswith("ResFinder")],
            "regions": [region(g) for g in regions if g["ref_database"][0].startswith("PointFinder")],
            "variants": sorted(f'{v["ref_id"]} {v["seq_var"]} {v["ref_start_pos"]}-{v["ref_end_pos"]}' for v in j.get("seq_variations", {}).values()),
            "resistant": sorted(p["key"] for p in j.get("phenotypes", {}).values() if p.get("seq_variations") and p.get("amr_resistant")),
            "results": (w / "out" / "PointFinder_results.txt").read_text(),
            "table": (w / "out" / "PointFinder_table.txt").read_text(),
        }

    # One `kma` run as ResFinder calls it, for the KmaMapReads test.
    w = work / "runs" / "kma"
    w.mkdir(parents=True, exist_ok=True)
    reads, _ = tile(acquired_contigs, False)
    (w / "r.fq").write_text("".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(reads)))
    subprocess.run([kma, "-t_db", str(acq / "quinolone"), "-i", str(w / "r.fq"), "-o", str(w / "k"), "-e", "1.0", "-apm", "p",
                    "-cge", "-1t1", "-t", "1"], check=True, capture_output=True)
    print(json.dumps({"db": db, "acquiredContigs": acquired_contigs, "contigs": {k: v for k, v in contigs.items()},
                      "kmaRes": (w / "k.res").read_text(), "expected": out}, indent=1))


if __name__ == "__main__":
    main()
