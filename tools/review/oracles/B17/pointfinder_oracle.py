"""Oracle for MetagenomicsAnalyzer.FindPointMutations (PointFinder, B17 WP19).

    python3 -I pointfinder_oracle.py resfinder_python pointfinder_db resfinder_db [work_dir] [seed] [cases] [-v] [--legacy]

resfinder_python: the interpreter of a virtualenv with ``resfinder==4.7.3`` (cgecore 2.0.1, cgelib 0.7.5, biopython),
run unmodified as ``python -I -m resfinder -ifa contigs.fa -c -s <species> -db_point <pointfinder_db> -db_res
<resfinder_db> -b blastn -u`` (BLAST+ 2.12.0 on PATH). pointfinder_db / resfinder_db: checkouts of
bitbucket.org/genomicepidemiology/{pointfinder_db,resfinder_db}. Needs dotnet. Generated cases: contigs carrying
mutated copies of reference genes of the database (listed and random substitutions, in-frame and frameshifting indels,
premature stops, truncated and split genes, reverse strand, promoter / RNA genes).
With --legacy the table is the old resistens-overview.txt (phenotypes.txt left out of a copy of the database).
Cases with -g only compare the two text files: ResFinder 4.7.3 stops with KeyError 'excluded' after writing them.
"""
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

CODONS = {}
for i, a in enumerate("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"):
    CODONS.setdefault(a, []).append("TCAG"[i // 16] + "TCAG"[(i // 4) % 4] + "TCAG"[i % 4])
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
SPECIES = {
    "escherichia_coli": "Escherichia coli", "salmonella": "Salmonella", "neisseria_gonorrhoeae": "Neisseria gonorrhoeae",
    "mycobacterium_tuberculosis": "Mycobacterium tuberculosis", "staphylococcus_aureus": "Staphylococcus aureus",
    "campylobacter": "Campylobacter", "klebsiella": "Klebsiella pneumoniae", "enterococcus_faecium": "Enterococcus faecium",
    "plasmodium_falciparum": "Plasmodium falciparum", "helicobacter_pylori": "Helicobacter pylori",
    "enterococcus_faecalis": "Enterococcus faecalis",
}


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    out, name = [], None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out.append([name, ""])
        elif line.strip():
            out[-1][1] += line.strip()
    return out


class Species:
    def __init__(self, root, name):
        d = Path(root) / name
        self.name = name
        self.genes = [g.strip() for g in (d / "genes.txt").read_text().splitlines() if g.strip()]
        self.rna = set(g.strip() for g in (d / "RNA_genes.txt").read_text().splitlines() if g.strip()) \
            if (d / "RNA_genes.txt").exists() else set()
        self.records = {g: read_fasta(d / f"{g}.fsa") for g in self.genes}
        self.known = {}      # gene -> [(codon_pos, [alt residues])]
        self.indels = {}     # gene -> [(kind "ins" / "del", is_nucleotide, pos, [alts])]
        self.required = {}   # (gene, pos) -> [[(ref, pos, [alts]), ...]] groups
        table = d / "phenotypes.txt"
        cur = table.exists()
        indel = False
        for line in (table if cur else d / "resistens-overview.txt").read_text().splitlines():
            if line.startswith("#"):
                indel = indel or "indel" in line.lower()
                continue
            if not line.strip():
                continue
            f = line.split("\t")
            try:
                gene = f[0].split("_")[0] if cur else f[0]
                pos = int(f[3] if cur else f[2])
                ref = f[5] if cur else f[4]
                alts = [a.strip() for a in (f[6] if cur else f[5]).split(",")]
                nucleotide = cur and f[1] == "NUC"
                required = f[12] if cur and len(f) > 12 else (f[10] if not cur and len(f) > 10 else "")
            except (IndexError, ValueError):
                continue
            if gene not in self.records:
                continue
            if indel:
                if ref in ("ins", "del"):
                    self.indels.setdefault(gene, []).append((ref, nucleotide, pos, alts))
                continue
            self.known.setdefault(gene, []).append((pos, alts))
            groups = []
            for group in filter(None, (g.strip() for g in required.split(";"))):
                muts = []
                for m in filter(None, (x.strip() for x in group.split(","))):
                    mm = re.match(r"^.+_(\D+)(\d+)(.+)$", m)
                    if mm:
                        muts.append((mm.group(1), int(mm.group(2)), mm.group(3).split(".")))
                groups.append(muts)
            if groups:
                self.required.setdefault((gene, pos), []).extend(groups)


def variant_ref(key):
    """seq_variations key 'gene;;1;;ACC;;12;;l' -> the variation's ref_id 'gene;;1;;ACC_12_l'."""
    parts = key.split(";;")
    if len(parts) == 6:      # a second hit (legacy tables: gene;;pos;;residue, no accession) of the reference: ResFinder appends a random 4-letter id to the key
        parts = parts[:5]
    return f"{';;'.join(parts[:-2])}_{parts[-2]}_{parts[-1]}"


def coding_offset(gene):
    m = re.search(r"promoter-size-(\d+)bp", gene)
    return int(m.group(1)) if m else 0


def mutate(sp, gene, seq, ops):
    """seq: reference (promoter + coding or RNA); returns a mutated copy."""
    seq = list(seq)
    off = coding_offset(gene)
    rna = gene in sp.rna or off == len(seq)
    for _ in range(ops):
        r = random.random()
        if sp.indels.get(gene) and r < 0.12:
            kind, nucleotide, pos, alts = random.choice(sp.indels[gene])
            alt = random.choice(alts)
            residues = alt if nucleotide else "".join(random.choice(CODONS.get(a, ["NNN"])) for a in alt)
            at = (off + pos) if nucleotide else off + pos * 3
            at = min(max(at, 0), len(seq))
            if kind == "ins":
                seq[at:at] = list(residues)
            else:
                del seq[at - len(residues) if nucleotide else at - 3: at]
        elif sp.known.get(gene) and r < 0.35:
            pos, alts = random.choice(sp.known[gene])
            for group in random.choice(sp.required.get((gene, pos), [[]]) or [[]]):
                rref, rpos, ralts = group
                at = off + (rpos - 1) * 3
                if ralts[0] in CODONS and 0 <= at and at + 3 <= len(seq):
                    seq[at:at + 3] = list(random.choice(CODONS[ralts[0]]))
            alt = random.choice(alts)
            if rna or pos < 0 or alt not in CODONS and len(alt) != 1:
                at = (off + pos - 1) if pos > 0 else (off + pos)
                if 0 <= at < len(seq) and len(alt) == 1 and alt.isalpha():
                    seq[at] = alt
            elif alt in CODONS:
                at = off + (pos - 1) * 3
                if 0 <= at and at + 3 <= len(seq):
                    seq[at:at + 3] = list(random.choice(CODONS[alt]))
        elif r < 0.55:
            at = random.randrange(len(seq))
            seq[at] = random.choice("ACGT".replace(seq[at], ""))
        elif r < 0.65 and not rna:
            codon = random.randrange(max((len(seq) - off) // 3, 1))
            at = off + codon * 3
            seq[at:at + 3] = list(random.choice(CODONS["*"]))
        elif r < 0.80:
            at = random.randrange(len(seq))
            n = random.choice([1, 2, 3, 3, 6, 9, 4])
            if random.random() < 0.5 and not rna:
                at = off + ((at - off) // 3) * 3 if at >= off else at
            del seq[at:at + n]
            if not seq:
                seq = list("ACGT")
        elif r < 0.95:
            at = random.randrange(len(seq))
            n = random.choice([1, 2, 3, 3, 6, 9, 4])
            if random.random() < 0.5 and not rna:
                at = off + ((at - off) // 3) * 3 if at >= off else at
            seq[at:at] = list("".join(random.choice("ACGT") for _ in range(n)))
        else:
            at = random.randrange(len(seq))
            seq[at] = "N"
    return "".join(seq)


def flank():
    return "".join(random.choice("ACGT") for _ in range(random.randint(0, 120)))


def case(roots):
    name = random.choice(list(SPECIES))
    sp = roots[name]
    contigs = []
    for k in range(random.randint(1, 3)):
        gene = random.choice(sp.genes)
        _, ref = random.choice(sp.records[gene])
        seq = mutate(sp, gene, ref, random.choice([0, 1, 1, 2, 3, 5]))
        kind = random.random()
        pieces = [seq]
        if kind < 0.15:
            a = random.randint(len(seq) // 3, 2 * len(seq) // 3)
            pieces = [seq[:a + random.randint(0, 30)], seq[a - random.randint(0, 30):]]
        elif kind < 0.30:
            a, b = sorted(random.sample(range(len(seq)), 2))
            pieces = [seq[a:b + 1] if b - a > 40 else seq]
        for p in pieces:
            c = flank() + p + flank()
            contigs.append([f"c{len(contigs)}", rc(c) if random.random() < 0.3 else c])
    genes = None
    if random.random() < 0.08:
        plain = [g for g in sp.genes if "promoter-size" not in g]
        genes = random.sample(plain, random.randint(1, min(3, len(plain))))
    return {"species": name, "contigs": contigs, "genes": genes, "unknown": random.random() < 0.5,
            "ignoreIndels": random.random() < 0.15, "ignoreStops": random.random() < 0.15,
            "identity": random.choice([0.8, 0.8, 0.9, 0.95]), "coverage": random.choice([0.6, 0.6, 0.8, 0.3])}


def run_resfinder(python, point_db, res_db, c, work):
    work.mkdir(parents=True, exist_ok=True)
    (work / "c.fa").write_text("".join(f">{i}\n{s}\n" for i, s in c["contigs"]))
    cmd = [python, "-I", "-W", "ignore", "-m", "resfinder", "-ifa", str(work / "c.fa"), "-o", str(work / "out"), "-c",
           "-s", SPECIES[c["species"]], "-db_point", str(point_db), "-db_res", str(res_db), "-b", "blastn",
           "-j", str(work / "out.json"), "-l_p", str(c["coverage"]), "-t_p", str(c["identity"])]
    if c.get("genes"):
        cmd += ["-g", *c["genes"]]
    for flag, key in (("-u", "unknown"), ("--ignore_indels", "ignoreIndels"), ("--ignore_stop_codons", "ignoreStops")):
        if c[key]:
            cmd.append(flag)
    r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, "PYTHONWARNINGS": "ignore"})
    out = work / "out"
    if c.get("genes"):
        # ResFinder 4.7.3 stops with KeyError 'excluded' after writing the two text files.
        if "KeyError: 'excluded'" not in r.stderr or not (out / "PointFinder_table.txt").exists():
            return {"ok": False, "err": (r.stderr or r.stdout)[-300:]}
        return {"ok": True, "textOnly": True, "variants": [], "regions": [], "resistant": [],
                "results": (out / "PointFinder_results.txt").read_text(), "table": (out / "PointFinder_table.txt").read_text()}
    if r.returncode != 0 or not (work / "out.json").exists():
        return {"ok": False, "err": (r.stderr or r.stdout)[-300:]}
    j = json.loads((work / "out.json").read_text())
    variants = [[v["ref_id"], v["seq_var"], v["ref_start_pos"], v["ref_end_pos"], v["ref_codon"], v["var_codon"],
                 v["nuc_change"], v.get("ref_aa"), v.get("var_aa")] for v in j["seq_variations"].values()]
    regions = [[g["ref_id"], g["query_id"], g["query_start_pos"], g["query_end_pos"], g["ref_start_pos"], g["ref_end_pos"]]
               for g in j["seq_regions"].values()]
    return {"ok": True, "variants": variants, "regions": regions,
            "resistant": sorted(f'{p["key"]}|{",".join(p["amr_classes"])}|{",".join(sorted({variant_ref(v) for v in p["seq_variations"]}))}'
                               for p in j["phenotypes"].values() if p.get("amr_resistant")),
            "results": (out / "PointFinder_results.txt").read_text(), "table": (out / "PointFinder_table.txt").read_text()}


def norm(r, text_only=False):
    if text_only:
        return {"ok": r["ok"], "results": r.get("results", ""), "table": r.get("table", "")}
    return {"ok": r["ok"], "variants": sorted(map(json.dumps, r.get("variants", []))),
            "regions": sorted(map(json.dumps, r.get("regions", []))), "resistant": r.get("resistant", []),
            "results": r.get("results", ""), "table": r.get("table", "")}


def main():
    flags = [a for a in sys.argv[1:] if a.startswith("-") and len(a) > 1 and not a[1:].isdigit()]
    args = [a for a in sys.argv[1:] if a not in flags]
    python, point_db, res_db = args[0], Path(args[1]).resolve(), Path(args[2]).resolve()
    work = Path(args[3]).resolve() if len(args) > 3 else Path(tempfile.mkdtemp())
    random.seed(int(args[4]) if len(args) > 4 else 1)
    n = int(args[5]) if len(args) > 5 else 100
    work.mkdir(parents=True, exist_ok=True)
    if "--legacy" in flags:
        # The legacy table layout: resistens-overview.txt without phenotypes.txt (ResFinder reads either).
        legacy = work / "legacy_db"
        shutil.rmtree(legacy, ignore_errors=True)
        shutil.copytree(point_db, legacy, ignore=shutil.ignore_patterns(".git", "*.fsa.n*", "phenotypes.txt"))
        point_db = legacy
    roots = {s: Species(point_db, s) for s in SPECIES}
    cases = [case(roots) for _ in range(n)]
    with ThreadPoolExecutor(4) as pool:
        expected = list(pool.map(lambda ic: run_resfinder(python, point_db, res_db, ic[1], work / f"case{ic[0]}"),
                                 enumerate(cases)))
    (work / "cases.json").write_text(json.dumps(cases))
    driver = work / "pointfinder_driver.cs"
    repo = Path(__file__).resolve().parents[4]
    driver.write_text(Path(__file__).with_name("pointfinder_driver.cs").read_text().replace("../../../../", f"{repo}/"))
    subprocess.run(["dotnet", "run", "-c", "Release", driver.name, "--", str(point_db), str(res_db), "cases.json",
                    "results.json"], cwd=work, check=True)
    got = json.loads((work / "results.json").read_text())

    bad = failed = variants = 0
    covered = {}
    for i, (want, mine) in enumerate(zip(expected, got)):
        if not want["ok"]:
            failed += 1
            if mine["ok"] and "-v" in flags:
                print("case", i, "resfinder fails, C# does not:", want["err"].strip().splitlines()[-1:])
            bad += mine["ok"]
            continue
        variants += len(want["variants"])
        text_only = bool(want.get("textOnly"))
        a, b = norm(want, text_only), norm(mine, text_only)
        if a != b:
            bad += 1
            if "-v" in flags and bad <= 6:
                print("case", i, cases[i]["species"], {k: (cases[i][k]) for k in ("unknown", "ignoreIndels", "ignoreStops", "identity", "coverage")})
                if not mine["ok"]:
                    print("  C# error:", mine["err"])
                for k in a:
                    if a[k] != b[k]:
                        if isinstance(a[k], list):
                            print("  ", k, "only rf:", [x for x in a[k] if x not in b[k]][:3], "only c#:", [x for x in b[k] if x not in a[k]][:3])
                        else:
                            print("  ", k, "\n   rf:", repr(a[k])[:700], "\n   c#:", repr(b[k])[:700])
    for feature in ("Frameshift", "Frame restored", "Premature stop", "delins", "n.-", "r.", "promoter"):
        covered[feature] = sum(feature in w.get("results", "") + w.get("table", "") for w in expected)
    covered["resistant"] = sum(bool(w.get("resistant")) for w in expected)
    covered["text only (-g)"] = sum(bool(w.get("textOnly")) for w in expected)
    print("cases exercising:", dict(covered))
    print(f"cases {len(cases)}, ResFinder fails {failed}, differing {bad}, ResFinder variations {variants}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
