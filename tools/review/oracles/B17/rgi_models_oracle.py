"""Oracle for the RGI protein variant, protein overexpression, rRNA gene variant models and --include_nudge of
MetagenomicsAnalyzer (B17 WP18b).

    python3 rgi_models_oracle.py rgi_dir [work_dir] [seed] [cases] [-v]

rgi_dir: a checkout of https://github.com/arpcard/rgi (6.0.8, commit c3b6446); its Database / HomologModel /
VariantModel / OverexpressionModel / RrnaModel classes run unmodified on generated card.json fragments, with BLAST+
2.12.0 as rgi runs it (blastp on the protein database; blastn of the rRNA references against the contigs). Needs
biopython, pyfaidx, blast+ and dotnet. RGI code is not redistributed here.
"""
import json
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

AA = "ACDEFGHIKLMNPQRSTVWY"
BLASTN = ["-outfmt", "5", "-perc_identity", "95.0", "-strand", "both"]  # app/Blast.py run_custom


def rnd(n, alphabet):
    return "".join(random.choice(alphabet) for _ in range(n))


def mutate(seq, alphabet, p_sub, p_indel, max_indel=4):
    out = []
    for c in seq:
        r = random.random()
        if r < p_indel:
            continue
        if r < 2 * p_indel:
            out.append(rnd(random.randint(1, max_indel), alphabet))
        out.append(random.choice(alphabet.replace(c, "")) if random.random() < p_sub else c)
    return "".join(out) or alphabet[0]


def snps_for(seq, alphabet, var):
    out = []
    for _ in range(random.randint(1, 4)):
        position = random.choice([1, 2, len(seq), len(seq) - 1] + [random.randint(1, len(seq))] * 12)
        original = seq[position - 1]
        change = "Var" if var and random.random() < 0.2 else random.choice(alphabet.replace(original, ""))
        out.append(f"{original}{position}{change}")
    return out


def with_snps(seq, snps, alphabet):
    """A copy of the reference carrying some of its SNPs."""
    seq = list(seq)
    for snp in snps:
        if random.random() < 0.7:
            position = int(snp[1:-3] if snp.endswith("Var") else snp[1:-1])
            seq[position - 1] = random.choice(alphabet) if snp.endswith("Var") else snp[-1]
    return "".join(seq)


def derive(model, alphabet, subs, indels):
    seq = with_snps(model["seq"], model["snps"], alphabet)
    seq = mutate(seq, alphabet, random.choice(subs), random.choice(indels))
    if random.random() < 0.25:
        a = random.randint(0, len(seq) // 3)
        seq = seq[a:random.randint(len(seq) * 2 // 3, len(seq))]
    if random.random() < 0.15:
        seq = rnd(random.randint(1, 30), alphabet) + seq + rnd(random.randint(0, 30), alphabet)
    return seq


def case():
    protein_models, rrna_models = [], []
    base = rnd(random.randint(40, 200), AA)
    for i in range(random.randint(2, 6)):
        seq = mutate(base, AA, random.choice([0.02, 0.2]), 0.01) if random.random() < 0.3 else rnd(random.randint(30, 250), AA)
        kind = random.choice([40292, 40293, 40293, 41091])
        model = dict(type=kind, id=str(i + 1), seq=seq, cutoff=round(len(seq) * random.choice([0.5, 1.3, 1.8, 2.1]), 1),
                     snps=[] if kind == 40292 else snps_for(seq, AA, kind == 40293))
        protein_models.append(model)
    proteins = []
    for j in range(random.randint(3, 10)):
        model = random.choice(protein_models)
        if random.random() < 0.1:
            seq = model["seq"]
        else:
            seq = derive(model, AA, [0, 0.01, 0.04, 0.15, 0.35], [0, 0, 0.01, 0.04])
        # a trailing stop, as Prodigal writes it: part of the blastp query (query composition and length).
        proteins.append([f"q{j}", seq + ("*" if random.random() < 0.3 else "")])

    for i in range(random.randint(1, 3)):
        seq = rnd(random.randint(100, 700), "ACGT")
        if random.random() < 0.3:  # low complexity, removed from the seeding by blastn's DUST filter
            p = random.randrange(len(seq))
            seq = seq[:p] + (rnd(random.randint(1, 4), "ACGT") * 60)[:random.randint(30, 150)] + seq[p:]
        rrna_models.append(dict(type=40295, id=str(20 + i), seq=seq,
                                cutoff=round(len(seq) * random.choice([0.4, 1.5, 1.75]), 1), snps=snps_for(seq, "ACGT", False)))
    contigs = []
    for j in range(random.randint(1, 6)):
        parts = [rnd(random.randint(0, 100), "ACGT")]
        for _ in range(random.randint(1, 2)):
            piece = derive(random.choice(rrna_models), "ACGT", [0, 0.005, 0.02, 0.04], [0, 0, 0.003, 0.01])
            if random.random() < 0.5:
                piece = piece[::-1].translate(str.maketrans("ACGT", "TGCA"))
            parts += [piece, rnd(random.randint(0, 100), "ACGT")]
        contigs.append([f"c{j}", "".join(parts)])
    return dict(models=protein_models + rrna_models, proteins=proteins, contigs=contigs,
                loose=random.random() < 0.6, nudge=random.random() < 0.4)


def card_json(c):
    data = {}
    for m in c["models"]:
        kind = "protein_sequence" if m["type"] != 40295 else "dna_sequence"
        sequences = {"protein_sequence": {"sequence": "M"}, "dna_sequence": {"sequence": "ATG", "strand": "+"},
                     "NCBI_taxonomy": {"NCBI_taxonomy_cvterm_id": "1"}}
        sequences[kind]["sequence"] = m["seq"]
        param = {("blastn_bit_score" if m["type"] == 40295 else "blastp_bit_score"): {"param_value": str(m["cutoff"])}}
        if m["snps"]:
            param["snp"] = {"param_value": {str(k): s for k, s in enumerate(m["snps"])}}
        data[m["id"]] = dict(model_id=m["id"], model_name="m" + m["id"], model_type="t", model_type_id=str(m["type"]),
                             ARO_name="aro" + m["id"], ARO_accession="0", CARD_short_name="s", ARO_category={},
                             model_param=param, model_sequences={"sequence": {"1": sequences}})
    return data


def run_rgi(c, d):
    from app.Database import Database
    from app.HomologModel import Homolog
    from app.OverexpressionModel import Overexpression
    from app.RrnaModel import Rrna
    from app.VariantModel import Variant

    shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True)
    (d / "card.json").write_text(json.dumps(card_json(c)))
    database = Database()
    database.db = database.data = str(d)
    database.write_fasta_from_json()
    database.write_fasta_from_json_rna()

    def run(cmd):
        subprocess.run(cmd, check=True, capture_output=True, cwd=d)

    rows = []

    def add(hit, model_type):
        mutation = hit.get("snp")
        query = hit.get("query_snp")
        rrna = model_type == 40295
        rows.append([
            hit["hit_def"] if rrna else hit["query_from"].split(" ")[0], hit["model_id"], model_type, hit["type_match"],
            bool(hit.get("nudged", False)), hit["bit_score"], hit["evalue"],
            min(hit["sbjct_start"], hit["sbjct_end"]) if rrna else hit["query_start"],
            max(hit["sbjct_start"], hit["sbjct_end"]) if rrna else 0,
            hit["query_start"] if rrna else 0,
            f"{mutation['original']}{mutation['position']}{mutation['change']}" if mutation else None,
            f"{query['original']}{query['position']}{query['change']}" if query else None])

    protein_models = [m for m in c["models"] if m["type"] != 40295]
    if (d / "proteindb.fsa").stat().st_size:
        (d / "q.fa").write_text("".join(f">{i}\n{s}\n" for i, s in c["proteins"]))
        run(["makeblastdb", "-in", "proteindb.fsa", "-dbtype", "prot", "-out", "protein.db"])
        run(["blastp", "-query", "q.fa", "-db", "protein.db", "-outfmt", "5", "-out", "p.xml"])
        for cls, model_type in ((Homolog, 40292), (Variant, 40293), (Overexpression, 41091)):
            if not any(m["type"] == model_type for m in protein_models):
                continue
            obj = cls("protein", c["loose"], str(d / "q.fa"), str(d / "p.xml"), str(d), False, c["nudge"])
            obj.data = str(d)
            for hits in obj.run().values():
                for hit in hits.values():
                    add(hit, model_type)
    if (d / "rnadb.fsa").stat().st_size:
        (d / "c.fa").write_text("".join(f">{i}\n{s}\n" for i, s in c["contigs"]))
        run(["makeblastdb", "-in", "c.fa", "-dbtype", "nucl", "-out", "contigs.db"])
        run(["blastn", "-query", "rnadb.fsa", "-db", "contigs.db", "-out", "r.xml"] + BLASTN)
        obj = Rrna(str(d / "c.fa"), str(d / "out"), None, str(d / "r.xml"), c["loose"], False, c["nudge"])
        obj.data = str(d)
        seen = {}
        for hits in obj.run().values():
            for hit in hits.values():
                seen[id(hit)] = hit
        for hit in seen.values():
            add(hit, 40295)
    return rows


def normalise(rows):
    """Comparable, order-free form: E-values to three digits; the bit score last, compared with the precision of
    the BLAST XML (relative 1e-5)."""
    return sorted(((str(r[0]), str(r[1]), r[2], r[3], r[4], float(f"{r[6]:.3g}") if r[6] > 1e-180 else 0.0,
                    r[7], r[8], r[9], r[10] or "", r[11] or ""), r[5]) for r in rows)


def same(a, b):
    key = lambda x: x[:5] + x[6:]
    return len(a) == len(b) and all(
        key(x[0]) == key(y[0]) and abs(x[0][5] - y[0][5]) <= 1e-2 * x[0][5] and abs(x[1] - y[1]) <= 1e-5 * x[1]
        for x, y in zip(a, b))


def main():
    args = [a for a in sys.argv[1:] if a != "-v"]
    rgi = Path(args[0]).resolve()
    work = Path(args[1]).resolve() if len(args) > 1 else Path(tempfile.mkdtemp())
    random.seed(int(args[2]) if len(args) > 2 else 1)
    n = int(args[3]) if len(args) > 3 else 300
    sys.path.insert(0, str(rgi))
    import logging
    logging.disable(logging.CRITICAL)
    work.mkdir(parents=True, exist_ok=True)
    cases = [case() for _ in range(n)]
    expected = [run_rgi(c, work / "rgi_case") for c in cases]

    (work / "cases.json").write_text(json.dumps(cases))
    driver = work / "rgi_models_driver.cs"
    repo = Path(__file__).resolve().parents[4]
    driver.write_text(Path(__file__).with_name("rgi_models_driver.cs").read_text().replace("../../../../", f"{repo}/"))
    subprocess.run(["dotnet", "run", "-c", "Release", driver.name, "--", "cases.json", "results.json"],
                   cwd=work, check=True)
    got = json.loads((work / "results.json").read_text())

    bad, counts = 0, {}
    for i, (want, mine) in enumerate(zip(expected, got)):
        for r in want:
            key = (r[2], r[3], r[4], r[10] is not None)
            counts[key] = counts.get(key, 0) + 1
        a, b = normalise(want), normalise(mine)
        a.sort(key=lambda x: (x[0][:5], x[0][6:], x[1]))
        b.sort(key=lambda x: (x[0][:5], x[0][6:], x[1]))
        if not same(a, b):
            bad += 1
            if "-v" in sys.argv and bad <= 5:
                print("case", i, cases[i]["loose"], cases[i]["nudge"], "\n only rgi", [x for x in a if x not in b][:4],
                      "\n only c#", [x for x in b if x not in a][:4])
    print("hits by (model type, category, nudged, has SNP):", dict(sorted(counts.items())))
    print(f"cases {len(cases)}, differing {bad}, RGI hits {sum(len(w) for w in expected)}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
