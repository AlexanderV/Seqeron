"""Oracle for FindResistanceGenesInContigs (B17 WP21): the whole `rgi main -t contig -a BLAST` run.

    python3 rgi_contig_oracle.py rgi_dir [work_dir] [seed] [cases] [-v]

rgi_dir: a checkout of https://github.com/arpcard/rgi (6.0.8, commit c3b6446), run unmodified through app.RGI.RGI with
a generated local card.json; ORF finder PRODIGAL (the default), prodigal 2.6.3 and BLAST+ / diamond (database build)
on PATH. Needs biopython, pyfaidx, filetype, pyrodigal (RGI imports it; also the source of Prodigal's metagenomic
models, GPL-3.0, written to the work directory and handed to the port) and dotnet. Contigs are pieces of the E. coli,
Salmonella and B. fragilis test slices; the model proteins are taken from Prodigal's genes of those contigs, extended
or shortened so that both Strict-to-Perfect nudges occur. RGI code is not redistributed here.
"""
import json
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parent))
import prodigal_oracle as po  # noqa: E402

from Bio.Seq import Seq  # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"


def translate(dna):
    return str(Seq(dna).translate(table=11))


def mutate(seq, p, alphabet=AA):
    return "".join(random.choice(alphabet) if random.random() < p else c for c in seq)


def backtranslate(protein):
    table = {}
    for a in "ACGT":
        for b in "ACGT":
            for c in "ACGT":
                table.setdefault(translate(a + b + c), []).append(a + b + c)
    return "".join(random.choice(table.get(p, ["GCT"])) for p in protein) + "TAA"


def models_from_gene(contig, gene, start_id):
    """Model proteins built from one Prodigal gene [begin, end, strand, partial, translation] of the contig."""
    begin, end, strand, _, protein = gene
    protein = protein.rstrip("*")
    if len(protein) < 40:
        return []
    s = contig.upper()
    cds = s[begin - 1:end] if strand == 1 else po.revcomp(s[begin - 1:end])
    before = s[:begin - 1] if strand == 1 else po.revcomp(s[end:])
    kind = random.choice(["extend", "extend", "extend", "trim", "trim", "trim", "same", "mutated", "snp", "over"])
    model = dict(type=40292, snps=[], partial="0", seq=protein, dna=cds if cds[-3:] in ("TAA", "TAG", "TGA") else cds + "TAA")
    if kind == "extend":  # the reference has residues upstream of the ORF
        k = random.choice([1, 1, 2, 3, 5, 9])
        upstream = before[-3 * k:]
        if len(upstream) < 3 * k or set(upstream) - set("ACGT"):
            return []
        added = translate(upstream)
        if added[0] in "LMIV" or random.random() < 0.3:
            added = "M" + added[1:]
        if random.random() < 0.15:
            added = mutate(added, 0.5)
        model["seq"] = added.replace("*", "Q") + protein
        model["dna"] = backtranslate(model["seq"])
    elif kind == "trim":  # the reference is a suffix of the ORF, sometimes shortened at the 3' end as well
        positions = [i for i in range(1, min(len(protein) - 30, 40)) if protein[i] in "MVL"] or [random.randint(1, 8)]
        i = random.choice(positions)
        sub = protein[i:]
        if random.random() < 0.6:
            sub = "M" + sub[1:]
        if random.random() < 0.15:
            sub = sub[:-random.randint(1, 5)]
        model["seq"] = sub
        dna = cds[3 * i:3 * i + 3 * len(sub)] + "TAA"
        if random.random() < 0.6:
            dna = random.choice(["ATG", "GTG", "TTG", "CTG", "ATT", "CCC"]) + dna[3:]
        if random.random() < 0.1:
            dna = backtranslate(sub)[:-3]
        model["dna"] = dna
        model["partial"] = "1" if random.random() < 0.1 else "0"
    elif kind == "trim-x" or (kind == "same" and "X" in protein[-25:]):  # a suffix of a gene with an X tail
        positions = [i for i in range(1, min(len(protein) - 40, 40)) if protein[i] == "M"]
        i = random.choice(positions) if positions and random.random() < 0.8 else 0
        model["seq"] = protein[i:]
        model["dna"] = cds[3 * i:] if cds[-3:] in ("TAA", "TAG", "TGA") else cds[3 * i:] + "TAA"
    elif kind == "mutated":
        model["seq"] = mutate(protein, random.choice([0.005, 0.02, 0.1, 0.4]))
    elif kind == "snp":
        position = random.randint(2, len(protein) - 1)
        original = random.choice(AA.replace(protein[position - 1], ""))
        model.update(type=40293, snps=[f"{original}{position}{protein[position - 1]}"],
                     seq=protein[:position - 1] + original + protein[position:])
    elif kind == "over":
        position = random.randint(2, len(protein) - 1)
        model.update(type=41091, snps=[f"A{position}{protein[position - 1]}"])
    out = [model]
    if random.random() < 0.3:  # a second reference of the same gene competes for the ORF
        other = dict(model, type=40292, snps=[], seq=random.choice([protein, mutate(protein, 0.02), protein[1:]]))
        out.append(other)
    for i, m in enumerate(out):
        m["id"] = str(start_id + i)
        m["cutoff"] = round(len(m["seq"]) * random.choice([0.5, 1.5, 1.9, 2.3]), 1)
    return out


def case(genome_list, work):
    low_quality = random.random() < 0.15
    meta = low_quality or random.random() < 0.5
    genome = random.choice(genome_list)
    contigs = []
    rrna_models = []
    if meta:
        for i in range(random.randint(1, 5)):
            contigs.append([f"c{i}", po.damage(po.piece(genome, random.choice([200, 900, 2500, 6000, 15000, 25000])))])
        if not low_quality and min(len(s) for _, s in contigs) >= 20000:
            contigs.append(["short", po.piece(genome, 3000)])
    else:
        for i in range(random.randint(1, 3)):
            contigs.append([f"c{i}", po.damage(po.piece(genome, random.randint(20000, 30000)))])
    def call():
        return po.run_prodigal(dict(records=[s for _, s in contigs], meta=meta, mask=True, nonsd=True), work)

    genes = call()
    # Short N runs (not masked) near the 3' end of some genes: the protein ends in X residues, which score -1 against
    # themselves, so BLAST stops the alignment before them and the "reference contained in the ORF" nudge is reached.
    if random.random() < 0.5:
        for contig, per in zip(contigs, genes):
            s = list(contig[1])
            for begin, end, strand, _, protein in per:
                if random.random() < 0.3 and len(protein) > 80:
                    length, offset = 3 * random.randint(6, 16), 3 * random.choice([1, 1, 2, 5])
                    start = end - offset - length if strand == 1 else begin - 1 + offset
                    s[start:start + length] = "N" * length
            contig[1] = "".join(s)
        genes = call()
    models, next_id = [], 1
    pool = [(c, g) for c, per in enumerate(genes) for g in per]
    for c, gene in random.sample(pool, min(len(pool), random.randint(4, 14))):
        new = models_from_gene(contigs[c][1], gene, next_id)
        models += new
        next_id += len(new)
    if random.random() < 0.3:
        source = random.choice(contigs)[1].upper()
        p = random.randrange(0, max(1, len(source) - 300))
        piece = "".join(c if c in "ACGT" else "A" for c in source[p:p + 300])
        position = random.randint(2, len(piece) - 1)
        original = random.choice("ACGT".replace(piece[position - 1], ""))
        rrna_models.append(dict(type=40295, id="900", seq=piece[:position - 1] + original + piece[position:], dna=piece,
                                partial="0", cutoff=100.0, snps=[f"{original}{position}{piece[position - 1]}"]))
    return dict(contigs=contigs, models=models + rrna_models, loose=random.random() < 0.3,
                nudge=random.random() < 0.3, low_quality=low_quality)


def card_json(c):
    data = {}
    for m in c["models"]:
        rrna = m["type"] == 40295
        sequences = {"protein_sequence": {"sequence": "M" if rrna else m["seq"]},
                     "dna_sequence": {"sequence": m["seq"] if rrna else m["dna"], "strand": "+", "partial": m["partial"]},
                     "NCBI_taxonomy": {"NCBI_taxonomy_cvterm_id": "1"}}
        param = {("blastn_bit_score" if rrna else "blastp_bit_score"): {"param_value": str(m["cutoff"])}}
        if m["snps"]:
            param["snp"] = {"param_value": {str(k): s for k, s in enumerate(m["snps"])}}
        data[m["id"]] = dict(model_id=m["id"], model_name="m" + m["id"], model_type="t", model_type_id=str(m["type"]),
                             ARO_name="aro" + m["id"], ARO_accession="0", CARD_short_name="s", ARO_category={},
                             model_param=param, model_sequences={"sequence": {"1": sequences}})
    return data


def run_rgi(c, d, rgi):
    shutil.rmtree(d, ignore_errors=True)
    (d / "localDB").mkdir(parents=True)
    (d / "localDB" / "card.json").write_text(json.dumps(card_json(c)))
    (d / "c.fa").write_text("".join(f">{i} description\n{s}\n" for i, s in c["contigs"]))
    script = ("import sys; sys.path.insert(0, sys.argv[1]); from app.RGI import RGI; "
              "RGI(input_type='contig', input_sequence='c.fa', output_file='out', local_database=True, threads=1, "
              "loose=%s, include_nudge=%s, low_quality=%s, clean=False).run()"
              % (c["loose"], c["nudge"], c["low_quality"]))
    run = subprocess.run([sys.executable, "-I", "-c", script, str(rgi)], cwd=d, capture_output=True, text=True)
    if "no open reading frames" in run.stderr:  # RGI writes an empty result and reports nothing, rRNA included
        return dict(protein=[], rrna=[])
    if not (d / "out.json").exists():
        raise RuntimeError(run.stderr[-3000:])
    data = json.loads((d / "out.json").read_text())
    protein, rrna = [], {}
    for key, hits in data.items():
        if key == "_metadata":
            continue
        for hit in hits.values():
            model_type = int(hit["model_type_id"])
            if model_type == 40295:
                rrna[(hit.get("hit_def"), hit["model_id"], hit["type_match"], hit["sbjct_start"])] = hit["bit_score"]
                continue
            snp = hit.get("snp")
            protein.append([
                key.split(" # ")[0], hit["model_id"], model_type, hit["type_match"], bool(hit.get("nudged", False)),
                f"{snp['original']}{snp['position']}{snp['change']}" if snp else "",
                hit["query_start"], hit["query_end"], hit["orf_start"], hit["orf_end"], hit["orf_strand"],
                hit["hit_start"], hit["hit_end"], hit["orf_dna_sequence"], hit["orf_prot_sequence"], hit.get("note", ""),
                hit.get("orf_start_possible"), hit.get("orf_end_possible"), hit.get("orf_dna_sequence_possible"),
                hit.get("orf_prot_sequence_possible"), hit.get("missed_bases_by_prodigal"),
                hit["bit_score"], hit["evalue"]])
    return dict(protein=protein, rrna=[[k[0], k[1], k[2], v] for k, v in rrna.items()])


def split(rows):
    """(exact fields, bit score, E-value), sorted."""
    # E-values below 1e-180 are written as 0 by the BLAST XML.
    return sorted(((json.dumps(r[:-2]), r[-2], r[-1] if r[-1] > 1e-180 else 0.0) for r in rows))


def same(a, b):
    a, b = split(a), split(b)
    return len(a) == len(b) and all(
        x[0] == y[0] and abs(x[1] - y[1]) <= 1e-5 * x[1] and abs(x[2] - y[2]) <= 1e-2 * x[2]
        for x, y in zip(a, b))


def main():
    args = [a for a in sys.argv[1:] if a != "-v"]
    rgi = Path(args[0]).resolve()
    work = Path(args[1]).resolve() if len(args) > 1 else Path(tempfile.mkdtemp())
    random.seed(int(args[2]) if len(args) > 2 else 1)
    n = int(args[3]) if len(args) > 3 else 40
    work.mkdir(parents=True, exist_ok=True)
    po.write_models(work / "models.txt")
    g = po.genomes()
    cases = [case(g, work) for _ in range(n)]
    expected = [run_rgi(c, work / "rgi_case", rgi) for c in cases]

    (work / "cases.json").write_text(json.dumps(cases))
    (work / "expected.json").write_text(json.dumps(expected))  # RGI's results, read by rgi_contig_fixture.py
    driver = work / "rgi_contig_driver.cs"
    driver.write_text(Path(__file__).with_name("rgi_contig_driver.cs").read_text().replace("../../../../", f"{po.REPO}/"))
    subprocess.run(["dotnet", "run", "-c", "Release", driver.name, "--", "cases.json", "results.json", "models.txt"],
                   cwd=work, check=True)
    got = json.loads((work / "results.json").read_text())

    bad, counts = 0, {}
    for i, (want, mine) in enumerate(zip(expected, got)):
        for r in want["protein"]:
            kind = "none"
            if r[15]:
                kind = "extend" if "n-terminus" in r[15] else "contained" if "contained" in r[15] else "loose"
            key = (r[3], kind, r[4], r[10])
            counts[key] = counts.get(key, 0) + 1
        rrna = lambda rows: sorted((str(r[0]), r[1], r[2]) for r in rows)
        if not same(want["protein"], mine["protein"]) or rrna(want["rrna"]) != rrna(mine["rrna"]):
            bad += 1
            if "-v" in sys.argv and bad <= 3:
                names = ("orf model type category nudged snp qstart qend ostart oend strand hstart hend orf_dna orf_prot note "
                         "pstart pend pdna pprot missed bitscore evalue").split()
                key = lambda r: (r[0], r[1], r[12 - 1], r[12], r[6], r[5])
                a = {key(r): r for r in want["protein"]}
                b = {key(r): r for r in mine["protein"]}
                print("case", i, {k: cases[i][k] for k in ("loose", "nudge", "low_quality")}, len(a), len(b),
                      "\n only rgi", [a[k][:13] for k in sorted(set(a) - set(b))][:3],
                      "\n only c#", [b[k][:13] for k in sorted(set(b) - set(a))][:3],
                      "\n fields", [(k, names[j], str(a[k][j])[-60:], str(b[k][j])[-60:]) for k in sorted(set(a) & set(b))
                                    for j in range(len(names)) if str(a[k][j]) != str(b[k][j]) and j < 21][:6],
                      "\n rrna", rrna(want["rrna"]), rrna(mine["rrna"]))
    print("protein hits by (category, nudge, nudged flag, strand):", dict(sorted(counts.items(), key=str)))
    print(f"cases {len(cases)}, differing {bad}, RGI protein hits {sum(len(w['protein']) for w in expected)}, "
          f"rRNA hits {sum(len(w['rrna']) for w in expected)}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
