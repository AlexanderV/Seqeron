#!/usr/bin/env python3
"""Reference for MetagenomicsAnalyzer.RgiBwtReport: RGI's unmodified app/BWT.py (arpcard/rgi c3b6446) run on synthetic CARD data.

Needs kma 1.4.14, bowtie2, bwa, samtools 1.19, bamtools, bedtools and the Python packages biopython and dask[dataframe].
  python3 -I rgi_bwt_oracle.py <rgi dir holding app/{__init__,settings,BWT}.py> <new work dir> <cases> [seed] [aligner]
For bwa cases the C# side also maps the reads itself (BwaMapReadsToSam, the in-process `rgi bwt -a bwa`): its SAM must equal
bwa's (except @PG) and the reports are computed from it.
  dotnet run -c Release rgi_bwt_driver.cs -- <work dir>/cases.txt
  python3 -I rgi_bwt_oracle.py --compare <work dir>
The only change made to BWT is at run time: as_completed is replaced by the submission order, because the row order of the
reports otherwise depends on the thread pool.
"""
import json
import logging
import os
import random
import shutil
import sys

REPORTS = ["allele_mapping_data.json", "allele_mapping_data.txt", "gene_mapping_data.txt", "reference_mapping_stats.txt",
           "overall_mapping_stats.txt", "artifacts_mapping_stats.txt", "baits_mapping_stats.txt"]


def sam_lines(path):
    # the @PG line holds the command line; bwa writes no @HD
    return [line for line in open(path, "rb").read().split(b"\n") if not line.startswith(b"@PG")]


def compare(work):
    bad = files = rows = sams = records = 0
    kinds = {}
    for case in open(os.path.join(work, "cases.txt")).read().split():
        if os.path.exists(os.path.join(case, "actual.sam")):
            a, b = sam_lines(os.path.join(case, "out.temp.sam")), sam_lines(os.path.join(case, "actual.sam"))
            sams += 1
            records += sum(1 for line in a if line and not line.startswith(b"@"))
            if a != b:
                bad += 1
                i = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
                print("DIFFER SAM", case, len(a), len(b), "\n  ", a[i:i + 1], "\n  ", b[i:i + 1])
        for name in REPORTS:
            expected = os.path.join(case, "out." + name)
            actual = os.path.join(case, "actual." + name)
            if not os.path.exists(expected):
                if os.path.exists(actual):
                    print("UNEXPECTED", actual)
                    bad += 1
                continue
            files += 1
            a, b = open(expected, "rb").read(), open(actual, "rb").read()
            if name == "allele_mapping_data.txt":
                n = a.count(b"\r\n") - 1
                rows += n
                kinds[os.path.basename(case).split("_")[1]] = kinds.get(os.path.basename(case).split("_")[1], 0) + n
            if a != b:
                bad += 1
                i = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
                print("DIFFER", actual, len(a), len(b), "\n  ", a[max(0, i - 150):i + 100], "\n  ", b[max(0, i - 150):i + 100])
    print(f"{sams} bwa SAM files with {records} records; {files} report files, {rows} allele rows {kinds}; {bad} differ")


if sys.argv[1] == "--compare":
    compare(os.path.abspath(sys.argv[2]))
    sys.exit()

rgi, work, cases = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), int(sys.argv[3])
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
only = sys.argv[5] if len(sys.argv) > 5 else None
os.makedirs(work)


def dna(r, n):
    return "".join(r.choice("ACGT") for _ in range(n))


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def gene(r, codons):
    body = "".join(r.choice([c for c in CODONS if c not in ("TAA", "TAG", "TGA")]) for _ in range(codons))
    return r.choice(["ATG", "ATG", "GTG", "CCC"]) + body + r.choice(["TAA", "TGA", "GCT"])


CODONS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"]


def mutate(r, s, rate, indel):
    out = []
    for c in s:
        x = r.random()
        if x < rate:
            out.append(r.choice([b for b in "ACGT" if b != c]))
        elif x < rate + indel:
            if r.random() < 0.5:
                out.append(c + dna(r, r.randint(1, 3)))
        else:
            out.append(c)
    return "".join(out)


def card(r):
    models, references, wild = {}, {}, ["prevalence_sequence_id\tmodel_id\taro_term\taro_accession\tdetection_model\t"
                                        "species_name\tncbi_accession\tdata_type\trgi_criteria\tpercent_identity\tbitscore"]
    taxa = ["Escherichia coli K-12", "Klebsiella pneumoniae", "Salmonella enterica subsp. x", "Vibrio"]
    kinds = ["protein homolog model", "protein homolog model", "protein homolog model", "protein variant model",
             "rRNA gene variant model"]
    n_models = r.randint(2, 5)
    base = None
    for m in range(n_models):
        accession, model_id, name = str(3000001 + m), str(100 + m), f"tet({m})" if m % 2 else f"CTX-M-{m}"
        categories = {}
        for k in range(r.randint(0, 5)):
            categories[str(k)] = {"category_aro_class_name": r.choice(["AMR Gene Family", "Drug Class", "Resistance Mechanism",
                                                                       "Antibiotic"]),
                                  "category_aro_name": r.choice(["beta-lactam", "Tetracycline", "efflux", "a \"q\"", "Zeta",
                                                                 "acid é"])}
        entry = {"model_id": model_id, "ARO_accession": accession, "model_name": name, "model_type": r.choice(kinds),
                 "ARO_category": categories}
        if r.random() < 0.85:
            entry["model_sequences"] = {"sequence": {str(i): {"NCBI_taxonomy": {"NCBI_taxonomy_name": r.choice(taxa)}}
                                                     for i in range(r.randint(1, 3))}}
        models[model_id] = entry
        codons = r.randint(70, 260)
        base = gene(r, codons) if base is None or r.random() < 0.7 else mutate(r, base, 0.05, 0)
        # canonical allele names with 6 or 7 '|' fields
        extra = "|species" if r.random() < 0.3 else ""
        if r.random() < 0.93:
            references[f"gb|AB{m}|+|0-{len(base)}|ARO:{accession}|{name}{extra}"] = base
        for v in range(r.choice([0, 0, 1, 2])):
            pid = 10000 + 10 * m + v
            allele = mutate(r, base, r.choice([0.01, 0.04]), 0)
            references[f"Prevalence_Sequence_ID:{pid}|ID:{model_id}|Name:{name}|ARO:{accession}"] = allele
            if r.random() < 0.8:
                identity = r.choice(["100", "99.5", "67.71", "88", ""])
                criteria = r.choice(["Perfect", "Strict"])
                for k in range(r.randint(1, 4)):
                    wild.append("\t".join([str(pid), model_id, name, accession, "protein homolog model",
                                           r.choice(["Escherichia coli", "Shigella sonnei", "Vibrio cholerae"]), f"NZ_{pid}_{k}",
                                           r.choice(["ncbi_chromosome", "ncbi_plasmid", "ncbi_contig"]), criteria, identity,
                                           "500"]))
    return models, references, "\n".join(wild) + "\n"


def reads(r, references, paired):
    names, first, second = list(references), [], []
    count = r.randint(20, 400)
    for i in range(count):
        g = references[r.choice(names[:max(1, len(names) - r.choice([0, 1]))])]
        flank = dna(r, 60)
        target = flank + g + dna(r, 60) if r.random() < 0.3 else g
        length = r.randint(50, 110)
        if len(target) < length + 20:
            target += dna(r, length + 20 - len(target))
        start = r.randrange(0, len(target) - length)
        insert = min(len(target) - start, r.randint(length, 3 * length))
        fragment = target[start:start + insert]
        kind = r.random()
        a = mutate(r, fragment[:length], r.choice([0, 0.005, 0.03]), r.choice([0, 0, 0.005]))
        b = rc(mutate(r, fragment[-length:], r.choice([0, 0.005, 0.03]), r.choice([0, 0, 0.005])))
        if kind < 0.06:
            b = dna(r, length)
        elif kind < 0.10:
            a, b = dna(r, length), dna(r, length)
        elif kind < 0.18:
            other = references[r.choice(names)]
            b = rc(other[-length:])
        elif kind < 0.22:
            other = references[r.choice(names)]
            a = a[:length // 2] + rc(other[:length // 2])
        qname = r.choice([f"read{i}", f"{i}:read", f"{i % 7}.{i}", f"r_{i}"])
        first.append((qname, a))
        second.append((qname, b))
    if not paired:
        first = [(n, s) for n, s in first]
        return first, None
    return first, second


def fastq(path, records):
    with open(path, "w") as f:
        for name, seq in records:
            seq = seq or "A"
            f.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def fasta(path, records):
    with open(path, "w") as f:
        for name, seq in records:
            f.write(f">{name}\n{seq}\n")


sys.path.insert(0, rgi)
done = []
for n in range(cases):
    r = random.Random(seed * 100000 + n)
    aligner = only or ["kma", "bowtie2", "bwa"][n % 3]
    paired = r.random() < 0.7
    wildcard, other, baits = r.random() < 0.6, r.random() < 0.4, aligner == "bowtie2" and r.random() < 0.7
    paired = paired or baits
    case = os.path.join(work, f"c{n}_{aligner}")
    data, db = os.path.join(case, "data"), os.path.join(case, "db")
    os.makedirs(data)
    models, references, index = card(r)
    json.dump(models, open(os.path.join(data, "card.json"), "w"))
    open(os.path.join(data, "index-for-model-sequences.txt"), "w").write(index)
    reference_name = {(False, False): "card_reference", (True, False): "card_wildcard_reference",
                      (False, True): "card_reference_all", (True, True): "card_wildcard_reference_all"}[(wildcard, other)]
    fasta(os.path.join(data, reference_name + ".fasta"), references.items())
    one, two = reads(r, references, paired)
    fastq(os.path.join(case, "r1.fq"), one)
    interleaved = aligner == "kma" and two is None
    if interleaved:
        fastq(os.path.join(case, "r1.fq"), [x for pair in zip(*reads(r, references, True)) for x in pair])
    if two is not None:
        fastq(os.path.join(case, "r2.fq"), two)
    if baits:
        probes = []
        for k, (name, seq) in enumerate(references.items()):
            accession, term = name.split("ARO:")[1].split("|")[0], None
            for j in range(r.randint(0, 5)):
                start = r.randrange(0, len(seq) - 120) if len(seq) > 120 else 0
                probes.append((f"b{100 * k + j}|gb|X{k}|{start}|ARO:{accession}|G{accession}", seq[start:start + 120]))
        if not probes:
            name, seq = next(iter(references.items()))
            accession = name.split("ARO:")[1].split("|")[0]
            probes.append((f"b1|gb|X|0|ARO:{accession}|G{accession}", seq[:120]))
        fasta(os.path.join(data, "baits_reference.fasta"), probes)
        open(os.path.join(data, "baits-probes-with-sequence-info.txt"), "w").write("ProbeID,GeneID,TaxaID,ARO,a,b,c,d\n")

    if aligner == "bwa":
        shutil.copy(os.path.join(data, reference_name + ".fasta"), os.path.join(case, "reference.fasta"))
    os.environ["DATA_PATH"], os.environ["DB_PATH"] = data, db
    for module in ("app.settings", "app.BWT", "app"):
        sys.modules.pop(module, None)
    import app.BWT as bwt
    bwt.logger.setLevel(logging.CRITICAL)
    bwt.as_completed = lambda futures: futures
    os.chdir(case)
    run = bwt.BWT(aligner, wildcard, baits, os.path.join(case, "r1.fq"), None if two is None else os.path.join(case, "r2.fq"),
                  1, "out", False, False, False, None, None, None, other)
    run.run()
    shutil.copy(os.path.join(data, "card.json"), case)
    shutil.copy(os.path.join(data, "index-for-model-sequences.txt"), case)
    if aligner == "kma":
        shutil.copy("out.temp.sam.temp.res", "kma.res")
        shutil.copy("out.temp.sam.temp.fsa", "kma.fsa")
        import gzip
        open("kma.vcf", "wb").write(gzip.open("out.temp.sam.temp.vcf.gz").read())
    if baits:
        shutil.copy("out.baits_card.temp.sam", "baits_genes.sam")
        shutil.copy("out.baits.temp.sam", "reads_baits.sam")
    open("options.txt", "w").write(f"aligner={aligner}\nother={int(other)}\nwildcard={int(wildcard)}\nbaits={int(baits)}\n")
    os.chdir(work)
    done.append(case)
    open(os.path.join(work, "cases.txt"), "w").write("\n".join(done) + "\n")
print(len(done), "cases")
