#!/usr/bin/env python3
"""META-CHECKM-001 differential oracle: the C# marker QC against CheckM's own code (checkm-genome 1.4.0 + pyhmmer).

Setup (outside the repository): pip install --target PYREF --no-deps checkm-genome; pip install --target PYREF xopen isal
zlib-ng tqdm pysam; pip install pyhmmer. Run:  HOME=TMP/home python3 -I checkm_oracle.py REPO PYREF TMP [bins] [seed]
TMP must be an empty scratch directory.

Reference pipeline per bin: pyhmmer.hmmsearch(E=0.1, domE=0.1) table -> checkm HMMERParser -> ResultsManager.addHit
(vetHit) -> PFAM.filterHitsFromSameClan -> identifyAdjacentMarkerGenes -> MarkerSet.genomeCheck; strain heterogeneity:
the hmmalign binary (HMMER 3.4, CheckM's command) -> HmmerAligner._maskAlignment -> AminoAcidIdentity.strainHetero. Plus random
genomeCheck inputs (both bIndividualMarkers modes). The C# side is checkm_driver.cs.
"""
import io, json, os, random, shutil, subprocess, sys
from collections import defaultdict

repo, pyref, tmp = (os.path.abspath(a) for a in sys.argv[1:4])
sys.path.append(pyref)
import pyhmmer  # noqa: E402
from checkm.resultsParser import ResultsManager  # noqa: E402
from checkm.markerSets import MarkerSet  # noqa: E402
from checkm.util.pfam import PFAM  # noqa: E402
from checkm.aminoAcidIdentity import AminoAcidIdentity  # noqa: E402
from checkm.hmmer import HMMERParser  # noqa: E402
from checkm.hmmerModelParser import HmmModelParser  # noqa: E402
from checkm.hmmerAligner import HmmerAligner  # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"
ABC = pyhmmer.easel.Alphabet.amino()
RES = os.path.join(repo, "src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/Resources")


def load(path):
    with pyhmmer.plan7.HMMFile(path) as f:
        return f.read()


def variants():
    """Bundled profiles plus edited copies: a clan-mate duplicate, a TIGR one with NC, one without cutoffs, a strict one."""
    names = ["PF00410_Ribosomal_S8", "PF00380_Ribosomal_S9", "PF00338_Ribosomal_S10", "PF00411_Ribosomal_S11",
             "PF00203_Ribosomal_S19", "PF01025_GrpE"]
    files = {}
    for n in names:
        files[n[:7]] = os.path.join(RES, n + ".hmm")

    def edit(key, source, accession, cut):
        lines = open(files[source]).read().splitlines(True)
        out = []
        for line in lines:
            if line.startswith("ACC "):
                line = "ACC   %s\n" % accession
            elif line.startswith("NAME "):
                line = "NAME  %s\n" % key
            elif line[:3] in ("GA ", "TC ", "NC "):
                if cut is None:
                    continue
                if line[:2] in cut:
                    line = "%s    %s %s;\n" % ((line[:2],) + cut[line[:2]])
            out.append(line)
        path = os.path.join(tmp, key + ".hmm")
        open(path, "w").write("".join(out))
        files[key] = path

    edit("PF99999", "PF00410", "PF99999.1", {})                                     # same model, second Pfam family
    edit("TIGR00001", "PF00380", "TIGR00001", {"GA": ("10.00", "10.00"), "NC": ("60.00", "55.00")})
    edit("PF88888", "PF00411", "PF88888.1", None)                                   # E-value / coverage rule
    edit("PF77777", "PF00338", "PF77777.1", {"GA": ("40.00", "70.00")})            # domain cutoff above sequence
    return files


def mutate(rng, s, rate, indel):
    out = []
    for c in s:
        if rng.random() < indel:
            if rng.random() < 0.5:
                continue
            out.append("".join(rng.choice(AA) for _ in range(rng.randint(1, 4))))
        out.append(rng.choice(AA) if rng.random() < rate else c)
    return "".join(out)


def make_bin(rng, files, consensus):
    genes, scaffold, number = [], 1, 0

    def add(seq):
        nonlocal scaffold, number
        number += 1
        if rng.random() < 0.3:
            scaffold += rng.choice([0, 1])
            number += rng.choice([1, 2])
        if seq:
            name = "scaffold%d_%d" % (scaffold, number) if rng.random() < 0.93 else "orf%dx%d" % (scaffold, number)
            genes.append([name, seq])

    for _ in range(rng.randint(1, 14)):
        key = rng.choice(list(consensus))
        base = mutate(rng, consensus[key], rng.choice([0.0, 0.05, 0.08, 0.2, 0.4, 0.6]), rng.choice([0, 0, 0.02, 0.06]))
        kind = rng.random()
        if kind < 0.12:      # truncated
            a = rng.randrange(0, len(base) // 2)
            add(base[a:a + rng.randint(15, len(base))])
        elif kind < 0.27:    # split over two adjacent genes
            cut = rng.randint(len(base) // 3, 2 * len(base) // 3)
            add(base[:cut])
            add(base[cut - rng.choice([0, 5]):] + rng.choice(["", "*"]))
        elif kind < 0.33:    # two domains in one gene
            add(base + "".join(rng.choice(AA) for _ in range(rng.randint(0, 80))) + consensus[key])
        elif kind < 0.55:    # near-identical copies
            add(base)
            add(mutate(rng, base, rng.choice([0.0, 0.03, 0.15]), 0))
        else:
            add("".join(rng.choice(AA) for _ in range(rng.randint(0, 20))) + base)
    for _ in range(rng.randint(0, 3)):
        add("".join(rng.choice(AA) for _ in range(rng.randint(30, 300))))
    return genes


def clan_file(rng, accessions):
    clan = {a: rng.choice(["CL0001", "CL0001", "CL0002", None]) for a in accessions if a.startswith("PF")}
    if rng.random() < 0.7:
        clan["PF00410"] = clan["PF99999"] = "CL0001"
    nested = rng.sample(sorted(clan), 2) if rng.random() < 0.2 else None
    text = ""
    for a, c in clan.items():
        text += "# STOCKHOLM 1.0\n#=GF ID   ID_%s\n#=GF AC   %s.3\n" % (a, a)
        if c:
            text += "#=GF CL   %s\n" % c
        if nested and a == nested[0]:
            text += "#=GF NE   ID_%s\n" % nested[1]
        text += "//\n"
    return text


def domain_columns(hmm, sequence):
    """Model columns of the hmmsearch alignment of the best domain (what the library uses instead of hmmalign)."""
    pipeline = pyhmmer.plan7.Pipeline(ABC, F1=1.0, F2=1.0, F3=1.0, bias_filter=False, E=1e9, domE=1e9)
    columns = ["-"] * hmm.M
    hits = pipeline.search_hmm(hmm, pyhmmer.easel.DigitalSequenceBlock(ABC, [sequence]))
    domains = [d for h in hits for d in h.domains]
    if domains:
        ali = max(domains, key=lambda d: d.score).alignment
        column = ali.hmm_from - 1
        for model, residue in zip(ali.hmm_sequence, ali.target_sequence):
            if model != ".":
                columns[column] = residue.upper()
                column += 1
    return "".join(columns)


def checkm(bin_, models):
    genes = [(n, s) for n, s in bin_["genes"]]
    block = pyhmmer.easel.DigitalSequenceBlock(
        ABC, [pyhmmer.easel.TextSequence(name=n, sequence=s).digitize(ABC) for n, s in genes])
    manager = ResultsManager("bin", models)
    for path in bin_["hmms"]:
        for top in pyhmmer.hmmsearch(load(path), block, cpus=1, E=0.1, domE=0.1):
            table = io.BytesIO()
            top.write(table, format="domains", header=False)
            parser = HMMERParser(io.StringIO(table.getvalue().decode()))
            while True:
                hit = parser.next()
                if hit is None:
                    break
                manager.addHit(hit)
    clan_path = os.path.join(tmp, "Pfam-A.hmm.dat")
    open(clan_path, "w").write(bin_["clanFile"])
    manager.markerHits = PFAM(clan_path).filterHitsFromSameClan(manager.markerHits)
    manager.identifyAdjacentMarkerGenes()

    marker_set = MarkerSet(0, "x", 1, [set(s) for s in bin_["sets"]])
    completeness, contamination = marker_set.genomeCheck(manager.markerHits, False)

    sequences = dict(genes)
    in_sets = marker_set.getMarkerGenes()
    scores, domain_scores = defaultdict(list), defaultdict(list)
    aai = AminoAcidIdentity()
    for marker, hits in manager.markerHits.items():
        if marker not in in_sets or len(hits) < 2:
            continue
        seqs = []
        for i, hit in enumerate(hits):
            parts = hit.target_name.split("&&")
            seq = sequences[parts[0]] if len(parts) == 1 else "".join(sequences[p].rstrip("*") for p in parts)
            seqs.append(pyhmmer.easel.TextSequence(name="s%d" % i, sequence=seq.rstrip("*")).digitize(ABC))
        path = next(p for p in bin_["hmms"] if models_by_path[p] == marker)
        sto, masked, fasta = (os.path.join(tmp, n) for n in ("a.sto", "a.faa", "u.faa"))
        with open(fasta, "w") as f:
            f.write("".join(">s%d\n%s\n" % (i, s.textize().sequence) for i, s in enumerate(seqs)))
        # hmmer.py HMMERRunner.align(trim=False, outputFormat="Pfam"); HMMER 3.4 has no --allcol (CheckM retries without)
        with open(sto, "wb") as f:
            subprocess.run(["hmmalign", "--outformat", "Pfam", path, fasta], check=True, stdout=f)
        HmmerAligner._maskAlignment(None, sto, masked)
        rows = [line.strip() for line in open(masked) if not line.startswith(">")]
        for i in range(len(rows)):
            for j in range(i + 1, len(rows)):
                scores[marker].append(aai.aai(rows[i], rows[j]))
        rows = [domain_columns(load(path), seq) for seq in seqs]
        for i in range(len(rows)):
            for j in range(i + 1, len(rows)):
                domain_scores[marker].append(aai.aai(rows[i], rows[j]))
    hetero = aai.strainHetero({"bin": scores}, 0.9)[1]["bin"] if scores else 0.0
    by_domain = aai.strainHetero({"bin": domain_scores}, 0.9)[1]["bin"] if domain_scores else 0.0
    hits = {m: sorted("%s:%d-%d:%d-%d" % (h.target_name, h.ali_from, h.ali_to, h.hmm_from, h.hmm_to) for h in hs)
            for m, hs in manager.markerHits.items() if hs}
    return {"hits": hits, "completeness": completeness, "contamination": contamination, "heterogeneity": hetero,
            "domainHeterogeneity": by_domain}


models_by_path = {}


def main():
    n_bins = int(sys.argv[4]) if len(sys.argv) > 4 else 300
    rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
    files = variants()
    models, consensus = {}, {}
    for key, path in files.items():
        parsed = HmmModelParser(path).models()
        models.update(parsed)
        models_by_path[path] = next(iter(parsed))
        if key.startswith("PF0"):
            consensus[key] = load(path).consensus.upper()

    count_cases = []
    for _ in range(5000):
        ids = ["m%d" % i for i in range(rng.randint(1, 12))]
        sets = [[rng.choice(ids) for _ in range(rng.randint(0, 5))] for _ in range(rng.randint(1, 7))]
        if not any(sets):
            continue
        counts = {i: rng.choice([0, 0, 1, 1, 1, 2, 3, 9]) for i in ids if rng.random() < 0.85}
        count_cases.append({"sets": sets, "counts": counts, "individual": rng.random() < 0.3})

    bins = []
    for _ in range(n_bins):
        chosen = rng.sample(sorted(files), rng.randint(3, len(files)))
        accessions = [models_by_path[files[k]] for k in chosen]
        pool = accessions[:]
        rng.shuffle(pool)
        sets = []
        while pool:
            take = rng.randint(1, 3)
            sets.append(pool[:take])
            pool = pool[take:]
        relevant = {k: v for k, v in consensus.items() if k in chosen} or consensus
        bins.append({"hmms": [files[k] for k in chosen], "genes": make_bin(rng, files, relevant), "sets": sets,
                     "clanFile": clan_file(rng, [a.split(".")[0] for a in accessions])})

    cases = os.path.join(tmp, "cases.json")
    results = os.path.join(tmp, "results.json")
    json.dump({"counts": count_cases, "bins": bins}, open(cases, "w"))
    env = dict(os.environ, HOME=os.environ.get("DOTNET_HOME", "/root"))
    subprocess.run(["dotnet", "run", "-c", "Release", os.path.join(repo, "tools/review/oracles/B17/checkm_driver.cs"), "--",
                    cases, results], check=True, cwd=tmp, env=env)
    out = json.load(open(results))

    bad_counts = 0
    for case, got in zip(count_cases, out["counts"]):
        ms = MarkerSet(0, "x", 1, [set(s) for s in case["sets"]])
        hits = {k: [0] * v for k, v in case["counts"].items() if v > 0}
        exp = ms.genomeCheck(hits, case["individual"])
        bad_counts += any(abs(a - b) > 1e-9 for a, b in zip(exp, got))
    print("genomeCheck cases", len(count_cases), "mismatches", bad_counts)

    bad_domain = bad_hits = bad_quality = bad_hetero = total_hits = merged = multi = nonzero = 0
    for i, (bin_, got) in enumerate(zip(bins, out["bins"])):
        exp = checkm(bin_, models)
        got_hits = {m: h for m, h in got["hits"].items() if h}
        total_hits += sum(len(h) for h in exp["hits"].values())
        merged += sum("&&" in x for h in exp["hits"].values() for x in h)
        multi += sum(len(h) > 1 for h in exp["hits"].values())
        nonzero += exp["heterogeneity"] > 0
        if got_hits != exp["hits"]:
            bad_hits += 1
            if bad_hits <= 3:
                print("bin", i, "hits differ", {m: (got_hits.get(m), exp["hits"].get(m))
                      for m in set(got_hits) | set(exp["hits"]) if got_hits.get(m) != exp["hits"].get(m)})
            continue
        bad_quality += abs(got["completeness"] - exp["completeness"]) > 1e-9 or \
            abs(got["contamination"] - exp["contamination"]) > 1e-9
        bad_domain += abs(exp["heterogeneity"] - exp["domainHeterogeneity"]) > 1e-9
        if abs(got["heterogeneity"] - exp["heterogeneity"]) > 1e-9:
            bad_hetero += 1
            if bad_hetero <= 3:
                print("bin", i, "heterogeneity", got["heterogeneity"], exp["heterogeneity"])
    print("bins", len(bins), "marker copies", total_hits, "merged", merged, "multi-copy markers", multi,
          "bins with heterogeneity > 0", nonzero)
    print("mismatching bins: hits", bad_hits, "quality", bad_quality, "heterogeneity (CheckM, hmmalign)", bad_hetero,
          "(bins where the hmmsearch domain alignments would give another value:", bad_domain, ")")


main()
